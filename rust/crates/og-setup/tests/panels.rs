//! Panel installer compatibility and integration tests.

use og_setup::install::panels as p;
use og_setup::install::{self, Run, Vars};
use std::collections::BTreeMap;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-setup-panels-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

fn write(f: &Path, bytes: &[u8]) {
    fs::create_dir_all(f.parent().unwrap()).unwrap();
    fs::write(f, bytes).unwrap();
}

fn s(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

// --- Stamps and DONE files -----------------------------------------------------------

#[test]
fn utc_day_is_date_s() {
    for secs in [
        0u64,
        951_782_400,
        951_868_799,
        1_764_288_000,
        4_102_444_800,
        1_709_251_199,
    ] {
        let d = Command::new("date")
            .args(["-u", "-d", &format!("@{secs}"), "+%Y-%m-%d"])
            .output()
            .ok()
            .filter(|o| o.status.success())
            .or_else(|| {
                Command::new("date")
                    .args(["-u", "-r", &secs.to_string(), "+%Y-%m-%d"])
                    .output()
                    .ok()
            })
            .unwrap();
        assert_eq!(
            p::utc_day(secs),
            String::from_utf8_lossy(&d.stdout).trim(),
            "{secs}"
        );
    }
}

#[test]
fn panel_stamps_keep_the_published_format() {
    assert_eq!(
        p::fine_panel_stamp("sum", "all", "100", "sample", "image"),
        "pins=sum regions=all thin=100 keep=sample bcftools=image"
    );
    assert_eq!(
        p::fine_model_stamp("a", "b"),
        "panel=a samples=b freqs=og-1"
    );
    assert_eq!(
        p::mocha_stamp("digest", "chr20", "image"),
        "manifest=digest regions=chr20 bcftools=image cnp=1"
    );
    let stamp = p::archaic_stamp("v1", "all", "bcf", "picard", "masks", "code");
    assert_eq!(
        stamp,
        "data=v1 regions=all bcftools=bcf picard=picard masks=masks code=code"
    );
}

#[test]
fn every_panel_flag_is_ported_and_a_row() {
    for k in p::PORTED.iter().map(|x| x.key) {
        assert!(install::ported(k), "{k}");
        assert!(og_setup::components::by_key(k).is_some(), "{k}");
        assert!(install::OPT_IN.contains(&k), "{k}");
    }
    assert_eq!(p::PORTED.len(), 6);
}

/// The installed paths of each installer here that builds what it
/// installs (a `made` row of [`p::PORTED`]), as its row of the component
/// table names them, and the test of this file that builds each one from
/// the setup.sh line that writes it. A row that names another path, or a
/// test that is gone, fails here.
const MADE: [(&str, &[(&str, &str)]); 5] = [
    (
        "ancestry-fine-panel",
        &[
            (
                "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/panel/DONE",
                "panel_stamps_keep_the_published_format",
            ),
            (
                "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/model/DONE",
                "panel_stamps_keep_the_published_format",
            ),
        ],
    ),
    (
        "mocha-data",
        &[(
            "reference/mocha-${MOCHA_PANEL_VERSION}/DONE",
            "panel_stamps_keep_the_published_format",
        )],
    ),
    (
        "ancient-panel",
        &[(
            "reference/ancient/aadr_${AADR_VERSION}/DONE",
            "consumer_and_ancient_og_calls_preserve_container_caps",
        )],
    ),
    (
        "archaic",
        &[(
            "reference/archaic/${ARCHAIC_DATA_VERSION}/DONE",
            "panel_stamps_keep_the_published_format",
        )],
    ),
    // The table's rows are og consumer build-sites' own; the installer
    // keeps it only when its digest is the pin, which this test compares.
    (
        "consumer-sites",
        &[(
            "reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz",
            "consumer_and_ancient_og_calls_preserve_container_caps",
        )],
    ),
];

#[test]
fn each_made_panel_row_installs_what_a_test_here_builds() {
    let this =
        fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/panels.rs")).unwrap();
    let made: Vec<&str> = p::PORTED
        .iter()
        .filter(|x| matches!(x.paths, install::Paths::Made { .. }))
        .map(|x| x.key)
        .collect();
    assert_eq!(made, MADE.map(|m| m.0), "the made rows of p::PORTED");
    for (key, paths) in MADE {
        let row = og_setup::components::by_key(key).unwrap();
        let want: Vec<&str> = paths.iter().map(|x| x.0).collect();
        assert_eq!(row.installed, want.as_slice(), "{key}'s installed paths");
        for (_, test) in paths {
            assert!(
                this.contains(&format!("#[test]\nfn {test}() {{")),
                "{key}: no test {test} here"
            );
        }
    }
}

// --- install_fine_maps, with a stand-in og ------------------------------------------

/// A checkout with this one's versions.env and data-sources table, a
/// rust/og.sh that exits with OG_SH_RC, and an og that notes its call and
/// writes each map it is asked for (or fails with OG_RC).
fn fake_checkout(name: &str, og_sh_rc: i32) -> (PathBuf, PathBuf) {
    let d = scratch(name);
    let r = d.join("checkout");
    fs::create_dir_all(r.join("rust")).unwrap();
    fs::create_dir_all(r.join("assets")).unwrap();
    fs::copy(root().join("versions.env"), r.join("versions.env")).unwrap();
    fs::copy(
        root().join("assets/data-sources.tsv"),
        r.join("assets/data-sources.tsv"),
    )
    .unwrap();
    let og_sh = r.join("rust/og.sh");
    write(&og_sh, format!("#!/bin/sh\nexit {og_sh_rc}\n").as_bytes());
    fs::set_permissions(&og_sh, fs::Permissions::from_mode(0o755)).unwrap();
    let og = d.join("og");
    write(
        &og,
        br#"#!/bin/bash
printf '%s\n' "$*" >> "$(dirname "$0")/og.calls"
[ "${1:-} ${2:-}" = "setup genetic-map" ] || exit 9
shift 2
zip= out=
while [ $# -gt 0 ]; do case $1 in --zip) zip=$2; shift 2 ;; --out) out=$2; shift 2 ;; *) break ;; esac; done
[ -s "$zip" ] || exit 3
for c in "$@"; do printf 'map of %s\n' "$c" > "${out}/${c}.map"; done
"#,
    );
    fs::set_permissions(&og, fs::Permissions::from_mode(0o755)).unwrap();
    (r, d)
}

fn run_in(checkout: &Path, og: &Path, genome: &Path) -> Run {
    let mut v = BTreeMap::new();
    v.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    let mut r = Run::new(
        checkout,
        Vars::from_map(v),
        "scripts/setup.sh",
        &s(genome),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r.og = og.to_path_buf();
    r
}

fn calls(d: &Path) -> String {
    fs::read_to_string(d.join("og.calls")).unwrap_or_default()
}

#[test]
fn fine_maps_are_rewritten_unless_done_names_them() {
    let (checkout, d) = fake_checkout("maps", 0);
    let g = d.join("genome");
    let dir = g.join("reference/ancestry_fine/x");
    let maps = dir.join("maps");
    write(&maps.join("plink.GRCh38.map.zip"), b"zip");
    let r = run_in(&checkout, &d.join("og"), &g);
    let pin = r.version("ANCESTRY_FINE_MAP_SHA256");
    let chroms = "chr21 chr22 ";
    let go = || {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let rc = p::fine_maps(&r, &dir, chroms, &mut out, &mut err);
        (rc, String::from_utf8(out).unwrap())
    };
    // 1. An install from before og: chr21 whole, chr22 cut short, no DONE.
    write(&maps.join("chr21.map"), b"map of chr21\n");
    write(&maps.join("chr22.map"), b"ma");
    assert_eq!(go().0, Ok(()));
    assert_eq!(
        fs::read_to_string(maps.join("chr22.map")).unwrap(),
        "map of chr22\n"
    );
    assert_eq!(
        cat(&maps.join("DONE")),
        format!("map={pin} chroms=chr21 chr22\n")
    );
    assert_eq!(calls(&d).lines().count(), 1);
    assert!(calls(&d).contains(&format!(
        "--zip {} --out {} chr21 chr22",
        s(&maps.join("plink.GRCh38.map.zip")),
        s(&maps)
    )));
    // 2. With DONE in place og runs no more, and a byte planted stays.
    fs::write(maps.join("chr21.map"), b"map of chr21\nx").unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 1);
    assert!(
        fs::read_to_string(maps.join("chr21.map"))
            .unwrap()
            .ends_with('x')
    );
    // 3. A DONE of other chromosomes counts as none.
    fs::write(maps.join("DONE"), format!("map={pin} chroms=chr21\n")).unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 2);
    assert_eq!(
        fs::read_to_string(maps.join("chr21.map")).unwrap(),
        "map of chr21\n"
    );
    // 3b. A map removed under a matching DONE is written again.
    fs::remove_file(maps.join("chr22.map")).unwrap();
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 3);
    // 4. An older install's .rfmix.map stays and does not make it run again.
    write(&maps.join("chr21.rfmix.map"), b"old\n");
    assert_eq!(go().0, Ok(()));
    assert_eq!(calls(&d).lines().count(), 3);
    assert_eq!(cat(&maps.join("chr21.rfmix.map")), "old\n");
    // og failing: the warning, no DONE.
    fs::remove_file(maps.join("DONE")).unwrap();
    fs::remove_file(maps.join("plink.GRCh38.map.zip")).unwrap();
    let (rc, out) = go();
    assert_eq!(rc, Err(1));
    assert!(
        out.ends_with("[WARN] Could not unpack the genetic map\n"),
        "{out}"
    );
    assert!(!maps.join("DONE").exists());
}

#[test]
fn fine_maps_without_og_warn_as_need_og_does() {
    let (checkout, d) = fake_checkout("maps-no-og", 1);
    let g = d.join("genome");
    let dir = g.join("reference/ancestry_fine/x");
    write(&dir.join("maps/DONE"), b"stale\n");
    let r = run_in(&checkout, &d.join("og"), &g);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(p::fine_maps(&r, &dir, "chr22 ", &mut out, &mut err), Err(1));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "[WARN] Could not build og, which unpacks the genetic map: run scripts/setup.sh --og and look at its error.\n"
    );
    assert!(
        !dir.join("maps/DONE").exists(),
        "the stale DONE goes first, as in setup.sh"
    );
    assert_eq!(calls(&d), "");
}

fn cat(f: &Path) -> String {
    fs::read_to_string(f).unwrap_or_default()
}

// --- cp ---------------------------------------------------------------------------

/// og's `cp SRC DEST` gives DEST the mode the host's cp gives it under this
/// process's umask: a new DEST has SRC's mode less the umask, an existing
/// one keeps its own. The source is 0666 so that a copy of its mode as it
/// is (`fs::copy`, which made ANCESTRY_FINE_REGIONS's regions.bed 0644
/// where bash's was 0600) differs under any umask that clears a bit.
#[test]
fn cp_gives_the_mode_the_host_s_cp_gives() {
    // Other tests in this binary set a process-wide umask through Run::new.
    // Keep the two copies in a process where no other test can change it.
    const CHILD: &str = "OG_PANEL_CP_MODE_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let status = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "cp_gives_the_mode_the_host_s_cp_gives",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .status()
            .unwrap();
        assert!(status.success(), "copy mode comparison: {status}");
        return;
    }

    let d = scratch("cp");
    let src = d.join("src.bed");
    write(&src, b"chr22\t0\t10\n");
    fs::set_permissions(&src, fs::Permissions::from_mode(0o666)).unwrap();
    let umask = Command::new("sh").args(["-c", "umask"]).output().unwrap();
    let umask = u32::from_str_radix(String::from_utf8_lossy(&umask.stdout).trim(), 8).unwrap();
    assert_ne!(
        umask & 0o666,
        0,
        "the test needs a umask that clears a bit of 0666"
    );
    let mode = |f: &Path| fs::metadata(f).unwrap().permissions().mode() & 0o7777;
    for existing in [None, Some(0o600)] {
        let (ours, theirs) = (d.join("ours.bed"), d.join("theirs.bed"));
        for f in [&ours, &theirs] {
            let _ = fs::remove_file(f);
            if let Some(m) = existing {
                write(f, b"old content that is longer than the new one\n");
                fs::set_permissions(f, fs::Permissions::from_mode(m)).unwrap();
            }
        }
        p::cp_file(&src, &ours).unwrap();
        assert!(
            Command::new("cp")
                .arg(&src)
                .arg(&theirs)
                .status()
                .unwrap()
                .success()
        );
        assert_eq!(mode(&ours), mode(&theirs), "existing {existing:?}");
        assert_eq!(fs::read(&ours).unwrap(), fs::read(&theirs).unwrap());
        // The check can fail: fs::copy gives the source's mode.
        fs::copy(&src, &ours).unwrap();
        assert_ne!(
            mode(&ours),
            mode(&theirs),
            "existing {existing:?}: the control is not red"
        );
    }
    let _ = fs::remove_dir_all(&d);
}

// --- ancestry_fine_pins, with a stand-in bucket ------------------------------------

/// A local HTTP server in place of gnomAD's bucket: each HEAD of a panel
/// file `chrN` gets a 200 with crc32c `CN==` and size 1000 + N, except the
/// first tries that MISSES names (N, tries, how): `Header` is a 200 without
/// the x-goog-hash line, which the bucket gave chr11 once on a real
/// install, and `Forbidden` a 403, which curl --retry does not retry
/// either. Its URL and the count of HEADs per chromosome.
#[derive(Clone, Copy)]
enum Miss {
    Header,
    Forbidden,
    Unavailable,
}

type Counts = std::sync::Arc<std::sync::Mutex<BTreeMap<u32, u32>>>;

fn bucket(misses: &[(u32, u32, Miss)]) -> (String, Counts) {
    use std::io::{BufRead, BufReader, Write as _};
    let l = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}", l.local_addr().unwrap());
    let counts: Counts = Default::default();
    let (seen, misses) = (counts.clone(), misses.to_vec());
    std::thread::spawn(move || {
        for s in l.incoming() {
            let Ok(mut s) = s else { continue };
            let mut first = String::new();
            let mut r = BufReader::new(s.try_clone().unwrap());
            if r.read_line(&mut first).is_err() {
                continue;
            }
            let mut h = String::new();
            while r.read_line(&mut h).is_ok_and(|n| n > 0) && h != "\r\n" {
                h.clear();
            }
            let c: u32 = first
                .split("_chr")
                .nth(1)
                .and_then(|t| t.split('.').next())
                .and_then(|n| n.parse().ok())
                .unwrap_or(0);
            let n = {
                let mut m = seen.lock().unwrap();
                let e = m.entry(c).or_insert(0);
                *e += 1;
                *e
            };
            let miss = misses
                .iter()
                .find(|(mc, tries, _)| *mc == c && n <= *tries)
                .map(|m| m.2);
            let reply = match miss {
                Some(Miss::Forbidden) => {
                    "HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n".to_owned()
                }
                Some(Miss::Unavailable) => {
                    "HTTP/1.1 503 Service Unavailable\r\nContent-Length: 0\r\n".to_owned()
                }
                Some(Miss::Header) => {
                    format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n", 1000 + c)
                }
                None => format!(
                    "HTTP/1.1 200 OK\r\nx-goog-hash: md5=x\r\nx-goog-hash: crc32c=C{c}==\r\nContent-Length: {}\r\n",
                    1000 + c
                ),
            };
            let _ = s.write_all(format!("{reply}Connection: close\r\n\r\n").as_bytes());
        }
    });
    (url, counts)
}

/// The pins.tsv lines of chromosomes 1 to LAST the stand-in bucket gives.
fn pins_to(last: u32) -> String {
    (1..=last)
        .map(|c| format!("chr{c}\tC{c}==\t{}\n", 1000 + c))
        .collect()
}

/// og's fine_pins against a stand-in bucket at URL, without its pause
/// between tries: success, pins.tsv and the error text.
fn og_pins(name: &str, url: &str) -> (bool, String, String) {
    let (checkout, d) = fake_checkout(name, 0);
    let t = checkout.join("assets/data-sources.tsv");
    let gnomad = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2";
    let table = fs::read_to_string(&t).unwrap();
    assert!(table.contains(gnomad));
    fs::write(&t, table.replace(gnomad, url)).unwrap();
    let r = run_in(&checkout, &d.join("og"), &d.join("genome"));
    let pins = d.join("pins.tsv");
    let mut err = Vec::new();
    let ok = p::fine_pins_with(&r, &pins, std::time::Duration::ZERO, &mut err);
    (ok, cat(&pins), String::from_utf8(err).unwrap())
}

/// A HEAD that misses once (no crc32c, or a 403) is asked again, by og and
/// by setup.sh, and the pins are the bucket's.
#[test]
fn fine_pins_ask_again_after_one_miss() {
    let once = [(11, 1, Miss::Header), (3, 1, Miss::Forbidden)];
    let (url, counts) = bucket(&once);
    let (ok, pins, err) = og_pins("pins-once", &url);
    assert!(ok, "og: {err}");
    assert_eq!(pins, pins_to(22), "og");
    let c = counts.lock().unwrap().clone();
    assert_eq!(
        (c[&11], c[&3], c[&12]),
        (2, 2, 1),
        "og's HEADs per chromosome"
    );
}

/// A file whose HEAD always misses is asked 3 times, and then the install
/// stops with the error that names it, by og and by setup.sh.
#[test]
fn fine_pins_stop_after_three_misses() {
    let always = [(11, u32::MAX, Miss::Unavailable)];
    let (url, counts) = bucket(&always);
    let (ok, pins, err) = og_pins("pins-always", &url);
    assert!(!ok);
    assert_eq!(pins, pins_to(10), "og");
    assert_eq!(
        err,
        format!(
            "ERROR: no crc32c or size for the panel's chr11 file \
             ({url}/hgdp1kgp_chr11.filtered.SNV_INDEL.phased.shapeit5.bcf)\n"
        )
    );
    let c = counts.lock().unwrap().clone();
    assert_eq!((c[&11], c.get(&12)), (3, None), "og's HEADs");
}

// --- Round 1 review fixes: red-first regression tests -------------------------------

/// Finding 1: an interrupted fine-panel build can leave chrN.vcf.gz.part.tbi
/// with an mtime equal to or newer than the rewritten chrN.vcf.gz.part. Pinned
/// bcftools 1.25 refuses `bcftools index -t` without `-f` in that case, so the
/// recipe must remove the stale staged index first.
#[test]
fn fine_panel_retry_clears_stale_staged_tbi() {
    let d = scratch("fine-stale-tbi");
    let bin = d.join("bin");
    let panel = d.join("panel");
    fs::create_dir_all(&bin).unwrap();
    fs::create_dir_all(&panel).unwrap();
    let bcftools = bin.join("bcftools");
    write(
        &bcftools,
        br#"#!/bin/bash
set -euo pipefail
sub=${1:-}
shift || true
case "$sub" in
  view)
    if [[ " $* " == *" -q "* ]]; then cat >/dev/null; fi
    printf '##fileformat=VCFv4.2\n'
    ;;

  annotate)
    cat >/dev/null
    printf '##fileformat=VCFv4.2\n'
    ;;
  +prune)
    cat >/dev/null
    out=""
    while [ $# -gt 0 ]; do
      if [ "$1" = "-o" ]; then out=$2; shift 2; else shift; fi
    done
    [ -n "$out" ] || exit 2
    printf 'VCFDATA\n' > "$out"
    ;;
  index)
    force=0
    target=""
    while [ $# -gt 0 ]; do
      case "$1" in
        -f) force=1; shift ;;
        -t|-c) shift ;;
        *) target=$1; shift ;;
      esac
    done
    tbi="${target}.tbi"
    if [ "$force" = 0 ] && [ -e "$tbi" ] && [ ! "$target" -nt "$tbi" ]; then
      echo "[E::vcf_index] the index file exists. Please use '-f' to overwrite." >&2
      exit 1
    fi
    printf 'VALID_TBI\n' > "$tbi"
    ;;
  *)
    exit 9
    ;;
esac
"#,
    );
    fs::set_permissions(&bcftools, fs::Permissions::from_mode(0o755)).unwrap();

    let in_bcf = d.join("chr22.bcf");
    let keep = d.join("keep.txt");
    let out_vcf = panel.join("chr22.vcf.gz");
    let stale_tbi = panel.join("chr22.vcf.gz.part.tbi");
    write(&in_bcf, b"bcf\n");
    write(&keep, b"S1\n");
    write(&stale_tbi, b"STALE_TBI\n");
    let status = Command::new("touch")
        .args(["-t", "209901010000", &s(&stale_tbi)])
        .status()
        .unwrap();
    assert!(status.success(), "touch -t failed");

    let path = format!("{}:{}", s(&bin), std::env::var("PATH").unwrap_or_default());
    let res = Command::new("bash")
        .args([
            "-euo",
            "pipefail",
            "-c",
            p::FINE_PANEL_SH,
            "_",
            &s(&in_bcf),
            &s(&keep),
            &s(&out_vcf),
            "",
            "2kb",
        ])
        .env("PATH", path)
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "FINE_PANEL_SH failed with stale .part.tbi: stderr={}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert_eq!(cat(&out_vcf), "VCFDATA\n");
    assert_eq!(cat(&panel.join("chr22.vcf.gz.tbi")), "VALID_TBI\n");
    assert!(
        !stale_tbi.exists(),
        "stale staged index should not remain after publish"
    );

    // Control: without clearing the stale staged .part.tbi, pinned bcftools 1.25 refuses.
    let without_rm = p::FINE_PANEL_SH.replace("            rm -f \"$3.part.tbi\"\n", "");
    assert_ne!(
        without_rm,
        p::FINE_PANEL_SH,
        "FINE_PANEL_SH must clear $3.part.tbi"
    );
    write(&stale_tbi, b"STALE_TBI\n");
    let status = Command::new("touch")
        .args(["-t", "209901010000", &s(&stale_tbi)])
        .status()
        .unwrap();
    assert!(status.success(), "touch -t failed");
    let ctrl = Command::new("bash")
        .args([
            "-euo",
            "pipefail",
            "-c",
            &without_rm,
            "_",
            &s(&in_bcf),
            &s(&keep),
            &s(&out_vcf),
            "",
            "2kb",
        ])
        .env(
            "PATH",
            format!("{}:{}", s(&bin), std::env::var("PATH").unwrap_or_default()),
        )
        .output()
        .unwrap();
    assert!(
        !ctrl.status.success(),
        "control without rm -f must fail against stale .part.tbi"
    );
    assert!(
        String::from_utf8_lossy(&ctrl.stderr).contains("[E::vcf_index]"),
        "expected bcftools vcf_index error, got: {}",
        String::from_utf8_lossy(&ctrl.stderr)
    );
}

/// Finding 2: archaic setup must not leave a truncated final .tbi on an
/// interrupted index build, and must validate and repair a pre-existing
/// nonempty truncated .tbi on retry.
#[test]
fn archaic_sites_index_recovers_truncated_tbi_and_publishes_atomically() {
    let (checkout, d) = fake_checkout("archaic-tbi", 0);
    let g = d.join("genome");
    let v = {
        let ver = fs::read_to_string(checkout.join("versions.env")).unwrap();
        ver.lines()
            .find_map(|l| l.strip_prefix("ARCHAIC_DATA_VERSION="))
            .unwrap()
            .trim_matches('"')
            .to_owned()
    };
    let dir = g.join(format!("reference/archaic/{v}"));
    let adl = g.join(format!("downloads/archaic-{v}"));
    fs::create_dir_all(&dir).unwrap();
    fs::create_dir_all(&adl).unwrap();
    fs::create_dir_all(g.join("reference/liftover")).unwrap();
    let fasta = g.join("reference/GRCh38_no_alt_analysis_set.fna");
    write(&fasta, b">chr22\nACGT\n");
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.fna.fai"),
        b"chr22\t4\t7\t4\t5\n",
    );
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.dict"),
        b"@HD\tVN:1.6\n",
    );

    fs::create_dir_all(dir.join("md5")).unwrap();
    for gname in ["Altai", "Vindija33.19", "Denisova"] {
        write(&dir.join(format!("md5/{gname}.txt")), b"md5list\n");
    }
    let chain = dir.join("hg19ToHg38.over.chain.gz");
    let strict = dir.join("strict_GRCh38.bed");
    let segdups = dir.join("segdups_hg19.txt.gz");
    let sites = adl.join("1kg_sites.vcf.gz");
    write(&chain, b"chain\n");
    write(&strict, b"chr22\t0\t10\n");
    write(&segdups, b"seg\n");
    write(&sites, b"SITES_VCF\n");

    let md5_out = Command::new("bash")
        .args([
            "-c",
            "if command -v md5sum >/dev/null 2>&1; then md5sum \"$1\" | cut -d' ' -f1; else md5 -q \"$1\"; fi",
            "_",
            &s(&sites),
        ])
        .output()
        .unwrap();
    assert!(md5_out.status.success());
    let sites_md5 = String::from_utf8(md5_out.stdout).unwrap().trim().to_owned();

    let mut ver = String::new();
    for l in fs::read_to_string(checkout.join("versions.env"))
        .unwrap()
        .lines()
    {
        if l.starts_with("ARCHAIC_1KG_SITES_MD5=")
            || l.starts_with("ARCHAIC_CHAIN_SHA256=")
            || l.starts_with("ARCHAIC_STRICT_MASK_SHA256=")
            || l.starts_with("ARCHAIC_SEGDUPS_SHA256=")
            || l.starts_with("ARCHAIC_ALTAI_MD5SUMS_SHA256=")
            || l.starts_with("ARCHAIC_VINDIJA_MD5SUMS_SHA256=")
            || l.starts_with("ARCHAIC_DENISOVA_MD5SUMS_SHA256=")
        {
            continue;
        }
        ver.push_str(l);
        ver.push('\n');
    }
    ver.push_str(&format!("ARCHAIC_1KG_SITES_MD5=\"{sites_md5}\"\n"));
    ver.push_str(&format!(
        "ARCHAIC_CHAIN_SHA256=\"{}\"\n",
        p::sha256_of(b"chain\n")
    ));
    ver.push_str(&format!(
        "ARCHAIC_STRICT_MASK_SHA256=\"{}\"\n",
        p::sha256_of(b"chr22\t0\t10\n")
    ));
    ver.push_str(&format!(
        "ARCHAIC_SEGDUPS_SHA256=\"{}\"\n",
        p::sha256_of(b"seg\n")
    ));
    let md5list_sha = p::sha256_of(b"md5list\n");
    for k in [
        "ARCHAIC_ALTAI_MD5SUMS_SHA256",
        "ARCHAIC_VINDIJA_MD5SUMS_SHA256",
        "ARCHAIC_DENISOVA_MD5SUMS_SHA256",
    ] {
        ver.push_str(&format!("{k}=\"{md5list_sha}\"\n"));
    }
    write(&checkout.join("versions.env"), ver.as_bytes());

    let regions = d.join("regions.bed");
    write(&regions, b"22\t0\t1000\n");

    let bin = d.join("fake-bin");
    fs::create_dir_all(&bin).unwrap();
    let fail_flag = d.join("fail-index");
    let fake_bcftools = bin.join("bcftools");
    write(
        &fake_bcftools,
        format!(
            r#"#!/bin/bash
set -euo pipefail
[ "${{1:-}}" = "index" ] || exit 9
shift
out="" target="" check=0
while [ $# -gt 0 ]; do
  case "$1" in
    -s) check=1; shift ;;
    -o) out=$2; shift 2 ;;
    -t|-f) shift ;;
    *) target=$1; shift ;;
  esac
done
if [ "$check" = 1 ]; then
  [ -f "${{target}}.tbi" ] && [ "$(cat "${{target}}.tbi")" = "VALID_TBI" ]
  exit $?
fi
dest=${{out:-${{target}}.tbi}}
if [ -f "{fail_flag}" ]; then
  printf 'PARTIAL' > "$dest"
  exit 1
fi
printf 'VALID_TBI' > "$dest"
"#,
            fail_flag = s(&fail_flag),
        )
        .as_bytes(),
    );
    fs::set_permissions(&fake_bcftools, fs::Permissions::from_mode(0o755)).unwrap();

    let engine = d.join("docker");
    write(
        &engine,
        format!(
            r#"#!/bin/bash
set -euo pipefail
printf '%s\n' "$*" >> "{calls}"
if [ "${{1:-}}" = "image" ] && [ "${{2:-}}" = "inspect" ]; then exit 0; fi
[ "${{1:-}}" = "run" ] || exit 0
shift
while [ $# -gt 0 ]; do
  case "$1" in
    --rm) shift ;;
    --network|--hostname|--user|--name|-e|-v|--cpus|--memory|-w) shift 2 ;;
    -*) shift ;;
    *) break ;;
  esac
done
img=$1; shift
export PATH="{bin}:$PATH"
map() {{
  case "$1" in
    /genome*) printf '%s%s' "{g}" "${{1#/genome}}" ;;
    *) printf '%s' "$1" ;;
  esac
}}
if [ "${{1:-}}" = "bcftools" ]; then
  args=()
  for a in "$@"; do args+=("$(map "$a")"); done
  exec "${{args[@]}}"
fi
if [ "${{1:-}}" = "bash" ] && [ "${{4:-}}" = "-c" ]; then
  script=$5
  case "$script" in
    *indels.tsv*) exit 77 ;;
    *bcftools\ index*)
      shift 6
      args=()
      for a in "$@"; do args+=("$(map "$a")"); done
      exec bash -euo pipefail -c "$script" _ "${{args[@]}}"
      ;;
  esac
fi
exit 0
"#,
            calls = s(&d.join("docker.calls")),
            bin = s(&bin),
            g = s(&g),
        )
        .as_bytes(),
    );
    fs::set_permissions(&engine, fs::Permissions::from_mode(0o755)).unwrap();

    let make_run = || {
        let mut vars = BTreeMap::new();
        vars.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
        vars.insert("CONTAINER_ENGINE".to_owned(), s(&engine));
        vars.insert("ARCHAIC_REGIONS".to_owned(), s(&regions));
        vars.insert("REF_FASTA".to_owned(), s(&fasta));
        let mut r = Run::new(
            &checkout,
            Vars::from_map(vars),
            "scripts/setup.sh",
            &s(&g),
            true,
            &mut std::io::sink(),
        )
        .unwrap();
        r.og = d.join("og");
        r
    };

    let sites_tbi = adl.join("1kg_sites.vcf.gz.tbi");
    let sites_part = adl.join("1kg_sites.vcf.gz.tbi.part");

    // 1. Interrupted indexing must not leave a truncated final .tbi.
    write(&fail_flag, b"1");
    let r1 = make_run();
    let rc1 = p::run("archaic", &r1, &mut Vec::new(), &mut Vec::new());
    let _ = fs::remove_file(&fail_flag);
    assert_eq!(rc1, Some(1));
    assert!(
        !sites_tbi.exists(),
        "interrupted archaic indexing left final .tbi behind: {:?}",
        fs::read_to_string(&sites_tbi).ok()
    );

    // 2. A pre-existing nonempty truncated .tbi must be detected and atomically replaced.
    write(&sites_tbi, b"TRUNCATED");
    let r2 = make_run();
    let rc2 = p::run("archaic", &r2, &mut Vec::new(), &mut Vec::new());
    assert_eq!(rc2, Some(1), "stopped at ARCHAIC_MODERN_SH after indexing");
    assert_eq!(
        cat(&sites_tbi),
        "VALID_TBI",
        "pre-existing truncated .tbi was not validated and rebuilt"
    );
    assert!(
        !sites_part.exists(),
        "staged .tbi.part should be renamed away after publish"
    );
    let logged = cat(&d.join("docker.calls"));
    assert!(
        logged.contains("bcftools index -s "),
        "archaic did not validate existing .tbi with bcftools index -s:\n{logged}"
    );
}

/// Finding 3: consumer build-sites and ancient select/lift/align must run in
/// OG_IMAGE with Bash's container CPU/memory caps (4/4g, 1/4g, 1/2g).
#[test]
fn consumer_and_ancient_og_calls_preserve_container_caps() {
    let (checkout, d) = fake_checkout("container-caps", 0);
    let g = d.join("genome");
    fs::create_dir_all(g.join("reference/consumer")).unwrap();
    fs::create_dir_all(g.join("reference/liftover")).unwrap();
    fs::create_dir_all(g.join("downloads")).unwrap();
    let fasta = g.join("reference/GRCh38_no_alt_analysis_set.fna");
    write(&fasta, b">chr22\nACGT\n");
    write(
        &g.join("reference/GRCh38_no_alt_analysis_set.fna.fai"),
        b"chr22\t4\t7\t4\t5\n",
    );

    let tpl = g.join("reference/consumer/23andme_v5_hg19_ref.txt.gz");
    let chain = g.join("reference/liftover/hg19ToHg38.over.chain.gz");
    let dbsnp_build = {
        let ver = fs::read_to_string(checkout.join("versions.env")).unwrap();
        ver.lines()
            .find_map(|l| l.strip_prefix("CONSUMER_DBSNP_BUILD="))
            .unwrap()
            .trim_matches('"')
            .to_owned()
    };
    let db = g.join(format!("downloads/dbsnp_{dbsnp_build}_GRCh38.vcf.gz"));
    write(&tpl, b"tpl\n");
    write(&chain, b"chain\n");
    write(&db, b"dbsnp\n");
    let db_md5_out = Command::new("bash")
        .args([
            "-c",
            "if command -v md5sum >/dev/null 2>&1; then md5sum \"$1\" | cut -d' ' -f1; else md5 -q \"$1\"; fi",
            "_",
            &s(&db),
        ])
        .output()
        .unwrap();
    assert!(db_md5_out.status.success());
    let db_md5 = String::from_utf8(db_md5_out.stdout)
        .unwrap()
        .trim()
        .to_owned();

    let mut ver = String::new();
    for l in fs::read_to_string(checkout.join("versions.env"))
        .unwrap()
        .lines()
    {
        if l.starts_with("CONSUMER_SITES_SHA256=")
            || l.starts_with("CONSUMER_DBSNP_MD5=")
            || l.starts_with("HG19_TO_HG38_CHAIN_SHA256=")
        {
            continue;
        }
        ver.push_str(l);
        ver.push('\n');
    }
    ver.push_str(&format!(
        "CONSUMER_SITES_SHA256=\"{}\"\n",
        p::sha256_of(b"tpl\n")
    ));
    ver.push_str(&format!("CONSUMER_DBSNP_MD5=\"{db_md5}\"\n"));
    ver.push_str(&format!(
        "HG19_TO_HG38_CHAIN_SHA256=\"{}\"\n",
        p::sha256_of(b"chain\n")
    ));
    write(&checkout.join("versions.env"), ver.as_bytes());

    let engine = d.join("docker");
    let calls_file = d.join("docker.calls");
    write(
        &engine,
        format!(
            r#"#!/bin/bash
set -euo pipefail
printf '%s\n' "$*" >> "{calls}"
if [ "${{1:-}}" = "image" ] && [ "${{2:-}}" = "inspect" ]; then exit 0; fi
case "$*" in
  *"consumer build-sites"*) exit 1 ;;
  *"ancient align"*) exit 1 ;;
esac
exit 0
"#,
            calls = s(&calls_file),
        )
        .as_bytes(),
    );
    fs::set_permissions(&engine, fs::Permissions::from_mode(0o755)).unwrap();

    // 1. consumer-sites must invoke docker with --cpus 4 --memory 4g and /pgp-bin/og consumer build-sites.
    let mut vars = BTreeMap::new();
    vars.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    vars.insert("CONTAINER_ENGINE".to_owned(), s(&engine));
    vars.insert("REF_FASTA".to_owned(), s(&fasta));
    let mut r = Run::new(
        &checkout,
        Vars::from_map(vars.clone()),
        "scripts/setup.sh",
        &s(&g),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r.og = d.join("og");
    let _ = p::run("consumer-sites", &r, &mut Vec::new(), &mut Vec::new());

    // 2. ancient-panel must invoke docker with --cpus 1 --memory 4g for select+lift and --cpus 1 --memory 2g for align.
    let src = d.join("ancient-src");
    fs::create_dir_all(&src).unwrap();
    for ext in ["anno", "ind", "snp", "geno"] {
        write(&src.join(format!("aadr.{ext}")), b"x\n");
    }
    vars.insert("ANCIENT_SOURCE_DIR".to_owned(), s(&src));
    vars.insert("ANCIENT_CHAIN".to_owned(), s(&chain));
    let mut r2 = Run::new(
        &checkout,
        Vars::from_map(vars),
        "scripts/setup.sh",
        &s(&g),
        true,
        &mut std::io::sink(),
    )
    .unwrap();
    r2.og = d.join("og");
    let _ = p::run("ancient-panel", &r2, &mut Vec::new(), &mut Vec::new());

    let logged = cat(&calls_file);
    assert!(
        logged.lines().any(|l| l.contains("--cpus 4 --memory 4g")
            && l.contains("/pgp-bin/og consumer build-sites")),
        "consumer-sites did not run in container with --cpus 4 --memory 4g:\n{logged}"
    );
    assert!(
        logged.contains("--cpus 1 --memory 4g")
            && logged.contains("/pgp-bin/og ancient select")
            && logged.contains("/pgp-bin/og ancient lift"),
        "ancient select/lift did not run in container with --cpus 1 --memory 4g:
{logged}"
    );
    assert!(
        logged
            .lines()
            .any(|l| l.contains("--cpus 1 --memory 2g") && l.contains("/pgp-bin/og ancient align")),
        "ancient align did not run in container with --cpus 1 --memory 2g:
{logged}"
    );
}
