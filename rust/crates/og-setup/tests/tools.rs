//! The installers of install/tools.rs against the bash they replace: the
//! pins and container scripts og holds against setup.sh's text, the awk
//! programs of `--locityper-data` against awk itself, the engine memory
//! check of `--megane-kmers` against docker's and podman's `info`, and
//! whole runs of setup.sh's bash next to og's on the paths a test machine
//! cannot reach (an engine too small, a PyPGx tag at another commit).
//!
//! The bash side runs from this checkout; each test that reads setup.sh's
//! text says so and goes once setup.sh is a wrapper.

use og_setup::install::{self, Run, Vars, tools};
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
    let d = std::env::temp_dir().join(format!("og-setup-tools-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

fn write_exe(path: &Path, body: &str) {
    fs::write(path, body).unwrap();
    fs::set_permissions(path, fs::Permissions::from_mode(0o755)).unwrap();
}

/// `awk PROGRAM FILES...` with AWK_ARGS before the program: its stdout.
fn awk(args: &[&str], program: &str, files: &[&Path]) -> String {
    let o = Command::new("awk")
        .args(args)
        .arg(program)
        .args(files)
        .output()
        .unwrap();
    String::from_utf8_lossy(&o.stdout).into_owned()
}

// --- what og holds against setup.sh's text ------------------------------------------

const AWK_BAD: &str = r#"NR == FNR {len[$1] = $2; next}
    !/^#/ && NF && (NF < 4 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $4 == "" || $2 + 0 >= $3 + 0 || !($1 in len) || $3 + 0 > len[$1] + 0) {
      print FILENAME ":" FNR; exit}"#;
const AWK_SIZE: &str = r#"{n += $2} END {n = n < 10000000 ? 10000000 : n; printf "%.0f", n}"#;
const AWK_KEEP: &str = r#"!/^#/ && NF {print $1, $2, $3, $4}"#;
const AWK_PAD: &str = r#"{s = $2 - 250000; if (s < 0) s = 0; print $1, s, $3 + 250000}"#;
const AWK_MERGE: &str = r#"$1 == c && $2 <= e {if ($3 > e) e = $3; next} {if (c != "") print c ":" s + 1 "-" e; c = $1; s = $2; e = $3}
                  END {if (c != "") print c ":" s + 1 "-" e}"#;

fn fais() -> Vec<(&'static str, String)> {
    let grch38: [(&str, u64); 25] = [
        ("chr1", 248_956_422),
        ("chr2", 242_193_529),
        ("chr3", 198_295_559),
        ("chr4", 190_214_555),
        ("chr5", 181_538_259),
        ("chr6", 170_805_979),
        ("chr7", 159_345_973),
        ("chr8", 145_138_636),
        ("chr9", 138_394_717),
        ("chr10", 133_797_422),
        ("chr11", 135_086_622),
        ("chr12", 133_275_309),
        ("chr13", 114_364_328),
        ("chr14", 107_043_718),
        ("chr15", 101_991_189),
        ("chr16", 90_338_345),
        ("chr17", 83_257_441),
        ("chr18", 80_373_285),
        ("chr19", 58_617_616),
        ("chr20", 64_444_167),
        ("chr21", 46_709_983),
        ("chr22", 50_818_468),
        ("chrX", 156_040_895),
        ("chrY", 57_227_415),
        ("chrM", 16_569),
    ];
    let fai = |rows: &[(&str, u64)]| -> String {
        rows.iter()
            .map(|(c, n)| format!("{c}\t{n}\t6\t60\t61\n"))
            .collect()
    };
    vec![
        ("GRCh38", fai(&grch38)),
        (
            "235Mb",
            fai(&[
                ("chr20", 64_444_167),
                ("chr21", 46_709_983),
                ("chr1", 123_845_850),
            ]),
        ),
        ("floor", fai(&[("chr1", 1_000_000)])),
        (
            "one line, no newline",
            "chr1\t2500000000\t6\t60\t61".to_owned(),
        ),
    ]
}

#[test]
fn jellyfish_s_hash_size_is_awk_s() {
    let d = scratch("hsize");
    for (name, text) in fais() {
        let f = d.join("ref.fai");
        fs::write(&f, &text).unwrap();
        let want = awk(&[], AWK_SIZE, &[&f]);
        assert_eq!(tools::jellyfish_size(&text), want, "{name}");
    }
    let total = tools::jellyfish_size(&fais()[0].1);
    assert_eq!(total, "3088286401", "GRCh38's primary contigs");
    assert_eq!(tools::jellyfish_size(&fais()[1].1), "235000000");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn the_loci_check_refuses_the_rows_awk_refuses() {
    let d = scratch("loci");
    let fai = d.join("ref.fai");
    fs::write(&fai, "chr1\t1000\t6\t60\t61\nchr2\t500\t6\t60\t61\n").unwrap();
    let head = "# a comment\n\nchr1\t10\t20\tGOOD\n";
    let bad_rows = [
        ("three columns", "chr1\t10\t20\n"),
        ("start not a number", "chr1\tx\t20\tA\n"),
        ("end not a number", "chr1\t10\t2e1\tA\n"),
        ("no name", "chr1\t10\t20\t\n"),
        ("start not below end", "chr1\t20\t20\tA\n"),
        ("contig not in the reference", "chr3\t10\t20\tA\n"),
        ("end beyond the contig", "chr2\t10\t501\tA\n"),
        ("a negative start", "chr1\t-1\t20\tA\n"),
        ("spaces, not tabs", "chr1 10 20 A\n"),
    ];
    let fai_text = fs::read_to_string(&fai).unwrap();
    let mut refused = 0;
    for (what, row) in bad_rows {
        let loci = d.join("loci.bed");
        let text = format!("{head}{row}chr1\t30\t40\tLATER\n");
        fs::write(&loci, &text).unwrap();
        let want = awk(&["-F\t"], AWK_BAD, &[&fai, &loci]);
        let name = loci.to_string_lossy().into_owned();
        let got = tools::bad_locus(&fai_text, &text, &name).unwrap_or_default();
        assert_eq!(got, want.trim_end_matches('\n'), "{what}");
        assert_eq!(
            got,
            format!("{name}:4"),
            "{what}: awk and og both name row 4"
        );
        refused += 1;
    }
    assert!(refused >= 6);
    // Good rows, an end equal to the contig's length, comments and blank
    // lines: nothing refused by either.
    let loci = d.join("good.bed");
    let text = format!("{head}chr2\t0\t500\tEDGE\n# x\tq\n\nchr1\t1\t2\tB\textra\n");
    fs::write(&loci, &text).unwrap();
    assert_eq!(awk(&["-F\t"], AWK_BAD, &[&fai, &loci]), "");
    assert_eq!(tools::bad_locus(&fai_text, &text, "good.bed"), None);
    // The rows kept in loci.bed are awk's.
    let kept = awk(&["-F\t", "-v", "OFS=\t"], AWK_KEEP, &[&loci]);
    let og: String = tools::kept_loci(&text)
        .iter()
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(og, kept);
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn the_panel_regions_are_the_shell_pipelines() {
    let d = scratch("regions");
    let loci = d.join("loci.bed.new");
    // Out of order, overlapping once padded, on several contigs, one start
    // under 250 kb, two rows with the same start.
    let text = "chr2\t1000000\t1000100\tA\nchr10\t5000000\t5000100\tB\nchr1\t100\t200\tC\nchr2\t1400000\t1400100\tD\nchr2\t3000000\t3000100\tE\nchrX\t200000\t200500\tF\nchr2\t3000000\t3200000\tG\nchr10\t1000\t2000\tH\n";
    fs::write(&loci, text).unwrap();
    let pipeline = format!(
        "awk -F'\\t' -v OFS='\\t' '{AWK_PAD}' \"$1\" | sort -k1,1 -k2,2n | awk -F'\\t' '{AWK_MERGE}' | tr '\\n' ' '"
    );
    let o = Command::new("bash")
        .args(["-c", &pipeline, "_"])
        .arg(&loci)
        .output()
        .unwrap();
    let want = String::from_utf8_lossy(&o.stdout).into_owned();
    let kept = tools::kept_loci(text);
    assert_eq!(tools::panel_regions(&kept), want);
    assert!(want.contains("chr2:750001-1650100 "), "{want}");
    let _ = fs::remove_dir_all(&d);
}

// --- the memory check of --megane-kmers -------------------------------------------------

/// An engine's answers to `info --format FIELD`: docker's (a number at
/// .MemTotal) or podman's (a template error there, the number at
/// .Host.MemTotal).
fn docker_info(bytes: &'static str) -> impl Fn(&str) -> Option<String> {
    move |f: &str| (f == "{{.MemTotal}}").then(|| bytes.to_owned())
}

fn podman_info(bytes: &'static str) -> impl Fn(&str) -> Option<String> {
    move |f: &str| (f == "{{.Host.MemTotal}}").then(|| bytes.to_owned())
}

#[test]
fn the_engine_memory_is_read_from_docker_and_from_podman() {
    assert_eq!(tools::engine_mem_gb(&docker_info("17179869184")), Some(17));
    assert_eq!(tools::engine_mem_gb(&podman_info("2147483648")), Some(2));
    // Docker Desktop and colima answer in bytes of the VM; 999 MB is 0 GB,
    // which the check reads as "unknown" and lets through.
    assert_eq!(tools::engine_mem_gb(&docker_info("999000000")), Some(0));
    // A podman that answers .MemTotal with no number (exit 0) is asked .Host.
    let odd = |f: &str| {
        Some(if f == "{{.MemTotal}}" {
            "<no value>".to_owned()
        } else {
            "8000000000".to_owned()
        })
    };
    assert_eq!(tools::engine_mem_gb(&odd), Some(8));
    assert_eq!(tools::engine_mem_gb(&|_: &str| None), None);
}

/// A container engine for the bash-and-og runs: `info --format` answers as
/// docker (FIELD .MemTotal) or podman (.Host.MemTotal) with BYTES; every
/// other call succeeds and prints nothing; each call is logged to LOG.
fn stub_engine(dir: &Path, name: &str, field: &str, bytes: &str) -> PathBuf {
    let log = dir.join(format!("{name}.log"));
    let other = if field == "{{.MemTotal}}" {
        "{{.Host.MemTotal}}"
    } else {
        "{{.MemTotal}}"
    };
    let path = dir.join(name);
    write_exe(
        &path,
        &format!(
            "#!/usr/bin/env bash\nprintf '%s\\n' \"$*\" >> '{}'\nif [ \"$1\" = info ]; then\n  case \"$*\" in\n    *'{field}'*) echo {bytes}; exit 0 ;;\n    *'{other}'*) echo 'Error: template: info:1:2: cannot evaluate field' >&2; exit 125 ;;\n  esac\nfi\nexit 0\n",
            log.display()
        ),
    );
    path
}

/// The environment both sides start with.
fn base_env(g: &Path, extra: &[(&str, String)]) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    m.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    m.insert("HOME".to_owned(), std::env::var("HOME").unwrap_or_default());
    m.insert("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned());
    m.insert("SETUP_DISK_CHECK".to_owned(), "false".to_owned());
    m.insert("OG".to_owned(), "/usr/bin/true".to_owned());
    m.insert("FETCH_TRIES".to_owned(), "1".to_owned());
    for (k, v) in extra {
        m.insert((*k).to_owned(), v.clone());
    }
    m
}

/// setup.sh's bash on FLAG G: exit code, stdout, stderr.
fn og_side(key: &str, g: &Path, env: &BTreeMap<String, String>) -> (u8, String, String) {
    og_side_in(&root(), key, g, env)
}

/// og's installer KEY with the checkout ROOT (its versions.env).
fn og_side_in(
    root: &Path,
    key: &str,
    g: &Path,
    env: &BTreeMap<String, String>,
) -> (u8, String, String) {
    let script = root.join("scripts/setup.sh").to_string_lossy().into_owned();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let run = Run::new(
        root,
        Vars::from_map(env.clone()),
        &script,
        &g.to_string_lossy(),
        true,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new exited {c}: {}", String::from_utf8_lossy(&err)));
    let code = install::tools::run(key, &run, &mut out, &mut err).unwrap();
    (
        code,
        String::from_utf8_lossy(&out).into_owned(),
        String::from_utf8_lossy(&err).into_owned(),
    )
}

/// A reference of one tiny contig, with its .fai.
fn tiny_reference(g: &Path) {
    let r = g.join("reference");
    fs::create_dir_all(&r).unwrap();
    fs::set_permissions(&r, fs::Permissions::from_mode(0o700)).unwrap();
    for (name, body) in [
        ("GRCh38_no_alt_analysis_set.fasta", ">chr1\nACGT\n"),
        ("GRCh38_no_alt_analysis_set.fasta.fai", "chr1\t4\t6\t4\t5\n"),
    ] {
        let file = r.join(name);
        fs::write(&file, body).unwrap();
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600)).unwrap();
    }
}

#[test]
fn an_engine_too_small_for_megane_is_refused_with_a_diagnostic() {
    for (engine, field) in [
        ("docker", "{{.MemTotal}}"),
        ("podman", "{{.Host.MemTotal}}"),
    ] {
        let d = scratch(&format!("megane-{engine}"));
        let stub = stub_engine(&d, engine, field, "2147483648");
        let mut sides = Vec::new();
        for side in ["first", "og"] {
            let g = d.join(side);
            tiny_reference(&g);
            let env = base_env(
                &g,
                &[("CONTAINER_ENGINE", stub.to_string_lossy().into_owned())],
            );
            let got = og_side("megane-kmers", &g, &env);
            let g_s = g.to_string_lossy().into_owned();
            sides.push((got.0, got.1.replace(&g_s, "G"), got.2.replace(&g_s, "G")));
            assert!(
                !g.join("reference/megane").exists(),
                "{engine} {side}: the refusal made reference/megane"
            );
        }
        assert_eq!(sides[0], sides[1], "{engine}: first fixture, og second");
        assert_eq!(sides[1].0, 1, "{engine}");
        let stub_s = stub.to_string_lossy().into_owned();
        assert!(
            sides[1].1.contains(&format!(
                "[WARN] MEGAnE's k-mer set needs about 6 GB of RAM and {stub_s} has 2 GB."
            )),
            "{engine}: {}",
            sides[1].1
        );
        let _ = fs::remove_dir_all(&d);
    }
}

// --- --pypgx-data and the host's git ---------------------------------------------------

/// A git that clones by writing COMMIT into the clone's `commit` file and
/// answers `rev-parse HEAD` from it (setup-everything's fake git): `-C`
/// alone only for the fresh clone in setup's stage, and an installed bundle
/// only with `-c safe.directory=<it>`, as git asks of a folder another user
/// may own.
fn fake_git(dir: &Path, commit: &str) -> String {
    let bin = dir.join("bin");
    fs::create_dir_all(&bin).unwrap();
    write_exe(
        &bin.join("git"),
        &format!(
            r#"#!/usr/bin/env bash
set -eu
case "$1" in
  clone) dest=${{@: -1}}; mkdir -p "$dest"; printf '%s\n' '{commit}' > "$dest/commit" ;;
  -C) [[ "$2" = */.pypgx.*/bundle ]] && [ "$3 $4" = 'rev-parse HEAD' ] || exit 1; cat "$2/commit" ;;
  -c) [ "$2" = "safe.directory=$4" ] && [ "$3 $5 $6" = '-C rev-parse HEAD' ] || exit 1; cat "$4/commit" ;;
  *) exit 1 ;;
esac
"#
        ),
    );
    format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    )
}

fn pin(k: &str) -> String {
    let t = fs::read_to_string(root().join("versions.env")).unwrap();
    og_setup::fetch::versions_pins(&t).get(k).cloned().unwrap()
}

/// Both sides of `--pypgx-data` on their own G with a fake git cloning
/// COMMIT; each side's (code, stdout, stderr) with G masked, then G.
fn pypgx_both(
    d: &Path,
    commit: &str,
    seed: &dyn Fn(&Path),
) -> Vec<((u8, String, String), PathBuf)> {
    let path = fake_git(d, commit);
    ["first", "og"]
        .iter()
        .map(|side| {
            let g = d.join(side);
            fs::create_dir_all(&g).unwrap();
            seed(&g);
            let env = base_env(&g, &[("PATH", path.clone())]);
            let got = og_side("pypgx-data", &g, &env);
            let g_s = g.to_string_lossy().into_owned();
            (
                (got.0, got.1.replace(&g_s, "G"), got.2.replace(&g_s, "G")),
                g,
            )
        })
        .collect()
}

fn leftovers(g: &Path) -> Vec<String> {
    fs::read_dir(g.join("reference"))
        .map(|rd| {
            rd.filter_map(Result::ok)
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.starts_with(".pypgx.") || n.ends_with(".setup.lock"))
                .collect()
        })
        .unwrap_or_default()
}

#[test]
fn a_pypgx_tag_at_another_commit_is_refused_with_a_diagnostic() {
    let d = scratch("pypgx-wrong");
    let sides = pypgx_both(&d, "0000000000000000000000000000000000000000", &|_| {});
    assert_eq!(sides[0].0, sides[1].0, "first fixture, og second");
    let (code, _, err) = &sides[1].0;
    assert_eq!(*code, 1);
    assert!(
        err.contains(&format!(
            "ERROR: PyPGx bundle tag {} differs from its pinned commit.",
            pin("PYPGX_BUNDLE_VERSION")
        )),
        "{err}"
    );
    for (_, g) in &sides {
        assert!(!g.join("reference/pypgx-bundle").exists());
        assert!(leftovers(g).is_empty(), "{:?}", leftovers(g));
    }
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn the_pinned_pypgx_tag_installs_once_and_another_bundle_is_left_alone() {
    let commit = pin("PYPGX_BUNDLE_COMMIT");
    let d = scratch("pypgx-right");
    let sides = pypgx_both(&d, &commit, &|_| {});
    assert_eq!(sides[0].0, sides[1].0, "first fixture, og second");
    assert_eq!(sides[1].0.0, 0);
    for (_, g) in &sides {
        let c = fs::read_to_string(g.join("reference/pypgx-bundle/commit")).unwrap();
        assert_eq!(c.trim_end(), commit);
        assert!(leftovers(g).is_empty(), "{:?}", leftovers(g));
    }
    let _ = fs::remove_dir_all(&d);

    // A bundle there at the pin: kept, nothing said. One at another
    // commit: refused, kept.
    for (there, want_code) in [
        (commit.as_str(), 0u8),
        ("1111111111111111111111111111111111111111", 1),
    ] {
        let d = scratch("pypgx-there");
        let seed = |g: &Path| {
            let b = g.join("reference/pypgx-bundle");
            fs::create_dir_all(&b).unwrap();
            fs::write(b.join("commit"), format!("{there}\n")).unwrap();
        };
        let sides = pypgx_both(&d, &commit, &seed);
        assert_eq!(sides[0].0, sides[1].0, "first fixture, og second ({there})");
        assert_eq!(sides[1].0.0, want_code);
        for (_, g) in &sides {
            let c = fs::read_to_string(g.join("reference/pypgx-bundle/commit")).unwrap();
            assert_eq!(c.trim_end(), there);
        }
        let _ = fs::remove_dir_all(&d);
    }
}

// --- whole runs through a fake container engine ---------------------------------------

/// A container engine that does what the containers of these installers
/// would write, in the host folders the call mounts: jellyfish's
/// `--output`, pip's `--target` (Cyrius), `bwa index -p`'s five files, the
/// panel read (`tabix -h ... | bgzip`, with the regions it was given in the
/// file) and locityper target/augment (a `success` for each locus of the
/// loci file, and the log). Every call is logged to NAME.log; any other
/// call succeeds and prints nothing. JELLYFISH_EMPTY makes jellyfish exit 0
/// and write nothing.
fn fake_engine(dir: &Path, name: &str, jellyfish_empty: bool) -> (PathBuf, PathBuf) {
    fs::create_dir_all(dir).unwrap();
    let log = dir.join(format!("{name}.log"));
    let path = dir.join(name);
    let body = r#"#!/usr/bin/env bash
set -u
printf '%s\n' "$*" >> '@LOG@'
[ "${1:-}" = run ] || exit 0
shift
maps=()
while [ $# -gt 0 ]; do
  case $1 in
    --rm) shift ;;
    --network | --hostname | --user | -e) shift 2 ;;
    -v) maps+=("$2"); shift 2 ;;
    -*) echo "fake engine: unknown option $1" >&2; exit 125 ;;
    *) break ;;
  esac
done
shift # the image
host() {
  local best="" h="" m c
  for m in "${maps[@]}"; do
    c=${m#*:}; c=${c%%:*}
    case "$1" in "$c" | "$c"/*) if [ ${#c} -gt ${#best} ]; then best=$c h=${m%%:*}; fi ;; esac
  done
  [ -n "$best" ] || { echo "fake engine: no mount holds $1" >&2; exit 125; }
  printf '%s%s' "$h" "${1#"$best"}"
}
case $1 in
  jellyfish)
    @EMPTY@
    while [ $# -gt 1 ]; do
      if [ "$1" = --output ]; then f=$(host "$2"); printf 'k-mer counts\n' > "$f"; fi
      shift
    done ;;
  pip)
    while [ $# -gt 1 ]; do
      if [ "$1" = --target ]; then t=$(host "$2"); mkdir -p "$t/cyrius"; printf 'cyrius\n' > "$t/cyrius/__init__.py"; fi
      shift
    done ;;
  bwa)
    p=$(host "$4")
    for e in amb ann bwt pac sa; do printf 'index %s\n' "$e" > "$p.$e"; done ;;
  bash)
    case $5 in
      *'tabix -h'*)
        out=$(host "$9"); shift 9
        printf 'panel over %s\n' "$*" > "$out"; printf 'panel index\n' > "$out.tbi" ;;
      *'locityper target'*)
        d=$(host "$7"); loci=$(host "$9"); log=$(host "${11}")
        while IFS=$'\t' read -r _ _ _ name; do
          mkdir -p "$d/db.part/loci/$name"; : > "$d/db.part/loci/$name/success"
        done < "$loci"
        printf 'target and augment\n' > "$log" ;;
      *) echo "fake engine: unknown script" >&2; exit 125 ;;
    esac ;;
  *) echo "fake engine: unknown command $1" >&2; exit 125 ;;
esac
exit 0
"#
    .replace("@LOG@", &log.to_string_lossy())
    .replace("@EMPTY@", if jellyfish_empty { "exit 0" } else { ":" });
    write_exe(&path, &body);
    (path, log)
}

/// Every entry under DIR, sorted, as `path kind mode bytes-sha256`, with
/// G (and the folders in MASK) written as their names. Idle kernel lock
/// files are ignored, as they are by og dev install-manifest.
fn tree(dir: &Path, mask: &[(&Path, &str)]) -> Vec<String> {
    fn walk(d: &Path, base: &Path, rows: &mut Vec<String>) {
        let mut entries: Vec<_> = fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().path())
            .collect();
        entries.sort();
        for p in entries {
            let rel = p.strip_prefix(base).unwrap().to_string_lossy().into_owned();
            let m = fs::symlink_metadata(&p).unwrap();
            let name = p.file_name().unwrap().to_string_lossy();
            if m.is_file() && m.len() == 0 && name.starts_with('.') && name.ends_with(".lock.flock")
            {
                continue;
            }
            let mode = m.permissions().mode() & 0o7777;
            if m.file_type().is_symlink() {
                rows.push(format!("{rel} -> {}", fs::read_link(&p).unwrap().display()));
            } else if m.is_dir() {
                rows.push(format!("{rel}/ {mode:o}"));
                walk(&p, base, rows);
            } else {
                let bytes = fs::read(&p).unwrap();
                rows.push(format!("{rel} {mode:o} {}", tools::sha256_of(&bytes)));
            }
        }
    }
    let mut rows = Vec::new();
    walk(dir, dir, &mut rows);
    rows.into_iter().map(|r| masked(&r, mask)).collect()
}

fn masked(s: &str, mask: &[(&Path, &str)]) -> String {
    let mut s = s.to_owned();
    for (p, name) in mask {
        s = s.replace(&*p.to_string_lossy(), name);
    }
    s
}

/// The (code, stdout, stderr) of a run with the folders in MASK named, and
/// the size `du` gave the Locityper folder masked (two filesystems may
/// count the same files' blocks apart).
fn said(got: (u8, String, String), mask: &[(&Path, &str)]) -> (u8, String, String) {
    let du = |s: String| -> String {
        s.lines()
            .map(
                |l| match (l.starts_with("[OK] Locityper's database"), l.rfind(" (")) {
                    (true, Some(i)) if l.ends_with(')') && !l[i..].contains("step") => {
                        format!("{} (DU)", &l[..i])
                    }
                    _ => l.to_owned(),
                },
            )
            .map(|l| l + "\n")
            .collect()
    };
    (
        got.0,
        du(masked(&got.1, mask)),
        // fetch's own line for a download already there: og's fetch prints
        // it, bash's goes through the stand-in og (fetch_og), which is
        // silent. Both are og setup fetch's code, compared with each other
        // by tests/fake-docker/setup-port-core.sh.
        masked(&got.2, mask)
            .lines()
            .filter(|l| !l.ends_with(" is already here and matches its sha256; not downloaded."))
            .map(|l| format!("{l}\n"))
            .collect(),
    )
}

/// A checkout that is this one but for versions.env, whose Locityper panel
/// is FIXTURE's panel.vcf.gz (a file:// URL) with the sha256 of the .tbi
/// there: scripts/ is copied, so setup.sh reads the new versions.env and
/// finds the checkout (PGP_ROOT) here; every other entry links to this one.
fn standin_root(d: &Path, fixture: &Path) -> PathBuf {
    let sr = d.join("checkout");
    fs::create_dir_all(&sr).unwrap();
    for e in fs::read_dir(root()).unwrap() {
        let e = e.unwrap();
        let name = e.file_name();
        if name == "scripts" || name == "versions.env" {
            continue;
        }
        std::os::unix::fs::symlink(e.path(), sr.join(&name)).unwrap();
    }
    let st = Command::new("cp")
        .arg("-R")
        .arg(root().join("scripts"))
        .arg(sr.join("scripts"))
        .status()
        .unwrap();
    assert!(st.success());
    fs::create_dir_all(fixture).unwrap();
    fs::write(fixture.join("panel.vcf.gz"), "fixture panel\n").unwrap();
    fs::write(fixture.join("panel.vcf.gz.tbi"), "fixture panel index\n").unwrap();
    let tbi_sha = tools::sha256_of(b"fixture panel index\n");
    let url = format!("file://{}/panel.vcf.gz", fixture.display());
    let text = fs::read_to_string(root().join("versions.env")).unwrap();
    let mut swapped = 0;
    let new: String = text
        .lines()
        .map(|l| {
            if l.starts_with("LOCITYPER_PANEL_URL=") {
                swapped += 1;
                format!("LOCITYPER_PANEL_URL=\"{url}\"\n")
            } else if l.starts_with("LOCITYPER_PANEL_TBI_SHA256=") {
                swapped += 1;
                format!("LOCITYPER_PANEL_TBI_SHA256=\"{tbi_sha}\"\n")
            } else {
                format!("{l}\n")
            }
        })
        .collect();
    assert_eq!(
        swapped, 2,
        "versions.env no longer pins the panel's URL and .tbi"
    );
    fs::write(sr.join("versions.env"), new).unwrap();
    sr
}

/// The engine calls logged in LOG since line FROM, with MASK applied.
fn calls(log: &Path, from: usize, mask: &[(&Path, &str)]) -> Vec<String> {
    fs::read_to_string(log)
        .unwrap_or_default()
        .lines()
        .skip(from)
        .map(|l| masked(l, mask))
        .collect()
}

fn lines(log: &Path) -> usize {
    fs::read_to_string(log).map_or(0, |t| t.lines().count())
}

/// The og setup.sh's bash calls for its downloads (`fetch` is `og setup
/// fetch`, the code og's installers call in process; this crate's tests
/// have no og binary to hand bash): for a file:// URL with a sha256, a
/// DEST that matches is kept, else the file is copied to DEST once its
/// sha256 matches, as fetch does. Anything else it is asked fails loudly.
fn fetch_og(dir: &Path) -> PathBuf {
    fs::create_dir_all(dir).unwrap();
    let path = dir.join("og");
    write_exe(
        &path,
        r#"#!/usr/bin/env bash
set -u
[ "${1:-} ${2:-} ${5:-}" = "setup fetch sha256" ] && [ $# -eq 6 ] && [[ $3 == file://* ]] \
  || { echo "stand-in og: not a file:// fetch with a sha256: $*" >&2; exit 1; }
sum() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
src=${3#file://} dest=$4 want=$6
if [ -s "$dest" ] && [ "$(sum "$dest")" = "$want" ]; then exit 0; fi
[ "$(sum "$src")" = "$want" ] || { echo "stand-in og: $3 does not match its sha256" >&2; exit 1; }
cp "$src" "${dest}.part" && mv -f "${dest}.part" "$dest"
"#,
    );
    path
}

/// One side of a whole run: the install folder G, the engine and its log.
struct Side {
    g: PathBuf,
    engine: PathBuf,
    log: PathBuf,
    og: PathBuf,
}

impl Side {
    fn new(d: &Path, name: &str, jellyfish_empty: bool) -> Side {
        let g = d.join(name);
        tiny_reference(&g);
        let (engine, log) =
            fake_engine(&d.join(format!("{name}-engine")), "docker", jellyfish_empty);
        let og = fetch_og(&d.join(format!("{name}-og")));
        Side { g, engine, log, og }
    }

    fn env(&self, extra: &[(&str, String)]) -> BTreeMap<String, String> {
        let mut x = vec![
            (
                "CONTAINER_ENGINE",
                self.engine.to_string_lossy().into_owned(),
            ),
            ("OG", self.og.to_string_lossy().into_owned()),
        ];
        x.extend(extra.iter().cloned());
        base_env(&self.g, &x)
    }
}

/// FLAG (setup.sh) or KEY (og) of ROOT on SIDE's G with SIDE's engine:
/// what it said and the engine calls it made, with G named G.
fn run_on(
    _entry: &str,
    root: &Path,
    flag: &str,
    side: &Side,
    extra: &[(&str, String)],
) -> ((u8, String, String), Vec<String>) {
    let from = lines(&side.log);
    let env = side.env(extra);
    let got = og_side_in(root, flag.trim_start_matches('-'), &side.g, &env);
    let mask: [(&Path, &str); 1] = [(&side.g, "G")];
    (said(got, &mask), calls(&side.log, from, &mask))
}

fn tree_of(side: &Side) -> Vec<String> {
    tree(&side.g, &[(&side.g, "G")])
}

fn no_container_ran(calls: &[String]) -> bool {
    !calls.iter().any(|c| c.starts_with("run "))
}

/// The Locityper database, built from a tiny reference with the panel read
/// through the fake engine: bash and og leave the same tree, byte for byte
/// (DONE and counts.stamp included), say the same things and make the same
/// container calls. Each then finds its own database and the other side's
/// already built, and once DONE is gone each rebuilds on the other side's
/// tree from its k-mer counts and saved panel, running neither jellyfish
/// nor the panel read again.
#[test]
fn a_locityper_database_is_built_stamped_and_reused() {
    let d = scratch("locityper");
    let fixture = d.join("fixture");
    let sr = standin_root(&d, &fixture);
    let loci = d.join("loci.bed");
    fs::write(
        &loci,
        "# chrom start end name\nchr1\t0\t2\tL1\nchr1\t1\t4\tL2\n",
    )
    .unwrap();
    let extra = [("LOCITYPER_LOCI", loci.to_string_lossy().into_owned())];
    let first = Side::new(&d, "first", false);
    let og = Side::new(&d, "og", false);

    let a = run_on("first", &sr, "--locityper-data", &first, &extra);
    let b = run_on("og", &sr, "--locityper-data", &og, &extra);
    assert_eq!(a.0, b.0, "what each said, first fixture, og second");
    assert_eq!(a.0.0, 0, "{:?}", a.0);
    assert!(
        a.0.1
            .contains("[OK] Locityper's database (step 53, 2 loci, panel "),
        "{}",
        a.0.1
    );
    assert_eq!(a.1, b.1, "the engine calls, first fixture, og second");
    for want in ["jellyfish count", "tabix -h", "locityper target"] {
        assert!(
            a.1.iter().any(|c| c.contains(want)),
            "no {want} call: {:?}",
            a.1
        );
    }
    let version = pin("LOCITYPER_PANEL_VERSION");
    let dir = |side: &Side| side.g.join(format!("reference/locityper-{version}"));
    for stamp in ["DONE", "counts.stamp"] {
        let expected = fs::read(dir(&first).join(stamp)).unwrap();
        let installed = fs::read(dir(&og).join(stamp)).unwrap();
        assert_eq!(installed, expected, "{stamp} differs from bash");
    }
    let (ta, tb) = (tree_of(&first), tree_of(&og));
    assert_eq!(ta, tb, "the trees, first fixture, og second");
    let installed_paths = ["DONE", "counts.jf", "loci.bed", "db"]
        .map(|name| dir(&og).join(name).to_string_lossy().into_owned());
    assert_eq!(table_paths("--locityper-data", &og.g), installed_paths);
    for path in installed_paths {
        assert!(
            Path::new(&path).exists(),
            "{path} is not there after the install"
        );
    }

    // A second run on each side's own tree, then on the other side's.
    for (who, side) in [
        ("first", &first),
        ("og", &og),
        ("first", &og),
        ("og", &first),
    ] {
        let (got, c) = run_on(who, &sr, "--locityper-data", side, &extra);
        assert_eq!(got.0, 0, "{who} on {}: {got:?}", side.g.display());
        assert!(
            got.1
                .contains("[OK] Locityper's database (step 53, 2 loci) already built: "),
            "{who}: {}",
            got.1
        );
        assert!(
            no_container_ran(&c),
            "{who} ran a container on a built database: {c:?}"
        );
    }
    assert_eq!(tree_of(&first), ta, "a rerun changed bash's tree");
    assert_eq!(tree_of(&og), tb, "a rerun changed og's tree");

    // DONE gone: each rebuilds the other's tree, from the counts and the
    // saved panel the other side left.
    for s in [&first, &og] {
        fs::remove_file(dir(s).join("DONE")).unwrap();
    }
    let a2 = run_on("og", &sr, "--locityper-data", &first, &extra);
    let b2 = run_on("first", &sr, "--locityper-data", &og, &extra);
    assert_eq!(a2.0, b2.0, "og on bash's tree first, bash on og's second");
    assert_eq!(a2.1, b2.1, "the engine calls, og on bash's tree first");
    assert_eq!(a2.0.0, 0, "{:?}", a2.0);
    assert!(
        a2.0.1.contains("sha256 matches); not read again."),
        "{}",
        a2.0.1
    );
    assert!(
        !a2.1
            .iter()
            .any(|c| c.contains("jellyfish") || c.contains("tabix -h")),
        "the rebuild counted k-mers or read the panel again: {:?}",
        a2.1
    );
    assert!(
        a2.1.iter().any(|c| c.contains("locityper target")),
        "{:?}",
        a2.1
    );
    assert_eq!(
        tree_of(&first),
        ta,
        "og's rebuild of bash's tree differs from bash's build"
    );
    assert_eq!(
        tree_of(&og),
        tb,
        "bash's rebuild of og's tree differs from og's build"
    );
    let _ = fs::remove_dir_all(&d);
}

/// jellyfish that exits 0 and writes no counts: bash and og stop the same
/// way, with mv's own message.
#[test]
fn counts_jellyfish_did_not_write_stop_both_sides_alike() {
    let d = scratch("locityper-empty");
    let fixture = d.join("fixture");
    let sr = standin_root(&d, &fixture);
    let loci = d.join("loci.bed");
    fs::write(&loci, "chr1\t0\t2\tL1\n").unwrap();
    let extra = [("LOCITYPER_LOCI", loci.to_string_lossy().into_owned())];
    let first = Side::new(&d, "first", true);
    let og = Side::new(&d, "og", true);
    let a = run_on("first", &sr, "--locityper-data", &first, &extra);
    let b = run_on("og", &sr, "--locityper-data", &og, &extra);
    assert_eq!(a.0, b.0, "what each said, first fixture, og second");
    assert_ne!(a.0.0, 0);
    assert!(
        // The host's mv words it: coreutils `cannot stat 'X'`, BSD `rename X to Y`.
        a.0.2.starts_with("mv: ") && a.0.2.contains("/counts.jf.part"),
        "{:?}",
        a.0.2
    );
    assert_eq!(a.1, b.1, "the engine calls, first fixture, og second");
    assert_eq!(
        tree_of(&first),
        tree_of(&og),
        "the trees, first fixture, og second"
    );
    let _ = fs::remove_dir_all(&d);
}

/// The BWA index through the fake engine: the same tree, messages and
/// calls on both sides, the table's five files there, and a rerun that
/// finds it.
#[test]
fn a_bwa_index_is_built_and_found() {
    let d = scratch("bwa");
    let first = Side::new(&d, "first", false);
    let og = Side::new(&d, "og", false);
    let a = run_on("first", &root(), "--bwa-index", &first, &[]);
    let b = run_on("og", &root(), "--bwa-index", &og, &[]);
    // The stage's random name, as ab.sh masks it.
    let stage = |v: Vec<String>| -> Vec<String> {
        v.into_iter()
            .map(|l| {
                let mut out = String::new();
                let mut rest = l.as_str();
                while let Some(i) = rest.find(".bwa-index.") {
                    let j = i + ".bwa-index.".len();
                    out.push_str(&rest[..j]);
                    out.push_str("STAGE");
                    rest = &rest[(j + 6).min(rest.len())..];
                }
                out.push_str(rest);
                out
            })
            .collect()
    };
    assert_eq!(a.0, b.0, "what each said, first fixture, og second");
    assert_eq!(a.0.0, 0, "{:?}", a.0);
    assert_eq!(
        stage(a.1.clone()),
        stage(b.1.clone()),
        "the engine calls, first fixture"
    );
    assert!(
        a.1.iter().any(|c| c.contains(" bwa index -p ")),
        "{:?}",
        a.1
    );
    assert_eq!(
        tree_of(&first),
        tree_of(&og),
        "the trees, first fixture, og second"
    );
    for s in [&first, &og] {
        for f in table_paths("--bwa-index", &s.g) {
            assert!(Path::new(&f).exists(), "{f} is not there after the install");
        }
    }
    for (who, side) in [("first", &og), ("og", &first)] {
        let (got, c) = run_on(who, &root(), "--bwa-index", side, &[]);
        assert_eq!(got.0, 0, "{who}: {got:?}");
        assert!(
            got.1.contains("[OK] Classic BWA index already present: "),
            "{who}: {}",
            got.1
        );
        assert!(no_container_ran(&c), "{c:?}");
    }
    let _ = fs::remove_dir_all(&d);
}

/// og moves the index's `.sa` last: when a move before it fails, the
/// reference has no `.sa`, so the index does not look complete.
#[test]
fn the_bwa_index_publishes_sa_last() {
    assert_eq!(tools::BWA_PUBLISH_ORDER.last(), Some(&"sa"));
    let mut sorted = tools::BWA_PUBLISH_ORDER;
    sorted.sort_unstable();
    let mut exts = tools::BWA_INDEX_EXTS;
    exts.sort_unstable();
    assert_eq!(
        sorted, exts,
        "the publish order moves the five files, each once"
    );
    // A folder no one may write where .pac goes: mv moves the file into
    // it, and that fails. Both sides stop there, and the reference has no
    // .sa, so the index does not look complete.
    let uid = Command::new("id").arg("-u").output().unwrap();
    if String::from_utf8_lossy(&uid.stdout).trim() == "0" {
        eprintln!("skipped: root writes into a folder of mode 500");
        return;
    }
    let d = scratch("bwa-order");
    let mut sides = Vec::new();
    for who in ["first", "og"] {
        let s = Side::new(&d, who, false);
        let reference = s.g.join("reference/GRCh38_no_alt_analysis_set.fasta");
        let with = |e: &str| PathBuf::from(format!("{}.{e}", reference.display()));
        fs::create_dir_all(with("pac")).unwrap();
        fs::set_permissions(with("pac"), fs::Permissions::from_mode(0o500)).unwrap();
        let (got, _) = run_on(who, &root(), "--bwa-index", &s, &[]);
        fs::set_permissions(with("pac"), fs::Permissions::from_mode(0o700)).unwrap();
        assert_eq!(got.0, 1, "{who}: {got:?}");
        for e in ["amb", "ann", "bwt"] {
            assert!(with(e).is_file(), "{who}: .{e} was not moved before .pac");
        }
        assert!(
            !with("sa").exists(),
            "{who}: .sa was published before a move that failed"
        );
        sides.push(got);
    }
    let strip = |s: &str| -> String {
        s.lines()
            .map(|l| match l.find(".bwa-index.") {
                Some(i) => format!("{}STAGE{}", &l[..i + 11], &l[(i + 17).min(l.len())..]),
                None => l.to_owned(),
            })
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(sides[0].0, sides[1].0);
    assert_eq!(sides[0].1, sides[1].1, "what each said, first fixture");
    assert_eq!(
        strip(&sides[0].2),
        strip(&sides[1].2),
        "mv's message, first fixture"
    );
    let _ = fs::remove_dir_all(&d);
}

/// Cyrius through the fake engine's pip: the same tree, messages and calls
/// on both sides, INSTALLED where the table says, and a rerun that finds it.
#[test]
fn cyrius_is_installed_and_found() {
    let d = scratch("cyrius");
    let first = Side::new(&d, "first", false);
    let og = Side::new(&d, "og", false);
    let a = run_on("first", &root(), "--cyrius", &first, &[]);
    let b = run_on("og", &root(), "--cyrius", &og, &[]);
    assert_eq!(a.0, b.0, "what each said, first fixture, og second");
    assert_eq!(a.0.0, 0, "{:?}", a.0);
    assert_eq!(a.1, b.1, "the engine calls, first fixture, og second");
    assert!(a.1.iter().any(|c| c.contains(" pip install ")), "{:?}", a.1);
    assert_eq!(
        tree_of(&first),
        tree_of(&og),
        "the trees, first fixture, og second"
    );
    for s in [&first, &og] {
        let paths = table_paths("--cyrius", &s.g);
        assert_eq!(
            paths,
            [format!(
                "{}/tools/cyrius-{}/INSTALLED",
                s.g.display(),
                pin("CYRIUS_VERSION")
            )]
        );
        for f in paths {
            assert!(Path::new(&f).exists(), "{f} is not there after the install");
        }
    }
    for (who, side) in [("first", &og), ("og", &first)] {
        let (got, c) = run_on(who, &root(), "--cyrius", side, &[]);
        assert_eq!(got.0, 0, "{who}: {got:?}");
        assert!(got.1.contains(") already installed: "), "{who}: {}", got.1);
        assert!(no_container_ran(&c), "{c:?}");
    }
    let _ = fs::remove_dir_all(&d);
}

// --- paths ---------------------------------------------------------------------------

#[test]
fn the_masked_reference_lies_beside_its_source() {
    let url = "https://example.invalid/x/GCA_exclusions.bed";
    assert_eq!(
        tools::masked_paths("/g/reference/GRCh38_no_alt_analysis_set.fasta", url),
        (
            "/g/reference/GRCh38_no_alt_analysis_set_maskedGRC.fasta".to_owned(),
            "/g/reference/GRCh38_no_alt_analysis_set_maskedGRC.dict".to_owned(),
            "/g/reference/GCA_exclusions.bed".to_owned(),
        )
    );
    // `${src%.*}` cuts at the last '.', even one in a folder name.
    assert_eq!(
        tools::masked_paths("/g/ref.d/chr21", url).0,
        "/g/ref_maskedGRC.fasta"
    );
}

// --- what the table says the built installers install -------------------------------

/// The installed paths components.rs gives FLAG, under /g with the
/// default reference.
fn table_paths(flag: &str, g: &Path) -> Vec<String> {
    let gs = g.to_string_lossy().into_owned();
    let ctx = og_setup::fetch::Ctx::new(
        &root(),
        Box::new(move |k| (k == "GENOME_DIR").then(|| gs.clone())),
    )
    .unwrap();
    let reference = g.join("reference/GRCh38_no_alt_analysis_set.fasta");
    og_setup::components::by_flag(flag)
        .unwrap()
        .installed_paths(&ctx, g, &reference)
        .unwrap()
        .into_iter()
        .map(|p| p.to_string_lossy().into_owned())
        .collect()
}

/// No download writes what these installers install (tests/core.rs leaves
/// them out for that), so the table's paths are tied here to the files
/// each installer writes: the names its own code builds, or the files a
/// whole run left.
#[test]
fn the_built_installers_name_the_files_they_write() {
    let g = Path::new("/g");
    let reference = "/g/reference/GRCh38_no_alt_analysis_set.fasta";
    // --masked-reference: the masked FASTA, its .fai and its .dict.
    let (dest, dict, _) = tools::masked_paths(reference, &pin("GRC_EXCLUSIONS_URL"));
    assert_eq!(
        table_paths("--masked-reference", g),
        [dest.clone(), format!("{dest}.fai"), dict]
    );
    // --megane-kmers: the .mk where megane_kmers_path puts it, and its .mi.
    let mk = tools::megane_kmers_path(reference, None, "/g");
    let mi = format!("{}.mi", mk.strip_suffix(".mk").unwrap());
    assert_eq!(table_paths("--megane-kmers", g), [mk, mi]);
    // --bwa-index: the five files an index needs to count as there.
    let bwa: Vec<String> = tools::BWA_INDEX_EXTS
        .iter()
        .map(|e| format!("{reference}.{e}"))
        .collect();
    assert_eq!(table_paths("--bwa-index", g), bwa);
    // --pypgx-data: the bundle a run at the pinned tag leaves, on both sides.
    let d = scratch("pypgx-table");
    for ((code, _, err), g) in pypgx_both(&d, &pin("PYPGX_BUNDLE_COMMIT"), &|_| {}) {
        assert_eq!(code, 0, "{err}");
        for f in table_paths("--pypgx-data", &g) {
            assert!(Path::new(&f).exists(), "{f} is not there after the install");
        }
    }
}
