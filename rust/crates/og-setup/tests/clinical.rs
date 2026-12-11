//! og's clinical installers (install/clinical.rs) against the bash they
//! replace: clinical_disk_ok runs from scripts/lib/common.sh's own text with the
//! same inputs and compares byte for byte; install_vep_cache and
//! install_pcgr_bundle run on small archives served from file:// URLs.
//!
//! The bash side runs from this checkout; each test that reads common.sh's
//! text goes once setup's bash is gone.

use og_setup::disk::{self, Probe};
use og_setup::fetch::{Kind, digest};
use og_setup::install::{Run, Vars, clinical};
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
    let d = std::env::temp_dir().join(format!("og-setup-clinical-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

/// The text of shell function NAME in scripts/lib/common.sh.
fn run_for(genome: &Path, downloads: &Path, keep_downloads: bool) -> Run {
    run_for_in(&root(), genome, downloads, keep_downloads)
}

fn run_for_in(root: &Path, genome: &Path, downloads: &Path, keep_downloads: bool) -> Run {
    let mut m = BTreeMap::new();
    m.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    m.insert(
        "OG_DOWNLOADS".to_owned(),
        downloads.to_string_lossy().into_owned(),
    );
    m.insert("FETCH_TRIES".to_owned(), "1".to_owned());
    m.insert("FETCH_WAIT".to_owned(), "0".to_owned());
    let mut err = Vec::new();
    Run::new(
        root,
        Vars::from_map(m),
        "./scripts/setup.sh",
        &genome.to_string_lossy(),
        keep_downloads,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new exited {c}: {}", String::from_utf8_lossy(&err)))
}

// --- clinical_disk_ok ---------------------------------------------------------

/// What the fake df and du of the bash side print.
struct Fixed(Option<String>, Option<String>);

impl Probe for Fixed {
    fn free_kib(&self, _: &Path) -> Option<String> {
        self.0.clone()
    }
    fn used_kib(&self, _: &Path) -> Option<String> {
        self.1.clone()
    }
}

/// og's and bash's clinical_disk_ok on one disk: status and stdout, with
/// free KiB FREE (None: df prints nothing usable), an archive.part whose
/// allocated KiB is USED (None: no partial download).
fn tgz(src: &Path, names: &[&str], out: &Path) {
    let s = Command::new("tar")
        .arg("-czf")
        .arg(out)
        .arg("-C")
        .arg(src)
        .args(names)
        .status()
        .unwrap();
    assert!(s.success());
}

/// A VEP cache tarball holding homo_sapiens/TOP (with info.txt unless
/// NO_INFO), served at file://SERVED/NAME with its CHECKSUMS beside it:
/// (url, sums url).
fn served_cache(served: &Path, name: &str, top: &str, no_info: bool) -> (String, String) {
    let src = served.join(format!("src-{name}"));
    let c = src.join("homo_sapiens").join(top);
    fs::create_dir_all(c.join("1")).unwrap();
    fs::write(c.join("1/all_vars.gz"), b"fake cache\n").unwrap();
    if !no_info {
        fs::write(c.join("info.txt"), b"species homo_sapiens\n").unwrap();
    }
    let tar = served.join(name);
    tgz(&src, &["homo_sapiens"], &tar);
    let sum = digest(Kind::Sum, &tar).unwrap();
    fs::write(served.join("CHECKSUMS"), format!("{sum} 1 {name}\n")).unwrap();
    (
        format!("file://{}", tar.display()),
        format!("file://{}", served.join("CHECKSUMS").display()),
    )
}

fn staging_left(dir: &Path) -> Vec<String> {
    fs::read_dir(dir)
        .map(|rd| {
            rd.flatten()
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.starts_with(".extract."))
                .collect()
        })
        .unwrap_or_default()
}

#[test]
fn a_cache_is_unpacked_checked_and_moved_into_place() {
    let d = scratch("cache");
    let served = d.join("served");
    fs::create_dir_all(&served).unwrap();
    let name = "homo_sapiens_vep_116_GRCh38.tar.gz";
    let (url, sums) = served_cache(&served, name, "116_GRCh38", false);
    let g = d.join("g");
    let dir = format!("{}/vep_cache", g.display());
    fs::create_dir_all(format!("{dir}/.extract.old/x")).unwrap();
    let dl = d.join("dl");
    let tarball = format!("{}/{name}", dl.display());
    let r = run_for(&g, &dl, true);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert!(
        clinical::install_cache_from(&r, &dir, "116", &url, &tarball, &sums, &mut out, &mut err),
        "{}",
        String::from_utf8_lossy(&err)
    );
    let fin = format!("{dir}/homo_sapiens/116_GRCh38");
    assert!(Path::new(&format!("{fin}/info.txt")).is_file());
    assert!(Path::new(&format!("{fin}/1/all_vars.gz")).is_file());
    assert!(
        staging_left(Path::new(&dir)).is_empty(),
        "the staging folders are gone"
    );
    assert!(staging_left(&Path::new(&dir).join("homo_sapiens")).is_empty());
    assert!(
        Path::new(&tarball).is_file(),
        "the checked tarball stays in the downloads folder"
    );
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!("  Extracting {name}...\n")
    );
    // Again: nothing to do, and the same line as bash.
    let mut out = Vec::new();
    assert!(clinical::install_cache_from(
        &r, &dir, "116", &url, &tarball, &sums, &mut out, &mut err
    ));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "[OK] VEP 116 cache already present.\n"
    );
    // SETUP_KEEP_DOWNLOADS=false deletes the tarball once installed.
    fs::remove_dir_all(format!("{dir}/homo_sapiens")).unwrap();
    let r = run_for(&g, &dl, false);
    let mut out = Vec::new();
    assert!(clinical::install_cache_from(
        &r, &dir, "116", &url, &tarball, &sums, &mut out, &mut err
    ));
    assert!(!Path::new(&tarball).exists());
    assert!(String::from_utf8(out).unwrap().ends_with(&format!(
        "  Deleted the raw download {tarball} (SETUP_KEEP_DOWNLOADS=false).\n"
    )));
    let _ = fs::remove_dir_all(&d);
}

/// A tarball whose top folder is another release, or that has no
/// info.txt, is refused: nothing is moved into place and the staging
/// folder goes.
#[test]
fn a_tarball_of_another_layout_is_refused() {
    for (case, top, no_info) in [
        ("other-release", "115_GRCh38", false),
        ("no-info", "116_GRCh38", true),
    ] {
        let d = scratch(case);
        let served = d.join("served");
        fs::create_dir_all(&served).unwrap();
        let name = "homo_sapiens_vep_116_GRCh38.tar.gz";
        let (url, sums) = served_cache(&served, name, top, no_info);
        let g = d.join("g");
        let dir = format!("{}/vep_cache", g.display());
        let tarball = format!("{}/dl/{name}", d.display());
        let r = run_for(&g, &d.join("dl"), true);
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert!(!clinical::install_cache_from(
            &r, &dir, "116", &url, &tarball, &sums, &mut out, &mut err
        ));
        assert!(
            !Path::new(&format!("{dir}/homo_sapiens/116_GRCh38")).exists(),
            "{case}: moved into place"
        );
        assert!(
            !Path::new(&format!("{dir}/homo_sapiens/115_GRCh38")).exists(),
            "{case}: moved into place"
        );
        assert!(
            staging_left(Path::new(&dir)).is_empty(),
            "{case}: staging left"
        );
        assert!(
            staging_left(&Path::new(&dir).join("homo_sapiens")).is_empty(),
            "{case}: staging left under homo_sapiens"
        );
        assert!(
            String::from_utf8_lossy(&err).contains(&format!(
                "ERROR: could not unpack {tarball} into a 116_GRCh38 cache.\n"
            )),
            "{case}: {}",
            String::from_utf8_lossy(&err)
        );
        let _ = fs::remove_dir_all(&d);
    }
}

/// A cache folder there without info.txt stops with bash's message, before
/// any download.
#[test]
fn a_cache_folder_without_info_txt_stops() {
    let d = scratch("noinfo");
    let g = d.join("g");
    let dir = format!("{}/vep_cache", g.display());
    let fin = format!("{dir}/homo_sapiens/116_GRCh38");
    fs::create_dir_all(&fin).unwrap();
    let dl = d.join("dl");
    let r = run_for(&g, &dl, true);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let tarball = format!("{}/x.tar.gz", dl.display());
    assert!(!clinical::install_cache_from(
        &r,
        &dir,
        "116",
        "file:///nonexistent/x.tar.gz",
        &tarball,
        "file:///nonexistent/CHECKSUMS",
        &mut out,
        &mut err
    ));
    assert_eq!(
        String::from_utf8(err).unwrap(),
        format!(
            "ERROR: {fin} exists but has no info.txt (an interrupted extraction?).\n  Remove it and run again.\n"
        )
    );
    assert!(out.is_empty());
    assert!(!dl.exists(), "nothing was downloaded");
    let _ = fs::remove_dir_all(&d);
}

/// The PCGR bundle: checked by sha256, unpacked, the staging folder becomes
/// the bundle; a tarball without data/grch38, or a bundle folder already
/// there without data, is refused.
#[test]
fn the_pcgr_bundle_is_checked_and_moved_into_place() {
    let d = scratch("pcgr");
    let src = d.join("src");
    fs::create_dir_all(src.join("data/grch38")).unwrap();
    fs::write(src.join("data/grch38/README"), b"bundle\n").unwrap();
    let tar = d.join("pcgr.tgz");
    tgz(&src, &["data"], &tar);
    let sha = digest(Kind::Sha256, &tar).unwrap();
    let url = format!("file://{}", tar.display());
    let g = d.join("g");
    let dir = format!("{}/pcgr_data", g.display());
    let tarball = format!("{}/dl/pcgr.tgz", d.display());
    let r = run_for(&g, &d.join("dl"), true);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert!(
        clinical::install_bundle_from(
            &r, &dir, "20260620", &url, &tarball, &sha, &mut out, &mut err
        ),
        "{}",
        String::from_utf8_lossy(&err)
    );
    assert!(Path::new(&format!("{dir}/20260620/data/grch38/README")).is_file());
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "[OK] PCGR/CPSR 20260620 bundle installed.\n"
    );
    assert!(staging_left(Path::new(&dir)).is_empty());
    // A bundle folder without data is never taken for a bundle.
    fs::remove_dir_all(format!("{dir}/20260620/data")).unwrap();
    let mut err = Vec::new();
    assert!(!clinical::install_bundle_from(
        &r,
        &dir,
        "20260620",
        &url,
        &tarball,
        &sha,
        &mut Vec::new(),
        &mut err
    ));
    // Partial destination is refused before any fetch or extraction.
    assert_eq!(
        String::from_utf8(err).unwrap(),
        format!("ERROR: {dir}/20260620 exists without data/grch38; remove it and retry.\n")
    );
    assert!(staging_left(Path::new(&dir)).is_empty());
    // A tarball without data/grch38 is refused.
    let src2 = d.join("src2");
    fs::create_dir_all(src2.join("data/grch37")).unwrap();
    fs::write(src2.join("data/grch37/README"), b"x\n").unwrap();
    let tar2 = d.join("pcgr2.tgz");
    tgz(&src2, &["data"], &tar2);
    let sha2 = digest(Kind::Sha256, &tar2).unwrap();
    fs::remove_dir_all(format!("{dir}/20260620")).unwrap();
    let tarball2 = format!("{}/dl/pcgr2.tgz", d.display());
    let mut err = Vec::new();
    assert!(!clinical::install_bundle_from(
        &r,
        &dir,
        "20260620",
        &format!("file://{}", tar2.display()),
        &tarball2,
        &sha2,
        &mut Vec::new(),
        &mut err
    ));
    assert!(String::from_utf8_lossy(&err).contains(&format!(
        "ERROR: could not unpack {tarball2} into PCGR data/grch38."
    )));
    assert!(!Path::new(&format!("{dir}/20260620")).exists());
    assert!(staging_left(Path::new(&dir)).is_empty());
    let _ = fs::remove_dir_all(&d);
}

/// A bundle already in place is reported and nothing is fetched: setup.sh
/// --clinical-data on an install that has it. The downloads folder is
/// read-only, so a download attempt fails at its first write and the test
/// stays offline, whatever fetch does.
#[test]
fn a_bundle_already_in_place_is_kept_without_a_download() {
    let d = scratch("pcgr-present");
    let dl = d.join("dl");
    fs::create_dir_all(&dl).unwrap();
    let g = d.join("g");
    let r = run_for(&g, &dl, true);
    let bundle = r.version("PCGR_DATA_BUNDLE");
    let dir = format!("{}/pcgr_data", g.display());
    fs::create_dir_all(format!("{dir}/{bundle}/data/grch38")).unwrap();
    fs::set_permissions(&dl, fs::Permissions::from_mode(0o555)).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let ok = clinical::install_pcgr_bundle(&r, &dir, &mut out, &mut err);
    fs::set_permissions(&dl, fs::Permissions::from_mode(0o755)).unwrap();
    assert!(ok, "{}", String::from_utf8_lossy(&err));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!("[OK] PCGR/CPSR {bundle} bundle already present.\n")
    );
    assert!(err.is_empty(), "{}", String::from_utf8_lossy(&err));
    assert_eq!(fs::read_dir(&dl).unwrap().count(), 0);
    let _ = fs::remove_dir_all(&d);
}

/// `og setup install --part` takes the three helpers' arguments only.
#[test]
fn the_part_forms_are_checked() {
    for bad in [
        vec!["--part"],
        vec!["--part", "vep-cache", "dir"],
        vec!["--part", "disk-ok", "dir", "56"],
        vec!["--part", "pcgr-bundle"],
        vec!["--part", "nope", "x"],
    ] {
        let args: Vec<String> = bad.iter().map(|s| (*s).to_owned()).collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(
            clinical::part_cli(&args, &mut out, &mut err),
            Some(2),
            "{bad:?}"
        );
        assert!(String::from_utf8_lossy(&err).starts_with("usage: og setup install --part"));
    }
    let args: Vec<String> = ["--kir-data", "/g"]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
    assert_eq!(
        clinical::part_cli(&args, &mut Vec::new(), &mut Vec::new()),
        None
    );
}

#[test]
fn vep_disk_check_probes_homo_sapiens_when_present() {
    use std::cell::RefCell;
    struct Spy(RefCell<Option<PathBuf>>);
    impl Probe for Spy {
        fn free_kib(&self, dir: &Path) -> Option<String> {
            *self.0.borrow_mut() = Some(dir.to_path_buf());
            Some(((56 + 5) * 1_048_576).to_string())
        }
        fn used_kib(&self, _: &Path) -> Option<String> {
            None
        }
    }

    let d = scratch("disk-probe-hs");
    let vep = d.join("vep_cache");
    let hs = vep.join("homo_sapiens");
    let stale_stage = hs.join(".extract.stale1");
    fs::create_dir_all(&stale_stage).unwrap();
    fs::write(stale_stage.join("partial"), b"x").unwrap();

    let spy = Spy(RefCell::new(None));
    let mut out = Vec::new();
    assert!(disk::clinical_disk_ok(
        &spy,
        &vep,
        56,
        "VEP 116 cache",
        None,
        "/g",
        &mut out
    ));
    assert_eq!(
        spy.0.borrow().as_deref(),
        Some(hs.as_path()),
        "clinical_disk_ok must probe vep_cache/homo_sapiens when it exists"
    );
    assert!(
        !stale_stage.exists(),
        "stale staging dir under vep_cache/homo_sapiens must be reclaimed"
    );
    let _ = fs::remove_dir_all(&d);
}

/// A concurrent clinical_disk_ok must wait on the clinical lock and never
/// delete a live staging directory while another run holds it.
#[test]
fn clinical_lock_serializes_cleanup_against_live_stage() {
    let d = scratch("lock-stage");
    let vep = d.join("vep_cache");
    let hs = vep.join("homo_sapiens");
    let live_outer = vep.join(".extract.live01");
    let live_inner = hs.join(".extract.live02");
    fs::create_dir_all(&live_outer).unwrap();
    fs::create_dir_all(&live_inner).unwrap();
    fs::write(live_outer.join("keep"), b"1").unwrap();
    fs::write(live_inner.join("keep"), b"2").unwrap();

    let held = og_setup::lock::acquire(&vep.join(".setup.lock"), &mut Vec::new()).unwrap();
    let vep_clone = vep.clone();
    let t = std::thread::spawn(move || {
        let mut out = Vec::new();
        disk::clinical_disk_ok(
            &Fixed(Some(((56 + 5) * 1_048_576).to_string()), None),
            &vep_clone,
            56,
            "VEP 116 cache",
            None,
            "/g",
            &mut out,
        )
    });
    std::thread::sleep(std::time::Duration::from_millis(400));
    assert!(
        live_outer.join("keep").is_file(),
        "live outer stage was deleted while lock was held"
    );
    assert!(
        live_inner.join("keep").is_file(),
        "live inner stage was deleted while lock was held"
    );
    drop(held);
    assert!(t.join().unwrap());
    assert!(
        !live_outer.exists(),
        "outer stage should be cleaned after lock release"
    );
    assert!(
        !live_inner.exists(),
        "inner stage should be cleaned after lock release"
    );
    let _ = fs::remove_dir_all(&d);
}

fn shared_archive_install(d: &Path, genome: &str, pcgr: bool, keep_downloads: bool) -> bool {
    let genome = d.join(genome);
    let downloads = d.join("downloads");
    let r = run_for_in(d, &genome, &downloads, keep_downloads);
    let archive = downloads.join("fixture.tar.gz");
    let url = format!("file://{}/unavailable/fixture.tar.gz", d.display());
    let mut out = std::io::stdout();
    let mut err = std::io::stderr();
    if pcgr {
        let sha = fs::read_to_string(d.join("sha256")).unwrap();
        clinical::install_bundle_from(
            &r,
            &genome.join("pcgr_data").to_string_lossy(),
            "20260620",
            &url,
            &archive.to_string_lossy(),
            &sha,
            &mut out,
            &mut err,
        )
    } else {
        clinical::install_cache_from(
            &r,
            &genome.join("vep_cache").to_string_lossy(),
            "116",
            &url,
            &archive.to_string_lossy(),
            &format!("file://{}/CHECKSUMS", d.display()),
            &mut out,
            &mut err,
        )
    }
}

#[test]
fn ready_install_leaves_vep_archive_of_live_extractor_alone() {
    ready_install_leaves_archive_of_live_extractor_alone(
        "ready_install_leaves_vep_archive_of_live_extractor_alone",
        false,
        "vep_cache/homo_sapiens/116_GRCh38/info.txt",
    );
}

#[test]
fn ready_install_leaves_pcgr_archive_of_live_extractor_alone() {
    ready_install_leaves_archive_of_live_extractor_alone(
        "ready_install_leaves_pcgr_archive_of_live_extractor_alone",
        true,
        "pcgr_data/20260620/data/grch38/fixture.txt",
    );
}

fn ready_install_leaves_archive_of_live_extractor_alone(test: &str, pcgr: bool, output: &str) {
    use std::time::{Duration, Instant};

    if let Some(d) = std::env::var_os("OG_CLINICAL_TEST_FIXTURE") {
        let ok = shared_archive_install(Path::new(&d), "new", pcgr, !pcgr);
        std::process::exit(i32::from(!ok));
    }

    let kind = if pcgr { "pcgr" } else { "vep" };
    let d = scratch(test);
    let src = d.join("src");
    let data = src.join(if pcgr {
        "data/grch38/fixture.txt"
    } else {
        "homo_sapiens/116_GRCh38/info.txt"
    });
    fs::create_dir_all(data.parent().unwrap()).unwrap();
    fs::write(&data, b"synthetic cache").unwrap();
    let already = d.join("already").join(output);
    fs::create_dir_all(already.parent().unwrap()).unwrap();
    fs::write(&already, b"already installed").unwrap();
    let downloads = d.join("downloads");
    fs::create_dir_all(&downloads).unwrap();
    let archive = downloads.join("fixture.tar.gz");
    tgz(
        &src,
        &[if pcgr { "data" } else { "homo_sapiens" }],
        &archive,
    );
    fs::write(
        d.join("CHECKSUMS"),
        format!(
            "{} 1 fixture.tar.gz\n",
            digest(Kind::Sum, &archive).unwrap()
        ),
    )
    .unwrap();
    fs::write(d.join("sha256"), digest(Kind::Sha256, &archive).unwrap()).unwrap();

    fixture_tool(
        &d,
        "tar",
        r#"#!/bin/sh
set -eu
d=$OG_CLINICAL_TEST_FIXTURE
: > "$d/extracting"
i=0
while [ ! -f "$d/release" ] && [ "$i" -lt 200 ]; do
    i=$((i + 1))
    sleep 0.05
done
[ -f "$d/release" ] || exit 1
exec /usr/bin/tar "$@"
"#,
    );
    let mut installer = clinical_child(test, &d).spawn().unwrap();
    let deadline = Instant::now() + Duration::from_secs(8);
    while !d.join("extracting").exists() && Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(10));
    }
    let extracting = d.join("extracting").exists();
    let lock = fs::File::options()
        .write(true)
        .open(downloads.join(".fixture.tar.gz.lock"))
        .unwrap();
    let lock_held = match lock.try_lock() {
        Ok(()) => {
            lock.unlock().unwrap();
            false
        }
        Err(fs::TryLockError::WouldBlock) => true,
        Err(e) => panic!("{e}"),
    };
    let other = d.join("other");
    fs::create_dir_all(other.join("downloads")).unwrap();
    fs::copy(&archive, other.join("downloads/fixture.tar.gz")).unwrap();
    for filename in ["CHECKSUMS", "sha256"] {
        fs::copy(d.join(filename), other.join(filename)).unwrap();
    }
    let independent = shared_archive_install(&other, "new", pcgr, true);
    let part = downloads.join("fixture.tar.gz.part");
    fs::write(&part, b"synthetic partial").unwrap();
    let ready = shared_archive_install(&d, "already", pcgr, false);
    let preserved = archive.is_file() && part.is_file();
    fs::write(d.join("release"), "").unwrap();
    let installed = installer.wait().unwrap().success();
    let contents = fs::read(d.join("new").join(output));
    let still_kept = archive.is_file() && part.is_file();
    let removed = !archive.exists() && !part.exists();
    fs::remove_dir_all(&d).unwrap();

    assert!(extracting, "{kind}: tar never reached the open boundary");
    assert!(ready && preserved, "{kind}: ready run removed shared input");
    assert!(installed, "{kind}: fresh installer failed");
    assert!(
        independent,
        "{kind}: a different downloads directory failed"
    );
    assert!(
        lock_held,
        "{kind}: archive lock was released before tar opened"
    );
    assert_eq!(contents.unwrap(), b"synthetic cache", "{kind}");
    if pcgr {
        assert!(removed, "{kind}: the publisher did not clean its archive");
    } else {
        assert!(still_kept, "{kind}: the publisher did not keep its archive");
    }
}

#[test]
fn a_downloads_alias_does_not_adopt_an_archive_from_itself() {
    let d = scratch("downloads-alias");
    let genome = d.join("new");
    let cache = genome.join("vep_cache");
    fs::create_dir_all(&cache).unwrap();
    let downloads = d.join("downloads");
    std::os::unix::fs::symlink(&cache, &downloads).unwrap();
    let (url, _) = served_cache(&d, "fixture.tar.gz", "116_GRCh38", false);
    fs::rename(
        url.strip_prefix("file://").unwrap(),
        downloads.join("fixture.tar.gz"),
    )
    .unwrap();

    let installed = shared_archive_install(&d, "new", false, true);
    let kept = downloads.join("fixture.tar.gz").is_file();
    let ready = cache.join("homo_sapiens/116_GRCh38/info.txt").is_file();
    fs::remove_dir_all(&d).unwrap();
    assert!(installed && kept && ready, "adoption deleted its own input");
}

#[test]
fn a_read_only_download_is_installed_and_cleanup_failure_is_reported() {
    use std::os::unix::process::CommandExt;

    const NAME: &str = "a_read_only_download_is_installed_and_cleanup_failure_is_reported";
    if let Some(d) = std::env::var_os("OG_CLINICAL_TEST_FIXTURE") {
        let ok = shared_archive_install(Path::new(&d), "new", false, false);
        std::process::exit(i32::from(!ok));
    }

    let d = scratch("archive-read-only");
    let downloads = d.join("downloads");
    let genome = d.join("new");
    fs::create_dir_all(&downloads).unwrap();
    fs::create_dir_all(&genome).unwrap();
    let (url, _) = served_cache(&d, "fixture.tar.gz", "116_GRCh38", false);
    let archive = downloads.join("fixture.tar.gz");
    fs::rename(url.strip_prefix("file://").unwrap(), &archive).unwrap();

    for (path, mode) in [
        (d.clone(), 0o755),
        (downloads.clone(), 0o555),
        (genome.clone(), 0o777),
        (archive.clone(), 0o444),
        (d.join("CHECKSUMS"), 0o444),
    ] {
        fs::set_permissions(path, fs::Permissions::from_mode(mode)).unwrap();
    }
    let unprivileged = rustix::process::geteuid().is_root();
    let exe = std::env::current_exe().unwrap();
    let exe = if unprivileged {
        // A root-only build directory must not prevent the child from
        // starting under the unprivileged UID used to prove read-only I/O.
        let accessible = d.join("clinical-test");
        fs::copy(&exe, &accessible).unwrap();
        fs::set_permissions(&accessible, fs::Permissions::from_mode(0o755)).unwrap();
        accessible
    } else {
        exe
    };
    let mut child = Command::new(exe);
    child
        .args(["--exact", NAME])
        .env("OG_CLINICAL_TEST_FIXTURE", &d)
        .current_dir(&d);
    if unprivileged {
        child.uid(65534).gid(65534);
    }
    let result = child.output().unwrap();
    let ready = genome
        .join("vep_cache/homo_sapiens/116_GRCh38/info.txt")
        .is_file();
    let kept = archive.is_file();
    fs::set_permissions(&downloads, fs::Permissions::from_mode(0o755)).unwrap();
    fs::remove_dir_all(d).unwrap();

    assert!(ready && kept, "{}", String::from_utf8_lossy(&result.stderr));
    assert_eq!(result.status.code(), Some(1));
    let warning = String::from_utf8_lossy(&result.stderr);
    assert!(
        warning.contains("clinical data is installed, but cleanup"),
        "{warning}"
    );
    assert!(
        warning.contains("Once installs using this downloads folder finish"),
        "{warning}"
    );
}

/// An empty pcgr_data/<bundle>/data (without data/grch38) must NOT count as
/// installed: install_pcgr_bundle refuses it with a recovery message without
/// downloading, and clinical_data exits 1 and records it as missing.
#[test]
fn empty_pcgr_data_dir_is_refused_as_partial() {
    let d = scratch("pcgr-partial");
    let dl = d.join("dl");
    fs::create_dir_all(&dl).unwrap();
    let g = d.join("g");
    let r = run_for(&g, &dl, true);
    let bundle = r.version("PCGR_DATA_BUNDLE");
    let pdir = format!("{}/pcgr_data", g.display());
    fs::create_dir_all(format!("{pdir}/{bundle}/data")).unwrap();

    // Also plant VEP 116 and VEP 115 info.txt so clinical_data only acts on PCGR.
    for rel in [
        r.version("VEP_CACHE_RELEASE"),
        r.version("PCGR_VEP_CACHE_RELEASE"),
    ] {
        let vdir = g.join(format!("vep_cache/homo_sapiens/{rel}_GRCh38"));
        fs::create_dir_all(&vdir).unwrap();
        fs::write(vdir.join("info.txt"), b"ok\n").unwrap();
    }

    fs::set_permissions(&dl, fs::Permissions::from_mode(0o555)).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let ok = clinical::install_pcgr_bundle(&r, &pdir, &mut out, &mut err);
    assert!(
        !ok,
        "empty pcgr_data/{bundle}/data must not count as installed"
    );
    let err_s = String::from_utf8_lossy(&err);
    assert!(
        err_s.contains(&format!("{pdir}/{bundle}")) && err_s.contains("remove it and retry"),
        "expected recovery message on stderr, got: {err_s:?}"
    );
    assert!(
        !String::from_utf8_lossy(&out).contains("already present"),
        "must not claim already present"
    );

    let mut missing = og_setup::install::Missing::default();
    let (mut out2, mut err2) = (Vec::new(), Vec::new());
    let rc = clinical::clinical_data(&r, &mut missing, &mut out2, &mut err2);
    fs::set_permissions(&dl, fs::Permissions::from_mode(0o755)).unwrap();
    assert_eq!(rc, 1, "clinical_data must exit 1 on partial pcgr_data");
    assert!(
        !missing.is_empty(),
        "clinical_data must record partial PCGR bundle as missing"
    );
    assert_eq!(
        fs::read_dir(&dl).unwrap().count(),
        0,
        "nothing should be downloaded"
    );
    let _ = fs::remove_dir_all(&d);
}

/// The sha256 of each bash reference function clinical.rs and disk.rs were
/// ported from. A change to one of them in common.sh or setup.sh must be
/// ported to Rust before updating its sha256 here.
#[test]
fn atomic_publish_refuses_cross_fs_and_stages_under_homo_sapiens() {
    use std::os::unix::fs::MetadataExt;

    const NAME: &str = "atomic_publish_refuses_cross_fs_and_stages_under_homo_sapiens";
    if let Some(d) = std::env::var_os("OG_CLINICAL_TEST_FIXTURE") {
        std::process::exit(i32::from(!install_test_cache(Path::new(&d))));
    }
    check_atomic_publish_collision(NAME);

    let d = scratch("atomic-pub");
    // Always check: rename_atomic refuses an existing non-empty destination.
    let src = d.join("src");
    let dst = d.join("dst");
    fs::create_dir_all(&src).unwrap();
    fs::create_dir_all(&dst).unwrap();
    fs::write(src.join("info.txt"), b"ok\n").unwrap();
    fs::write(dst.join("existing"), b"keep\n").unwrap();
    let mut err = Vec::new();
    assert!(!og_setup::install::keep::rename_atomic(
        &src.to_string_lossy(),
        &dst.to_string_lossy(),
        &mut err
    ));
    assert!(
        String::from_utf8_lossy(&err).contains("ERROR: cannot publish"),
        "expected publish error, got: {}",
        String::from_utf8_lossy(&err)
    );
    assert!(dst.join("existing").is_file());
    assert!(!dst.join("info.txt").exists());

    // Cross-filesystem check: use OG_TEST_OTHER_FS when given, or /dev/shm
    // when it is on a different device than scratch (true on Linux).
    let d_dev = fs::metadata(&d).unwrap().dev();
    let other_root = std::env::var_os("OG_TEST_OTHER_FS")
        .map(PathBuf::from)
        .or_else(|| {
            let shm = PathBuf::from("/dev/shm");
            fs::metadata(&shm)
                .ok()
                .filter(|m| m.dev() != d_dev)
                .map(|_| shm)
        });
    if let Some(other_root) = other_root {
        let other = other_root.join(format!("og-setup-twofs-{}", std::process::id()));
        let _ = fs::remove_dir_all(&other);
        fs::create_dir_all(&other).unwrap();
        assert_ne!(
            fs::metadata(&other).unwrap().dev(),
            d_dev,
            "cross-fs test requires two distinct filesystems"
        );

        // 1. rename_atomic across filesystems refuses with EXDEV and leaves dest absent.
        let xdst = other.join("xdev-dst");
        let mut xerr = Vec::new();
        assert!(!og_setup::install::keep::rename_atomic(
            &src.to_string_lossy(),
            &xdst.to_string_lossy(),
            &mut xerr
        ));
        let xerr_s = String::from_utf8_lossy(&xerr);
        assert!(
            xerr_s.contains("atomically across filesystems")
                && xerr_s.contains("mount boundary")
                && xerr_s.contains(&*xdst.to_string_lossy())
                && xerr_s.contains(&*other.to_string_lossy())
                && xerr_s.contains("retry"),
            "expected cross-fs message, got: {xerr_s:?}"
        );
        assert!(!xdst.exists(), "cross-fs refusal must not copy any files");

        // 2. install_cache_from with vep_cache/homo_sapiens on the other filesystem
        // stages inside homo_sapiens and publishes atomically.
        let served = d.join("served");
        fs::create_dir_all(&served).unwrap();
        let (url, sums) = served_cache(&served, "vep116.tar.gz", "116_GRCh38", false);
        let g = d.join("g");
        let vep = g.join("vep_cache");
        fs::create_dir_all(&vep).unwrap();
        let hs_target = other.join("homo_sapiens_mnt");
        fs::create_dir_all(&hs_target).unwrap();
        std::os::unix::fs::symlink(&hs_target, vep.join("homo_sapiens")).unwrap();

        let dl = d.join("dl");
        let tarball = format!("{}/vep116.tar.gz", dl.display());
        let r = run_for(&g, &dl, true);
        let (mut out, mut ierr) = (Vec::new(), Vec::new());
        assert!(
            clinical::install_cache_from(
                &r,
                &vep.to_string_lossy(),
                "116",
                &url,
                &tarball,
                &sums,
                &mut out,
                &mut ierr
            ),
            "install_cache_from across mount failed: {}",
            String::from_utf8_lossy(&ierr)
        );
        assert!(hs_target.join("116_GRCh38/info.txt").is_file());
        assert!(staging_left(&vep).is_empty());
        assert!(staging_left(&hs_target).is_empty());
        let _ = fs::remove_dir_all(&other);
    }

    let _ = fs::remove_dir_all(&d);
}

/// Run with a private PATH so the installer uses our df or tar without
/// changing the other tests' environment.
fn clinical_child(test: &str, fixture: &Path) -> Command {
    let mut cmd = Command::new(std::env::current_exe().unwrap());
    cmd.args(["--exact", test, "--nocapture", "--test-threads=1"])
        .env("OG_CLINICAL_TEST_FIXTURE", fixture)
        .env("PGP_ROOT", root())
        .env(
            "PATH",
            format!(
                "{}/bin:{}",
                fixture.display(),
                std::env::var("PATH").unwrap()
            ),
        );
    cmd
}

fn fixture_tool(fixture: &Path, name: &str, script: &str) {
    let bin = fixture.join("bin");
    fs::create_dir_all(&bin).unwrap();
    let tool = bin.join(name);
    fs::write(&tool, script).unwrap();
    fs::set_permissions(&tool, fs::Permissions::from_mode(0o755)).unwrap();
}

#[test]
fn no_keep_clinical_preflight_checks_both_filesystems() {
    use std::os::unix::fs::MetadataExt;

    const NAME: &str = "no_keep_clinical_preflight_checks_both_filesystems";
    if let Some(d) = std::env::var_os("OG_CLINICAL_TEST_FIXTURE") {
        let d = PathBuf::from(d);
        let genome = d.join("genome");
        let args = [
            "--no-keep-downloads".to_owned(),
            "--vep-cache".to_owned(),
            genome.to_string_lossy().into_owned(),
        ];
        std::process::exit(i32::from(og_setup::install::cli(
            &args,
            &mut std::io::stdout(),
            &mut std::io::stderr(),
        )));
    }

    let d = scratch("split-disk");
    let other_root = std::env::var_os("OG_TEST_OTHER_FS")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("/dev/shm"));
    if !fs::metadata(&other_root).is_ok_and(|m| m.dev() != fs::metadata(&d).unwrap().dev()) {
        fs::remove_dir_all(&d).unwrap();
        return;
    }
    let dl = other_root.join(format!("og-setup-split-dl-{}", std::process::id()));
    fs::create_dir_all(&dl).unwrap();
    fixture_tool(
        &d,
        "df",
        r#"#!/bin/sh
if [ "$2" = "$OG_DOWNLOADS" ]; then free=$DOWNLOAD_FREE; else free=$CACHE_FREE; fi
printf 'Filesystem 1024-blocks Used Available Capacity Mounted on\nfakefs 1 0 %s 0%% /\n' "$free"
"#,
    );
    fixture_tool(
        &d,
        "curl",
        r#"#!/bin/sh
touch "$OG_CLINICAL_TEST_FIXTURE/curl-reached"
exit 1
"#,
    );
    let probe = |download_gib: u64, cache_gib: u64| {
        let marker = d.join("curl-reached");
        let _ = fs::remove_file(&marker);
        let output = clinical_child(NAME, &d)
            .env("OG_DOWNLOADS", &dl)
            .env("DOWNLOAD_FREE", (download_gib * 1_048_576).to_string())
            .env("CACHE_FREE", (cache_gib * 1_048_576).to_string())
            .env("FETCH_TRIES", "1")
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(1));
        format!(
            "{}{}{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr),
            if marker.exists() { "curl-reached" } else { "" }
        )
    };
    let low_downloads = probe(1, 70);
    let low_cache = probe(70, 1);
    let both_fit = probe(32, 36);
    fs::remove_dir_all(&dl).unwrap();
    fs::remove_dir_all(&d).unwrap();
    assert!(
        low_downloads.contains("download filesystem")
            && low_downloads.contains(&*dl.to_string_lossy()),
        "{low_downloads}"
    );
    assert!(!low_downloads.contains("curl-reached"), "{low_downloads}");
    assert!(
        low_cache.contains("extraction filesystem") && low_cache.contains("vep_cache"),
        "{low_cache}"
    );
    assert!(!low_cache.contains("curl-reached"), "{low_cache}");
    assert!(both_fit.contains("curl-reached"), "{both_fit}");
}

/// A concurrent publisher racing after the destination check must be
/// refused. A directory-style mv would move the staged cache into it.
fn check_atomic_publish_collision(name: &str) {
    let d = scratch("publish-collision");
    fixture_tool(
        &d,
        "tar",
        r#"#!/bin/sh
set -eu
if [ "$1" != xzf ]; then exec /usr/bin/tar "$@"; fi
printf '%s\n' "$4" > "$OG_CLINICAL_TEST_FIXTURE/stage"
/usr/bin/tar "$@"
dest="$OG_CLINICAL_TEST_FIXTURE/genome/vep_cache/homo_sapiens/116_GRCh38"
mkdir -p "$dest"
echo keep > "$dest/existing"
"#,
    );
    let run = clinical_child(name, &d).output().unwrap();
    let vep = d.join("genome/vep_cache");
    let hs = vep.join("homo_sapiens");
    let stage = PathBuf::from(fs::read_to_string(d.join("stage")).unwrap().trim_end());
    let dest = hs.join("116_GRCh38");
    let unchanged = fs::read_to_string(dest.join("existing")).unwrap() == "keep\n"
        && fs::read_dir(&dest).unwrap().count() == 1;
    fs::remove_dir_all(&d).unwrap();
    assert_eq!(stage.parent(), Some(hs.as_path()));
    assert_eq!(run.status.code(), Some(1), "{run:?}");
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("cannot publish"),
        "{run:?}"
    );
    assert!(unchanged, "publish wrote into the competing destination");
}

fn install_test_cache(d: &Path) -> bool {
    let served = d.join("served");
    fs::create_dir_all(&served).unwrap();
    let (url, sums) = served_cache(&served, "vep116.tar.gz", "116_GRCh38", false);
    let genome = d.join("genome");
    let vep = genome.join("vep_cache");
    let dl = d.join("dl");
    let r = run_for(&genome, &dl, true);
    clinical::install_cache_from(
        &r,
        &vep.to_string_lossy(),
        "116",
        &url,
        &dl.join("vep116.tar.gz").to_string_lossy(),
        &sums,
        &mut std::io::stdout(),
        &mut std::io::stderr(),
    )
}

#[test]
fn clinical_extraction_keeps_the_lock_after_its_parent_is_killed() {
    use std::io::{BufRead, BufReader};
    use std::time::{Duration, Instant};

    const NAME: &str = "clinical_extraction_keeps_the_lock_after_its_parent_is_killed";
    if let Some(d) = std::env::var_os("OG_CLINICAL_TEST_FIXTURE") {
        let d = PathBuf::from(d);
        if std::env::var_os("OG_CLINICAL_TEST_PREFLIGHT").is_some() {
            let ok = disk::clinical_disk_ok(
                &Fixed(Some((70 * 1_048_576).to_string()), None),
                &d.join("genome/vep_cache"),
                56,
                "VEP 116 cache",
                None,
                "/g",
                &mut std::io::stdout(),
            );
            std::process::exit(i32::from(!ok));
        }
        std::process::exit(i32::from(!install_test_cache(&d)));
    }

    let d = scratch("lock-orphan");
    fixture_tool(
        &d,
        "tar",
        r#"#!/bin/sh
set -eu
if [ "$1" != xzf ]; then exec /usr/bin/tar "$@"; fi
d=$OG_CLINICAL_TEST_FIXTURE
printf '%s\n' "$4" > "$d/stage.tmp"
mv "$d/stage.tmp" "$d/stage"
i=0
while [ "$i" -lt 200 ]; do
    i=$((i + 1))
    if [ -f "$d/release" ]; then
        printf 'finished\n' > "$4/extractor"
        printf 'finished\n' > "$d/extracted"
        exit
    fi
    sleep 0.05
done
exit 1
"#,
    );
    let mut installer = clinical_child(NAME, &d)
        .stdout(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let stage = d.join("stage");
    let deadline = Instant::now() + Duration::from_secs(8);
    while !stage.exists() && Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(10));
    }
    installer.kill().unwrap();
    installer.wait().unwrap();
    let archive_lock = fs::File::options()
        .write(true)
        .open(d.join("dl/.vep116.tar.gz.lock"))
        .unwrap();
    let archive_lock_held = match archive_lock.try_lock() {
        Ok(()) => {
            archive_lock.unlock().unwrap();
            false
        }
        Err(fs::TryLockError::WouldBlock) => true,
        Err(e) => panic!("{e}"),
    };
    let stage = PathBuf::from(
        fs::read_to_string(stage)
            .expect("tar never started")
            .trim_end(),
    );
    let mut contender = clinical_child(NAME, &d)
        .env("OG_CLINICAL_TEST_PREFLIGHT", "1")
        .stdout(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    let mut lines = BufReader::new(contender.stdout.take().unwrap()).lines();
    let blocked = lines.any(|line| line.is_ok_and(|line| line.contains("Waiting for")));
    let stage_survived = stage.is_dir();
    fs::write(d.join("release"), "").unwrap();
    let result = contender.wait().unwrap();
    let wrote = d.join("extracted").exists();
    let clean = !stage.exists();
    fs::remove_dir_all(d).unwrap();
    assert!(
        blocked && stage_survived,
        "a second process bypassed the live extractor's lock"
    );
    assert!(result.success(), "{result:?}");
    assert!(wrote, "the orphaned extractor could not finish its write");
    assert!(
        archive_lock_held,
        "the orphaned extractor lost its archive lock"
    );
    assert!(
        archive_lock.try_lock().is_ok(),
        "archive lock leaked after tar exited"
    );
    assert!(
        clean,
        "the waiting preflight did not reclaim the stopped stage"
    );
}

#[test]
fn ready_clinical_data_does_not_open_archive_cleanup_locks() {
    let d = scratch("installed-clinical-cleanup");
    let genome = d.join("g");
    let downloads = d.join("downloads");
    fs::create_dir_all(&downloads).unwrap();
    let r = run_for(&genome, &downloads, false);
    for rel in [
        r.version("VEP_CACHE_RELEASE"),
        r.version("PCGR_VEP_CACHE_RELEASE"),
    ] {
        let cache = genome.join(format!("vep_cache/homo_sapiens/{rel}_GRCh38"));
        fs::create_dir_all(&cache).unwrap();
        fs::write(cache.join("info.txt"), b"installed").unwrap();
    }
    let bundle = r.version("PCGR_DATA_BUNDLE");
    fs::create_dir_all(genome.join(format!("pcgr_data/{bundle}/data/grch38"))).unwrap();
    let archive = clinical::source_field(&r, "vep_cache", "path", &mut Vec::new()).unwrap();
    let lock_name = format!(
        ".{}.lock",
        Path::new(&archive).file_name().unwrap().to_string_lossy()
    );
    let unusable_lock = downloads.join(lock_name);
    let partial = PathBuf::from(format!("{archive}.part"));
    fs::create_dir(&unusable_lock).unwrap();
    fs::write(&partial, b"download fixture").unwrap();

    let mut missing = og_setup::install::Missing::default();
    let mut err = Vec::new();
    assert_eq!(clinical::vep_cache_opt_in(&r, &mut Vec::new(), &mut err), 0);
    assert_eq!(
        clinical::clinical_data(&r, &mut missing, &mut Vec::new(), &mut err),
        0
    );
    assert!(missing.is_empty());
    assert!(err.is_empty(), "{}", String::from_utf8_lossy(&err));
    assert_eq!(fs::read(&partial).unwrap(), b"download fixture");
    fs::remove_dir_all(&d).unwrap();
}
