//! og setup install's frame against the bash it replaces: the argv parse
//! against scripts/setup.sh's own (every form), the container argv against
//! run_in, the pinned tag against pinned_tag, the missing list against
//! print_missing, the pins og holds against setup.sh's, and the component
//! table against the source table and versions.env.
//!
//! The bash side runs from this checkout; each test that reads setup.sh's
//! text says so and goes once setup.sh is a wrapper.

use og_setup::components::{self, Component, Kind as CKind};
use og_setup::engine::{Place, RunIn};
use og_setup::fetch::{Ctx, Sources};
use og_setup::install::{self, Mode, Paths, Ported};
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

struct Scratch(PathBuf);

impl std::ops::Deref for Scratch {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Scratch {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn scratch(name: &str) -> Scratch {
    let d = std::env::temp_dir().join(format!("og-setup-core-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    Scratch(d.canonicalize().unwrap())
}

fn setup_sh() -> PathBuf {
    root().join("scripts/setup.sh")
}

/// The versions.env value of K, as the usage text reads it.
fn versions(k: &str) -> String {
    let t = fs::read_to_string(root().join("versions.env")).unwrap();
    og_setup::fetch::versions_pins(&t)
        .get(k)
        .cloned()
        .unwrap_or_default()
}

fn og_parse(args: &[&str], env: &[(&str, &str)]) -> Result<install::Parsed, install::Stop> {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let m: BTreeMap<String, String> = env
        .iter()
        .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
        .collect();
    let envf = move |k: &str| m.get(k).cloned();
    install::parse(&args, &envf, &versions, &setup_sh().to_string_lossy())
}

/// The forms that stop in the parse: og prints and exits as setup.sh does.
/// The first form (no arguments) compares the whole usage text, so a line
/// setup.sh's usage gains that USAGE lacks turns this red.
/// A flag setup.sh's bash runs, for the tests of a hand-back: `--og`
/// stays setup.sh's (it builds og itself).
const BASH_FLAG: &str = "--og";

/// [`og_parse`], with IS_PORTED in place of the registry.
fn og_parse_with(
    args: &[&str],
    is_ported: &dyn Fn(&str) -> bool,
) -> Result<install::Parsed, install::Stop> {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    install::parse_with(
        &args,
        &|_| None,
        &versions,
        &setup_sh().to_string_lossy(),
        is_ported,
    )
}

/// Every key a module can list: each row of the table, and the default run.
fn every_key() -> Vec<&'static str> {
    let mut keys: Vec<&str> = components::TABLE.iter().map(|c| c.key).collect();
    keys.push(install::DEFAULT_RUN);
    keys
}

/// The words that ask setup for KEY, before the install folder: its row's
/// retry words (`--refresh clinvar`, `--kir-data`); none for the default run.
fn words_of(key: &str) -> Vec<&'static str> {
    if key == install::DEFAULT_RUN {
        return Vec::new();
    }
    let c = components::by_key(key).unwrap_or_else(|| panic!("{key} has no row"));
    c.retry.split(' ').collect()
}

/// The flag a second flag can be, for KEY: none for the default run.
fn flag_of(key: &str) -> Option<&'static str> {
    components::by_key(key).map(|c| c.flag)
}

/// What goes wrong with "one flag at a time" when og runs the keys of
/// PORTED: each one, in the words that ask for it, then (with and without
/// the folder) a second flag of another key, must stop with 2 and that
/// message. The forms come from the keys alone, so any registry is tried.
fn second_flag_problems(ported: &[&str], parse_ported: &dyn Fn(&str) -> bool) -> Vec<String> {
    let seconds: Vec<&str> = every_key()
        .into_iter()
        .filter_map(flag_of)
        .filter(|f| *f != BASH_FLAG)
        .collect();
    let mut bad = Vec::new();
    for (i, key) in ported.iter().enumerate() {
        let words = words_of(key);
        // Another flag than KEY's own, and --og, which bash runs.
        let own = flag_of(key);
        let other = seconds
            .iter()
            .cycle()
            .skip(i)
            .find(|f| Some(**f) != own)
            .copied()
            .unwrap();
        for second in [other, BASH_FLAG] {
            let mut forms = vec![[words.as_slice(), &["/g", second]].concat()];
            if !words.is_empty() {
                forms.push([words.as_slice(), &[second]].concat());
            }
            for args in forms {
                match og_parse_with(&args, parse_ported) {
                    Err(s) if s.code == 2 && s.stderr.contains("one flag at a time") => {}
                    Err(s) => bad.push(format!("{args:?}: {} {}", s.code, s.stderr.trim())),
                    Ok(p) => bad.push(format!("{args:?}: parsed to {:?}", p.mode)),
                }
            }
        }
    }
    bad
}

/// What goes wrong with a hand-back when og runs the keys of PORTED: after
/// the words of every key it does not run (with the folder), a flag of one
/// it runs is setup.sh's to read, as it always was, and og hands the form on
/// (it refused `--vep-cache /data --kir-data` with exit 2).
fn hand_back_problems(ported: &[&str], parse_ported: &dyn Fn(&str) -> bool) -> Vec<String> {
    let mut bad = Vec::new();
    let seconds: Vec<&str> = ported.iter().filter_map(|k| flag_of(k)).collect();
    for key in every_key().into_iter().filter(|k| !ported.contains(k)) {
        let first = [words_of(key).as_slice(), &["/g"]].concat();
        for second in &seconds {
            let args = [first.as_slice(), &[*second]].concat();
            match og_parse_with(&args, parse_ported) {
                Ok(p) if p.mode.key() == key => {}
                Ok(p) => bad.push(format!("{args:?}: parsed to {:?}", p.mode)),
                Err(s) => bad.push(format!("{args:?}: {} {}", s.code, s.stderr.trim())),
            }
        }
    }
    bad
}

/// The keys of today's registry.
fn registered_keys() -> Vec<&'static str> {
    install::registry().map(|p| p.key).collect()
}

/// A second flag after one og runs is refused; setup.sh would read it as
/// the install folder. Every flag og runs is tried, so a slice that ports
/// one edits nothing here.
#[test]
fn a_second_flag_is_refused() {
    assert!(!install::ported(&BASH_FLAG[2..]), "{BASH_FLAG} is og's now");
    let keys = registered_keys();
    assert!(keys.len() >= 8, "the eight small installers");
    let bad = second_flag_problems(&keys, &install::ported);
    assert!(bad.is_empty(), "{bad:#?}");
}

/// After a flag og hands back to setup.sh, a second flag is setup.sh's to
/// read. Every key bash still runs is tried before every flag og runs.
#[test]
fn a_second_flag_after_a_flag_bash_runs_goes_to_bash() {
    let keys = registered_keys();
    let bad = hand_back_problems(&keys, &install::ported);
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The two tests above hold for the registry the base slice makes: today's
/// with `--refresh clinvar`, `--everything` and the default run added. And
/// each can fail: a parse that does not run what the forms say it runs
/// turns both red.
#[test]
fn the_second_flag_tests_hold_for_a_later_registry() {
    let mut keys = registered_keys();
    for k in ["refresh", "everything", install::DEFAULT_RUN] {
        if !keys.contains(&k) {
            keys.push(k);
        }
    }
    let later = |k: &str| keys.contains(&k);
    assert!(
        second_flag_problems(&keys, &later).is_empty(),
        "{:#?}",
        second_flag_problems(&keys, &later)
    );
    assert!(
        hand_back_problems(&keys, &later).is_empty(),
        "{:#?}",
        hand_back_problems(&keys, &later)
    );
    // The forms of each key are the ones setup takes: each parses to it.
    for key in every_key() {
        let args = [words_of(key).as_slice(), &["/g"]].concat();
        let p =
            og_parse_with(&args, &|_| false).unwrap_or_else(|s| panic!("{args:?}: {}", s.stderr));
        assert_eq!(p.mode.key(), key, "{args:?}");
    }
    // Red: a parse that does not run `refresh` where the forms say it does,
    // and one that runs it where the forms say bash does.
    let no_refresh = |k: &str| later(k) && k != "refresh";
    assert!(
        !second_flag_problems(&keys, &no_refresh).is_empty(),
        "the refused test cannot fail"
    );
    let fewer: Vec<&str> = keys.iter().copied().filter(|k| *k != "refresh").collect();
    assert!(
        !hand_back_problems(&fewer, &later).is_empty(),
        "the hand-back test cannot fail"
    );
}

/// Every form setup.sh hands on: a fake og stands in for og, so setup.sh's
/// own parse runs and its dispatch block shows what it hands on (the flag,
/// the folder, SETUP_KEEP_DOWNLOADS). og's parse must give the same.
#[test]
fn the_other_modes_parse() {
    let m = |a: &[&str]| og_parse(a, &[]).unwrap().mode;
    assert_eq!(m(&["/g"]), Mode::Full);
    assert_eq!(m(&["--everything", "/g"]), Mode::Everything);
    assert_eq!(m(&["--no-clinical-data", "/g"]), Mode::NoClinical);
    assert_eq!(m(&["--refresh", "clinvar", "/g"]), Mode::Refresh);
    assert_eq!(m(&["--og"]), Mode::Og);
    assert_eq!(
        m(&["--clinical-data", "/g"]),
        Mode::OptIn("clinical-data".into())
    );
    assert_eq!(
        og_parse(&["--og", "--kir-data"], &[]).unwrap().mode,
        Mode::Og
    );
}

/// run_in's argv for a fake engine that writes its arguments, one per line.
/// Paths go to bash as arguments, never inside the command text.
fn bash_run_in(genome: &str, downloads: &str, args: &[String]) -> Vec<String> {
    let d = scratch("runin-bash");
    let fake = d.join("engine");
    let rec = d.join("argv");
    fs::write(
        &fake,
        "#!/usr/bin/env bash\nprintf '%s\\n' \"$@\" > \"$(dirname \"$0\")/argv\"\n",
    )
    .unwrap();
    fs::set_permissions(&fake, fs::Permissions::from_mode(0o755)).unwrap();
    let o = Command::new("bash")
        .args([
            "-c",
            ". \"$1/scripts/lib/common.sh\" && shift && run_in \"$@\"",
            "_",
        ])
        .arg(root())
        .args(args)
        .env_clear()
        .env("PATH", std::env::var("PATH").unwrap_or_default())
        .env("GENOME_DIR", genome)
        .env("OG_DOWNLOADS", downloads)
        .env("CONTAINER_ENGINE", &fake)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let v = fs::read_to_string(&rec)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    let _ = fs::remove_dir_all(&d);
    v
}

#[test]
fn the_engine_argv_is_run_ins_for_every_mix_setup_uses() {
    let d = scratch("runin");
    let g = d.join("genome").to_string_lossy().into_owned();
    let inside = format!("{g}/downloads");
    let outside = d.join("shared-dl").to_string_lossy().into_owned();
    fs::create_dir_all(&outside).unwrap();
    let w = format!("{g}/reference/x");
    let img = "example/tool:1.0";
    // (run_in's words, og's RunIn, the words after the opt-outs, downloads)
    let ws = |w: &[&str]| -> Vec<String> { w.iter().map(|s| (*s).to_owned()).collect() };
    let mixes: Vec<(Vec<String>, RunIn, Vec<String>, &str)> = vec![
        (
            ws(&[img, "true"]),
            RunIn::default(),
            vec![img.into(), "true".into()],
            &inside,
        ),
        (
            ws(&["--rw", &w, img, "tool", "-o", "/genome/reference/x/out"]),
            RunIn {
                rw: vec![w.clone()],
                ..Default::default()
            },
            vec![
                img.into(),
                "tool".into(),
                "-o".into(),
                "/genome/reference/x/out".into(),
            ],
            &inside,
        ),
        (
            ws(&["--net", "--rw", &w, img, "fetch", "all"]),
            RunIn {
                net: true,
                rw: vec![w.clone()],
                ..Default::default()
            },
            vec![img.into(), "fetch".into(), "all".into()],
            &inside,
        ),
        (
            ws(&["--rw", &w, "-v", "/x/bin:/pgp-bin:ro", img, "og"]),
            RunIn {
                rw: vec![w.clone()],
                ..Default::default()
            },
            vec![
                "-v".into(),
                "/x/bin:/pgp-bin:ro".into(),
                img.into(),
                "og".into(),
            ],
            &inside,
        ),
        (
            ws(&["--rw", &w, "--cpus", "2", img, "tool"]),
            RunIn {
                rw: vec![w.clone()],
                ..Default::default()
            },
            vec!["--cpus".into(), "2".into(), img.into(), "tool".into()],
            &inside,
        ),
        (
            ws(&["--net", "--rw", &w, "-v", "/l:/lock.txt:ro", img, "fetch"]),
            RunIn {
                net: true,
                rw: vec![w.clone()],
                ..Default::default()
            },
            vec![
                "-v".into(),
                "/l:/lock.txt:ro".into(),
                img.into(),
                "fetch".into(),
            ],
            &inside,
        ),
        (
            ws(&["--rw", &format!("{outside}/a"), img, "tool"]),
            RunIn {
                rw: vec![format!("{outside}/a")],
                ..Default::default()
            },
            vec![img.into(), "tool".into()],
            &outside,
        ),
        (
            ws(&["--root", img, "id"]),
            RunIn {
                root: true,
                ..Default::default()
            },
            vec![img.into(), "id".into()],
            &outside,
        ),
    ];
    for (words, r, rest, dl) in mixes {
        let want = bash_run_in(&g, dl, &words);
        let place = Place {
            genome: g.clone(),
            downloads: Some(dl.to_owned()),
            sample: None,
            uid: rustix::process::getuid().as_raw(),
            gid: rustix::process::getgid().as_raw(),
        };
        assert_eq!(
            r.argv(&place, &rest).unwrap(),
            want,
            "run_in {}",
            words.join(" ")
        );
    }
    let place = Place {
        genome: g.clone(),
        downloads: Some(inside),
        sample: None,
        uid: 1,
        gid: 1,
    };
    let bad = RunIn {
        rw: vec!["/elsewhere".into()],
        ..Default::default()
    };
    assert!(
        bad.argv(&place, &[])
            .unwrap_err()
            .contains("is outside GENOME_DIR")
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn cpath_matches_bash_common_sh_table() {
    let cases = [
        // root
        ("/data/genome", "/mnt/dl", "/data/genome"),
        ("/data/genome/", "/mnt/dl/", "/data/genome"),
        // root with slash
        ("/data/genome", "/mnt/dl", "/data/genome/"),
        ("/data/genome/", "/mnt/dl/", "/data/genome/"),
        // subpath and trailing slash
        ("/data/genome", "/mnt/dl", "/data/genome/ref"),
        ("/data/genome", "/mnt/dl", "/data/genome/ref/"),
        ("/data/genome/", "/mnt/dl/", "/data/genome/ref/"),
        // downloads root (rejected like Bash)
        ("/data/genome", "/mnt/dl", "/mnt/dl"),
        ("/data/genome/", "/mnt/dl/", "/mnt/dl"),
        // path under downloads, with and without trailing slash
        ("/data/genome", "/mnt/dl", "/mnt/dl/sub"),
        ("/data/genome", "/mnt/dl", "/mnt/dl/sub/"),
        ("/data/genome/", "/mnt/dl/", "/mnt/dl/sub/"),
        // path outside both and sibling prefix traps
        ("/data/genome", "/mnt/dl", "/tmp/other"),
        ("/data/genome", "/mnt/dl", "/data/genome2/ref"),
        ("/data/genome", "/mnt/dl", "/mnt/dl2/sub"),
        // relative path
        ("/data/genome", "/mnt/dl", "ref/foo"),
        // .. segments
        ("/data/genome", "/mnt/dl", "/data/genome/../other"),
        ("/data/genome", "/mnt/dl", "../genome/ref"),
    ];
    for (genome, downloads, host) in cases {
        let o = Command::new("bash")
            .args(["-c", ". \"$1/scripts/lib/common.sh\" && cpath \"$2\"", "_"])
            .arg(root())
            .arg(host)
            .env_clear()
            .env("PATH", std::env::var("PATH").unwrap_or_default())
            .env("GENOME_DIR", genome)
            .env("OG_DOWNLOADS", downloads)
            .output()
            .unwrap();
        let bash_code = o.status.code().unwrap_or(-1);
        let bash_out = String::from_utf8(o.stdout).unwrap();
        let (rust_code, rust_out) = match og_setup::engine::cpath(genome, Some(downloads), host) {
            Ok(s) => (0, s),
            Err(_) => (1, String::new()),
        };
        assert_eq!(
            rust_code, bash_code,
            "cpath exit mismatch for genome={genome:?} downloads={downloads:?} host={host:?}"
        );
        if bash_code == 0 {
            assert_eq!(
                rust_out, bash_out,
                "cpath stdout mismatch for genome={genome:?} downloads={downloads:?} host={host:?}"
            );
        } else {
            assert_eq!(
                bash_out, "\x1fowngenome:cpath-error\x1f",
                "unexpected bash cpath error sentinel for genome={genome:?} downloads={downloads:?} host={host:?}"
            );
        }
    }
}

#[test]
fn run_in_trims_root_trailing_slashes_and_rejects_downloads_root_rw() {
    let d = scratch("runin-trim");
    let g = d.join("genome").to_string_lossy().into_owned();
    let dl = d.join("shared-dl").to_string_lossy().into_owned();
    fs::create_dir_all(&g).unwrap();
    fs::create_dir_all(&dl).unwrap();
    let place = Place {
        genome: format!("{g}/"),
        downloads: Some(format!("{dl}/")),
        sample: Some("S1".into()),
        uid: 1000,
        gid: 1000,
    };
    let argv = RunIn::default().argv(&place, &["img".into()]).unwrap();
    assert!(
        argv.iter().any(|a| a == &format!("{g}:/genome:ro")),
        "expected trimmed genome mount, got {argv:?}"
    );
    assert!(
        argv.iter().any(|a| a == &format!("{dl}:/downloads:ro")),
        "expected trimmed downloads mount, got {argv:?}"
    );
    assert!(
        argv.iter().any(|a| a == &format!("{g}/S1:/genome/S1")),
        "expected trimmed sample mount without //, got {argv:?}"
    );
    let rw_dl = RunIn {
        rw: vec![dl.clone()],
        ..Default::default()
    };
    assert!(
        rw_dl.argv(&place, &["img".into()]).is_err(),
        "RunIn --rw must reject OG_DOWNLOADS root"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn the_missing_list_keeps_retries_and_literal_separators() {
    let mut missing = install::Missing::default();
    missing.note("a|b with a bar", "retry");
    assert!(
        missing
            .text()
            .contains("  - a|b with a bar\n      retry: retry\n")
    );
}

fn ctx_with(genome: &str) -> Ctx {
    let g = genome.to_owned();
    Ctx::new(
        &root(),
        Box::new(move |k| (k == "GENOME_DIR").then(|| g.clone())),
    )
    .unwrap()
}

/// The paths of a component's sources (each part of a family), or a folder,
/// and the files the table says a raw download installs (an archive's
/// unpacked files, its installed column without a stamp's words).
fn source_paths(c: &Component, ctx: &Ctx, s: &Sources) -> Vec<PathBuf> {
    let mut v = Vec::new();
    let genome = ctx.genome_dir().unwrap();
    for r in c.sources(s) {
        let parts: Vec<Option<&str>> = if r.parts.is_empty() {
            vec![None]
        } else {
            r.parts.iter().map(|p| Some(p.as_str())).collect()
        };
        for p in parts {
            v.push(ctx.path(r, p).unwrap());
            for f in &r.installed {
                let e = ctx.expand(f, p).unwrap();
                v.push(genome.join(e.split('#').next().unwrap_or_default()));
            }
        }
    }
    v
}

/// The installed paths of C that none of its sources writes: a path of a
/// source, or a file inside a source that is a folder.
fn unwritten(c: &Component, ctx: &Ctx, s: &Sources, genome: &Path) -> Vec<PathBuf> {
    let written = source_paths(c, ctx, s);
    let reference = genome.join("reference/GRCh38_no_alt_analysis_set.fasta");
    c.installed_paths(ctx, genome, &reference)
        .unwrap()
        .into_iter()
        .filter(|p| {
            !written
                .iter()
                .any(|w| w == p || (w.to_string_lossy().ends_with('/') && p.starts_with(w)))
        })
        .collect()
}

/// What is wrong with REGS, the flags og runs as their modules list them:
/// a key with no row or listed twice, a mode listed as an installer or the
/// other way round, an installer with no installed path, a downloaded one
/// whose installed paths its downloads do not write, a made one whose test
/// file does not name it, an unchecked path its row does not install.
fn registry_problems<'a>(regs: impl Iterator<Item = &'a Ported>, s: &Sources) -> Vec<String> {
    let genome = Path::new("/g");
    let ctx = ctx_with("/g");
    let crate_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut seen = std::collections::BTreeSet::new();
    let mut bad = Vec::new();
    for p in regs {
        let k = p.key;
        if !seen.insert(k) {
            bad.push(format!("{k}: listed twice"));
        }
        if k == install::DEFAULT_RUN {
            // The default run has no flag and no row: it is a mode.
            if p.paths != Paths::Mode || !p.unchecked.is_empty() {
                bad.push(format!("{k}: the default run, listed as an installer"));
            }
            continue;
        }
        let Some(c) = components::by_key(k) else {
            bad.push(format!("{k}: no row of the component table"));
            continue;
        };
        let installer = c.kind == CKind::Installer;
        match p.paths {
            Paths::Mode if installer => bad.push(format!("{k}: an installer, listed as a mode")),
            Paths::Mode => {}
            _ if !installer => bad.push(format!("{k}: a mode, listed as an installer")),
            _ if c.installed.is_empty() => bad.push(format!("{k}: no installed paths")),
            Paths::Downloaded if c.sources(s).is_empty() => {
                bad.push(format!("{k}: downloaded, but no source row"));
            }
            Paths::Downloaded => {
                let missing = unwritten(c, &ctx, s, genome);
                if !missing.is_empty() {
                    bad.push(format!("{k}: nothing it downloads writes {missing:?}"));
                }
            }
            Paths::Made { test } => {
                let named = fs::read_to_string(crate_dir.join(test)).is_ok_and(|t| t.contains(k));
                if !named {
                    bad.push(format!("{k}: made, but {test} does not name it"));
                }
            }
        }
        for (t, why) in p.unchecked {
            if !c.installed.contains(t) || why.is_empty() {
                bad.push(format!(
                    "{k}: unchecked {t} is no installed path of its row, or has no reason"
                ));
            }
        }
    }
    bad
}

/// Every flag og runs is held to the paths its row installs, from its
/// module's `PORTED` alone: a slice that ports a flag adds its row there
/// and edits nothing here.
#[test]
fn every_flag_og_runs_is_held_to_its_paths() {
    let s = Sources::read(&root()).unwrap();
    let bad = registry_problems(install::registry(), &s);
    assert!(bad.is_empty(), "{bad:#?}");
    assert!(
        install::registry().count() >= 8,
        "the eight small installers"
    );
    // Each check can fail.
    let red = |regs: &[Ported], s: &Sources| registry_problems(regs.iter(), s).len();
    assert_eq!(red(&[Ported::downloaded("no-such-flag")], &s), 1, "no row");
    assert_eq!(
        red(&[Ported::mode(install::DEFAULT_RUN)], &s),
        0,
        "the default run"
    );
    assert_eq!(
        red(&[Ported::downloaded(install::DEFAULT_RUN)], &s),
        1,
        "the default run as an installer"
    );
    assert_eq!(
        red(
            &[
                Ported::downloaded("kir-data"),
                Ported::downloaded("kir-data")
            ],
            &s
        ),
        1,
        "listed twice"
    );
    assert_eq!(
        red(&[Ported::mode("kir-data")], &s),
        1,
        "an installer as a mode"
    );
    assert_eq!(
        red(&[Ported::downloaded("og")], &s),
        1,
        "a mode as an installer"
    );
    assert_eq!(
        red(&[Ported::made("kir-data", "tests/no-such-test.rs")], &s),
        1,
        "a made installer whose test is gone"
    );
    assert_eq!(
        red(&[Ported::made("kir-data", "Cargo.toml")], &s),
        1,
        "a made installer its test does not name"
    );
    assert_eq!(
        red(
            &[Ported::downloaded("kir-data").unchecked(&[("nowhere/x", "why")])],
            &s
        ),
        1,
        "an unchecked path the row does not install"
    );
    let mut no_sources = Sources::read(&root()).unwrap();
    no_sources
        .rows
        .retain(|_, r| !r.installers.iter().any(|i| i == "kir-data"));
    assert_eq!(
        red(&[Ported::downloaded("kir-data")], &no_sources),
        1,
        "no source row"
    );
    // A row naming a path nothing writes.
    let ctx = ctx_with("/g");
    let planted = Component {
        installed: &["reference/viral-${VIRAL_REF_VERSION}/viral_genome.fa"],
        ..*components::by_flag("--viral-data").unwrap()
    };
    assert_eq!(unwritten(&planted, &ctx, &s, Path::new("/g")).len(), 1);
}

#[test]
fn every_row_expands_and_names_real_images() {
    let ctx = ctx_with("/g");
    let env = fs::read_to_string(root().join("versions.env")).unwrap();
    let images = og_setup::fetch::versions_pins(&env);
    let reference = Path::new("/g/reference/GRCh38_no_alt_analysis_set.fasta");
    for c in components::TABLE {
        let paths = c
            .installed_paths(&ctx, Path::new("/g"), reference)
            .unwrap_or_else(|e| panic!("{}: {e}", c.flag));
        for p in paths {
            let t = p.to_string_lossy();
            assert!(!t.contains('{') && !t.contains('$'), "{}: {t}", c.flag);
        }
        for i in c.images {
            assert!(
                images.contains_key(*i),
                "{}: {i} is not in versions.env",
                c.flag
            );
        }
        assert!(c.flag.strip_prefix("--") == Some(c.key), "{}", c.flag);
    }
    let masked = components::by_flag("--masked-reference").unwrap();
    assert_eq!(
        masked
            .installed_paths(&ctx, Path::new("/g"), reference)
            .unwrap()[0],
        PathBuf::from("/g/reference/GRCh38_no_alt_analysis_set_maskedGRC.fasta")
    );
    let mk = components::by_flag("--megane-kmers").unwrap();
    assert_eq!(
        mk.installed_paths(&ctx, Path::new("/g"), reference)
            .unwrap()[0],
        PathBuf::from("/g/reference/megane/GRCh38_no_alt_analysis_set.mk")
    );
    // MEGANE_KMERS moves it, as setup.sh's megane_kmers_path: a relative
    // path is under the install folder, and the .mi sits beside the .mk.
    for (set, want) in [
        ("custom/panel.mk", "/g/custom/panel"),
        ("/elsewhere/panel.mk", "/elsewhere/panel"),
    ] {
        let ctx = Ctx::new(
            &root(),
            Box::new(move |k| match k {
                "GENOME_DIR" => Some("/g".to_owned()),
                "MEGANE_KMERS" => Some(set.to_owned()),
                _ => None,
            }),
        )
        .unwrap();
        assert_eq!(
            mk.installed_paths(&ctx, Path::new("/g"), reference)
                .unwrap(),
            vec![
                PathBuf::from(format!("{want}.mk")),
                PathBuf::from(format!("{want}.mi"))
            ],
            "MEGANE_KMERS={set}"
        );
    }
    let scores = components::by_flag("--annotation-scores").unwrap();
    let paths = scores
        .installed_paths(&ctx, Path::new("/g"), reference)
        .unwrap();
    assert_eq!(paths.len(), 12, "{paths:?}");
    assert!(paths.iter().all(|p| p.starts_with("/g/annotations")));
}

/// The retry command of every row is one setup takes, and runs that row:
/// its words parse, and to the row's own mode.
#[test]
fn every_retry_command_parses_to_its_row() {
    for c in components::TABLE {
        let cmd = c.retry_command("./scripts/setup.sh", "/g");
        let words: Vec<&str> = cmd.split(' ').skip(1).collect();
        let p = og_parse(&words, &[])
            .unwrap_or_else(|s| panic!("{}: `{cmd}` stops with {}: {}", c.flag, s.code, s.stderr));
        assert_eq!(p.mode.key(), c.key, "{}: `{cmd}`", c.flag);
        if c.kind == CKind::Installer {
            assert!(
                matches!(p.mode, Mode::OptIn(_) | Mode::SampleQc),
                "{}: {:?}",
                c.flag,
                p.mode
            );
        }
    }
}

/// OPT_IN is the pattern of setup.sh's opt-in case, flag for flag and in
/// its order, while setup.sh has the case; each one is an installer row.
#[test]
fn every_ported_key_is_a_row() {
    for p in install::registry() {
        assert!(
            p.key == install::DEFAULT_RUN || components::by_key(p.key).is_some(),
            "{}",
            p.key
        );
        assert!(install::ported(p.key));
    }
    assert!(!install::ported(&BASH_FLAG[2..]));
}

#[test]
fn quoting_is_printf_q() {
    for w in [
        "/data/genome dir",
        "plain/path",
        "it's",
        "a$b",
        "~x",
        "x~",
        "#y",
        "x#",
        "",
        "tab\there",
    ] {
        let o = Command::new("bash")
            .args(["-c", "printf '%q' \"$1\"", "_", w])
            .output()
            .unwrap();
        // Bash 3.2 prints a leading tilde bare for %q. Keep testing the
        // spelling that round-trips as a literal shell argument.
        if w == "~x" && o.stdout == b"~x" {
            assert_eq!(install::shell_quote(w), r"\~x");
        } else {
            assert_eq!(
                install::shell_quote(w),
                String::from_utf8_lossy(&o.stdout),
                "{w:?}"
            );
        }
    }
    // Control characters, as setup's bash (4.4 or later) writes them: its
    // named escapes, and a C1 control as the bytes of its UTF-8 form (og
    // wrote U+0085 as \205, which $'...' reads as one byte). macOS's
    // /bin/bash 3.2 garbles the C1 case, and setup does not run on it.
    let new_bash = Command::new("bash")
        .args([
            "-c",
            "(( BASH_VERSINFO[0] * 100 + BASH_VERSINFO[1] >= 404 ))",
        ])
        .status()
        .is_ok_and(|s| s.success());
    if !new_bash {
        eprintln!("skipped the control characters: bash is older than 4.4");
        return;
    }
    for w in [
        "a\u{85}b",
        "a\u{9f}b",
        "a\x07\x08\x0b\x0c\x1bb",
        "x\x01",
        "a\x7fb",
        "it's\x01",
        "back\\slash\x01",
        "new\nline",
    ] {
        let o = Command::new("bash")
            .args(["-c", "printf '%q' \"$1\"", "_", w])
            .env("LC_ALL", "C.UTF-8")
            .output()
            .unwrap();
        assert_eq!(
            install::shell_quote(w),
            String::from_utf8_lossy(&o.stdout),
            "{w:?}"
        );
    }
}

/// Only the usage template's own `$0` and `${NAME}` are expanded: a value
/// holding a placeholder is written as it is (one that held its own name
/// was expanded forever).
#[test]
fn usage_expands_only_its_template() {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(install::usage("/s/${BWA_VERSION}/setup.sh", &|n| {
            format!("${{{n}}}")
        }));
    });
    let text = rx
        .recv_timeout(std::time::Duration::from_secs(20))
        .expect("usage did not return");
    assert!(text.contains("/s/${BWA_VERSION}/setup.sh"), "{text}");
    let plain = install::usage("./scripts/setup.sh", &|_| "v1".to_owned());
    assert!(!plain.contains("${") && !plain.contains("$0"), "{plain}");
    assert!(
        plain.contains("./scripts/setup.sh /data/genomics"),
        "{plain}"
    );
}

/// A variable that is not UTF-8 (a name or a value) does not stop setup;
/// og's environment leaves it out (it panicked). This test runs itself
/// as og, with such a variable.
#[test]
fn a_variable_that_is_not_utf8_is_left_out() {
    use std::os::unix::ffi::OsStrExt;
    const CHILD: &str = "OG_INSTALL_TEST_VARS";
    if std::env::var_os(CHILD).is_some() {
        let v = install::Vars::from_process();
        assert_eq!(v.get(CHILD), Some("1"));
        assert_eq!(v.get("OG_INSTALL_TEST_BAD"), None);
        return;
    }
    let o = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "a_variable_that_is_not_utf8_is_left_out",
            "--test-threads=1",
        ])
        .env(CHILD, "1")
        .env(
            "OG_INSTALL_TEST_BAD",
            std::ffi::OsStr::from_bytes(b"\xff\xfe"),
        )
        .env(std::ffi::OsStr::from_bytes(b"OG_\xff"), "x")
        .output()
        .unwrap();
    assert!(
        o.status.success(),
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(String::from_utf8_lossy(&o.stdout).contains("1 passed"));
}

/// A flag og hands back runs setup.sh in og's place (exec): setup.sh's
#[test]
fn an_installer_refuses_a_symlink_in_place_of_its_lock_file() {
    const CHILD: &str = "OG_INSTALL_TEST_DANGLING_LOCK";
    if let Some(g) = std::env::var_os(CHILD) {
        let args = [
            "--cnvpytor-data".to_owned(),
            g.to_string_lossy().into_owned(),
        ];
        let code = install::cli(&args, &mut std::io::stdout(), &mut std::io::stderr());
        std::process::exit(i32::from(code));
    }
    let d = scratch("dangling-lock");
    let dir = d.join("reference/cnvpytor");
    fs::create_dir_all(&dir).unwrap();
    let lock = dir.join(".setup.lock.flock");
    let target = d.join("nowhere");
    std::os::unix::fs::symlink(&target, &lock).unwrap();
    let output = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "an_installer_refuses_a_symlink_in_place_of_its_lock_file",
            "--test-threads=1",
            "--nocapture",
        ])
        .env(CHILD, d.as_os_str())
        .env("PGP_ROOT", root())
        .env("OG_DOWNLOADS", d.join("dl"))
        .env("SETUP_DISK_CHECK", "false")
        .output()
        .unwrap();
    let link_left = fs::read_link(&lock).unwrap();
    let target_made = target.exists();
    fs::remove_dir_all(&d).unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(
        stderr.contains(&format!("cannot create the lock {}", lock.display())),
        "{stderr}"
    );
    assert_eq!(link_left, target);
    assert!(!target_made, "og made the link's target");
}

/// Every process og's setup starts goes through og_setup::child, so a
/// signal stops it before a lock goes (lock.rs).
#[test]
fn every_child_is_started_through_child_rs() {
    let found = |text: &str| -> usize {
        let code = text.split("#[cfg(test)]").next().unwrap_or(text);
        code.lines()
            .filter(|l| {
                !l.trim_start().starts_with("//")
                    && [".spawn()", ".status()", ".output()"]
                        .iter()
                        .any(|c| l.contains(c))
            })
            .count()
    };
    // The check can fail.
    assert_eq!(found("let o = Command::new(\"du\").output();\n"), 1);
    let mut bad = vec![];
    let mut dirs = vec![root().join("rust/crates/og-setup/src")];
    while let Some(d) = dirs.pop() {
        for e in fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                dirs.push(p);
            } else if p.extension().is_some_and(|x| x == "rs")
                && p.file_name().is_some_and(|n| n != "child.rs")
                && found(&fs::read_to_string(&p).unwrap()) > 0
            {
                bad.push(p);
            }
        }
    }
    assert!(
        bad.is_empty(),
        "start these through og_setup::child: {bad:?}"
    );
}

#[test]
fn child_without_stdin_cannot_read_parent_input() {
    check_child_stdin("child_without_stdin_cannot_read_parent_input", false);
}

#[test]
fn another_commands_stdin_does_not_control_the_child() {
    check_child_stdin("another_commands_stdin_does_not_control_the_child", true);
}

// Test in a subprocess with a line ready on stdin so that an inherited
// descriptor is observable even when the test runner has no terminal.
fn check_child_stdin(test: &str, configure_neighbor: bool) {
    use std::io::Write;
    use std::process::Stdio;

    const PROBE: &str = "OG_INSTALL_STDIN_PROBE";
    if std::env::var_os(PROBE).is_some() {
        let mut child = Command::new("/bin/sh");
        child.args(["-c", "if IFS= read -r line; then exit 7; fi"]);
        if configure_neighbor {
            let mut neighbor = Command::new("/bin/sh");
            neighbor.stdin(Stdio::null());
        }
        let status = og_setup::child::status(&mut child).unwrap();
        assert!(
            status.success(),
            "managed child read parent stdin: {status}"
        );
        return;
    }

    let mut probe = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", test])
        .env(PROBE, "1")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let written = probe.stdin.take().unwrap().write_all(b"parent input\n");
    let out = probe.wait_with_output().unwrap();
    if let Err(error) = written {
        assert_eq!(error.kind(), std::io::ErrorKind::BrokenPipe, "{error}");
    }
    assert!(
        out.status.success(),
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn setup_licence_notices_are_in_the_component_table_and_docs() {
    use og_setup::components::*;
    for (flag, notice) in [
        ("--annotsv-data", ANNOTSV_TERMS),
        ("--clinical-data", PCGR_TERMS),
        ("--exomiser-data", EXOMISER_TERMS),
        ("--consumer-sites", UCSC_CHAIN_TERMS),
        ("--ancient-panel", UCSC_CHAIN_TERMS),
        ("--archaic", UCSC_CHAIN_TERMS),
    ] {
        assert!(
            by_flag(flag).unwrap().terms.contains(&notice),
            "{flag}: {notice}"
        );
        assert!(
            fs::read_to_string(root().join("docs/licences.md"))
                .unwrap()
                .contains(notice),
            "{notice}"
        );
    }
    assert_eq!(by_flag("--cyrius").unwrap().terms, [CYRIUS_TERMS]);
    assert_eq!(by_flag("--prs-academic").unwrap().terms, PRS_ACADEMIC_TERMS);
}
