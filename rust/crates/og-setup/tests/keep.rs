//! install/keep.rs against what it replaces. adopt and done_with run from
//! scripts/lib/common.sh's own text with the same inputs and compare byte
//! for byte: stdout, stderr and the files left. mv, rm_rf and mkdir_p
//! compare with the host's own `mv --`, `rm -rf --` and `mkdir -p` over the
//! cases an installer meets: the same status, the same stderr and the same
//! files afterwards.
//!
//! The bash side runs from this checkout; each test that reads common.sh's
//! text goes once setup's bash is gone.

use og_setup::install::{Run, Vars, keep};
use std::collections::BTreeMap;
use std::fs;
use std::os::unix::fs::{MetadataExt, PermissionsExt, symlink};
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

/// A fresh folder for NAME. Its name holds a space and an apostrophe, so a
/// path that reaches bash unquoted, or inside single quotes, fails the test.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-setup-keep {name}'s-{}", std::process::id()));
    clear(&d);
    fs::create_dir_all(&d).unwrap();
    d.canonicalize().unwrap()
}

/// D gone, with any folder a case made read-only opened first.
fn clear(d: &Path) {
    if fs::symlink_metadata(d).is_err() {
        return;
    }
    let _ = Command::new("chmod").args(["-R", "u+rwx"]).arg(d).status();
    let _ = fs::remove_dir_all(d);
}

/// Root reads and writes past the modes the permission cases rely on.
fn is_root(d: &Path) -> bool {
    fs::metadata(d).unwrap().uid() == 0
}

/// The text of shell function NAME in scripts/lib/common.sh.
fn common_fn(name: &str) -> String {
    let t = fs::read_to_string(root().join("scripts/lib/common.sh")).unwrap();
    let start = t
        .find(&format!("\n{name}() {{\n"))
        .unwrap_or_else(|| panic!("common.sh has no {name}()"));
    let body = &t[start + 1..];
    let end = body.find("\n}\n").unwrap();
    body[..end + 3].to_owned()
}

/// bash -c SCRIPT with ARGS as its "$@", in DIR with ENV: exit code,
/// stdout, stderr. Paths go in ARGS, never into SCRIPT's text.
fn bash(script: &str, args: &[&str], dir: &Path, env: &[(&str, &str)]) -> (i32, String, String) {
    let mut c = Command::new("bash");
    c.arg("-c").arg(script).arg("bash").args(args);
    c.current_dir(dir).env_clear();
    c.env("PATH", std::env::var("PATH").unwrap_or_default());
    for k in ["LANG", "LC_ALL", "LC_CTYPE", "LC_MESSAGES"] {
        if let Ok(v) = std::env::var(k) {
            c.env(k, v);
        }
    }
    for (k, v) in env {
        c.env(k, v);
    }
    let o = c.output().unwrap();
    (
        o.status.code().unwrap_or(255),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// Every entry under DIR, sorted: a folder, a symlink and its target, or a
/// file and its content.
fn tree(dir: &Path) -> Vec<String> {
    let mut v = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        let Ok(entries) = fs::read_dir(&d) else {
            v.push(format!("{} (unreadable)", d.display()));
            continue;
        };
        for e in entries.flatten() {
            let p = e.path();
            let rel = p.strip_prefix(dir).unwrap().display().to_string();
            let m = fs::symlink_metadata(&p).unwrap();
            if m.file_type().is_symlink() {
                v.push(format!("{rel} -> {}", fs::read_link(&p).unwrap().display()));
            } else if m.is_dir() {
                v.push(format!("{rel}/"));
                stack.push(p);
            } else {
                v.push(format!(
                    "{rel} {}",
                    fs::read_to_string(&p).unwrap_or_default()
                ));
            }
        }
    }
    v.sort();
    v
}

fn run_for(genome: &Path, downloads: &Path, keep_downloads: bool) -> Run {
    let mut m = BTreeMap::new();
    m.insert("PATH".to_owned(), std::env::var("PATH").unwrap_or_default());
    m.insert(
        "OG_DOWNLOADS".to_owned(),
        downloads.to_string_lossy().into_owned(),
    );
    let mut err = Vec::new();
    Run::new(
        &root(),
        Vars::from_map(m),
        "./scripts/setup.sh",
        &genome.to_string_lossy(),
        keep_downloads,
        &mut err,
    )
    .unwrap_or_else(|c| panic!("Run::new exited {c}: {}", String::from_utf8_lossy(&err)))
}

#[test]
fn adopt_validates_copies_and_preserves_resumable_partials() {
    let d = scratch("adopt");
    let old = d.join("old.tar");
    let new = d.join("new.tar");
    let old_part = d.join("old.tar.part");
    let new_part = d.join("new.tar.part");
    let adopt = |has_url, has_checksum| {
        let verify = |file: &str| fs::read_to_string(file).is_ok_and(|body| body == "good");
        let mut err = Vec::new();
        keep::adopt_with(
            &old.to_string_lossy(),
            &new.to_string_lossy(),
            has_url,
            has_checksum,
            &verify,
            &mut Vec::new(),
            &mut err,
        );
        assert!(err.is_empty(), "{}", String::from_utf8_lossy(&err));
    };

    fs::write(&old, "good").unwrap();
    fs::write(&new, "bad").unwrap();
    adopt(false, false);
    assert_eq!(fs::read_to_string(&old).unwrap(), "good");
    assert_eq!(fs::read_to_string(&new).unwrap(), "bad");
    adopt(true, true);
    assert!(!old.exists());
    assert_eq!(fs::read_to_string(&new).unwrap(), "good");

    fs::write(&old, "good").unwrap();
    fs::write(&old_part, "old-part").unwrap();
    adopt(true, true);
    assert!(!old.exists());
    assert!(!old_part.exists());
    fs::remove_file(&new).unwrap();

    fs::write(&old_part, "long download").unwrap();
    fs::write(&new_part, "short").unwrap();
    adopt(true, true);
    assert_eq!(fs::read_to_string(&new_part).unwrap(), "long download");
    assert_eq!(fs::read_to_string(&old_part).unwrap(), "short");
    clear(&d);
}

/// done_with against common.sh's: kept by default; deleted with its .part
/// and .checksum under SETUP_KEEP_DOWNLOADS=false, all three even when one
/// cannot go; the same messages, errors and status, the last file's.
#[test]
fn done_with_is_common_sh_s() {
    let d = scratch("done");
    let stuck_cases = if is_root(&d) {
        vec![false]
    } else {
        vec![false, true]
    };
    let mut n = 0;
    for keep_all in [true, false] {
        for present in [true, false] {
            for &stuck in &stuck_cases {
                for order in [
                    &["a.tgz"][..],
                    &["a.tgz", "gone.tgz"],
                    &["gone.tgz", "a.tgz"],
                ] {
                    let mut seen = Vec::new();
                    for side in ["bash", "og"] {
                        clear(&d);
                        fs::create_dir_all(d.join("dl")).unwrap();
                        let f = d.join("dl/a.tgz");
                        if present {
                            for x in ["", ".part", ".checksum"] {
                                fs::write(format!("{}{x}", f.display()), "x").unwrap();
                            }
                        }
                        if stuck {
                            // A .part rm cannot finish: a file in a read-only folder.
                            let part = d.join("dl/a.tgz.part");
                            let _ = fs::remove_file(&part);
                            fs::create_dir_all(part.join("sub")).unwrap();
                            fs::write(part.join("sub/f"), "x").unwrap();
                            fs::set_permissions(
                                part.join("sub"),
                                fs::Permissions::from_mode(0o555),
                            )
                            .unwrap();
                        }
                        let files: Vec<String> = order
                            .iter()
                            .map(|n| d.join("dl").join(n).to_string_lossy().into_owned())
                            .collect();
                        let keep_v = if keep_all { "true" } else { "false" };
                        let (ok, said, errs) = if side == "bash" {
                            let s = format!("{}\ndone_with \"$@\"", common_fn("done_with"));
                            let names: Vec<&str> = files.iter().map(String::as_str).collect();
                            let (code, said, e) =
                                bash(&s, &names, &d, &[("SETUP_KEEP_DOWNLOADS", keep_v)]);
                            (code == 0, said, e)
                        } else {
                            let r = run_for(&d.join("g"), &d.join("dl"), keep_all);
                            let (mut out, mut err) = (Vec::new(), Vec::new());
                            let names: Vec<&str> = files.iter().map(String::as_str).collect();
                            let ok = keep::done_with(&r, &names, &mut out, &mut err);
                            (
                                ok,
                                String::from_utf8(out).unwrap(),
                                String::from_utf8(err).unwrap(),
                            )
                        };
                        seen.push((ok, said, errs, tree(&d.join("dl"))));
                    }
                    assert_eq!(
                        seen[1], seen[0],
                        "done_with keep {keep_all} present {present} stuck {stuck} {order:?}: og (left), bash (right)"
                    );
                    n += 1;
                }
            }
        }
    }
    assert_eq!(n, 12 * stuck_cases.len());
    clear(&d);
}

/// A case of the host comparison: what to plant under the scratch folder D,
/// and the arguments, each with `D` standing for D.
struct Case {
    name: &'static str,
    plant: fn(&Path),
    args: &'static [&'static str],
    /// Needs a mode root ignores.
    modes: bool,
}

fn file(p: &Path, t: &str) {
    fs::create_dir_all(p.parent().unwrap()).unwrap();
    fs::write(p, t).unwrap();
}

fn read_only(p: &Path) {
    fs::set_permissions(p, fs::Permissions::from_mode(0o555)).unwrap();
}

/// Each case run by the host's TOOL (with FLAGS) and by OG on the same
/// files: the same status, stderr and files afterwards.
fn same_as_host(
    name: &str,
    tool: &str,
    flags: &[&str],
    cases: &[Case],
    og: &dyn Fn(&[String], &mut Vec<u8>) -> bool,
) {
    let d = scratch(name);
    let root_user = is_root(&d);
    let mut n = 0;
    for c in cases {
        if c.modes && root_user {
            continue;
        }
        let args: Vec<String> = c
            .args
            .iter()
            .map(|a| a.replace('D', &d.to_string_lossy()))
            .collect();
        let mut seen = Vec::new();
        for side in ["host", "og"] {
            clear(&d);
            fs::create_dir_all(&d).unwrap();
            (c.plant)(&d);
            let (ok, err) = if side == "host" {
                let o = Command::new(tool).args(flags).args(&args).output().unwrap();
                (
                    o.status.success(),
                    String::from_utf8_lossy(&o.stderr).into_owned(),
                )
            } else {
                let mut err = Vec::new();
                let ok = og(&args, &mut err);
                (ok, String::from_utf8(err).unwrap())
            };
            seen.push((ok, err, tree(&d)));
        }
        assert_eq!(
            seen[1], seen[0],
            "{tool} case {}: og (left), host (right)",
            c.name
        );
        n += 1;
    }
    assert!(n >= cases.len() / 2, "{n} of {} cases ran", cases.len());
    clear(&d);
}

#[test]
fn mv_is_the_host_s() {
    let cases = [
        Case {
            name: "a rename",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a", "D/b"],
            modes: false,
        },
        Case {
            name: "onto a file",
            plant: |d| {
                file(&d.join("a"), "a");
                file(&d.join("b"), "b")
            },
            args: &["D/a", "D/b"],
            modes: false,
        },
        Case {
            name: "into a folder",
            plant: |d| {
                file(&d.join("a"), "a");
                fs::create_dir(d.join("t")).unwrap()
            },
            args: &["D/a", "D/t"],
            modes: false,
        },
        Case {
            name: "into a symlinked folder",
            plant: |d| {
                file(&d.join("a"), "a");
                fs::create_dir(d.join("t")).unwrap();
                symlink("t", d.join("l")).unwrap()
            },
            args: &["D/a", "D/l"],
            modes: false,
        },
        Case {
            name: "a folder into a folder",
            plant: |d| {
                file(&d.join("s/f"), "f");
                fs::create_dir(d.join("t")).unwrap()
            },
            args: &["D/s", "D/t"],
            modes: false,
        },
        Case {
            name: "a folder onto a full one inside",
            plant: |d| {
                file(&d.join("s/f"), "f");
                file(&d.join("t/s/g"), "g")
            },
            args: &["D/s", "D/t"],
            modes: false,
        },
        Case {
            name: "a folder onto a file",
            plant: |d| {
                file(&d.join("s/f"), "f");
                file(&d.join("e"), "e")
            },
            args: &["D/s", "D/e"],
            modes: false,
        },
        Case {
            name: "a file onto a folder inside",
            plant: |d| {
                file(&d.join("a"), "a");
                file(&d.join("t/a/x"), "x")
            },
            args: &["D/a", "D/t"],
            modes: false,
        },
        Case {
            name: "no source",
            plant: |_| {},
            args: &["D/nope", "D/b"],
            modes: false,
        },
        Case {
            name: "the same file",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a", "D/a"],
            modes: false,
        },
        Case {
            name: "a hard link",
            plant: |d| {
                file(&d.join("a"), "a");
                fs::hard_link(d.join("a"), d.join("b")).unwrap()
            },
            args: &["D/a", "D/b"],
            modes: false,
        },
        Case {
            name: "into itself",
            plant: |d| file(&d.join("s/in/f"), "f"),
            args: &["D/s", "D/s/in"],
            modes: false,
        },
        Case {
            name: "no target folder",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a", "D/nodir/a"],
            modes: false,
        },
        Case {
            name: "onto a dangling symlink",
            plant: |d| {
                file(&d.join("a"), "a");
                symlink("nowhere", d.join("l")).unwrap()
            },
            args: &["D/a", "D/l"],
            modes: false,
        },
        Case {
            name: "a symlink",
            plant: |d| {
                file(&d.join("a"), "a");
                symlink("a", d.join("l")).unwrap()
            },
            args: &["D/l", "D/m"],
            modes: false,
        },
        Case {
            name: "a trailing slash",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a", "D/b/"],
            modes: false,
        },
        Case {
            name: "odd names",
            plant: |d| file(&d.join("it's a\tb"), "q"),
            args: &["D/it's a\tb", "D/nodir/x"],
            modes: false,
        },
        Case {
            name: "a read-only folder",
            plant: |d| {
                file(&d.join("a"), "a");
                fs::create_dir(d.join("ro")).unwrap();
                read_only(&d.join("ro"))
            },
            args: &["D/a", "D/ro"],
            modes: true,
        },
        Case {
            name: "out of a read-only folder",
            plant: |d| {
                file(&d.join("ro/a"), "a");
                read_only(&d.join("ro"))
            },
            args: &["D/ro/a", "D/b"],
            modes: true,
        },
    ];
    same_as_host("mv", "mv", &["--"], &cases, &|a, err| {
        keep::mv(&a[0], &a[1], err)
    });
}

#[test]
fn rm_rf_is_the_host_s() {
    let cases = [
        Case {
            name: "nothing there",
            plant: |_| {},
            args: &["D/nope"],
            modes: false,
        },
        Case {
            name: "a file",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a"],
            modes: false,
        },
        Case {
            name: "a tree",
            plant: |d| {
                file(&d.join("t/a/b"), "b");
                file(&d.join("t/c"), "c")
            },
            args: &["D/t"],
            modes: false,
        },
        Case {
            name: "a symlink to a folder",
            plant: |d| {
                file(&d.join("t/a"), "a");
                symlink("t", d.join("l")).unwrap()
            },
            args: &["D/l"],
            modes: false,
        },
        Case {
            name: "a dangling symlink",
            plant: |d| symlink("nowhere", d.join("l")).unwrap(),
            args: &["D/l"],
            modes: false,
        },
        Case {
            name: "dot",
            plant: |d| file(&d.join("t/a"), "a"),
            args: &["D/t/."],
            modes: false,
        },
        Case {
            name: "dot dot",
            plant: |d| file(&d.join("t/a"), "a"),
            args: &["D/t/.."],
            modes: false,
        },
        Case {
            name: "under a file",
            plant: |d| file(&d.join("a"), "a"),
            args: &["D/a/b"],
            modes: false,
        },
        Case {
            name: "several",
            plant: |d| {
                file(&d.join("a"), "a");
                file(&d.join("b/c"), "c")
            },
            args: &["D/a", "D/nope", "D/b"],
            modes: false,
        },
        Case {
            name: "odd names",
            plant: |d| file(&d.join("it's a\tb/f"), "q"),
            args: &["D/it's a\tb"],
            modes: false,
        },
        Case {
            name: "a read-only folder inside",
            plant: |d| {
                file(&d.join("t/ro/f"), "f");
                file(&d.join("t/g"), "g");
                read_only(&d.join("t/ro"))
            },
            args: &["D/t"],
            modes: true,
        },
        Case {
            name: "one of several stuck",
            plant: |d| {
                file(&d.join("k1"), "1");
                file(&d.join("rod/k2"), "2");
                file(&d.join("k3"), "3");
                read_only(&d.join("rod"))
            },
            args: &["D/k1", "D/rod/k2", "D/k3"],
            modes: true,
        },
        Case {
            name: "an unreadable folder",
            plant: |d| {
                file(&d.join("t/f"), "f");
                fs::set_permissions(d.join("t"), fs::Permissions::from_mode(0o000)).unwrap()
            },
            args: &["D/t"],
            modes: true,
        },
    ];
    same_as_host("rm", "rm", &["-rf", "--"], &cases, &|a, err| {
        let p: Vec<&str> = a.iter().map(String::as_str).collect();
        keep::rm_rf(&p, err)
    });
}

#[test]
fn mkdir_p_is_the_host_s() {
    let cases = [
        Case {
            name: "new folders",
            plant: |_| {},
            args: &["D/a/b/c"],
            modes: false,
        },
        Case {
            name: "already there",
            plant: |d| fs::create_dir(d.join("a")).unwrap(),
            args: &["D/a"],
            modes: false,
        },
        Case {
            name: "under a file",
            plant: |d| file(&d.join("f"), "f"),
            args: &["D/f/y"],
            modes: false,
        },
        Case {
            name: "a file there",
            plant: |d| file(&d.join("f"), "f"),
            args: &["D/f"],
            modes: false,
        },
        Case {
            name: "under a read-only folder",
            plant: |d| {
                fs::create_dir(d.join("ro")).unwrap();
                read_only(&d.join("ro"))
            },
            args: &["D/ro/new"],
            modes: true,
        },
        Case {
            name: "an empty path",
            plant: |_| {},
            args: &[""],
            modes: false,
        },
    ];
    same_as_host("mkdir", "mkdir", &["-p", "--"], &cases, &|a, err| {
        keep::mkdir_p(&a[0], err)
    });
}

#[test]
fn dirname_is_the_host_s() {
    for p in [
        "a", "a/b", "/a", "/a/b/", "a//b", "a/b//", "/", "///", ".", "..", "", "/a/", "a/",
    ] {
        let o = Command::new("dirname").arg(p).output().unwrap();
        let host = String::from_utf8_lossy(&o.stdout)
            .trim_end_matches('\n')
            .to_owned();
        assert_eq!(keep::dirname(p), host, "dirname {p:?}");
    }
}
