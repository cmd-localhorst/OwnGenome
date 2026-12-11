//! setup's container runs, as scripts/lib/common.sh's run_in builds them:
//! `ENGINE run --rm` with
//!
//! - `--network none --hostname localhost`, unless the run asks for the
//!   network (`net`): with no network the container name does not resolve,
//!   and a JVM that logs through log4j2 then prints the error to stdout;
//! - `--user UID:GID -e HOME=/tmp`, or `--user 0:0` for an image that
//!   cannot run unprivileged (`root`);
//! - the install folder read-only at `/genome`, the downloads folder
//!   read-only at `/downloads` when it lies outside it, and each `rw`
//!   folder (inside one of them) writable at its container path ([`cpath`]);
//! - SAMPLE's folder writable at `/genome/SAMPLE` when SAMPLE is set;
//!
//! then the caller's own engine options, the image and its command. The
//! engine is CONTAINER_ENGINE (docker by default); the files og writes
//! itself keep umask 077, which `og setup install` sets.

use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

/// The container path of HOST inside the install folder GENOME (or the
/// downloads folder DOWNLOADS), or common.sh's message.
fn trim_slash(s: &str) -> &str {
    let t = s.trim_end_matches('/');
    if t.is_empty() && !s.is_empty() {
        "/"
    } else {
        t
    }
}

fn sub_path<'a>(base: &str, host: &'a str) -> Option<&'a str> {
    if base == "/" {
        host.starts_with('/').then_some(host)
    } else {
        host.strip_prefix(base).filter(|r| r.starts_with('/'))
    }
}

pub fn cpath(genome: &str, downloads: Option<&str>, host: &str) -> Result<String, String> {
    let g = trim_slash(genome);
    if host == g {
        return Ok("/genome".to_owned());
    }
    if let Some(rest) = sub_path(g, host) {
        return Ok(format!("/genome{rest}"));
    }
    if let Some(dl) = downloads.map(trim_slash).filter(|d| !d.is_empty())
        && let Some(rest) = sub_path(dl, host)
    {
        return Ok(format!("/downloads{rest}"));
    }
    Err(format!(
        "ERROR: {host} is outside GENOME_DIR ({g}); containers only see GENOME_DIR (and OG_DOWNLOADS)."
    ))
}

/// One container run.
#[derive(Debug, Clone, Default)]
pub struct RunIn {
    /// `--net`: the run downloads something.
    pub net: bool,
    /// `--root`: the container runs as root.
    pub root: bool,
    /// `--rw DIR`: folders made writable, in order.
    pub rw: Vec<String>,
}

/// What a run is placed in: the install and downloads folders, SAMPLE, and
/// the caller's user and group.
#[derive(Debug, Clone)]
pub struct Place {
    pub genome: String,
    pub downloads: Option<String>,
    pub sample: Option<String>,
    pub uid: u32,
    pub gid: u32,
}

impl Place {
    /// From GENOME_DIR, OG_DOWNLOADS and SAMPLE of VARS, and this process's
    /// user and group.
    pub fn from_vars(v: &crate::install::Vars) -> Place {
        Place {
            genome: v.get("GENOME_DIR").unwrap_or("").to_owned(),
            downloads: v.nonempty("OG_DOWNLOADS").map(str::to_owned),
            sample: v.nonempty("SAMPLE").map(str::to_owned),
            uid: rustix::process::getuid().as_raw(),
            gid: rustix::process::getgid().as_raw(),
        }
    }
}

impl RunIn {
    /// Give the actual installer run a name so the child registry can
    /// remove it from the daemon during setup shutdown.
    pub(crate) fn managed_argv(
        &self,
        p: &Place,
        rest: &[String],
    ) -> Result<(Vec<String>, String), String> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let time = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos();
        let sequence = NEXT.fetch_add(1, Ordering::Relaxed);
        let name = format!("og-setup-{}-{time}-{sequence}", std::process::id());
        let mut argv = self.argv(p, rest)?;
        let options_end = argv.len() - rest.len();
        argv.splice(options_end..options_end, ["--name".into(), name.clone()]);
        Ok((argv, name))
    }

    /// The engine's arguments, before the caller's own (REST: engine
    /// options, the image, its command), as run_in builds them; the folders
    /// it makes writable are created.
    pub fn argv(&self, p: &Place, rest: &[String]) -> Result<Vec<String>, String> {
        let mut extra = Vec::new();
        for d in &self.rw {
            let c = cpath(&p.genome, p.downloads.as_deref(), d)?;
            std::fs::create_dir_all(d).map_err(|e| format!("ERROR: cannot make {d}: {e}"))?;
            extra.extend(["-v".to_owned(), format!("{d}:{c}")]);
        }
        let mut a: Vec<String> = vec!["run".into(), "--rm".into()];
        if !self.net {
            a.extend([
                "--network".into(),
                "none".into(),
                "--hostname".into(),
                "localhost".into(),
            ]);
        }
        if self.root {
            a.extend(["--user".into(), "0:0".into()]);
        } else {
            a.extend([
                "--user".into(),
                format!("{}:{}", p.uid, p.gid),
                "-e".into(),
                "HOME=/tmp".into(),
            ]);
        }
        let g = trim_slash(&p.genome);
        a.extend(["-v".into(), format!("{g}:/genome:ro")]);
        if let Some(dl) = &p.downloads {
            let dl_t = trim_slash(dl);
            let inside = dl_t == g || sub_path(g, dl_t).is_some();
            if !inside && Path::new(dl_t).is_dir() {
                a.extend(["-v".into(), format!("{dl_t}:/downloads:ro")]);
            }
        }
        if let Some(s) = &p.sample {
            let host = format!("{g}/{s}");
            std::fs::create_dir_all(&host)
                .map_err(|e| format!("ERROR: cannot make {host}: {e}"))?;
            a.extend(["-v".into(), format!("{host}:/genome/{s}")]);
        }
        a.extend(extra);
        a.extend(rest.iter().cloned());
        Ok(a)
    }

    /// Runs it with ENGINE; the engine's exit code (1 when it could not
    /// start), its output on the terminal. Its stdin is empty: `run` passes
    /// no `-i`, so the container reads none, and the engine, in a process
    /// group of its own ([`crate::child`]), must not read the terminal.
    pub fn run(&self, engine: &str, p: &Place, rest: &[String]) -> Result<i32, String> {
        use std::io::Write;
        let (a, name) = self.managed_argv(p, rest)?;
        let _ = std::io::stdout().flush();
        Ok(crate::child::container_status(
            Command::new(engine)
                .args(&a)
                .stdin(std::process::Stdio::null()),
            name,
        )
        .map_or(1, exit_code))
    }
}

#[cfg(unix)]
fn exit_code(s: std::process::ExitStatus) -> i32 {
    use std::os::unix::process::ExitStatusExt;
    s.code()
        .or_else(|| s.signal().map(|sig| 128 + sig))
        .unwrap_or(1)
}

#[cfg(not(unix))]
fn exit_code(s: std::process::ExitStatus) -> i32 {
    s.code().unwrap_or(1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn installer_runs_get_distinct_names_before_the_image() {
        let place = Place {
            genome: "/data/genome".into(),
            downloads: None,
            sample: None,
            uid: 1000,
            gid: 1000,
        };
        let run = RunIn::default();
        let args = ["example/tool:1.0".into(), "work".into()];
        let (first, name) = run.managed_argv(&place, &args).unwrap();
        let (_, next_name) = run.managed_argv(&place, &args).unwrap();
        assert_ne!(name, next_name);
        assert_eq!(
            &first[first.len() - 4..],
            ["--name", &name, "example/tool:1.0", "work"]
        );
    }

    #[test]
    fn cpath_matches_bash_trailing_slashes_and_rejects_downloads_root() {
        assert!(cpath("/data/genome", Some("/mnt/dl"), "/mnt/dl").is_err());
        assert_eq!(
            cpath("/data/genome/", None, "/data/genome/ref"),
            Ok("/genome/ref".to_owned())
        );
        assert_eq!(
            cpath("/data/genome/", None, "/data/genome/ref/"),
            Ok("/genome/ref/".to_owned())
        );
        assert_eq!(
            cpath("/data/genome/", Some("/mnt/dl/"), "/mnt/dl/sub/"),
            Ok("/downloads/sub/".to_owned())
        );
        let d = std::env::temp_dir().join(format!("og-engine-slash-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        let dl = d.join("downloads");
        std::fs::create_dir_all(&dl).unwrap();
        let place = Place {
            genome: format!("{}/", d.display()),
            downloads: Some(dl.to_string_lossy().into_owned()),
            sample: None,
            uid: 1000,
            gid: 1000,
        };
        let argv = RunIn::default().argv(&place, &["img".into()]).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        assert!(
            !argv.iter().any(|a| a.ends_with(":/downloads:ro")),
            "redundant /downloads mount added: {argv:?}"
        );
    }

    #[cfg(unix)]
    #[test]
    fn run_preserves_signal_exit_code() {
        use std::os::unix::fs::PermissionsExt;
        let d = std::env::temp_dir().join(format!("og-engine-sig-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let script = d.join("kill.sh");
        std::fs::write(
            &script,
            r#"#!/bin/sh
case "$1" in
    run) kill -9 "$$" ;;
    ps) exit 0 ;;
    *) exit 2 ;;
esac
"#,
        )
        .unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        let place = Place {
            genome: d.to_string_lossy().into_owned(),
            downloads: None,
            sample: None,
            uid: 1000,
            gid: 1000,
        };
        let code = RunIn::default()
            .run(&script.to_string_lossy(), &place, &[])
            .unwrap();
        let _ = std::fs::remove_dir_all(&d);
        assert_eq!(code, 137);
    }
}
