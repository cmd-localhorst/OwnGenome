//! The raw downloads an installer keeps, as scripts/lib/common.sh handles
//! them: [`adopt`] moves a download an older setup left beside its install
//! into the downloads folder (OG_DOWNLOADS), and [`done_with`] keeps an
//! installed download there, or deletes it under SETUP_KEEP_DOWNLOADS=false.
//!
//! [`mv`], [`rm_rf`] and [`mkdir_p`] are `mv --`, `rm -rf --` and `mkdir -p`
//! for every installer og runs. Each does the plain case itself. Any other
//! case (an error, a move to another filesystem, the same file, `.`, `..`
//! or an empty path) runs the host's own tool on the same arguments, with
//! its stderr written to ERR. So the result and the message are the ones bash gets from coreutils.
//! The one difference: og never asks before it replaces a read-only file,
//! where `mv` asks when stdin is a terminal.

use super::Run;
use crate::fetch;
use std::io::Write;
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// `[ -e PATH ]`: there, following a symlink.
pub fn exists(p: &str) -> bool {
    Path::new(p).exists()
}

/// `[ -f PATH ]`: a regular file, following a symlink.
pub fn is_file(p: &str) -> bool {
    Path::new(p).is_file()
}

/// `[ -r PATH ]`.
fn readable(p: &str) -> bool {
    rustix::fs::access(p, rustix::fs::Access::READ_OK).is_ok()
}

/// TOOL ARGS on the host: true when it exits 0. Its stderr goes to ERR.
fn host(err: &mut dyn Write, tool: &str, args: &[&str]) -> bool {
    let mut c = Command::new(tool);
    c.args(args).stdin(Stdio::null()).stderr(Stdio::piped());
    match crate::child::output(&mut c) {
        Ok(o) => {
            let _ = err.write_all(&o.stderr);
            o.status.success()
        }
        Err(e) => {
            let _ = writeln!(err, "{tool}: {e}");
            false
        }
    }
}

/// `mv -- FROM TO`: FROM moves into TO when TO is a folder (or a symlink
/// to one), else to TO.
pub fn mv(from: &str, to: &str, err: &mut dyn Write) -> bool {
    if let Some(target) = plain_move(from, to)
        && std::fs::rename(from, &target).is_ok()
    {
        return true;
    }
    host(err, "mv", &["--", from, to])
}

/// Atomic `rename(2)` for publishing a staged tree into its final location.
/// Never falls back to a copying `mv`, so an interrupted publish cannot leave
/// a partial directory that a later run would trust.
pub fn rename_atomic(from: &str, to: &str, err: &mut dyn Write) -> bool {
    match std::fs::rename(from, to) {
        Ok(()) => true,
        Err(e)
            if e.kind() == std::io::ErrorKind::CrossesDevices
                || rustix::io::Errno::from_io_error(&e) == Some(rustix::io::Errno::XDEV) =>
        {
            let parent = Path::new(to).parent().unwrap_or_else(|| Path::new("."));
            let _ = writeln!(
                err,
                "ERROR: cannot publish {to} atomically across filesystems ({e}). Check for a mount boundary between the cache folder {to} and its parent {}. Mount the cache storage at the parent or put both folders on the same mount, then retry.",
                parent.display()
            );
            false
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot publish {from} to {to}: {e}");
            false
        }
    }
}

/// Where `mv FROM TO` puts FROM, when a rename does what mv does; `None`
/// leaves the move to the host's mv.
fn plain_move(from: &str, to: &str) -> Option<PathBuf> {
    let src = std::fs::symlink_metadata(from).ok()?;
    if from.ends_with('/') || to.ends_with('/') || from.ends_with("/.") || from == "." {
        return None;
    }
    let to_p = Path::new(to);
    let target = if to_p.is_dir() {
        to_p.join(Path::new(from).file_name()?)
    } else {
        to_p.to_path_buf()
    };
    // mv refuses a move onto the same file (the path itself, a hard link).
    if let Ok(t) = std::fs::symlink_metadata(&target)
        && t.dev() == src.dev()
        && t.ino() == src.ino()
    {
        return None;
    }
    Some(target)
}

/// `rm -rf -- PATH...`: each PATH goes, even when another cannot; true when
/// all are gone.
pub fn rm_rf(paths: &[&str], err: &mut dyn Write) -> bool {
    let mut ok = true;
    for p in paths {
        ok &= rm_one(p, err);
    }
    ok
}

fn rm_one(p: &str, err: &mut dyn Write) -> bool {
    // rm refuses `.`, `..` and `/`; a trailing slash follows a symlink.
    let plain = !p.is_empty()
        && !p.ends_with('/')
        && !p.ends_with("/.")
        && p != "."
        && Path::new(p).file_name().is_some();
    if plain {
        let gone = match std::fs::symlink_metadata(p) {
            Err(e) => e.kind() == std::io::ErrorKind::NotFound,
            Ok(m) if m.is_dir() => std::fs::remove_dir_all(p).is_ok(),
            Ok(_) => std::fs::remove_file(p).is_ok(),
        };
        if gone {
            return true;
        }
    }
    host(err, "rm", &["-rf", "--", p])
}

/// `mkdir -p -- DIR`. An empty DIR goes to the host's mkdir, which refuses
/// it (create_dir_all of "" does nothing and succeeds).
pub fn mkdir_p(dir: &str, err: &mut dyn Write) -> bool {
    (!dir.is_empty() && std::fs::create_dir_all(dir).is_ok())
        || host(err, "mkdir", &["-p", "--", dir])
}

/// `dirname PATH`.
pub fn dirname(p: &str) -> String {
    let t = p.trim_end_matches('/');
    if t.is_empty() {
        return if p.starts_with('/') { "/" } else { "." }.to_owned();
    }
    match t.rfind('/') {
        None => ".".to_owned(),
        Some(i) => match t[..i].trim_end_matches('/') {
            "" => "/".to_owned(),
            d => d.to_owned(),
        },
    }
}

/// The check adopt gives fetch: `fetch URL FILE [KIND VALUE]`.
pub struct Check<'a> {
    pub url: &'a str,
    /// The checksum kind and value; `None` for adopt's URL-only form.
    pub sum: Option<(&'a str, &'a str)>,
}

/// adopt OLD NEW [URL [KIND VALUE]] of common.sh: a raw download (and its
/// `.part`) an older setup left at OLD moves to NEW in the downloads folder.
/// When both are there, one goes only once fetch's check of NEW says which
/// is the download. The check is [`Run::fetch`], with its messages
/// discarded (`> /dev/null 2>&1`). Messages go to OUT, the errors of mv,
/// rm and mkdir to ERR.
pub fn adopt(
    r: &Run,
    old: &str,
    new: &str,
    check: Option<&Check>,
    out: &mut dyn Write,
    err: &mut dyn Write,
) {
    let verify = |file: &str| -> bool {
        let Some(c) = check else { return false };
        let (kind, value) = c.sum.unwrap_or(("", ""));
        r.fetch(c.url, Path::new(file), kind, value, &mut std::io::sink())
    };
    let has_url = check.is_some();
    let has_sum = check.is_some_and(|c| c.sum.is_some());
    adopt_with(old, new, has_url, has_sum, &verify, out, err);
}

/// [`adopt`] with its check given: VERIFY(NEW) is `fetch URL NEW ...`,
/// HAS_URL whether a URL was given (`$# -gt 0`), HAS_SUM whether a checksum
/// came with it (`$# -ge 3`).
pub fn adopt_with(
    old: &str,
    new: &str,
    has_url: bool,
    has_sum: bool,
    verify: &dyn Fn(&str) -> bool,
    out: &mut dyn Write,
    err: &mut dyn Write,
) {
    let old_part = format!("{old}.part");
    if exists(old) && exists(new) {
        // Only files are checked: fetch downloads into a NEW that is no file.
        let has_url = has_url && is_file(old) && is_file(new);
        if has_url && verify(new) {
            // Not kept: a second copy of a checked file in the downloads folder.
            rm_rf(&[old, &old_part], err);
            let _ = writeln!(
                out,
                "  Deleted {old}, left by an older setup: {new} is the same download, checked."
            );
            return;
        }
        let aside = format!("{new}.adopt");
        if has_url && mv(new, &aside, err) {
            if mv(old, new, err) {
                if verify(new) {
                    // Not kept: the copy that failed its check, replaced by the one that passed.
                    rm_rf(&[&aside], err);
                    let _ = writeln!(
                        out,
                        "  {new} failed its check; replaced it with {old}, left by an older setup, which passes."
                    );
                    return;
                }
                if mv(new, old, err) {
                    mv(&aside, new, err);
                }
            } else {
                mv(&aside, new, err);
            }
        }
        let _ = writeln!(
            out,
            "  [WARN] {old}, left by an older setup, and {new} are both here; neither is deleted, as no check says which is the download."
        );
        return;
    }
    for x in ["", ".part"] {
        let ox = format!("{old}{x}");
        let nx = format!("{new}{x}");
        if !exists(&ox) {
            continue;
        }
        if x == ".part" && exists(new) {
            // A whole NEW is there, which fetch checks. A partial copy beside
            // it would be an orphan: it goes once NEW passes the check, and
            // with no check, or one that fails, it stays where it is.
            if has_sum && is_file(new) && verify(new) {
                // Not kept: a partial copy of a checked file in the downloads folder.
                rm_rf(&[&old_part], err);
                let _ = writeln!(
                    out,
                    "  Deleted {old}.part, a partial download left by an older setup: {new} is the whole download, checked."
                );
            } else {
                let _ = writeln!(
                    out,
                    "  [WARN] {old}.part, a partial download left by an older setup, stays: {new} is already there and fetch checks it. Once setup has finished, {old}.part is safe to delete."
                );
            }
        } else if exists(&nx) {
            // Two partial downloads: neither is deleted unchecked. The larger
            // one moves to NEW.part, so fetch resumes the most progress.
            let size = |p: &str| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0);
            let aside = format!("{nx}.adopt");
            let swapped = x == ".part"
                && is_file(&ox)
                && is_file(&nx)
                && readable(&ox)
                && readable(&nx)
                && size(&ox) > size(&nx)
                && mv(&nx, &aside, err)
                && (mv(&ox, &nx, err) || {
                    mv(&aside, &nx, err);
                    false
                })
                && mv(&aside, &ox, err);
            if swapped {
                let _ = writeln!(
                    out,
                    "  [WARN] {old}.part, left by an older setup, was the larger partial download: it resumes at {new}.part, and the smaller one is kept at {old}.part."
                );
            } else {
                let _ = writeln!(
                    out,
                    "  [WARN] {ox}, left by an older setup, and {nx} are both here; neither is deleted, and {nx} is the one fetch uses."
                );
            }
        } else if mkdir_p(&dirname(new), err) && mv(&ox, &nx, err) {
            let _ = writeln!(out, "  Moved {ox}, left by an older setup, to {nx}.");
        }
    }
}

/// done_with FILE... of common.sh: each installed raw download stays in the
/// downloads folder, unless SETUP_KEEP_DOWNLOADS is false; then it goes,
/// with its `.part` and the checksum saved beside it, all three even when
/// one cannot go. The status is the last file's, as the shell loop's is.
pub fn done_with(r: &Run, files: &[&str], out: &mut dyn Write, err: &mut dyn Write) -> bool {
    done_with_keep(r.vars.nonempty("SETUP_KEEP_DOWNLOADS"), files, out, err)
}

/// A read-only status check. Cleanup callers check this again under the lock.
pub(super) fn download_is_absent(archive: &str) -> bool {
    let absent = |path: &str| {
        std::fs::symlink_metadata(path)
            .is_err_and(|error| error.kind() == std::io::ErrorKind::NotFound)
    };
    absent(archive) && absent(&format!("{archive}.part")) && absent(&format!("{archive}.checksum"))
}

/// [`done_with`] with SETUP_KEEP_DOWNLOADS given (`None` when unset or empty).
pub fn done_with_keep(
    keep: Option<&str>,
    files: &[&str],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    if keep.unwrap_or("true") != "false" {
        return true;
    }
    let mut ok = true;
    for &f in files {
        ok = locked_cleanup(f, out, err);
    }
    ok
}

fn locked_cleanup(f: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let dest = Path::new(f);
    // No lock can be created in a missing parent. Nothing can be removed
    // there, so a later writer creating the parent is left alone.
    if dest
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .is_some_and(|p| {
            std::fs::metadata(p).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
        })
    {
        return true;
    }
    match fetch::lock(dest, "Download cleanup", err) {
        Ok(Some(_held)) => done_with_under_lock(f, out, err),
        Ok(None) if download_is_absent(f) => true,
        Ok(None) => {
            let _ = writeln!(err, "ERROR: cannot lock the download {f} for cleanup.");
            false
        }
        Err(()) => false,
    }
}

/// Delete one installed download while the caller holds its fetch lock.
pub(super) fn done_with_under_lock(f: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    if download_is_absent(f) {
        return true;
    }
    let (part, sum) = (format!("{f}.part"), format!("{f}.checksum"));
    let ok = rm_rf(&[f, &part, &sum], err);
    if ok {
        let _ = writeln!(
            out,
            "  Deleted the raw download {f} (SETUP_KEEP_DOWNLOADS=false)."
        );
    }
    ok
}
