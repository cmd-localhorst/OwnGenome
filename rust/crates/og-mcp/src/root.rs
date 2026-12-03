//! The confined reader. Every file the server reads under the genome folder
//! is opened part by part from the folder's own descriptor, never through a
//! link, and must be a regular file under its size cap. A read records the
//! file's identity before and after; a file that changed is read once more,
//! then refused.

use rustix::fs::{FileType, Mode, OFlags, Stat};
use rustix::io::Errno;
use std::fs::File;
use std::io::Read;
use std::os::fd::OwnedFd;
use std::path::Path;

/// Why a file could not be read. A file that is missing, a link, not a
/// regular file or outside the folder are one case: the answer must not
/// tell them apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadError {
    Missing,
    TooLarge,
    /// It changed while it was read, twice in a row.
    Updating,
    /// Any other error of the file system.
    Unreadable,
}

/// The genome folder, opened once.
pub struct Root {
    dir: OwnedFd,
}

const DIR: OFlags = OFlags::RDONLY
    .union(OFlags::DIRECTORY)
    .union(OFlags::NOFOLLOW)
    .union(OFlags::CLOEXEC);
// NONBLOCK: a FIFO planted under a file's name must not hang the open.
const FILE: OFlags = OFlags::RDONLY
    .union(OFlags::NOFOLLOW)
    .union(OFlags::CLOEXEC)
    .union(OFlags::NONBLOCK);

fn part_ok(p: &str) -> bool {
    !p.is_empty() && p != "." && p != ".." && !p.contains('/') && !p.contains('\0')
}

fn missing(e: Errno) -> ReadError {
    if e == Errno::NOENT || e == Errno::LOOP || e == Errno::NOTDIR || e == Errno::MLINK {
        ReadError::Missing
    } else {
        ReadError::Unreadable
    }
}

type Identity = (u64, u64, i64, i64, i64);

fn identity(st: &Stat) -> Identity {
    #[allow(clippy::unnecessary_cast, clippy::useless_conversion)]
    (
        st.st_dev as u64,
        st.st_ino as u64,
        st.st_size as i64,
        st.st_mtime as i64,
        st.st_mtime_nsec as i64,
    )
}

impl Root {
    pub fn open(path: &Path) -> std::io::Result<Root> {
        let dir = rustix::fs::open(path, DIR.difference(OFlags::NOFOLLOW), Mode::empty())?;
        Ok(Root { dir })
    }

    /// The folder `parts` names under the root, opened without links.
    fn dir_of(&self, parts: &[&str]) -> Result<OwnedFd, ReadError> {
        let mut dir = rustix::io::dup(&self.dir).map_err(|_| ReadError::Unreadable)?;
        for p in parts {
            if !part_ok(p) {
                return Err(ReadError::Missing);
            }
            dir = rustix::fs::openat(&dir, *p, DIR, Mode::empty()).map_err(missing)?;
        }
        Ok(dir)
    }

    fn open_file(&self, parts: &[&str]) -> Result<(OwnedFd, Stat), ReadError> {
        let (name, dirs) = parts.split_last().ok_or(ReadError::Missing)?;
        if !part_ok(name) {
            return Err(ReadError::Missing);
        }
        let dir = self.dir_of(dirs)?;
        let fd = rustix::fs::openat(&dir, *name, FILE, Mode::empty()).map_err(missing)?;
        let st = rustix::fs::fstat(&fd).map_err(|_| ReadError::Unreadable)?;
        if FileType::from_raw_mode(st.st_mode) != FileType::RegularFile {
            return Err(ReadError::Missing);
        }
        Ok((fd, st))
    }

    fn read_once(&self, parts: &[&str], cap: u64) -> Result<(Vec<u8>, bool), ReadError> {
        let (fd, before) = self.open_file(parts)?;
        #[allow(clippy::unnecessary_cast)]
        if before.st_size as u64 > cap {
            return Err(ReadError::TooLarge);
        }
        let file = File::from(fd);
        let mut bytes = Vec::new();
        (&file)
            .take(cap + 1)
            .read_to_end(&mut bytes)
            .map_err(|_| ReadError::Unreadable)?;
        if bytes.len() as u64 > cap {
            return Err(ReadError::TooLarge);
        }
        let after = rustix::fs::fstat(&file).map_err(|_| ReadError::Unreadable)?;
        let again = self.open_file(parts).map(|(_, st)| identity(&st));
        let same = identity(&before) == identity(&after)
            && again == Ok(identity(&before))
            && bytes.len() as u64 == identity(&before).2 as u64;
        Ok((bytes, same))
    }

    /// Whether no entry at all, not even a link, sits at `parts`. Any error
    /// other than "no such entry" counts as an entry (fail closed).
    pub fn is_absent(&self, parts: &[&str]) -> bool {
        let Some((name, dirs)) = parts.split_last() else {
            return false;
        };
        if !part_ok(name) {
            return false;
        }
        let Ok(dir) = self.dir_of(dirs) else {
            return false;
        };
        matches!(
            rustix::fs::statat(&dir, *name, rustix::fs::AtFlags::SYMLINK_NOFOLLOW),
            Err(Errno::NOENT)
        )
    }

    /// The bytes of the file `parts` names under the root, at most `cap`.
    pub fn read(&self, parts: &[&str], cap: u64) -> Result<Vec<u8>, ReadError> {
        for _ in 0..2 {
            let (bytes, same) = self.read_once(parts, cap)?;
            if same {
                return Ok(bytes);
            }
        }
        Err(ReadError::Updating)
    }

    /// Whether the folder names under the root can all be read, with no
    /// error at any step: the root itself, each folder in it, and the
    /// family files of each. `og mcp` reads who is a child through
    /// `og_live`'s family reader, which skips a folder it cannot read; this
    /// scan, through the root's own descriptor, makes any such folder count
    /// as a family that cannot be read (fail closed). Returns the names of
    /// the family folders it found, or `None` on any error.
    pub fn family_folders(&self) -> Option<Vec<String>> {
        let dir = self.dir_of(&[]).ok()?;
        let mut names = Vec::new();
        let mut entries = rustix::fs::Dir::read_from(&dir).ok()?;
        for entry in entries.by_ref() {
            let entry = entry.ok()?;
            let name = entry.file_name().to_str().ok()?.to_owned();
            if name.starts_with('.') {
                continue;
            }
            let st = rustix::fs::statat(&dir, name.as_str(), rustix::fs::AtFlags::SYMLINK_NOFOLLOW)
                .ok()?;
            match FileType::from_raw_mode(st.st_mode) {
                FileType::Directory => {}
                // A link may point at a family folder this scan cannot see.
                FileType::Symlink => return None,
                _ => continue,
            }
            let sub = rustix::fs::openat(&dir, name.as_str(), DIR, Mode::empty()).ok()?;
            let mut family = false;
            for marker in og_pedigree::layout::MARKERS {
                match rustix::fs::statat(&sub, marker, rustix::fs::AtFlags::SYMLINK_NOFOLLOW) {
                    Ok(m) if FileType::from_raw_mode(m.st_mode) == FileType::RegularFile => {
                        rustix::fs::openat(&sub, marker, FILE, Mode::empty()).ok()?;
                        family = true;
                    }
                    Ok(_) => return None,
                    Err(e) if e == Errno::NOENT => {}
                    Err(_) => return None,
                }
            }
            if family {
                names.push(name);
            }
        }
        names.sort();
        Some(names)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::{PermissionsExt, symlink};

    fn scratch(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("og-mcp-root-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("root/S1/logs")).unwrap();
        std::fs::create_dir_all(d.join("outside")).unwrap();
        d
    }

    #[test]
    fn reads_a_file_and_refuses_links_parents_and_caps() {
        let d = scratch("read");
        let r = d.join("root");
        std::fs::write(r.join("S1/summary.json"), "{}").unwrap();
        std::fs::write(d.join("outside/secret.json"), "{\"x\":1}").unwrap();
        symlink(d.join("outside/secret.json"), r.join("S1/link.json")).unwrap();
        symlink(d.join("outside"), r.join("S2")).unwrap();
        std::fs::create_dir(r.join("S1/dir.json")).unwrap();
        let root = Root::open(&r).unwrap();
        assert_eq!(root.read(&["S1", "summary.json"], 10).unwrap(), b"{}");
        assert_eq!(root.read(&["S1", "link.json"], 10), Err(ReadError::Missing));
        assert_eq!(
            root.read(&["S2", "secret.json"], 10),
            Err(ReadError::Missing)
        );
        assert_eq!(
            root.read(&["S1", "..", "outside"], 10),
            Err(ReadError::Missing)
        );
        assert_eq!(root.read(&["S1/summary.json"], 10), Err(ReadError::Missing));
        assert_eq!(root.read(&["S1", "dir.json"], 10), Err(ReadError::Missing));
        assert_eq!(root.read(&["S1", "nothing"], 10), Err(ReadError::Missing));
        assert_eq!(
            root.read(&["S1", "summary.json"], 1),
            Err(ReadError::TooLarge)
        );
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_fifo_is_not_a_file_and_does_not_hang() {
        let d = scratch("fifo");
        let r = d.join("root");
        rustix::fs::mknodat(
            rustix::fs::CWD,
            r.join("S1/summary.json"),
            FileType::Fifo,
            Mode::from_raw_mode(0o600),
            0,
        )
        .unwrap();
        let root = Root::open(&r).unwrap();
        assert_eq!(
            root.read(&["S1", "summary.json"], 10),
            Err(ReadError::Missing)
        );
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn family_scan_fails_closed() {
        let d = scratch("family");
        let r = d.join("root");
        std::fs::create_dir_all(r.join("FAM")).unwrap();
        std::fs::write(r.join("FAM/members.tsv"), "sample\tfather\n").unwrap();
        let root = Root::open(&r).unwrap();
        assert_eq!(root.family_folders(), Some(vec!["FAM".to_owned()]));
        // A folder the scan cannot open: every sample counts as a child.
        std::fs::create_dir_all(r.join("LOCKED")).unwrap();
        std::fs::set_permissions(r.join("LOCKED"), std::fs::Permissions::from_mode(0o000)).unwrap();
        let locked = Root::open(&r).unwrap().family_folders();
        std::fs::set_permissions(r.join("LOCKED"), std::fs::Permissions::from_mode(0o700)).unwrap();
        // root may open anything, so this half only runs as another user.
        if !rustix::process::geteuid().is_root() {
            assert_eq!(locked, None);
        }
        symlink(d.join("outside"), r.join("LINKED")).unwrap();
        assert_eq!(Root::open(&r).unwrap().family_folders(), None);
        std::fs::remove_dir_all(&d).unwrap();
    }
}
