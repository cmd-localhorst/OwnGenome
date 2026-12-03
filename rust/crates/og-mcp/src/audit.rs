//! The audit log: one JSON line per tool call in the state folder's
//! `mcp-audit.jsonl`, mode 0600. It says who called what and how it ended,
//! never what was asked or answered: no query value, gene, genotype,
//! finding id or response content. It rotates at 10 MB and keeps one old
//! file. When a line cannot be written, the call fails and returns nothing.

use serde::Serialize;
use std::fs::OpenOptions;
use std::io::Write;
use std::os::unix::fs::OpenOptionsExt;
use std::path::{Path, PathBuf};

const ROTATE_AT: u64 = 10 * 1024 * 1024;

/// One call.
#[derive(Serialize)]
pub struct Line<'a> {
    pub utc: String,
    pub client: &'a str,
    pub client_version: &'a str,
    pub tool: &'a str,
    pub sample: Option<&'a str>,
    pub share: &'a str,
    pub outcome: &'a str,
    pub bytes: usize,
}

pub struct Audit {
    path: PathBuf,
}

impl Audit {
    pub fn new(state_dir: &Path) -> Audit {
        Audit {
            path: state_dir.join("mcp-audit.jsonl"),
        }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn write(&self, line: &Line<'_>) -> std::io::Result<()> {
        if std::fs::metadata(&self.path).is_ok_and(|m| m.len() >= ROTATE_AT) {
            std::fs::rename(&self.path, self.path.with_extension("jsonl.1"))?;
        }
        let mut f = OpenOptions::new()
            .create(true)
            .append(true)
            .mode(0o600)
            .open(&self.path)?;
        let mut text = serde_json::to_string(line).map_err(std::io::Error::other)?;
        text.push('\n');
        f.write_all(text.as_bytes())
    }
}

/// The time now as `YYYY-MM-DDTHH:MM:SSZ`.
pub fn now_utc() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    utc(secs)
}

/// `secs` since the epoch as `YYYY-MM-DDTHH:MM:SSZ` (civil from days,
/// proleptic Gregorian).
pub fn utc(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    #[test]
    fn utc_dates() {
        assert_eq!(utc(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc(1_767_344_400), "2026-01-02T09:00:00Z");
        assert_eq!(utc(951_782_400), "2000-02-29T00:00:00Z");
    }

    #[test]
    fn lines_are_private_and_rotate() {
        let d = std::env::temp_dir().join(format!("og-mcp-audit-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let a = Audit::new(&d);
        let line = Line {
            utc: now_utc(),
            client: "c",
            client_version: "1",
            tool: "og_status",
            sample: Some("me"),
            share: "status",
            outcome: "ok",
            bytes: 10,
        };
        a.write(&line).unwrap();
        let mode = std::fs::metadata(a.path()).unwrap().permissions().mode();
        assert_eq!(mode & 0o777, 0o600);
        std::fs::write(a.path(), vec![b'x'; ROTATE_AT as usize]).unwrap();
        a.write(&line).unwrap();
        assert!(d.join("mcp-audit.jsonl.1").exists());
        assert_eq!(
            std::fs::read_to_string(a.path()).unwrap().lines().count(),
            1
        );
        std::fs::remove_dir_all(&d).unwrap();
    }
}
