//! The tools, and what they share: the session's settings and files, the
//! sample a call names, the error body, and the cleaning of every string
//! that comes from a report.

pub mod findings;
pub mod status;

use crate::config::{Kind, Settings};
use crate::policy::{Lists, Sf};
use crate::root::{ReadError, Root};
use og_runlog::files::RunStatus;
use pycompat::json::Value;
use schemars::JsonSchema;
use serde::Serialize;
use std::collections::BTreeSet;

/// The largest summary.json read.
pub const SUMMARY_CAP: u64 = 32 * 1024 * 1024;
/// The largest logs/run_status.tsv read.
pub const STATUS_CAP: u64 = 4 * 1024 * 1024;
/// The largest saved secondary-findings preference read (it holds one word).
pub const SAVED_CAP: u64 = 64;
/// The longest string sent, in characters.
pub const STRING_CAP: usize = 512;
/// The whole encoded answer, the structured object and its text copy.
pub const RESPONSE_CAP: usize = 64 * 1024;

/// Everything a session reads with, fixed at start.
pub struct Env {
    pub settings: Settings,
    pub root: Root,
    /// The gene lists; `None` at the status level when they could not be
    /// read (the findings level refuses to start without them).
    pub lists: Option<Lists>,
    /// step -> name, from the step catalogue when one is found.
    pub steps: Vec<(String, String)>,
    pub version: String,
}

/// A tool's error body: `isError: true`, sent as JSON text only.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct ToolError {
    pub code: &'static str,
    pub message: String,
    pub next_steps: Vec<String>,
}

impl ToolError {
    pub fn new(code: &'static str, message: impl Into<String>, next: &[&str]) -> ToolError {
        ToolError {
            code,
            message: message.into(),
            next_steps: next.iter().map(|s| (*s).to_owned()).collect(),
        }
    }
}

/// A string from a report as it may be sent: control characters removed,
/// at most [`STRING_CAP`] characters.
pub fn clean(s: &str) -> String {
    let kept: String = s.chars().filter(|c| !c.is_control()).collect();
    if kept.chars().count() <= STRING_CAP {
        kept
    } else {
        let mut cut: String = kept.chars().take(STRING_CAP - 1).collect();
        cut.push('…');
        cut
    }
}

/// The alias and folder a call is about.
pub fn sample_of(env: &Env, asked: Option<&str>) -> Result<(String, String), ToolError> {
    let samples = &env.settings.samples;
    match asked {
        Some(a) => samples
            .get(a)
            .map(|f| (a.to_owned(), f.clone()))
            .ok_or_else(|| {
                ToolError::new(
                    "unknown_sample",
                    "No sample of that name is configured.",
                    &["Call og_status to see the configured samples."],
                )
            }),
        None if samples.len() == 1 => {
            let (a, f) = samples.iter().next().expect("one sample");
            Ok((a.clone(), f.clone()))
        }
        None if samples.is_empty() => Err(ToolError::new(
            "unknown_sample",
            "No sample is configured.",
            &["Call og_status to see the configured samples."],
        )),
        None => Err(ToolError {
            code: "no_sample_selected",
            message: "Several samples are configured. Ask the person which one.".into(),
            next_steps: vec![format!(
                "Call again with sample set to one of: {}.",
                samples.keys().cloned().collect::<Vec<_>>().join(", ")
            )],
        }),
    }
}

/// `logs/run_status.tsv` of `folder`; `Ok(None)` when there is none.
pub fn run_status(env: &Env, folder: &str) -> Result<Option<RunStatus>, ReadError> {
    match env
        .root
        .read(&[folder, "logs", "run_status.tsv"], STATUS_CAP)
    {
        Ok(bytes) => og_runlog::files::parse_run_status(&bytes)
            .map(Some)
            .map_err(|_| ReadError::Unreadable),
        Err(ReadError::Missing) => Ok(None),
        Err(e) => Err(e),
    }
}

/// `summary.json` of `folder`, parsed.
pub fn summary(env: &Env, folder: &str) -> Result<Value, ReadError> {
    let bytes = env.root.read(&[folder, "summary.json"], SUMMARY_CAP)?;
    let text = std::str::from_utf8(&bytes).map_err(|_| ReadError::Unreadable)?;
    pycompat::json::loads(text).map_err(|_| ReadError::Unreadable)
}

/// Whether `folder` is treated as a child: a readable family lists it with
/// a parent, or who is a child cannot be told (a folder under the root
/// that cannot be read, a link, a family whose files cannot be read, or a
/// family list that differs from the confined scan's). Fails closed.
pub fn is_child(env: &Env, folder: &str) -> bool {
    let Some(scanned) = env.root.family_folders() else {
        return true;
    };
    let families = og_live::family::families(&env.settings.genome_dir);
    let mut named: Vec<String> = families
        .iter()
        .filter_map(|f| match f {
            Value::Object(o) => match o.get("name") {
                Some(Value::Str(n)) => Some(n.clone()),
                _ => None,
            },
            _ => None,
        })
        .collect();
    named.sort();
    if named != scanned {
        return true;
    }
    og_live::runs::child_of(&families, folder)
}

/// The kinds the config opens for `alias`.
pub fn opened(env: &Env, alias: &str) -> BTreeSet<Kind> {
    env.settings.open.get(alias).cloned().unwrap_or_default()
}

/// The secondary-findings setting of a folder: its saved preference, then
/// its run (see [`crate::policy::secondary_findings`]). The preference is
/// read first and, when there is one, alone. Anything at its place that is
/// not a readable file (a link, a folder) is unknown, as is a read error.
pub fn sf_of(env: &Env, folder: &str) -> Sf {
    let place = [folder, crate::policy::SAVED];
    match env.root.read(&place, SAVED_CAP) {
        Ok(bytes) => return crate::policy::secondary_findings(Ok(Some(&bytes)), None),
        Err(ReadError::Missing) if env.root.is_absent(&place) => {}
        Err(_) => return Sf::Unknown,
    }
    match run_status(env, folder) {
        Ok(st) => crate::policy::secondary_findings(Ok(None), st.as_ref()),
        Err(_) => Sf::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clean_strips_controls_and_caps() {
        assert_eq!(clean("a\u{1b}[31mb\nc"), "a[31mbc");
        let long = "x".repeat(600);
        let c = clean(&long);
        assert_eq!(c.chars().count(), STRING_CAP);
        assert!(c.ends_with('…'));
    }
}
