//! `og_status`: where each configured sample's run and report stand, and
//! the next step. No finding and no count of findings: those are findings
//! data, and this tool is on at every level.

use super::{Env, ToolError, clean, is_child, opened, run_status, sample_of, sf_of, summary};
use crate::config::Share;
use crate::policy::{Ctx, Sf};
use crate::root::ReadError;
use og_render::model::{State, Summary};
use pycompat::json::Value;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StatusInput {
    /// The sample's alias. Leave it out to see every configured sample.
    #[serde(default)]
    pub sample: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum RunState {
    None,
    Running,
    Done,
    Failed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ReportState {
    Missing,
    Ready,
    Stale,
    Unreadable,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SecondaryFindings {
    Shown,
    Off,
    Unknown,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, JsonSchema)]
pub struct StepCounts {
    pub done: u32,
    pub planned: u32,
    pub failed: u32,
    pub skipped: u32,
    pub not_finished: u32,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct FailedStep {
    pub step: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Run {
    pub state: RunState,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub started_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finished_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub steps: Option<StepCounts>,
    pub failed_steps: Vec<FailedStep>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Report {
    pub state: ReportState,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub generated_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stale_sections: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct SampleSettings {
    pub secondary_findings: SecondaryFindings,
    /// The kinds of result this server keeps closed for the sample.
    pub closed: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct SampleStatus {
    pub sample: String,
    pub run: Run,
    pub report: Report,
    /// Database releases the report names, by database.
    pub databases: BTreeMap<String, String>,
    pub settings: SampleSettings,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct StatusOutput {
    /// The sharing level of this server: status or findings.
    pub share: String,
    pub samples: Vec<SampleStatus>,
    pub next_steps: Vec<String>,
}

fn opt(v: Option<&String>) -> Option<String> {
    v.filter(|s| !s.is_empty()).map(|s| clean(s))
}

fn str_field<'a>(v: &'a Value, key: &str) -> Option<&'a str> {
    match v {
        Value::Object(o) => match o.get(key) {
            Some(Value::Str(s)) if !s.is_empty() => Some(s),
            _ => None,
        },
        _ => None,
    }
}

fn run_of(env: &Env, alias: &str, folder: &str, next: &mut Vec<String>) -> (Run, Sf) {
    let st = run_status(env, folder);
    let sf = sf_of(env, folder);
    let Ok(Some(st)) = st else {
        next.push(format!(
            "{alias}: no run found. A run starts from the person's own terminal (docs/getting-started.md)."
        ));
        return (
            Run {
                state: RunState::None,
                started_utc: None,
                finished_utc: None,
                steps: None,
                failed_steps: Vec::new(),
            },
            sf,
        );
    };
    let finished = st.meta.get("finished_utc").is_some_and(|v| !v.is_empty());
    let mut counts = StepCounts::default();
    let mut failed = Vec::new();
    for (step, row) in &st.steps {
        match row.as_str() {
            "ok" => counts.done += 1,
            "planned" if finished => counts.not_finished += 1,
            "planned" => counts.planned += 1,
            "not finished" => counts.not_finished += 1,
            r if r.starts_with("failed") => {
                counts.failed += 1;
                failed.push(FailedStep {
                    step: clean(step),
                    name: env
                        .steps
                        .iter()
                        .find(|(s, _)| s == step)
                        .map(|(_, n)| clean(n)),
                });
            }
            r if r.starts_with("skipped") => counts.skipped += 1,
            _ => {}
        }
    }
    let state = if !finished {
        RunState::Running
    } else if counts.failed + counts.not_finished > 0 {
        RunState::Failed
    } else {
        RunState::Done
    };
    if !failed.is_empty() {
        let steps: Vec<_> = failed.iter().map(|f| f.step.clone()).collect();
        next.push(format!(
            "{alias}: step {} failed. Read docs/troubleshooting.md, then resume the run from the person's own terminal: run-all.sh reuses every finished step.",
            steps.join(", ")
        ));
    }
    (
        Run {
            state,
            started_utc: opt(st.meta.get("started_utc")),
            finished_utc: opt(st.meta.get("finished_utc")),
            steps: Some(counts),
            failed_steps: failed,
        },
        sf,
    )
}

fn report_of(
    env: &Env,
    alias: &str,
    folder: &str,
    next: &mut Vec<String>,
) -> (Report, BTreeMap<String, String>) {
    let mut dbs = BTreeMap::new();
    let value = match summary(env, folder) {
        Ok(v) => v,
        Err(ReadError::Missing) => {
            next.push(format!(
                "{alias}: no report yet. It is written as the run ends."
            ));
            return (
                Report {
                    state: ReportState::Missing,
                    generated_utc: None,
                    stale_sections: None,
                },
                dbs,
            );
        }
        Err(_) => {
            next.push(format!(
                "{alias}: the report cannot be read right now; it may be being written. Try again later."
            ));
            return (
                Report {
                    state: ReportState::Unreadable,
                    generated_utc: None,
                    stale_sections: None,
                },
                dbs,
            );
        }
    };
    let text = pycompat::json::dumps(&value, &pycompat::json::Dump::default()).unwrap_or_default();
    let Ok(parsed) = Summary::parse(&text) else {
        return (
            Report {
                state: ReportState::Unreadable,
                generated_utc: None,
                stale_sections: None,
            },
            dbs,
        );
    };
    let stale = parsed
        .sections()
        .iter()
        .filter(|s| s.state == State::Stale)
        .count() as u32;
    if let Value::Object(root) = &value
        && let Some(db) = root.get("databases")
        && let Some(c) = str_field(db, "clinvar_release")
    {
        dbs.insert("clinvar".to_owned(), clean(c));
    }
    if stale > 0 {
        next.push(format!(
            "{alias}: {stale} section(s) of the report are older than the run that is redoing them; the report is rewritten as the run ends."
        ));
    }
    (
        Report {
            state: if stale > 0 {
                ReportState::Stale
            } else {
                ReportState::Ready
            },
            generated_utc: str_field(&value, "generated_utc").map(clean),
            stale_sections: (stale > 0).then_some(stale),
        },
        dbs,
    )
}

pub fn run(env: &Env, input: StatusInput) -> Result<StatusOutput, ToolError> {
    let aliases: Vec<(String, String)> = match input.sample.as_deref() {
        Some(_) => vec![sample_of(env, input.sample.as_deref())?],
        None => env
            .settings
            .samples
            .iter()
            .map(|(a, f)| (a.clone(), f.clone()))
            .collect(),
    };
    let mut next = Vec::new();
    if aliases.is_empty() {
        next.push("No sample is configured. The person adds one in the server's config file (samples) or with --sample, then restarts the server.".to_owned());
    }
    let mut samples = Vec::new();
    for (alias, folder) in aliases {
        let (run, sf) = run_of(env, &alias, &folder, &mut next);
        let (report, databases) = report_of(env, &alias, &folder, &mut next);
        let child = is_child(env, &folder);
        let ctx = env
            .lists
            .as_ref()
            .map(|l| Ctx::new(l, &opened(env, &alias), child, sf, &[]));
        let closed = ctx.map_or_else(
            || vec!["act".to_owned(), "sensitive".to_owned()],
            |c| c.closed(),
        );
        samples.push(SampleStatus {
            sample: alias,
            run,
            report,
            databases,
            settings: SampleSettings {
                secondary_findings: match sf {
                    Sf::Shown => SecondaryFindings::Shown,
                    Sf::Off => SecondaryFindings::Off,
                    Sf::Unknown => SecondaryFindings::Unknown,
                },
                closed,
            },
        });
    }
    if env.settings.share == Share::Status {
        next.push("Findings are not shared at this server's level (status). Only the person can raise it, in the server's config.".to_owned());
    } else {
        next.push("Call og_findings for what a report says.".to_owned());
    }
    Ok(StatusOutput {
        share: env.settings.share.name().to_owned(),
        samples,
        next_steps: next,
    })
}
