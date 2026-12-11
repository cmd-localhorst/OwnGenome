//! `og_findings`: what the report says, by level or gene, through the
//! visibility rule. Rows are hidden first; counts, totals, pages and
//! related lists are built only from the rows that pass.

use super::{Env, RESPONSE_CAP, ToolError, clean, is_child, opened, sample_of, sf_of, summary};
use crate::policy::{Ctx, visible};
use crate::root::ReadError;
use og_live::results::FindingView;
use pycompat::json::Value;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The same line on every answer at this level.
pub const NOTICE: &str = "Research readings of this person's own files, not a diagnosis. Confirm any finding with a clinical test before acting on it. Results closed by this server's settings are not listed and not counted.";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Level {
    Act,
    Medicine,
    Review,
    Carrier,
    Trust,
}

impl Level {
    pub const ALL: [Level; 5] = [
        Level::Act,
        Level::Medicine,
        Level::Review,
        Level::Carrier,
        Level::Trust,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Level::Act => "act",
            Level::Medicine => "medicine",
            Level::Review => "review",
            Level::Carrier => "carrier",
            Level::Trust => "trust",
        }
    }
}

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindingsInput {
    /// The sample's alias; needed when several samples are configured.
    #[serde(default)]
    pub sample: Option<String>,
    /// Only findings of this level.
    #[serde(default)]
    pub level: Option<Level>,
    /// Only findings in this gene (an HGNC symbol, upper case).
    #[serde(default)]
    #[schemars(regex(pattern = r"^[A-Z0-9][A-Z0-9-]{0,19}$"))]
    pub gene: Option<String>,
    /// How many findings to return, 1 to 50 (default 10).
    #[serde(default)]
    #[schemars(range(min = 1, max = 50))]
    pub limit: Option<u32>,
    /// Where to start: the next_offset of the previous answer (default 0).
    #[serde(default)]
    #[schemars(range(min = 0))]
    pub offset: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Basis {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub generated_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clinvar_release: Option<String>,
    pub og_version: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Evidence {
    pub label: String,
    pub value: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Item {
    pub id: String,
    pub level: Level,
    pub level_words: String,
    /// The report section the finding comes from.
    pub section: String,
    pub title: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene: Option<String>,
    pub text: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
    pub evidence: Vec<Evidence>,
    /// Visible evidence entries omitted to keep the response within its size budget.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evidence_omitted: Option<usize>,
    /// The first sentence of the section's caveat.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub caveat_first: Option<String>,
    /// Other shown findings of the same section or gene, at most 6.
    pub related: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum AssessmentStatus {
    Assessed,
    PartlyAssessed,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Assessment {
    pub status: AssessmentStatus,
    /// What this run did not run, and what it cannot assess. Sent with the
    /// first page only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub not_run: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub not_assessed: Option<Vec<String>>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct FindingsOutput {
    pub sample: String,
    pub basis: Basis,
    pub notice: String,
    /// The kinds of result closed by this server's settings for this sample.
    pub closed: Vec<String>,
    /// The kinds no setting opens for this sample.
    pub withheld: Vec<String>,
    /// Shown findings per level, for the levels that are not closed. Sent
    /// with the first page only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub counts: Option<BTreeMap<String, u32>>,
    pub items: Vec<Item>,
    /// Shown findings that match the filters.
    pub total: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub next_offset: Option<u32>,
    /// True when the answer holds fewer items than asked, to stay under its
    /// size limit.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub truncated: bool,
    pub assessment: Assessment,
}

fn strings(v: &Value, key: &str) -> Vec<String> {
    match v {
        Value::Object(o) => match o.get(key) {
            Some(Value::Array(a)) => a
                .iter()
                .filter_map(|x| match x {
                    Value::Str(s) if !s.is_empty() => Some(clean(s)),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        },
        _ => Vec::new(),
    }
}

fn str_at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    let mut cur = v;
    for k in path {
        cur = match cur {
            Value::Object(o) => o.get(*k)?,
            _ => return None,
        };
    }
    match cur {
        Value::Str(s) if !s.is_empty() => Some(s),
        _ => None,
    }
}

fn level_of(name: &str) -> Option<Level> {
    Level::ALL.into_iter().find(|l| l.name() == name)
}

/// Whether the row's gene field names `gene`.
fn has_gene(row: &FindingView, gene: &str) -> bool {
    crate::policy::genes(row)
        .iter()
        .any(|g| g.eq_ignore_ascii_case(gene))
}

fn first_sentence(s: &str) -> String {
    let end = s.match_indices(". ").next().map_or(s.len(), |(i, _)| i + 1);
    clean(&s[..end])
}

fn item(row: &FindingView, shown: &[FindingView]) -> Item {
    let related = shown
        .iter()
        .filter(|o| {
            o.id != row.id
                && (o.section == row.section || (row.gene.is_some() && o.gene == row.gene))
        })
        .take(6)
        .map(|o| clean(&o.id))
        .collect();
    let mut evidence = Vec::new();
    let mut budget = RESPONSE_CAP / 4;
    for (label, value) in &row.evidence {
        let entry = Evidence {
            label: clean(label),
            value: clean(value),
        };
        let size = encoded_size(&entry) + 2;
        if size > budget {
            break;
        }
        evidence.push(entry);
        budget -= size;
    }
    let omitted = row.evidence.len() - evidence.len();
    Item {
        id: clean(&row.id),
        level: level_of(row.level).unwrap_or(Level::Review),
        level_words: row.level_words.to_owned(),
        section: row.section.to_owned(),
        title: clean(&row.title),
        gene: row.gene.as_deref().map(clean),
        text: clean(&row.text),
        detail: row.detail.as_deref().map(clean),
        evidence,
        evidence_omitted: (omitted > 0).then_some(omitted),
        caveat_first: row
            .caveat
            .first()
            .map(|c| first_sentence(c))
            .filter(|c| !c.is_empty()),
        related,
    }
}

fn read_error(e: ReadError) -> ToolError {
    match e {
        ReadError::Missing => ToolError::new(
            "not_ready",
            "This sample has no report yet.",
            &["Call og_status to see where its run stands."],
        ),
        ReadError::TooLarge => ToolError::new(
            "too_large",
            "The report is larger than this server reads.",
            &["Read the report on the live site or in the report file."],
        ),
        ReadError::Updating => ToolError::new(
            "updating",
            "The report changed while it was read; it is probably being written.",
            &["Try again in a minute."],
        ),
        ReadError::Unreadable => ToolError::new(
            "not_ready",
            "The report cannot be read right now.",
            &["Call og_status to see where its run stands."],
        ),
    }
}

/// The encoded size of an answer: the object and its text copy.
pub fn encoded_size<T: Serialize>(out: &T) -> usize {
    serde_json::to_string(out).map_or(usize::MAX, |s| 2 * s.len())
}

pub fn run(env: &Env, input: FindingsInput) -> Result<FindingsOutput, ToolError> {
    if let Some(g) = &input.gene {
        let ok = !g.is_empty()
            && g.len() <= 20
            && g.starts_with(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit())
            && g.chars()
                .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '-');
        if !ok {
            return Err(ToolError::new(
                "invalid_argument",
                "gene must be an HGNC symbol in upper case, for example CYP2C19.",
                &[],
            ));
        }
    }
    let limit = input.limit.unwrap_or(10);
    if !(1..=50).contains(&limit) {
        return Err(ToolError::new(
            "invalid_argument",
            "limit must be between 1 and 50.",
            &[],
        ));
    }
    let offset = input.offset.unwrap_or(0) as usize;
    let (alias, folder) = sample_of(env, input.sample.as_deref())?;
    let lists = env
        .lists
        .as_ref()
        .ok_or_else(|| ToolError::new("not_ready", "The gene lists are not loaded.", &[]))?;
    let value = summary(env, &folder).map_err(read_error)?;
    let sf = sf_of(env, &folder);
    let ((ctx, _had_hidden), mut shown) = og_live::results::grouped_findings(
        &value,
        |rows| {
            let ctx = Ctx::new(
                lists,
                &opened(env, &alias),
                is_child(env, &folder),
                sf,
                rows,
            );
            let had_hidden =
                cfg!(feature = "planted-count-closed") && rows.iter().any(|r| !visible(r, &ctx));
            (ctx, had_hidden)
        },
        |row, (ctx, _)| visible(row, ctx),
    )
    .map_err(|_| read_error(ReadError::Unreadable))?;
    shown.retain(|row| visible(row, &ctx));
    let closed = ctx.closed();
    let mut counts: BTreeMap<String, u32> = Level::ALL
        .into_iter()
        .filter(|l| !closed.iter().any(|c| c == l.name()))
        .map(|l| (l.name().to_owned(), 0))
        .collect();
    for r in &shown {
        if let Some(n) = counts.get_mut(r.level) {
            *n += 1;
        }
    }
    // The planted mistake of the red control: a closed result is counted.
    #[cfg(feature = "planted-count-closed")]
    if _had_hidden && let Some(n) = counts.values_mut().next() {
        *n += 1;
    }
    let matching: Vec<&FindingView> = shown
        .iter()
        .filter(|r| input.level.is_none_or(|l| l.name() == r.level))
        .filter(|r| input.gene.as_deref().is_none_or(|g| has_gene(r, g)))
        .collect();
    let not_run = strings(&value, "not_run");
    let not_assessed = strings(&value, "not_assessed");
    let first = offset == 0;
    let mut out = FindingsOutput {
        sample: alias,
        basis: Basis {
            generated_utc: str_at(&value, &["generated_utc"]).map(clean),
            clinvar_release: str_at(&value, &["databases", "clinvar_release"]).map(clean),
            og_version: env.version.clone(),
        },
        notice: NOTICE.to_owned(),
        closed,
        withheld: ctx.withheld(),
        counts: first.then_some(counts),
        items: Vec::new(),
        total: matching.len() as u32,
        next_offset: None,
        truncated: false,
        assessment: Assessment {
            status: if not_run.is_empty() && not_assessed.is_empty() {
                AssessmentStatus::Assessed
            } else {
                AssessmentStatus::PartlyAssessed
            },
            not_run: first.then_some(not_run),
            not_assessed: first.then_some(not_assessed),
        },
    };
    let page: Vec<&FindingView> = matching
        .iter()
        .skip(offset)
        .take(limit as usize)
        .copied()
        .collect();
    let mut take = page.len();
    loop {
        out.items = page[..take].iter().map(|r| item(r, &shown)).collect();
        let end = offset + take;
        out.next_offset = (end < matching.len()).then_some(end as u32);
        out.truncated = take < page.len();
        if take <= 1 || encoded_size(&out) <= RESPONSE_CAP {
            break;
        }
        take -= 1;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oversized_visible_evidence_reports_the_omitted_count() {
        let row = FindingView {
            id: "item".to_owned(),
            level: "review",
            level_words: "Review",
            section: "clinvar",
            title: "Synthetic finding".to_owned(),
            text: String::new(),
            gene: None,
            genes: Vec::new(),
            detail: None,
            evidence: (0..24)
                .map(|index| (format!("Field {index}"), "🧪".repeat(512)))
                .collect(),
            caveat: Vec::new(),
            plan: &[],
            viewer: None,
        };
        let result = serde_json::to_value(item(&row, &[])).unwrap();
        let kept = result["evidence"].as_array().unwrap();
        let omitted = result["evidence_omitted"].as_u64().unwrap() as usize;
        assert!(!kept.is_empty());
        assert_eq!(kept.len() + omitted, row.evidence.len());
        assert!(encoded_size(&result) <= RESPONSE_CAP);
    }

    #[test]
    fn first_sentences() {
        assert_eq!(first_sentence("One. Two."), "One.");
        assert_eq!(first_sentence("Only one"), "Only one");
    }
}
