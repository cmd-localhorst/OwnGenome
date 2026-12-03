//! The genes a called deletion and a small variant both reach (og summary
//! collect's two-hit rule), shown under the carrier list: each gene with
//! its verdict, then which deletion callers were read.

use crate::model::Malformed;
use crate::sections::clinvar::D;

/// `"; ".join(items)` of a list of strings.
fn joined(v: &D<'_>) -> Result<String, Malformed> {
    let items = v.items()?;
    let parts: Vec<&str> = items.iter().map(D::string).collect::<Result<_, _>>()?;
    Ok(parts.join("; "))
}

/// Source and file diagnostics saved alongside a provisional assessment.
pub fn evidence_notes(row: &D<'_>) -> Result<String, Malformed> {
    row.opt("evidence_notes")?
        .as_ref()
        .map_or_else(|| Ok(String::new()), joined)
}

/// The lines, none for a summary written before the rule.
pub fn lines(t: Option<&D<'_>>) -> Result<Vec<String>, Malformed> {
    let Some(t) = t.filter(|t| t.truthy()) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    let genes = t.at("genes")?;
    for x in genes.items()? {
        let (meaning, _) = og_summary::collect::phase::interpretation(x.v)
            .unwrap_or((og_summary::collect::phase::UNPHASED, Vec::new()));
        // A structural variant is outside the 1.0 allowlist, including in caches.
        let meaning = if meaning == og_summary::collect::phase::UNCLEAR {
            meaning
        } else {
            og_summary::collect::phase::UNPHASED
        };
        out.push(format!(
            "{} ({}); {meaning}",
            x.s("gene")?,
            x.s("condition")?
        ));
    }
    let found = if genes.truthy() {
        format!("{} gene(s); ", genes.len()?)
    } else {
        "none found; ".to_owned()
    };
    let read = joined(&t.at("deletions_read")?)?;
    let read = if read.is_empty() {
        "no caller".to_owned()
    } else {
        read
    };
    let not_read = t.at("deletions_not_read")?;
    let not_read = if not_read.truthy() {
        format!("; not read: {}", joined(&not_read)?)
    } else {
        String::new()
    };
    let title = "Deletion and sequence findings across callers";
    out.push(format!(
        "{title}: {found}deletions read from {read}{not_read}"
    ));
    Ok(out)
}
