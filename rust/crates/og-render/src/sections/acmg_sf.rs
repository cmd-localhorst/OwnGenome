//! Step 23's clinical filter and the ACMG secondary-findings tier: the
//! counts of the filtered variants, then each SF gene's verdict by its
//! reporting rule (`assets/acmg_sf.tsv`): the ClinVar P/LP hits and class
//! 4/5 SVs it reports, predictions for review, and excluded variants with
//! their reasons. The evidence comes from the
//! summary as `og summary collect` wrote it.
//!
//! Each row also carries the marks the collector writes when they apply:
//! the condition ClinVar names for the hit, and whether it is another
//! disease than the one ACMG lists the gene for; the loss-of-function
//! mechanism note; the TTN and LMNA rule condition; a HIGH-impact call
//! with nothing to judge it by; and the pair word of a recessive gene with
//! its phase and note. A summary without those keys prints the rows as
//! before. A run whose step 23 wrote no readable clinical VCF has no
//! `clinical.acmg_sf`; its card is then `sections.acmg_sf`, built from
//! step 6 alone, and says the HIGH-impact source was not checked.

use og_summary::collect::acmg::saved_assessment_needs_review;
use pycompat::fmt::ljust;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, Summary, Table,
};
use crate::notes::ACMG_NOTE;
use crate::sections::annotsv::unknown_reason;
use crate::sections::clinvar::{D, viewer_of};
use crate::{html, text};

/// One row of the SF table: gene, variant, genotype, evidence.
pub type Row = (String, String, String, String);

/// The HIGH-impact records counted as rare: neither a weak call nor of
/// unknown frequency (a summary written before those marks counts every
/// record).
pub fn high_rare(sf: &D<'_>) -> Result<String, Malformed> {
    let all = sf.at("high_impact")?.len()?;
    match sf.get("high_impact_rare")? {
        Some(n) => n.text(),
        None => Ok(all.to_string()),
    }
}

/// The HIGH-impact records listed but not counted as rare.
pub fn high_apart(sf: &D<'_>) -> Result<String, Malformed> {
    let mut parts = Vec::new();
    if let Some(n) = sf.opt("high_impact_weak")? {
        parts.push(format!("{} weak call(s)", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_frequency_unknown")? {
        parts.push(format!("{} of unknown frequency", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_unverified")? {
        let label = if let Some(apart) = sf.opt("not_reported")?
            && apart
                .items()?
                .iter()
                .any(|row| row.has("call_evidence") && row.has("call_unverified"))
        {
            "with neither genotype quality nor read depth"
        } else {
            "with no GQ, DP or AD to judge the call"
        };
        parts.push(format!("{} {label}", n.text()?));
    }
    if let Some(n) = sf.opt("high_impact_partial")? {
        parts.push(format!("{} with a partially called genotype", n.text()?));
    }
    Ok(if parts.is_empty() {
        String::new()
    } else {
        format!(" (listed apart: {})", parts.join(", "))
    })
}

/// The marks of one HIGH-impact record (unknown frequency, weak call), each
/// after `lead`; `""` for a rare record with a sound call.
pub fn high_marks(x: &D<'_>, lead: &str) -> Result<String, Malformed> {
    let mut marks = Vec::new();
    if x.flag("frequency_unknown")? {
        marks.push("frequency unknown, not counted as rare".to_owned());
    }
    if x.flag("weak_call")? {
        marks.push(format!(
            "weak call ({}): check the reads",
            x.s_or_none("call_note")?
        ));
    }
    if x.flag("call_unverified")? {
        marks.push("no GQ, DP or AD to judge the call, not counted as rare".to_owned());
    }
    if x.flag("partial_genotype")? {
        marks.push("alternate allele observed with an unread copy".to_owned());
    }
    if marks.is_empty() {
        return Ok(String::new());
    }
    let close = if lead.ends_with('(') { ")" } else { "" };
    Ok(format!("{lead}{}{close}", marks.join("; ")))
}

/// The severity, rule, rule condition, mechanism and two-hit notes of a
/// row, then the pair word of a recessive gene with its phase and note.
fn extra(x: &D<'_>, assessment: bool) -> Result<String, Malformed> {
    let mut out = String::new();
    for k in ["rule_note", "rule_condition", "mechanism_note"] {
        if let Some(v) = x.opt(k)? {
            out += &format!("; {}", v.text()?);
        }
    }
    if assessment && let Some((meaning, witness)) = og_summary::collect::phase::interpretation(x.v)
    {
        out += &format!("; {meaning}");
        if !witness.is_empty() {
            out += &format!(" ({})", witness.join(" and "));
        }
    }
    let evidence = super::two_hits::evidence_notes(x)?;
    if !evidence.is_empty() {
        out += &format!(" ({evidence})");
    }
    Ok(out)
}

/// The condition ClinVar names for a hit, and the mark when it is another
/// disease than the one ACMG lists the gene for; `""` for a hit with no
/// named condition.
fn condition(x: &D<'_>) -> Result<String, Malformed> {
    let Some(c) = x.opt("clinvar_condition")? else {
        return Ok(String::new());
    };
    let mut out = format!("; ClinVar condition: {}", c.text()?);
    if x.flag("condition_not_acmg")? {
        let listed = match x.opt("acmg_phenotype")? {
            Some(p) => format!(" ({})", p.text()?),
            None => String::new(),
        };
        out += &format!(
            ", not the disease ACMG lists {} for{listed}: check which disease the variant was \
             reported for",
            x.s("gene")?
        );
    }
    Ok(out)
}

/// The disease ACMG lists `gene` for, from the first row of the gene that
/// carries it (`acmg_phenotype`, on a ClinVar hit whose condition step 6
/// copied).
pub fn listed_condition(sf: &D<'_>, gene: &str) -> Result<Option<String>, Malformed> {
    for k in ["clinvar_hits", "high_impact", "structural"] {
        let Some(list) = sf.get(k)? else { continue };
        if !matches!(list.v, pycompat::json::Value::Array(_)) {
            continue;
        }
        for x in list.items()? {
            if x.get("gene")?.is_some_and(|g| g.is(gene))
                && let Some(p) = x.opt("acmg_phenotype")?
            {
                return Ok(Some(p.text()?));
            }
        }
    }
    Ok(None)
}

/// The opening sentence of a secondary finding, in plain words: what the
/// gene is, why it is reported, and what the result is not. `counted` is
/// false for a row whose call or frequency needs checking first (see
/// [`counted`]). The list's name,
/// its version and the ClinVar class stay in the evidence rows.
pub fn lede(gene: &str, condition: Option<&str>, counted: bool) -> String {
    let health = match condition {
        Some(c) => format!("a change there can matter for health ({c})"),
        None => "a change there can matter for health".to_owned(),
    };
    let found = if counted {
        "This genome has a change there that the gene's reporting rule counts."
    } else {
        "This genome may have a change there that counts. The evidence needs checking first."
    };
    format!(
        "{gene} is one of the genes doctors report even when nobody looked for it, because \
         {health}. {found} This is a research result, not a diagnosis: a certified laboratory \
         confirms it before anyone acts on it."
    )
}

fn clinvar_row_counted(row: &D<'_>) -> Result<bool, Malformed> {
    Ok(!row.flag("low_confidence")?
        && !row.flag("condition_not_acmg")?
        && !row.get("genotype")?.is_some_and(|gt| gt.is("unknown"))
        && row.opt("rule_condition")?.is_none()
        && !saved_assessment_needs_review(row.v))
}

/// Whether the gene's rule counts each row of [`rows`], in the same order.
/// Predictions and ClinVar hits with unresolved call or rule evidence go
/// to review. Older summaries may still store an open rule condition on a
/// row in the ClinVar list.
pub fn counted(sf: &D<'_>) -> Result<Vec<bool>, Malformed> {
    let mut out = Vec::new();
    for x in sf.at("clinvar_hits")?.items()? {
        out.push(clinvar_row_counted(&x)?);
    }
    out.extend(std::iter::repeat_n(false, sf.at("high_impact")?.len()?));
    if let Some(sv) = sf.get("structural")? {
        for x in sv.items()? {
            out.push(!super::annotsv::depth_needs_review(
                &x,
                large_sv(&x.s("variant")?),
            )?);
        }
    }
    Ok(out)
}

/// The card's label when step 23's HIGH-impact source was not read.
pub const CLINVAR_ONLY: &str = "ClinVar only, HIGH-impact not checked";

/// Whether the card holds the ClinVar hits and SVs only: step 23 left no
/// readable clinical VCF (`high_impact_checked: false`). A summary written
/// before the key reads as checked.
pub fn clinvar_only(sf: &D<'_>) -> Result<bool, Malformed> {
    Ok(sf
        .get("high_impact_checked")?
        .is_some_and(|c| matches!(c.v, pycompat::json::Value::Bool(false))))
}

/// Whether step 22's consensus ran, as the AnnotSV section says: then an
/// SV whose support is not known is one the consensus cannot tell.
pub fn consensus_ran(s: &Summary) -> Result<bool, Malformed> {
    let sec = s.section("annotsv");
    let d = D::of(&sec);
    if d.is_none() {
        return Ok(false);
    }
    d.flag("consensus")
}

fn large_sv(variant: &str) -> bool {
    variant
        .split_once(' ')
        .is_some_and(|(kind, locus)| super::annotsv::large_copy_number(kind, locus))
}

/// The secondary findings as rows, the same in both reports: ClinVar hits,
/// rare HIGH-impact records, then class 4 and 5 SVs. `consensus` is
/// [`consensus_ran`].
pub fn rows(sf: &D<'_>, consensus: bool) -> Result<Vec<Row>, Malformed> {
    let mut out = Vec::new();
    for x in sf.at("clinvar_hits")?.items()? {
        let low = if x.flag("low_confidence")? {
            "; low-confidence call: check the reads"
        } else {
            ""
        };
        out.push((
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            format!(
                "ClinVar {}{low}{}{}",
                x.at("significance")?.string()?,
                condition(&x)?,
                extra(&x, true)?
            ),
        ));
    }
    for x in sf.at("high_impact")?.items()? {
        out.push((
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            format!(
                "VEP prediction for review: {}{}{}",
                x.at("consequence")?.string()?,
                high_marks(&x, "; ")?,
                extra(&x, false)?
            ),
        ));
    }
    if let Some(sv) = sf.get("structural")? {
        for x in sv.items()? {
            let support = x.at("support")?;
            let support = if support.is_none() {
                format!("caller support not known ({})", unknown_reason(consensus))
            } else if support.is_num(1) {
                format!("single caller ({})", x.s("caller")?)
            } else {
                format!("{} callers", support.text()?)
            };
            let via = match x.opt("via")? {
                Some(v) => format!("; through {}", v.text()?),
                None => String::new(),
            };
            let variant = x.s("variant")?;
            let depth = super::annotsv::depth_text(&x, large_sv(&variant))?
                .map_or_else(String::new, |text| format!(" {text}"));
            out.push((
                x.s("gene")?,
                variant,
                ".".to_owned(),
                format!(
                    "AnnotSV class {}, {support}{via}{}{depth}",
                    x.s("acmg_class")?,
                    extra(&x, true)?
                ),
            ));
        }
    }
    Ok(out)
}

/// The variants in SF genes the gene's rule does not report, or why no
/// rule could be applied.
pub fn apart_lines(sf: &D<'_>) -> Result<Vec<String>, Malformed> {
    if sf.flag("unavailable")? {
        return Ok(vec![format!(
            "Secondary findings: not assessed, {}",
            sf.s("unavailable")?
        )]);
    }
    let mut out = Vec::new();
    if let Some(note) = sf.opt("structural_note")? {
        out.push(note.text()?);
    }
    if let Some(nr) = sf.get("not_reported")? {
        for x in nr.items()? {
            let gt = match x.opt("genotype")? {
                Some(g) => g.text()?,
                None => ".".to_owned(),
            };
            let held = match x.opt("call_evidence")? {
                Some(held) => Some(held.text()?),
                None => None,
            };
            let reason = if let Some(condition) = x.opt("rule_condition")? {
                let condition = condition.text()?;
                // A severity reason saved beside a rule condition stays visible.
                let saved = match x.opt("severity")? {
                    Some(_) => x.s("reason")?,
                    None => condition.clone(),
                };
                if saved == condition {
                    condition
                } else {
                    format!("{condition}; {saved}")
                }
            } else if held.is_some() {
                // A held call keeps the collector's reason, not a phase fallback.
                x.s("reason")?
            } else {
                og_summary::collect::phase::interpretation(x.v)
                    .map_or_else(|| x.s("reason"), |(meaning, _)| Ok(meaning.to_owned()))?
            };
            // Keep the confirmation hold beside a distinct interpretation reason.
            let reason = match held {
                Some(held) if held != reason => format!("{reason}; {held}"),
                _ => reason,
            };
            let evidence = super::two_hits::evidence_notes(&x)?;
            let evidence = if evidence.is_empty() {
                String::new()
            } else {
                format!(" ({evidence})")
            };
            out.push(format!(
                "{} {} {gt} ({}): not reported, {}{evidence}",
                x.s("gene")?,
                x.s("variant")?,
                x.s("source")?,
                reason
            ));
        }
    }
    if let Some(n) = sf.opt("two_hit_note")? {
        out.push(n.text()?);
    }
    Ok(out)
}

/// The card of `sections.acmg_sf`, built from step 6 alone, when the
/// clinical section holds none (step 23 did not run, failed, or wrote no
/// readable clinical VCF). `None` when the clinical section holds the card
/// or the section did not run.
pub fn standalone(s: &Summary) -> Result<Option<Section<'_>>, Malformed> {
    let clinical = s.section("clinical");
    if clinical.state.ran() && D::of(&clinical).opt("acmg_sf")?.is_some() {
        return Ok(None);
    }
    let sec = s.section("acmg_sf");
    Ok((sec.state.ran() && D::of(&sec).truthy()).then_some(sec))
}

/// The clinical-filter card, with the same standalone fallback as reports.
pub fn selected(s: &Summary) -> Result<Option<D<'_>>, Malformed> {
    let clinical = s.section("clinical");
    if clinical.state.ran()
        && let Some(card) = D::of(&clinical).opt("acmg_sf")?
    {
        return Ok(Some(card));
    }
    Ok(standalone(s)?.as_ref().map(D::of))
}

/// The reportable ClinVar P/LP count and a suffix for findings under review.
pub fn clinvar_count(sf: &D<'_>) -> Result<(usize, String), Malformed> {
    let mut reported = 0;
    let mut saved = 0;
    let mut review = 0;
    for row in sf.at("clinvar_hits")?.items()? {
        if clinvar_row_counted(&row)? {
            reported += 1;
        } else if saved_assessment_needs_review(row.v) {
            saved += 1;
        } else {
            review += 1;
        }
    }
    let mut suffix = String::new();
    if saved > 0 {
        suffix.push_str(&format!(", {saved} saved findings need reassessment"));
    }
    if review > 0 {
        suffix.push_str(&format!(", {review} findings need review"));
    }
    Ok((reported, suffix))
}

/// The text lines of the SF tier, indented as the clinical block indents
/// them.
fn sf_text(sf: &D<'_>, s: &Summary) -> Result<Vec<String>, Malformed> {
    if sf.flag("unavailable")? {
        return Ok(vec![format!("  {}", apart_lines(sf)?[0])]);
    }
    let only = clinvar_only(sf)?;
    let label = if only {
        format!("; {CLINVAR_ONLY}")
    } else {
        String::new()
    };
    let (clinvar, suffix) = clinvar_count(sf)?;
    let mut line = format!(
        "  Secondary-findings genes ({}, {} genes{label}): {clinvar} ClinVar P/LP{suffix}",
        sf.s("version")?,
        sf.s_or("genes_on_list", "?")?,
    );
    if !only {
        line += &format!(
            ", {} rare HIGH-impact predictions for review{}",
            high_rare(sf)?,
            high_apart(sf)?
        );
    }
    if sf.flag("structural_checked")? {
        line += &format!(", {} class 4/5 SV(s)", sf.at("structural")?.len()?);
    }
    if let Some(nr) = sf.opt("not_reported")? {
        let label = if nr.items()?.iter().any(|row| row.has("call_evidence")) {
            "listed separately for review"
        } else {
            "not reported by the gene's rule"
        };
        line += &format!(", {} {label}", nr.len()?);
    }
    let mut w = vec![line];
    for (g, v, z, ev) in rows(sf, consensus_ran(s)?)? {
        w.push(format!("    {} {v}  {z}  {ev}", ljust(&g, 8)));
    }
    for line in apart_lines(sf)? {
        w.push(format!("    {line}"));
    }
    if let Some(n) = sf.opt("high_impact_note")? {
        w.push(format!("    {}", n.text()?));
    }
    w.push(format!("    {ACMG_NOTE}"));
    Ok(w)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "clinical", Some("Clinical Variant Filter"))? else {
        // No clinical section at all: the card from step 6 alone, under its
        // own heading.
        let Some(sec) = standalone(s)? else {
            return Ok(Vec::new());
        };
        let Some(head) = text::head(s, "acmg_sf", Some("Secondary-Findings Genes"))? else {
            return Ok(Vec::new());
        };
        let mut w = head.lines;
        w.extend(sf_text(&D::of(&sec), s)?);
        w.push(String::new());
        return Ok(w);
    };
    let mut w = head.lines;
    if !head.ran {
        if let Some(sec) = standalone(s)? {
            w.extend(sf_text(&D::of(&sec), s)?);
            w.push(String::new());
        }
        return Ok(w);
    }
    let d = D::of(&s.section("clinical"));
    let genes = if d.has("genes") {
        format!(" in {} genes", d.s("genes")?)
    } else {
        String::new()
    };
    w.push(format!("  Clinical variants: {}{genes}", d.s("variants")?));
    if let Some(by) = d.opt("by_impact")? {
        let mut pairs = by.pairs()?;
        pairs.sort_by(|a, b| a.0.cmp(b.0));
        let parts: Vec<String> = pairs
            .iter()
            .map(|(k, v)| Ok(format!("{k} {}", v.text()?)))
            .collect::<Result<_, Malformed>>()?;
        w.push(format!("  By impact: {}", parts.join(", ")));
    }
    if d.has("frequency_unknown") {
        w.push(format!(
            "  Frequency unknown (not counted as rare): {}",
            d.s("frequency_unknown")?
        ));
    }
    if d.has("weak_calls") {
        w.push(format!(
            "  Weak genotype calls (check the reads): {}",
            d.s("weak_calls")?
        ));
    }
    if let Some(sf) = d.opt("acmg_sf")? {
        w.extend(sf_text(&sf, s)?);
    } else if let Some(sec) = standalone(s)? {
        w.extend(sf_text(&D::of(&sec), s)?);
    }
    w.push(String::new());
    Ok(w)
}

/// The counts card, always there; a stat's missing count prints `None`.
fn counts_card(d: &D<'_>) -> Result<Card, Malformed> {
    let stat = |label: String, v: String| Line::Stat(label, Inline::Text(v));
    let mut body = vec![stat(
        "Total interesting variants".to_owned(),
        d.s_or_none("variants")?,
    )];
    if d.has("genes") {
        body.push(stat("Genes".to_owned(), d.s("genes")?));
    }
    if let Some(by) = d.opt("by_impact")? {
        let mut pairs = by.pairs()?;
        pairs.sort_by(|a, b| a.0.cmp(b.0));
        for (k, v) in pairs {
            body.push(stat(format!("{k} impact"), v.text()?));
        }
    }
    if d.has("frequency_unknown") {
        body.push(stat(
            "Frequency unknown (not rare)".to_owned(),
            d.s("frequency_unknown")?,
        ));
    }
    if d.has("weak_calls") {
        body.push(stat("Weak genotype calls".to_owned(), d.s("weak_calls")?));
    }
    Ok(Card {
        title: "Clinical Variant Filter".to_owned(),
        body,
        ..Card::default()
    })
}

/// The SF card, when the tier lists anything or says why it could not.
fn sf_card(sf: &D<'_>, consensus: bool) -> Result<Option<Card>, Malformed> {
    let shown = sf.at("clinvar_hits")?.truthy()
        || sf.at("high_impact")?.truthy()
        || sf.flag("structural")?
        || sf.flag("not_reported")?
        || sf.flag("structural_note")?
        || sf.flag("unavailable")?
        || sf.flag("high_impact_note")?
        || clinvar_only(sf)?;
    if !shown {
        return Ok(None);
    }
    let mut cells = Vec::new();
    for (g, v, z, ev) in rows(sf, consensus)? {
        let at = viewer_of(&v)?;
        cells.push(vec![
            Cell::Text(g),
            Cell::Text(v),
            Cell::Text(z),
            Cell::Text(ev),
            at,
        ]);
    }
    let listed = !cells.is_empty();
    let mut body = vec![Line::Table(Table {
        head: ["Gene", "Variant", "Genotype", "Evidence"]
            .map(str::to_owned)
            .to_vec(),
        rows: cells,
        viewer: true,
        layout: Layout::RowLines,
    })];
    body.extend(apart_lines(sf)?.into_iter().map(Line::Para));
    if let Some(n) = sf.opt("high_impact_note")? {
        body.push(Line::Para(n.text()?));
    }
    if listed {
        body.push(Line::ViewerNote);
    }
    Ok(Some(Card {
        title: if clinvar_only(sf)? {
            format!(
                "Secondary-Findings Genes ({}; {CLINVAR_ONLY})",
                sf.s("version")?
            )
        } else {
            format!("Secondary-Findings Genes ({})", sf.s("version")?)
        },
        full: true,
        caveats: vec![ACMG_NOTE],
        body,
        ..Card::default()
    }))
}

/// The HTML report's cards: the counts, then the SF table.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("clinical");
    let d = D::of(&sec);
    let mut cards = vec![html::card(&sec, counts_card(&d)?)?];
    // The same card the text report shows: the clinical section's while it
    // ran and holds one, else the one built from step 6 alone.
    if let Some(alone) = standalone(s)? {
        if let Some(card) = sf_card(&D::of(&alone), consensus_ran(s)?)? {
            cards.push(html::card(&alone, card)?);
        }
    } else if let Some(sf) = d.opt("acmg_sf")?
        && let Some(card) = sf_card(&sf, consensus_ran(s)?)?
    {
        cards.push(html::card(&sec, card)?);
    }
    Ok(HtmlPart {
        cards,
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    #[test]
    fn headline_holds_the_same_clinvar_rows_as_the_report_table() {
        let value = loads(
            r#"{"high_impact":[],"clinvar_hits":[
            {"genotype":"het"},
            {"genotype":"het","low_confidence":true},
            {"genotype":"het","condition_not_acmg":true},
            {"genotype":"unknown"},
            {"genotype":"het","rule_condition":"unresolved"}
        ]}"#,
        )
        .unwrap();
        let card = D::new(&value, "test");
        assert_eq!(counted(&card).unwrap(), [true, false, false, false, false]);
        assert_eq!(
            clinvar_count(&card).unwrap(),
            (1, ", 4 findings need review".into())
        );
    }

    #[test]
    fn rejected_saved_witnesses_stay_visible_for_review() {
        let sf = loads(
            r#"{"high_impact":[],"clinvar_hits":[
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":5,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"unphased","witness":["chr1:101 GCCAT>ACCATGGG","chr1:105 T>TGGG"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"hemi","witness":["chrX:153750000 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"hom","significance":"Pathogenic","clinical_assessment":{"version":4,"outcome":"hom","witness":["chr1:101 GCCAT>ACCATGGG"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":7,"outcome":"trans","witness":["chr1:101 GCCAT>ACCATGGG","chr1:200 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"het","significance":"Pathogenic","clinical_assessment":{"version":6,"outcome":"unphased","witness":["chr1:101 GCCAT>ACCATGGG","chr1:200 C>T"]}},
                {"gene":"BRCA1","variant":"chr17:43057100 C>T","genotype":"het","significance":"Pathogenic","rule":"All P and LP","clinical_assessment":{"version":4,"outcome":"unphased","witness":["chr17:43057100 C>T","chr17:43057120 A>G"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","rule":"All hemi, homozygous or two het. P and/or LP","clinical_assessment":{"version":3,"outcome":"hemi","witness":["chrX:153750000 C>T"]}},
                {"gene":"MUTYH","variant":"chr1:101 GCCAT>ACCATGGG","genotype":"hom","significance":"Pathogenic","rule":"P and LP (2 variants)","clinical_assessment":{"version":3,"outcome":"hom","witness":["chr1:101 GCCAT>ACCATGGG"]}},
                {"gene":"BRCA1","variant":"chr17:43057100 C>T","genotype":"hom","significance":"Pathogenic","rule":"All P and LP","clinical_assessment":{"version":4,"outcome":"hom","witness":["chr17:43057120 A>G"]}},
                {"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","significance":"Pathogenic","rule":"All hemi, homozygous or two het. P and/or LP","clinical_assessment":{"version":4,"outcome":"hemi","witness":[]}}
            ]}"#,
        ).unwrap();
        let sf = D::new(&sf, "test");
        assert_eq!(
            counted(&sf).unwrap(),
            [
                false, false, false, true, true, true, true, true, false, false, false, false
            ]
        );
        let rows = rows(&sf, false).unwrap();
        assert_eq!(rows.len(), 12);
        assert_eq!(
            clinvar_count(&sf).unwrap(),
            (5, ", 7 saved findings need reassessment".to_owned())
        );
        for row in rows[..3].iter().chain(&rows[8..]) {
            assert!(row.3.contains("result unclear"), "{row:?}");
            assert!(!row.3.contains("two pathogenic alleles"), "{row:?}");
            assert!(
                !row.3.contains("one changed copy on the only X chromosome"),
                "{row:?}"
            );
        }
        assert!(
            rows[3]
                .3
                .contains("one changed copy on the only X chromosome")
        );
        assert!(rows[4].3.contains("two pathogenic alleles"));
        assert!(rows[5].3.contains("two pathogenic alleles"));
        assert!(
            rows[6]
                .3
                .contains("two variants found, phase not determined")
        );
    }
}
