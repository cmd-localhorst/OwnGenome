//! Step 46's LPA KIV-2 repeat count with its 95% interval, the KIV-2
//! 4925G>A null allele, step 42's two LPA markers, the flag and the
//! advice: the same lines in both reports.

use og_summary::lpa::{C_MARKER, C_MARKER_CAVEAT, evidence};
use pycompat::json::Value;

use crate::html;
use crate::model::{
    Card, Colour, HtmlPart, Inline, Line, Malformed, Section, State, Summary, get, is_str, need,
    py, py_eq, truthy,
};
use crate::notes::LPA_NOTE;
use crate::sections::paralogs::shows_body;
use crate::sections::smn1::marker_state;
use crate::text;

/// What a null allele means for the level, and how to measure it.
pub const LPA_NULL_CAVEAT: &str = "A null allele lowers the Lp(a) made from the copies it sits on; \
    the Lp(a) blood test is the measure.";

/// What step 46's message says its 95% interval covers, as the label the
/// count is shown with: read sampling only (no catalog error term), or read
/// sampling plus the error measured against assembled genomes. `None` for
/// a message from before step 46 said it, which keeps its old label.
pub fn interval_label(message: &str) -> Option<&'static str> {
    if message.contains("(95% interval for read sampling,") {
        Some("95% interval for read sampling only")
    } else if message.contains("read sampling plus the error measured against assembled genomes") {
        Some("95% interval for read sampling and the error measured against assembled genomes")
    } else {
        None
    }
}

/// The interval as the count's headline shows it: `95% interval for read
/// sampling only, 31.0 to 46.5`, or `95% interval 31.0 to 46.5` when the
/// message does not say what it covers.
pub fn interval_text(message: &str, lo: &str, hi: &str) -> String {
    match interval_label(message) {
        Some(label) => format!("{label}, {lo} to {hi}"),
        None => format!("95% interval {lo} to {hi}"),
    }
}

/// The lines of the text section and of the card.
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let dot = |k: &str| d.get(k).and_then(|v| v.map_or(Ok(".".to_owned()), py));
    let need = |k: &str| d.need(k).and_then(py);
    let mut out = vec![if is_str(d.get("status")?, "estimated") {
        let message = match d.get("message")? {
            Some(Value::Str(m)) => m.as_str(),
            _ => "",
        };
        format!(
            "KIV-2 repeats (both chromosomes): {} ({}), {}",
            need("kiv2_copies")?,
            interval_text(message, &need("ci95_low")?, &need("ci95_high")?),
            need("class")?
        )
    } else {
        format!("KIV-2 repeats: {}", dot("status")?)
    }];
    out.push(format!("  {}", dot("message")?));
    if let Some(na) = d.get("null_allele")?.filter(|v| truthy(v)) {
        let path = "sections.lpa.data.null_allele";
        let rsid = match get(na, "rsid", path)?.filter(|v| truthy(v)) {
            Some(v) => py(v)?,
            None => ".".to_owned(),
        };
        let rsid = rsid.split(' ').next().unwrap_or_default();
        out.push(format!(
            "KIV-2 4925G>A null allele ({rsid}): {}",
            marker_state(na)?
        ));
        out.push(format!(
            "  {}",
            get(na, "message", path)?.map_or(Ok(".".to_owned()), py)?
        ));
        out.push(format!("  {LPA_NULL_CAVEAT}"));
    }
    let variants: &[Value] = match d.get("variants")? {
        None => &[],
        Some(Value::Array(a)) => a,
        Some(_) => return Err(Malformed("sections.lpa.data.variants is not a list".into())),
    };
    for v in variants {
        let path = "sections.lpa.data.variants[]";
        let rsid = py(need_v(v, "rsid", path)?)?;
        let genotype = py(need_v(v, "genotype", path)?)?;
        if rsid == C_MARKER {
            if is_str(get(v, "status", path)?, "called") {
                out.push(format!("{rsid}: {genotype}. {C_MARKER_CAVEAT}"));
            } else {
                out.push(format!("{rsid}: not read."));
            }
            continue;
        }
        let n = need_v(v, "risk_alleles", path)?;
        let count = if matches!(n, Value::Null) {
            "not read".to_owned()
        } else {
            let s = if py_eq(n, &Value::Int(1)) { "" } else { "s" };
            format!("{} risk allele{s}", py(n)?)
        };
        out.push(format!("{rsid}: {genotype} ({count})"));
    }
    if !d.get("variants")?.is_some_and(truthy) {
        out.push(
            "rs10455872 and rs3798220: not read (step 42, the traits panel, did not run)"
                .to_owned(),
        );
    }
    out.push(evidence(d.data).message());
    out.push(dot("advice")?);
    Ok(out)
}

fn need_v<'a>(v: &'a Value, k: &str, path: &str) -> Result<&'a Value, Malformed> {
    need(v, k, path)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(
        s,
        "lpa",
        Some("Lp(a): LPA KIV-2 Repeat Count and LPA Markers"),
    )?
    else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        w.extend(lines(&s.section("lpa"))?.iter().map(|l| format!("  {l}")));
        w.push(format!("  {LPA_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when step 46 is in the summary.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("lpa");
    if d.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut body = Vec::new();
    let mut caveats = Vec::new();
    if shows_body(&d) {
        if evidence(d.data).has_signal() {
            body.push(Line::Stat(
                "Genetic findings associated with higher Lp(a)".to_owned(),
                Inline::Badge("Yes".to_owned(), Colour::Yellow),
            ));
        }
        body.extend(lines(&d)?.into_iter().map(Line::Para));
        caveats.push(LPA_NOTE);
    }
    let card = html::card(
        &d,
        Card {
            title: "Lp(a): LPA KIV-2 Repeat Count".to_owned(),
            caveats,
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
