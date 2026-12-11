//! Step 50's mobile element insertions (MEGAnE): the calls per element,
//! then the status of the search near each known disease insertion.

use pycompat::json::Value;
use std::sync::LazyLock;

use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, Section, State, Summary, Table, is_str,
    need, py, truthy,
};
use crate::notes::MEI_NOTE;
use crate::{html, text};

const PATH: &str = "sections.mei.data.sites[]";
pub const TAF1_CANDIDATE: &str = "nearby SVA candidate (insertion identity needs confirmation)";

/// The site screen identifies the element class and proximity, not the
/// sequence of the disease-associated TAF1 insertion.
pub fn taf1_candidate(site: &Value) -> bool {
    let Value::Object(site) = site else {
        return false;
    };
    let status = site.get("status");
    is_str(site.get("gene"), "TAF1")
        && is_str(site.get("element"), "SVA")
        && (is_str(status, "seen") || is_str(status, "nearby call (unconfirmed)"))
}

fn site_cell(site: &Value, key: &str) -> Result<String, Malformed> {
    if key == "status" && taf1_candidate(site) {
        Ok(TAF1_CANDIDATE.to_owned())
    } else {
        py(need(site, key, PATH)?)
    }
}

/// The catalog caveat with the same status wording as the site table.
pub fn note() -> &'static str {
    static NOTE: LazyLock<String> =
        LazyLock::new(|| MEI_NOTE.replace("Not callable:", "Not assessed:"));
    &NOTE
}

fn sites<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    match d.get("sites")? {
        None => Ok(&[]),
        Some(Value::Array(a)) => Ok(a),
        Some(_) => Err(Malformed("sections.mei.data.sites is not a list".into())),
    }
}

/// `"2 (Alu 1, SVA 1)"`: the calls and their count per element.
fn counts(d: &Section<'_>) -> Result<String, Malformed> {
    let by = match d.get("by_element")?.filter(|v| truthy(v)) {
        None => String::new(),
        Some(Value::Object(o)) => o
            .iter()
            .map(|(k, v)| py(v).map(|v| format!("{k} {v}")))
            .collect::<Result<Vec<_>, _>>()?
            .join(", "),
        Some(_) => {
            return Err(Malformed(
                "sections.mei.data.by_element is not an object".into(),
            ));
        }
    };
    let by = if by.is_empty() { "none".to_owned() } else { by };
    Ok(format!(
        "{} ({by})",
        d.get("calls")?.map_or(Ok("0".to_owned()), py)?
    ))
}

/// Step 50's lines, the same in both reports: the calls per element, then
/// each catalog row, then the caveat.
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let mut out = vec![format!("Insertions called: {}", counts(d)?)];
    for x in sites(d)? {
        let f = |k: &str| site_cell(x, k);
        let call = need(x, "call", PATH)?;
        let call = if is_str(Some(call), ".") {
            String::new()
        } else {
            format!(", {}", py(call)?)
        };
        out.push(format!(
            "{} {} ({}; {}): {} (depth {}{call})",
            f("gene")?,
            f("element")?,
            f("condition")?,
            f("inheritance")?,
            f("status")?,
            f("mean_depth")?
        ));
    }
    out.push(note().to_owned());
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "mei", Some("Mobile Element Insertions (step 50)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        w.extend(
            lines(&s.section("mei"))?
                .into_iter()
                .map(|l| format!("  {l}")),
        );
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the step ran or was meant to.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("mei");
    if d.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut card = Card {
        title: "Mobile Element Insertions".to_owned(),
        full: true,
        caveats: vec![note()],
        ..Card::default()
    };
    if d.state.ran() || d.state == State::Other {
        let mut rows = Vec::new();
        for x in sites(&d)? {
            let mut row = Vec::new();
            for k in [
                "gene",
                "element",
                "condition",
                "inheritance",
                "status",
                "mean_depth",
                "call",
            ] {
                row.push(Cell::Text(site_cell(x, k)?));
            }
            rows.push(row);
        }
        card.body = vec![
            Line::Stat("Insertions called".to_owned(), Inline::Text(counts(&d)?)),
            Line::Table(Table {
                head: [
                    "Gene",
                    "Element",
                    "Condition",
                    "Inheritance",
                    "Status",
                    "Depth",
                    "Call",
                ]
                .map(str::to_owned)
                .to_vec(),
                rows,
                viewer: false,
                layout: Layout::OneLine,
            }),
        ];
    }
    Ok(HtmlPart {
        cards: vec![html::card(&d, card)?],
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn taf1_site_renders_raw_and_normalized_calls_as_candidates() {
        for status in ["seen", "nearby call (unconfirmed)"] {
            let site = pycompat::json::loads(&format!(
                r#"{{"gene":"TAF1","element":"SVA","status":"{status}"}}"#
            ))
            .unwrap();
            assert_eq!(site_cell(&site, "status").unwrap(), TAF1_CANDIDATE);
        }

        let filtered = pycompat::json::loads(
            r#"{"gene":"TAF1","element":"SVA","status":"call filtered out"}"#,
        )
        .unwrap();
        assert_eq!(site_cell(&filtered, "status").unwrap(), "call filtered out");
    }
}
