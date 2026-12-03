//! The live page's structural-variants card shows the SVs step 05's rules
//! moved from class 4 or 5 to class 3 (sv-19 of #411): the count, then one
//! line each with AnnotSV's class, the class it now has and the rule, in
//! the report's words and order. Before, only the report listed them, so a
//! class 5 SV the MHC rule moved was hidden on the live page. Synthetic
//! summaries.

use og_render::model::Summary;
use og_render::sections::annotsv::{self, MOVED_HEAD, MOVED_LABEL};
use pycompat::json::{self, Value};

/// An MHC class 5 deletion moved to 3, then a repeat-locus class 4
/// duplication moved to 3, in that order, beside one class 5 row the rules
/// kept.
const MOVED: &str = r#"[
    {"type": "DEL", "sv": "chr6:29940000-29950000", "annotsv_class": "5", "acmg_class": "3",
     "genes": ["GENEM1", "GENEM2"], "rule": "mhc",
     "rule_detail": "100% inside the MHC (chr6:29940001-29950000), whose haplotypes differ widely between people"},
    {"type": "DUP", "sv": "chr4:3074000-3075000", "annotsv_class": "4", "acmg_class": "3",
     "genes": ["GENET"], "rule": "tandem_repeat", "rule_detail": "inside the coding tandem repeat"}]"#;

fn summary(count: u32, moved: &str) -> String {
    let rows = if count > 0 {
        r#"[{"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5", "genes": ["GENEA"],
            "support": 2, "support_callers": ["manta", "delly"], "exon_edge": "no", "population_af": null}]"#
    } else {
        "[]"
    };
    format!(
        r#"{{"databases": {{}}, "sections": {{"annotsv": {{"state": "ok", "title": "AnnotSV", "data": {{
        "count": {count}, "consensus": true, "single_caller": 0, "exon_edge_checked": true,
        "exon_edge": 0, "common": 0, "rows": {rows}, "downgraded": {moved}}}}}}}}}"#
    )
}

fn strs(v: Option<&Value>) -> Vec<String> {
    match v {
        Some(Value::Array(a)) => a
            .iter()
            .map(|x| match x {
                Value::Str(s) => s.clone(),
                other => panic!("{other:?}"),
            })
            .collect(),
        other => panic!("{other:?}"),
    }
}

/// The structural-variants card's facts (label, value) and lines.
fn card(summary: &str) -> (Vec<(String, String)>, Vec<String>) {
    let v = json::loads(summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
    };
    let Some(Value::Array(chapters)) = root.get("chapters") else {
        panic!("no chapters")
    };
    for ch in chapters {
        let Value::Object(ch) = ch else { continue };
        let Some(Value::Array(cards)) = ch.get("sections") else {
            continue;
        };
        for c in cards {
            let Value::Object(c) = c else { continue };
            if c.get("id") != Some(&Value::Str("structural-variants".into())) {
                continue;
            }
            let Some(Value::Array(facts)) = c.get("facts") else {
                panic!("{c:?}")
            };
            let facts = facts
                .iter()
                .map(|f| {
                    let f = strs(Some(f));
                    (f[0].clone(), f[1].clone())
                })
                .collect();
            return (facts, strs(c.get("lines")));
        }
    }
    panic!("no structural-variants card in {out:?}")
}

/// The text report's moved block: its heading and one line per moved SV,
/// with runs of spaces folded as the live page folds them.
fn report_moved(summary: &str) -> Vec<String> {
    let s = Summary::parse(summary).unwrap();
    let fold = |l: &str| l.split_whitespace().collect::<Vec<_>>().join(" ");
    let text = annotsv::text(&s).unwrap();
    let at = text
        .iter()
        .position(|l| l.trim() == MOVED_HEAD)
        .unwrap_or_else(|| panic!("{text:?}"));
    text[at..]
        .iter()
        .take_while(|l| l.trim() == MOVED_HEAD || l.starts_with("    "))
        .map(|l| fold(l))
        .collect()
}

fn moved_fact(facts: &[(String, String)]) -> Option<&str> {
    facts
        .iter()
        .find(|(k, _)| k == MOVED_LABEL)
        .map(|(_, v)| v.as_str())
}

#[test]
fn an_mhc_class_5_sv_moved_to_3_shows_both_classes_and_the_rule() {
    let s = summary(1, MOVED);
    let (facts, lines) = card(&s);
    assert_eq!(moved_fact(&facts), Some("2"), "{facts:?}");
    let at = lines
        .iter()
        .position(|l| l == MOVED_HEAD)
        .unwrap_or_else(|| panic!("{lines:?}"));
    let mhc = &lines[at + 1];
    assert!(
        mhc.starts_with("DEL chr6:29940000-29950000 GENEM1, GENEM2 "),
        "{mhc}"
    );
    assert!(
        mhc.contains(" AnnotSV class 5 -> 3 (mhc: 100% inside the MHC"),
        "{mhc}"
    );
    assert!(
        lines[at + 2]
            .starts_with("DUP chr4:3074000-3075000 GENET AnnotSV class 4 -> 3 (tandem_repeat:"),
        "{lines:?}"
    );
}

#[test]
fn the_live_card_lists_every_moved_sv_as_the_report_does_in_its_order() {
    // Also with no class 4-5 row left: the move is all there is to see.
    for count in [1, 0] {
        let s = summary(count, MOVED);
        let report = report_moved(&s);
        assert_eq!(report.len(), 3, "{report:?}");
        let (_, lines) = card(&s);
        let at = lines
            .iter()
            .position(|l| l == MOVED_HEAD)
            .unwrap_or_else(|| panic!("{lines:?}"));
        assert_eq!(lines[at..at + report.len()], report[..], "count {count}");
        // Nothing past the report's list reads as a moved SV.
        assert!(
            !lines[at + report.len()..]
                .iter()
                .any(|l| l.contains("AnnotSV class")),
            "{lines:?}"
        );
    }
}

#[test]
fn no_moved_sv_means_no_moved_count_and_no_moved_list() {
    for moved in ["[]", "null"] {
        let s = summary(1, moved);
        let (facts, lines) = card(&s);
        assert_eq!(moved_fact(&facts), None, "{facts:?}");
        assert!(!lines.iter().any(|l| l == MOVED_HEAD), "{lines:?}");
    }
}
