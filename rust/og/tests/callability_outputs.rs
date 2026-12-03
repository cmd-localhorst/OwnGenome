use std::path::{Path, PathBuf};

use og_facts::build::Genome;
use og_render::{escape::e, model::Summary};
use og_summary::callability::{format_cutoff, format_percent};
use pycompat::json::Value;
use pycompat::value::get;

const SAMPLE: &str = "SYN-01";

fn fixture(cutoff: &str, ordinary: &str, owned: &str) -> String {
    format!(
        r#"{{"sample":"{SAMPLE}","generated_utc":"2026-01-02 03:04 UTC",
        "run":{{"started_utc":null,"declared_sex":"female"}},
        "databases":{{"clinvar_release":null,"cpsr_clinvar_release":null,"hla_database":null}},
        "cyp2d6":null,"manifest":[],"not_run":[],"not_assessed":[],
        "sections":{{"callability":{{"title":"Gene callability","state":"ok","data":{{
          "min_share":{cutoff},"min_depth":10,"min_mapq":20,"catalog_genes":10,"read":0,
          "not_read":[{ordinary}],"not_read_owned":[{owned}],"not_on_reference":[]}}}}}}}}"#
    )
}

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct NoSequence;

impl Genome for NoSequence {
    fn get(&mut self, _: &str, _: u64, _: u64) -> Result<Vec<u8>, String> {
        panic!("the synthetic coverage fixture has no sequence or calls")
    }
}

struct Outputs {
    text: String,
    html: String,
    live: Value,
    facts: Value,
}

fn render(name: &str, raw: &str) -> Outputs {
    let summary = Summary::parse(raw).unwrap();
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-callability-{}-{name}", std::process::id())));
    std::fs::create_dir_all(&scratch.0).unwrap();
    std::fs::write(scratch.0.join("summary.json"), raw).unwrap();
    let panels =
        og_facts::panels::Panels::load(&Path::new(env!("CARGO_MANIFEST_DIR")).join("../../assets"))
            .unwrap();
    Outputs {
        text: og_render::text::report(&summary).unwrap(),
        html: og_render::html::report(&summary).unwrap(),
        live: og_live::results::build(SAMPLE, summary.root(), None).unwrap(),
        facts: og_facts::build::build(SAMPLE, &scratch.0, &panels, &mut NoSequence)
            .unwrap()
            .doc,
    }
}

fn field<'a>(obj: &'a Value, key: &str) -> &'a Value {
    get(obj, key).unwrap().unwrap()
}

fn list(v: &Value) -> &[Value] {
    let Value::Array(rows) = v else {
        panic!("expected an array: {v:?}")
    };
    rows
}

fn string(v: &Value) -> &str {
    let Value::Str(s) = v else {
        panic!("expected a string: {v:?}")
    };
    s
}

impl Outputs {
    fn card(&self) -> &Value {
        list(field(&self.live, "chapters"))
            .iter()
            .flat_map(|c| list(field(c, "sections")))
            .find(|c| string(field(c, "id")) == "callability")
            .unwrap()
    }

    fn live_row(&self, gene: &str) -> &[Value] {
        list(field(field(self.card(), "table"), "rows"))
            .iter()
            .map(list)
            .find(|r| string(&r[0]) == gene)
            .unwrap()
    }

    fn coverage(&self, gene: &str) -> &Value {
        list(field(&self.facts, "coverage"))
            .iter()
            .find(|r| string(field(r, "id")) == gene)
            .unwrap()
    }

    fn report_line(&self, expected: &str) {
        assert!(self.text.contains(expected), "text missing {expected:?}");
        assert!(
            self.html.contains(e(expected).as_ref()),
            "HTML missing {expected:?}"
        );
    }
    fn report_group(&self, expected: &str) {
        assert!(
            self.text.lines().any(|line| line.trim() == expected),
            "text missing complete group {expected:?}"
        );
        let html = format!(r#"<p class="note">{}</p>"#, e(expected));
        assert!(
            self.html.lines().any(|line| line.trim() == html),
            "HTML missing complete group {expected:?}"
        );
    }
}

#[test]
fn callability_displays_the_shared_format_at_every_output_boundary() {
    let cases = [
        (
            "default",
            "0.9",
            &[
                "0",
                "5e-324",
                "0.0009999999999999998",
                "0.001",
                "0.8999999999999999",
                "0.9",
            ][..],
        ),
        (
            "fractional",
            "0.904123456000001",
            &["0.904123456", "0.904123456000001"][..],
        ),
    ];
    for (name, cutoff, shares) in cases {
        let data = shares
            .iter()
            .enumerate()
            .map(|(i, share)| {
                format!(
                    r#"{{"gene":"TEST{i}","reasons":[],"share":{share},"status":"exon not read",
                 "worst_exon":{{"exon":"TEST{i}:exon1","share":{share}}}}}"#
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let out = render(name, &fixture(cutoff, &data, ""));
        let min = cutoff.parse::<f64>().unwrap();
        out.report_line(&format!(" {}% or more of their bases", format_cutoff(min)));
        for (i, share) in shares.iter().enumerate() {
            let gene = format!("TEST{i}");
            let percent = format!("{}%", format_percent(share.parse::<f64>().unwrap(), min));
            out.report_line(&format!(
                "{gene} ({percent}; exon {gene}:exon1 not read, {percent})"
            ));
            let row = out.live_row(&gene);
            assert_eq!(string(&row[2]), percent, "live body at {cutoff}/{share}");
            assert_eq!(
                string(&row[1]),
                format!("exon {gene}:exon1 not read, {percent}")
            );
            let note = string(field(out.coverage(&gene), "note"));
            assert!(
                note.starts_with(&format!("{percent} of the gene ")),
                "OwnHealth body: {note}"
            );
            assert!(
                note.ends_with(&format!(
                    "Exon {gene}:exon1 was not read ({percent} callable)"
                )),
                "OwnHealth exon: {note}"
            );
        }
    }
}

#[test]
fn all_outputs_distinguish_saved_and_unknown_caller_status() {
    let cases = [
        ("RAN", r#","owner_status":"ran""#, "ran", "ran"),
        (
            "ABSENT",
            r#","owner_status":"not run""#,
            "not run",
            "did not run",
        ),
        (
            "EARLIER",
            r#","owner_status":"from an earlier run""#,
            "from an earlier run",
            "has a result from an earlier run",
        ),
        ("LEGACY", "", "unknown", "is unknown"),
        ("NULL", r#","owner_status":null"#, "unknown", "is unknown"),
    ];
    let data = cases.iter().flat_map(|(tag, status, _, _)| {
        [0.0, 0.31].into_iter().enumerate().map(move |(i, share)| format!(
            r#"{{"gene":"{tag}{i}","owner":"pypgx","owner_step":"32"{status},"share":{share},"status":"not read"}}"#
        ))
    }).collect::<Vec<_>>().join(",");
    let out = render("owner-status", &fixture("0.9", "", &data));
    let facts = list(field(out.card(), "facts"));
    let fact = |label| {
        facts
            .iter()
            .map(list)
            .find(|f| string(&f[0]) == label)
            .map(|f| string(&f[1]))
    };
    assert_eq!(
        fact("Not read here, called by a step of their own"),
        Some("2")
    );
    assert_eq!(
        fact("Not read here, their own step gave no result"),
        Some("4")
    );
    assert_eq!(
        fact("Not read here, dedicated caller status unknown"),
        Some("4")
    );
    out.report_line("Not read here, called by a step of their own (2): RAN0 (0.0%) by pypgx, RAN1 (31.0%) by pypgx");
    out.report_line("Not read here, and the step that calls them gave no result in this run (4):");
    out.report_line("Not read here, dedicated caller status unknown (4):");
    for (tag, _, status, note_status) in cases {
        for i in 0..2 {
            let gene = format!("{tag}{i}");
            assert_eq!(
                string(&out.live_row(&gene)[3]),
                format!("pypgx (step 32 {status})")
            );
            if tag != "RAN" {
                out.report_line(&format!(
                    "{gene} ({}%) by pypgx, owner step 32 {status}",
                    if i == 0 { "0.0" } else { "31.0" }
                ));
            }
            let own = out.coverage(&gene);
            let note = string(field(own, "note"));
            assert!(note.ends_with(note_status), "{gene}: {note}");
            let state = if tag == "RAN" || i == 1 {
                "partial"
            } else {
                "not_assessed"
            };
            assert_eq!(string(field(own, "state")), state, "{gene}");
        }
    }
}

#[test]
fn all_outputs_keep_caller_status_for_fixed_panels_without_their_screen() {
    let owned = r#"
        {"gene":"PMS2","owner":"parascopy","owner_step":"35","share":0,"status":"not read"},
        {"gene":"SMN1","owner":"parascopy","owner_step":"35","owner_status":null,"share":0.31,
         "status":"not read","worst_exon":{"exon":"SMN1:exon1","share":0.12}},
        {"gene":"CYP2D6","owner":"pypgx","owner_step":"32","owner_status":"ran","share":0,"status":"not read"}
    "#;
    let out = render("fixed-panels-no-screen", &fixture("0.9", "", owned));
    let clinvar = "the ClinVar screen (step 06) did not run";
    let cases = [
        (
            "PMS2",
            "acmg_sf_v3.3",
            "parascopy (step 35 unknown)",
            "PMS2 (0.0%) by parascopy, owner step 35 unknown",
            clinvar,
            "run status of the dedicated caller (parascopy, step 35) is unknown",
        ),
        (
            "SMN1",
            "carrier",
            "parascopy (step 35 unknown)",
            "SMN1 (31.0%; exon SMN1:exon1 not read, 12.0%) by parascopy, owner step 35 unknown",
            clinvar,
            "run status of the dedicated caller (parascopy, step 35) is unknown",
        ),
        (
            "CYP2D6",
            "cpic",
            "pypgx (step 32 ran)",
            "Not read here, called by a step of their own (1): CYP2D6 (0.0%) by pypgx",
            "the PGx steps (07, 27) did not run",
            "the dedicated caller (pypgx, step 32) ran",
        ),
    ];
    let mut missing = Vec::new();
    for (gene, panel, live, report, screen, caller) in cases {
        assert_eq!(string(&out.live_row(gene)[3]), live);
        if gene == "CYP2D6" {
            out.report_group(report);
        } else {
            out.report_line(report);
        }
        let row = out.coverage(gene);
        assert_eq!(string(field(row, "panel")), panel, "{gene}");
        assert_eq!(string(field(row, "state")), "not_assessed", "{gene}");
        assert_eq!(string(field(row, "reason")), "not_run", "{gene}");
        let note = string(field(row, "note"));
        assert!(note.starts_with(screen), "{gene}: {note}");
        if note.matches(caller).count() != 1 {
            missing.push(format!(
                "{gene}: expected one dedicated caller note, got {note}"
            ));
        }
        if gene == "SMN1" {
            assert!(
                note.ends_with("Exon SMN1:exon1 was not read (12.0% callable)"),
                "{note}"
            );
        }
    }
    let unknown = owned.replace(r#""owner_status":"ran""#, r#""owner_status":null"#);
    let out = render("fixed-panels-unknown", &fixture("0.9", "", &unknown));
    out.report_group("Not read here, dedicated caller status unknown (3): PMS2 (0.0%) by parascopy, owner step 35 unknown, SMN1 (31.0%; exon SMN1:exon1 not read, 12.0%) by parascopy, owner step 35 unknown, CYP2D6 (0.0%) by pypgx, owner step 32 unknown");
    assert!(missing.is_empty(), "{}", missing.join("\n"));
}
