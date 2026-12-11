//! One variant is one finding on the live site, and level counts count distinct
//! variants or events rather than per-source records.

use og_live::results::build;
use pycompat::json::{Value, loads};
use std::path::PathBuf;

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

fn int_val(v: &Value) -> i128 {
    match v {
        Value::Int(n) => *n,
        _ => panic!("expected integer, got {v:?}"),
    }
}

fn evidence_pairs(f: &Value) -> Vec<(String, String)> {
    list(field(f, "evidence"))
        .iter()
        .filter_map(|row| {
            let items = list(row);
            Some((
                text(items.first()?).to_owned(),
                text(items.get(1)?).to_owned(),
            ))
        })
        .collect()
}

fn build_from(json: &str) -> Value {
    build("S", &loads(json).expect("valid summary"), None).expect("build results")
}

#[test]
fn dmd_x_linked_finding_has_a_clinical_follow_up_instead_of_a_carrier_plan() {
    let fixture = r#"{"sections":{
        "carrier":{"state":"ok","data":{"carriers":[{
            "gene":"DMD","variant":"chrX:32000001 A>C","genotype":"het","inheritance":"XL",
            "significance":"Pathogenic","condition":"Duchenne and Becker muscular dystrophy",
            "clinvar_condition":"Duchenne muscular dystrophy"
        }],"hom_or_hemizygous":[],"set_aside":[]}},
        "clinvar":{"state":"ok","data":{"count":1,"hits":[{
            "chrom":"chrX","pos":32000001,"ref":"A","alt":"C","genotype":"het",
            "gene":"DMD","significance":"Pathogenic","stars":2,"low_confidence":false
        }]}}
    }}"#;
    let doc = build_from(fixture);
    let findings = list(field(&doc, "findings"));
    let [dmd] = findings else {
        panic!("{findings:?}")
    };
    assert_eq!(text(field(dmd, "level")), "review");
    let lede = text(field(dmd, "text"));
    assert!(
        lede.contains("can have signs") && lede.contains("cardiac assessment"),
        "{dmd:?}"
    );
    let plan = format!("{:?}", field(dmd, "plan"));
    assert!(
        !plan.contains("not affected") && !plan.contains("partner"),
        "{plan}"
    );
    let overview = og_live::results::overview(&loads(fixture).unwrap()).unwrap();
    let lead = text(field(&overview, "lead"));
    assert!(lead.contains("DMD"), "{overview:?}");
    assert!(
        !lead.contains("partner") && !lead.contains("not affected"),
        "{lead}"
    );
}

fn ids(doc: &Value) -> Vec<(String, String, String)> {
    list(field(doc, "findings"))
        .iter()
        .map(|f| {
            (
                text(field(f, "id")).to_owned(),
                text(field(f, "level")).to_owned(),
                text(field(f, "card")).to_owned(),
            )
        })
        .collect()
}

fn level(doc: &Value, name: &str) -> i128 {
    int_val(field(field(doc, "levels"), name))
}

fn golden_all() -> Value {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let raw =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    loads(&raw).expect("valid summary-collect/all/all.json")
}

#[test]
fn brca1_variant_is_one_review_finding_with_all_four_sources() {
    let summary = golden_all();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));

    let brca1: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            let detail = text(field(f, "detail"));
            let id = text(field(f, "id"));
            let gene = text(field(f, "gene"));
            detail.contains("43057100") || id.contains("43057100") || gene.contains("BRCA1")
        })
        .collect();
    assert_eq!(
        brca1.len(),
        1,
        "expected one finding for BRCA1 chr17:43057100 C>T, got {}: {:?}",
        brca1.len(),
        brca1
            .iter()
            .map(|f| (
                text(field(f, "id")),
                text(field(f, "level")),
                text(field(f, "title"))
            ))
            .collect::<Vec<_>>()
    );

    let f = brca1[0];
    // The combined allele is unphased, and CPSR reports disagreement and
    // flagged reads. The merged finding keeps those reasons for review.
    assert_eq!(text(field(f, "level")), "review");
    assert!(
        !text(field(f, "text")).contains("not affected"),
        "the BRCA1 review must not say 'not affected': {}",
        text(field(f, "text"))
    );

    let ev = evidence_pairs(f);
    let has_sf = ev
        .iter()
        .any(|(k, v)| k == "Reporting list" || v.contains("ACMG SF"));
    let has_cpsr = ev.iter().any(|(k, _)| k.contains("CPSR"));
    let has_clinvar = ev
        .iter()
        .any(|(k, v)| k.contains("ClinVar review") || (k.contains("ClinVar") && v.contains("★★★")));
    let has_carrier = ev
        .iter()
        .any(|(k, v)| k.contains("Carrier") || v.contains("Fanconi anemia"));
    assert!(has_sf, "missing SF evidence in {ev:?}");
    assert!(has_cpsr, "missing CPSR evidence in {ev:?}");
    assert!(has_clinvar, "missing ClinVar evidence in {ev:?}");
    assert!(has_carrier, "missing carrier evidence in {ev:?}");

    // MUTYH chr1:45331556 C>T and GLA chrX:101398000 C>T also collapse to one finding each.
    let mutyh_45331556: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            text(field(f, "detail")).contains("45331556")
                || text(field(f, "id")).contains("45331556")
        })
        .collect();
    assert_eq!(
        mutyh_45331556.len(),
        1,
        "MUTYH chr1:45331556 should be one finding"
    );
    assert_eq!(text(field(mutyh_45331556[0], "level")), "review");
    assert!(!text(field(mutyh_45331556[0], "text")).contains("not affected"));

    let gla: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            text(field(f, "detail")).contains("101398000")
                || text(field(f, "id")).contains("101398000")
        })
        .collect();
    assert_eq!(gla.len(), 1, "GLA chrX:101398000 should be one finding");
    // This saved row has unknown genotype and an unclear phase assessment.
    assert_eq!(text(field(gla[0], "level")), "review");
    assert!(text(field(gla[0], "text")).contains("Confirm with clinical testing"));

    // The act count equals the number of distinct act findings (no duplicate variants).
    let act_findings: Vec<&Value> = findings
        .iter()
        .filter(|f| text(field(f, "level")) == "act")
        .collect();
    assert_eq!(
        int_val(field(field(&doc, "levels"), "act")) as usize,
        act_findings.len()
    );
    let act_brca1 = act_findings
        .iter()
        .filter(|f| {
            text(field(f, "id")) == "variant-17-43057100-c-t"
                || list(field(f, "aliases"))
                    .iter()
                    .any(|a| text(a).starts_with("cpsr-brca1"))
        })
        .count();
    assert_eq!(
        act_brca1, 0,
        "the unresolved BRCA1 variant must have no separate Act finding"
    );
}

#[test]
fn ar_only_carrier_with_no_other_source_keeps_one_carrier_finding() {
    let summary = loads(
        r#"{
          "sections": {
            "carrier": {
              "state": "ok",
              "data": {
                "genes_on_list": 1,
                "carriers": [{
                  "gene": "CFTR",
                  "variant": "chr7:117559590 ATCT>A",
                  "genotype": "het",
                  "zygosity": "het",
                  "significance": "Pathogenic",
                  "stars": 4,
                  "gq": 50,
                  "dp": 30,
                  "low_confidence": false,
                  "inheritance": "AR",
                  "condition": "Cystic fibrosis"
                }],
                "hom_or_hemizygous": [],
                "set_aside": []
              }
            }
          }
        }"#,
    )
    .unwrap();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1);
    assert_eq!(text(field(&findings[0], "level")), "carrier");
    assert!(text(field(&findings[0], "text")).contains("heterozygous carrier finding in CFTR"));
    assert_eq!(int_val(field(field(&doc, "levels"), "carrier")), 1);
}

#[test]
fn dominant_carrier_gene_never_emits_not_affected_finding() {
    for dom in ["AD", "SD"] {
        let summary = loads(&format!(
            r#"{{
              "sections": {{
                "carrier": {{
                  "state": "ok",
                  "data": {{
                    "genes_on_list": 1,
                    "carriers": [{{
                      "gene": "BRCA1",
                      "variant": "chr17:43057100 C>T",
                      "genotype": "het",
                      "zygosity": "het",
                      "significance": "Pathogenic",
                      "stars": 3,
                      "gq": 60,
                      "dp": 35,
                      "low_confidence": false,
                      "inheritance": "AR",
                      "condition": "Fanconi anemia",
                      "dominant": "{dom}"
                    }}],
                    "hom_or_hemizygous": [],
                    "set_aside": []
                  }}
                }}
              }}
            }}"#
        ))
        .unwrap();
        let doc = build("S", &summary, None).expect("build results");
        let findings = list(field(&doc, "findings"));
        assert!(
            findings.is_empty(),
            "dominant={dom} carrier-only row should not emit a 'not affected' finding: {findings:?}"
        );
        assert_eq!(int_val(field(field(&doc, "levels"), "carrier")), 0);
    }
}

#[test]
fn different_multigene_allele_remains_visible() {
    // A ClinVar row under a comma-joined gene list ("BRCA1,NBR2", with
    // spaces and an empty member) at another allele of an SF gene is a
    // finding of its own; the same allele folds into the SF finding.
    for gene in ["BRCA1,NBR2", " BRCA1 , ,NBR2 "] {
        let doc = build_from(&format!(
            r#"{{"sections": {{
              "clinical": {{"state": "ok", "data": {{"acmg_sf": {{
                "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
                "high_impact": [], "clinvar_hits": [{{"gene": "BRCA1", "variant": "chr17:43057100 C>T",
                  "genotype": "het", "significance": "Pathogenic", "stars": 3,
                  "low_confidence": false, "rule": "All P and LP"}}]}}}}}},
              "clinvar": {{"state": "ok", "data": {{"count": 2, "hits": [
                {{"chrom": "chr17", "pos": 43099999, "ref": "A", "alt": "G", "genotype": "het",
                  "gene": "{gene}", "significance": "Pathogenic", "stars": 2, "low_confidence": false}},
                {{"chrom": "chr17", "pos": 43057100, "ref": "C", "alt": "T", "genotype": "het",
                  "gene": "{gene}", "significance": "Pathogenic", "stars": 3, "low_confidence": false}}
              ]}}}}
            }}}}"#
        ));
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 2, "{gene:?}: {:?}", ids(&doc));
        assert_eq!(int_val(field(field(&doc, "levels"), "act")), 1);
        assert_eq!(int_val(field(field(&doc, "levels"), "review")), 1);
        let review = findings
            .iter()
            .find(|f| text(field(f, "level")) == "review")
            .unwrap();
        assert!(text(field(review, "id")).contains("43099999"), "{review:?}");
        let act = findings
            .iter()
            .find(|f| text(field(f, "level")) == "act")
            .unwrap();
        assert!(
            evidence_pairs(act)
                .iter()
                .any(|(k, v)| k == "ClinVar review" && v == "★★★"),
            "{act:?}"
        );
    }
}

#[test]
fn collision_across_chr_prefix_keeps_highest_level_and_merges_evidence() {
    let summary = loads(
        r#"{
          "sections": {
            "cpsr": {
              "state": "ok",
              "data": {
                "plp": [{
                  "gene": "BRCA2",
                  "variant": "13:32338000 G>A",
                  "final": "Likely_Pathogenic",
                  "clinvar": "Likely_pathogenic",
                  "low_confidence": false
                }]
              }
            },
            "clinvar": {
              "state": "ok",
              "data": {
                "count": 1,
                "hits": [{
                  "chrom": "chr13",
                  "pos": 32338000,
                  "ref": "G",
                  "alt": "A",
                  "genotype": "het",
                  "gene": "BRCA2",
                  "significance": "Likely pathogenic",
                  "stars": 2,
                  "low_confidence": false
                }]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));
    assert_eq!(
        findings.len(),
        1,
        "13:32338000 and chr13:32338000 must merge"
    );
    assert_eq!(text(field(&findings[0], "level")), "act");
    assert_eq!(int_val(field(field(&doc, "levels"), "act")), 1);
    assert_eq!(int_val(field(field(&doc, "levels"), "review")), 0);
    let ev = evidence_pairs(&findings[0]);
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Class" && v == "Likely_Pathogenic"),
        "{ev:?}"
    );
    assert!(
        ev.iter().any(|(k, v)| k == "ClinVar review" && v == "★★"),
        "{ev:?}"
    );
}

const CPSR_BRCA1: &str = r#""cpsr": {"state": "ok", "data": {"plp": [{"gene": "BRCA1",
    "variant": "17:43057100 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
    "low_confidence": false}]}}"#;

#[test]
fn public_clinvar_record_survives_unrelated_sf_allele() {
    // Public ClinVar records: 37618 (BRCA1 chr17:43070927 C>A) is the SF
    // finding; 91623 (chr17:43091437 A>C, GENEINFO BRCA1 and LOC126862571)
    // is another allele and stays a ClinVar finding.
    let doc = build_from(
        r#"{"sections": {
          "clinical": {"state": "ok", "data": {"acmg_sf": {
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
            "high_impact": [], "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43070927 C>A",
              "genotype": "het", "significance": "Pathogenic", "stars": 3,
              "low_confidence": false, "rule": "All P and LP"}]}}},
          "clinvar": {"state": "ok", "data": {"count": 2, "hits": [
            {"chrom": "chr17", "pos": 43070927, "ref": "C", "alt": "A", "genotype": "het",
             "gene": "BRCA1", "significance": "Pathogenic", "stars": 3, "low_confidence": false},
            {"chrom": "chr17", "pos": 43091437, "ref": "A", "alt": "C", "genotype": "het",
             "gene": "BRCA1,LOC126862571", "significance": "Pathogenic", "stars": 2,
             "low_confidence": false}]}}
        }}"#,
    );
    let got = ids(&doc);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(
        got.iter()
            .any(|(id, lv, _)| id.starts_with("variant-17-43070927") && lv == "act"),
        "{got:?}"
    );
    assert!(
        got.iter()
            .any(|(id, lv, _)| id.contains("43091437") && lv == "review"),
        "{got:?}"
    );
}

#[test]
fn a_carrier_row_keeps_its_level_over_the_same_clinvar_record() {
    // The carrier list is the ClinVar record read with the gene's
    // inheritance, so a plain AR carrier stays a carrier finding with the
    // ClinVar evidence; a dominant gene's single carrier row sets no level,
    // so the ClinVar finding stands at review with the list's context.
    let hit = |gene: &str, pos: u64, r: &str, a: &str| {
        format!(
            r#"{{"chrom": "chr7", "pos": {pos}, "ref": "{r}", "alt": "{a}", "genotype": "het",
               "gene": "{gene}", "significance": "Pathogenic", "stars": 4, "low_confidence": false}}"#
        )
    };
    let row = |gene: &str, variant: &str, dominant: &str| {
        format!(
            r#"{{"gene": "{gene}", "variant": "{variant}", "genotype": "het", "zygosity": "het",
               "significance": "Pathogenic", "stars": 4, "low_confidence": false,
               "inheritance": "AR", "condition": "Cond {gene}"{dominant}}}"#
        )
    };
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 3, "hits": [{}, {}, {}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 3, "carriers": [{}, {}, {}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#,
        hit("CFTR", 117559590, "ATCT", "A"),
        hit("DOMG", 100, "C", "T"),
        hit("DEMOA, DEMOB", 200, "C", "T"),
        row("CFTR", "chr7:117559590 ATCT>A", ""),
        row("DOMG", "chr7:100 C>T", r#", "dominant": "AD""#),
        row("DEMOA", "chr7:200 C>T", ""),
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 3, "{:?}", ids(&doc));
    let cftr = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "CFTR")
        .unwrap();
    assert_eq!(text(field(cftr, "level")), "carrier");
    assert!(
        evidence_pairs(cftr)
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{cftr:?}"
    );
    let dom = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "DOMG")
        .unwrap();
    assert_eq!(text(field(dom, "level")), "review");
    assert!(!text(field(dom, "text")).contains("not affected"));
    assert!(
        evidence_pairs(dom)
            .iter()
            .any(|(k, v)| k == "Carrier list" && v.contains("dominant AD")),
        "{dom:?}"
    );
    let multi_gene = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "DEMOA, DEMOB")
        .unwrap();
    assert_eq!(text(field(multi_gene, "level")), "review");
    assert_eq!(text(field(multi_gene, "card")), "clinvar");
}

#[test]
fn a_saved_dominant_carrier_row_with_held_evidence_stays_in_review() {
    let summary = r#"{"sections": {
      "carrier": {"state": "ok", "data": {"genes_on_list": 1, "carriers": [{
        "gene": "DEMOA", "variant": "chr7:150 C>T", "genotype": "het", "zygosity": "het",
        "condition": "Synthetic condition", "inheritance": "AR", "dominant": "AD",
        "significance": "Pathogenic", "stars": 3, "low_confidence": true,
        "call_evidence": "Genotyping array call. Confirm with clinical testing"
      }], "hom_or_hemizygous": [], "set_aside": []}}}
    }"#;
    let doc = build_from(summary);
    assert_eq!(
        ids(&doc),
        [(
            "variant-7-150-c-t".into(),
            "review".into(),
            "carrier-list".into()
        )]
    );
    let finding = &list(field(&doc, "findings"))[0];
    assert!(text(field(finding, "title")).starts_with("Unconfirmed variant"));
    assert!(text(field(finding, "text")).contains("Confirm with clinical testing"));

    let measured = summary.replace(
        r#", "low_confidence": true,
        "call_evidence": "Genotyping array call. Confirm with clinical testing""#,
        r#", "low_confidence": false"#,
    );
    assert!(ids(&build_from(&measured)).is_empty());
}

#[test]
fn two_hit_gene_clinvar_row_folds_into_the_two_hits() {
    let doc = build_from(
        r#"{"sections": {
          "clinvar": {"state": "ok", "data": {"count": 1, "hits": [
            {"chrom": "chr5", "pos": 70951946, "ref": "C", "alt": "T", "genotype": "hom",
             "gene": "SMN1", "significance": "Pathogenic", "stars": 2, "low_confidence": false}]}},
          "carrier": {"state": "ok", "data": {"genes_on_list": 1, "carriers": [],
            "hom_or_hemizygous": [{"gene": "SMN1", "variant": "chr5:70951946 C>T",
              "genotype": "hemizygous", "zygosity": "hemizygous", "significance": "Pathogenic",
              "stars": 2, "low_confidence": false, "inheritance": "AR",
              "condition": "Spinal muscular atrophy"}],
            "set_aside": [], "two_hits": {"genes": [{"gene": "SMN1", "verdict": "biallelic",
              "variant": "chr5:70951946 C>T", "genotype": "hemizygous"}]}}}
        }}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    assert_eq!(text(field(&findings[0], "id")), "two-hits-smn1");
    assert_eq!(text(field(&findings[0], "level")), "review");
    assert!(
        evidence_pairs(&findings[0])
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{:?}",
        findings[0]
    );
}

#[test]
fn completed_cpsr_has_a_visible_card_for_merged_result() {
    // Step 06's SF card (sections.acmg_sf) and CPSR report one allele while
    // step 23 has not written its card: the merged finding is filed under the
    // CPSR card, which the page shows, with the SF evidence folded in.
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "acmg_sf": {{"state": "ok", "data": {{"version": "ACMG SF v3.3", "genes_on_list": 84,
            "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
              {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
                "significance": "Pathogenic", "stars": 3, "low_confidence": false,
                "rule": "All P and LP"}}]}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    let f = &findings[0];
    assert_eq!(text(field(f, "card")), "cpsr");
    assert_eq!(text(field(f, "level")), "act");
    assert_eq!(list(field(f, "steps")), [Value::Str("17".into())]);
    assert!(
        evidence_pairs(f).iter().any(|(k, _)| k == "Reporting list"),
        "{f:?}"
    );
    // Both on: the SF card presents, as before.
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinical": {{"state": "ok", "data": {{"acmg_sf": {{"version": "ACMG SF v3.3",
            "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
              {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
                "significance": "Pathogenic", "stars": 3, "low_confidence": false,
                "rule": "All P and LP"}}]}}}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    assert_eq!(
        ids(&doc),
        [(
            "variant-17-43057100-c-t".to_owned(),
            "act".to_owned(),
            "clinical-filter".to_owned()
        )]
    );
}

fn gla(genotype: &str, list_key: &str, inheritance: &str, dominant: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "chrX", "pos": 101398000, "ref": "C", "alt": "T", "genotype": "het",
             "gene": "GLA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [], "hom_or_hemizygous": [],
            "{list_key}": [{{"gene": "GLA", "variant": "chrX:101398000 C>T", "genotype": "{genotype}",
              "zygosity": "{genotype}", "significance": "Pathogenic", "stars": 2,
              "low_confidence": false, "inheritance": "{inheritance}", "condition": "Fabry disease"{dominant}}}],
            "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn heterozygous_xld_does_not_claim_unaffected() {
    for (inheritance, dominant) in [("XL", r#", "dominant": "XLD""#), ("XLD", "")] {
        let doc = gla("het", "carriers", inheritance, dominant);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert_eq!(text(field(f, "card")), "carrier-list");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(!text(field(f, "title")).contains("carrier"), "{f:?}");
        assert_eq!(level(&doc, "carrier"), 0);
    }
}

#[test]
fn male_hemizygous_xld_is_still_an_act_finding() {
    let doc = gla(
        "hemizygous",
        "hom_or_hemizygous",
        "XL",
        r#", "dominant": "XLD""#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    assert_eq!(text(field(&findings[0], "level")), "review");
    assert!(text(field(&findings[0], "text")).contains("confirm with clinical testing"));
}

fn cpsr_and_clinvar(cpsr_variant: &str, hits: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "cpsr": {{"state": "ok", "data": {{"plp": [{{"gene": "DEMO", "variant": "{cpsr_variant}",
            "final": "Pathogenic", "clinvar": "Pathogenic", "low_confidence": false}}]}}}},
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [{hits}]}}}}
        }}}}"#
    ))
}

fn hit13(chrom: &str, r: &str, a: &str, af: &str) -> String {
    format!(
        r#"{{"chrom": "{chrom}", "pos": 200, "ref": "{r}", "alt": "{a}", "genotype": "het",
            "gene": "DEMO", "significance": "Pathogenic", "stars": 1, "low_confidence": false, "af": {af}}}"#
    )
}

#[test]
fn indel_padding_does_not_create_another_finding() {
    let doc = cpsr_and_clinvar("13:200 AGT>AT", &hit13("chr13", "AG", "A", "null"));
    assert_eq!(ids(&doc).len(), 1, "{:?}", ids(&doc));
    assert_eq!(level(&doc, "act"), 1);
    assert_eq!(level(&doc, "review"), 0);
}

#[test]
fn mixed_case_chromosome_prefix_normalizes() {
    for cpsr in ["cHr13:200 a>g", "CHR13:200 A>G", "13:200 A>G"] {
        let doc = cpsr_and_clinvar(cpsr, &hit13("chr13", "A", "G", "null"));
        assert_eq!(ids(&doc).len(), 1, "{cpsr}: {:?}", ids(&doc));
        assert_eq!(level(&doc, "review"), 0);
    }
    // A different ALT at the same place is another variant.
    let doc = cpsr_and_clinvar("cHr13:200 A>G", &hit13("chr13", "A", "T", "null"));
    assert_eq!(ids(&doc).len(), 2, "{:?}", ids(&doc));
}

#[test]
fn merged_carrier_keeps_below_floor_warning() {
    let doc = build_from(&format!(
        r#"{{"sections": {{
          {CPSR_BRCA1},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 3, "low_confidence": true, "inheritance": "AR",
              "condition": "Fanconi anemia", "dominant": "AD"}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    let ev = evidence_pairs(&findings[0]);
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Carrier call" && v == "low confidence: check the reads"),
        "{ev:?}"
    );
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Carrier list" && v.contains("Fanconi anemia")),
        "{ev:?}"
    );
}

#[test]
fn same_structural_event_counts_once_and_small_variant_at_start_survives() {
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinical": {{"state": "ok", "data": {{"acmg_sf": {{"version": "ACMG SF v3.3",
            "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [],
            "structural": [{{"gene": "BRCA1", "variant": "DEL chr17:43057100-43060000",
              "acmg_class": "5", "caller": null, "support": 2, "via": null}}]}}}}}},
          "annotsv": {{"state": "ok", "data": {{"count": 1, "rows": [{{"type": "DEL",
            "sv": "17:43057100-43060000", "gt": "0/1", "length": "-2900", "acmg_class": "5",
            "genes": ["BRCA1"], "caller": "manta", "support": null, "support_callers": [],
            "exon_edge": "yes", "exon_edge_detail": "exon 2", "population_af": 0.001,
            "population_source": "gnomAD", "common": false, "annotsv_class": "5", "rule": "",
            "rule_detail": ""}}]}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    let got = ids(&doc);
    assert_eq!(level(&doc, "act"), 2, "{got:?}");
    assert_eq!(
        got.iter().filter(|(_, lv, _)| lv == "act").count(),
        2,
        "{got:?}"
    );
    assert!(
        got.iter().any(|(id, _, _)| id.starts_with("variant-17-")),
        "{got:?}"
    );
    let sv = list(field(&doc, "findings"))
        .iter()
        .find(|f| text(field(f, "id")).starts_with("event-17-"))
        .unwrap_or_else(|| panic!("{got:?}"));
    assert!(
        evidence_pairs(sv)
            .iter()
            .any(|(k, v)| k == "AnnotSV class" && v == "5"),
        "{sv:?}"
    );
}

#[test]
fn duplicate_clinvar_order_does_not_change_displayed_af() {
    let a = hit13("13", "A", "G", "0.002");
    let b = hit13("chr13", "A", "G", "0.0001");
    let pick = |hits: String| {
        let doc = cpsr_and_clinvar("13:200 A>G", &hits);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        (
            field(&findings[0], "af").clone(),
            text(field(&findings[0], "viewer")).to_owned(),
        )
    };
    let forward = pick(format!("{a}, {b}"));
    let backward = pick(format!("{b}, {a}"));
    assert_eq!(forward, backward);
    // The highest known frequency, and the viewer spelling with chr.
    assert_eq!(forward, (Value::Float(0.002), "chr13:200".to_owned()));
}

fn gjb2(hit_condition: &str, row_condition: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "chr13", "pos": 20189359, "ref": "G", "alt": "A", "genotype": "het",
             "gene": "GJB2", "significance": "Pathogenic", "stars": 2, "low_confidence": false{hit_condition}}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "GJB2", "variant": "chr13:20189359 G>A", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 2, "gq": 60, "dp": 35, "low_confidence": false,
              "inheritance": "AR", "condition": "Nonsyndromic hearing loss, recessive (DFNB1A)"{row_condition}}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn allele_with_a_dominant_clinvar_condition_is_not_a_carrier_result() {
    // Public ClinVar 17011 (GJB2 13:20189359 G>A, two stars) names autosomal
    // dominant hearing loss beside the recessive one.
    let cond = r#", "clinvar_condition": "Autosomal recessive nonsyndromic hearing loss 1A / Autosomal dominant nonsyndromic hearing loss 3A""#;
    for (hit, row) in [(cond, cond), (cond, "")] {
        let doc = gjb2(hit, row);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "ClinVar condition" && v.contains("dominant")),
            "{f:?}"
        );
        assert_eq!(level(&doc, "carrier"), 0);
    }
    // A recessive condition only: one carrier finding, as before.
    let rec = r#", "clinvar_condition": "Autosomal recessive nonsyndromic hearing loss 1A""#;
    let doc = gjb2(rec, rec);
    assert_eq!(
        ids(&doc),
        [(
            "variant-13-20189359-g-a".to_owned(),
            "carrier".to_owned(),
            "carrier-list".to_owned()
        )]
    );
}

#[test]
fn failed_or_stale_step_23_card_does_not_hide_the_cpsr_result() {
    let sf = r#"{"acmg_sf": {"version": "ACMG SF v3.3", "genes_on_list": 84,
        "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
          {"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
           "significance": "Pathogenic", "stars": 3, "low_confidence": false,
           "rule": "All P and LP"}]}}"#;
    let step6 = format!(
        r#""acmg_sf": {{"state": "ok", "data": {}}}"#,
        &sf[11..sf.len() - 1]
    );
    for clinical in [
        r#""clinical": {"state": "failed"}"#.to_owned(),
        format!(r#""clinical": {{"state": "stale", "data": {sf}}}"#),
    ] {
        let doc = build_from(&format!(
            r#"{{"sections": {{ {clinical}, {step6}, {CPSR_BRCA1} }}}}"#
        ));
        assert_eq!(
            ids(&doc),
            [(
                "variant-17-43057100-c-t".to_owned(),
                "act".to_owned(),
                "cpsr".to_owned()
            )],
            "{clinical}"
        );
        let f = &list(field(&doc, "findings"))[0];
        assert!(
            evidence_pairs(f).iter().any(|(k, _)| k == "Reporting list"),
            "{f:?}"
        );
    }
}

#[test]
fn unsplit_alt_lists_are_not_trimmed_into_another_variant() {
    let doc = cpsr_and_clinvar("13:200 AC>T,GC", &hit13("chr13", "A", "T,G", "null"));
    assert_eq!(ids(&doc).len(), 2, "{:?}", ids(&doc));
}

fn one_copy(gene: &str, chrom: &str, pos: u64, r: &str, a: &str, condition: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "{chrom}", "pos": {pos}, "ref": "{r}", "alt": "{a}", "genotype": "het",
             "gene": "{gene}", "significance": "Pathogenic", "stars": 1, "low_confidence": false,
             "clinvar_condition": "{condition}"}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "{gene}", "variant": "{chrom}:{pos} {r}>{a}", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 1, "gq": 60, "dp": 35, "low_confidence": false,
              "inheritance": "AR", "condition": "Cond {gene}", "clinvar_condition": "{condition}"}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn semidominant_clinvar_condition_is_not_a_carrier_result() {
    // Public ClinVar 13675 (ALPL chr1:21563219 G>A) and 4852199 (COL4A3
    // chr2:227259852 GC>G) name semidominant conditions.
    for (gene, chrom, pos, r, a, condition) in [
        (
            "ALPL",
            "chr1",
            21563219,
            "G",
            "A",
            "Semidominant ALPL-related disorders",
        ),
        (
            "COL4A3",
            "chr2",
            227259852,
            "GC",
            "G",
            "Autosomal semidominant COL4A3-related disorders",
        ),
        ("DEMO", "chr3", 100, "C", "T", "Semi-dominant demo disorder"),
    ] {
        let doc = one_copy(gene, chrom, pos, r, a, condition);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{gene}: {:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "ClinVar condition" && v == condition),
            "{f:?}"
        );
    }
    let doc = one_copy(
        "DEMO",
        "chr3",
        100,
        "C",
        "T",
        "Autosomal recessive demo disorder",
    );
    assert_eq!(
        text(field(&list(field(&doc, "findings"))[0], "level")),
        "carrier"
    );
}

#[path = "port_live_server_util.rs"]
mod util;

const CPSR_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:17:30Z", "trace": {"task_id": 31, "name": "CLINICAL:CPSR (DEMO-001)", "process": "CLINICAL:CPSR", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348960000, "complete": 1767349050000}}"#;
const CLINVAR_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:06:30Z", "trace": {"task_id": 9, "name": "CLINICAL:CLINVAR_SCREEN (DEMO-001)", "process": "CLINICAL:CLINVAR_SCREEN", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348360000, "complete": 1767348390000}}"#;
const FILTER_SUBMITTED: &str = r#"{"event": "process_submitted", "utcTime": "2026-01-02T10:18:00Z", "trace": {"task_id": 32, "name": "CLINICAL:CLINICAL_FILTER (DEMO-001)", "process": "CLINICAL:CLINICAL_FILTER", "tag": "DEMO-001", "status": "SUBMITTED"}}"#;
const FILTER_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:19:00Z", "trace": {"task_id": 32, "name": "CLINICAL:CLINICAL_FILTER (DEMO-001)", "process": "CLINICAL:CLINICAL_FILTER", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767349080000, "complete": 1767349140000}}"#;

/// `gate` and `findingsNow` of assets/live/person.js, on a state and the
/// results the server sends.
fn findings_now(state: &Value, results: &Value) -> Vec<(String, String, String)> {
    let steps: std::collections::HashMap<String, String> = list(field(state, "steps"))
        .iter()
        .map(|s| {
            (
                text(field(s, "step")).to_owned(),
                text(field(s, "state")).to_owned(),
            )
        })
        .collect();
    let cards: Vec<&Value> = list(field(results, "chapters"))
        .iter()
        .flat_map(|ch| list(field(ch, "sections")).iter())
        .collect();
    let shows = |c: &Value| {
        let known: Vec<&str> = list(field(c, "steps"))
            .iter()
            .filter_map(|s| steps.get(text(s)).map(String::as_str))
            .collect();
        let missing = text(field(c, "state")) == "missing";
        if known.contains(&"done") {
            !missing
        } else if known
            .iter()
            .any(|s| matches!(*s, "running" | "waiting" | "failed"))
        {
            false
        } else {
            known.is_empty() && !missing
        }
    };
    list(field(results, "findings"))
        .iter()
        .filter(|f| {
            cards
                .iter()
                .find(|c| text(field(c, "id")) == text(field(f, "card")))
                .is_some_and(|c| shows(c))
        })
        .map(|f| {
            (
                text(field(f, "id")).to_owned(),
                text(field(f, "level")).to_owned(),
                text(field(f, "card")).to_owned(),
            )
        })
        .collect()
}

const CPSR_SUBMITTED: &str = r#"{"event": "process_submitted", "utcTime": "2026-01-02T10:16:00Z", "trace": {"task_id": 31, "name": "CLINICAL:CPSR (DEMO-001)", "process": "CLINICAL:CPSR", "tag": "DEMO-001", "status": "SUBMITTED"}}"#;

/// One live server on a run with `summary` and the fixture events plus
/// `extra`: its state.json and results.json, and the server.
struct LiveRun {
    srv: og_live::server::Server,
    state: Value,
    results: Value,
    _w: util::Work,
}

impl LiveRun {
    fn new(name: &str, summary: &str, extra: &[&str]) -> Self {
        let w = util::Work::new(name);
        util::make_root(&w);
        util::write(&w.root().join(util::RUN).join("summary.json"), summary);
        let ev = util::fixture_events();
        util::store(
            &w,
            util::RUN,
            &ev.iter().map(String::as_str).collect::<Vec<_>>(),
        );
        util::store(&w, util::RUN, extra);
        let mut c = util::config(&w);
        c.results = Some(og_live::results::FNS);
        let srv = util::start(c);
        let p = srv.port();
        let state = util::get(p, &format!("/runs/{}/state.json", util::RUN)).json();
        let results = util::get(p, &format!("/runs/{}/results.json", util::RUN)).json();
        LiveRun {
            srv,
            state,
            results,
            _w: w,
        }
    }

    fn step(&self, n: &str) -> String {
        list(field(&self.state, "steps"))
            .iter()
            .find(|s| text(field(s, "step")) == n)
            .map(|s| text(field(s, "state")).to_owned())
            .unwrap_or_default()
    }

    fn finding(&self, id: &str) -> &Value {
        list(field(&self.results, "findings"))
            .iter()
            .find(|f| text(field(f, "id")) == id)
            .unwrap_or_else(|| panic!("no {id}: {:?}", ids(&self.results)))
    }

    fn page(&self, id: &str) -> u16 {
        util::get(
            self.srv.port(),
            &format!("/runs/{}/finding/{id}/", util::RUN),
        )
        .status
    }
}

// An older clinical summary still reads ok while the run's step 23 is
// submitted but not done; steps 06 and 17 are done.
const BRCA1_RERUN: &str = r#"{"databases": {}, "sections": {
  "clinical": {"state": "ok", "step": "23", "data": {"variants": 1, "acmg_sf": {
    "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
    "high_impact": [], "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43057100 C>T",
      "genotype": "het", "significance": "Pathogenic", "stars": 3, "low_confidence": false,
      "rule": "All P and LP"}]}}},
  "cpsr": {"state": "ok", "step": "17", "data": {"plp": [{"gene": "BRCA1",
    "variant": "17:43057100 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
    "low_confidence": false}]}}}}"#;

const BRCA1_ID: &str = "variant-17-43057100-c-t";

#[test]
fn a_finished_cpsr_finding_shows_while_step_23_waits_in_a_live_rerun() {
    for (extra, card) in [
        (vec![CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED], "cpsr"),
        (
            vec![CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED, FILTER_DONE],
            "clinical-filter",
        ),
    ] {
        let run = LiveRun::new(&format!("rv-steps-{card}"), BRCA1_RERUN, &extra);
        assert_eq!(
            (run.step("06"), run.step("17")),
            ("done".to_owned(), "done".to_owned())
        );
        assert_eq!(
            run.step("23") == "done",
            card == "clinical-filter",
            "step 23: {}",
            run.step("23")
        );
        let shown: Vec<_> = findings_now(&run.state, &run.results)
            .into_iter()
            .filter(|(_, lv, _)| lv == "act")
            .collect();
        assert_eq!(
            shown,
            [(BRCA1_ID.to_owned(), "act".to_owned(), card.to_owned())],
            "{card}"
        );
        let ev = evidence_pairs(run.finding(BRCA1_ID));
        assert!(ev.iter().any(|(k, _)| k == "Reporting list"), "{ev:?}");
        assert!(
            ev.iter().any(|(k, _)| k.contains("CPSR") || k == "Class"),
            "{ev:?}"
        );
    }
}

#[test]
fn a_finding_link_holds_while_the_run_finishes_step_23() {
    // The link the page gives while step 23 waits, the one it gives once
    // step 23 is done, and the per-source ids of before all open the one
    // finding in both states; a guessed id does not.
    let waiting = LiveRun::new(
        "rv-link-waiting",
        BRCA1_RERUN,
        &[CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED],
    );
    let done = LiveRun::new(
        "rv-link-done",
        BRCA1_RERUN,
        &[CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED, FILTER_DONE],
    );
    let act = |run: &LiveRun| {
        findings_now(&run.state, &run.results)
            .into_iter()
            .filter(|(_, lv, _)| lv == "act")
            .map(|(id, _, card)| (id, card))
            .collect::<Vec<_>>()
    };
    let (before, after) = (act(&waiting), act(&done));
    assert_eq!(before.len(), 1, "{before:?}");
    assert_eq!(after.len(), 1, "{after:?}");
    assert_ne!(before[0].1, after[0].1, "the presenting card changes");
    assert_eq!(before[0].0, after[0].0, "the link stays");
    for run in [&waiting, &done] {
        let f = run.finding(&before[0].0);
        let aliases: Vec<&str> = list(field(f, "aliases")).iter().map(text).collect();
        for old in ["cpsr-brca1-17-43057100-c-t", "sf-brca1-chr17-43057100-c-t"] {
            assert!(aliases.contains(&old), "{aliases:?}");
        }
        for id in [
            before[0].0.as_str(),
            "cpsr-brca1-17-43057100-c-t",
            "sf-brca1-chr17-43057100-c-t",
        ] {
            assert_eq!(run.page(id), 200, "{id}");
        }
        // Control: an id no finding has or had stays 404 for an adult.
        assert_eq!(run.page("variant-17-43057101-c-t"), 404);
        assert_eq!(run.page("cpsr-brca1-17-1-c-t"), 404);
    }
}

#[test]
fn a_held_act_never_hides_the_finished_review_of_the_same_allele() {
    // Step 06 is done and step 17 is submitted; CPSR's older result names
    // the same CHEK2 allele as the current ClinVar screen. No SF or carrier
    // result reads it.
    let summary = r#"{"databases": {}, "sections": {
      "clinvar": {"state": "ok", "step": "06", "data": {"count": 1, "hits": [
        {"chrom": "chr22", "pos": 28695869, "ref": "AG", "alt": "A", "genotype": "het",
         "gene": "CHEK2", "significance": "Pathogenic", "stars": 3, "low_confidence": false}]}},
      "cpsr": {"state": "ok", "step": "17", "data": {"plp": [{"gene": "CHEK2",
        "variant": "22:28695869 AG>A", "final": "Pathogenic", "clinvar": "Pathogenic",
        "low_confidence": false}]}}}}"#;
    let id = "variant-22-28695869-ag-a";
    let held = LiveRun::new("rv-held-act", summary, &[CLINVAR_DONE, CPSR_SUBMITTED]);
    assert_eq!(
        (held.step("06"), held.step("17")),
        ("done".to_owned(), "waiting".to_owned())
    );
    assert_eq!(
        findings_now(&held.state, &held.results),
        [(id.to_owned(), "review".to_owned(), "clinvar".to_owned())]
    );
    // The held CPSR call is not shown as a current call.
    let ev = evidence_pairs(held.finding(id));
    assert!(!ev.iter().any(|(k, _)| k.starts_with("CPSR")), "{ev:?}");
    assert_eq!(held.page("cpsr-chek2-22-28695869-ag-a"), 200);
    // Once step 17 is done, CPSR's act presents it, under the same id.
    let done = LiveRun::new(
        "rv-held-act-done",
        summary,
        &[CLINVAR_DONE, CPSR_SUBMITTED, CPSR_DONE],
    );
    assert_eq!(done.step("17"), "done");
    assert_eq!(
        findings_now(&done.state, &done.results),
        [(id.to_owned(), "act".to_owned(), "cpsr".to_owned())]
    );
    assert!(
        evidence_pairs(done.finding(id))
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{:?}",
        done.finding(id)
    );
    // Without step states (og live results), the act presents, as before.
    let doc = build_from(summary);
    assert_eq!(
        ids(&doc),
        [(id.to_owned(), "act".to_owned(), "cpsr".to_owned())]
    );
}

// A deletion and a duplication AnnotSV reads over one BRCA1 interval share
// the old AnnotSV id (it has no SV type); the SF row reads the duplication.
// Two ClinVar breakends at one locus share an old id the same way.
const SHARED_OLD_IDS: &str = r#"{"databases": {}, "sections": {
  "clinical": {"state": "ok", "step": "23", "data": {"acmg_sf": {"version": "ACMG SF v3.3",
    "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [],
    "structural": [{"gene": "BRCA1", "variant": "DUP chr17:43057100-43060000",
      "acmg_class": "5", "caller": null, "support": 2, "via": null}]}}},
  "annotsv": {"state": "ok", "step": "46", "data": {"count": 2, "rows": [
    {"type": "DEL", "sv": "chr17:43057100-43060000", "gt": "0/1", "length": "-2900",
     "acmg_class": "5", "genes": ["BRCA1"], "caller": "manta", "support": null,
     "support_callers": [], "exon_edge": "yes", "exon_edge_detail": "exon 2",
     "population_af": 0.001, "population_source": "gnomAD", "common": false,
     "annotsv_class": "5", "rule": "", "rule_detail": ""},
    {"type": "DUP", "sv": "chr17:43057100-43060000", "gt": "0/1", "length": "2900",
     "acmg_class": "5", "genes": ["BRCA1"], "caller": "manta", "support": null,
     "support_callers": [], "exon_edge": "yes", "exon_edge_detail": "exon 2",
     "population_af": 0.001, "population_source": "gnomAD", "common": false,
     "annotsv_class": "5", "rule": "", "rule_detail": ""}]}},
  "clinvar": {"state": "ok", "step": "06", "data": {"count": 2, "hits": [
    {"chrom": "chr1", "pos": 120, "ref": "A", "alt": "A]chr2:100]", "genotype": "het",
     "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false},
    {"chrom": "chr1", "pos": 120, "ref": "A", "alt": "A[chr2:100[", "genotype": "het",
     "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}]}}}}"#;

fn aliases(f: &Value) -> Vec<&str> {
    list(field(f, "aliases")).iter().map(text).collect()
}

#[test]
fn an_old_id_two_findings_shared_opens_neither() {
    let run = LiveRun::new("rv-shared-old-ids", SHARED_OLD_IDS, &[]);
    let findings = list(field(&run.results, "findings"));
    let del = run.finding("event-17-43057100-43060000-del");
    let dup = run.finding("event-17-43057100-43060000-dup");
    let ends: Vec<&Value> = findings
        .iter()
        .filter(|f| text(field(f, "id")).starts_with("variant-1-120-"))
        .collect();
    assert_eq!(ends.len(), 2, "{:?}", ids(&run.results));
    assert_ne!(field(ends[0], "id"), field(ends[1], "id"));
    for old in [
        "sv-chr17-43057100-43060000",
        "clinvar-genea-chr1-120-a-a-chr2-100",
    ] {
        for f in findings {
            assert!(!aliases(f).contains(&old), "{old} on {f:?}");
        }
        // The normal not-found answer, never another finding.
        assert_eq!(run.page(old), 404, "{old}");
    }
    // An old id only one finding had still opens it; the new ids open too.
    assert!(
        aliases(dup).contains(&"sf-brca1-dup-chr17-43057100-43060000"),
        "{dup:?}"
    );
    assert!(aliases(del).is_empty(), "{del:?}");
    for id in [
        "sf-brca1-dup-chr17-43057100-43060000",
        "event-17-43057100-43060000-del",
        "event-17-43057100-43060000-dup",
        text(field(ends[0], "id")),
        text(field(ends[1], "id")),
    ] {
        assert_eq!(run.page(id), 200, "{id}");
    }
}

#[test]
fn two_long_alleles_that_share_a_32_bit_digest_stay_two_findings() {
    // These two keys give the same 32-bit SHA-1 prefix once cut to an id.
    let alts = [
        format!("{}AGAATCAAC", "C".repeat(90)),
        format!("{}ATTACTAGT", "C".repeat(90)),
    ];
    let hit = |alt: &str| {
        format!(
            r#"{{"chrom": "chr1", "pos": 100, "ref": "A", "alt": "{alt}", "genotype": "het",
              "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}}"#
        )
    };
    let mut seen = Vec::new();
    for (a, b) in [(&alts[0], &alts[1]), (&alts[1], &alts[0])] {
        let doc = build_from(&format!(
            r#"{{"sections": {{"clinvar": {{"state": "ok", "data": {{"count": 2, "hits": [{}, {}]}}}}}}}}"#,
            hit(a),
            hit(b)
        ));
        let mut got: Vec<String> = ids(&doc).into_iter().map(|(id, _, _)| id).collect();
        assert_eq!(got.len(), 2, "{got:?}");
        assert_ne!(got[0], got[1]);
        for id in &got {
            assert!(og_live::plugins::valid_finding_id(id), "{id}");
        }
        got.sort();
        seen.push(got);
    }
    // The ids do not depend on the order of the rows.
    assert_eq!(seen[0], seen[1]);
}

#[test]
fn a_held_cpsr_match_keeps_the_supported_heterozygote_under_review() {
    // Synthetic recessive gene: one sound het call and one held array call.
    let doc = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "DEMO", "variant": "13:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false},
          {"gene": "DEMO", "variant": "13:300 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false,
           "call_evidence": "Genotyping array call"}]}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 2, "{findings:?}");
    for (title, level) in [
        ("CPSR recessive finding (DEMO)", "review"),
        ("Unconfirmed CPSR match in DEMO", "review"),
    ] {
        let finding = findings
            .iter()
            .find(|f| text(field(f, "title")) == title)
            .unwrap_or_else(|| panic!("{title}: {findings:?}"));
        assert_eq!(text(field(finding, "level")), level, "{finding:?}");
    }
    let supported = findings
        .iter()
        .find(|f| text(field(f, "title")) == "CPSR recessive finding (DEMO)")
        .unwrap();
    assert!(
        text(field(supported, "text")).contains("needs confirmation"),
        "{supported:?}"
    );

    let single = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "DEMO", "variant": "13:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false}]}}}}"#,
    );
    let findings = list(field(&single, "findings"));
    assert_eq!(findings.len(), 1, "{findings:?}");
    assert_eq!(text(field(&findings[0], "level")), "carrier");
    assert_eq!(
        text(field(&findings[0], "title")),
        "Possible carrier finding (DEMO)"
    );

    // Two sound calls still need phase review.
    let doc = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "DEMO", "variant": "13:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false},
          {"gene": "DEMO", "variant": "13:300 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false,
           "call_evidence": null}]}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert!(
        findings
            .iter()
            .all(|f| !text(field(f, "title")).starts_with("Possible carrier")),
        "{findings:?}"
    );
}

#[test]
fn a_held_call_stays_visible_beside_a_rule_or_mismatch_reason() {
    // Held synthetic calls with a review condition, an exclusion with a
    // condition mismatch, and an exclusion with no other evidence fields.
    let doc = build_from(
        r#"{"sections": {"clinical": {"state": "ok", "data": {"acmg_sf": {
          "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
          "high_impact": [], "clinvar_hits": [], "not_reported": [
            {"gene": "GENEA", "variant": "chr1:100 C>T", "genotype": "unknown",
             "source": "ClinVar", "rule_condition": "Needs case evidence",
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Needs case evidence"},
            {"gene": "GENEB", "variant": "chr2:200 G>A", "genotype": "unknown",
             "source": "ClinVar", "condition_not_acmg": true,
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Outside the counted regions"},
            {"gene": "GENEC", "variant": "chr3:300 A>G", "genotype": "unknown",
             "source": "ClinVar",
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Outside the counted transcript segment"}]}}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    for (gene, lead) in [
        ("GENEA", "Needs case evidence"),
        ("GENEB", "Outside the counted regions"),
        ("GENEC", "Outside the counted transcript segment"),
    ] {
        let f = findings
            .iter()
            .find(|f| text(field(f, "title")).starts_with(gene))
            .unwrap_or_else(|| panic!("{gene}: {findings:?}"));
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        let body = text(field(f, "text"));
        assert!(body.contains(lead), "{body}");
        assert_eq!(
            body.matches("Confirm with clinical testing").count(),
            1,
            "{body}"
        );
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "Call" && v.contains("No genotype quality")),
            "{f:?}"
        );
    }
}

#[test]
fn a_saved_mismatch_row_whose_reason_is_the_hold_says_it_once() {
    let hold = "No genotype quality or read depth. Confirm with clinical testing";
    let doc = build_from(&format!(
        r#"{{"sections": {{"clinical": {{"state": "ok", "data": {{"acmg_sf": {{
          "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
          "high_impact": [], "clinvar_hits": [], "not_reported": [
            {{"gene": "GENEA", "variant": "chr1:100 C>T", "genotype": "unknown",
             "source": "ClinVar", "condition_not_acmg": true,
             "call_evidence": "{hold}", "reason": "{hold}"}}]}}}}}}}}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    let f = findings
        .iter()
        .find(|f| text(field(f, "title")).contains("GENEA"))
        .unwrap_or_else(|| panic!("{findings:?}"));
    // The list shows the title and the text: the hold appears once in all.
    assert_eq!(text(field(f, "title")), "Unconfirmed variant in GENEA");
    let shown = format!("{} {}", text(field(f, "title")), text(field(f, "text")));
    assert_eq!(
        shown.matches("Confirm with clinical testing").count(),
        1,
        "{shown}"
    );
    assert!(evidence_pairs(f).iter().any(|(k, _)| k == "Call"), "{f:?}");
}
