//! Live-report card checks for i411-display-lineage: PRS withheld + academic
//! skipped, Y-tree breadth + conflict, Y-STR confidence counts, ROH scope +
//! UPD wording without syndromes, and mito origin-edge + low-AF flags.

use og_live::results;
use pycompat::json::{Dump, Value, dumps, loads};

fn card_json(sections: &str, card_id: &str) -> String {
    let raw = format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "not_run": [], "not_assessed": []}}"#
    );
    let val = loads(&raw).expect("parse summary");
    let built = results::build("TEST", &val, None).expect("build results");
    let Value::Object(root) = built else {
        panic!("expected object");
    };
    let Value::Array(chapters) = root.get("chapters").expect("chapters") else {
        panic!("expected chapters array");
    };
    for ch in chapters {
        if let Value::Object(co) = ch
            && let Some(Value::Array(cards)) = co.get("sections")
        {
            for c in cards {
                if let Value::Object(card) = c
                    && matches!(card.get("id"), Some(Value::Str(id)) if id == card_id)
                {
                    return dumps(c, &Dump::default()).expect("dump card");
                }
            }
        }
    }
    panic!("card {card_id} not found");
}

#[test]
fn live_prs_card_shows_withheld_percentile_and_academic_skipped() {
    let card = card_json(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": false,
            "scores": [{
                "condition": "Type 2 diabetes", "pgs_id": "PGS000014",
                "score": "0.42", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "", "group": "", "evaluated_in": null, "effect": "",
                "percentile_note": "percentile withheld: the input lists variants only"
            }],
            "skipped": [
                {"pgs_id": "PGS000018", "condition": "Coronary artery disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"}
            ]
        }}"#,
        "prs",
    );
    assert!(
        card.contains("Percentile withheld: the input lists variants only"),
        "{card}"
    );
    assert!(card.contains("PGS000018"), "{card}");
    assert!(card.contains("academic-only licence"), "{card}");
}

#[test]
fn live_y_chromosome_card_shows_breadth_conflict_and_ystr_confidence() {
    let card = card_json(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": "6376", "path_breadth": "0.783",
            "conflict": "N668-51", "conflict_support": "1", "terminal_support": "10",
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5"}]
        }},
        "y_str": {"state": "ok", "source": "y_str/TEST_y_str.tsv", "data": {
            "high": 1, "low": 1, "no_call": 1, "not_callable": 1,
            "markers": [
                {"order": "1", "panel": "Y-12", "marker": "DYS19", "count": "15", "confidence": "high"},
                {"order": "2", "panel": "Y-12", "marker": "DYS389II", "count": "30", "confidence": "low"},
                {"order": "3", "panel": "Y-12", "marker": "DYS425", "count": "", "confidence": "no call"},
                {"order": "4", "panel": "Y-12", "marker": "DYS385a", "count": "", "confidence": "not callable"}
            ]
        }}"#,
        "y-chromosome",
    );
    assert!(card.contains("0.783"), "missing path_breadth in {card}");
    assert!(card.contains("N668-51"), "missing conflict in {card}");
    assert!(
        card.contains("1 high and 1 low confidence"),
        "missing Y-STR confidence counts in {card}"
    );
}

#[test]
fn live_roh_and_mito_cards_show_scope_upd_and_flags() {
    let roh = card_json(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 4, "total_mb": 12.5, "largest_mb": 6.2,
            "autosomal_over_5mb": [{"region": "chr1:1000000-7200000", "mb": 6.2}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 6.2, "f_roh": 0.0249, "relationship": null, "upd_flag": null,
            "scope": {
                "source": "sites",
                "autosomes": ["chr1", "chr2"],
                "unmasked_bp": 248956422,
                "partial": true,
                "note": "Partial or unverified chromosome scope: no relationship band or UPD flag. F_ROH uses only the listed chromosomes, not callable bases."
            }
        }}"#,
        "roh",
    );
    assert!(roh.contains("2 covered autosomes"), "{roh}");
    assert!(
        !roh.contains("one chromosome holds most of the runs"),
        "{roh}"
    );

    let mito = card_json(
        r#""mito": {"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {
            "pass": 30, "heteroplasmic": 2, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [
                {"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
                {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true}
            ],
            "annotation": {
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 1,
                "variants": [
                    {"pos": "150", "ref": "C", "alt": "T", "af": "0.25", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": true, "low_af": false},
                    {"pos": "3243", "ref": "A", "alt": "G", "af": "0.07", "clinvar_significance": "Pathogenic", "clinvar_review": "reviewed_by_expert_panel", "clinvar_condition": "MELAS", "gnomad_af_hom": "0", "gnomad_af_het": "0.0001", "polyc": false, "origin_edge": false, "low_af": true}
                ]
            }
        }}"#,
        "mito",
    );
    assert!(mito.contains("origin edge"), "{mito}");
    assert!(mito.contains("low AF"), "{mito}");
}

fn mito_without_annotation(sites: &str) -> String {
    card_json(
        &format!(
            r#""mito": {{"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {{
            "pass": 30, "heteroplasmic": 3, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [{sites}]
        }}}}"#
        ),
        "mito",
    )
}

#[test]
fn live_mito_table_names_the_flagged_sites() {
    let mito = mito_without_annotation(
        r#"{"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
           {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true},
           {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(mito.contains(r#""Flags""#), "{mito}");
    assert!(
        mito.contains(r#"["m.150C>T", "25.0%", "origin edge"]"#),
        "{mito}"
    );
    assert!(
        mito.contains(r#"["m.3243A>G", "7.0%", "low AF (<10%)"]"#),
        "{mito}"
    );
    assert!(mito.contains(r#"["m.11778G>A", "42.0%", ""]"#), "{mito}");
}

#[test]
fn live_mito_table_has_no_flags_column_when_nothing_is_flagged() {
    let mito = mito_without_annotation(
        r#"{"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(!mito.contains(r#""Flags""#), "{mito}");
    assert!(mito.contains(r#"["m.11778G>A", "42.0%"]"#), "{mito}");
}
