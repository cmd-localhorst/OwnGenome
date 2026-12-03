//! The PRS, Y-chromosome, ROH, mitochondrial and fine-grained ancestry display
//! fixes across the text report, HTML report and chart specs (i411-display-lineage).

use og_render::charts::{self, Tone};
use og_render::model::Summary;
use og_render::{html, text};

fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "not_run": [], "not_assessed": []}}"#
    ))
    .expect("summary")
}

#[test]
fn prs_shows_withheld_percentile_and_academic_skipped_scores() {
    let s = summary(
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
                {"pgs_id": "PGS000018", "condition": "Coronary artery disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS000039", "condition": "Stroke", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS000729", "condition": "Type 2 diabetes (multi-ancestry)", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS002280", "condition": "Alzheimer's disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"}
            ]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("Percentile withheld: the input lists variants only"),
            "{out}"
        );
        assert!(
            !out.contains("no ancestry reference panel was installed"),
            "{out}"
        );
        for id in ["PGS000018", "PGS000039", "PGS000729", "PGS002280"] {
            assert!(out.contains(id), "missing {id} in {out}");
        }
        assert!(out.contains("academic-only licence"), "{out}");
    }
}

#[test]
fn prs_shows_admixture_caveat_between_two_groups() {
    let s = summary(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": true,
            "ancestry": {
                "population": "EUR", "panel": "1000G+HGDP",
                "low_confidence": "True", "mixed": "True", "second_population": "AMR"
            },
            "scores": [{
                "condition": "Type 2 diabetes", "pgs_id": "PGS000014",
                "score": "0.42", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "62", "group": "EUR", "evaluated_in": ["EUR"], "effect": "1.5"
            }]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let caveat = "the genetic ancestry sits between EUR and AMR, and the percentile ranks it among EUR samples only";
    assert!(txt.contains(caveat), "{txt}");
    assert!(page.contains(caveat), "{page}");
}

#[test]
fn ystr_shows_ftdna_scale_counts_and_confidence() {
    let s = summary(
        r#""y_str": {"state": "ok", "source": "y_str/TEST_y_str.tsv", "data": {
            "high": 1, "low": 1, "no_call": 1, "not_callable": 1,
            "markers": [
                {"order": "1", "panel": "Y-12", "marker": "DYS19", "count": "15", "confidence": "high"},
                {"order": "2", "panel": "Y-12", "marker": "DYS389II", "count": "30", "confidence": "low"},
                {"order": "3", "panel": "Y-12", "marker": "DYS425", "count": "", "confidence": "no call"},
                {"order": "4", "panel": "Y-12", "marker": "DYS385a", "count": "", "confidence": "not callable"}
            ]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("Markers called: 1 high and 1 low confidence of 4; 1 no call, 1 not callable from short reads"),
            "{out}"
        );
        assert!(out.contains("DYS19"), "{out}");
        assert!(out.contains("DYS389II"), "{out}");
    }
    assert!(
        page.contains("<td>DYS19</td><td>15</td><td>high</td>"),
        "{page}"
    );
    assert!(
        page.contains("<td>DYS389II</td><td>30</td><td>low</td>"),
        "{page}"
    );
}

#[test]
fn y_tree_shows_breadth_and_conflict_columns() {
    let s = summary(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": "6376", "path_breadth": "0.783",
            "conflict": "N668-51", "conflict_support": "1", "terminal_support": "10",
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5", "Ancestral_SNPs": "."}]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("0.783"), "missing path_breadth in {out}");
        assert!(
            out.contains("6376"),
            "missing informative_callable in {out}"
        );
        assert!(out.contains("N668-51"), "missing conflict branch in {out}");
        assert!(
            out.contains("support 1"),
            "missing conflict_support in {out}"
        );
        assert!(
            out.contains("terminal support 10"),
            "missing terminal_support in {out}"
        );
    }
}

#[test]
fn roh_shows_partial_scope_over_covered_autosomes_without_claiming_upd() {
    let s = summary(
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
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("0.0249"), "{out}");
        assert!(out.contains("2 covered autosomes"), "{out}");
        assert!(
            out.contains(
                "Partial or unverified chromosome scope: no relationship band or UPD flag."
            ),
            "{out}"
        );
        assert!(
            !out.contains("one chromosome holds most of the runs"),
            "partial scope must not blame UPD: {out}"
        );
    }
}

#[test]
fn roh_upd_flag_lists_imprinted_region_without_syndromes_and_shows_note() {
    let s = summary(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 8, "total_mb": 34.0, "largest_mb": 26.0,
            "autosomal_over_5mb": [{"region": "chr15:20000000-46000000", "mb": 26.0}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 26.0, "f_roh": 0.0098, "relationship": null,
            "upd_flag": {
                "chrom": "chr15", "mb": 26.0, "share": 1.0,
                "imprinted": [{
                    "region": "15q11-q13", "maternal_upd": "-", "paternal_upd": "-", "pmid": "37532735"
                }],
                "note": "Long chromosome-focused ROH; investigate possible isodisomy. A deletion, acquired loss of heterozygosity or shared ancestry can give this pattern. Copy neutrality and parental origin are not established; check copy-number results and parents' genotypes. Heterodisomy can leave no ROH."
            },
            "scope": {
                "source": "sites",
                "autosomes": ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22"],
                "unmasked_bp": 2658001522,
                "partial": false,
                "note": "Sites on all 22 autosomes; marker presence does not establish callable breadth or copy neutrality."
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("15q11-q13"), "{out}");
        assert!(out.contains("PMID 37532735"), "{out}");
        assert!(
            !out.contains("from the mother: -"),
            "must not print placeholder dash syndromes: {out}"
        );
        assert!(
            out.contains("Long chromosome-focused ROH; investigate possible isodisomy."),
            "{out}"
        );
        assert!(
            out.contains("Sites on all 22 autosomes; marker presence does not establish callable breadth or copy neutrality."),
            "{out}"
        );
    }
}

#[test]
fn mito_shows_origin_edge_and_low_af_flags_in_text_html_and_chart() {
    let s = summary(
        r#""mito": {"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {
            "pass": 30, "heteroplasmic": 3, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [
                {"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
                {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true},
                {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}
            ],
            "annotation": {
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 1,
                "variants": [
                    {"pos": "150", "ref": "C", "alt": "T", "af": "0.25", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": true, "low_af": false},
                    {"pos": "3243", "ref": "A", "alt": "G", "af": "0.07", "clinvar_significance": "Pathogenic", "clinvar_review": "reviewed_by_expert_panel", "clinvar_condition": "MELAS", "gnomad_af_hom": "0", "gnomad_af_het": "0.0001", "polyc": false, "origin_edge": false, "low_af": true},
                    {"pos": "11778", "ref": "G", "alt": "A", "af": "0.42", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": false, "low_af": false}
                ]
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("origin edge"),
            "missing origin edge flag in {out}"
        );
        assert!(out.contains("low AF"), "missing low AF flag in {out}");
    }
    let specs = charts::build(&s).expect("charts");
    let mito = specs.iter().find(|c| c.id == "mito").expect("mito chart");
    let edge = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(150))
        .expect("m.150");
    let low = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(3243))
        .expect("m.3243");
    let clean = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(11778))
        .expect("m.11778");
    assert_eq!(edge.tone, Tone::Muted, "{edge:?}");
    assert!(edge.detail.contains("origin edge"), "{edge:?}");
    assert_eq!(low.tone, Tone::Muted, "{low:?}");
    assert!(low.detail.contains("low AF"), "{low:?}");
    assert_eq!(clean.tone, Tone::Attention, "{clean:?}");
    assert!(
        !clean.detail.contains("origin edge") && !clean.detail.contains("low AF"),
        "{clean:?}"
    );
    assert!(
        mito.svg.contains(Tone::Muted.colour()),
        "SVG must render flagged colour: {}",
        mito.svg
    );
    assert!(
        mito.svg.contains(Tone::Attention.colour()),
        "SVG must keep clean colour: {}",
        mito.svg
    );
}

#[test]
fn ancestry_fine_uses_own_method_headings_not_admixture_or_rfmix() {
    let s = summary(
        r#""ancestry_fine": {"state": "ok", "source": "ancestry_fine/TEST_ancestry_fine.tsv", "data": {
            "continent": [{"code": "WEA", "group": "West Eurasian", "fraction": 0.94, "low": 0.92, "high": 0.96}],
            "region": [{"code": "IBE", "group": "Iberian", "fraction": 0.72, "low": 0.65, "high": 0.79}],
            "painting": [{"code": "WEA", "group": "West Eurasian", "fraction": 0.95}],
            "left_out": [], "not_painted": [], "min_references": 20, "painting_png": null, "legend": []
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("Fine-Grained Ancestry"), "{out}");
        assert!(out.contains("Continental groups"), "{out}");
        assert!(out.contains("Regional groups"), "{out}");
        assert!(!out.to_lowercase().contains("admixture"), "{out}");
        assert!(!out.to_lowercase().contains("rfmix"), "{out}");
    }
}

#[test]
fn y_tree_null_breadth_and_conflict_columns_invent_nothing() {
    let s = summary(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": null, "path_breadth": null,
            "conflict": null, "conflict_support": null, "terminal_support": null,
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5", "Ancestral_SNPs": "."}]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(!out.contains("informative SNPs callable"), "{out}");
        assert!(!out.contains("terminal support"), "{out}");
        assert!(!out.contains("None"), "{out}");
    }
}
