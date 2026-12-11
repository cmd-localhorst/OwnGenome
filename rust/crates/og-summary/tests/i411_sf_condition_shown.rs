//! A secondary finding keeps the condition ClinVar names for its variant.
//!
//! The ACMG tier, the carrier list and the ClinVar section map a step 06
//! hit to a gene through GENEINFO, which names the gene, not the disease.
//! So a RET variant that ClinVar asserts only for Hirschsprung disease
//! filled the MEN2 slot of the card like a MEN2 variant, and nothing in
//! summary.json said which disease the variant was reported for. These
//! cases run the collectors on synthetic hits with the shipped `assets/`.

use indexmap::IndexMap;
use og_summary::collect::acmg::{Inputs, acmg_sf};
use og_summary::collect::carrier::Carrier;
use og_summary::collect::clinvar::{ClinVar, Floor, HitRecords, HitsVcf};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

/// ClinVar's condition of a RET variant asserted for Hirschsprung disease
/// only, as step 06 copies it.
const HIRSCHSPRUNG: &str = ";CLNDN=Hirschsprung_disease,_susceptibility_to,_1\
                            ;CLNDISDB=MONDO:MONDO:0018309,MedGen:C1851851,OMIM:142623";
/// A MEN2 variant: one of its conditions is the ACMG disease.
const MEN2: &str = ";CLNDN=Multiple_endocrine_neoplasia,_type_2|not_provided\
                    ;CLNDISDB=MONDO:MONDO:0012000,MedGen:C0025269,OMIM:171400|MedGen:CN517202";

/// One step 06 hit: chr10 (RET's chromosome) unless `chrom` says, `gene`
/// in GENEINFO, Pathogenic with 2 stars, a confident heterozygous call,
/// and `info` added to INFO.
fn hit(chrom: &str, pos: i128, gene: &str, info: &str) -> Vec<String> {
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts{info}"
    );
    [
        chrom,
        &pos.to_string(),
        ".",
        "C",
        "T",
        ".",
        "PASS",
        &info,
        "GT:GQ:DP",
        "0/1:60:35",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

fn no_deletions() -> DeletionInputs {
    DeletionInputs {
        annotsv: Ok(None),
        step35: Ok(None),
    }
}

/// The ACMG tier over `hits`, with no clinical VCF.
fn tier(assets: &str, hits: Vec<Vec<String>>) -> Value {
    let h: Result<HitRecords, String> = Ok((Floor::default(), hits));
    let d = no_deletions();
    acmg_sf(&Inputs {
        assets,
        hits: Some(&h),
        clinical: None,
        deletions: &d,
    })
    .unwrap()
}

type Row = IndexMap<String, Value>;

fn rows<'a>(v: &'a Value, k: &str) -> Vec<&'a Row> {
    let Value::Object(m) = v else { panic!("{v:?}") };
    let Some(Value::Array(a)) = m.get(k) else {
        panic!("{k}: {v:?}")
    };
    a.iter()
        .map(|x| match x {
            Value::Object(o) => o,
            _ => panic!("{x:?}"),
        })
        .collect()
}

/// The ClinVar row of the variant at `pos`, including rows set aside.
fn sf_row(v: &Value, pos: i128) -> &Row {
    let at = format!(":{pos} ");
    let found: Vec<&Row> = rows(v, "clinvar_hits")
        .into_iter()
        .chain(rows(v, "not_reported"))
        .filter(|m| matches!(m.get("variant"), Some(Value::Str(s)) if s.contains(&at)))
        .collect();
    assert_eq!(found.len(), 1, "one row at {pos}: {v:?}");
    found[0]
}

fn s<'a>(m: &'a Row, k: &str) -> &'a str {
    match m.get(k) {
        Some(Value::Str(x)) => x,
        x => panic!("{k}: {x:?} in {m:?}"),
    }
}

fn mark(m: &Row) -> Option<&Value> {
    m.get("condition_not_acmg")
}

#[test]
fn a_ret_hirschsprung_variant_is_set_aside_with_the_mark() {
    let v = tier(ASSETS, vec![hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG)]);
    let m = sf_row(&v, 43_100_000);
    assert_eq!(s(m, "gene"), "RET");
    assert_eq!(
        s(m, "clinvar_condition"),
        "Hirschsprung disease, susceptibility to, 1"
    );
    assert_eq!(
        m.get("clinvar_condition_ids"),
        Some(&Value::Array(vec![
            Value::Str("MONDO:MONDO:0018309".into()),
            Value::Str("MedGen:C1851851".into()),
            Value::Str("OMIM:142623".into()),
        ]))
    );
    assert!(
        s(m, "acmg_phenotype").contains("multiple endocrine neoplasia type 2"),
        "{m:?}"
    );
    assert_eq!(mark(m), Some(&Value::Bool(true)), "{m:?}");
    assert!(rows(&v, "clinvar_hits").is_empty(), "{v:?}");
    assert!(s(m, "reason").contains("Hirschsprung"), "{m:?}");
}

#[test]
fn congenital_myopathy_alone_does_not_count_as_malignant_hyperthermia() {
    let v = tier(
        ASSETS,
        vec![hit(
            "chr19",
            38_519_366,
            "RYR1",
            ";CLNDN=Congenital_myopathy",
        )],
    );
    assert!(rows(&v, "clinvar_hits").is_empty(), "{v:?}");
    let m = sf_row(&v, 38_519_366);
    assert_eq!(mark(m), Some(&Value::Bool(true)), "{m:?}");
    assert!(s(m, "reason").contains("Congenital myopathy"), "{m:?}");
}

/// An RYR1 public allele with a synthetic genotype. The VCV classification
/// combines submissions, and neither the variant ID nor the stars resolves
/// which condition supports the aggregate class.
fn ryr1_hit(pos: i128, id: &str, reference: &str, alt: &str, conditions: &str) -> Vec<String> {
    let mut record = hit("chr19", pos, "RYR1", "");
    record[2] = id.into();
    record[3] = reference.into();
    record[4] = alt.into();
    record[7] = format!(
        "GENEINFO=RYR1:6261;CLNSIG=Likely_pathogenic;CLNREVSTAT=reviewed_by_expert_panel{conditions}"
    );
    record[8] = "GT:GQ:DP:AD".into();
    record[9] = "0/1:60:35:17,18".into();
    record
}

#[test]
fn aggregate_ryr1_myopathy_class_is_not_a_malignant_hyperthermia_finding() {
    // VCV0002710027. RCV004738750 (RYR1-related myopathy) is LP and
    // RCV004011356 (malignant hyperthermia susceptibility) is VUS.
    let pos = 38_519_366;
    let record = ryr1_hit(
        pos,
        "2710027",
        "G",
        "T",
        ";CLNDN=Malignant_hyperthermia,_susceptibility_to,_1|RYR1-related_myopathy|RYR1-related_disorder\
         ;CLNDISDB=OMIM:145600|.|.",
    );
    let v = tier(ASSETS, vec![record.clone()]);
    assert!(rows(&v, "clinvar_hits").is_empty(), "{v:?}");
    let m = sf_row(&v, pos);
    assert_eq!(mark(m), Some(&Value::Bool(false)));
    let reason = s(m, "rule_condition");
    assert!(reason.contains("RYR1-related myopathy"), "{reason}");
    assert!(reason.contains("for malignant hyperthermia"), "{reason}");
    assert_eq!(s(m, "reason"), reason);
    assert!(!m.contains_key("clinical_assessment"), "{m:?}");

    let hits = HitsVcf {
        path: "hits.vcf".into(),
        rel: "clinvar/S_clinvar_hits.vcf".into(),
        read: Ok((Floor::default(), vec![record])),
    };
    let none = |_: &str| -> Option<(String, String)> { None };
    let clinvar = ClinVar::read(&hits, "", &none, "S").unwrap().to_json();
    let original = rows(&clinvar, "hits");
    assert_eq!(original.len(), 1, "{clinvar:?}");
    assert_eq!(s(original[0], "significance"), s(m, "significance"));
    assert!(s(original[0], "clinvar_condition").contains("RYR1-related myopathy"));
    assert!(!original[0].contains_key("rule_condition"));
}

#[test]
fn verified_ryr1_malignant_hyperthermia_with_aliases_is_still_reported() {
    // VCV000133129, confirmed LP for malignant hyperthermia by the
    // ClinGen MHS VCEP, with a synthetic genotype and extra synonym.
    let pos = 38_433_867;
    let v = tier(
        ASSETS,
        vec![ryr1_hit(
            pos,
            "133129",
            "T",
            "G",
            ";CLNDN=Malignant_hyperthermia,_susceptibility_to,_1|MHS1|RYR1-related_disorder\
             ;CLNDISDB=OMIM:145600,MONDO:MONDO:0007783|MONDO:MONDO:0007783|.",
        )],
    );
    assert_eq!(rows(&v, "clinvar_hits").len(), 1, "{v:?}");
    assert!(!sf_row(&v, pos).contains_key("rule_condition"));
}

#[test]
fn ryr1_without_a_specific_condition_needs_review() {
    let pos = 38_433_868;
    for status in [
        "reviewed_by_expert_panel",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        "criteria_provided,_single_submitter",
    ] {
        let record = |conditions| {
            let mut hit = ryr1_hit(pos, ".", "C", "T", conditions);
            hit[7] = hit[7].replace("reviewed_by_expert_panel", status);
            hit
        };
        for conditions in ["", ";CLNDN=RYR1-related_disorder|not_provided"] {
            let v = tier(ASSETS, vec![record(conditions)]);
            assert!(rows(&v, "clinvar_hits").is_empty(), "{status}: {v:?}");
            assert!(
                s(sf_row(&v, pos), "rule_condition").contains("lacks a specific condition"),
                "{status}: {v:?}"
            );
        }
        let v = tier(
            ASSETS,
            vec![record(
                ";CLNDN=RYR1-related_disorder;CLNDISDB=MONDO:MONDO:0007783",
            )],
        );
        assert_eq!(rows(&v, "clinvar_hits"), [sf_row(&v, pos)], "{status}");
    }
}

#[test]
fn ret_with_a_listed_men2_condition_remains_eligible() {
    let pos = 43_114_500;
    let v = tier(
        ASSETS,
        vec![hit(
            "chr10",
            pos,
            "RET",
            ";CLNDN=Multiple_endocrine_neoplasia,_type_2|Hirschsprung_disease_1\
             ;CLNDISDB=OMIM:171400|OMIM:142623",
        )],
    );
    assert_eq!(rows(&v, "clinvar_hits").len(), 1, "{v:?}");
    assert!(!sf_row(&v, pos).contains_key("rule_condition"));
}

#[test]
fn brca_expert_class_with_recessive_fanconi_label_remains_reportable() {
    // Synthetic GTs and loci with condition labels from VCV17661 and VCV9325.
    let mut brca1 = hit(
        "chr17",
        43_100_100,
        "BRCA1",
        ";CLNDN=Hereditary_breast_ovarian_cancer_syndrome|Fanconi_anemia_complementation_group_S",
    );
    let mut brca2 = hit(
        "chr13",
        32_340_300,
        "BRCA2",
        ";CLNDN=Hereditary_breast_ovarian_cancer_syndrome|Fanconi_anemia_complementation_group_D1|Medulloblastoma",
    );
    for record in [&mut brca1, &mut brca2] {
        record[7].push_str(";CLNREVSTAT=reviewed_by_expert_panel");
    }
    let v = tier(ASSETS, vec![brca1, brca2]);
    assert_eq!(rows(&v, "clinvar_hits").len(), 2, "{v:?}");
}

#[test]
fn a_ret_men2_variant_has_no_mark() {
    let v = tier(ASSETS, vec![hit("chr10", 43_114_500, "RET", MEN2)]);
    let m = sf_row(&v, 43_114_500);
    assert_eq!(rows(&v, "clinvar_hits"), [m]);
    assert!(rows(&v, "not_reported").is_empty());
    // "not provided" is left out of the name.
    assert_eq!(
        s(m, "clinvar_condition"),
        "Multiple endocrine neoplasia, type 2"
    );
    assert_eq!(mark(m), Some(&Value::Bool(false)), "{m:?}");
}

#[test]
fn the_two_ret_variants_side_by_side() {
    let v = tier(
        ASSETS,
        vec![
            hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG),
            hit("chr10", 43_114_500, "RET", MEN2),
        ],
    );
    let hirschsprung = sf_row(&v, 43_100_000);
    let men2 = sf_row(&v, 43_114_500);
    assert_eq!(rows(&v, "clinvar_hits"), [men2]);
    assert_eq!(rows(&v, "not_reported"), [hirschsprung]);
    assert_eq!(mark(hirschsprung), Some(&Value::Bool(true)));
    assert_eq!(mark(men2), Some(&Value::Bool(false)));
}

#[test]
fn a_name_without_ids_matches_by_its_words() {
    // A hand-built ClinVar file can carry CLNDN alone.
    let v = tier(
        ASSETS,
        vec![hit("chr10", 43_114_500, "RET", ";CLNDN=MEN2A")],
    );
    assert_eq!(mark(sf_row(&v, 43_114_500)), Some(&Value::Bool(false)));
    let v = tier(
        ASSETS,
        vec![hit(
            "chr10",
            43_100_000,
            "RET",
            ";CLNDN=Hirschsprung_disease_1",
        )],
    );
    assert_eq!(mark(sf_row(&v, 43_100_000)), Some(&Value::Bool(true)));
}

#[test]
fn placeholders_and_panel_names_never_mark() {
    for info in [
        ";CLNDN=not_provided;CLNDISDB=MedGen:CN517202",
        ";CLNDN=Hereditary_cancer-predisposing_syndrome;CLNDISDB=MedGen:C0027672",
        ";CLNDN=not_specified|Inborn_genetic_diseases",
    ] {
        let v = tier(ASSETS, vec![hit("chr10", 43_114_500, "RET", info)]);
        let m = sf_row(&v, 43_114_500);
        assert_eq!(mark(m), Some(&Value::Bool(false)), "{info}: {m:?}");
    }
    // Only placeholders: the condition is there, with no name.
    let v = tier(
        ASSETS,
        vec![hit("chr10", 43_114_500, "RET", ";CLNDN=not_provided")],
    );
    assert_eq!(
        sf_row(&v, 43_114_500).get("clinvar_condition"),
        Some(&Value::Null)
    );
}

#[test]
fn a_hit_without_the_condition_gets_no_new_field() {
    // A hits VCF from before step 06 kept CLNDN: the row is as it was.
    let v = tier(ASSETS, vec![hit("chr10", 43_114_500, "RET", "")]);
    let m = sf_row(&v, 43_114_500);
    for k in [
        "clinvar_condition",
        "clinvar_condition_ids",
        "acmg_phenotype",
        "condition_not_acmg",
    ] {
        assert!(!m.contains_key(k), "{k} in {m:?}");
    }
}

#[test]
fn a_list_without_phenotype_columns_keeps_the_condition_unjudged() {
    // An acmg_sf.tsv of its own, without the two columns: the condition is
    // shown, and no mark claims a match or a mismatch.
    let shipped = std::fs::read_to_string(format!("{ASSETS}/acmg_sf.tsv")).unwrap();
    let mut cut = String::new();
    let mut drop: Option<usize> = None;
    for l in shipped.lines() {
        if l.starts_with('#') {
            continue;
        }
        let cells: Vec<&str> = l.split('\t').collect();
        let n = *drop.get_or_insert_with(|| {
            cells
                .iter()
                .position(|c| *c == "phenotype")
                .unwrap_or(cells.len())
        });
        cut.push_str(&cells[..n.min(cells.len())].join("\t"));
        cut.push('\n');
    }
    let dir = std::env::temp_dir().join(format!("og-sf-condition-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("acmg_sf.tsv"), cut).unwrap();
    let v = tier(
        &dir.display().to_string(),
        vec![hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG)],
    );
    std::fs::remove_dir_all(&dir).unwrap();
    let m = sf_row(&v, 43_100_000);
    assert_eq!(
        s(m, "clinvar_condition"),
        "Hirschsprung disease, susceptibility to, 1"
    );
    assert!(!m.contains_key("acmg_phenotype"), "{m:?}");
    assert!(!m.contains_key("condition_not_acmg"), "{m:?}");
}

#[test]
fn every_acmg_gene_has_a_phenotype_and_keys() {
    let shipped = std::fs::read_to_string(format!("{ASSETS}/acmg_sf.tsv")).unwrap();
    let mut lines = shipped.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let at = |k: &str| head.iter().position(|c| *c == k).unwrap();
    let (p, k) = (at("phenotype"), at("phenotype_keys"));
    let mut n = 0;
    for l in lines {
        let c: Vec<&str> = l.split('\t').collect();
        n += 1;
        assert!(!matches!(c[p], "" | "."), "{}: no phenotype", c[0]);
        assert!(
            c[k].split(';').any(|x| x.trim().starts_with("OMIM:")),
            "{}: no MIM disorder number in {}",
            c[0],
            c[k]
        );
    }
    assert_eq!(n, 84);
}

#[test]
fn a_carrier_row_keeps_clinvar_condition() {
    let h: Result<HitRecords, String> = Ok((
        Floor::default(),
        vec![
            hit(
                "chr7",
                117_559_590,
                "CFTR",
                ";CLNDN=Cystic_fibrosis|not_provided;CLNDISDB=MONDO:MONDO:0009061,OMIM:219700|MedGen:CN517202",
            ),
            hit("chr7", 117_559_600, "CFTR", ""),
        ],
    ));
    let c = Carrier::read(ASSETS, &h, &no_deletions())
        .unwrap()
        .to_json();
    let carriers = rows(&c, "uncertain");
    let at = |pos: &str| {
        *carriers
            .iter()
            .find(|m| s(m, "variant").contains(pos))
            .unwrap_or_else(|| panic!("{pos}: {c:?}"))
    };
    let with = at(":117559590 ");
    assert_eq!(s(with, "clinvar_condition"), "Cystic fibrosis");
    assert_eq!(
        with.get("clinvar_condition_ids"),
        Some(&Value::Array(vec![
            Value::Str("MONDO:MONDO:0009061".into()),
            Value::Str("OMIM:219700".into()),
        ]))
    );
    // The list's own condition for the gene stays.
    assert!(with.contains_key("condition"));
    let without = at(":117559600 ");
    assert!(!without.contains_key("clinvar_condition"), "{without:?}");
}

#[test]
fn carrier_and_acmg_rows_agree_about_the_clinvar_condition() {
    let hits = vec![
        hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG),
        hit("chr10", 43_114_500, "RET", MEN2),
        hit("chr7", 117_559_590, "CFTR", ";CLNDN=Cystic_fibrosis"),
    ];
    let sf = tier(ASSETS, hits.clone());
    let c = Carrier::read(ASSETS, &Ok((Floor::default(), hits)), &no_deletions())
        .unwrap()
        .to_json();
    let carriers = rows(&c, "uncertain");
    for (pos, other) in [(43_100_000, true), (43_114_500, false)] {
        let sf = sf_row(&sf, pos);
        let carrier = carriers
            .iter()
            .find(|m| s(m, "variant") == s(sf, "variant"))
            .unwrap();
        assert_eq!(s(carrier, "clinvar_condition"), s(sf, "clinvar_condition"));
        assert_eq!(mark(carrier), mark(sf));
        assert_eq!(mark(carrier), Some(&Value::Bool(other)));
    }
    let cftr = carriers.iter().find(|m| s(m, "gene") == "CFTR").unwrap();
    assert_eq!(s(cftr, "clinvar_condition"), "Cystic fibrosis");
    assert!(mark(cftr).is_none(), "{cftr:?}");
}

#[test]
fn the_clinvar_section_hit_keeps_clinvar_condition() {
    let hits = HitsVcf {
        path: "hits.vcf".into(),
        rel: "clinvar/S_clinvar_hits.vcf".into(),
        read: Ok((
            Floor::default(),
            vec![
                hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG),
                hit("chr10", 43_114_500, "RET", ""),
            ],
        )),
    };
    let none = |_: &str| -> Option<(String, String)> { None };
    let cv = ClinVar::read(&hits, "", &none, "S").unwrap().to_json();
    let all = rows(&cv, "hits");
    let at = |pos: i128| {
        *all.iter()
            .find(|m| m.get("pos") == Some(&Value::Int(pos)))
            .unwrap_or_else(|| panic!("{pos}: {cv:?}"))
    };
    assert_eq!(
        s(at(43_100_000), "clinvar_condition"),
        "Hirschsprung disease, susceptibility to, 1"
    );
    assert!(!at(43_114_500).contains_key("clinvar_condition"));
    // The ACMG judgement is the card's, not the ClinVar table's.
    assert!(!at(43_100_000).contains_key("condition_not_acmg"));
}

/// The mark of the one reported ClinVar row of a hit of `gene` on `chrom`.
fn mark_of(chrom: &str, gene: &str, info: &str) -> Option<Value> {
    let v = tier(ASSETS, vec![hit(chrom, 1_000_000, gene, info)]);
    let m = sf_row(&v, 1_000_000);
    assert_eq!(s(m, "gene"), gene);
    mark(m).cloned()
}

#[test]
fn a_name_that_only_names_the_own_gene_never_marks() {
    let f = Some(Value::Bool(false));
    let t = Some(Value::Bool(true));
    assert_eq!(mark_of("chrX", "GLA", ";CLNDN=GLA-related_disorder"), f);
    assert_eq!(mark_of("chr19", "RYR1", ";CLNDN=RYR1-related_disorder"), f);
    assert_eq!(
        mark_of(
            "chr13",
            "BRCA2",
            ";CLNDN=BRCA2-related_cancer_predisposition"
        ),
        f
    );
    // Another gene's such name is another disease.
    assert_eq!(mark_of("chr10", "RET", ";CLNDN=GLA-related_disorder"), t);
    assert_eq!(
        mark_of("chr2", "MSH6", ";CLNDN=FBXO11-related_disorders"),
        t
    );
    // Beside a real other disease it does not hide that disease.
    assert_eq!(
        mark_of(
            "chr10",
            "RET",
            ";CLNDN=RET-related_disorder|Hirschsprung_disease_1"
        ),
        t
    );
}

#[test]
fn common_spellings_of_the_acmg_disease_never_mark() {
    let f = Some(Value::Bool(false));
    // Lynch syndrome (MMR genes), familial adenomatous polyposis (APC),
    // hereditary breast and ovarian cancer (BRCA1/2, PALB2), Li-Fraumeni
    // syndrome (TP53) and long QT syndrome (KCNQ1, KCNH2, SCN5A).
    for (chrom, gene, info) in [
        ("chr3", "MLH1", ";CLNDN=Lynch-like_syndrome"),
        ("chr2", "MSH6", ";CLNDN=Endometrial_carcinoma"),
        ("chr7", "PMS2", ";CLNDN=Carcinoma_of_colon"),
        ("chr5", "APC", ";CLNDN=Familial_multiple_polyposis_syndrome"),
        ("chr5", "APC", ";CLNDN=Colorectal_cancer"),
        ("chr17", "BRCA1", ";CLNDN=Malignant_tumor_of_breast"),
        ("chr13", "BRCA2", ";CLNDN=Ovarian_neoplasm"),
        ("chr16", "PALB2", ";CLNDN=Breast_carcinoma"),
        ("chr17", "BRCA1", ";CLNDN=Breast_neoplasm"),
        (
            "chr13",
            "BRCA2",
            ";CLNDN=Infiltrating_duct_carcinoma_of_breast",
        ),
        (
            "chr2",
            "COL3A1",
            ";CLNDN=Familial_thoracic_aortic_aneurysm_and_aortic_dissection",
        ),
        ("chr2", "COL3A1", ";CLNDN=Familial_aortopathy"),
        (
            "chr17",
            "TP53",
            ";CLNDN=Adrenocortical_carcinoma,_hereditary",
        ),
        ("chr11", "KCNQ1", ";CLNDN=Cardiac_arrhythmia"),
        ("chr7", "KCNH2", ";CLNDN=Cardiac_arrhythmia|not_provided"),
    ] {
        assert_eq!(mark_of(chrom, gene, info), f, "{gene} {info}");
    }
    // The RET pair is unchanged.
    assert_eq!(
        mark_of("chr10", "RET", HIRSCHSPRUNG),
        Some(Value::Bool(true))
    );
    assert_eq!(mark_of("chr10", "RET", MEN2), f);
}

#[test]
fn ids_without_a_name_are_kept_and_never_mark() {
    // CLNDISDB alone, as in a hand-built file: no name is made up, the ids
    // stay, and a condition with no name does not set the mark.
    let v = tier(
        ASSETS,
        vec![hit("chr10", 43_100_000, "RET", ";CLNDISDB=OMIM:142623")],
    );
    let m = sf_row(&v, 43_100_000);
    assert_eq!(m.get("clinvar_condition"), Some(&Value::Null), "{m:?}");
    assert_eq!(
        m.get("clinvar_condition_ids"),
        Some(&Value::Array(vec![Value::Str("OMIM:142623".into())]))
    );
    assert!(m.contains_key("acmg_phenotype"), "{m:?}");
    assert_eq!(mark(m), Some(&Value::Bool(false)), "{m:?}");
}

#[test]
fn a_nameless_men2_id_prevents_a_false_ret_disease_veto() {
    let v = tier(
        ASSETS,
        vec![
            hit("chr10", 43_100_000, "RET", HIRSCHSPRUNG),
            hit(
                "chr10",
                43_114_500,
                "RET",
                ";CLNDN=Hirschsprung_disease_1|.;CLNDISDB=OMIM:142623|OMIM:171400",
            ),
        ],
    );
    let reported = rows(&v, "clinvar_hits");
    let held = rows(&v, "not_reported");
    assert_eq!(reported, [sf_row(&v, 43_114_500)]);
    assert_eq!(mark(reported[0]), Some(&Value::Bool(false)));
    assert_eq!(held, [sf_row(&v, 43_100_000)]);
    assert_eq!(mark(held[0]), Some(&Value::Bool(true)));
}

#[test]
fn cardiomyopathy_matches_the_listed_subtype_and_table_footnotes() {
    let mut wrong = Vec::new();
    for (gene, info, different) in [
        ("MYH7", ";CLNDN=Dilated_cardiomyopathy_1S", false),
        (
            "MYH7",
            ";CLNDN=Unknown_disease_name;CLNDISDB=OMIM:613426",
            false,
        ),
        ("TNNT2", ";CLNDN=Hypertrophic_cardiomyopathy_2", false),
        (
            "TNNT2",
            ";CLNDN=Unknown_disease_name;CLNDISDB=OMIM:115195",
            false,
        ),
        (
            "PRKAG2",
            ";CLNDN=Unknown_disease_name;CLNDISDB=OMIM:261740",
            false,
        ),
        (
            "PRKAG2",
            ";CLNDN=Unknown_disease_name;CLNDISDB=OMIM:194200",
            false,
        ),
        (
            "PRKAG2",
            ";CLNDN=Lethal_congenital_glycogen_storage_disease_of_heart",
            false,
        ),
        (
            "PRKAG2",
            ";CLNDN=Glycogen_storage_disease_of_heart,_lethal_congenital;CLNDISDB=OMIM:261740",
            false,
        ),
        ("LMNA", ";CLNDN=Atrial_fibrillation", false),
        (
            "PKP2",
            ";CLNDN=Left-dominant_arrhythmogenic_cardiomyopathy",
            true,
        ),
        (
            "PKP2",
            ";CLNDN=Arrhythmogenic_left_ventricular_cardiomyopathy",
            true,
        ),
        (
            "PKP2",
            ";CLNDN=Arrhythmogenic_cardiomyopathy|Dilated_cardiomyopathy",
            true,
        ),
        ("TTN", ";CLNDN=Cardiomyopathy,_dilated,_1G", false),
        ("TTN", ";CLNDN=Hypertrophic_cardiomyopathy", true),
        ("TTN", ";CLNDN=Cardiomyopathy", false),
        ("TTN", ";CLNDN=Familial_cardiomyopathy", false),
        ("TTN", ";CLNDN=Primary_familial_cardiomyopathy", false),
        (
            "TTN",
            ";CLNDN=Early-onset_myopathy_with_fatal_cardiomyopathy",
            true,
        ),
        ("TNNI3", ";CLNDN=Restrictive_cardiomyopathy", true),
        ("FLNC", ";CLNDN=Restrictive_cardiomyopathy", true),
        (
            "TTN",
            ";CLNDN=Cardiomyopathy|Hypertrophic_cardiomyopathy",
            true,
        ),
        ("TTN", ";CLNDN=Limb-girdle_muscular_dystrophy", true),
        (
            "MYBPC3",
            ";CLNDN=Cardiomyopathy,_familial_hypertrophic,_4",
            false,
        ),
        ("MYBPC3", ";CLNDN=Dilated_cardiomyopathy", true),
        (
            "MYBPC3",
            ";CLNDN=Left_ventricular_noncompaction_cardiomyopathy",
            true,
        ),
        (
            "PKP2",
            ";CLNDN=Arrhythmogenic_right_ventricular_dysplasia",
            false,
        ),
        ("PKP2", ";CLNDN=Arrhythmogenic_cardiomyopathy", false),
        ("PKP2", ";CLNDN=Dilated_cardiomyopathy", true),
        ("DSP", ";CLNDN=Dilated_cardiomyopathy", false),
        ("MYH7", ";CLNDN=Dilated_cardiomyopathy", false),
        ("FLNC", ";CLNDN=Hypertrophic_cardiomyopathy", false),
        ("TNNT2", ";CLNDN=Hypertrophic_cardiomyopathy", false),
        ("PLN", ";CLNDN=Hypertrophic_cardiomyopathy", false),
        (
            "PLN",
            ";CLNDN=Arrhythmogenic_right_ventricular_cardiomyopathy",
            false,
        ),
        (
            "LMNA",
            ";CLNDN=Arrhythmogenic_right_ventricular_cardiomyopathy",
            false,
        ),
        ("LMNA", ";CLNDN=Emery-Dreifuss_muscular_dystrophy", true),
        ("SCN5A", ";CLNDN=Dilated_cardiomyopathy_1E", false),
        (
            "SCN5A",
            ";CLNDN=Condition_of_uncertain_name;CLNDISDB=OMIM:601154",
            false,
        ),
        ("SCN5A", ";CLNDN=Hypertrophic_cardiomyopathy", true),
        ("PRKAG2", ";CLNDN=PRKAG2-related_cardiomyopathy", false),
        ("PRKAG2", ";CLNDN=PRKAG2_syndrome", false),
        (
            "PRKAG2",
            ";CLNDN=Condition_of_uncertain_name;CLNDISDB=MedGen:C6063050",
            false,
        ),
        ("PRKAG2", ";CLNDN=Dilated_cardiomyopathy", true),
        (
            "TTN",
            ";CLNDN=Hypertrophic_cardiomyopathy|Dilated_cardiomyopathy",
            false,
        ),
        (
            "TTN",
            ";CLNDN=Condition_of_uncertain_name;CLNDISDB=OMIM:604145",
            false,
        ),
    ] {
        let (chrom, pos) = if gene == "TTN" {
            // A synthetic site inside the high-PSI regions in the shipped rules.
            ("chr2", 178_600_001)
        } else {
            ("chr1", 1_000_000)
        };
        let card = tier(ASSETS, vec![hit(chrom, pos, gene, info)]);
        let observed = mark(sf_row(&card, pos)).cloned();
        println!("CONDITION\t{gene}\t{info}\t{observed:?}");
        if observed != Some(Value::Bool(different)) {
            wrong.push(format!(
                "{gene} {info}: expected {different}, got {observed:?}"
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn table_one_cardiomyopathy_rows_match_the_primary_name_and_id_independently() {
    type ListedConditions<'a> = (&'a str, &'a [(&'a str, &'a str)]);
    let groups: &[ListedConditions<'_>] = &[
        (
            "Arrhythmogenic_right_ventricular_cardiomyopathy",
            &[
                ("PKP2", "609040"),
                ("DSP", "607450"),
                ("DSC2", "610476"),
                ("TMEM43", "604400"),
                ("DSG2", "610193"),
            ],
        ),
        (
            "Dilated_cardiomyopathy",
            &[
                ("TNNT2", "601494"),
                ("LMNA", "115200"),
                ("FLNC", "617047"),
                ("TTN", "604145"),
                ("BAG3", "613881"),
                ("DES", "604765"),
                ("RBM20", "613172"),
                ("TNNC1", "611879"),
                ("PLN", "609909"),
            ],
        ),
        (
            "Hypertrophic_cardiomyopathy",
            &[
                ("MYH7", "192600"),
                ("MYBPC3", "115197"),
                ("TNNI3", "613690"),
                ("TPM1", "115196"),
                ("MYL3", "608751"),
                ("ACTC1", "612098"),
                ("PRKAG2", "600858"),
                ("MYL2", "608758"),
            ],
        ),
    ];
    let mut wrong = Vec::new();
    for &(disease, genes) in groups {
        for &(gene, id) in genes {
            let (chrom, pos) = if gene == "TTN" {
                ("chr2", 178_600_001)
            } else {
                ("chr1", 1_000_000)
            };
            for info in [
                format!(";CLNDN={disease}"),
                format!(";CLNDN=Unknown_disease_name;CLNDISDB=OMIM:{id}"),
            ] {
                let card = tier(ASSETS, vec![hit(chrom, pos, gene, &info)]);
                let observed = mark(sf_row(&card, pos));
                println!("CONDITION\t{gene}\t{info}\t{observed:?}");
                if observed != Some(&Value::Bool(false)) {
                    wrong.push(format!(
                        "{gene} {info}: expected a matching condition, got {observed:?}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn ryr1_competing_condition_holds_across_review_levels() {
    for (status, has_control) in [
        ("criteria_provided,_single_submitter", true),
        ("criteria_provided,_multiple_submitters,_no_conflicts", true),
        ("reviewed_by_expert_panel", false),
    ] {
        let pos = 38_400_000;
        let record = |conditions| {
            let mut hit = ryr1_hit(pos, ".", "C", "T", conditions);
            hit[7] = hit[7].replace("reviewed_by_expert_panel", status);
            hit
        };
        let mixed = tier(
            ASSETS,
            vec![record(concat!(
                ";CLNDN=Malignant_hyperthermia,_susceptibility_to,_1|Congenital_myopathy",
                ";CLNDISDB=OMIM:145600|OMIM:117000"
            ))],
        );
        assert!(
            rows(&mixed, "clinvar_hits").is_empty(),
            "{status}: {mixed:?}"
        );
        let held = sf_row(&mixed, pos);
        assert!(
            s(held, "rule_condition").contains("Congenital myopathy"),
            "{held:?}"
        );
        if has_control {
            let only_mhs = tier(
                ASSETS,
                vec![record(
                    ";CLNDN=Malignant_hyperthermia,_susceptibility_to,_1;CLNDISDB=OMIM:145600",
                )],
            );
            assert_eq!(
                rows(&only_mhs, "clinvar_hits").len(),
                1,
                "{status}: {only_mhs:?}"
            );
            let same_id = tier(
                ASSETS,
                vec![record(concat!(
                    ";CLNDN=Malignant_hyperthermia,_susceptibility_to,_1|Alternative_condition_label",
                    ";CLNDISDB=OMIM:145600|OMIM:145600"
                ))],
            );
            assert_eq!(
                rows(&same_id, "clinvar_hits").len(),
                1,
                "{status}: {same_id:?}"
            );
        }
    }
}
