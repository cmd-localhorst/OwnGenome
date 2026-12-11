//! Predicted loss-of-function calls and unresolved TTN or LMNA rule
//! conditions stay visible for review without becoming secondary findings.
//!
//! The ACMG SF tier used to count a rare VEP HIGH-impact record in every
//! gene of the list, so a PCSK9 stop-gain (PCSK9 causes familial
//! hypercholesterolemia by gain of function) read as a finding. A call with
//! neither GQ nor DP counted as a sound rare call. TTN's "truncating variants
//! only" and LMNA's "missense only with cardiac evidence" were notes, not
//! rules. These cases run the tier on a synthetic clinical VCF, read from a
//! file as the collector reads it, with the shipped `assets/acmg_sf.tsv`.

use indexmap::IndexMap;
use og_summary::collect::acmg::{ClinicalVcf, Inputs, acmg_sf};
use og_summary::collect::clinvar::{Floor, HitRecords};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;
use std::sync::atomic::{AtomicUsize, Ordering};

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

const HEADER: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Feature|CANONICAL|MANE_SELECT|MAX_AF\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

/// A sound heterozygous call.
const OK: (&str, &str) = ("GT:GQ:DP:AD", "0/1:50:30:15,15");

// GRCh38 positions: PCSK9, BRCA2, LMNA, TGFBR2 and MUTYH inside their
// genes; TTN in an A-band exon (near exon 300 of ENST00000589042, 178.60
// Mb), in the M-band exons (178.53 Mb) and in the I-band between the runs
// of exons with high PSI (178.65 Mb), where cardiodb gives every exon a low
// PSI.
const PCSK9: (&str, i128) = ("chr1", 55_051_215);
const BRCA2: (&str, i128) = ("chr13", 32_340_300);
const TTN_A: (&str, i128) = ("chr2", 178_600_000);
const TTN_M: (&str, i128) = ("chr2", 178_533_000);
const TTN_LOW: (&str, i128) = ("chr2", 178_650_000);
const LMNA: (&str, i128) = ("chr1", 156_130_000);
const TGFBR2: (&str, i128) = ("chr3", 30_650_000);
const MUTYH_A: (&str, i128) = ("chr1", 45_331_556);
const MUTYH_B: (&str, i128) = ("chr1", 45_332_803);

/// One clinical VCF record: `cons|impact|gene` on the MANE transcript with
/// `max_af` (empty: unknown frequency), and the call.
fn record(
    at: (&str, i128),
    cons: &str,
    impact: &str,
    gene: &str,
    max_af: &str,
    call: (&str, &str),
) -> String {
    format!(
        "{}\t{}\t.\tC\tT\t50\tPASS\tCSQ=T|{cons}|{impact}|{gene}|ENST1|YES|NM_1|{max_af}\t{}\t{}\n",
        at.0, at.1, call.0, call.1
    )
}

fn stop(at: (&str, i128), gene: &str) -> String {
    record(at, "stop_gained", "HIGH", gene, "0.0001", OK)
}

static N: AtomicUsize = AtomicUsize::new(0);

/// The clinical VCF of `records`, read from a file.
fn clinical(records: &[String]) -> Result<ClinicalVcf, String> {
    let dir = std::env::temp_dir().join(format!(
        "og-i411-sf-mechanism-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("S_clinical.vcf");
    std::fs::write(&p, format!("{HEADER}{}", records.concat())).unwrap();
    let c = ClinicalVcf::read(&p.display().to_string());
    std::fs::remove_dir_all(&dir).unwrap();
    c
}

/// One step 06 hit: Pathogenic, 2 stars, a sound het call.
fn hit(at: (&str, i128), gene: &str) -> Vec<String> {
    [
        at.0,
        &at.1.to_string(),
        ".",
        "C",
        "T",
        ".",
        "PASS",
        &format!(
            "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
             CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
        ),
        "GT:GQ:DP:AD",
        "0/1:50:30:15,15",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

/// The tier from step 06 `hits` and the clinical VCF (`None`: no VCF).
fn tier(hits: Vec<Vec<String>>, records: Option<&[String]>) -> Value {
    tier_with_assets(ASSETS, hits, records)
}

fn tier_with_assets(assets: &str, hits: Vec<Vec<String>>, records: Option<&[String]>) -> Value {
    let h: Result<HitRecords, String> = Ok((Floor::default(), hits));
    let c = records.map(clinical);
    let d = DeletionInputs {
        annotsv: Ok(None),
        step35: Ok(None),
    };
    acmg_sf(&Inputs {
        assets,
        hits: Some(&h),
        clinical: c.as_ref(),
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

fn s<'a>(m: &'a Row, k: &str) -> &'a str {
    match m.get(k) {
        Some(Value::Str(x)) => x,
        x => panic!("{k}: {x:?} in {m:?}"),
    }
}

fn int(v: &Value, k: &str) -> Option<i128> {
    let Value::Object(m) = v else { panic!("{v:?}") };
    match m.get(k) {
        Some(Value::Int(n)) => Some(*n),
        None => None,
        x => panic!("{k}: {x:?}"),
    }
}

fn of<'a>(v: &'a Value, list: &str, gene: &str) -> Vec<&'a Row> {
    rows(v, list)
        .into_iter()
        .filter(|m| s(m, "gene") == gene)
        .collect()
}

#[test]
fn a_pcsk9_stop_gain_is_no_secondary_finding() {
    let v = tier(Vec::new(), Some(&[stop(PCSK9, "PCSK9")]));
    assert!(of(&v, "high_impact", "PCSK9").is_empty(), "{v:?}");
    let apart = of(&v, "not_reported", "PCSK9");
    assert_eq!(apart.len(), 1, "{v:?}");
    let r = s(apart[0], "reason");
    assert!(
        r.contains("does not count in PCSK9") && r.contains("ClinVar P/LP"),
        "{r}"
    );
    assert_eq!(s(apart[0], "source"), "HIGH impact");
    assert_eq!(int(&v, "high_impact_rare"), Some(0));
    // A ClinVar P/LP variant of PCSK9 still counts: only the predicted
    // loss of function is set aside.
    let v = tier(vec![hit(PCSK9, "PCSK9")], Some(&[]));
    assert_eq!(of(&v, "clinvar_hits", "PCSK9").len(), 1, "{v:?}");
}

#[test]
fn a_brca2_stop_gain_is_one() {
    let v = tier(Vec::new(), Some(&[stop(BRCA2, "BRCA2")]));
    let rep = of(&v, "high_impact", "BRCA2");
    assert_eq!(rep.len(), 1, "{v:?}");
    assert!(!rep[0].contains_key("call_unverified"));
    assert!(!rep[0].contains_key("mechanism_note"));
    assert_eq!(int(&v, "high_impact_rare"), Some(1));
    assert_eq!(int(&v, "high_impact_unverified"), None);
}

/// ClinVar VCV000052919 is an ENIGMA VUS despite its predicted stop gain.
#[test]
fn a_brca2_terminal_stop_with_a_clinvar_vus_is_review_only() {
    let site = ("chr13", 32_398_438);
    let predicted =
        record(site, "stop_gained", "HIGH", "BRCA2", "", OK).replacen("\tC\tT\t", "\tG\tT\t", 1);
    let mut vus = hit(site, "BRCA2");
    vus[2] = "52919".into();
    vus[3] = "G".into();
    vus[7] = "GENEINFO=BRCA2:675;CLNSIG=Uncertain_significance;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=BRCA2-related_cancer_predisposition".into();
    let v = tier(vec![vus, hit(BRCA2, "BRCA2")], Some(&[predicted]));
    let positive = of(&v, "clinvar_hits", "BRCA2");
    assert_eq!(positive.len(), 1, "{v:?}");
    assert_eq!(s(positive[0], "variant"), "chr13:32340300 C>T");
    let review = of(&v, "high_impact", "BRCA2");
    assert_eq!(review.len(), 1, "{v:?}");
    assert_eq!(s(review[0], "variant"), "chr13:32398438 G>T");
    assert!(!review[0].contains_key("rule"));
    assert!(!review[0].contains_key("clinical_assessment"));
}

#[test]
fn high_impact_calls_without_gq_or_dp_need_clinical_confirmation() {
    for call in [
        ("GT", "0/1"),
        ("GT:GQ:DP:AD", "0/1:.:.:."),
        ("GT:AD", "0/1:15,15"),
    ] {
        let v = tier(
            Vec::new(),
            Some(&[record(
                BRCA2,
                "stop_gained",
                "HIGH",
                "BRCA2",
                "0.0001",
                call,
            )]),
        );
        assert!(of(&v, "high_impact", "BRCA2").is_empty(), "{call:?}: {v:?}");
        let rep = of(&v, "not_reported", "BRCA2");
        assert_eq!(rep.len(), 1, "{call:?}: {v:?}");
        assert!(s(rep[0], "reason").contains("No genotype quality or read depth"));
        assert_eq!(
            rep[0].get("call_unverified"),
            Some(&Value::Bool(true)),
            "{call:?}"
        );
        assert_eq!(rep[0].get("weak_call"), Some(&Value::Bool(false)));
        assert_eq!(int(&v, "high_impact_rare"), Some(0), "{call:?}");
        assert_eq!(int(&v, "high_impact_unverified"), Some(1), "{call:?}");
    }
}

#[test]
fn ttn_counts_a_truncating_variant_in_its_exons_with_high_psi_only() {
    // A low-PSI I-band exon: no finding, set apart with the reason.
    let v = tier(Vec::new(), Some(&[stop(TTN_LOW, "TTN")]));
    assert!(of(&v, "high_impact", "TTN").is_empty(), "{v:?}");
    let r = s(of(&v, "not_reported", "TTN")[0], "reason").to_owned();
    assert!(
        r.contains("footnote f") && r.contains("PSI") && r.contains("outside"),
        "{r}"
    );

    // The A-band and the M-band exons have high PSI: both count.
    for at in [TTN_A, TTN_M] {
        let v = tier(Vec::new(), Some(&[stop(at, "TTN")]));
        assert_eq!(of(&v, "high_impact", "TTN").len(), 1, "{at:?}: {v:?}");
        assert!(of(&v, "not_reported", "TTN").is_empty(), "{at:?}");
    }

    // Each edge of the shipped regions: the first and last base of a run
    // of exons with high PSI (splice sites included) count, the next base
    // out does not. Exon 243 (PSI 59%) lies between the first two runs.
    for (pos, counts) in [
        (178_525_986, false),
        (178_525_987, true),
        (178_622_769, true),
        (178_622_770, false),
        (178_625_270, false),
        (178_625_271, true),
    ] {
        let v = tier(Vec::new(), Some(&[stop(("chr2", pos), "TTN")]));
        let (rep, apart) = (
            of(&v, "high_impact", "TTN").len(),
            of(&v, "not_reported", "TTN").len(),
        );
        assert_eq!((rep, apart), if counts { (1, 0) } else { (0, 1) }, "{pos}");
    }

    // A ClinVar hit counts when its record in the clinical VCF truncates,
    // and is set apart when that record is a missense one.
    let missense = record(TTN_A, "missense_variant", "MODERATE", "TTN", "0.0001", OK);
    let v = tier(vec![hit(TTN_A, "TTN")], Some(&[missense]));
    assert!(of(&v, "clinvar_hits", "TTN").is_empty(), "{v:?}");
    let r = s(of(&v, "not_reported", "TTN")[0], "reason").to_owned();
    assert!(r.contains("does not truncate"), "{r}");
    let v = tier(vec![hit(TTN_A, "TTN")], Some(&[stop(TTN_A, "TTN")]));
    let rep = of(&v, "clinvar_hits", "TTN");
    assert_eq!(rep.len(), 1, "{v:?}");
    assert!(!rep[0].contains_key("rule_condition"));
    // Outside the exons with high PSI a ClinVar hit is no finding either.
    let v = tier(vec![hit(TTN_LOW, "TTN")], Some(&[stop(TTN_LOW, "TTN")]));
    assert!(of(&v, "clinvar_hits", "TTN").is_empty(), "{v:?}");
    // A hit with unknown consequence remains reviewable in either mode.
    for clinical in [None, Some(&[][..])] {
        let v = tier(vec![hit(TTN_A, "TTN")], clinical);
        assert!(of(&v, "clinvar_hits", "TTN").is_empty(), "{v:?}");
        let review = of(&v, "not_reported", "TTN");
        assert_eq!(review.len(), 1, "{v:?}");
        assert!(s(review[0], "rule_condition").contains("not known here"));
    }
}

#[test]
fn an_lmna_variant_without_cardiac_case_evidence_stays_at_review() {
    let missense = record(LMNA, "missense_variant", "MODERATE", "LMNA", "0.0001", OK);
    let v = tier(vec![hit(LMNA, "LMNA")], Some(&[missense]));
    assert!(of(&v, "clinvar_hits", "LMNA").is_empty(), "{v:?}");
    let review = of(&v, "not_reported", "LMNA");
    assert_eq!(review.len(), 1, "{v:?}");
    let condition = s(review[0], "rule_condition");
    assert!(condition.contains("footnote e") && condition.contains("cardiac"));
    // A truncating one is reported as it is.
    let v = tier(vec![hit(LMNA, "LMNA")], Some(&[stop(LMNA, "LMNA")]));
    for list in ["clinvar_hits", "high_impact"] {
        let rep = of(&v, list, "LMNA");
        assert_eq!(rep.len(), 1, "{list}: {v:?}");
        assert!(!rep[0].contains_key("rule_condition"), "{list}");
    }
}

#[test]
fn tgfbr2_counts_a_truncating_call_with_a_mark() {
    let v = tier(Vec::new(), Some(&[stop(TGFBR2, "TGFBR2")]));
    let rep = of(&v, "high_impact", "TGFBR2");
    assert_eq!(rep.len(), 1, "{v:?}");
    assert!(s(rep[0], "mechanism_note").contains("less certain cause"));
}

#[test]
fn a_vep_prediction_cannot_supply_a_second_pathogenic_allele() {
    let sound = stop(MUTYH_B, "MUTYH");
    let weak = record(
        MUTYH_B,
        "stop_gained",
        "HIGH",
        "MUTYH",
        "0.0001",
        ("GT:GQ:DP:AD", "0/1:8:30:15,15"),
    );
    let unknown = record(MUTYH_B, "frameshift_variant", "HIGH", "MUTYH", "", OK);
    for (predicted, weak, unknown) in [
        (sound, false, false),
        (weak, true, false),
        (unknown, false, true),
    ] {
        let v = tier(vec![hit(MUTYH_A, "MUTYH")], Some(&[predicted]));
        assert!(of(&v, "clinvar_hits", "MUTYH").is_empty(), "{v:?}");
        let review = of(&v, "high_impact", "MUTYH");
        assert_eq!(review.len(), 1, "{v:?}");
        assert_eq!(review[0].get("weak_call"), Some(&Value::Bool(weak)));
        assert_eq!(
            review[0].get("frequency_unknown"),
            Some(&Value::Bool(unknown))
        );
        assert!(!review[0].contains_key("clinical_assessment"));
    }
}

/// Truncating variants are a main cause of arrhythmogenic right ventricular
/// cardiomyopathy in DSG2 and DSC2, though ClinGen scores their whole-gene
/// loss 2 and 1: a stop-gain is a finding. RBM20's is counted with a mark,
/// and DES (a dominant-negative gene ClinGen has not scored) sets it apart.
#[test]
fn the_hand_rows_decide_where_the_score_says_too_little() {
    for (at, gene) in [
        (("chr18", 31_520_000), "DSG2"),
        (("chr18", 31_530_000), "DSC2"),
    ] {
        let v = tier(Vec::new(), Some(&[stop(at, gene)]));
        let rep = of(&v, "high_impact", gene);
        assert_eq!(rep.len(), 1, "{gene}: {v:?}");
        assert!(!rep[0].contains_key("mechanism_note"), "{gene}");
        assert!(of(&v, "not_reported", gene).is_empty(), "{gene}");
    }
    let v = tier(Vec::new(), Some(&[stop(("chr10", 110_700_000), "RBM20")]));
    let rep = of(&v, "high_impact", "RBM20");
    assert_eq!(rep.len(), 1, "{v:?}");
    assert!(s(rep[0], "mechanism_note").contains("less certain"));
    let v = tier(Vec::new(), Some(&[stop(("chr2", 219_420_000), "DES")]));
    assert!(of(&v, "high_impact", "DES").is_empty(), "{v:?}");
    assert_eq!(of(&v, "not_reported", "DES").len(), 1, "{v:?}");
}

#[test]
fn a_held_lmna_call_keeps_its_rule_condition_and_its_hold() {
    // A GT-only call (no GQ, no DP) is held for confirmation; the gene rule
    // still names the cardiac evidence it needs.
    let missense = record(LMNA, "missense_variant", "MODERATE", "LMNA", "0.0001", OK);
    let mut held = hit(LMNA, "LMNA");
    held[8] = "GT".to_owned();
    held[9] = "0/1".to_owned();
    let v = tier(vec![held], Some(&[missense]));
    assert!(of(&v, "clinvar_hits", "LMNA").is_empty(), "{v:?}");
    let review = of(&v, "not_reported", "LMNA");
    assert_eq!(review.len(), 1, "{v:?}");
    assert!(review[0].contains_key("call_evidence"), "{v:?}");
    assert!(s(review[0], "rule_condition").contains("cardiac"), "{v:?}");
}

fn held_hit(at: (&str, i128), gene: &str) -> Vec<String> {
    let mut held = hit(at, gene);
    held[8] = "GT".into();
    held[9] = "0/1".into();
    held
}

#[test]
fn held_ttn_outside_high_psi_regions_cannot_hide_a_supported_finding() {
    let gene = "TTN";
    let v = tier(
        vec![hit(TTN_A, gene), held_hit(TTN_LOW, gene)],
        Some(&[stop(TTN_A, gene)]),
    );
    assert_eq!(of(&v, "clinvar_hits", gene).len(), 1, "{v:?}");
    let apart = of(&v, "not_reported", gene);
    assert_eq!(apart.len(), 1, "{v:?}");
    assert!(apart[0].contains_key("call_evidence"));
    assert!(s(apart[0], "reason").contains("outside"));
}

#[test]
fn only_a_gene_rule_eligible_held_call_can_interrupt_recessive_review() {
    // Use the shipped TTN region rule in a synthetic recessive panel to
    // exercise eligibility independently of the actual dominant TTN rule.
    let dir = std::env::temp_dir().join(format!(
        "og-i411-sf-gate-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let table = std::fs::read_to_string(format!("{ASSETS}/acmg_sf.tsv")).unwrap();
    let recessive = table.replacen(
        "TTN\tHGNC:12403\tAD\tany\t",
        "TTN\tHGNC:12403\tAR\tbiallelic\t",
        1,
    );
    assert_ne!(table, recessive);
    std::fs::write(dir.join("acmg_sf.tsv"), recessive).unwrap();

    let gene = "TTN";
    let cases = [
        (TTN_LOW, false, "outside"),
        (TTN_M, false, "not known here"),
        (TTN_M, true, "No genotype quality or read depth"),
    ];
    let results = cases.map(|(site, truncating, reason)| {
        let supported = [TTN_A, ("chr2", TTN_A.1 + 100)];
        let mut records = supported.map(|at| stop(at, gene)).to_vec();
        if truncating {
            records.push(stop(site, gene));
        }
        let mut hits = supported.map(|at| hit(at, gene)).to_vec();
        hits.push(held_hit(site, gene));
        let v = tier_with_assets(dir.to_str().unwrap(), hits, Some(&records));
        (truncating, reason, v)
    });
    std::fs::remove_dir_all(&dir).unwrap();

    for (eligible, held_reason, v) in results {
        let reported = of(&v, "clinvar_hits", gene);
        let apart = of(&v, "not_reported", gene);
        assert_eq!(reported.len(), if eligible { 0 } else { 2 }, "{v:?}");
        assert_eq!(apart.len(), if eligible { 3 } else { 1 }, "{v:?}");
        let held = apart
            .iter()
            .find(|row| row.contains_key("call_evidence"))
            .unwrap();
        assert!(s(held, "reason").contains(held_reason), "{held:?}");
        if eligible {
            assert_eq!(s(apart[0], "reason"), og_summary::collect::phase::UNCLEAR);
            assert_eq!(s(apart[1], "reason"), og_summary::collect::phase::UNCLEAR);
        }
    }
}
