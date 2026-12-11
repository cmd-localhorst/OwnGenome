//! A recessive secondary finding needs two different copies of the gene.
//!
//! The ACMG SF tier used to add up the alt copies of a gene's records. So
//! two MUTYH variants that read-backed phase puts on one copy (cis), a
//! combined allele counted with its own parts, or a record with no alt copy
//! called could complete the two hits MUTYH needs. These cases run the tier
//! on synthetic hits with the shipped `assets/acmg_sf.tsv`.

use indexmap::IndexMap;
use og_summary::collect::acmg::{ClinicalVcf, HighRecord, Inputs, acmg_sf};
use og_summary::collect::clinvar::{Floor, HitRecords};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

// Two public MUTYH pathogenic sites (GRCh38).
const A: (i128, &str, &str) = (45_331_556, "C", "T");
const B: (i128, &str, &str) = (45_332_803, "T", "C");

/// One step 06 hit in `gene`, Pathogenic with 2 stars, GT and PS as given,
/// and `info` added to INFO.
fn hit(
    site: (i128, &str, &str),
    gene: &str,
    gt: &str,
    ps: Option<&str>,
    info: &str,
) -> Vec<String> {
    let ad = match gt {
        "1/1" => "0,30",
        "0/0" => "30,0",
        _ => "15,15",
    };
    let (fmt, sample) = match ps {
        Some(p) => ("GT:GQ:DP:AD:PS", format!("{gt}:50:30:{ad}:{p}")),
        None => ("GT:GQ:DP:AD", format!("{gt}:50:30:{ad}")),
    };
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts{info}"
    );
    [
        "chr1",
        &site.0.to_string(),
        ".",
        site.1,
        site.2,
        ".",
        "PASS",
        &info,
        fmt,
        &sample,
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

fn tier(
    hits: Vec<Vec<String>>,
    high: IndexMap<(String, i128, String, String), HighRecord>,
) -> Value {
    let h: Result<HitRecords, String> = Ok((Floor::default(), hits));
    let c: Result<ClinicalVcf, String> = Ok(ClinicalVcf {
        records: high.len(),
        high: Ok(high),
        held: Default::default(),
    });
    let d = no_deletions();
    acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&h),
        clinical: Some(&c),
        deletions: &d,
    })
    .unwrap()
}

fn rows<'a>(v: &'a Value, k: &str) -> Vec<&'a IndexMap<String, Value>> {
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

fn s<'a>(m: &'a IndexMap<String, Value>, k: &str) -> &'a str {
    match m.get(k) {
        Some(Value::Str(x)) => x,
        x => panic!("{k}: {x:?} in {m:?}"),
    }
}

type Row<'a> = &'a IndexMap<String, Value>;

/// The MUTYH rows of the reported ClinVar hits and of `not_reported`.
fn mutyh(v: &Value) -> (Vec<Row<'_>>, Vec<Row<'_>>) {
    let rep = rows(v, "clinvar_hits")
        .into_iter()
        .filter(|m| s(m, "gene") == "MUTYH")
        .collect();
    let apart = rows(v, "not_reported")
        .into_iter()
        .filter(|m| s(m, "gene") == "MUTYH")
        .collect();
    (rep, apart)
}

fn none() -> IndexMap<(String, i128, String, String), HighRecord> {
    IndexMap::new()
}

#[test]
fn two_variants_phased_on_one_copy_do_not_establish_two_affected_copies() {
    let v = tier(
        vec![
            hit(A, "MUTYH", "0|1", Some("7"), ""),
            hit(B, "MUTYH", "0|1", Some("7"), ""),
        ],
        none(),
    );
    let (rep, apart) = mutyh(&v);
    assert!(apart.is_empty());
    assert_eq!(rep.len(), 2);
    for m in rep {
        assert_eq!(
            s(m, "interpretation"),
            "two variants found, phase not determined; confirm with clinical testing"
        );
    }
}

#[test]
fn two_variants_phased_on_different_copies_are_biallelic() {
    let v = tier(
        vec![
            hit(A, "MUTYH", "0|1", Some("7"), ""),
            hit(B, "MUTYH", "1|0", Some("7"), ""),
        ],
        none(),
    );
    let (rep, apart) = mutyh(&v);
    assert!(apart.is_empty(), "{apart:?}");
    assert_eq!(rep.len(), 2);
    for m in rep {
        assert!(s(m, "interpretation").starts_with("two variants found"));
    }
}

#[test]
fn unphased_or_unlinked_pairs_are_reported_as_possibly_biallelic() {
    for (ga, pa, gb, pb) in [
        ("0/1", None, "0/1", None),
        // Two phase sets link nothing.
        ("0|1", Some("7"), "0|1", Some("8")),
        // A "|" GT with no phase set is not phased.
        ("0|1", None, "0|1", None),
    ] {
        let v = tier(
            vec![hit(A, "MUTYH", ga, pa, ""), hit(B, "MUTYH", gb, pb, "")],
            none(),
        );
        let (rep, apart) = mutyh(&v);
        assert!(apart.is_empty(), "{ga} {gb}: {apart:?}");
        assert_eq!(rep.len(), 2, "{ga} {gb}");
        for m in rep {
            assert_eq!(
                s(m, "interpretation"),
                "two variants found, phase not determined; confirm with clinical testing",
                "{ga} {gb}"
            );
            assert!(
                s(m, "interpretation").starts_with("two variants found"),
                "{ga} {gb}"
            );
        }
    }
}

#[test]
fn the_two_alt_alleles_of_one_split_call_are_biallelic() {
    let v = tier(
        vec![
            hit((A.0, "C", "T"), "MUTYH", "1/.", None, ""),
            hit((A.0, "C", "G"), "MUTYH", "./1", None, ""),
        ],
        none(),
    );
    let (rep, apart) = mutyh(&v);
    assert!(rep.is_empty());
    assert_eq!(apart.len(), 2);
    for m in apart {
        assert_eq!(
            s(m, "interpretation"),
            "result unclear; confirm with clinical testing"
        );
    }
}

#[test]
fn direct_calls_without_a_run_inventory_cannot_establish_two_alleles() {
    let v = tier(vec![hit(A, "MUTYH", "1/1", None, "")], none());
    let (rep, apart) = mutyh(&v);
    assert!(rep.is_empty());
    assert_eq!(
        s(apart[0], "interpretation"),
        "result unclear; confirm with clinical testing"
    );
    let v = tier(vec![hit(A, "MUTYH", "0/1", None, "")], none());
    let (rep, apart) = mutyh(&v);
    assert!(rep.is_empty());
    assert!(s(apart[0], "genotype") == "het");
}

#[test]
fn one_apparent_heterozygote_without_allele_depth_has_no_pair() {
    let mut unsupported = hit(A, "MUTYH", "0/1", None, "");
    unsupported[8] = "GT:GQ:DP".into();
    unsupported[9] = "0/1:50:30".into();
    let summary = tier(vec![unsupported], none());
    let (reported, review) = mutyh(&summary);
    assert!(reported.is_empty());
    assert_eq!(review.len(), 1);
    assert_eq!(s(review[0], "genotype"), "unknown");
    assert_eq!(
        s(review[0], "interpretation"),
        "result unclear; confirm with clinical testing"
    );
}

#[test]
fn a_record_with_no_alt_copy_called_completes_no_pair() {
    for gt in ["./.", "0/0"] {
        let v = tier(
            vec![
                hit(A, "MUTYH", "0/1", None, ""),
                hit(B, "MUTYH", gt, None, ""),
            ],
            none(),
        );
        let (rep, apart) = mutyh(&v);
        assert!(rep.is_empty(), "GT {gt}: {rep:?}");
        assert_eq!(apart.len(), 2);
        let none_row = apart
            .iter()
            .find(|m| s(m, "variant").contains("45332803"))
            .unwrap();
        assert!(s(none_row, "genotype") == "unknown", "{gt}");
    }
}

// Step 06 joins chr1:101 G>A and chr1:105 T>TGGG into
// chr1:101 GCCAT>ACCATGGG.
const PART1: (i128, &str, &str) = (101, "G", "A");
const PART2: (i128, &str, &str) = (105, "T", "TGGG");
const WHOLE: (i128, &str, &str) = (101, "GCCAT", "ACCATGGG");
const JOINED: &str = ";PGP_JOINED_FROM=chr1:101:G:A|chr1:105:T:TGGG";
const PART_OF: &str = ";PGP_PART_OF=chr1:101:GCCAT:ACCATGGG";

#[test]
fn a_combined_allele_and_its_part_are_never_a_pair() {
    // Either side of the Step 06 provenance link is enough. Old files
    // can contain one tag without the other, and contig prefixes can differ.
    for (part, joined) in [
        ("", JOINED),
        (";PGP_PART_OF=1:101:GCCAT:ACCATGGG", ""),
        (PART_OF, JOINED),
    ] {
        let v = tier(
            vec![
                hit(PART1, "MUTYH", "0/1", None, part),
                hit(WHOLE, "MUTYH", "0/1", None, joined),
            ],
            none(),
        );
        let (reported, review) = mutyh(&v);
        assert!(reported.is_empty(), "{v:?}");
        assert_eq!(review.len(), 2, "{v:?}");
    }
}

#[test]
fn imported_phase_does_not_settle_the_components_of_a_combined_allele() {
    let v = tier(
        vec![
            hit(PART1, "MUTYH", "0|1", Some("90"), PART_OF),
            hit(WHOLE, "MUTYH", "0|1", Some("90"), JOINED),
            hit(PART2, "MUTYH", "0|1", Some("90"), PART_OF),
        ],
        none(),
    );
    let (reported, review) = mutyh(&v);
    assert_eq!(reported.len(), 2, "{v:?}");
    assert!(
        reported
            .iter()
            .all(|m| s(m, "interpretation").starts_with("two variants found"))
    );
    assert_eq!(review.len(), 1, "{v:?}");
    assert_eq!(s(review[0], "variant"), "chr1:101 GCCAT>ACCATGGG");
}

#[test]
fn two_composites_that_reuse_a_component_cannot_pair() {
    // The same-start record shares the component at 101. The later
    // record shares the component at 105.
    for (other, joined) in [
        (
            (101, "GCCA", "ACCG"),
            ";PGP_JOINED_FROM=chr1:101:G:A|chr1:104:A:G",
        ),
        (
            (104, "AT", "GTGGG"),
            ";PGP_JOINED_FROM=chr1:104:A:G|chr1:105:T:TGGG",
        ),
    ] {
        let v = tier(
            vec![
                hit(WHOLE, "MUTYH", "0/1", None, JOINED),
                hit(other, "MUTYH", "0/1", None, joined),
            ],
            none(),
        );
        let (reported, review) = mutyh(&v);
        assert!(reported.is_empty(), "{v:?}");
        assert_eq!(review.len(), 2, "{v:?}");
        assert!(
            review
                .iter()
                .all(|m| !m.contains_key("clinical_assessment")),
            "{v:?}"
        );
    }
}

#[test]
fn independent_parts_of_an_unphased_join_can_be_a_pair() {
    // The individually classified parts could be on opposite copies. The
    // hypothesized composite cannot serve as a separate pathogenic allele.
    let v = tier(
        vec![
            hit(PART1, "MUTYH", "0/1", None, PART_OF),
            hit(WHOLE, "MUTYH", "0/1", None, JOINED),
            hit(PART2, "MUTYH", "0/1", None, PART_OF),
        ],
        none(),
    );
    let (reported, review) = mutyh(&v);
    assert_eq!(reported.len(), 2, "{v:?}");
    for m in reported {
        assert!(s(m, "interpretation").starts_with("two variants found"));
        let Value::Object(assessment) = &m["clinical_assessment"] else {
            panic!("{m:?}")
        };
        assert_eq!(
            assessment["witness"],
            Value::Array(vec![
                Value::Str("chr1:101 G>A".into()),
                Value::Str("chr1:105 T>TGGG".into()),
            ])
        );
    }
    assert_eq!(review.len(), 1, "{v:?}");
    assert_eq!(s(review[0], "variant"), "chr1:101 GCCAT>ACCATGGG");
    assert!(
        s(review[0], "combined_allele")
            .ends_with("unphased, so the parts may sit on different haplotypes")
    );
}

#[test]
fn a_prediction_and_its_combined_clinvar_allele_cannot_supply_two_hits() {
    let mut genes = IndexMap::new();
    genes.insert("MUTYH".to_owned(), "frameshift_variant".to_owned());
    let mut high = IndexMap::new();
    high.insert(
        (
            "chr1".to_owned(),
            PART1.0,
            PART1.1.to_owned(),
            PART1.2.to_owned(),
        ),
        HighRecord {
            genotype: "0/1".into(),
            ps: None,
            genes,
            transcript: "MANE",
            frequency: "rare",
            weak: false,
            why: Vec::new(),
            gq: Some(50),
            dp: Some(30),
            ad: Some("15,15".into()),
        },
    );
    let v = tier(vec![hit(WHOLE, "MUTYH", "0/1", None, JOINED)], high);
    let (reported, _) = mutyh(&v);
    assert!(reported.is_empty(), "{v:?}");
    let review = rows(&v, "high_impact");
    assert_eq!(review.len(), 1, "{v:?}");
    assert!(!review[0].contains_key("clinical_assessment"));
}

#[test]
fn only_an_independent_held_alternate_can_demote_a_supported_joined_pair() {
    let joined = hit(WHOLE, "MUTYH", "0/1", None, JOINED);
    let other = hit((201, "T", "C"), "MUTYH", "0/1", None, "");
    let expected_variants = ["chr1:101 GCCAT>ACCATGGG", "chr1:201 T>C"];
    for (site, shares_sequence) in [(PART1, true), ((301, "A", "G"), false)] {
        let mut held = hit(site, "MUTYH", "0/1", None, ";PGP_OWNGENOME_ARRAY");
        held[0] = "1".into();
        let v = tier(vec![joined.clone(), other.clone(), held], none());
        let (reported, review) = mutyh(&v);
        let held = review
            .iter()
            .find(|m| m.contains_key("call_evidence"))
            .expect("the held call remains visible for review");
        assert!(s(held, "reason").contains("Genotyping array call"));
        assert_eq!(reported.len(), usize::from(shares_sequence), "{v:?}");
        if let Some(whole) = reported.first() {
            assert_eq!(s(whole, "variant"), expected_variants[0]);
            let Value::Object(assessment) = &whole["clinical_assessment"] else {
                panic!("{whole:?}");
            };
            assert_eq!(s(assessment, "outcome"), "unphased");
            assert_eq!(
                assessment["witness"],
                Value::Array(expected_variants.map(|key| Value::Str(key.into())).to_vec())
            );
        } else {
            assert!(
                review
                    .iter()
                    .any(|row| s(row, "variant") == expected_variants[0]
                        && s(row, "reason") == og_summary::collect::phase::UNCLEAR)
            );
        }
    }
}

#[test]
fn a_phased_combined_allele_can_pair_with_an_independent_variant() {
    let v = tier(
        vec![
            hit(PART1, "MUTYH", "0|1", Some("90"), PART_OF),
            hit(WHOLE, "MUTYH", "0|1", Some("90"), JOINED),
            hit(A, "MUTYH", "0/1", None, ""),
        ],
        none(),
    );
    let (reported, _) = mutyh(&v);
    let whole = reported
        .iter()
        .find(|m| s(m, "variant") == "chr1:101 GCCAT>ACCATGGG")
        .unwrap();
    let Value::Object(assessment) = &whole["clinical_assessment"] else {
        panic!("{whole:?}")
    };
    assert_eq!(
        assessment["witness"],
        Value::Array(vec![
            Value::Str("chr1:101 GCCAT>ACCATGGG".into()),
            Value::Str("chr1:45331556 C>T".into()),
        ])
    );
    // Several annotations can describe the same phase-review event, but
    // every reported witness has to include the independent allele.
    assert!(reported.iter().all(|m| {
        let Value::Object(assessment) = &m["clinical_assessment"] else {
            return false;
        };
        let Value::Array(witness) = &assessment["witness"] else {
            return false;
        };
        witness.contains(&Value::Str("chr1:45331556 C>T".into()))
    }));
}

#[test]
fn the_carrier_list_does_not_pair_a_combined_allele_with_its_part() {
    use og_summary::collect::carrier::Carrier;
    let hits: Result<HitRecords, String> = Ok((
        Floor::default(),
        vec![
            hit(PART1, "MUTYH", "0|1", Some("90"), PART_OF),
            hit(WHOLE, "MUTYH", "0|1", Some("90"), JOINED),
        ],
    ));
    let v = Carrier::read(ASSETS, &hits, &no_deletions())
        .unwrap()
        .to_json();
    assert!(rows(&v, "hom_or_hemizygous").is_empty(), "{v:?}");
    let carriers = rows(&v, "carriers");
    assert_eq!(carriers.len(), 2, "{v:?}");
    assert!(
        carriers
            .iter()
            .all(|m| { s(m, "genotype") == "het" && !m.contains_key("clinical_assessment") }),
        "{v:?}"
    );
    let Value::Object(card) = &v else {
        panic!("{v:?}")
    };
    assert!(!card.contains_key("uncertain"), "{v:?}");
}

#[test]
fn a_hemizygous_rule_gene_also_counts_copies_not_records() {
    // ABCD1 (rule hemizygous): two heterozygous variants of a woman in cis
    // are one copy.
    let v = tier(
        vec![
            hit(A, "ABCD1", "0|1", Some("3"), ""),
            hit(B, "ABCD1", "0|1", Some("3"), ""),
        ],
        none(),
    );
    let rows = rows(&v, "clinvar_hits");
    assert_eq!(rows.len(), 2);
    assert!(
        rows.iter()
            .all(|m| s(m, "interpretation").starts_with("two variants found"))
    );
}

#[test]
fn a_high_impact_partial_call_keeps_the_variant_without_a_second_copy() {
    let high = IndexMap::from([(
        ("chr19".to_owned(), 112_000, "C".to_owned(), "T".to_owned()),
        HighRecord {
            genotype: "1/.".into(),
            ps: None,
            genes: IndexMap::from([("LDLR".to_owned(), "stop_gained".to_owned())]),
            transcript: "MANE",
            frequency: "rare",
            weak: false,
            why: Vec::new(),
            gq: Some(60),
            dp: Some(30),
            ad: Some("15,15".into()),
        },
    )]);
    let result = tier(Vec::new(), high);
    let calls = rows(&result, "high_impact");
    assert_eq!(calls.len(), 1, "{result:?}");
    assert_eq!(calls[0].get("partial_genotype"), Some(&Value::Bool(true)));
    assert_eq!(
        s(calls[0], "genotype"),
        "one copy, other copy not called ref (1/.)"
    );
    let Value::Object(fields) = &result else {
        panic!("{result:?}")
    };
    assert_eq!(fields.get("high_impact_partial"), Some(&Value::Int(1)));
    assert_eq!(fields.get("high_impact_rare"), Some(&Value::Int(0)));
}
