//! The 1.0 carrier rule, exercised through both report collectors on synthetic calls.
use indexmap::IndexMap;
use og_summary::collect::{
    acmg::{Inputs, acmg_sf},
    carrier::Carrier,
    clinvar::{Floor, HitRecords},
    two_hits::{DeletionInputs, SvRow},
};
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
const TWO: &str = "two pathogenic alleles";
const PHASE: &str = "two variants found, phase not determined; confirm with clinical testing";
const UNCLEAR: &str = "result unclear; confirm with clinical testing";
const UNCERTAIN: &str = PHASE;

type Row = Vec<String>;
type Site = (&'static str, i128, &'static str, &'static str);
const A: Site = ("chr1", 45_331_560, "A", "T");
const B: Site = ("chr1", 45_331_561, "G", "A");
const C: Site = ("chr1", 45_334_000, "G", "A");
const INSIDE: Site = ("chr1", 45_336_000, "A", "T");
const OUTSIDE: Site = ("chr1", 45_334_999, "A", "T");
const INSIDE_PART: Site = ("chr1", 45_335_001, "G", "A");
const EDGE_WHOLE: Site = ("chr1", 45_334_999, "ACG", "TCA");
const WHOLE: Site = ("chr1", 45_331_560, "AG", "TA");
const ABCD1: Site = ("chrX", 153_730_010, "A", "T");
const SHOX: Site = ("chrX", 600_000, "A", "T");
const HYPOMORPH: Site = ("chr3", 15_645_186, "G", "C");
const JOINED: &str = ";PGP_JOINED_FROM=chr1:45331560:A:T|chr1:45331561:G:A";
const DEL: &str = "chr1:45335000-45337000";

fn row(site: Site, gene: &str, format: &str, sample: &str, joined: &str) -> Row {
    let (chrom, pos, rf, alt) = site;
    [chrom, &pos.to_string(), ".", rf, alt, ".", "PASS",
     &format!("GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts{joined}"),
     format, sample].iter().map(|s| (*s).to_owned()).collect()
}

fn call(site: Site, gene: &str, gt: &str, ps: &str, extra: &str) -> Row {
    let ad = match gt {
        "1/1" | "1|1" | "1" => "0,100",
        "0/0" => "100,0",
        _ => "50,50",
    };
    row(
        site,
        gene,
        "GT:GQ:DP:AD:PS",
        &format!("{gt}:50:100:{ad}:{ps}"),
        extra,
    )
}

fn m(site: Site, gt: &str, ps: &str) -> Row {
    call(site, "MUTYH", gt, ps, "")
}

fn whole(gt: &str, ps: &str) -> Row {
    call(WHOLE, "MUTYH", gt, ps, JOINED)
}

fn deletion(sv: &str, gt: &str, ps: &str, gene: &str) -> SvRow {
    SvRow {
        sv: sv.into(),
        sv_type: Some("DEL".into()),
        gt: Some(gt.into()),
        ps: (ps != ".").then(|| ps.into()),
        acmg_class: Some("5".into()),
        genes: vec![gene.into()],
        filter_passed: Some(true),
        disrupted_genes: vec![gene.into()],
        caller: Some("manta".into()),
        support: None,
        common: false,
        clinical_common: None,
        independent_depth: None,
    }
}

struct Probe {
    name: &'static str,
    gene: &'static str,
    hits: Vec<Row>,
    deletions: Vec<SvRow>,
    expected: &'static str,
}

fn probes() -> Vec<Probe> {
    let mut results = Vec::new();
    let mut add = |name, gene, hits, deletions, expected| {
        results.push(Probe {
            name,
            gene,
            hits,
            deletions,
            expected,
        })
    };
    let del = || deletion(DEL, "1|0", "9", "MUTYH");
    for gt in ["./.", ".|.", ".", "0/.", "./0", "0/0", "0|0", "0"] {
        add(
            gt,
            "MUTYH",
            vec![m(INSIDE, "1/1", ".")],
            vec![deletion(DEL, gt, ".", "MUTYH")],
            TWO,
        );
    }
    let mut missing_gt = deletion(DEL, ".", ".", "MUTYH");
    missing_gt.gt = None;
    add(
        "deletion_without_gt",
        "MUTYH",
        vec![m(INSIDE, "1/1", ".")],
        vec![missing_gt],
        TWO,
    );
    for gt in ["0/1", "1/0", "0|1"] {
        add(
            match gt {
                "0/1" => "called_delete_0_slash_1",
                "1/0" => "called_delete_1_slash_0",
                _ => "called_delete_0_pipe_1",
            },
            "MUTYH",
            vec![m(INSIDE, "1/1", ".")],
            vec![deletion(DEL, gt, ".", "MUTYH")],
            TWO,
        );
    }
    for gt in ["./1", "1/.", "1/1", "1|1"] {
        add(
            match gt {
                "./1" => "partial_delete_dot_slash_1",
                "1/." => "partial_delete_1_slash_dot",
                "1/1" => "zero_copy_1_slash_1",
                _ => "zero_copy_1_pipe_1",
            },
            "MUTYH",
            vec![m(INSIDE, "1/1", ".")],
            vec![deletion(DEL, gt, ".", "MUTYH")],
            UNCLEAR,
        );
    }
    add(
        "unphased_called_del_and_outside_het",
        "MUTYH",
        vec![m(OUTSIDE, "0/1", ".")],
        vec![deletion(DEL, "0/1", ".", "MUTYH")],
        PHASE,
    );
    let trans = || vec![m(A, "0|1", "9"), m(C, "1|0", "9")];
    let mut combined = vec![
        whole("0|1", "9"),
        m(C, "1|0", "9"),
        m(A, "0/1", "."),
        m(B, "0/1", "."),
    ];
    add(
        "combined_trans_with_parts_control",
        "MUTYH",
        combined.clone(),
        vec![],
        TWO,
    );
    add(
        "confident_ref_duplicate",
        "MUTYH",
        vec![m(A, "1/1", "."), m(A, "0/0", ".")],
        vec![],
        UNCLEAR,
    );
    combined.push(whole("0/1", "."));
    add(
        "combined_trans_with_parts_and_unphased_duplicate",
        "MUTYH",
        combined.clone(),
        vec![],
        TWO,
    );
    add(
        "low_vaf_despite_high_gq_dp",
        "MUTYH",
        vec![
            m(A, "0|1", "9"),
            row(C, "MUTYH", "GT:GQ:DP:AD:PS", "1|0:50:100:96,4:9", ""),
        ],
        vec![],
        UNCERTAIN,
    );
    combined.pop();
    combined.extend([whole("0|1", "7"), whole("1|0", "7")]);
    add(
        "combined_trans_with_parts_and_unrelated_conflict",
        "MUTYH",
        combined,
        vec![],
        TWO,
    );
    add(
        "phased_gt_without_call_metrics",
        "MUTYH",
        vec![m(A, "0|1", "9"), row(C, "MUTYH", "GT:PS", "1|0:9", "")],
        vec![],
        UNCERTAIN,
    );
    let weak = || row(C, "MUTYH", "GT:GQ:DP:AD:PS", "1|0:5:4:2,2:9", "");
    add(
        "explicit_weak_trans_control",
        "MUTYH",
        vec![m(A, "0|1", "9"), weak()],
        vec![],
        UNCERTAIN,
    );
    let cycle = |last| {
        vec![
            m(A, "0|1", "10"),
            m(B, "1|0", "10"),
            m(B, "0|1", "11"),
            m(C, "1|0", "11"),
            m(A, "0|1", "12"),
            m(C, last, "12"),
        ]
    };
    add(
        "three_alleles_impossible_trans_cycle",
        "MUTYH",
        cycle("1|0"),
        vec![],
        UNCLEAR,
    );
    add(
        "three_alleles_consistent_cycle_control",
        "MUTYH",
        cycle("0|1"),
        vec![],
        TWO,
    );
    add(
        "three_alleles_cis_chain_control",
        "MUTYH",
        vec![
            m(A, "0|1", "10"),
            m(B, "0|1", "10"),
            m(B, "1|0", "11"),
            m(C, "1|0", "11"),
        ],
        vec![],
        PHASE,
    );
    add(
        "same_phase_id_on_different_contigs_control",
        "MUTYH",
        vec![m(A, "0|1", "9"), m(("chr2", C.1, C.2, C.3), "1|0", "9")],
        vec![],
        PHASE,
    );
    add(
        "heterozygous_snv_on_deleted_haplotype",
        "MUTYH",
        vec![m(INSIDE, "1|0", "9")],
        vec![del()],
        UNCLEAR,
    );
    add(
        "diploid_het_inside_confirmed_cn1_control",
        "MUTYH",
        vec![m(INSIDE, "0|1", "9")],
        vec![del()],
        UNCLEAR,
    );
    add(
        "haploid_snv_with_independent_cn1",
        "MUTYH",
        vec![m(INSIDE, "1", ".")],
        vec![del()],
        TWO,
    );
    add(
        "autosomal_haploid_without_copy_number",
        "MUTYH",
        vec![m(A, "1", ".")],
        vec![],
        UNCERTAIN,
    );
    add(
        "two_overlapping_trans_deletions_leave_zero_copies",
        "MUTYH",
        vec![m(INSIDE, "1/1", ".")],
        vec![
            del(),
            deletion("chr1:45335700-45337500", "0|1", "9", "MUTYH"),
        ],
        UNCLEAR,
    );
    let split = |key: Site| {
        vec![
            m(key, "1/.", "."),
            m((key.0, key.1, key.2, "C"), "./1", "."),
        ]
    };
    add(
        "split_two_alt_genotype_inside_confirmed_cn1",
        "MUTYH",
        split(INSIDE),
        vec![del()],
        UNCLEAR,
    );
    add(
        "complementary_split_genotype_at_cn2_control",
        "MUTYH",
        split(A),
        vec![],
        TWO,
    );
    add(
        "shox_par_haploid_without_copy_loss",
        "SHOX",
        vec![call(SHOX, "SHOX", "1", ".", "")],
        vec![],
        UNCERTAIN,
    );
    add(
        "shox_par_diploid_het_control",
        "SHOX",
        vec![call(SHOX, "SHOX", "0/1", ".", "")],
        vec![],
        "",
    );
    add(
        "abcd1_non_par_haploid_control",
        "ABCD1",
        vec![call(ABCD1, "ABCD1", "1", ".", "")],
        vec![],
        UNCERTAIN,
    );
    add(
        "abcd1_non_par_weak_haploid",
        "ABCD1",
        vec![row(ABCD1, "ABCD1", "GT:GQ:DP:AD", "1:4:4:0,4", "")],
        vec![],
        UNCERTAIN,
    );
    add(
        "btd_hypomorph_hom_with_unphased_copy_loss",
        "BTD",
        vec![call(HYPOMORPH, "BTD", "1/1", ".", "")],
        vec![deletion("chr3:15643000-15647000", "0/1", ".", "BTD")],
        UNCLEAR,
    );
    add(
        "partial_deletion_does_not_establish_diploid_homozygosity",
        "MUTYH",
        vec![m(INSIDE, "1/1", ".")],
        vec![deletion(DEL, "1/.", ".", "MUTYH")],
        UNCLEAR,
    );

    add("round0_x1_valid_trans", "MUTYH", trans(), vec![], TWO);
    add(
        "round0_fu3_weak_hom_with_confident_outside_part",
        "MUTYH",
        vec![
            row(
                ("chr1", 45_336_999, "ACG", "TCA"),
                "MUTYH",
                "GT:GQ:DP:AD",
                "1/1:5:4:0,4",
                ";PGP_JOINED_FROM=chr1:45336999:A:T|chr1:45337001:G:A",
            ),
            m(("chr1", 45_337_001, "G", "A"), "0|1", "9"),
        ],
        vec![del()],
        TWO,
    );
    add(
        "round1_boundary",
        "MUTYH",
        vec![
            row(
                EDGE_WHOLE,
                "MUTYH",
                "GT:GQ:DP:AD:PS",
                "0|1:5:4:2,2:9",
                ";PGP_JOINED_FROM=chr1:45334999:A:T|chr1:45335001:G:A",
            ),
            m(INSIDE_PART, "0|1", "9"),
        ],
        vec![del()],
        UNCLEAR,
    );
    add(
        "round1_boundary_with_unphased_outside_part",
        "MUTYH",
        vec![
            row(
                EDGE_WHOLE,
                "MUTYH",
                "GT:GQ:DP:AD:PS",
                "0|1:5:4:2,2:9",
                ";PGP_JOINED_FROM=chr1:45334999:A:T|chr1:45335001:G:A",
            ),
            m(OUTSIDE, "0/1", "."),
            m(INSIDE_PART, "0|1", "9"),
        ],
        vec![del()],
        UNCLEAR,
    );
    add(
        "round1_tied_combined_rows",
        "MUTYH",
        vec![
            whole("0|1", "9"),
            whole("0/1", "."),
            m(A, "0/1", "."),
            m(B, "0/1", "."),
        ],
        vec![],
        "",
    );
    add(
        "round1_opposing_small_variant_phase",
        "MUTYH",
        vec![m(A, "0|1", "9"), m(A, "1|0", "9")],
        vec![del()],
        UNCLEAR,
    );
    add(
        "round2_confident_copy_conflict",
        "MUTYH",
        vec![
            m(INSIDE, "1/1", "."),
            m(INSIDE, "1|0", "9"),
            row(INSIDE, "MUTYH", "GT:GQ:DP:AD:PS", "0|1:5:4:2,2:9", ""),
        ],
        vec![del()],
        UNCLEAR,
    );
    add(
        "round2_duplicate_deletion_phase_conflict",
        "MUTYH",
        vec![m(A, "0|1", "9")],
        vec![del(), deletion(DEL, "0|1", "9", "MUTYH")],
        UNCLEAR,
    );
    add(
        "round2_compatible_overlapping_deletion",
        "MUTYH",
        vec![m(A, "0|1", "9")],
        vec![
            del(),
            deletion("chr1:45336000-45338000", "1|0", "9", "MUTYH"),
        ],
        TWO,
    );
    add(
        "round2_adjacent_opposing_deletion",
        "MUTYH",
        vec![m(A, "0|1", "9")],
        vec![
            del(),
            deletion("chr1:45337000-45338000", "0|1", "9", "MUTYH"),
        ],
        TWO,
    );
    add(
        "round2_identical_duplicate_deletion",
        "MUTYH",
        vec![m(A, "0|1", "9")],
        vec![del(), del()],
        TWO,
    );
    add(
        "round2_single_copy_deletion_control",
        "MUTYH",
        vec![m(INSIDE, "1/1", ".")],
        vec![del()],
        TWO,
    );
    add(
        "round2_zero_copy_deletion",
        "MUTYH",
        vec![m(INSIDE, "1/1", ".")],
        vec![deletion(DEL, "1|1", "9", "MUTYH")],
        UNCLEAR,
    );
    add(
        "round2_unphased_duplicate_without_parts",
        "MUTYH",
        vec![whole("0|1", "9"), whole("0/1", "."), m(C, "1|0", "9")],
        vec![],
        TWO,
    );
    add(
        "round2_unrelated_conflict_without_parts",
        "MUTYH",
        vec![
            whole("0|1", "9"),
            whole("0|1", "7"),
            whole("1|0", "7"),
            m(C, "1|0", "9"),
        ],
        vec![],
        TWO,
    );
    add(
        "round2_same_set_conflict_without_parts",
        "MUTYH",
        vec![whole("0|1", "9"), whole("1|0", "9"), m(C, "1|0", "9")],
        vec![],
        UNCLEAR,
    );
    add(
        "round2_exact_deletion_conflict_across_phase_sets",
        "MUTYH",
        vec![m(A, "0|1", "9"), m(A, "0|1", "7")],
        vec![del(), deletion(DEL, "0|1", "7", "MUTYH")],
        UNCLEAR,
    );
    add(
        "round2_conflicting_copy_counts_without_deletion",
        "MUTYH",
        vec![m(A, "1/1", "."), m(A, "1|0", "9"), weak()],
        vec![],
        UNCLEAR,
    );
    add(
        "round2_nonidentical_overlapping_opposing_deletions",
        "MUTYH",
        vec![m(A, "0|1", "9")],
        vec![
            del(),
            deletion("chr1:45336000-45338000", "0|1", "9", "MUTYH"),
        ],
        UNCLEAR,
    );
    add(
        "round2_identical_combined_duplicate",
        "MUTYH",
        vec![whole("0|1", "9"), whole("0|1", "9"), m(C, "1|0", "9")],
        vec![],
        TWO,
    );
    add(
        "round2_weak_contradictory_combined_duplicate",
        "MUTYH",
        vec![
            whole("0|1", "9"),
            row(WHOLE, "MUTYH", "GT:GQ:DP:AD:PS", "1|0:5:4:2,2:9", JOINED),
            m(C, "1|0", "9"),
        ],
        vec![],
        TWO,
    );
    add(
        "weak_third_hit_does_not_displace_supported_pair",
        "MUTYH",
        vec![m(A, "0|1", "9"), m(B, "1|0", "9"), weak()],
        vec![],
        TWO,
    );
    add(
        "weak_third_hit_does_not_supply_trans",
        "MUTYH",
        vec![m(A, "0|1", "9"), m(B, "0/1", "."), weak()],
        vec![],
        PHASE,
    );
    add(
        "diploid_homozygote_with_support",
        "MUTYH",
        vec![m(A, "1/1", ".")],
        vec![],
        TWO,
    );
    add(
        "proved_hypomorph_plus_severe_allele",
        "BTD",
        vec![
            call(HYPOMORPH, "BTD", "1|0", "10", ""),
            call(
                ("chr3", HYPOMORPH.1 + 100, "T", "C"),
                "BTD",
                "0|1",
                "10",
                "",
            ),
        ],
        vec![],
        TWO,
    );
    results
}

fn object(v: &Value) -> &IndexMap<String, Value> {
    let Value::Object(v) = v else { panic!("{v:?}") };
    v
}

fn words(values: &Value, gene: &str, keys: &[&str]) -> Vec<String> {
    let mut fields = Vec::new();
    for key in keys {
        if let Some(Value::Array(rows)) = object(values).get(*key) {
            for row in rows {
                let row = object(row);
                if row.get("gene") == Some(&Value::Str(gene.into())) {
                    let text = |k| match row.get(k) {
                        Some(Value::Str(s)) => s.as_str(),
                        _ => "",
                    };
                    if text("genotype") == "unknown"
                        && text("interpretation").is_empty()
                        && text("reason").starts_with("no alt copy called")
                    {
                        continue;
                    }
                    fields.push(format!(
                        "{key}:{}:{}:{}:{}:{}:{}",
                        text("call_evidence"),
                        text("reason"),
                        text("genotype"),
                        text("pair"),
                        text("verdict"),
                        text("interpretation")
                    ));
                }
            }
        }
    }
    fields.sort();
    fields.dedup();
    fields
}

#[test]
fn both_cards_follow_the_same_conservative_rule() {
    let mut failed = Vec::new();
    for p in probes() {
        println!("PREVIOUS\t{}\t{}", p.name, p.expected);
        let expected = match p.name {
            // This direct API call lacks a run-level inventory of CN and SV evidence.
            "diploid_homozygote_with_support" => PHASE,
            "confident_ref_duplicate"
            | "round2_confident_copy_conflict"
            | "round2_conflicting_copy_counts_without_deletion"
            | "zero_copy_1_slash_1"
            | "zero_copy_1_pipe_1"
            | "round2_zero_copy_deletion" => UNCLEAR,
            "unphased_called_del_and_outside_het"
            | "round1_opposing_small_variant_phase"
            | "round2_duplicate_deletion_phase_conflict"
            | "round2_compatible_overlapping_deletion"
            | "round2_adjacent_opposing_deletion"
            | "round2_identical_duplicate_deletion"
            | "round2_exact_deletion_conflict_across_phase_sets"
            | "round2_nonidentical_overlapping_opposing_deletions" => "",
            _ => PHASE,
        };
        let mut orders = vec![("forward".into(), p.hits.clone())];
        orders.push(("reverse".into(), p.hits.iter().rev().cloned().collect()));
        if p.name == "round1_tied_combined_rows" {
            for a in 0..4 {
                for b in (0..4).filter(|&i| i != a) {
                    for c in (0..4).filter(|&i| i != a && i != b) {
                        let d = 6 - a - b - c;
                        let indexes = [a, b, c, d];
                        orders.push((
                            format!("{a}{b}{c}{d}"),
                            indexes.iter().map(|&i| p.hits[i].clone()).collect(),
                        ));
                    }
                }
            }
        }
        for (order, hits) in orders {
            let mut variants = p.deletions.clone();
            if order == "reverse" {
                variants.reverse();
            }
            let h: Result<HitRecords, String> = Ok((Floor::default(), hits));
            let d = DeletionInputs {
                annotsv: Ok(Some(variants)),
                step35: Ok(None),
            };
            let sf = acmg_sf(&Inputs {
                assets: ASSETS,
                hits: Some(&h),
                clinical: None,
                deletions: &d,
            })
            .unwrap();
            let c = Carrier::read(ASSETS, &h, &d).unwrap().to_json();
            let s = words(&sf, p.gene, &["clinvar_hits", "not_reported"]);
            let mut c_words = words(
                &c,
                p.gene,
                &["carriers", "hom_or_hemizygous", "set_aside", "uncertain"],
            );
            if let Some(v) = object(&c).get("two_hits") {
                c_words.extend(words(v, p.gene, &["genes"]));
            }
            if p.name == "proved_hypomorph_plus_severe_allele" {
                let Value::Array(rows) = &object(&sf)["clinvar_hits"] else {
                    panic!("no ClinVar rows")
                };
                let partial = rows.iter().any(|r| {
                    matches!(object(r).get("severity"),
                    Some(Value::Str(v)) if v.starts_with("partial deficiency"))
                });
                println!("SEVERITY	{}	{}	{}", p.name, order, partial);
            }
            println!(
                "PROBE\t{}\t{}\t{}\t{}",
                p.name,
                order,
                s.join("|"),
                c_words.join("|")
            );
            for (view, observed) in [("SF", &s), ("carrier", &c_words)] {
                // SHOX is on the carrier list only.
                if view == "SF" && p.gene == "SHOX" {
                    assert!(observed.is_empty());
                    continue;
                }
                let matches_expected = match (p.name, view) {
                    ("phased_gt_without_call_metrics", _) => observed.iter().any(|s| {
                        s.starts_with(if view == "SF" {
                            "not_reported:"
                        } else {
                            "uncertain:"
                        }) && s.contains(og_clinvar::MISSING_READ_QUALITY)
                    }),
                    (
                        "btd_hypomorph_hom_with_unphased_copy_loss"
                        | "proved_hypomorph_plus_severe_allele",
                        "SF",
                    ) => observed
                        .iter()
                        .any(|s| s.starts_with("not_reported:") && s.contains("hypomorph allele")),
                    _ => {
                        expected.is_empty()
                            || observed.iter().any(|s| {
                                s.ends_with(expected) || (expected == PHASE && s.ends_with(UNCLEAR))
                            })
                    }
                };
                if !matches_expected
                    || (expected != TWO
                        && observed
                            .iter()
                            .any(|s| s.ends_with(TWO) || s.contains(":biallelic:")))
                {
                    failed.push(format!(
                        "{} ({order}) {view}: wanted {:?}, got {observed:?}",
                        p.name, expected
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
