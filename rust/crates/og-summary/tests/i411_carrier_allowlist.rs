//! Cross-card acceptance and rejection of exact 1.0 witnesses.
use indexmap::IndexMap;
use og_summary::collect::{
    acmg::{Inputs, acmg_sf},
    carrier::Carrier,
    clinvar::{Floor, HitRecords},
    two_hits::{DeletionInputs, Step35, SvRow},
};
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
const TWO: &str = "two pathogenic alleles";

type Row = Vec<String>;
type Site = (&'static str, i128, &'static str, &'static str);
const A: Site = ("chr1", 45_331_560, "A", "T");
const C: Site = ("chr1", 45_334_000, "G", "A");
const INSIDE: Site = ("chr1", 45_336_000, "A", "T");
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
                    let condition_status = match text("variant") {
                        "chr1:45331560 A>T"
                            if row.get("condition_not_acmg") == Some(&Value::Bool(true))
                                && text("reason").starts_with("ClinVar lists ") =>
                        {
                            "condition mismatch held"
                        }
                        "chr1:45331560 A>T"
                            if row.get("carrier_condition_mismatch")
                                == Some(&Value::Bool(true)) =>
                        {
                            "A>T carrier condition mismatch held"
                        }
                        "chr1:45331560 A>T" => "A>T",
                        "chr1:45334000 G>A"
                            if text("interpretation")
                                == "result unclear; confirm with clinical testing" =>
                        {
                            "compatible allele unclear"
                        }
                        _ => "",
                    };
                    fields.push(format!(
                        "{key}:{}:{}:{}:{}:{condition_status}:{}",
                        text("call_evidence"),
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

#[derive(Clone, Copy, Debug)]
enum Shape {
    Hom,
    ImportedTrans,
    Unphased,
    Partial,
    OtherAlt,
    MissingAd,
    DiseaseMismatch,
}
#[derive(Clone, Copy, Debug, PartialEq)]
enum Support {
    Good,
    Weak,
    Imbalanced,
    Missing,
    LowAd,
}
#[derive(Clone, Copy, Debug, PartialEq)]
enum Locus {
    Ordinary,
    NormalCn,
    Gain,
    Loss,
    Zero,
    Structural,
}

fn hits(shape: Shape, support: Support) -> Vec<Row> {
    let case = match shape {
        Shape::Hom => vec![(A, "1/1", ".", "")],
        Shape::ImportedTrans => vec![
            (A, "0|1", "17", ";PGP_PHASE_SOURCE=statistical"),
            (C, "1|0", "17", ""),
        ],
        Shape::Unphased => vec![(A, "0/1", ".", ""), (C, "0/1", ".", "")],
        Shape::Partial => vec![(A, "1/.", ".", ""), ((A.0, A.1, A.2, "C"), "./1", ".", "")],
        Shape::OtherAlt => vec![(A, "1/1", ".", ""), ((A.0, A.1, A.2, "C"), "0/1", ".", "")],
        Shape::MissingAd => vec![
            (
                A,
                "0|1",
                "17",
                ";PGP_JOINED_FROM=chr1:45331560:A:T|chr1:45331561:G:A",
            ),
            (C, "1|0", "17", ""),
        ],
        Shape::DiseaseMismatch => vec![
            (A, "0|1", "17", ";CLNDN=Example_other_disease"),
            (C, "1|0", "17", ";CLNDN=MUTYH-associated_polyposis"),
        ],
    };
    case.into_iter()
        .enumerate()
        .map(|(i, (site, gt, ps, extra))| {
            let ad = if gt == "1/1" { "0,100" } else { "50,50" };
            if i == 0 && matches!(shape, Shape::MissingAd) {
                return row(
                    site,
                    "MUTYH",
                    "GT:GQ:DP:PS",
                    &format!("{gt}:50:100:{ps}"),
                    extra,
                );
            }
            match support {
                Support::Good => call(site, "MUTYH", gt, ps, extra),
                Support::Weak => row(
                    site,
                    "MUTYH",
                    "GT:GQ:DP:AD:PS",
                    &format!("{gt}:5:100:{ad}:{ps}"),
                    extra,
                ),
                Support::Imbalanced => row(
                    site,
                    "MUTYH",
                    "GT:GQ:DP:AD:PS",
                    &format!("{gt}:50:100:96,4:{ps}"),
                    extra,
                ),
                Support::Missing => row(site, "MUTYH", "GT:PS", &format!("{gt}:{ps}"), extra),
                Support::LowAd => row(
                    site,
                    "MUTYH",
                    "GT:GQ:DP:AD:PS",
                    &format!("{gt}:50:100:0,3:{ps}"),
                    extra,
                ),
            }
        })
        .collect()
}

fn evidence(locus: Locus) -> DeletionInputs {
    let cn = match locus {
        Locus::NormalCn => Some(("2", "none")),
        Locus::Gain => Some(("3", "duplication")),
        Locus::Loss => Some(("1", "deletion")),
        Locus::Zero => Some(("0", "deletion")),
        _ => None,
    };
    DeletionInputs {
        annotsv: Ok((locus == Locus::Structural)
            .then(|| vec![deletion("chr1:45329162-45340893", "0/1", ".", "MUTYH")])),
        step35: Ok(cn.map(|(n, change)| Step35 {
            intervals: Some(vec![
                [
                    ("locus", "synthetic"),
                    ("chrom", "chr1"),
                    ("start", "45329162"),
                    ("end", "45340893"),
                    ("copies", n),
                    ("expected", "2"),
                    ("change", change),
                ]
                .into_iter()
                .map(|(k, v)| (k.to_owned(), v.to_owned()))
                .collect(),
            ]),
            ..Step35::default()
        })),
    }
}

fn trace(
    name: &str,
    rows: Vec<Row>,
    d: &DeletionInputs,
    gene: &str,
) -> (bool, Vec<String>, Vec<String>) {
    let hits: Result<HitRecords, String> = Ok((Floor::default(), rows));
    let sf = acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&hits),
        clinical: None,
        deletions: d,
    })
    .unwrap();
    let c = Carrier::read(ASSETS, &hits, d).unwrap().to_json();
    let sf = words(&sf, gene, &["clinvar_hits", "not_reported"]);
    let mut carrier = words(
        &c,
        gene,
        &["carriers", "hom_or_hemizygous", "set_aside", "uncertain"],
    );
    if let Some(d) = object(&c).get("two_hits") {
        carrier.extend(words(d, gene, &["genes"]));
    }
    println!("ROUND4\t{name}\t{}\t{}", sf.join("|"), carrier.join("|"));
    let two = |rows: &[String]| {
        rows.iter()
            .any(|r| r.ends_with(TWO) || r.contains(":biallelic:") || r.contains(":two hits:"))
    };
    (two(&sf) && two(&carrier), sf, carrier)
}

#[test]
fn matrix_of_210_small_variant_shapes() {
    let mut failures = Vec::new();
    for shape in [
        Shape::Hom,
        Shape::ImportedTrans,
        Shape::Unphased,
        Shape::Partial,
        Shape::OtherAlt,
        Shape::MissingAd,
        Shape::DiseaseMismatch,
    ] {
        for support in [
            Support::Good,
            Support::Weak,
            Support::Imbalanced,
            Support::Missing,
            Support::LowAd,
        ] {
            for locus in [
                Locus::Ordinary,
                Locus::NormalCn,
                Locus::Gain,
                Locus::Loss,
                Locus::Zero,
                Locus::Structural,
            ] {
                let name = format!("{shape:?}/{support:?}/{locus:?}");
                let (definite, sf, carrier) =
                    trace(&name, hits(shape, support), &evidence(locus), "MUTYH");
                // The in-memory API has no run inventory or sample VCF.
                let expected = false;
                let unsafe_word = |rows: &[String]| {
                    rows.iter().any(|r| {
                        r.ends_with(TWO) || r.contains(":biallelic:") || r.contains(":two hits:")
                    })
                };
                let has_outcome = |rows: &[String]| {
                    rows.iter().any(|row| {
                    if support == Support::Missing {
                        let key = row.split(':').next().unwrap_or_default();
                        return matches!(key, "not_reported" | "uncertain")
                            && row.contains(og_clinvar::MISSING_READ_QUALITY);
                    }
                    row.ends_with("two variants found, phase not determined; confirm with clinical testing")
                        || row.ends_with("result unclear; confirm with clinical testing")
                })
                };
                let review_preserved = if matches!(shape, Shape::DiseaseMismatch) {
                    sf.iter().any(|row| {
                        row.starts_with("not_reported:")
                            && row.contains(":condition mismatch held:")
                    }) && carrier.iter().any(|row| {
                        row.starts_with("uncertain:")
                            && row.contains(":A>T carrier condition mismatch held:")
                    }) && !carrier.iter().any(|row| {
                        (row.starts_with("carriers:") || row.starts_with("hom_or_hemizygous:"))
                            && (row.contains(":A>T:")
                                || row.contains(":A>T carrier condition mismatch held:"))
                    }) && (support != Support::Good
                        || !matches!(locus, Locus::Gain | Locus::Loss | Locus::Zero)
                        || sf
                            .iter()
                            .any(|row| row.contains(":compatible allele unclear:")))
                } else {
                    has_outcome(&sf) && has_outcome(&carrier)
                };
                if (expected && !definite)
                    || (!expected
                        && (unsafe_word(&sf) || unsafe_word(&carrier) || !review_preserved))
                {
                    failures.push(format!(
                        "{name}: expected definitive={expected}, SF={sf:?}, carrier={carrier:?}"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn named_review_probes() {
    let names = [
        (
            "unverified_phase_source",
            Shape::ImportedTrans,
            Locus::Ordinary,
        ),
        (
            "complementary_partial_calls",
            Shape::Partial,
            Locus::Ordinary,
        ),
        (
            "contradictory_multiallelic_dosage",
            Shape::OtherAlt,
            Locus::Ordinary,
        ),
        ("overlapping_measured_cn3", Shape::Hom, Locus::Gain),
        ("overlapping_measured_cn2", Shape::Hom, Locus::NormalCn),
        (
            "named_disease_mismatch",
            Shape::DiseaseMismatch,
            Locus::Ordinary,
        ),
        (
            "production_join_lacks_ad",
            Shape::MissingAd,
            Locus::Ordinary,
        ),
    ];
    let mut failures = Vec::new();
    for (name, shape, locus) in names {
        let (_, sf, carrier) = trace(name, hits(shape, Support::Good), &evidence(locus), "MUTYH");
        if sf
            .iter()
            .chain(&carrier)
            .any(|r| r.ends_with(TWO) || r.contains(":biallelic:") || r.contains(":two hits:"))
        {
            failures.push(name);
        }
    }
    let (_, sf, carrier) = trace(
        "production_join_requires_provisional_wording",
        hits(Shape::MissingAd, Support::Good),
        &evidence(Locus::Ordinary),
        "MUTYH",
    );
    let provisional = "result unclear; confirm with clinical testing";
    if [&sf, &carrier]
        .into_iter()
        .any(|rows| !rows.iter().any(|r| r.ends_with(provisional)))
    {
        failures.push("production_join_requires_provisional_wording");
    }
    let d = DeletionInputs {
        annotsv: Ok(Some(vec![deletion(DEL, "0/1", ".", "MUTYH")])),
        step35: Ok(None),
    };
    let (two, _, _) = trace(
        "unverified_deletion_genotype",
        vec![call(INSIDE, "MUTYH", "1", ".", "")],
        &d,
        "MUTYH",
    );
    if two {
        failures.push("unverified_deletion_genotype");
    }
    let inherited_labels = vec![
        call(A, "MUTYH", "0|1", "17", ""),
        call(C, "MUTYH", "1|0", "17", ""),
        call(A, "MUTYH", "1|0", "18", ""),
        call(C, "MUTYH", "1|0", "19", ""),
    ];
    let d = DeletionInputs {
        annotsv: Ok(Some(vec![
            deletion(DEL, "1|0", "18", "MUTYH"),
            deletion(DEL, "1|0", "19", "MUTYH"),
        ])),
        step35: Ok(None),
    };
    let (two, _, _) = trace(
        "contradictory_deletion_phase_graph",
        inherited_labels,
        &d,
        "MUTYH",
    );
    if two {
        failures.push("contradictory_deletion_phase_graph");
    }
    assert!(failures.is_empty(), "{failures:?}");
}

#[test]
fn named_production_and_locus_probes() {
    use og_summary::collect::{Group, Input, post};
    use std::io::Write;

    let dir = std::env::temp_dir().join(format!("og-allowlist-{}", std::process::id()));
    for sub in ["clinvar", "indexcov", "slivar"] {
        std::fs::create_dir_all(dir.join(sub)).unwrap();
    }
    std::fs::write(dir.join("run_manifest.tsv"), "run\ttools\tclinvar slivar\n").unwrap();
    struct Scratch(std::path::PathBuf);
    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let _scratch = Scratch(dir.clone());
    fn write_vcf(path: &std::path::Path, text: &str) {
        let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
        bgzf.write_all(text.as_bytes()).unwrap();
        let data = bgzf.finish().unwrap();
        let index = og_io::tabix_write::build(data.as_slice()).unwrap();
        std::fs::write(path, data).unwrap();
        index
            .write_tbi(&path.with_extension("gz.tbi"), true)
            .unwrap();
    }
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let input = Input {
        sample: "S".into(),
        sample_dir: dir.to_str().unwrap().into(),
        assets: ASSETS.into(),
        group: Group::All,
        declared_sex: None,
        tables: og_summary::collect::group_c::util::default_tables(),
    };
    let phase_file = dir.join("slivar/S_compound_het_pairs.tsv");
    let ped = |x: &str, y: &str| format!("#sample_id\tsex\tCNchrX\tCNchrY\nS\t2\t{x}\t{y}\n");
    let mut failures = Vec::new();
    let mut save = |name: &str, records: &[Row], original: &[Row], phase: &str, expected: bool| {
        let serialize = |rows: &[Row]| rows.iter().map(|r| r.join("\t") + "\n").collect::<String>();
        std::fs::write(
            dir.join("clinvar/S_clinvar_hits.vcf"),
            format!("{head}{}", serialize(records)),
        )
        .unwrap();
        write_vcf(
            &dir.join("clinvar/S_pass.vcf.gz"),
            &format!("{head}{}", serialize(original)),
        );
        std::fs::write(&phase_file, phase).unwrap();
        let result = post::collect(&input).unwrap();
        let sections = object(&object(&result)["sections"]);
        let sf = &object(&sections["acmg_sf"])["data"];
        let c = &object(&sections["carrier"])["data"];
        let gene = records[0][7]
            .split(';')
            .next()
            .unwrap()
            .split('=')
            .nth(1)
            .unwrap()
            .split(':')
            .next()
            .unwrap();
        let s = words(sf, gene, &["clinvar_hits", "not_reported"]);
        let mut carrier = words(c, gene, &["carriers", "hom_or_hemizygous", "uncertain"]);
        if let Some(d) = object(c).get("two_hits") {
            carrier.extend(words(d, gene, &["genes"]));
        }
        println!("ROUND4\t{name}\t{}\t{}", s.join("|"), carrier.join("|"));
        for view in [&s, &carrier] {
            let found = view
                .iter()
                .any(|r| r.ends_with(TWO) || r.contains(":biallelic:") || r.contains(":two hits:"));
            if found != expected {
                failures.push(format!("{name}: expected definitive={expected}: {view:?}"));
            }
        }
        [&s, &carrier].map(|view| {
            view.iter().any(|r| {
                r.ends_with(
                    "two variants found, phase not determined; confirm with clinical testing",
                )
            })
        })
    };
    let named = ";CLNDN=MUTYH-associated_polyposis";
    let a = call(A, "MUTYH", "0|1", "71", named);
    let c = call(C, "MUTYH", "1|0", "71", named);
    let phase_header = "GENE\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tDISTANCE\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE";
    let phase_row = format!(
        "MUTYH\tchr1\t{}\tA\tT\t{}\tG\tA\t2400\ttrans\t0\t3\tread support",
        A.1, C.1
    );
    let proven = format!("{phase_header}\tPGP_READ_PHASE_V2\n{phase_row}\tS\n");
    let candidates = [a, c];
    save(
        "owned_read_phase_positive",
        &candidates,
        &candidates,
        &proven,
        true,
    );
    save(
        "forged_ps_without_step_provenance",
        &candidates,
        &candidates,
        &format!("{phase_header}\n{phase_row}\n"),
        false,
    );
    save(
        "legacy_read_phase_without_base_quality_checks",
        &candidates,
        &candidates,
        &format!("{phase_header}\tPGP_READ_PHASE_V1\n{phase_row}\tS\n"),
        false,
    );
    save(
        "foreign_sample_read_phase",
        &candidates,
        &candidates,
        &format!("{phase_header}\tPGP_READ_PHASE_V2\n{phase_row}\tOTHER\n"),
        false,
    );
    let opposite = phase_row.replace("\ttrans\t0\t3", "\tcis\t3\t0");
    save(
        "read_block_with_conflicting_allele",
        &candidates,
        &candidates,
        &format!("{proven}{opposite}\tS\n"),
        false,
    );
    save(
        "different_named_disease_with_read_phase",
        &[
            call(A, "MUTYH", "0|1", "71", ";CLNDN=Synthetic_mismatch"),
            candidates[1].clone(),
        ],
        &candidates,
        &proven,
        false,
    );
    let a_hom = call(A, "MUTYH", "1/1", ".", "");
    let a_ref = call(A, "MUTYH", "0/0", ".", "");
    let other_alt = call((A.0, A.1, A.2, "C"), "MUTYH", "0/1", ".", "");
    let mut dosage_failures = Vec::new();
    for (name, source, expected_unphased) in [
        ("indexed_het_agrees", candidates.to_vec(), true),
        (
            "indexed_allele_not_observed",
            vec![candidates[1].clone()],
            true,
        ),
        (
            "indexed_homozygote_contradicts_hit",
            vec![a_hom.clone(), candidates[1].clone()],
            false,
        ),
        (
            "indexed_reference_contradicts_hit",
            vec![a_ref.clone(), candidates[1].clone()],
            false,
        ),
        (
            "indexed_other_alt_with_explicit_reference_contradicts_hit",
            vec![a_ref, other_alt.clone(), candidates[1].clone()],
            false,
        ),
    ] {
        let actual = save(name, &candidates, &source, "", false);
        if actual != [expected_unphased; 2] {
            dosage_failures.push(format!(
                "{name}: ACMG and carrier unphased={actual:?}, expected {expected_unphased}"
            ));
        }
    }
    save(
        "other_alt_filtered_out_by_clinvar",
        std::slice::from_ref(&a_hom),
        &[a_hom.clone(), other_alt],
        "",
        false,
    );

    let x = call(("chrX", 153_730_010, "A", "T"), "ABCD1", "1/1", ".", "");
    // SHOX has no secondary-findings rule. ABCD1 with a synthetic PAR
    // position exercises the same positive requirement on both collectors.
    let xpar = call(("chrX", 600_000, "A", "T"), "ABCD1", "1/1", ".", "");
    std::fs::write(dir.join("indexcov/indexcov-indexcov.ped"), ped("2", "0")).unwrap();
    save(
        "non_par_x_verified_baseline_two",
        std::slice::from_ref(&x),
        std::slice::from_ref(&x),
        "",
        true,
    );
    save(
        "par_two_baseline_remains_provisional",
        std::slice::from_ref(&xpar),
        std::slice::from_ref(&xpar),
        "",
        false,
    );
    std::fs::write(dir.join("indexcov/indexcov-indexcov.ped"), ped("2", "1")).unwrap();
    save(
        "par_three_baseline_remains_provisional",
        std::slice::from_ref(&xpar),
        std::slice::from_ref(&xpar),
        "",
        false,
    );
    std::fs::write(dir.join("indexcov/indexcov-indexcov.ped"), ped("0", "1")).unwrap();
    save(
        "non_par_x_zero_baseline",
        std::slice::from_ref(&x),
        std::slice::from_ref(&x),
        "",
        false,
    );
    failures.extend(dosage_failures);
    assert!(failures.is_empty(), "{}", failures.join("\n"));

    // Use the production collection path with the hit, normalized indexed
    // call, and the same sample's measured X copy number.
    let one_x_het = call(("chrX", 153_730_010, "A", "T"), "ABCD1", "0/1", ".", "");
    let par_het = call(("chrX", 600_000, "A", "T"), "ABCD1", "0/1", ".", "");
    // The PAR call keeps its diploid genotype while its disposition needs review.
    for (cn, candidate, expected, other, genotype) in [
        ("1", &one_x_het, "uncertain", "carriers", "unknown"),
        ("2", &one_x_het, "carriers", "uncertain", "het"),
        ("1", &par_het, "uncertain", "carriers", "het"),
    ] {
        let vcf = format!("{head}{}\n", candidate.join("\t"));
        std::fs::write(dir.join("indexcov/indexcov-indexcov.ped"), ped(cn, "1")).unwrap();
        std::fs::write(dir.join("clinvar/S_clinvar_hits.vcf"), &vcf).unwrap();
        write_vcf(&dir.join("clinvar/S_pass.vcf.gz"), &vcf);
        let result = post::collect(&input).unwrap();
        let sections = object(&object(&result)["sections"]);
        let carrier = &object(&sections["carrier"])["data"];
        let matching = words(carrier, "ABCD1", &[expected]);
        assert_eq!(matching.len(), 1, "X copies {cn}, candidate: {candidate:?}");
        assert_eq!(matching[0].split(':').nth(2), Some(genotype));
        assert!(words(carrier, "ABCD1", &[other]).is_empty());
        assert!(words(carrier, "ABCD1", &["hom_or_hemizygous"]).is_empty());
        if expected == "uncertain" {
            assert!(matching[0].ends_with("result unclear; confirm with clinical testing"));
        }
    }
}

#[test]
fn a_btd_hypomorph_without_quality_stays_in_set_aside() {
    let variant = row(("chr3", 15_645_186, "G", "C"), "BTD", "GT", "0/1", "");
    let hits: Result<HitRecords, String> = Ok((Floor::default(), vec![variant]));
    let evidence = DeletionInputs {
        annotsv: Ok(None),
        step35: Ok(None),
    };
    let card = Carrier::read(ASSETS, &hits, &evidence).unwrap().to_json();
    let Some(Value::Array(aside)) = object(&card).get("set_aside") else {
        panic!("{card:?}");
    };
    assert_eq!(aside.len(), 1, "{card:?}");
    let btd = object(&aside[0]);
    assert_eq!(btd.get("kind"), Some(&Value::Str("hypomorph".into())));
    assert_eq!(
        btd.get("call_evidence"),
        Some(&Value::Str(
            "No genotype quality or read depth. Confirm with clinical testing".into(),
        ))
    );
    assert!(
        words(
            &card,
            "BTD",
            &["uncertain", "carriers", "hom_or_hemizygous"]
        )
        .is_empty()
    );
}

#[test]
fn witness_does_not_attach_to_another_row() {
    let rows = vec![
        call(A, "MUTYH", "1/1", ".", ""),
        call(C, "MUTYH", "1|0", "9", ""),
    ];
    let hits: Result<HitRecords, String> = Ok((Floor::default(), rows.clone()));
    let evidence = DeletionInputs {
        annotsv: Ok(Some(vec![deletion(DEL, "1|0", "9", "MUTYH")])),
        step35: Ok(None),
    };
    trace("witness_attachment", rows, &evidence, "MUTYH");
    let sf = acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&hits),
        clinical: None,
        deletions: &evidence,
    })
    .unwrap();
    let c = Carrier::read(ASSETS, &hits, &evidence).unwrap().to_json();
    for (data, fields) in [
        (&sf, &["clinvar_hits", "not_reported"][..]),
        (&c, &["carriers", "hom_or_hemizygous", "uncertain"][..]),
    ] {
        for row in fields
            .iter()
            .filter_map(|key| object(data).get(*key))
            .flat_map(|rows| {
                if let Value::Array(rows) = rows {
                    rows.as_slice()
                } else {
                    &[]
                }
            })
        {
            let row = object(row);
            if let Some(Value::Str(variant)) = row.get("variant")
                && variant.contains("45334000")
            {
                assert_ne!(row.get("interpretation"), Some(&Value::Str(TWO.to_owned())));
            }
        }
    }
}

#[test]
fn partial_structural_genotype_stays_for_review() {
    let structural = |gt| {
        let mut sv = deletion("chr17:100000-100100", gt, ".", "BRCA1");
        sv.clinical_common = Some("no".into());
        acmg_sf(&Inputs {
            assets: ASSETS,
            hits: None,
            clinical: None,
            deletions: &DeletionInputs {
                annotsv: Ok(Some(vec![sv])),
                step35: Ok(None),
            },
        })
        .unwrap()
    };
    let complete = structural("0/1");
    let partial = structural("1/.");
    assert!(matches!(&object(&complete)["structural"], Value::Array(rows) if rows.len() == 1));
    assert!(matches!(&object(&partial)["structural"], Value::Array(rows) if rows.is_empty()));
    assert!(
        matches!(&object(&partial)["not_reported"], Value::Array(rows)
        if rows.len() == 1 && matches!(&object(&rows[0])["reason"], Value::Str(reason)
            if reason.contains("genotype")))
    );
}

#[test]
fn gjb2_recessive_alias_without_read_phase_stays_unphased() {
    let alias = ";CLNDN=Deafness,_autosomal_recessive_1A";
    let records = vec![
        call(("chr13", 20_189_400, "A", "T"), "GJB2", "0|1", "5", alias),
        call(("chr13", 20_189_500, "G", "A"), "GJB2", "1|0", "5", alias),
    ];
    let hits = Ok((Floor::default(), records));
    let card = Carrier::read(ASSETS, &hits, &evidence(Locus::Ordinary))
        .unwrap()
        .to_json();
    let Some(Value::Array(rows)) = object(&card).get("carriers") else {
        panic!("{card:?}");
    };
    assert_eq!(rows.len(), 2, "{card:?}");
    for row in rows {
        assert_eq!(
            object(row).get("interpretation"),
            Some(&Value::Str(og_summary::collect::phase::UNPHASED.to_owned())),
            "{row:?}"
        );
    }
}

#[test]
fn mismatched_carrier_allele_stays_in_uncertain() {
    let hits = Ok((
        Floor::default(),
        hits(Shape::DiseaseMismatch, Support::Good),
    ));
    let c = Carrier::read(ASSETS, &hits, &evidence(Locus::Ordinary))
        .unwrap()
        .to_json();
    let call = Value::Str("chr1:45331560 A>T".into());
    let is_call = |row: &Value| object(row).get("variant") == Some(&call);
    assert!(
        matches!(&object(&c)["uncertain"], Value::Array(rows) if rows.iter().any(|row|
            is_call(row) && object(row).get("carrier_condition_mismatch") == Some(&Value::Bool(true))
        )),
        "{c:?}"
    );
    for key in ["carriers", "hom_or_hemizygous"] {
        assert!(
            !matches!(&object(&c)[key], Value::Array(rows) if rows.iter().any(is_call)),
            "{c:?}"
        );
    }
}

#[test]
fn a_held_alternate_keeps_a_sound_recessive_call_at_review() {
    let gene = "MUTYH";
    let sound = call(A, gene, "0/1", ".", "");
    let held = row(C, gene, "GT:AD", "0/1:15,15", "");
    let collect = |rows| {
        Carrier::read(
            ASSETS,
            &Ok((Floor::default(), rows)),
            &evidence(Locus::Ordinary),
        )
        .unwrap()
        .to_json()
    };
    let mixed = collect(vec![sound.clone(), held.clone()]);
    let mixed = object(&mixed);
    assert_eq!(mixed["carriers"], Value::Array(Vec::new()));
    let Value::Array(uncertain) = &mixed["uncertain"] else {
        panic!("expected review rows: {mixed:?}");
    };
    assert_eq!(uncertain.len(), 2, "{uncertain:?}");
    assert_eq!(
        object(&uncertain[0])["interpretation"],
        Value::Str("result unclear; confirm with clinical testing".into())
    );
    assert!(object(&uncertain[0]).get("call_evidence").is_none());
    assert!(object(&uncertain[1]).get("call_evidence").is_some());
    assert_eq!(
        object(&mixed["two_hits"])["genes"],
        Value::Array(Vec::new())
    );
    assert!(
        uncertain
            .iter()
            .all(|call| !format!("{call:?}").contains(TWO))
    );

    let solo = collect(vec![sound.clone()]);
    let Value::Array(carriers) = &object(&solo)["carriers"] else {
        panic!("expected a carrier row: {solo:?}");
    };
    assert_eq!(carriers.len(), 1, "{carriers:?}");
    assert!(object(&carriers[0]).get("interpretation").is_none());

    let mixed_pair = collect(vec![
        sound.clone(),
        call(INSIDE, gene, "0/1", ".", ""),
        held,
    ]);
    let mixed_pair = object(&mixed_pair);
    assert_eq!(mixed_pair["carriers"], Value::Array(Vec::new()));
    let Value::Array(uncertain) = &mixed_pair["uncertain"] else {
        panic!("expected review rows: {mixed_pair:?}");
    };
    assert_eq!(uncertain.len(), 3, "{uncertain:?}");
    for supported in &uncertain[..2] {
        assert_eq!(
            object(supported)["interpretation"],
            Value::Str(og_summary::collect::phase::UNCLEAR.into())
        );
    }
    assert!(object(&uncertain[2]).get("call_evidence").is_some());

    let supported = collect(vec![sound, call(C, gene, "0/1", ".", "")]);
    let words = words(&supported, gene, &["carriers", "uncertain"]);
    assert!(
        words.iter().any(|row| row.contains("phase not determined")),
        "{words:?}"
    );
}

#[test]
fn held_duplicate_carrier_observations_do_not_count_as_a_second_allele() {
    let gene = "MUTYH";
    let supported = call(A, gene, "0/1", ".", "");
    for site in [A, ("1", A.1, A.2, A.3)] {
        let held = row(site, gene, "GT", "0/1", "");
        let c = Carrier::read(
            ASSETS,
            &Ok((Floor::default(), vec![supported.clone(), held])),
            &evidence(Locus::Ordinary),
        )
        .unwrap()
        .to_json();
        let card = object(&c);
        assert!(
            matches!(&card["carriers"], Value::Array(rows)
            if rows.len() == 1 && object(&rows[0]).get("call_evidence").is_none()),
            "{card:?}"
        );
        assert!(
            matches!(&card["uncertain"], Value::Array(rows)
            if rows.len() == 1 && object(&rows[0]).get("call_evidence").is_some()),
            "{card:?}"
        );
    }
}

#[test]
fn held_observations_sharing_combined_allele_sequence_do_not_demote_a_carrier() {
    let gene = "MUTYH";
    let component = ("1", A.1, A.2, A.3);
    let whole = ("1", A.1, "AG", "TA");
    let whole_chr = ("chr1", whole.1, whole.2, whole.3);
    let joined = ";PGP_JOINED_FROM=chr1:45331560:A:T|chr1:45331561:G:A";
    let part_of = ";PGP_PART_OF=chr1:45331560:AG:TA";
    let collect = |supported, held| {
        Carrier::read(
            ASSETS,
            &Ok((Floor::default(), vec![supported, held])),
            &evidence(Locus::Ordinary),
        )
        .unwrap()
        .to_json()
    };
    for (tag, supported, held) in [
        (
            "held composite",
            call(component, gene, "0/1", ".", ""),
            row(whole, gene, "GT", "0/1", joined),
        ),
        (
            "held component, different chromosome spelling",
            call(whole_chr, gene, "0/1", ".", joined),
            row(component, gene, "GT", "0/1", ""),
        ),
        (
            "component provenance, different chromosome spelling",
            call(A, gene, "0/1", ".", part_of),
            row(whole, gene, "GT", "0/1", ""),
        ),
    ] {
        let c = collect(supported, held);
        let card = object(&c);
        assert!(
            matches!(&card["carriers"], Value::Array(rows)
            if rows.len() == 1 && object(&rows[0]).get("interpretation").is_none()),
            "{tag}: {card:?}"
        );
        assert!(
            matches!(&card["uncertain"], Value::Array(rows)
            if rows.len() == 1 && object(&rows[0]).get("call_evidence").is_some()),
            "{tag}: {card:?}"
        );
    }

    // Neither close positions nor similar sequence establish shared provenance.
    let independent = collect(
        call(A, gene, "0/1", ".", ""),
        row(whole, gene, "GT", "0/1", ""),
    );
    let card = object(&independent);
    assert_eq!(card["carriers"], Value::Array(Vec::new()), "{card:?}");
    assert!(
        matches!(&card["uncertain"], Value::Array(rows)
        if rows.len() == 2
            && object(&rows[0]).get("interpretation")
                == Some(&Value::Str(og_summary::collect::phase::UNCLEAR.into()))
            && object(&rows[1]).get("call_evidence").is_some()),
        "{card:?}"
    );
}

#[test]
fn held_condition_mismatch_does_not_demote_a_supported_carrier() {
    let gene = "MUTYH";
    let named = ";CLNDN=MUTYH-associated_polyposis";
    let supported = call(A, gene, "0/1", ".", named);
    let collect = |condition| {
        let held = row(C, gene, "GT", "0/1", condition);
        Carrier::read(
            ASSETS,
            &Ok((Floor::default(), vec![supported.clone(), held])),
            &evidence(Locus::Ordinary),
        )
        .unwrap()
        .to_json()
    };
    let mismatch = collect(";CLNDN=Unrelated_cardiomyopathy");
    let card = object(&mismatch);
    assert!(
        matches!(&card["carriers"], Value::Array(rows) if rows.len() == 1),
        "{card:?}"
    );
    assert!(
        matches!(&card["uncertain"], Value::Array(rows)
            if rows.len() == 1
                && object(&rows[0]).get("call_evidence").is_some()
                && object(&rows[0]).get("carrier_condition_mismatch") == Some(&Value::Bool(true))
        ),
        "{card:?}"
    );

    let compatible = collect(named);
    let card = object(&compatible);
    assert_eq!(card["carriers"], Value::Array(Vec::new()), "{card:?}");
    assert!(
        matches!(&card["uncertain"], Value::Array(rows)
            if rows.len() == 2
                && object(&rows[0]).get("interpretation") == Some(&Value::Str(og_summary::collect::phase::UNCLEAR.into()))
                && object(&rows[1]).get("call_evidence").is_some()
        ),
        "{card:?}"
    );
}

#[test]
fn a_held_alternate_keeps_recessive_secondary_findings_in_review() {
    let gene = "MUTYH";
    let supported = call(A, gene, "0/1", ".", "");
    let collect = |second| {
        acmg_sf(&Inputs {
            assets: ASSETS,
            hits: Some(&Ok((Floor::default(), vec![supported.clone(), second]))),
            clinical: None,
            deletions: &evidence(Locus::Ordinary),
        })
        .unwrap()
    };

    let mixed = collect(row(C, gene, "GT:AD", "0/1:15,15", ""));
    let data = object(&mixed);
    assert_eq!(data["clinvar_hits"], Value::Array(Vec::new()), "{data:?}");
    let Value::Array(not_reported) = &data["not_reported"] else {
        panic!("missing review rows for {gene}");
    };
    assert_eq!(not_reported.len(), 2, "{not_reported:?}");
    assert_eq!(
        object(&not_reported[0])["reason"],
        Value::Str(og_summary::collect::phase::UNCLEAR.into())
    );
    assert!(object(&not_reported[0]).get("call_evidence").is_none());
    assert!(object(&not_reported[1]).get("call_evidence").is_some());

    let control = collect(row(C, gene, "GT:AD", "0/0:30,0", ""));
    assert!(
        matches!(&object(&control)["not_reported"], Value::Array(rows)
        if object(&rows[0]).get("interpretation").is_none())
    );
}

#[test]
fn a_held_alternate_leaves_a_supported_dominant_secondary_finding_reportable() {
    let gene = "BRCA1";
    let supported = call(("chr17", 110, "A", "G"), gene, "0/1", ".", "");
    let held = row(("chr17", 120, "C", "T"), gene, "GT", "0/1", "");
    let data = acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&Ok((Floor::default(), vec![supported, held]))),
        clinical: None,
        deletions: &evidence(Locus::Ordinary),
    })
    .unwrap();
    let data = object(&data);
    assert!(
        matches!(&data["clinvar_hits"], Value::Array(rows)
        if rows.len() == 1 && object(&rows[0]).get("interpretation").is_none()),
        "{data:?}"
    );
    assert!(
        matches!(&data["not_reported"], Value::Array(rows)
        if rows.len() == 1 && object(&rows[0]).get("call_evidence").is_some()),
        "{data:?}"
    );
}
