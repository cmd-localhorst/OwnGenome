//! The clinical assessment must survive both layouts and all presentations.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps, loads};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

const HEADER: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const TWO: &str = "two pathogenic alleles";
const HEMI: &str = "one changed copy on the only X chromosome";
const PHASE: &str = "two variants found, phase not determined; confirm with clinical testing";
const UNCLEAR: &str = "result unclear; confirm with clinical testing";

const LOCI: [&str; 18] = [
    "Auto",
    "NonOverlap",
    "normal-manta",
    "nextflow-report-manta",
    "bash-filtered",
    "fallback-manta",
    "vcf-only-overlapping-sv",
    "vcf-only-overlapping-cn3",
    "Cn0",
    "Cn1",
    "Cn2",
    "Cn3",
    "X0",
    "X1",
    "X2",
    "XWithMissingY",
    "X3",
    "Par",
];
const SHAPES: [&str; 24] = [
    "HomSnv",
    "HomIndel",
    "HomWeak",
    "HomImbalanced",
    "CleanHomWithCleanExtra",
    "CleanHomWithReferenceConflict",
    "Haploid",
    "Partial",
    "MultiAltHom",
    "OpposedPs",
    "Statistical",
    "Unphased",
    "OwnTrans",
    "OwnMixed",
    "OwnDuplicateDifferentCondition",
    "OwnOtherAnnotationOrder",
    "OwnDiscordantThird",
    "OwnUnrelated",
    "OwnUnmarked",
    "OwnForeign",
    "OwnDiseaseMismatch",
    "OwnDiseaseUnspecified",
    "OwnCombinedNoAd",
    "OwnMultiAlt",
];

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn put(root: &Path, relative: &str, content: &str) {
    let file = root.join(relative);
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(file, content).unwrap();
}

fn indexed(file: &Path, input: &str) {
    let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    bgzf.write_all(input.as_bytes()).unwrap();
    let data = bgzf.finish().unwrap();
    let index = og_io::tabix_write::build(data.as_slice()).unwrap();
    fs::write(file, data).unwrap();
    index
        .write_tbi(&file.with_extension("gz.tbi"), true)
        .unwrap();
}

fn get<'a>(value: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(value, |v, k| match v {
        Value::Object(fields) => fields.get(*k).unwrap_or(&Value::Null),
        _ => &Value::Null,
    })
}

fn live_card(v: &Value) -> Option<&Value> {
    match v {
        Value::Array(v) => v.iter().find_map(live_card),
        Value::Object(_) if get(v, &["id"]) == &Value::Str("clinical-filter".into()) => Some(v),
        Value::Object(fields) => fields.values().find_map(live_card),
        _ => None,
    }
}

fn secondary_findings(v: &Value, embedded: bool) -> &Value {
    if embedded {
        get(v, &["sections", "clinical", "data", "acmg_sf"])
    } else {
        get(v, &["sections", "acmg_sf", "data"])
    }
}

fn observe(v: &Value, embedded: bool) -> [String; 6] {
    let json = dumps(v, &Dump::default()).unwrap();
    let summary = og_render::model::Summary::parse(&json).unwrap();
    let live = og_live::results::build("S", v, None).unwrap();
    [
        dumps(secondary_findings(v, embedded), &Dump::default()).unwrap(),
        dumps(get(v, &["sections", "carrier", "data"]), &Dump::default()).unwrap(),
        og_render::text::report(&summary).unwrap(),
        og_render::html::report(&summary).unwrap(),
        dumps(live_card(&live).unwrap_or(&Value::Null), &Dump::default()).unwrap(),
        dumps(get(&live, &["findings"]), &Dump::default()).unwrap(),
    ]
}

fn mark(s: &str) -> &str {
    match (s.contains(TWO), s.contains(UNCLEAR), s.contains(PHASE)) {
        (true, _, _) => "two",
        (_, true, true) => "unclear+phase",
        (_, true, _) => "unclear",
        (_, _, true) => "phase",
        _ if s.contains(HEMI) => "hemi",
        _ => "absent",
    }
}

fn fixture(root: &Path, locus: &str, shape: &str) -> Input {
    fs::create_dir_all(root).unwrap();
    let x = locus.starts_with('X') || locus == "Par";
    let (chrom, pos, gene, name) = if x {
        (
            "chrX",
            if locus == "Par" { 600_000 } else { 153_730_010 },
            "ABCD1",
            "X-linked_adrenoleukodystrophy",
        )
    } else if locus == "HbaTarget" {
        ("chr16", 176_700, "HBA1", "Alpha-thalassemia")
    } else {
        ("chr1", 45_331_560, "MUTYH", "MUTYH-associated_polyposis")
    };
    let p2 = pos + 40;
    let row = |at: i128, alt: &str, gt: &str, gq: u8, ad: &str, disease: &str| {
        format!(
            "{chrom}\t{at}\t.\tA\t{alt}\t50\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic{disease}\tGT:GQ:DP:AD:PS\t{gt}:{gq}:40:{ad}:81\n"
        )
    };
    let named = format!(";CLNDN={name}");
    let pairlike =
        shape.starts_with("Own") || matches!(shape, "OpposedPs" | "Statistical" | "Unphased");
    let primary = match shape {
        "HomWeak" | "HomGq" => row(pos, "T", "1/1", 8, "0,40", &named),
        "HomDp" => row(pos, "T", "1/1", 60, "0,40", &named).replace(":60:40:", ":60:9:"),
        "HomNoAd" => row(pos, "T", "1/1", 60, ".", &named),
        "HomImbalanced" | "HomFraction" => row(pos, "T", "1/1", 60, "38,2", &named),
        "HomIndel" => row(pos, "AT", "1/1", 60, "0,40", &named),
        "Haploid" | "HaploidWithReferenceConflict" => row(pos, "T", "1", 60, "0,40", &named),
        "Partial" => row(pos, "T", "1/.", 60, "20,20", &named),
        "OwnPartialPair" => row(pos, "T", "1|.", 60, "20,20", &named),
        "OwnCombinedNoAdNamed" => row(
            pos,
            "T",
            "0|1",
            60,
            ".",
            &format!("{named};PGP_JOINED_FROM=part1|part2"),
        ),
        "OwnCombinedNoAd" => row(pos, "T", "0|1", 60, ".", ";PGP_JOINED_FROM=part1|part2"),
        _ if pairlike => row(
            pos,
            "T",
            if shape == "Unphased" { "0/1" } else { "0|1" },
            60,
            "20,20",
            if shape == "OwnDiseaseUnspecified" {
                ""
            } else {
                &named
            },
        ),
        "PhasedHomSnv" => row(pos, "T", "1|1", 60, "0,40", &named),
        _ => row(pos, "T", "1/1", 60, "0,40", &named),
    };
    let mut hits = primary.clone();
    if shape == "OwnDuplicateDifferentCondition" {
        hits = row(
            pos,
            "T",
            "0|1",
            60,
            "20,20",
            ";CLNDN=Synthetic_other_condition",
        ) + &hits;
    } else if shape == "OwnOtherAnnotationOrder" {
        hits += &row(
            pos,
            "T",
            "0|1",
            60,
            "20,20",
            ";CLNDN=Synthetic_other_condition",
        );
    }
    let mut original = primary;
    if pairlike {
        let partner = row(
            p2,
            "G",
            if shape == "Unphased" { "0/1" } else { "1|0" },
            60,
            "20,20",
            if shape == "OwnDiseaseMismatch" {
                ";CLNDN=Synthetic_other_condition"
            } else {
                &named
            },
        );
        if shape == "OwnMultiAlt" {
            original += &row(pos, "C", "0/1", 60, "20,20", &named);
        }
        original += &partner;
        hits += &partner;
    } else if shape == "MultiAltHom" {
        let other = row(pos, "G", "0/1", 60, "20,20", &named);
        hits += &other;
        original += &other;
    } else if shape == "CleanHomWithReferenceConflict" {
        let other = row(pos, "T", "0/0", 60, "40,0", &named);
        original += &other;
        hits += &other;
    } else if shape == "HaploidWithReferenceConflict" {
        original += &row(pos, "T", "0", 60, "40,0", &named);
    } else if shape == "CleanHomWithCleanExtra" {
        let other = row(p2, "G", "0/1", 60, "20,20", &named);
        hits += &other;
        original += &other;
    }
    let mut pair_rows = String::new();
    let phase_header = "GENE\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tDISTANCE\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE";
    if shape.starts_with("Own") {
        let note = if shape == "OwnUnmarked" {
            ""
        } else if shape == "OwnForeign" {
            "\tOTHER"
        } else {
            "\tS"
        };
        pair_rows = format!(
            "{phase_header}{}\n{gene}\t{chrom}\t{pos}\tA\tT\t{p2}\tA\tG\t40\ttrans\t{}\t5\tfixture{note}\n",
            if note.is_empty() {
                ""
            } else {
                "\tPGP_READ_PHASE_V2"
            },
            u8::from(shape == "OwnMixed")
        );
        let discordant = matches!(
            shape,
            "OwnDiscordantThird" | "OwnIneligibleThird" | "OwnWeakThird"
        );
        if discordant || shape == "OwnUnrelated" {
            let p3 = pos + 60;
            let p4 = pos + 80;
            for (at, allele) in [(p3, "C"), (p4, "G")] {
                let gq = if shape == "OwnWeakThird" && at == p3 {
                    8
                } else {
                    60
                };
                let extra = row(at, allele, "0/1", gq, "20,20", &named);
                original += &extra;
                hits += &extra;
            }
            if shape == "OwnIneligibleThird" {
                let extra = row(p3, "G", "0/1", 60, "20,20", &named);
                let at = original.find(&format!("{chrom}\t{p4}\t")).unwrap();
                original.insert_str(at, &extra);
            }
            let (start, end) = if discordant { (pos, p3) } else { (p3, p4) };
            let (a, b) = if discordant { ("T", "C") } else { ("C", "G") };
            for (phase, cis, trans) in [("trans", 0, 5), ("cis", 5, 0)] {
                pair_rows += &format!(
                    "{gene}\t{chrom}\t{start}\tA\t{a}\t{end}\tA\t{b}\t20\t{phase}\t{cis}\t{trans}\tfixture\tS\n"
                );
            }
        }
    }
    if shape == "Statistical" {
        hits = hits.replace("GENEINFO=", "PGP_PHASE_SOURCE=statistical;GENEINFO=");
    }
    let (start, end) = if locus == "NonOverlap" {
        (pos + 200, pos + 250)
    } else {
        (pos - 20, pos + 100)
    };
    let structural = |alt: &str, info: &str| {
        format!("{chrom}\t{start}\t.\tN\t{alt}\t.\tPASS\t{info}\tGT\t0/1\n")
    };
    let del = structural("<DEL>", &format!("SVTYPE=DEL;END={end}"));
    if locus.starts_with("vcf-only") || locus == "RawDeletion" {
        let sv = match locus {
            "vcf-only-overlapping-cn3" => structural("<CN3>", &format!("END={end}")),
            "vcf-only-svlen" => structural("<DEL>", &format!("SVLEN=-{}", end - start)),
            _ => del.clone(),
        };
        original = sv + &original;
    }
    let sv_path = match locus {
        "normal-manta" | "NonOverlap" => Some("manta/results/variants/diploidSV.vcf.gz"),
        "nextflow-report-manta" | "UnreadableManta" => Some("manta/diploidSV.vcf.gz"),
        "fallback-manta" => Some("manta2/results/variants/diploidSV.vcf.gz"),
        "bash-filtered" => Some("duphold/S_sv_filtered.vcf.gz"),
        _ => None,
    };
    if let Some(sv_file) = sv_path {
        if locus == "UnreadableManta" {
            put(root, sv_file, "truncated output");
        } else {
            put(root, sv_file, &format!("{HEADER}{del}"));
        }
    }
    if let Some(cn) = locus.strip_prefix("Cn") {
        put(
            root,
            "paralogs/S_cn_intervals.tsv",
            &format!(
                "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\nsynthetic\tsynthetic\t{chrom}\t{start}\t{end}\tcalled\t{cn}\t2\t{}\t{cn}\t.\n",
                match cn {
                    "0" | "1" => "deletion",
                    "3" => "duplication",
                    _ => "no change",
                }
            ),
        );
    }
    if x {
        let (xx, yy) = match locus {
            "X0" => ("0", "1"),
            "X1" => ("1", "1"),
            "X3" => ("3", "0"),
            "XWithMissingY" => ("2", "NA"),
            _ => ("2", "0"),
        };
        put(
            root,
            "indexcov/indexcov-indexcov.ped",
            &format!("#sample_id\tsex\tCNchrX\tCNchrY\nS\t2\t{xx}\t{yy}\n"),
        );
    }
    if locus != "UnknownRoster" {
        put(
            root,
            "run_manifest.tsv",
            &format!(
                "run\ttools\tclinvar slivar{}\n",
                match locus {
                    "normal-manta"
                    | "NonOverlap"
                    | "nextflow-report-manta"
                    | "fallback-manta"
                    | "MissingManta"
                    | "UnreadableManta" => " manta",
                    "bash-filtered" => " duphold",
                    "DiscardedCnMeasurements" => " parascopy",
                    _ => "",
                }
            ),
        );
    }
    put(
        root,
        "clinvar/S_clinvar_hits.vcf",
        &format!("{HEADER}{hits}"),
    );
    put(root, "slivar/S_compound_het_pairs.tsv", &pair_rows);
    put(root, "clinical/S_clinical.vcf.gz", HEADER);
    indexed(
        &root.join("clinvar/S_pass.vcf.gz"),
        &format!("{HEADER}{original}"),
    );
    Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::All,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    }
}

fn probe(root: &Path, locus: &str, shape: &str, failures: &mut Vec<String>) {
    let mut result = post::collect(&fixture(root, locus, shape)).unwrap();
    let expected = matches!(locus, "Auto" | "NonOverlap" | "X2" | "XWithMissingY")
        && matches!(
            shape,
            "HomSnv"
                | "PhasedHomSnv"
                | "HomIndel"
                | "CleanHomWithCleanExtra"
                | "OwnTrans"
                | "OwnMixed"
                | "OwnDuplicateDifferentCondition"
                | "OwnOtherAnnotationOrder"
                | "OwnUnrelated"
        );
    let measured_hemi = locus == "X1" && matches!(shape, "HomSnv" | "HomIndel" | "Haploid");
    // These loci have no independent reason to retain a phase warning on
    // the one matching allele once the other condition has been excluded.
    let mismatch_only = shape == "OwnDiseaseMismatch"
        && matches!(locus, "Auto" | "NonOverlap" | "X2" | "XWithMissingY");
    for embedded in [true, false] {
        if !embedded
            && let Value::Object(summary) = &mut result
            && let Some(Value::Object(sections)) = summary.get_mut("sections")
        {
            sections.shift_remove("clinical");
        }
        let views = observe(&result, embedded);
        let marks = views.each_ref().map(|s| mark(s));
        println!(
            "R5\t{locus}/{shape}/{}\t{}\t{}",
            if embedded { "embedded" } else { "standalone" },
            if expected {
                "two"
            } else if measured_hemi {
                "hemi"
            } else if mismatch_only {
                "condition mismatch"
            } else {
                "provisional"
            },
            marks.join(",")
        );
        let contradiction = matches!(shape, "CleanHomWithReferenceConflict" | "MultiAltHom")
            || (shape == "OwnDiscordantThird"
                && matches!(locus, "Auto" | "NonOverlap" | "X2" | "XWithMissingY"));
        if shape == "OwnDiseaseMismatch" {
            let (chrom, pos) = match locus {
                "Par" => ("chrX", 600_000),
                x if x.starts_with('X') => ("chrX", 153_730_010),
                _ => ("chr1", 45_331_560),
            };
            let sf = secondary_findings(&result, embedded);
            let discordant = Value::Str(format!("{chrom}:{} A>G", pos + 40));
            let compatible = Value::Str(format!("{chrom}:{pos} A>T"));
            let held = get(sf, &["not_reported"]);
            let mismatch_held = matches!(held, Value::Array(rows) if rows.iter().any(|row| {
                get(row, &["variant"]) == &discordant
                    && get(row, &["condition_not_acmg"]) == &Value::Bool(true)
                    && matches!(
                        get(row, &["reason"]),
                        Value::Str(reason) if reason.starts_with("ClinVar lists ")
                    )
            }));
            let mismatch_reported = matches!(
                get(sf, &["clinvar_hits"]),
                Value::Array(rows) if rows.iter().any(|row| get(row, &["variant"]) == &discordant)
            );
            let separate_unclear = matches!(held, Value::Array(rows) if rows.iter().any(|row| {
                get(row, &["variant"]) == &compatible
                    && get(row, &["clinical_assessment", "outcome"]) == &Value::Str("unclear".into())
            }));
            if !mismatch_held
                || mismatch_reported
                || (matches!(locus, "Cn0" | "Cn3") && !separate_unclear)
            {
                failures.push(format!(
                    "{locus}/{shape}/{embedded}: failed condition or copy-number hold: {held:?}"
                ));
            }
            if locus == "Auto" {
                let carrier = get(&result, &["sections", "carrier", "data"]);
                let mismatched = |row: &Value| get(row, &["variant"]) == &discordant;
                let carrier_held = matches!(get(carrier, &["uncertain"]), Value::Array(rows) if rows.iter().any(|row| {
                    mismatched(row) && get(row, &["carrier_condition_mismatch"]) == &Value::Bool(true)
                }));
                let carrier_reported = matches!(get(carrier, &["carriers"]), Value::Array(rows) if rows.iter().any(mismatched));
                let findings = og_live::results::findings(&result).unwrap();
                let expected = format!("{chrom}:{} A>G", pos + 40);
                for section in ["carrier-list", "clinical-filter"] {
                    if !findings.iter().any(|f| {
                        f.section == section
                            && f.level == "review"
                            && (f
                                .detail
                                .as_ref()
                                .is_some_and(|detail| detail.contains(&expected))
                                || f.evidence
                                    .iter()
                                    .any(|(_, detail)| detail.contains(&expected)))
                    }) {
                        failures.push(format!(
                            "{locus}/{shape}/{embedded}: missing {section} condition review"
                        ));
                    }
                }
                if !carrier_held || carrier_reported {
                    failures.push(format!(
                        "{locus}/{shape}/{embedded}: mismatched carrier reported as positive"
                    ));
                }
            }
        }
        if marks[1..].iter().any(|&seen| seen != marks[0])
            || if expected {
                marks[0] != "two"
            } else if measured_hemi {
                marks[0] != "hemi"
            } else if mismatch_only {
                marks[0] != "absent"
            } else if contradiction {
                !matches!(marks[0], "unclear" | "unclear+phase")
            } else {
                !matches!(marks[0], "phase" | "unclear" | "unclear+phase")
            }
        {
            failures.push(format!("{locus}/{shape}/{embedded}: {marks:?}"));
        }
    }
}

#[test]
fn all_432_shape_and_locus_cases_on_both_layouts() {
    let dir =
        Scratch(std::env::temp_dir().join(format!("og-evidence-matrix-{}", std::process::id())));
    let mut failures = Vec::new();
    for (i, locus) in LOCI.into_iter().enumerate() {
        for (j, shape) in SHAPES.into_iter().enumerate() {
            probe(&dir.0.join(format!("{i}-{j}")), locus, shape, &mut failures);
        }
    }
    assert!(
        failures.is_empty(),
        "{} mismatches\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn phased_homozygote_reaches_all_production_views() {
    let dir = Scratch(std::env::temp_dir().join(format!("og-phased-hom-{}", std::process::id())));
    let mut failures = Vec::new();
    probe(&dir.0, "Auto", "PhasedHomSnv", &mut failures);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn missing_and_unreadable_producers_and_svlen_are_not_negative_evidence() {
    let dir =
        Scratch(std::env::temp_dir().join(format!("og-evidence-missing-{}", std::process::id())));
    let mut failures = Vec::new();
    for locus in [
        "UnknownRoster",
        "MissingManta",
        "UnreadableManta",
        "DiscardedCnMeasurements",
        "vcf-only-svlen",
    ] {
        for shape in ["HomSnv", "OwnTrans"] {
            probe(
                &dir.0.join(format!("{locus}-{shape}")),
                locus,
                shape,
                &mut failures,
            );
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn copy_number_outputs(input: &Input, status: &str) {
    let dir = Path::new(&input.sample_dir);
    put(
        dir,
        "run_manifest.tsv",
        "run\ttools\tclinvar slivar parascopy\n",
    );
    let catalog = fs::read_to_string(Path::new(&input.assets).join("paralog_loci.tsv")).unwrap();
    for line in catalog
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
    {
        let Some(table) = line.split('\t').nth(7) else {
            continue;
        };
        put(
            dir,
            &format!("paralogs/S_{table}_copy_number.tsv"),
            "chrom\tstart\tend\tagCN\tagCN_filter\tagCN_qual\tpsCN\tpsCN_qual\tpsCN_filter\nchr20\t10\t20\t4\tPASS\t40\t2,2\t20,20\tPASS\n",
        );
    }
    put(
        dir,
        "paralogs/S_hba_copy_number.tsv",
        &format!("metric\tvalue\nstatus\t{status}\nalpha_globin_genes\t4\n"),
    );
    put(
        dir,
        "paralogs/S_cn_intervals.tsv",
        "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\nsynthetic\tsynthetic\tchr20\t10\t20\tcalled\t2\t2\tno change\n",
    );
    put(
        dir,
        "paralogs/S_cn_dosage.tsv",
        "locus\tstatus\tcopies\testimate\treason\treading\n",
    );
    put(
        dir,
        "paralogs/S_cyp21a2_psv.tsv",
        "metric\tvalue\nstatus\tcalled\n",
    );
}

fn breakend_output(root: &Path, mate: &str) {
    put(
        root,
        "run_manifest.tsv",
        "run\ttools\tclinvar slivar manta\n",
    );
    put(
        root,
        "manta/diploidSV.vcf.gz",
        &format!("{HEADER}chr2\t100\t.\tN\tN]chr1:{mate}]\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"),
    );
}

fn test_assets(input: &mut Input, root: &Path, omit: &str) {
    let assets = root.join("runtime-assets");
    fs::create_dir(&assets).unwrap();
    for entry in fs::read_dir(&input.assets).unwrap() {
        let entry = entry.unwrap();
        if entry.file_name() != omit {
            std::os::unix::fs::symlink(entry.path(), assets.join(entry.file_name())).unwrap();
        }
    }
    input.assets = assets.to_str().unwrap().into();
}

#[test]
fn supplemental_completeness_and_fallback_repros() {
    let scratch = Scratch(std::env::temp_dir().join(format!("og-round6-{}", std::process::id())));
    let mut failures = Vec::new();
    for (case, locus, shape, definite, file, state) in [
        ("hba-called", "HbaTarget", "HomSnv", false, "", ""),
        (
            "hba-unassessed",
            "HbaTarget",
            "HomSnv",
            false,
            "S_hba_copy_number.tsv",
            "",
        ),
        ("hba-unassessed-elsewhere", "Auto", "HomSnv", true, "", ""),
        ("breakend-valid", "Auto", "HomSnv", false, "", ""),
        (
            "breakend-invalid",
            "Auto",
            "HomSnv",
            false,
            "diploidSV.vcf.gz",
            "",
        ),
        (
            "eligible-conflict",
            "Auto",
            "OwnDiscordantThird",
            false,
            "",
            "",
        ),
        (
            "ineligible-conflict",
            "Auto",
            "OwnIneligibleThird",
            true,
            "",
            "",
        ),
        ("par-present", "X2", "HomSnv", true, "", ""),
        ("par-missing", "X2", "HomSnv", false, "par_grch38.bed", ""),
        (
            "cn-catalog-missing",
            "Auto",
            "HomSnv",
            false,
            "cn_loci.tsv",
            "",
        ),
        ("clinical-present", "Auto", "HomSnv", true, "", "ran"),
        ("clinical-table-only", "Auto", "HomSnv", true, "", "ran"),
        (
            "clinical-corrupt",
            "Auto",
            "HomSnv",
            true,
            "S_clinical.vcf.gz",
            "part",
        ),
        ("clinical-absent", "Auto", "HomSnv", true, "", "incomplete"),
    ] {
        let root = scratch.0.join(case);
        let mut input = fixture(&root, locus, shape);
        match case {
            "hba-called" | "cn-catalog-missing" => copy_number_outputs(&input, "called"),
            "hba-unassessed" | "hba-unassessed-elsewhere" => {
                copy_number_outputs(&input, "not assessed")
            }
            "breakend-valid" => breakend_output(&root, "45331560"),
            "breakend-invalid" => breakend_output(&root, "not-a-coordinate"),
            "par-missing" => test_assets(&mut input, &root, "par_grch38.bed"),
            "clinical-table-only" | "clinical-absent" => {
                fs::remove_file(root.join("clinical/S_clinical.vcf.gz")).unwrap();
                if case == "clinical-table-only" {
                    put(
                        &root,
                        "clinical/S_clinical_summary.tsv",
                        "metric\tvalue\ntotal\t0\n",
                    );
                }
            }
            "clinical-corrupt" => {
                fs::write(root.join("clinical/S_clinical.vcf.gz"), [0x1f, 0x8b]).unwrap()
            }
            _ => (),
        }
        if case == "cn-catalog-missing" {
            test_assets(&mut input, &root, "cn_loci.tsv");
            input.tables = root.join("missing-tables").to_str().unwrap().into();
        }
        let value = post::collect(&input).unwrap();
        let embedded = get(&value, &["sections", "clinical", "data", "acmg_sf"]) != &Value::Null;
        let views = observe(&value, embedded);
        let live = og_live::results::build("S", &value, None).unwrap();
        let card = live_card(&live).unwrap();
        let observed_state = get(card, &["state"]);
        let actual = views.each_ref().map(|text| mark(text));
        let diagnostic_views = if case == "clinical-corrupt" {
            vec![2, 3, 4]
        } else if locus == "HbaTarget" {
            vec![1, 2, 3]
        } else {
            vec![0, 1, 2, 3, 4]
        };
        let diagnostic =
            file.is_empty() || diagnostic_views.iter().all(|&i| views[i].contains(file));
        let outcome = actual[1..4].iter().all(|s| (*s == "two") == definite)
            && (locus == "HbaTarget" || (actual[4] == "two") == definite);
        let frame = state.is_empty() || observed_state == &Value::Str(state.into());
        println!("R6\t{case}\t{actual:?}\t{observed_state:?}\t{diagnostic}");
        if !outcome || !frame || !diagnostic {
            failures.push(format!(
                "{case}: wording {actual:?}, state {observed_state:?}, diagnostic {diagnostic}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn conflicting_haploid_source_calls_do_not_verify_hemizygosity() {
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-haploid-index-{}", std::process::id())));
    for (shape, definitive) in [("Haploid", true), ("HaploidWithReferenceConflict", false)] {
        let summary = post::collect(&fixture(&scratch.0.join(shape), "X1", shape)).unwrap();
        for view in observe(&summary, true) {
            assert_eq!(view.contains(HEMI), definitive, "{shape}: {view}");
        }
    }
}

#[test]
fn serialized_hemizygous_witness_validates_against_summary_schema() {
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-hemi-schema-{}", std::process::id())));
    let summary = post::collect(&fixture(&scratch.0, "X1", "HomSnv")).unwrap();
    let serialized = dumps(&summary, &Dump::default()).unwrap();
    let doc = loads(&serialized).unwrap();
    let rows = get(&doc, &["sections", "carrier", "data", "hom_or_hemizygous"]);
    let Value::Array(rows) = rows else {
        panic!("missing hemizygous carrier rows: {rows:?}");
    };
    let [row] = rows.as_slice() else {
        panic!("expected one hemizygous carrier row: {rows:?}");
    };
    assert_eq!(get(row, &["gene"]), &Value::Str("ABCD1".into()));
    for path in [
        &["genotype"][..],
        &["zygosity"],
        &["clinical_assessment", "outcome"],
    ] {
        assert_eq!(get(row, path), &Value::Str("hemi".into()), "{path:?}");
    }
    assert_eq!(
        get(row, &["clinical_assessment", "witness"]),
        &Value::Array(vec![get(row, &["variant"]).clone()])
    );
    let schema = loads(include_str!("../../../../tests/schema/summary.schema.json")).unwrap();
    let errors = og_dev::schema::validate(&schema, &doc).unwrap();
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}

#[test]
fn rollbacks_keep_their_named_controls() {
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-rollback-controls-{}", std::process::id())));
    let mut failures = Vec::new();
    for (locus, shape) in [
        ("Auto", "OwnUnmarked"),
        ("Auto", "HomGq"),
        ("Auto", "HomDp"),
        ("Auto", "HomNoAd"),
        ("Auto", "OwnCombinedNoAdNamed"),
        ("Auto", "HomFraction"),
        ("Auto", "OwnPartialPair"),
        ("Cn2", "HomSnv"),
        ("RawDeletion", "HomSnv"),
        ("X1", "HomSnv"),
        ("Par", "HomSnv"),
        ("Auto", "OwnMultiAlt"),
        ("Auto", "CleanHomWithReferenceConflict"),
        ("Auto", "OwnDiscordantThird"),
        ("Auto", "OwnDiseaseUnspecified"),
    ] {
        probe(
            &scratch.0.join(format!("{locus}-{shape}")),
            locus,
            shape,
            &mut failures,
        );
    }
    let proof = post::collect(&fixture(
        &scratch.0.join("witness"),
        "Auto",
        "CleanHomWithCleanExtra",
    ))
    .unwrap();
    let apart = get(&proof, &["sections", "carrier", "data", "carriers"]);
    if let Value::Array(carriers) = apart {
        if carriers
            .iter()
            .any(|row| get(row, &["clinical_assessment", "outcome"]) == &Value::Str("hom".into()))
        {
            failures.push(
                "witness: an unrelated heterozygote was given the homozygote's witness".into(),
            );
        }
    } else {
        failures.push("witness: no carrier control row".into());
    }
    fn set_cached_version(value: &mut Value, version: i128) {
        match value {
            Value::Object(fields) => {
                if let Some(Value::Object(assessment)) = fields.get_mut("clinical_assessment") {
                    assessment.insert("version".into(), Value::Int(version));
                }
                fields
                    .values_mut()
                    .for_each(|v| set_cached_version(v, version));
            }
            Value::Array(items) => items
                .iter_mut()
                .for_each(|v| set_cached_version(v, version)),
            _ => (),
        }
    }
    for (locus, shape, definitive, legacy_versions) in [
        ("Auto", "OwnTrans", TWO, &[0, 2, 3, 4][..]),
        ("X1", "HomSnv", HEMI, &[0, 2, 3][..]),
    ] {
        let original = post::collect(&fixture(&scratch.0.join(locus), locus, shape)).unwrap();
        assert_eq!(mark(&observe(&original, true)[2]), mark(definitive));
        for &version in legacy_versions {
            let mut legacy = original.clone();
            set_cached_version(&mut legacy, version);
            let views = observe(&legacy, true);
            for (view, text) in ["text", "HTML", "live card", "live findings"]
                .into_iter()
                .zip(&views[2..])
            {
                if text.contains(definitive) {
                    failures.push(format!(
                        "legacy-{locus}-{version}: {view} showed definitive wording from an old witness"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn packaging_names_missing_runtime_assets_before_building_or_installing() {
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-runtime-assets-{}", std::process::id())));
    let script = scratch.0.join("rust/og.sh");
    let original = include_str!("../../../og.sh");
    put(&scratch.0, "rust/og.sh", original);
    for file in ["assets/par_grch38.bed", "bin/cn_loci.tsv"] {
        let other = if file.starts_with("assets/") {
            "bin/cn_loci.tsv"
        } else {
            "assets/par_grch38.bed"
        };
        put(&scratch.0, other, "synthetic reference\n");
        for verb in ["build", "install"] {
            let out = std::process::Command::new("bash")
                .arg(&script)
                .arg(verb)
                .output()
                .unwrap();
            let stderr = String::from_utf8(out.stderr).unwrap();
            assert!(
                !out.status.success() && stderr.contains(file) && stderr.contains("Restore"),
                "{verb}/{file}: {stderr}"
            );
        }
        fs::remove_file(scratch.0.join(other)).unwrap();
    }
}

#[test]
fn review7_independent_controls() {
    let scratch = Scratch(std::env::temp_dir().join(format!("og-review7-{}", std::process::id())));
    let mut failures = Vec::new();
    let pos: i128 = 45_331_560;
    for (case, shape, want, file) in [
        ("third-control", "OwnDiscordantThird", "unclear", ""),
        ("third-other-disease", "OwnDiscordantThird", "unclear", ""),
        ("third-cn-overlap", "OwnDiscordantThird", "unclear", ""),
        ("third-unassessed", "OwnDiscordantThird", "unclear", ""),
        ("ineligible-third-control", "OwnIneligibleThird", "two", ""),
        ("weak-third-control", "OwnWeakThird", "two", ""),
        ("hits-control", "HomSnv", "two", ""),
        ("hits-short-row", "HomSnv", "not-two", "S_clinvar_hits.vcf"),
        ("normalized-other-ref", "HomSnv", "two", ""),
        (
            "normalized-other-no-gt",
            "HomSnv",
            "not-two",
            "S_pass.vcf.gz",
        ),
        (
            "normalized-other-out-of-range-gt",
            "HomSnv",
            "not-two",
            "S_pass.vcf.gz",
        ),
        ("annotsv-complete-no-calls", "HomSnv", "two", ""),
        ("annotsv-valid-overlap", "HomSnv", "not-two", ""),
        (
            "annotsv-malformed-coordinate",
            "HomSnv",
            "not-two",
            "S_sv_class4_5_checked.tsv",
        ),
        ("phase-control", "OwnTrans", "two", ""),
        ("phase-valid-contradiction", "OwnTrans", "unclear", ""),
        (
            "phase-inconsistent-verdict",
            "OwnTrans",
            "not-two",
            "S_compound_het_pairs.tsv",
        ),
    ] {
        let root = scratch.0.join(case);
        let input = fixture(&root, "Auto", shape);
        let hits_path = root.join("clinvar/S_clinvar_hits.vcf");
        let phase_path = root.join("slivar/S_compound_het_pairs.tsv");
        let interval = |status: &str, copies: &str| {
            format!(
                "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\nsynthetic\tsynthetic\tchr1\t{}\t{}\t{status}\t{copies}\t2\tno change\n",
                pos + 55,
                pos + 65
            )
        };
        match case {
            "third-other-disease" => {
                let hits = fs::read_to_string(&hits_path).unwrap();
                let at = format!("chr1\t{}\t.\tA\tC\t", pos + 60);
                let edited: String = hits
                    .lines()
                    .map(|l| {
                        if l.starts_with(&at) {
                            l.replace(
                                ";CLNDN=MUTYH-associated_polyposis",
                                ";CLNDN=Synthetic_other_condition",
                            )
                        } else {
                            l.to_owned()
                        }
                    })
                    .map(|l| l + "\n")
                    .collect();
                assert_ne!(edited, hits, "third-other-disease edit had no effect");
                fs::write(&hits_path, edited).unwrap();
            }
            "third-cn-overlap" => put(
                &root,
                "paralogs/S_cn_intervals.tsv",
                &interval("called", "2"),
            ),
            "third-unassessed" => put(
                &root,
                "paralogs/S_cn_intervals.tsv",
                &interval("not assessed", "."),
            ),
            "hits-short-row" => {
                let mut hits = fs::read_to_string(&hits_path).unwrap();
                hits += &format!("chr1\t{}\t.\tA\tC\t50\tPASS\n", pos + 60);
                fs::write(&hits_path, hits).unwrap();
            }
            c if c.starts_with("normalized-other-") => {
                let hits = fs::read_to_string(&hits_path).unwrap();
                let (fmt, sample) = match c {
                    "normalized-other-ref" => ("GT", "0/0"),
                    "normalized-other-no-gt" => ("DP", "40"),
                    _ => ("GT", "0/2"),
                };
                indexed(
                    &root.join("clinvar/S_pass.vcf.gz"),
                    &format!("{hits}chr1\t{pos}\t.\tA\tC\t50\tPASS\t.\t{fmt}\t{sample}\n"),
                );
            }
            c if c.starts_with("annotsv-") => {
                put(
                    &root,
                    "run_manifest.tsv",
                    "run\ttools\tclinvar slivar annotsv\n",
                );
                put(&root, "annotsv/S_annotsv_input.vcf", HEADER);
                let mut checked = "ACMG_class\tCaller\tCommon\tExon_edge\tPopulation_AF\tSV_chrom\tSV_start\tSV_end\tSV_type\tGene_name\n".to_owned();
                if c != "annotsv-complete-no-calls" {
                    let start = if c == "annotsv-valid-overlap" {
                        "45331550"
                    } else {
                        "unreadable-start"
                    };
                    checked +=
                        &format!("4\tfixture\tno\tno\t.\tchr1\t{start}\t45331570\tDEL\tMUTYH\n");
                }
                put(&root, "annotsv/S_sv_class4_5_checked.tsv", &checked);
            }
            "phase-valid-contradiction" | "phase-inconsistent-verdict" => {
                let mut data = fs::read_to_string(&phase_path).unwrap();
                let verdict = if case == "phase-valid-contradiction" {
                    "cis"
                } else {
                    "trans"
                };
                data += &format!(
                    "MUTYH\tchr1\t{pos}\tA\tT\t{}\tA\tG\t40\t{verdict}\t5\t0\tfixture\tS\n",
                    pos + 40
                );
                fs::write(&phase_path, data).unwrap();
            }
            _ => (),
        }
        let value = post::collect(&input).unwrap();
        let views = observe(&value, true);
        let marks = views.each_ref().map(|text| mark(text));
        let fits = |m: &str| match want {
            "two" => m == "two",
            "unclear" => matches!(m, "unclear" | "unclear+phase"),
            _ => matches!(m, "phase" | "unclear" | "unclear+phase"),
        };
        let agrees = marks.iter().all(|m| fits(m));
        let diagnostic = file.is_empty() || views.iter().all(|v| v.contains(file));
        println!(
            "R7\t{case}\twant={want}\t{}\tdiagnostic={diagnostic}",
            marks.join(",")
        );
        if !agrees || !diagnostic {
            failures.push(format!(
                "{case}: {} diagnostic={diagnostic}",
                marks.join(",")
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "review 7 failures:\n{}",
        failures.join("\n")
    );
}

#[test]
fn every_clinical_evidence_reader_reports_a_malformed_row() {
    let scratch = Scratch(std::env::temp_dir().join(format!("og-review8-{}", std::process::id())));
    let mut failures = Vec::new();
    let interval_header = "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\n";
    let dosage_header = "locus\tstatus\tcopies\testimate\treason\treading\n";
    let parascopy_header =
        "chrom\tstart\tend\tagCN\tagCN_filter\tagCN_qual\tpsCN\tpsCN_qual\tpsCN_filter\n";
    for (case, file, before, bad_row) in [
        (
            "bypass-hba-malformed-row",
            "paralogs/S_hba_copy_number.tsv",
            "metric\tvalue\nstatus\tcalled\nalpha_globin_genes\t4\n",
            "truncated metric\n",
        ),
        (
            "bypass-cyp21a2-malformed-row",
            "paralogs/S_cyp21a2_psv.tsv",
            "metric\tvalue\nstatus\tcalled\n",
            "truncated metric\n",
        ),
        (
            "bypass-sample-vcf-short-row",
            "vcf/S.vcf.gz",
            HEADER,
            "chr1\t45331800\t.\tA\n",
        ),
        (
            "bypass-pass-vcf-other-site-short-row",
            "clinvar/S_pass.vcf.gz",
            "",
            "chr1\t45331800\t.\tA\n",
        ),
        (
            "bypass-indexcov-other-sample-bad-row",
            "indexcov/indexcov-indexcov.ped",
            "#sample_id\tsex\tCNchrX\tCNchrY\nS\t2\t2\t0\n",
            "OTHER\t2\n",
        ),
        (
            "bypass-par-non-x-bad-row",
            "par_grch38.bed",
            include_str!("../../../../assets/par_grch38.bed"),
            "chrY\tbad-coordinate\t99999999\n",
        ),
        (
            "manta-invalid-row",
            "manta/diploidSV.vcf.gz",
            HEADER,
            "chr1\t45331800\t.\tA\n",
        ),
        (
            "cnvpytor-invalid-row",
            "cnvpytor/S_cnvs.txt",
            "",
            "deletion chr1:unknown-100 1\n",
        ),
        (
            "mocha-calls-invalid-row",
            "mosaic/S_mocha.tsv",
            "chrom\tstart\tend\n",
            "chr1\tnot-a-coordinate\t45331810\n",
        ),
        (
            "mocha-summary-invalid-row",
            "mosaic/S_mocha_summary.tsv",
            "metric\tvalue\nstatus\tassessed\n",
            "truncated metric\n",
        ),
        (
            "cn-intervals-invalid-row",
            "paralogs/S_cn_intervals.tsv",
            interval_header,
            "truncated locus\n",
        ),
        (
            "cn-dosage-invalid-row",
            "paralogs/S_cn_dosage.tsv",
            dosage_header,
            "truncated locus\n",
        ),
        (
            "parascopy-invalid-row",
            "paralogs/S_smn_copy_number.tsv",
            parascopy_header,
            "chr5\tbad-coordinate\t70953099\t4\tPASS\t50\t2,2\t50,50\tPASS\n",
        ),
    ] {
        for malformed in [false, true] {
            let root = scratch
                .0
                .join(case)
                .join(if malformed { "bad" } else { "good" });
            let locus = if matches!(
                case,
                "bypass-indexcov-other-sample-bad-row" | "bypass-par-non-x-bad-row"
            ) {
                "X2"
            } else {
                "Auto"
            };
            let mut input = fixture(&root, locus, "OwnTrans");
            let mut content = if case == "bypass-pass-vcf-other-site-short-row" {
                fs::read_to_string(root.join("clinvar/S_clinvar_hits.vcf")).unwrap()
            } else {
                before.to_owned()
            };
            if malformed {
                content.push_str(bad_row);
            }
            match case {
                "bypass-pass-vcf-other-site-short-row" => indexed(&root.join(file), &content),
                "bypass-par-non-x-bad-row" => {
                    test_assets(&mut input, &root, file);
                    put(Path::new(&input.assets), file, &content);
                }
                "mocha-calls-invalid-row" => {
                    put(
                        &root,
                        "mosaic/S_mocha_summary.tsv",
                        "metric\tvalue\nstatus\tassessed\n",
                    );
                    put(&root, file, &content);
                }
                "mocha-summary-invalid-row" => {
                    put(&root, "mosaic/S_mocha.tsv", "chrom\tstart\tend\n");
                    put(&root, file, &content);
                }
                _ => put(&root, file, &content),
            }
            let value = post::collect(&input).unwrap();
            let views = observe(&value, true);
            let marks = views.each_ref().map(|text| mark(text));
            let name = Path::new(file).file_name().unwrap().to_str().unwrap();
            let diagnostic = views
                .iter()
                .all(|v| v.contains(name) && v.contains("malformed row"));
            println!(
                "R8\t{case}\t{malformed}\t{}\tdiagnostic={diagnostic}",
                marks.join(",")
            );
            let want = if malformed { "unclear+phase" } else { "two" };
            if marks != [want; 6] || diagnostic != malformed {
                failures.push(format!(
                    "{case}/{malformed}: {} diagnostic={diagnostic}",
                    marks.join(",")
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn extra_phase_extra_column() {
    let scratch =
        Scratch(std::env::temp_dir().join(format!("og-extra-phase-{}", std::process::id())));
    let input = fixture(&scratch.0, "Auto", "OwnTrans");
    let file = "slivar/S_compound_het_pairs.tsv";
    let pairs = fs::read_to_string(scratch.0.join(file)).unwrap();
    put(
        &scratch.0,
        file,
        &format!("{}\tEXTRA_GARBAGE\n", pairs.trim_end_matches('\n')),
    );

    let summary = post::collect(&input).unwrap();
    let views = observe(&summary, true);
    let outcomes = views.each_ref().map(|v| mark(v));
    let diagnostics = views
        .each_ref()
        .map(|v| v.contains(file) && v.contains("malformed row"));
    println!("extra-phase-extra-column: {outcomes:?}, diagnostics={diagnostics:?}");
    assert_eq!(outcomes, ["unclear+phase"; 6]);
    assert_eq!(diagnostics, [true; 6]);
}
