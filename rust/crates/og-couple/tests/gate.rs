//! Synthetic release-gate regressions for condition and input evidence.

mod common;

use common::{Dir, by_gene, cell, og, read, repo};

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
const PED: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n";

fn vcf(samples: &str, records: &str) -> String {
    format!("##fileformat=VCFv4.2\n{COLUMNS}\t{samples}\n{records}")
}

fn run(t: &Dir, a: &str, b: &str, opts: &[&str]) -> (u8, String) {
    let ped = t.put("ped.tsv", PED);
    let a = format!("A={}", t.put("a.vcf", a));
    let b = format!("B={}", t.put("b.vcf", b));
    let genes = repo("assets/carrier_genes.tsv");
    let out = t.path("out");
    let mut args = vec![
        "--pedigree",
        &ped,
        "--genes",
        &genes,
        "--clinvar",
        &a,
        "--clinvar",
        &b,
        "--out-dir",
        &out,
    ];
    args.extend_from_slice(opts);
    og("screen", &args)
}

fn hit(site: &str, gene: &str, condition: &str, genotype: &str) -> String {
    format!(
        "{site}\t.\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNDN={condition}\tGT:GQ:DP\t{genotype}\n"
    )
}

#[test]
fn a1_conditions_and_modes_do_not_follow_the_gene_symbol() {
    let t = Dir::new("gate-a1");
    let dominant = hit(
        "chr13\t20189359\t17011\tG\tA",
        "GJB2",
        "Palmoplantar_keratoderma_with_deafness",
        "0/1:60:30",
    );
    let recessive = hit(
        "chr13\t20189500\t.\tAG\tA",
        "GJB2",
        "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290",
        "0/1:60:30",
    );
    let vhl = hit(
        "chr3\t10149921\t2232\tC\tT",
        "VHL",
        "Chuvash_erythrocytosis",
        "0/1:60:30",
    );
    let a = vcf("A", &(dominant.clone() + &vhl));
    for b in [vcf("B", ""), vcf("B", &recessive)] {
        let (rc, log) = run(&t, &a, &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(
            cell(&rows, "GJB2", "offspring_risk"),
            "condition-specific review"
        );
        assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".");
        assert!(cell(&rows, "VHL", "findings_a").contains("10149921"));
        assert!(!cell(&rows, "VHL", "explanation").contains("dominant"));
    }
    let projected = dominant.replace(
        "Palmoplantar_keratoderma_with_deafness",
        "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290",
    );
    let (rc, log) = run(&t, &vcf("A", &projected), &vcf("B", &recessive), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".");

    let (rc, log) = run(&t, &vcf("A", &recessive), &vcf("B", &recessive), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GJB2", "genotype_model"), "ar_het_cross");
    assert!(cell(&rows, "GJB2", "offspring_risk").contains("inherit both changes (conditional)"));
}

#[test]
fn a2_a_nested_exon_belongs_only_to_its_named_gene() {
    let t = Dir::new("gate-a2");
    let a = vcf("A", "");
    let chat = hit(
        "chr10\t49640170\t.\tA\tG",
        "CHAT",
        "CHAT-related_disorder",
        "0/1:60:30",
    );
    let b = vcf("B", &chat);
    let nested = "chr10\t49611000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=49611100\tGT\t0/1\n";
    let host = "chr10\t49640000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=49640100\tGT\t0/1\n";
    let exons = t.put(
        "exons.bed",
        "chr10\t49611000\t49611100\tSLC18A3\nchr10\t49640000\t49640100\tCHAT\n",
    );
    for (record, result, finding) in [
        (nested, "one_partner", "."),
        (host, "shared", "Delly candidate"),
    ] {
        let delly = format!("A={}", t.put("delly.vcf", &vcf("A", record)));
        let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &exons]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CHAT", "result"), result);
        assert!(cell(&rows, "CHAT", "findings_a").contains(finding));
        assert_eq!(cell(&rows, "CHAT", "genotype_model"), ".");
        if result == "one_partner" {
            assert_eq!(cell(&rows, "CHAT", "findings_a"), ".");
            assert!(rows.contains_key("SLC18A3"));
        }
    }
    let partial = t.put(
        "partial.bed",
        "chr10\t49611000\t49611100\tSLC18A3\nchr10\t49640000\t49640100\t.\n",
    );
    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", host)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &partial]);
    assert_eq!(rc, 0, "{log}");
    let report = read(&t.path("out/couple_A_B.md"));
    assert!(
        report.contains("exons with missing gene names are unassessed"),
        "{report}"
    );
    assert!(!report.contains("0 over exons of listed genes"), "{report}");

    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", nested)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &partial]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "SLC18A3", "findings_a").contains("Delly candidate"));
    let legacy = t.put("legacy.bed", "chr10\t49611000\t49611100\n");
    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", nested)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &legacy]);
    assert_eq!(rc, 0, "{log}");
    assert!(
        read(&t.path("out/couple_A_B.md")).contains("not assessed (exon BED lacks gene names)")
    );
}

#[test]
fn a3_only_supported_calls_enable_the_genotype_chart() {
    let t = Dir::new("gate-a3");
    let cftr = |gt| hit("chr7\t117500000\t.\tA\tG", "CFTR", "Cystic_fibrosis", gt);
    let good = cftr("0/1:60:30");
    let weak = cftr("0/1:12:30");
    let joined = good.replacen(
        "GENEINFO=",
        "PGP_JOINED_FROM=chr7:117500000:A:G|chr7:117500003:T:C;GENEINFO=",
        1,
    );
    for (variants, model) in [
        (good.clone(), "ar_het_cross"),
        (weak, "."),
        (joined, "."),
        (good.clone() + &good, "."),
    ] {
        let (rc, log) = run(&t, &vcf("A", &variants), &vcf("B", &good), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CFTR", "genotype_model"), model);
        assert_ne!(cell(&rows, "CFTR", "findings_a"), ".");
        assert!(!cell(&rows, "CFTR", "explanation").contains("affected"));
    }

    let hypomorph = hit(
        "chr9\t34649445\t.\tA\tG",
        "GALT",
        "Galactosemia",
        "0/1:60:30",
    );
    let galt = hit(
        "chr9\t34650000\t.\tA\tC",
        "GALT",
        "Galactosemia",
        "0/1:60:30",
    );
    let (rc, log) = run(&t, &vcf("A", &hypomorph), &vcf("B", &galt), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GALT", "genotype_model"), ".");
    assert!(cell(&rows, "GALT", "explanation").contains("low-function allele"));

    // The live consumer must not infer the chart from an older numeric risk string.
    let js = read(&repo("assets/live/family-page.js"));
    assert!(js.contains("fourChildren(r.genotype_model)"));
    assert!(js.contains("of inheriting both changes"));
    assert!(!js.contains("1 in 4 affected"));
}

#[test]
fn a4_pcdh19_follows_female_limited_inheritance() {
    let t = Dir::new("gate-a4");
    let pcdh19 = |gt| {
        hit(
            "chrX\t100300000\t.\tA\tG",
            "PCDH19",
            "PCDH19_clustering_epilepsy",
            gt,
        )
    };
    let mecp2 = hit(
        "chrX\t154030000\t.\tA\tG",
        "MECP2",
        "Rett_syndrome",
        "0/1:60:30",
    );
    let (rc, log) = run(
        &t,
        &vcf("A", &(pcdh19("0/1:60:30") + &mecp2)),
        &vcf("B", ""),
        &[],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    let maternal = cell(&rows, "PCDH19", "explanation");
    assert!(
        maternal.contains("1 in 2 chance")
            && maternal.contains("hemizygous males are usually spared")
    );
    assert!(
        cell(&rows, "MECP2", "explanation")
            .contains("a daughter or a son who inherits it can be affected")
    );

    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", &pcdh19("1:60:30")), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(
        cell(&rows, "PCDH19", "offspring_risk"),
        "B: every daughter inherits"
    );
    assert!(cell(&rows, "PCDH19", "explanation").contains("Sons inherit the paternal Y"));
}

#[test]
fn a5_fmr1_reports_repeat_bands_and_transmission_separately() {
    let t = Dir::new("gate-a5");
    let repeats = |sample, call| {
        vcf(
            sample,
            &format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{call}\n"),
        )
    };
    let a = vcf("A", "");
    let b = vcf("B", "");
    let father = format!("B={}", t.put("father.vcf", &repeats("B", "60:59-61")));
    for (call, needle) in [
        ("30/55:29-31/55-57", "1 in 2 chance of inheriting"),
        (
            "60/220:59-61/210-230",
            "one of the two expanded maternal alleles",
        ),
        ("30/198:29-31/192-208", "transmission unresolved"),
        ("30/31:29-31/59-61", "transmission unresolved"),
    ] {
        let mother = format!("A={}", t.put("mother.vcf", &repeats("A", call)));
        let (rc, log) = run(&t, &a, &b, &["--eh", &mother, "--eh", &father]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        let finding = cell(&rows, "FMR1", "findings_a");
        let why = cell(&rows, "FMR1", "explanation");
        let risk = cell(&rows, "FMR1", "offspring_risk");
        assert_eq!(cell(&rows, "FMR1", "inheritance"), "X-repeat");
        assert!(why.contains(needle) || risk.contains(needle));
        assert!(why.contains("paternal premutation"));
        assert!(!risk.contains("sons 1 in 2") && !risk.contains("daughters 1 in 2"));
        if call.starts_with("60") {
            assert!(finding.contains("60 CGG (59–61, premutation range)"));
            assert!(finding.contains("220 CGG (210–230, full mutation range)"));
        }
        if call.contains("198") {
            assert!(finding.contains("unresolved repeat band"));
        }
        if call.starts_with("30/31") {
            assert!(finding.contains("reported interval 59–61 conflicts with the estimate"));
        }
    }
}

#[test]
fn cyp21a2_q318x_clinvar_signal_needs_copy_assignment() {
    let t = Dir::new("gate-cyp21a2");
    let condition = "Congenital_adrenal_hyperplasia_due_to_21-hydroxylase_deficiency";
    let q318x = hit(
        "chr6\t32040421\t12169\tC\tT",
        "CYP21A2",
        condition,
        "0/1:60:40",
    );
    let independent_a = hit("chr6\t32040380\t.\tA\tG", "CYP21A2", condition, "0/1:60:40");
    let b = vcf(
        "B",
        &hit("chr6\t32040390\t.\tC\tA", "CYP21A2", condition, "0/1:60:40"),
    );
    let a = vcf("A", &q318x);
    let table = |modules, copies| {
        format!(
            "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t{copies}\nmodule_total\t{modules}\n\
             expected_total\t4\nfinding\tconversion\nconversion_sites\tPSV_Q318X\n"
        )
    };
    let duplicated = format!("A={}", t.put("duplicated.tsv", &table(5, 2)));
    let ordinary = format!("A={}", t.put("ordinary.tsv", &table(4, 1)));
    let result = |a: &str, opts: &[&str]| {
        let (rc, log) = run(&t, a, &b, opts);
        assert_eq!(rc, 0, "{log}");
        (
            by_gene(&t.path("out/couple_A_B.tsv")),
            read(&t.path("out/couple_A_B.md")),
        )
    };
    let array = a.replacen("#CHROM", "##source=OwnGenome-chip-to-vcf\n#CHROM", 1);
    let no_quality = a.replace("GT:GQ:DP\t0/1:60:40", "GT\t0/1");
    for (clinvar, opts, hold) in [
        (&a, &[][..], ""),
        (&a, &["--cyp21a2", duplicated.as_str()][..], ""),
        (
            &array,
            &[][..],
            ". Genotyping array call. Confirm with clinical testing",
        ),
        (
            &no_quality,
            &[][..],
            ". No genotype quality or read depth. Confirm with clinical testing",
        ),
    ] {
        let (rows, report) = result(clinvar, opts);
        assert_eq!(cell(&rows, "CYP21A2", "result"), "one_partner");
        assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), ".");
        assert_eq!(cell(&rows, "CYP21A2", "findings_a"), ".");
        assert!(cell(&rows, "CYP21A2", "findings_b").contains("32040390"));
        let note = format!("Carrier status requires CYP21A2 copy assignment{hold}.");
        assert!(
            report
                .lines()
                .any(|line| line.contains("Q318X") && line.ends_with(&note)),
            "Expected {note:?} in {report}"
        );
        if !opts.is_empty() {
            assert!(report.contains("5 RCCX modules (4 expected)"));
        }
    }

    let (rows, _) = result(&a, &["--cyp21a2", &ordinary]);
    assert_eq!(cell(&rows, "CYP21A2", "result"), "shared");
    assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), ".");
    assert!(cell(&rows, "CYP21A2", "findings_a").contains("PSV sites"));

    let held_q318x = q318x.replacen(";CLNSIG=", ";PGP_OWNGENOME_ARRAY;CLNSIG=", 1);
    for (row, model, risk, hold) in [
        (
            &q318x,
            "ar_het_cross",
            "1 in 4 inherit both changes (conditional)",
            "",
        ),
        (
            &held_q318x,
            ".",
            "condition-specific review",
            ". Genotyping array call. Confirm with clinical testing",
        ),
    ] {
        let independently_positive = vcf("A", &format!("{row}{independent_a}"));
        let (rows, report) = result(&independently_positive, &["--cyp21a2", &duplicated]);
        assert_eq!(cell(&rows, "CYP21A2", "result"), "shared");
        assert!(cell(&rows, "CYP21A2", "findings_a").contains("32040380"));
        assert!(!cell(&rows, "CYP21A2", "findings_a").contains("32040421"));
        assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), model, "{hold}");
        assert_eq!(cell(&rows, "CYP21A2", "offspring_risk"), risk, "{hold}");
        let note = format!("Carrier status requires CYP21A2 copy assignment{hold}.");
        assert!(report.contains(&note), "{report}");
    }
}

#[test]
fn fmr1_requires_expansion_evidence_and_words_full_mutations_separately() {
    let t = Dir::new("gate-fmr1-bands");
    let repeats = |sample, filter, call| {
        vcf(
            sample,
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\t{filter}\tVARID=FMR1\tREPCN:REPCI\t{call}\n"
            ),
        )
    };
    let a = vcf("A", "");
    let b = vcf("B", "");
    let mother = |filter, call| {
        format!(
            "A={}",
            t.put("mother.vcf", &repeats("A_sorted", filter, call))
        )
    };
    let am = mother("LowDepth", "30/31:29-31/.");
    let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
    assert_eq!(rc, 0, "{log}");
    assert!(!by_gene(&t.path("out/couple_A_B.tsv")).contains_key("FMR1"));

    let am = mother("LowDepth", "30/54:29-31/53-55");
    let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "FMR1", "offspring_risk").contains("transmission unresolved"));

    let am = mother("PASS", "30/220:29-31/210-230");
    let bf = format!(
        "B={}",
        t.put(
            "father.vcf",
            &repeats("aligned_father", "PASS", "220:210-230")
        )
    );
    let (rc, log) = run(&t, &a, &b, &["--eh", &am, "--eh", &bf]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    let why = cell(&rows, "FMR1", "explanation");
    assert!(why.contains("maternally inherited full mutation"));
    assert!(why.contains("paternal full-mutation-range"));
    assert!(!why.contains("premutation"));
}

#[test]
fn a6_validates_completion_and_chooses_the_named_sample() {
    let b = vcf("B", "");
    let rec = hit(
        "chr7\t117500000\t.\tA\tG",
        "CFTR",
        "Cystic_fibrosis",
        "0/0:60:30\t0/1:60:30",
    );
    for (i, a) in [
        String::new(),
        "##fileformat=VCFv4.2\n".to_owned(),
        vcf("B", ""),
        vcf("A", "chr7\t117500000\n"),
        vcf("A", "").trim_end().to_owned(),
        vcf("A", "").replace("#CHROM", "##PGP_CLINVAR_HIT_COUNT=1\n#CHROM"),
    ]
    .iter()
    .enumerate()
    {
        let t = Dir::new(&format!("gate-a6-invalid-{i}"));
        let (rc, log) = run(&t, a, &b, &[]);
        assert_eq!(rc, 2, "{log}");
        assert!(log.contains("VCF for A not assessed"), "{log}");
        if i == 2 {
            assert!(log.contains("bcftools reheader"), "{log}");
        }
        assert!(read(&t.path("out/couple_A_B.tsv")).is_empty());
    }
    let reversed = rec.replace("0/0:60:30\t0/1:60:30", "0/1:60:30\t0/0:60:30");
    for (name, samples, record) in [
        ("a-first", "A\tother", &reversed),
        ("a-second", "other\tA", &rec),
    ] {
        let t = Dir::new(&format!("gate-a6-valid-{name}"));
        let (rc, log) = run(&t, &vcf(samples, record), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert!(rows.contains_key("CFTR"), "{name}: {rows:?}");
        assert!(read(&t.path("out/couple_A_B.md")).contains("| B | 0 / 0 |"));
    }

    let t = Dir::new("gate-a6-other-sample-only");
    let (rc, log) = run(&t, &vcf("A\tother", &rec), &b, &[]);
    assert_eq!(rc, 0, "{log}");
    assert!(!by_gene(&t.path("out/couple_A_B.tsv")).contains_key("CFTR"));

    let padded = rec.replacen("0/0:60:30", "00/00:60:30", 1);
    let (rc, log) = run(&t, &vcf("A\tother", &padded), &b, &[]);
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("invalid GT"), "{log}");
    assert!(read(&t.path("out/couple_A_B.tsv")).is_empty());
}

#[test]
fn lower_case_q318x_still_needs_copy_assignment() {
    let t = Dir::new("gate-q318x-case");
    let condition = "Congenital_adrenal_hyperplasia_due_to_21-hydroxylase_deficiency";
    let b = vcf(
        "B",
        &hit("chr6\t32040390\t.\tC\tA", "CYP21A2", condition, "0/1:60:40"),
    );
    for alleles in ["C\tT", "c\tt"] {
        let row = hit(
            &format!("chr6\t32040421\t.\t{alleles}"),
            "CYP21A2",
            condition,
            "0/1:60:40",
        );
        let (rc, log) = run(&t, &vcf("A", &row), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CYP21A2", "findings_a"), ".", "{alleles}");
        assert_eq!(cell(&rows, "CYP21A2", "result"), "one_partner");
    }
}

#[test]
fn lower_case_gjb2_mixed_condition_cannot_model_inheritance() {
    let t = Dir::new("gate-r75w-case");
    let condition = "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290";
    let b = vcf(
        "B",
        &hit("chr13\t20189500\t.\tAG\tA", "GJB2", condition, "0/1:60:30"),
    );
    for alleles in ["G\tA", "g\ta"] {
        let row = hit(
            &format!("chr13\t20189359\t.\t{alleles}"),
            "GJB2",
            condition,
            "0/1:60:30",
        );
        let (rc, log) = run(&t, &vcf("A", &row), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert!(cell(&rows, "GJB2", "findings_a").contains("20189359"));
        assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".", "{alleles}");
    }
}

#[test]
fn fmr1_interval_count_mismatch_is_unresolved_in_the_report() {
    let t = Dir::new("gate-fmr1-interval-count");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let (first_count, second_count) = (30, 60);
    for (intervals, assessed) in [
        ("29-31/59-61", "1 expanded"),
        ("29-31/59-61/210-230", "0 expanded, 1 unresolved"),
    ] {
        let eh = vcf(
            "A",
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{first_count}/{second_count}:{intervals}\n"
            ),
        );
        let am = format!("A={}", t.put("mother.vcf", &eh));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(report.contains(assessed), "{intervals}: {report}");
    }
}

#[test]
fn a_surplus_fmr1_interval_keeps_unresolved_expansion_evidence() {
    let t = Dir::new("gate-fmr1-surplus-interval");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let count = 30;
    for (bound, expected) in [(40, "0 expanded"), (60, "0 expanded, 1 unresolved")] {
        let eh = vcf(
            "A",
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{count}:29-31/{}-{}\n",
                bound - 1,
                bound + 1,
            ),
        );
        let am = format!("A={}", t.put("mother.vcf", &eh));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(report.contains(expected), "{bound}: {report}");
        if bound < 55 {
            assert!(!report.contains("1 unresolved"), "{report}");
        }
    }
}

#[test]
fn shared_findings_heading_distinguishes_x_linked_genes() {
    let t = Dir::new("gate-shared-heading");
    let otc = |gt| {
        hit(
            "chrX\t12900100\t.\tC\tT",
            "OTC",
            "Ornithine_transcarbamylase_deficiency",
            gt,
        )
    };
    let (rc, log) = run(
        &t,
        &vcf("A", &otc("0/1:60:30")),
        &vcf("B", &otc("1:60:30")),
        &[],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "OTC", "result"), "x_linked");
    let report = read(&t.path("out/couple_A_B.md"));
    assert!(
        report.contains("## Shared findings in non-X-linked genes"),
        "{report}"
    );
    assert!(report.contains("No listed non-X-linked gene has findings in both partners."));
    assert!(report.contains("## X-linked findings"));
}

#[test]
fn failed_direct_rerun_removes_prior_outputs_for_the_pair() {
    let t = Dir::new("gate-failed-rerun");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let (rc, log) = run(&t, &a, &b, &[]);
    assert_eq!(rc, 0, "{log}");
    let outputs = [
        "couple_A_B.tsv",
        "couple_A_B.md",
        "A_couple_carrier.tsv",
        "B_couple_carrier.tsv",
    ];
    for output in outputs {
        assert!(
            std::path::Path::new(&t.path(&format!("out/{output}"))).is_file(),
            "{output}"
        );
    }
    assert!(read(&t.path("out/A_couple_carrier.tsv")).contains("genotype_model"));
    t.put("out/couple_C_D.tsv", "unrelated");
    let (rc, log) = run(&t, "##fileformat=VCFv4.2\n", &b, &[]);
    assert_eq!(rc, 2, "{log}");
    for output in outputs {
        assert!(
            !std::path::Path::new(&t.path(&format!("out/{output}"))).exists(),
            "{output}"
        );
    }
    assert_eq!(read(&t.path("out/couple_C_D.tsv")), "unrelated");
    assert!(
        log.contains("Discarded previous couple carrier reports"),
        "{log}"
    );
}

#[test]
fn cleanup_preserves_an_unrelated_pair_report_with_a_partner_copy_name() {
    let t = Dir::new("gate-colliding-copy");
    let old_ped = t.put(
        "prior.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tcouple_carrier\ncouple_carrier\tmale\t.\t.\tA\n",
    );
    let out = t.path("out");
    let genes = repo("assets/carrier_genes.tsv");
    let record = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let a = format!("A={}", t.put("a.vcf", &vcf("A", &record)));
    let b = format!(
        "couple_carrier={}",
        t.put("partner.vcf", &vcf("couple_carrier", ""))
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &old_ped,
            "--genes",
            &genes,
            "--out-dir",
            &out,
            "--clinvar",
            &a,
            "--clinvar",
            &b,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let existing = t.path("out/couple_A_couple_carrier.tsv");
    let prior = read(&existing);
    assert!(prior.contains("CFTR"), "{prior}");

    let pedigree = t.put(
        "next.tsv",
        "sample\tsex\tfather\tmother\tpartner\nB\tfemale\t.\t.\tcouple_A\ncouple_A\tmale\t.\t.\tB\n",
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &pedigree,
            "--genes",
            &genes,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(
        std::fs::read_to_string(&existing).ok().as_deref(),
        Some(prior.as_str()),
        "{log}"
    );
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("belongs to another couple"), "{log}");
}

#[test]
fn a_blocked_removal_still_invalidates_independent_reports() {
    let t = Dir::new("gate-partial-cleanup");
    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", ""), &[]);
    assert_eq!(rc, 0, "{log}");
    let blocked = t.path("out/couple_A_B.md");
    std::fs::remove_file(&blocked).unwrap();
    std::fs::create_dir(&blocked).unwrap();
    t.put("out/couple_C_D.tsv", "old couple table");
    let ped = t.put(
        "two-pairs.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\nC\tfemale\t.\t.\tD\nD\tmale\t.\t.\tC\n",
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &repo("assets/carrier_genes.tsv"),
            "--out-dir",
            &t.path("out"),
        ],
    );
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("couple_A_B.md"), "{log}");
    for old in [
        "A_couple_carrier.tsv",
        "B_couple_carrier.tsv",
        "couple_C_D.tsv",
    ] {
        assert!(
            !std::path::Path::new(&t.path(&format!("out/{old}"))).exists(),
            "{old} survived"
        );
    }
}

#[test]
fn vcf_44_allows_a_leading_phase_separator_but_not_an_empty_allele() {
    let t = Dir::new("gate-leading-phase");
    let allele = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let old = vcf("A", &allele.replace("0/1", "|0/1"));
    let phased = old.replace("VCFv4.2", "VCFv4.4");
    let b = vcf("B", &allele);
    let (rc, log) = run(&t, &old, &b, &[]);
    assert_eq!(rc, 2, "{log}");
    let (rc, log) = run(&t, &phased.replace("|0/1", "|0//1"), &b, &[]);
    assert_eq!(rc, 2, "{log}");
    let (rc, log) = run(&t, &phased, &b, &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "CFTR", "genotype_model"), "ar_het_cross");
}

#[test]
fn failed_sample_filter_keeps_the_finding_out_of_the_model() {
    let t = Dir::new("gate-sample-filter");
    let allele = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let b = vcf("B", &allele);
    for (filter, model) in [
        ("PASS", "ar_het_cross"),
        (".", "ar_het_cross"),
        ("LowQual", "."),
    ] {
        let with_filter = allele.replace(
            "GT:GQ:DP\t0/1:60:30",
            &format!("GT:GQ:DP:FT\t0/1:60:30:{filter}"),
        );
        let (rc, log) = run(&t, &vcf("A", &with_filter), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CFTR", "genotype_model"), model, "{filter}");
        assert!(cell(&rows, "CFTR", "findings_a").contains("117300004"));
    }
}

#[test]
fn an_id_cannot_model_a_conflicting_disease_name() {
    let t = Dir::new("gate-name-id-conflict");
    let make = |condition| hit("chr13\t20189500\t.\tAG\tA", "GJB2", condition, "0/1:60:30");
    let known = make("Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290");
    let conflict = make("Palmoplantar_keratoderma_with_deafness;CLNDISDB=OMIM:220290");
    for (allele, model) in [(&known, "ar_het_cross"), (&conflict, ".")] {
        let (rc, log) = run(&t, &vcf("A", allele), &vcf("B", &known), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "GJB2", "genotype_model"), model);
    }
}

#[test]
fn fmr1_interval_without_an_estimate_stays_visible() {
    let t = Dir::new("gate-fmr1-interval-only");
    let (lower, upper) = (59, 61);
    let genotype = "0/1";
    let rows = format!(
        "chrX\t147912051\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tGT:REPCI\t{genotype}:{lower}-{upper}\n"
    );
    let eh = format!("A={}", t.put("interval.vcf", &vcf("A", &rows)));
    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", ""), &["--eh", &eh]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "FMR1", "findings_a").contains("59–61"));
    assert!(cell(&rows, "FMR1", "offspring_risk").contains("unresolved"));
}

#[test]
fn a_zero_findings_pair_can_repeat_and_a_colliding_pair_is_preserved() {
    let t = Dir::new("gate-pair-ownership");
    let genes = repo("assets/carrier_genes.tsv");
    let out = t.path("out");
    let run_pair = |left: &str, right: &str, valid: bool| {
        let ped = t.put("pair.tsv", &format!(
            "sample\tsex\tfather\tmother\tpartner\n{left}\tfemale\t.\t.\t{right}\n{right}\tmale\t.\t.\t{left}\n"
        ));
        let left_vcf = if valid {
            vcf(left, "")
        } else {
            "bad VCF\n".to_owned()
        };
        let a = format!("{left}={}", t.put("left.vcf", &left_vcf));
        let b = format!("{right}={}", t.put("right.vcf", &vcf(right, "")));
        og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &genes,
                "--out-dir",
                &out,
                "--clinvar",
                &a,
                "--clinvar",
                &b,
            ],
        )
    };
    for _ in 0..2 {
        let (rc, log) = run_pair("A", "couple_carrier", true);
        assert_eq!(rc, 0, "{log}");
    }
    let blocked = t.path("out/A_couple_carrier.tsv");
    let extra_copy = read(&t.path("out/couple_carrier_couple_carrier.tsv"));
    std::fs::remove_file(&blocked).unwrap();
    std::fs::create_dir(&blocked).unwrap();
    let (rc, log) = run_pair("A", "couple_carrier", false);
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("A_couple_carrier.tsv"), "{log}");
    assert!(!read(&t.path("out/couple_A_couple_carrier.md")).is_empty());
    std::fs::remove_dir(&blocked).unwrap();
    t.put("out/couple_carrier_couple_carrier.tsv", &extra_copy);
    let (rc, log) = run_pair("A", "couple_carrier", true);
    assert_eq!(rc, 0, "{log}");

    let (rc, log) = run_pair("A", "B_C", true);
    assert_eq!(rc, 0, "{log}");
    let tsv = t.path("out/couple_A_B_C.tsv");
    let md = t.path("out/couple_A_B_C.md");
    let prior = [read(&tsv), read(&md)];
    let (rc, log) = run_pair("A_B", "C", false);
    assert_eq!(rc, 2, "{log}");
    assert_eq!([read(&tsv), read(&md)], prior);
    assert!(log.contains("belongs to another couple"), "{log}");
}
