//! Step 09's repeat counts as `og summary collect` reads them.
//!
//! 1. HTT 36 to 39 CAG is the reduced-penetrance range (GeneReviews:
//!    Huntington Disease). Stranger grades it with the catalog's pathogenic
//!    minimum alone, so 37 reads as plain `full_mutation` under STRchive's
//!    thresholds. A sized HTT allele in that range carries the range, its
//!    label and its citation from `assets/str_penetrance_ranges.tsv`.
//! 2. An allele whose ExpansionHunter estimate rests on in-repeat reads only
//!    (ADSP and ADFL 0, ADIR above 0) is longer than a read: it is
//!    `in_repeat`, not sized, whatever its SO field says. Its point estimate
//!    must never earn a range label.

use og_summary::collect::{Group, Input, collect};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const FMT: &str = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let p = std::env::temp_dir().join(format!(
            "og-summary-i411-str-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).display().to_string()
    }

    fn put(&self, name: &str, body: &str) {
        let p = self.0.join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// One ExpansionHunter record with Stranger's INFO fields. The counts are
/// invented.
fn rec(locus: &str, so: &str, cn: &str, ci: &str, ad: [&str; 3], st: &str) -> String {
    format!(
        "chr4\t3074877\t.\tC\t<STR40>\t.\tPASS\tEND=3074940;REPID={locus};VARID={locus};\
         STR_STATUS={st};STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\t{FMT}\t\
         0/1:{so}:{cn}:{ci}:{}:{}:{}:30.0\n",
        ad[0], ad[1], ad[2]
    )
}

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

/// The expansions section for one ExpansionHunter VCF that Stranger graded,
/// with the assets folder `assets` (`None`: one written in the scratch
/// folder, holding `table` as the penetrance table when given).
fn section(tag: &str, records: &str, assets: Option<&str>, table: Option<&str>) -> Value {
    section_with_catalog(tag, records, assets, table, None)
}

fn section_with_catalog(
    tag: &str,
    records: &str,
    assets: Option<&str>,
    table: Option<&str>,
    catalog: Option<&str>,
) -> Value {
    let d = Dir::new(tag);
    let vcf = format!("{HEAD}{records}");
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    if let Some(catalog) = catalog {
        d.put("S/expansion_hunter/S_eh_catalog.json", catalog);
    }
    d.put("assets/README", "a staged assets folder\n");
    if let Some(t) = table {
        d.put("assets/str_penetrance_ranges.tsv", t);
    }
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: assets.map_or_else(|| d.path("assets"), str::to_owned),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    at(&v, &["sections", "expansions"]).clone()
}

/// The expansions section's loci by name, with the repository's assets.
fn loci(tag: &str, records: &str) -> Vec<(String, Value)> {
    named_loci(&section(tag, records, Some(ASSETS), None))
}

fn named_loci(sec: &Value) -> Vec<(String, Value)> {
    assert_eq!(at(sec, &["state"]), &Value::Str("ok".into()), "{sec:?}");
    match at(sec, &["data", "loci"]) {
        Value::Array(xs) => xs
            .iter()
            .map(|x| (text(at(x, &["locus"])).to_owned(), x.clone()))
            .collect(),
        other => panic!("loci: {other:?}"),
    }
}

fn locus<'a>(ls: &'a [(String, Value)], name: &str) -> &'a Value {
    &ls.iter()
        .find(|(k, _)| k == name)
        .unwrap_or_else(|| panic!("no {name}"))
        .1
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k).unwrap_or_else(|| panic!("no {k} in {v:?}")),
        _ => panic!("{k} of {v:?}"),
    })
}

fn get<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(k),
        _ => None,
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a text: {v:?}"),
    }
}

#[test]
fn stranger_normal_requires_a_called_genotype_and_repeat_counts() {
    let reference = rec(
        "HTT",
        "SPANNING/SPANNING",
        "19/19",
        "19-19/19-19",
        ["12/12", "0/0", "0/0"],
        "normal",
    )
    .replace("<STR40>", ".")
    .replace("\t0/1:", "\t0/0:");
    let called = loci("called-hom-ref", &reference);
    assert_eq!(text(at(locus(&called, "HTT"), &["status"])), "normal");
    for gt in ["./.", "0/."] {
        let uncalled = reference.replace("\t0/0:", &format!("\t{gt}:"));
        let ls = loci(&format!("no-gt-{}", gt.replace('/', "_")), &uncalled);
        let row = locus(&ls, "HTT");
        assert_eq!(text(at(row, &["sizing"])), "no_call");
        assert_eq!(text(at(row, &["status"])), "");
        assert_eq!(text(at(row, &["repeat_count"])), ".");
    }
    let no_counts = reference.replace(":19/19:", ":.:");
    let ls = loci("no-counts", &no_counts);
    assert_eq!(text(at(locus(&ls, "HTT"), &["status"])), "");
    let no_gt_field = reference
        .replace(FMT, FMT.trim_start_matches("GT:"))
        .replace("\t0/0:", "\t");
    let ls = loci("no-gt-field", &no_gt_field);
    assert_eq!(text(at(locus(&ls, "HTT"), &["sizing"])), "no_call");
    for (gt, cn, ci) in [
        ("0/1", "19/40", "19-19/40-40"),
        ("1/1", "40/40", "40-40/40-40"),
    ] {
        let call = rec(
            "HTT",
            "SPANNING/SPANNING",
            cn,
            ci,
            ["12/12", "0/0", "0/0"],
            "full_mutation",
        )
        .replace("\t0/1:", &format!("\t{gt}:"));
        let ls = loci(&format!("alt-{}", gt.replace('/', "_")), &call);
        assert_eq!(text(at(locus(&ls, "HTT"), &["repeat_count"])), cn);
        assert_eq!(text(at(locus(&ls, "HTT"), &["status"])), "full_mutation");
    }
}

/// Synthetic counts and ExpansionHunter 5 VCF fields for the pinned
/// STRchive GRCh38 repeat intervals.
fn sca8_record(variant: &str, cn: &str, ci: &str, status: &str) -> String {
    let (pos, end, ru, bp) = match variant {
        "ATXN8OS_CTA" => (70139353, 70139383, "CTA", 30),
        "ATXN8OS" => (70139383, 70139429, "CTG", 46),
        _ => panic!("unexpected SCA8 variant {variant}"),
    };
    rec(variant, SPAN2, cn, ci, ["12/12", "0/0", "0/0"], status)
        .replace("chr4\t3074877", &format!("chr13\t{pos}"))
        .replace(
            "END=3074940;",
            &format!("END={end};RU={ru};RL={bp};REF={};", bp / 3),
        )
}

fn sca8_cta_equal() -> String {
    sca8_record("ATXN8OS_CTA", "10/10", "10-10/10-10", ".")
        .replace("<STR40>", ".")
        .replace("\t0/1:", "\t0/0:")
}

#[test]
fn sca8_uses_same_copy_combined_repeats_when_phase_is_immaterial() {
    let cta_equal = sca8_cta_equal();
    let ctg = sca8_record("ATXN8OS", "15/65", "15-15/65-65", "pre_mutation");
    let ls = loci("combined-sca8", &format!("{ctg}{cta_equal}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "review");
    assert!(text(at(row, &["clinical_note"])).contains("25/75"));
    assert_eq!(text(at(row, &["repeat_count"])), "15/65");
    assert_eq!(text(at(row, &["status"])), "pre_mutation");
    assert_eq!(
        text(at(locus(&ls, "ATXN8OS_CTA"), &["repeat_count"])),
        "10/10"
    );

    let cta_het = sca8_record("ATXN8OS_CTA", "8/16", "8-8/16-16", ".");
    let ctg_het = sca8_record("ATXN8OS", "45/60", "45-45/60-60", "full_mutation");
    let ls = loci("unphased-sca8", &format!("{cta_het}{ctg_het}"));
    let row = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(row, &["clinical_status"])), "uncertain");
    assert!(text(at(row, &["clinical_note"])).contains("do not resolve"));

    let ctg_short = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let ls = loci("usual-sca8", &format!("{cta_equal}{ctg_short}"));
    assert_eq!(
        text(at(locus(&ls, "ATXN8OS"), &["clinical_status"])),
        "normal"
    );

    // ExpansionHunter also ships a catalog with the CTG boundary one base
    // earlier. Keep existing chromosome spelling and locus aliases.
    let bundled = format!("{cta_equal}{ctg_short}")
        .replace("END=70139429;RU=CTG;RL=46;", "END=70139428;RU=CTG;RL=45;")
        .replace("chr13", "13");
    let shared_repid = bundled.replace("REPID=ATXN8OS_CTA;", "REPID=ATXN8OS;");
    let ls = loci("bundled-sca8", &bundled);
    let alias = loci("shared-repid-sca8", &shared_repid);
    for ls in [&ls, &alias] {
        let row = locus(ls, "ATXN8OS");
        assert_eq!(text(at(row, &["clinical_status"])), "normal");
        assert!(text(at(row, &["clinical_note"])).contains("25/30"));
    }
}

#[test]
fn sca8_leaves_measurements_separate_when_component_identity_is_unverified() {
    let cta = sca8_cta_equal();
    let ctg = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let abnormal_ctg = ctg.replace("STR_STATUS=normal", "STR_STATUS=pre_mutation");
    let cases = [
        (
            "cta-pos",
            cta.replace("chr13\t70139353", "chr13\t70139354"),
            ctg.clone(),
        ),
        (
            "cta-end",
            cta.replace("END=70139383", "END=70139386"),
            ctg.clone(),
        ),
        ("cta-ru", cta.replace("RU=CTA", "RU=CTG"), ctg.clone()),
        (
            "ctg-pos",
            cta.clone(),
            ctg.replace("chr13\t70139383", "chr13\t70139384"),
        ),
        (
            "ctg-end",
            cta.clone(),
            ctg.replace("END=70139429", "END=70139430"),
        ),
        (
            "ctg-ru",
            cta.clone(),
            abnormal_ctg.replace("RU=CTG", "RU=CTA"),
        ),
        ("missing-ru", cta, ctg.replace("RU=CTG;", "")),
    ];
    let statuses = cases.map(|(tag, cta, ctg)| {
        let ls = loci(tag, &format!("{cta}{ctg}"));
        let row = locus(&ls, "ATXN8OS");
        assert_eq!(text(at(row, &["repeat_count"])), "15/20", "{tag}");
        assert_eq!(
            text(at(locus(&ls, "ATXN8OS_CTA"), &["repeat_count"])),
            "10/10",
            "{tag}"
        );
        let note = text(at(row, &["clinical_note"]));
        (
            tag,
            text(at(row, &["clinical_status"])).to_owned(),
            note.contains("against the GRCh38 catalog"),
        )
    });
    assert!(
        statuses
            .iter()
            .all(|(_, status, explains)| status == "not_graded" && *explains),
        "{statuses:?}"
    );
}

#[test]
fn sca8_does_not_grade_a_named_extra_catalog_spoof() {
    // This custom catalog lacks the CTA component of SCA8. An extra locus
    // can use the free CTA name and a whole number of CTA repeats elsewhere.
    let catalog = r#"[
        {"LocusId":"ATXN8OS","LocusStructure":"(CTG)*",
         "ReferenceRegion":"chr13:70139383-70139429","VariantType":"Repeat",
         "NormalMax":50,"PathologicMin":71},
        {"LocusId":"ATXN8OS_CTA","LocusStructure":"(CTA)*",
         "ReferenceRegion":"chr13:70000000-70000030","VariantType":"Repeat",
         "NoThresholds":"Extra count-only locus"}
    ]"#;
    let extra = sca8_cta_equal()
        .replace("chr13\t70139353", "chr13\t70000000")
        .replace("END=70139383", "END=70000030");
    let ctg = sca8_record("ATXN8OS", "15/20", "15-15/20-20", "normal");
    let sec = section_with_catalog(
        "extra-sca8",
        &format!("{extra}{ctg}"),
        Some(ASSETS),
        None,
        Some(catalog),
    );
    let ls = named_loci(&sec);
    let cta = locus(&ls, "ATXN8OS_CTA");
    let ctg = locus(&ls, "ATXN8OS");
    assert_eq!(text(at(cta, &["not_graded"])), "Extra count-only locus");
    assert_eq!(text(at(cta, &["repeat_count"])), "10/10");
    assert_eq!(text(at(ctg, &["repeat_count"])), "15/20");
    assert_eq!(text(at(ctg, &["clinical_status"])), "not_graded");
    assert!(text(at(ctg, &["clinical_note"])).contains("against the GRCh38 catalog"));
}

#[test]
fn c9orf72_intermediate_sizes_and_intervals_do_not_set_an_action() {
    for (n, bounds, want) in [
        (31, "31-31", "uncertain"),
        (40, "40-40", "uncertain"),
        (60, "60-60", "uncertain"),
        (61, "60-62", "uncertain"),
        (61, "61-62", "action"),
    ] {
        let row = rec(
            "C9ORF72",
            "SPANNING/SPANNING",
            &format!("4/{n}"),
            &format!("4-4/{bounds}"),
            ["12/12", "0/0", "0/0"],
            "full_mutation",
        );
        let ls = loci(&format!("c9-{bounds}"), &row);
        let row = locus(&ls, "C9ORF72");
        assert_eq!(text(at(row, &["clinical_status"])), want, "{row:?}");
        assert_eq!(text(at(row, &["status"])), "full_mutation");
    }
    let large = rec(
        "C9ORF72",
        "SPANNING/INREPEAT",
        "4/180",
        "4-4/91-252",
        ["12/0", "0/0", "0/12"],
        "full_mutation",
    );
    let ls = loci("c9-in-repeat-lower-bound", &large);
    let row = locus(&ls, "C9ORF72");
    assert_eq!(text(at(row, &["clinical_status"])), "action");
    assert!(text(at(row, &["clinical_note"])).contains("at least 91"));
}

#[test]
fn locus_specific_intermediate_results_use_penetrance_and_sequence_caveats() {
    for (gene, n, note) in [
        ("ATXN2", 34, "reduced penetrance"),
        ("ATXN7", 35, "reduced penetrance"),
        ("TBP", 44, "reduced penetrance"),
        ("FGF14", 260, "repeat purity"),
    ] {
        let row = rec(
            gene,
            "SPANNING/SPANNING",
            &format!("22/{n}"),
            &format!("22-22/{n}-{n}"),
            ["12/12", "0/0", "0/0"],
            "pre_mutation",
        );
        let ls = loci(&format!("clinical-{gene}"), &row);
        let row = locus(&ls, gene);
        assert_eq!(text(at(row, &["clinical_status"])), "review");
        assert!(text(at(row, &["clinical_note"])).contains(note), "{row:?}");
    }
}

const SPAN2: &str = "SPANNING/SPANNING";

#[test]
fn htt_37_reads_reduced_penetrance() {
    let ls = loci(
        "htt37",
        &rec(
            "HTT",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["12/9", "0/0", "0/0"],
            "normal,full_mutation",
        ),
    );
    let htt = locus(&ls, "HTT");
    assert_eq!(text(at(htt, &["sizing"])), "sized", "{htt:?}");
    assert_eq!(text(at(htt, &["penetrance"])), "36-39", "{htt:?}");
    assert!(
        text(at(htt, &["penetrance_label"])).starts_with("reduced penetrance"),
        "{htt:?}"
    );
    assert!(
        text(at(htt, &["penetrance_citation"])).contains("NBK1305"),
        "{htt:?}"
    );
    // Stranger's own grade stays as it wrote it.
    assert_eq!(text(at(htt, &["status"])), "normal,full_mutation");
}

#[test]
fn the_flagged_list_carries_the_penetrance_range() {
    let d = Dir::new("flagged");
    let vcf = format!(
        "{HEAD}{}",
        rec(
            "HTT",
            SPAN2,
            "20/38",
            "20-20/38-38",
            ["10/8", "0/0", "0/0"],
            "normal,full_mutation"
        )
    );
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: ASSETS.into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    let flagged = match at(&v, &["sections", "expansions", "data", "flagged"]) {
        Value::Array(xs) => xs.clone(),
        other => panic!("{other:?}"),
    };
    assert_eq!(flagged.len(), 1, "{flagged:?}");
    assert_eq!(text(at(&flagged[0], &["penetrance"])), "36-39");
}

#[test]
fn the_ends_of_the_range_and_their_neighbours() {
    for (cn, want) in [
        ("20/35", None),
        ("20/36", Some("36-39")),
        ("20/39", Some("36-39")),
        ("20/40", None),
    ] {
        let (a, b) = cn.split_once('/').unwrap();
        let ls = loci(
            &format!("ends-{b}"),
            &rec(
                "HTT",
                SPAN2,
                cn,
                &format!("{a}-{a}/{b}-{b}"),
                ["10/8", "0/0", "0/0"],
                "normal",
            ),
        );
        let htt = locus(&ls, "HTT");
        assert_eq!(get(htt, "penetrance").map(text), want, "{cn}: {htt:?}");
        // The keys come together or not at all.
        assert_eq!(get(htt, "penetrance_label").is_some(), want.is_some());
        assert_eq!(get(htt, "penetrance_citation").is_some(), want.is_some());
    }
}

#[test]
fn only_a_sized_allele_earns_the_label_and_only_at_its_locus() {
    // A low-confidence 37 (one spanning read), and 37 at another locus.
    let ls = loci(
        "unsized37",
        &(rec(
            "HTT",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["10/1", "0/0", "0/0"],
            "normal,full_mutation",
        ) + &rec(
            "ATXN1",
            SPAN2,
            "17/37",
            "17-17/37-37",
            ["10/8", "0/0", "0/0"],
            "normal",
        )),
    );
    let htt = locus(&ls, "HTT");
    assert_eq!(text(at(htt, &["sizing"])), "low_confidence");
    assert!(get(htt, "penetrance").is_none(), "{htt:?}");
    assert!(get(locus(&ls, "ATXN1"), "penetrance").is_none());
}

#[test]
fn an_allele_of_in_repeat_reads_only_is_not_sized() {
    // No SO value, and SO=FLANKING, on an allele that only in-repeat reads
    // support: each is longer than a read. The first allele has spanning
    // reads (sized, or unknown where SO is empty).
    for (so, want) in [
        (".", "unknown/in_repeat"),
        ("SPANNING/.", "sized/in_repeat"),
        ("SPANNING/FLANKING", "sized/in_repeat"),
    ] {
        let ls = loci(
            &format!("irr-{}", so.replace(['/', '.'], "_")),
            &rec(
                "HTT",
                so,
                "17/37",
                "17-17/37-60",
                ["12/0", "0/0", "0/14"],
                "normal,full_mutation",
            ),
        );
        let htt = locus(&ls, "HTT");
        assert_eq!(text(at(htt, &["allele_sizing"])), want, "{so}: {htt:?}");
        assert_eq!(text(at(htt, &["sizing"])), "in_repeat", "{so}");
        // The point estimate 37 of an unsized allele earns no label.
        assert!(get(htt, "penetrance").is_none(), "{so}: {htt:?}");
        assert_eq!(text(at(htt, &["zone"])), "", "{so}");
    }
}

#[test]
fn spanning_or_flanking_reads_keep_the_allele_as_it_was() {
    // Reads beside the in-repeat ones: the IRR rule does not fire.
    let ls = loci(
        "not-irr",
        &(rec(
            "HTT",
            ".",
            "17/37",
            "17-17/37-37",
            ["12/3", "0/0", "0/14"],
            "normal,full_mutation",
        ) + &rec(
            "ATXN1",
            "SPANNING/FLANKING",
            "17/50",
            "17-17/40-60",
            ["12/0", "0/4", "0/14"],
            "normal",
        ) + &rec(
            "DMPK",
            SPAN2,
            "5/12",
            "5-5/12-12",
            ["12/9", "0/0", "0/0"],
            "normal",
        )),
    );
    assert_eq!(
        text(at(locus(&ls, "HTT"), &["allele_sizing"])),
        "unknown/unknown"
    );
    assert_eq!(
        text(at(locus(&ls, "ATXN1"), &["allele_sizing"])),
        "sized/flanking_only"
    );
    assert_eq!(
        text(at(locus(&ls, "DMPK"), &["allele_sizing"])),
        "sized/sized"
    );
}

#[test]
fn a_broken_table_is_refused_and_a_missing_one_labels_nothing() {
    let htt37 = rec(
        "HTT",
        SPAN2,
        "17/37",
        "17-17/37-37",
        ["12/9", "0/0", "0/0"],
        "normal,full_mutation",
    );
    let head = "locus\tmin\tmax\tlabel\tcitation\n";
    let state = |tag: &str, table: Option<&str>| {
        let sec = section(tag, &htt37, None, table);
        (text(at(&sec, &["state"])).to_owned(), sec)
    };
    // A good table in a staged folder: the control for the three below.
    let good = format!("# a comment\n{head}HTT\t36\t39\treduced\tGeneReviews\n");
    let (st, sec) = state("good", Some(&good));
    assert_eq!(st, "ok", "{sec:?}");
    let loci = match at(&sec, &["data", "loci"]) {
        Value::Array(xs) => xs.clone(),
        other => panic!("{other:?}"),
    };
    assert_eq!(text(at(&loci[0], &["penetrance"])), "36-39");
    // Inverted bounds, a header alone, and a header without the columns.
    for (tag, table) in [
        (
            "inverted",
            format!("{head}HTT\t39\t36\treduced\tGeneReviews\n"),
        ),
        ("header", head.to_owned()),
        ("columns", "locus\tmin\n".to_owned()),
    ] {
        let (st, sec) = state(tag, Some(&table));
        assert_eq!(st, "unreadable", "{tag}: {sec:?}");
    }
    // No table in the staged folder: the section reads, with no label.
    let (st, sec) = state("missing", None);
    assert_eq!(st, "ok", "{sec:?}");
    match at(&sec, &["data", "loci"]) {
        Value::Array(xs) => assert!(get(&xs[0], "penetrance").is_none(), "{sec:?}"),
        other => panic!("{other:?}"),
    }
}
