//! The clinical sections, end to end: synthetic sample folders read by
//! `og summary collect` (in the process) and written by `og report render`.
//! Nothing here describes a person: the calls are made up at real gene
//! positions.
//!
//! This was three Python files; each test names the checks it carries.
//!
//! - `tests/test_acmg_sf_rules.py`: the ACMG SF v3.3 catalog and its rules
//!   (MUTYH, HFE, the X-linked genes, SVs, BTD's partial deficiency), the
//!   one-person carrier list with its set-aside alleles, both reports, and
//!   a run without the assets folder. Its couple screen checks are in
//!   `rust/crates/og-couple/tests/port_report_clinical.rs`.
//! - `tests/test_cross_engine_biallelic.py`: the two-hit rule across
//!   callers (a deletion plus a small variant), the hemizygous genotype, the
//!   SMN1 and HBA pairs, the gap line when no deletion caller was read, and
//!   both reports. Its couple screen checks are in og-couple too.
//! - `tests/test_callability.py`: the callability catalog, step 16b's
//!   reader with its planted-bug controls, and both reports. Its ALT contig
//!   refusal checks are in `rust/crates/og-cn/tests/port_report_clinical.rs`.

use std::fs;
use std::io::Write;
use std::path::PathBuf;

use og_render::model::Summary;
use og_render::sections::{carrier, clinvar::D};
use og_summary::collect::{Group, Input};
use pycompat::json::{Dump, Value, dumps};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
const NULL: Value = Value::Null;

// --- scratch folders and sample folders ----------------------------------------------

/// A scratch folder, removed when dropped.
struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let p =
            std::env::temp_dir().join(format!("og-render-clinical-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn path(&self, rel: &str) -> String {
        self.0.join(rel).to_string_lossy().into_owned()
    }

    fn put(&self, rel: &str, text: &str) -> String {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, text).unwrap();
        p.to_string_lossy().into_owned()
    }

    /// Writes `text` BGZF-compressed.
    fn put_gz(&self, rel: &str, text: &str) -> String {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        let f = fs::File::create(&p).unwrap();
        let mut w = og_io::bgzf::Writer::new(f, og_io::bgzf::workers()).unwrap();
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
        p.to_string_lossy().into_owned()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// summary.json of sample `S` in `dir`, as `og summary collect` writes it.
fn collect_with(dir: &str, assets: &str) -> Value {
    og_summary::collect::post::collect(&Input {
        sample: "S".to_owned(),
        sample_dir: dir.to_owned(),
        declared_sex: None,
        assets: assets.to_owned(),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn collect(dir: &str) -> Value {
    collect_with(dir, &format!("{REPO}/assets"))
}

/// Both reports of a summary: (text, HTML).
fn reports(v: &Value) -> (String, String) {
    let s = Summary::parse(&dumps(v, &Dump::default()).unwrap()).unwrap();
    (
        og_render::text::report(&s).unwrap(),
        og_render::html::report(&s).unwrap(),
    )
}

/// `v[a][b]...`, null where a key is missing.
fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    let mut v = v;
    for k in path {
        v = match v {
            Value::Object(o) => o.get(*k).unwrap_or(&NULL),
            _ => &NULL,
        };
    }
    v
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => &[],
    }
}

fn s(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

fn set(v: &mut Value, path: &[&str], to: Value) {
    let mut v = v;
    for k in &path[..path.len() - 1] {
        let Value::Object(o) = v else { panic!("{k}") };
        v = o.get_mut(*k).unwrap();
    }
    let Value::Object(o) = v else { panic!() };
    o.insert(path[path.len() - 1].to_owned(), to);
}

const VCF_HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

/// A ClinVar P hit, reviewed by several submitters; `ps`: a phase set.
fn hit(v: (&str, i64, &str, &str), gene: &str, gt: &str, ps: Option<i64>) -> String {
    let (chrom, pos, r, a) = v;
    let ad = if matches!(gt, "1" | "1/1") {
        "0,30"
    } else {
        "15,15"
    };
    let (fmt, val) = match ps {
        Some(ps) => ("GT:GQ:DP:AD:PS", format!("{gt}:50:30:{ad}:{ps}")),
        None => ("GT:GQ:DP:AD", format!("{gt}:50:30:{ad}")),
    };
    format!(
        "{chrom}\t{pos}\t.\t{r}\t{a}\t50\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\t{fmt}\t{val}\n"
    )
}

fn h(chrom: &str, pos: i64, r: &str, a: &str, gene: &str, gt: &str) -> String {
    hit((chrom, pos, r, a), gene, gt, None)
}

const ANNOTSV_COLS: &str = "SV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\t\
                            Exon_edge\tExon_edge_detail\tPopulation_AF\tPopulation_source\tCommon";

/// AnnotSV's class 4–5 checked table with source, mechanism and population evidence.
fn sf_sv_table(rows: &str) -> String {
    let rows = rows.replace("\tGT\t", "\tno\tno\tGT\t");
    format!(
        "{ANNOTSV_COLS}\tSource_filter\tDisrupted_genes\tClinical_common\tClinical_common_exact\tFORMAT\tS\n{rows}"
    )
}

/// The same table with the genotype of each SV, as the two-hit test wrote it.
fn tab15(rows: &str) -> String {
    format!("{ANNOTSV_COLS}\tFORMAT\tS\n{rows}")
}

/// A class `cls` deletion AnnotSV reports, with its genotype.
fn sv(
    span: (&str, i64, i64),
    genes: &str,
    cls: &str,
    edge: &str,
    gt: &str,
    ps: Option<i64>,
) -> String {
    let (chrom, a, b) = span;
    let (fmt, val) = match ps {
        Some(ps) => ("GT:PS", format!("{gt}:{ps}")),
        None => ("GT", gt.to_owned()),
    };
    format!(
        "{chrom}\t{a}\t{b}\t-{}\tDEL\t{genes}\t{cls}\tmanta\t{edge}\t.\t\t\tno\t{fmt}\t{val}\n",
        b - a
    )
}

/// A sample folder of ClinVar hits and, when given, AnnotSV's class 4-5
/// table. Paths are absolute: `Dir::put` takes them as they are.
fn sample(t: &Dir, name: &str, hits: &[String], annotsv: Option<&str>) -> String {
    let d = t.path(&format!("{name}/S"));
    t.put(
        &format!("{d}/run_manifest.tsv"),
        "run\ttools\tclinvar slivar\n",
    );
    t.put(
        &format!("{d}/clinvar/S_clinvar_hits.vcf"),
        &format!("{VCF_HEAD}{}", hits.concat()),
    );
    use std::io::Write;
    let path = PathBuf::from(format!("{d}/clinvar/S_pass.vcf.gz"));
    let mut sorted = hits.to_vec();
    sorted.sort_by_key(|r| {
        let mut f = r.split('\t');
        (
            f.next().unwrap().to_owned(),
            f.next().unwrap().parse::<u64>().unwrap(),
        )
    });
    let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    write!(bgzf, "{VCF_HEAD}{}", sorted.concat()).unwrap();
    let data = bgzf.finish().unwrap();
    let index = og_io::tabix_write::build(data.as_slice()).unwrap();
    fs::write(&path, data).unwrap();
    index
        .write_tbi(&path.with_extension("gz.tbi"), false)
        .unwrap();
    if let Some(table) = annotsv {
        t.put(&format!("{d}/annotsv/S_sv_class4_5_checked.tsv"), table);
    }
    d
}

/// The SF tier of a folder whose clinical VCF has no record (the Nextflow
/// layout: the tier comes from the hits alone).
fn sf(t: &Dir, d: &str) -> Value {
    let vcf = format!("{d}/clinical/S_clinical.vcf.gz");
    if !std::path::Path::new(&vcf).exists() {
        t.put_gz(&vcf, VCF_HEAD);
    }
    at(&collect(d), &["sections", "clinical", "data", "acmg_sf"]).clone()
}

fn genes_of<'a>(sf: &'a Value, key: &str, gene: &str) -> Vec<&'a Value> {
    list(at(sf, &[key]))
        .iter()
        .filter(|x| s(at(x, &["gene"])) == gene)
        .collect()
}

fn reported<'a>(sf: &'a Value, gene: &str) -> Vec<&'a Value> {
    genes_of(sf, "clinvar_hits", gene)
}

fn apart<'a>(sf: &'a Value, gene: &str) -> Vec<&'a Value> {
    genes_of(sf, "not_reported", gene)
}

/// The rows of an asset table, by column name.
fn asset(name: &str) -> Vec<std::collections::HashMap<String, String>> {
    let text = fs::read_to_string(format!("{REPO}/assets/{name}")).unwrap();
    table(&text)
}

fn table(text: &str) -> Vec<std::collections::HashMap<String, String>> {
    let mut lines = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let head: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    lines
        .map(|l| {
            head.iter()
                .cloned()
                .zip(l.split('\t').map(str::to_owned))
                .collect()
        })
        .collect()
}

// --- the ACMG SF v3.3 catalog ----------------------------------------------------------

/// ACMG SF v3.3 Table 1 (Lee et al., Genet Med 2025;27(8):101454), gene by
/// gene.
const SF_V33: &str = "APC RET BRCA1 BRCA2 PALB2 SDHD SDHAF2 SDHC SDHB MAX TMEM127 BMPR1A SMAD4 TP53 MLH1 \
    MSH2 MSH6 PMS2 MEN1 MUTYH NF2 STK11 PTEN RB1 TSC1 TSC2 VHL WT1 FBN1 TGFBR1 TGFBR2 SMAD3 ACTA2 MYH11 PKP2 \
    DSP DSC2 TMEM43 DSG2 RYR2 CASQ2 TRDN TNNT2 LMNA FLNC TTN BAG3 DES RBM20 TNNC1 PLN COL3A1 LDLR APOB PCSK9 \
    MYH7 MYBPC3 TNNI3 TPM1 MYL3 ACTC1 PRKAG2 MYL2 KCNQ1 KCNH2 SCN5A CALM1 CALM2 CALM3 BTD CYP27A1 GLA HFE OTC \
    GAA ABCD1 ACVRL1 ENG TTR RYR1 CACNA1S HNF1A RPE65 ATP7B";

/// test_acmg_sf_rules.py check 1.
#[test]
fn the_sf_catalog_is_table_1_of_sf_v3_3_with_its_rules() {
    let rows = asset("acmg_sf.tsv");
    let genes: Vec<&str> = rows.iter().map(|r| r["gene"].as_str()).collect();
    let mut uniq = genes.clone();
    uniq.sort_unstable();
    uniq.dedup();
    assert_eq!((genes.len(), uniq.len()), (84, 84), "84 rows, one per gene");
    let mut want: Vec<&str> = SF_V33.split_whitespace().collect();
    want.sort_unstable();
    assert_eq!(want.len(), 84);
    assert_eq!(uniq, want, "the genes are SF v3.3 Table 1's");
    assert!(rows.iter().all(|r| r["hgnc_id"].starts_with("HGNC:")));
    let mut xl: Vec<&str> = rows
        .iter()
        .filter(|r| r["inheritance"] == "XL")
        .map(|r| r["gene"].as_str())
        .collect();
    xl.sort_unstable();
    assert_eq!(xl, ["ABCD1", "GLA", "OTC"]);
    let rules = og_summary::collect::assets::acmg_sf_rules(&format!("{REPO}/assets")).unwrap();
    for (g, text, rule) in [
        (
            "GLA",
            "All hemi, het, homozygous P and LP",
            "het_female_too",
        ),
        (
            "OTC",
            "All hemi, het, homozygous P and LP",
            "het_female_too",
        ),
        (
            "ABCD1",
            "All hemi, homozygous or two het. P and/or LP",
            "hemizygous",
        ),
    ] {
        assert_eq!(
            (rules[g].table_text.as_str(), rules[g].report_if.as_str()),
            (text, rule),
            "{g}"
        );
    }
    let mut two: Vec<&str> = rules
        .iter()
        .filter(|(_, r)| r.report_if == "biallelic")
        .map(|(g, _)| g.as_str())
        .collect();
    two.sort_unstable();
    assert_eq!(
        two,
        [
            "ATP7B", "BTD", "CASQ2", "CYP27A1", "GAA", "MUTYH", "RPE65", "TRDN"
        ]
    );
    let hfe = &rules["HFE"];
    assert_eq!(hfe.report_if, "hom_variant");
    let keys: Vec<_> = hfe.variants.keys().cloned().collect();
    assert_eq!(
        keys,
        [("chr6".to_owned(), 26092913, "G".to_owned(), "A".to_owned())],
        "HFE counts p.C282Y homozygotes only"
    );
    let mut svs: Vec<&str> = rules
        .iter()
        .filter(|(_, r)| r.sv_cn)
        .map(|(g, _)| g.as_str())
        .collect();
    svs.sort_unstable();
    assert_eq!(svs, ["BRCA1", "BRCA2", "LDLR", "MLH1", "MSH2"]);
    // Control: a copy without TTN has 83 genes, so the count can fail.
    let t = Dir::new("sf-dropped");
    let text = fs::read_to_string(format!("{REPO}/assets/acmg_sf.tsv")).unwrap();
    let dropped: String = text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("TTN\t"))
        .collect();
    t.put("acmg_sf.tsv", &dropped);
    let n = og_summary::collect::assets::acmg_sf_rules(&t.path(""))
        .unwrap()
        .len();
    assert_eq!(n, 83);
    // A severity entry with a kind and no variant is refused.
    assert!(og_summary::collect::assets::parse_alleles(Some("hypomorph"), true).is_err());
}

// --- the SF rules ----------------------------------------------------------------------

// MUTYH p.Gly396Asp and p.Tyr179Cys, HFE p.C282Y (GRCh38).
const G396: (&str, i64, &str, &str) = ("chr1", 45332803, "C", "T");
const Y179: (&str, i64, &str, &str) = ("chr1", 45334483, "T", "C");
const C282Y: (&str, i64, &str, &str) = ("chr6", 26092913, "G", "A");

/// test_acmg_sf_rules.py checks 2 and 3.
#[test]
fn mutyh_needs_two_variants_and_hfe_only_c282y_homozygous() {
    let t = Dir::new("sf-mutyh");
    let sfv = sf(
        &t,
        &sample(&t, "het", &[hit(G396, "MUTYH", "0/1", None)], None),
    );
    assert!(reported(&sfv, "MUTYH").is_empty(), "one het is not an SF");
    let why: Vec<&str> = apart(&sfv, "MUTYH")
        .iter()
        .map(|x| s(at(x, &["reason"])))
        .collect();
    assert_eq!(why, ["MUTYH is reported for P and LP (2 variants)"]);
    let sfv = sf(
        &t,
        &sample(
            &t,
            "two",
            &[
                hit(G396, "MUTYH", "0/1", None),
                hit(Y179, "MUTYH", "0/1", None),
            ],
            None,
        ),
    );
    assert_eq!(
        reported(&sfv, "MUTYH").len(),
        2,
        "two hets are (phase unknown)"
    );
    assert!(apart(&sfv, "MUTYH").is_empty());
    let sfv = sf(
        &t,
        &sample(&t, "hom", &[hit(G396, "MUTYH", "1/1", None)], None),
    );
    assert_eq!(reported(&sfv, "MUTYH").len(), 1, "a homozygote is");

    let sfv = sf(
        &t,
        &sample(&t, "hfe-het", &[hit(C282Y, "HFE", "0/1", None)], None),
    );
    assert!(reported(&sfv, "HFE").is_empty());
    assert_eq!(apart(&sfv, "HFE").len(), 1);
    let sfv = sf(
        &t,
        &sample(&t, "hfe-hom", &[hit(C282Y, "HFE", "1/1", None)], None),
    );
    assert_eq!(reported(&sfv, "HFE").len(), 1);
    let sfv = sf(
        &t,
        &sample(
            &t,
            "h63d",
            &[h("chr6", 26090951, "C", "G", "HFE", "1/1")],
            None,
        ),
    );
    assert!(
        reported(&sfv, "HFE").is_empty(),
        "H63D homozygous is not an SF"
    );
}

/// test_acmg_sf_rules.py check 4.
#[test]
fn x_linked_genes_follow_their_table_1_rule() {
    let t = Dir::new("sf-xl");
    let sfv = sf(
        &t,
        &sample(
            &t,
            "female",
            &[
                h("chrX", 101398000, "C", "T", "GLA", "0/1"),
                h("chrX", 38400000, "G", "A", "OTC", "0/1"),
                h("chrX", 153725000, "C", "T", "ABCD1", "0/1"),
            ],
            None,
        ),
    );
    assert_eq!(reported(&sfv, "GLA").len(), 1, "GLA: het female reported");
    assert_eq!(reported(&sfv, "OTC").len(), 1, "OTC: het female reported");
    assert!(
        reported(&sfv, "ABCD1").is_empty(),
        "ABCD1: het female is not"
    );
    assert_eq!(apart(&sfv, "ABCD1").len(), 1);
    let sfv = sf(
        &t,
        &sample(
            &t,
            "male",
            &[h("chrX", 153725000, "C", "T", "ABCD1", "1")],
            None,
        ),
    );
    assert!(reported(&sfv, "ABCD1").is_empty());
    assert!(s(at(apart(&sfv, "ABCD1")[0], &["reason"])).contains("result unclear"));
    let sfv = sf(
        &t,
        &sample(
            &t,
            "two",
            &[
                h("chrX", 153725000, "C", "T", "ABCD1", "0/1"),
                h("chrX", 153726000, "G", "A", "ABCD1", "0/1"),
            ],
            None,
        ),
    );
    // These heterozygotes have no verified X copy state for a two-allele assessment.
    assert!(reported(&sfv, "ABCD1").is_empty(), "{sfv:?}");
    let held = apart(&sfv, "ABCD1");
    assert_eq!(held.len(), 2, "{sfv:?}");
    assert!(
        held.iter()
            .all(|row| s(at(row, &["reason"])).contains("result unclear")),
        "{held:?}"
    );
}

/// One record of the synthetic AnnotSV table consumed by the SF report.
fn sf_sv(
    (chrom, a, b): (&str, i64, i64),
    genes: &str,
    kind: &str,
    filter: &str,
    disruption: &str,
    gt: &str,
) -> String {
    format!(
        "{chrom}\t{a}\t{b}\t{}\t{kind}\t{genes}\t5\tmanta\tno\t.\t\t\tno\t{filter}\t{disruption}\tGT\t{gt}\n",
        b - a
    )
}

#[test]
fn legacy_checked_sv_table_needs_a_refresh_before_assessment() {
    let t = Dir::new("sv-without-disruption-evidence");
    let table = format!(
        "{ANNOTSV_COLS}\n17\t43070000\t43080000\t-10000\tDEL\tBRCA1\t5\tmanta\tno\t.\t\t\tno\n"
    );
    let sfv = sf(&t, &sample(&t, "sv", &[], Some(&table)));
    assert!(!og_render::model::truthy(at(&sfv, &["structural_checked"])));
    assert!(s(at(&sfv, &["structural_note"])).contains("Rerun step 5"));
    assert!(list(at(&sfv, &["structural"])).is_empty());
}

#[test]
fn a_clinvar_single_allele_rule_holds_a_partial_genotype_for_review() {
    let t = Dir::new("sf-partial-gt");
    let hits = [
        h("chr17", 43070000, "C", "T", "BRCA1", "1/."),
        h("chr5", 112800000, "A", "G", "APC", "0/1"),
    ];
    let sfv = sf(&t, &sample(&t, "calls", &hits, None));
    let clinvar = list(at(&sfv, &["clinvar_hits"]));
    let disp = og_render::sections::clinvar::D::new(&sfv, "acmg_sf");
    let counted = og_render::sections::acmg_sf::counted(&disp).unwrap();
    assert_eq!(clinvar.len(), 2);
    for (row, counted) in clinvar.iter().zip(counted) {
        if s(at(row, &["gene"])) == "BRCA1" {
            assert_eq!(s(at(row, &["genotype"])), "unknown");
            assert!(!counted);
        } else {
            assert_eq!(s(at(row, &["gene"])), "APC");
            assert_eq!(s(at(row, &["genotype"])), "het");
            assert!(counted);
        }
    }
}

#[test]
fn structural_common_evidence_limits_reportability() {
    let t = Dir::new("sf-sv-population");
    let row = sf_sv(
        ("17", 43070000, 43080000),
        "BRCA1",
        "DEL",
        "PASS",
        "BRCA1",
        "0/1",
    );
    let old_row = row.replace("\tno\tPASS\t", "\tyes\tPASS\t");
    let legacy = format!("{ANNOTSV_COLS}\tSource_filter\tDisrupted_genes\tFORMAT\tS\n{old_row}");
    let checked = sf_sv_table(&row);
    for (name, table, reported, reason) in [
        ("absent", legacy, false, Some("Population evidence")),
        (
            "unknown",
            checked.replace("\tno\tno\tGT\t", "\tunknown\tunknown\tGT\t"),
            false,
            Some("Population evidence"),
        ),
        (
            "overlap",
            checked.replace("\tno\tno\tGT\t", "\tyes\tno\tGT\t"),
            false,
            Some("similar common"),
        ),
        (
            "exact",
            checked.replace("\tno\tno\tGT\t", "\tyes\tyes\tGT\t"),
            false,
            None,
        ),
        ("checked", checked, true, None),
    ] {
        let card = sf(&t, &sample(&t, name, &[], Some(&table)));
        assert_eq!(
            !list(at(&card, &["structural"])).is_empty(),
            reported,
            "{name}"
        );
        let held = list(at(&card, &["not_reported"]));
        assert_eq!(held.len(), usize::from(reason.is_some()), "{name}");
        if let Some(reason) = reason {
            assert!(s(at(&held[0], &["reason"])).contains(reason), "{name}");
        }
    }
}

/// test_acmg_sf_rules.py checks 5 and 6.
#[test]
fn sf_deletions_and_btd_severity() {
    let t = Dir::new("sf-sv");
    let brca1 = ("17", 43070000, 43080000);
    let rows = sf_sv(brca1, "BRCA1", "DEL", "PASS", "BRCA1", "0/1")
        + &sf_sv(brca1, "BRCA1", "DEL", "PASS", "BRCA1", "0/0")
        + &sf_sv(brca1, "BRCA1", "DEL", "MinGQ", "BRCA1", "0/1")
        + &sf_sv(
            ("17", 43080100, 43090000),
            "BRCA1",
            "DEL",
            ".",
            "BRCA1",
            "1",
        )
        + &sf_sv(brca1, "BRCA1", "DEL", "PASS", "", "0/1")
        + &sf_sv(
            ("17", 43000000, 43100000),
            "BRCA1",
            "DUP",
            "PASS",
            "",
            "0/1",
        )
        + &sf_sv(
            ("2", 47380000, 47390000),
            "EPCAM",
            "DEL",
            "PASS",
            "EPCAM",
            "1",
        )
        + &sf_sv(
            ("1", 45330000, 45336000),
            "MUTYH",
            "DEL",
            "PASS",
            "MUTYH",
            "0/0/1",
        );
    let sfv = sf(&t, &sample(&t, "sv", &[], Some(&sf_sv_table(&rows))));
    let st: Vec<(String, String)> = list(at(&sfv, &["structural"]))
        .iter()
        .map(|x| {
            (
                s(at(x, &["gene"])).to_owned(),
                s(at(x, &["via"])).to_owned(),
            )
        })
        .collect();
    assert_eq!(st.len(), 3, "{st:?}");
    assert_eq!(
        st.iter().filter(|(gene, _)| gene == "BRCA1").count(),
        2,
        "both the PASS and unset-filter deletions should report: {st:?}"
    );
    assert!(
        st.iter().any(|(g, v)| g == "MSH2" && v.contains("EPCAM")),
        "an EPCAM 3' deletion counts for MSH2: {st:?}"
    );
    assert!(
        !st.iter().any(|(g, _)| g == "MUTYH"),
        "MUTYH has no SV rule"
    );

    let sfv = sf(
        &t,
        &sample(
            &t,
            "d444h",
            &[h("chr3", 15645186, "G", "C", "BTD", "1/1")],
            None,
        ),
    );
    assert!(reported(&sfv, "BTD").is_empty());
    assert_eq!(apart(&sfv, "BTD").len(), 1);
    let sfv = sf(
        &t,
        &sample(
            &t,
            "btd",
            &[h("chr3", 15647000, "G", "A", "BTD", "1/1")],
            None,
        ),
    );
    let btd = reported(&sfv, "BTD");
    assert_eq!(btd.len(), 1);
    assert!(!og_render::model::truthy(at(btd[0], &["severity"])));
}

/// test_acmg_sf_rules.py check 7 (the one-sample part).
#[test]
fn the_carrier_list_of_one_sample_sets_aside_a_pseudodeficiency_allele() {
    let t = Dir::new("carrier");
    let d = sample(
        &t,
        "c",
        &[
            h("chr7", 117559590, "ATCT", "A", "CFTR", "0/1"),
            h("chr15", 72350584, "G", "A", "HEXA", "0/1"),
            h("chr15", 72346579, "G", "GGATA", "HEXA", "0/1"),
        ],
        None,
    );
    let summ = collect(&d);
    let car = at(&summ, &["sections", "carrier", "data"]);
    let lines: Vec<(&str, &str)> = list(at(car, &["carriers"]))
        .iter()
        .map(|x| (s(at(x, &["gene"])), s(at(x, &["variant"]))))
        .collect();
    assert!(
        lines.contains(&("CFTR", "chr7:117559590 ATCT>A")),
        "{lines:?}"
    );
    assert!(!lines.contains(&("HEXA", "chr15:72350584 G>A")));
    assert!(lines.contains(&("HEXA", "chr15:72346579 G>GGATA")));
    let kinds: Vec<&str> = list(at(car, &["set_aside"]))
        .iter()
        .map(|x| s(at(x, &["kind"])))
        .collect();
    assert_eq!(kinds, ["pseudodeficiency"]);
}

/// test_acmg_sf_rules.py checks 8 and 9.
#[test]
fn both_reports_print_the_sf_verdicts_and_the_carrier_list() {
    let t = Dir::new("sf-report");
    let d = sample(
        &t,
        "r",
        &[
            hit(G396, "MUTYH", "0/1", None),
            hit(C282Y, "HFE", "0/1", None),
            h("chr3", 15645186, "G", "C", "BTD", "1/1"),
            h("chr7", 117559590, "ATCT", "A", "CFTR", "0/1"),
        ],
        Some(&sf_sv_table(&sf_sv(
            ("17", 43070000, 43080000),
            "BRCA1",
            "DEL",
            "PASS",
            "BRCA1",
            "0/1",
        ))),
    );
    t.put_gz("r/S/clinical/S_clinical.vcf.gz", VCF_HEAD);
    let mut summ = collect(&d);
    let (txt, html) = reports(&summ);
    let html_plain = html.replace("&gt;", ">");
    for needle in [
        "MUTYH chr1:45332803 C>T het (ClinVar): not reported",
        "HFE chr6:26092913 G>A het (ClinVar): not reported",
        "result unclear; confirm with clinical testing",
        "DEL chr17:43070000-43080000",
        "Carrier list (",
    ] {
        assert!(txt.contains(needle), "text: {needle}");
        assert!(html_plain.contains(needle), "HTML: {needle}");
    }
    assert!(
        txt.contains("caller support not known") && !txt.contains("None caller"),
        "without step 22 the SF deletion's caller support is not known"
    );
    set(
        &mut summ,
        &["sections", "carrier", "state"],
        Value::Str("failed".into()),
    );
    set(
        &mut summ,
        &["sections", "carrier", "data"],
        Value::Object(Default::default()),
    );
    let (_, html) = reports(&summ);
    assert!(
        html.contains("Carrier List (this sample)"),
        "a failed carrier section still shows its card"
    );

    // Without the assets folder the hits stay and both lists say why.
    let summ = collect_with(&d, &t.path("no-assets"));
    let cv = at(&summ, &["sections", "clinvar"]);
    assert_eq!(s(at(cv, &["state"])), "ok");
    assert_eq!(at(cv, &["data", "count"]), &Value::Int(4));
    let sfv = at(
        &summ,
        &["sections", "clinical", "data", "acmg_sf", "unavailable"],
    );
    assert!(s(sfv).contains("acmg_sf.tsv"), "{sfv:?}");
    let car = at(&summ, &["sections", "carrier", "data", "unavailable"]);
    assert!(s(car).contains("carrier_genes.tsv"), "{car:?}");
    let (txt, _) = reports(&summ);
    assert!(txt.contains("Secondary findings: not assessed"));
    assert!(txt.contains("Carrier list: not made"));
}

// --- two hits across callers -----------------------------------------------------------

// MUTYH spans chr1:45329163-45340893 (assets/carrier_genes.tsv).
const SNV: (&str, i64, &str, &str) = ("chr1", 45332000, "C", "T");
const DEL: (&str, i64, i64) = ("chr1", 45335000, 45337000);
const INSIDE: (&str, i64, &str, &str) = ("chr1", 45336000, "G", "A");
// RBM8A c.-21G>A (rs139428292), on the plus strand C>T.
const TAR_ALLELE: (&str, i64, &str, &str) = ("chr1", 145927447, "C", "T");

fn del(gt: &str, ps: Option<i64>) -> String {
    tab15(&sv(DEL, "MUTYH", "4", "yes", gt, ps))
}

fn carrier_of(d: &str) -> Value {
    at(&collect(d), &["sections", "carrier", "data"]).clone()
}

/// Step 35's tables: Parascopy's SMN table, the interval table and the HBA
/// count.
fn step35(t: &Dir, d: &str, smn1: &str, intervals: &str, hba: Option<&str>) {
    let rel = d;
    t.put(
        &format!("{rel}/paralogs/S_smn_copy_number.tsv"),
        &format!(
            "chrom\tstart\tend\tagCN\tpsCN\tpsCN_qual\tpsCN_filter\tagCN_qual\tagCN_filter\thomologous_regions\n\
             chr5\t70951000\t70952000\t4\t{smn1},2\t40,40\tPASS\t40\tPASS\tchr5:70076000-70077000\n"
        ),
    );
    if !intervals.is_empty() {
        t.put(
            &format!("{rel}/paralogs/S_cn_intervals.tsv"),
            &format!(
                "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\n{intervals}"
            ),
        );
    }
    if let Some(g) = hba {
        t.put(
            &format!("{rel}/paralogs/S_hba_copy_number.tsv"),
            &format!(
                "metric\tvalue\nstatus\tcalled\nalpha_globin_genes\t{g}\nestimate\t{g}.02\n\
                 message\tone gene lost on one chromosome\n"
            ),
        );
    }
}

#[test]
fn structural_observations_never_supply_the_witness_in_either_report() {
    let t = Dir::new("clinical-sv");
    for (case, site, gt, del_gt, ps, reserved) in [
        ("unlinked", SNV, "0/1", "0/1", None, false),
        ("imported_trans", SNV, "0|1", "1|0", Some(45330000), false),
        ("imported_cis", SNV, "1|0", "1|0", Some(45330000), false),
        ("inside_call", INSIDE, "1/1", "0/1", None, false),
        (
            "anchor",
            ("chr1", DEL.1, "G", "A"),
            "1/1",
            "0/1",
            None,
            false,
        ),
        (
            "first_deleted_base",
            ("chr1", DEL.1 + 1, "G", "A"),
            "1/1",
            "0/1",
            None,
            false,
        ),
        ("outside_supported_hom", SNV, "1/1", "0/1", None, true),
    ] {
        let d = sample(
            &t,
            case,
            &[hit(site, "MUTYH", gt, ps)],
            Some(&del(del_gt, ps)),
        );
        let summary = collect(&d);
        let (text, html) = reports(&summary);
        for report in [text, html] {
            assert_eq!(
                report.contains("two pathogenic alleles"),
                reserved,
                "{case}"
            );
            assert!(!report.contains("both copies are hit"), "{case}");
            assert!(!report.contains("called homozygous inside"), "{case}");
        }
        assert!(list(at(&carrier_of(&d), &["two_hits", "genes"])).is_empty());
    }
}

#[test]
fn measured_tar_smn_and_hba_do_not_grant_two_allele_wording() {
    let t = Dir::new("clinical-cn");
    let row = "TAR\tTAR\tchr1\t145686999\t146048495\tcalled\t1\t2\tdeletion\t1.04\t.\n";
    let d = sample(&t, "tar", &[hit(TAR_ALLELE, "RBM8A", "1/1", None)], None);
    step35(&t, &d, "2", row, None);
    let c = carrier_of(&d);
    assert!(!list(at(&c, &["set_aside"])).is_empty());
    assert!(list(at(&c, &["two_hits", "genes"])).is_empty());

    for count in ["0", "1", "2", "3", "4"] {
        let d = sample(
            &t,
            &format!("measured-{count}"),
            &[
                h("chr5", 70951950, "G", "A", "SMN1", "1/1"),
                h("chr16", 173600, "C", "T", "HBA2", "0/1"),
            ],
            None,
        );
        step35(&t, &d, count, "", Some(count));
        let c = carrier_of(&d);
        let lines = carrier::lines(&D::new(&c, "carrier")).unwrap().join("\n");
        assert!(
            !lines.contains("two pathogenic alleles"),
            "{count}: {lines}"
        );
        assert!(lines.contains("Parascopy"), "{count}: {lines}");
    }

    let d = sample(&t, "none", &[hit(SNV, "MUTYH", "0/1", None)], None);
    let c = carrier_of(&d);
    let notices = list(at(&c, &["two_hits", "deletions_not_read"]));
    assert!(notices.iter().any(|n| s(n).contains("AnnotSV")));
    assert!(notices.iter().any(|n| s(n).contains("step 35")));
}

#[test]
fn supported_homozygote_names_only_its_witness() {
    let t = Dir::new("clinical-witness");
    let d = sample(
        &t,
        "hom",
        &[
            hit(SNV, "MUTYH", "1/1", None),
            hit(INSIDE, "MUTYH", "0/1", None),
        ],
        Some(&del("0/1", None)),
    );
    let c = carrier_of(&d);
    let lines = carrier::lines(&D::new(&c, "carrier")).unwrap();
    assert!(lines[0].contains("1 listed separately"));
    let confirmed: Vec<_> = lines
        .iter()
        .filter(|line| line.contains("two pathogenic alleles"))
        .collect();
    assert_eq!(confirmed.len(), 1, "{lines:?}");
    assert!(confirmed[0].contains("chr1:45332000"));
    assert!(!confirmed[0].contains("chr1:45336000"));
}

const REASONS: [&str; 5] = [
    "CMRG",
    "segdup",
    "false_duplication",
    "collapsed",
    "ALT-only",
];

/// test_callability.py check 1.
#[test]
fn the_callability_catalog() {
    let text = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    let header = text.lines().find(|l| !l.starts_with('#')).unwrap();
    assert_eq!(header, "gene\thgnc_id\tchrom\tstart\tend\treasons\towner");
    let cat = asset("callability_genes.tsv");
    let mut genes: Vec<&str> = cat.iter().map(|r| r["gene"].as_str()).collect();
    let n = genes.len();
    genes.sort_unstable();
    genes.dedup();
    assert!(genes.len() == n && n > 1000, "one row per gene: {n}");
    assert!(cat.iter().all(|r| r["hgnc_id"].starts_with("HGNC:")));
    assert!(
        cat.iter()
            .all(|r| r["reasons"].split(',').all(|x| REASONS.contains(&x)))
    );
    let main: Vec<String> = (1..=22)
        .map(|c| format!("chr{c}"))
        .chain(["chrX".into(), "chrY".into()])
        .collect();
    let bad: Vec<&str> = cat
        .iter()
        .filter(|r| {
            let alt = r["reasons"].contains("ALT-only");
            let none = r["start"] == ".";
            alt != none
                || (none && !r["chrom"].ends_with("_alt"))
                || (!none
                    && (!main.contains(&r["chrom"])
                        || r["start"].parse::<i64>().unwrap() >= r["end"].parse::<i64>().unwrap()))
        })
        .map(|r| r["gene"].as_str())
        .collect();
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(
        cat.iter().filter(|r| r["reasons"].contains("CMRG")).count(),
        273
    );
    let by = |g: &str| {
        cat.iter()
            .find(|r| r["gene"] == g)
            .cloned()
            .unwrap_or_default()
    };
    for g in ["GSTT1", "HLA-DRB3"] {
        assert_eq!(
            (by(g)["reasons"].as_str(), by(g)["owner"].as_str()),
            ("ALT-only", ".")
        );
    }
    for g in ["KCNE1", "CBS", "CRYAA"] {
        assert!(by(g)["reasons"].contains("false_duplication"), "{g}");
    }
    let parascopy: Vec<String> =
        table(&fs::read_to_string(format!("{REPO}/assets/paralog_loci.tsv")).unwrap())
            .iter()
            .flat_map(|r| r["genes"].split(',').map(str::to_owned).collect::<Vec<_>>())
            .collect();
    let pypgx: Vec<String> = asset("pgx_genes.tsv")
        .iter()
        .filter(|r| r["mode"] == "bam" && r["callable_without_alt"] != "no")
        .map(|r| r["gene"].clone())
        .collect();
    let wrong: Vec<&str> = cat
        .iter()
        .filter(|r| {
            let g = &r["gene"];
            let o = r["owner"].as_str();
            (parascopy.contains(g) && o != "parascopy")
                || (!parascopy.contains(g) && pypgx.contains(g) && o != "pypgx")
                || (![".", "parascopy", "pypgx"].contains(&o) && !o.starts_with("cn_loci:"))
        })
        .map(|r| r["gene"].as_str())
        .collect();
    assert!(wrong.is_empty(), "owners: {wrong:?}");
    assert_eq!(by("HBA1")["owner"], "cn_loci:HBA");
    assert_eq!(by("HBA2")["owner"], "cn_loci:HBA");
    assert_eq!(
        by("RSRP1")["owner"],
        ".",
        "RSRP1 only holds RHD's depth target"
    );
    assert_eq!(by("RHD")["owner"], "cn_loci:RHD");
}

/// mosdepth's thresholds table over the catalog's genes: every base at 10x,
/// except the genes in `zero` (none) and in `drop` (no row).
fn thresholds(zero: &[&str], drop: &dyn Fn(&str, &str) -> bool) -> String {
    let mut out = "#chrom\tstart\tend\tregion\t10X\n".to_owned();
    for r in asset("callability_genes.tsv") {
        if r["start"] == "." || drop(&r["gene"], &r["chrom"]) {
            continue;
        }
        let n = r["end"].parse::<i64>().unwrap() - r["start"].parse::<i64>().unwrap();
        let at10 = if zero.contains(&r["gene"].as_str()) {
            0
        } else {
            n
        };
        out += &format!(
            "{}\t{}\t{}\t{}\t{at10}\n",
            r["chrom"], r["start"], r["end"], r["gene"]
        );
    }
    out
}

/// The callability section og summary collect reads from a table at `rel`.
fn callability(t: &Dir, name: &str, rel: &str, table: &str) -> Value {
    t.put_gz(&format!("{name}/S/{rel}"), table);
    let summ = collect(&t.path(&format!("{name}/S")));
    at(&summ, &["sections", "callability"]).clone()
}

/// `{gene: status}` of the genes not read.
fn readings(d: &Value) -> Vec<(String, String)> {
    list(at(d, &["not_read"]))
        .iter()
        .chain(list(at(d, &["not_read_owned"])))
        .map(|g| {
            (
                s(at(g, &["gene"])).to_owned(),
                s(at(g, &["status"])).to_owned(),
            )
        })
        .collect()
}

const MAPQ0: &str = "KCNE1"; // every read MAPQ 0, as GRCh38's false duplication makes them
const UNIQUE: &str = "CBS"; // every base at 10x
const OWNED: &str = "HBA1"; // not read, but step 35's HBA count calls it

/// What is wrong with check 2 on data `d`: the MAPQ 0 gene and the
/// ALT-only genes not read, the unique gene read.
fn mapq0_and_alt(d: &Value) -> Vec<String> {
    let got = readings(d);
    let status = |g: &str| got.iter().find(|(x, _)| x == g).map(|(_, s)| s.as_str());
    let mut out = Vec::new();
    if status(MAPQ0) != Some("not read") {
        out.push(format!("{MAPQ0}: {:?}", status(MAPQ0)));
    }
    if let Some(st) = status(UNIQUE) {
        out.push(format!("{UNIQUE}: {st}"));
    }
    for g in ["GSTT1", "HLA-DRB3"] {
        if status(g) != Some("not on this reference") {
            out.push(format!("{g}: {:?}", status(g)));
        }
    }
    out
}

/// Check 3: the unowned genes not read are the catalog query's.
fn count_matches(d: &Value) -> bool {
    let query: Vec<String> = asset("callability_genes.tsv")
        .iter()
        .filter(|r| r["owner"] == "." && (r["start"] == "." || r["gene"] == MAPQ0))
        .map(|r| r["gene"].clone())
        .collect();
    let got: Vec<String> = list(at(d, &["not_read"]))
        .iter()
        .map(|g| s(at(g, &["gene"])).to_owned())
        .collect();
    got == query
}

/// The planted bug of the controls: an ALT-only gene taken as read.
fn alt_read_bug(d: &Value) -> Value {
    let mut d = d.clone();
    let kept: Vec<Value> = list(at(&d, &["not_read"]))
        .iter()
        .filter(|g| s(at(g, &["status"])) != "not on this reference")
        .cloned()
        .collect();
    let moved = list(at(&d, &["not_on_reference"])).len() as i128;
    if let Value::Int(n) = at(&d, &["read"]) {
        let read = Value::Int(n + moved);
        set(&mut d, &["read"], read);
    }
    set(&mut d, &["not_read"], Value::Array(kept));
    d
}

/// test_callability.py checks 2 to 4.
#[test]
fn step_16b_reads_the_genes_not_read_and_both_reports_list_them() {
    let t = Dir::new("callability");
    let table = thresholds(&[MAPQ0, OWNED], &|_, _| false);
    let sec = callability(&t, "mosdepth", "mosdepth/S_callability.bed.gz", &table);
    assert_eq!(s(at(&sec, &["state"])), "ok", "{sec:?}");
    let d = at(&sec, &["data"]).clone();
    assert!(
        !mapq0_and_alt(&alt_read_bug(&d)).is_empty(),
        "control: a reader that takes an ALT-only gene as read fails check 2"
    );
    let problems = mapq0_and_alt(&d);
    assert!(problems.is_empty(), "{problems:?}");
    assert!(
        !count_matches(&alt_read_bug(&d)),
        "control: the planted bug's list differs from the catalog query"
    );
    assert!(
        count_matches(&d),
        "the genes not read with no owner are the catalog query's"
    );
    let owned = list(at(&d, &["not_read_owned"]));
    assert!(
        owned
            .iter()
            .any(|g| s(at(g, &["gene"])) == OWNED && s(at(g, &["owner"])) == "cn_loci:HBA")
    );
    assert!(owned.iter().all(|g| s(at(g, &["gene"])) != "GSTT1"));
    assert!(
        list(at(&d, &["not_read"]))
            .iter()
            .any(|g| s(at(g, &["gene"])) == "GSTT1")
    );

    // The section and both reports, from the Nextflow layout (coverage/).
    t.put_gz("nf/S/coverage/S_callability.bed.gz", &table);
    let summ = collect(&t.path("nf/S"));
    assert_eq!(s(at(&summ, &["sections", "callability", "state"])), "ok");
    let n = list(at(&d, &["not_read"])).len();
    let (txt, html) = reports(&summ);
    let line = format!("Not read, and no other step calls them ({n}): ");
    assert!(txt.contains(&line), "text: {line}");
    assert!(txt.contains(&format!("{MAPQ0} (0.0%)")));
    assert!(txt.contains("HLA-DRB3 (not on this reference)"));
    assert!(html.contains(&*og_render::escape::e(&line)), "HTML: {line}");
    assert!(html.contains("Genes This Genome Could Not Read Reliably"));

    // A table from another catalog, in mosdepth/ beside coverage/: unreadable,
    // not a reading.
    let sec = callability(
        &t,
        "nf",
        "mosdepth/S_callability.bed.gz",
        &thresholds(&[], &|g, _| g == UNIQUE),
    );
    assert_eq!(s(at(&sec, &["state"])), "unreadable");
    assert!(s(at(&sec, &["note"])).contains(UNIQUE));

    // A reference without chr3 (as the e2e fixture's): its genes are not on
    // this reference, not unreadable.
    let sec = callability(
        &t,
        "nf",
        "mosdepth/S_callability.bed.gz",
        &thresholds(&[], &|_, c| c == "chr3"),
    );
    assert_eq!(s(at(&sec, &["state"])), "ok");
    let got = readings(at(&sec, &["data"]));
    let chr3: Vec<String> = asset("callability_genes.tsv")
        .iter()
        .filter(|r| r["chrom"] == "chr3")
        .map(|r| r["gene"].clone())
        .collect();
    assert!(!chr3.is_empty());
    for g in &chr3 {
        assert!(
            got.iter()
                .any(|(x, st)| x == g && st == "not on this reference"),
            "{g}"
        );
    }
}

#[test]
fn a_held_hom_row_keeps_its_held_reason_in_the_apart_lines() {
    // Synthetic: a homozygous call held for confirmation is listed with the
    // collector's reason, not the generic "result unclear" phase text.
    let sfv = pycompat::json::loads(
        r#"{"not_reported": [{"gene": "DEMO", "variant": "chr1:100 C>T", "genotype": "hom",
            "source": "high_impact", "call_evidence": "No GQ or DP for this call",
            "reason": "No GQ or DP for this call"}]}"#,
    )
    .unwrap();
    let disp = og_render::sections::clinvar::D::new(&sfv, "acmg_sf");
    let lines = og_render::sections::acmg_sf::apart_lines(&disp).unwrap();
    assert_eq!(
        lines,
        ["DEMO chr1:100 C>T hom (high_impact): not reported, No GQ or DP for this call"]
    );
}

#[test]
fn a_held_call_stays_visible_beside_a_rule_or_mismatch_reason_in_the_apart_lines() {
    let sfv = pycompat::json::loads(
        r#"{"not_reported": [
            {"gene": "GENEA", "variant": "chr1:100 C>T", "genotype": "unknown",
             "source": "ClinVar", "rule_condition": "Needs case evidence",
             "call_evidence": "Held call", "reason": "Needs case evidence"},
            {"gene": "GENEB", "variant": "chr2:200 G>A", "genotype": "unknown",
             "source": "ClinVar", "condition_not_acmg": true,
             "call_evidence": "Held call", "reason": "Outside the counted regions"}]}"#,
    )
    .unwrap();
    let disp = og_render::sections::clinvar::D::new(&sfv, "acmg_sf");
    let lines = og_render::sections::acmg_sf::apart_lines(&disp).unwrap();
    assert_eq!(
        lines,
        [
            "GENEA chr1:100 C>T unknown (ClinVar): not reported, Needs case evidence; Held call",
            "GENEB chr2:200 G>A unknown (ClinVar): not reported, Outside the counted regions; Held call",
        ]
    );
}

#[test]
fn a_held_severity_row_gives_both_reasons_in_the_apart_lines() {
    let sfv = pycompat::json::loads(
        r#"{"not_reported": [{"gene": "GENEC", "variant": "chr3:300 G>C", "genotype": "unknown",
            "source": "ClinVar", "severity": "hypomorph", "call_evidence": "Held call",
            "reason": "hypomorph allele"}]}"#,
    )
    .unwrap();
    let disp = og_render::sections::clinvar::D::new(&sfv, "acmg_sf");
    let lines = og_render::sections::acmg_sf::apart_lines(&disp).unwrap();
    assert_eq!(
        lines,
        ["GENEC chr3:300 G>C unknown (ClinVar): not reported, hypomorph allele; Held call"]
    );
}

#[test]
fn a_rule_condition_keeps_a_saved_severity_reason_visible_in_the_apart_lines() {
    // Synthetic: one gene rule carries both a limit and a severity entry.
    let sfv = pycompat::json::loads(
        r#"{"not_reported": [
            {"gene": "GENED", "variant": "chr4:400 C>T", "genotype": "unknown",
             "source": "ClinVar", "rule_condition": "Needs case evidence",
             "severity": "hypomorph", "call_evidence": "Held call",
             "reason": "D1: hypomorph allele"},
            {"gene": "GENEE", "variant": "chr5:500 C>T", "genotype": "het",
             "source": "ClinVar", "rule_condition": "Needs case evidence",
             "severity": "hypomorph", "reason": "E1: hypomorph allele"}]}"#,
    )
    .unwrap();
    let disp = og_render::sections::clinvar::D::new(&sfv, "acmg_sf");
    let lines = og_render::sections::acmg_sf::apart_lines(&disp).unwrap();
    assert_eq!(
        lines,
        [
            "GENED chr4:400 C>T unknown (ClinVar): not reported, Needs case evidence; D1: hypomorph allele; Held call",
            "GENEE chr5:500 C>T het (ClinVar): not reported, Needs case evidence; E1: hypomorph allele",
        ]
    );
}
