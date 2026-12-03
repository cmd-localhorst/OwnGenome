//! `og facts` on an invented sample folder: one test per rule OwnHealth's
//! importer and genomics.md hold the file to. Nothing here is a real person:
//! the genome is a made-up repeating sequence, the calls are invented, and
//! the PharmCAT report is PharmCAT's own example
//! (tests/fixtures/pharmcat/pharmcat-docs-example.json).

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use og_facts::build::{Built, Genome, build};
use og_facts::panels::Panels;
use og_facts::rules::{fact_id, sha256_hex, term_ok};
use pycompat::json::{self, Value};

const SAMPLE: &str = "SYN-01";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn panels() -> Panels {
    Panels::load(&repo().join("assets")).expect("assets load")
}

/// A made-up genome: `ACGT` repeated, with a few bases set.
struct Synth(HashMap<(String, u64), u8>);

fn base(p0: u64) -> u8 {
    b"ACGT"[(p0 % 4) as usize]
}

impl Genome for Synth {
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end)
            .map(|p| *self.0.get(&(chrom.to_owned(), p)).unwrap_or(&base(p)))
            .collect())
    }
}

/// `pos` (1-based): its reference base and another one.
fn snv(pos: u64) -> (String, String) {
    let r = base(pos - 1);
    let a = base(pos);
    (char::from(r).to_string(), char::from(a).to_string())
}

fn hit(
    chrom: &str,
    pos: u64,
    gene: &str,
    zyg: &str,
    sig: &str,
    stars: u8,
    ref_: Option<&str>,
) -> String {
    let (r, a) = snv(pos);
    format!(
        r#"{{"stars":{stars},"chrom":"{chrom}","pos":{pos},"ref":"{}","alt":"{a}","genotype":"{zyg}","gene":"{gene}",
        "significance":"{sig}","dp":35,"gq":60,"low_confidence":false,"rsids":["rs999{pos}"]}}"#,
        ref_.unwrap_or(&r)
    )
}

/// step 36's CYP2D6 block: PharmCAT made no call, pypgx a probable one.
const CYP2D6_PROBABLE: &str = r#"{"calls":{"PharmCAT":"not called","pypgx":"*4/*5"},"agree":null,"consensus":null,
    "probable":{"diplotype":"*4/*5","phenotype":"Poor Metabolizer","label":"probable (one caller: pypgx)"}}"#;

/// Writes the invented sample folder and returns it.
fn folder(name: &str, sections: &str) -> PathBuf {
    folder_with(name, sections, CYP2D6_PROBABLE)
}

fn folder_with(name: &str, sections: &str, cyp2d6: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("og-facts-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for d in ["vcf", "pharmcat", "clinvar"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    std::fs::copy(
        repo().join("tests/fixtures/pharmcat/pharmcat-docs-example.json"),
        dir.join(format!("pharmcat/{SAMPLE}.report.json")),
    )
    .unwrap();
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz")), b"calls").unwrap();
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.vcf.gz.tbi")), b"calls index").unwrap();
    std::fs::write(dir.join(format!("vcf/{SAMPLE}.g.vcf.gz")), b"gvcf").unwrap();
    let (r, a) = snv(117_300_000);
    std::fs::write(
        dir.join(format!("clinvar/{SAMPLE}_clinvar_hits.tsv")),
        format!("chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\nchr7\t117300000\t{r}\t{a}\t0/1\t7105\tCFTR:1080\tPathogenic\t.\n"),
    )
    .unwrap();
    let summary = format!(
        r#"{{"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",
        "run":{{"declared_sex":"female"}},
        "manifest":[["run","pipeline_version","1.4.2"],["run","git_commit","abc1234"],
                    ["data","clinvar_file_date","2026-09-28 (clinvar/clinvar.vcf.gz)"],["image","x","y"]],
        "cyp2d6":{cyp2d6},
        "sections":{{{sections}}}}}"#
    );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    dir
}

fn full_sections() -> String {
    let p = panels();
    let lpa: Vec<String> = p
        .lpa
        .iter()
        .map(|s| {
            format!(
                r#"{{"rsid":"{}","genotype":"{}/{}","status":"called"}}"#,
                s.rsid, s.ref_, s.ref_
            )
        })
        .collect();
    format!(
        r#"
        "read_count":{{"state":"ok","data":{{}}}},
        "coverage":{{"state":"ok","data":{{"mean_depth":31.5}}}},
        "clinvar":{{"state":"ok","source":"clinvar/{SAMPLE}_clinvar_hits.vcf","data":{{"call_floor":{{"GQ":30,"DP":10}},"hits":[
            {},{},{},{},{},{},{}]}}}},
        "clinical":{{"state":"ok","data":{{"acmg_sf":{{"clinvar_hits":[{{"gene":"BRCA2","variant":"chr13:32320000 {}>{}"}}]}}}}}},
        "pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
        "cpic":{{"state":"ok","source":"cpic/{SAMPLE}_phenotypes.tsv","data":{{"genes":[
            {{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}},
            {{"gene":"ABCG2","diplotype":"rs2231142 reference (G)/rs2231142 reference (G)","phenotype":"Normal Function","status":"normal"}},
            {{"gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 reference (C)","phenotype":"-1639 GG","status":"normal"}},
            {{"gene":"DPYD","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}},
            {{"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}},
            {{"gene":"MT-RNR1","diplotype":"Reference","phenotype":"normal risk of aminoglycoside-induced hearing loss","status":"normal"}},
            {{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}},
            {{"gene":"IFNL3","diplotype":"rs12979860 reference (C)/rs12979860 reference (C)","phenotype":"n/a","status":"normal"}},
            {{"gene":"CYP3A4","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"}},
            {{"gene":"HLA-B","diplotype":"*57:01/*58:01","phenotype":"HLA-B*58:01 positive","status":"non-normal"}}]}}}},
        "hla":{{"state":"ok","source":"hla_t1k/{SAMPLE}_hla_genotype.tsv","data":{{"loci":[
            {{"gene":"HLA-A","alleles":["HLA-A*02:01:01","HLA-A*24:02:01"],"low_confidence":false}},
            {{"gene":"HLA-B","alleles":["HLA-B*07:02:01","HLA-B*58:01:01"],"low_confidence":false}}],
            "derived":{{"alleles":[
            {{"allele":"B*57:01","kind":"drug","association":"abacavir hypersensitivity","pmids":"18256392","citation":"Mallal 2008","state":"absent"}},
            {{"allele":"B*58:01","kind":"drug","association":"allopurinol severe skin reactions","pmids":"15743917","citation":"Hung 2005","state":"present"}},
            {{"allele":"A*31:01","kind":"drug","association":"carbamazepine","pmids":"21428769","citation":"McCormack 2011","state":"not_determined"}},
            {{"allele":"DRB1*15:01","kind":"disease","association":"multiple sclerosis","pmids":"12557126","citation":"x","state":"present"}}]}}}}}},
        "prs":{{"state":"ok","source":"prs/{SAMPLE}_prs_summary.tsv","data":{{"scores":[
            {{"condition":"Coronary artery disease","pgs_id":"PGS000018","matched":"1900","total":"2000","percentile":"86.0","group":"EUR","evaluated_in":["EUR"]}},
            {{"condition":"Alzheimer's disease","pgs_id":"PGS000334","matched":"80","total":"100","percentile":"40.2","group":"EUR","evaluated_in":["EUR"]}},
            {{"condition":"Height","pgs_id":"PGS000999","matched":"1","total":"2","percentile":"NA","group":"EUR","evaluated_in":[]}}]}}}},
        "traits":{{"state":"ok","source":"traits/{SAMPLE}_traits.tsv","data":{{"apoe":[
            {{"rsid":"rs429358","genotype":"T/C","status":"called"}},
            {{"rsid":"rs7412","genotype":"C/C","status":"called"}},
            {{"rsid":"rs429358+rs7412","genotype":"e3/e4","status":"called","reading":"One e4."}}]}}}},
        "lpa":{{"state":"ok","source":"lpa/{SAMPLE}_lpa_kiv2.tsv","data":{{"status":"estimated","kiv2_copies":"37.0","ci95_low":"36.3","ci95_high":"37.8",
            "risk_alleles":0,"message":"about 37 KIV-2 repeats","flag_text":"No genetic sign of a high Lp(a).","variants":[{}]}}}},
        "callability":{{"state":"ok","data":{{"not_read":[
            {{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"}},
            {{"gene":"OR4F5","reasons":["segdup"],"share":0.0,"status":"not read"}},
            {{"gene":"GSTT1","reasons":["ALT-only"],"share":null,"status":"not on this reference"}}],"not_read_owned":[]}}}}
        "#,
        hit("chr7", 117_300_000, "CFTR", "het", "Pathogenic", 3, None),
        hit(
            "chr7",
            117_300_004,
            "CFTR",
            "hom",
            "Likely pathogenic",
            1,
            None
        ),
        hit("chr13", 32_320_000, "BRCA2", "het", "Pathogenic", 2, None),
        hit(
            "chr7",
            117_300_008,
            "CFTR",
            "het",
            "Pathogenic",
            2,
            Some("NN")
        ),
        hit(
            "chr7",
            117_300_012,
            "CFTR",
            "het",
            "Conflicting classifications of pathogenicity",
            1,
            None
        ),
        hit("chr13", 1_000_000, "BRCA2", "het", "Pathogenic", 2, None),
        hit("chr2", 1_000, "", "het", "Pathogenic", 2, None),
        snv(32_320_000).0,
        snv(32_320_000).1,
        lpa.join(","),
    )
}

fn genome() -> Synth {
    let p = panels();
    let mut m = HashMap::new();
    for s in p
        .apoe
        .iter()
        .chain(&p.lpa)
        .chain(p.pgx_sites.iter().map(|(_, s)| s))
    {
        m.insert((s.chrom.clone(), s.pos - 1), s.ref_.as_bytes()[0]);
    }
    Synth(m)
}

fn run(name: &str, sections: &str) -> (Built, PathBuf) {
    let dir = folder(name, sections);
    let built = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    (built, dir)
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

fn st<'a>(v: &'a Value, path: &[&str]) -> &'a str {
    match get(v, path) {
        Some(Value::Str(t)) => t,
        _ => "",
    }
}

fn arr<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match get(v, &[key]) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

fn facts(b: &Built) -> &[Value] {
    arr(&b.doc, "facts")
}

fn fact<'a>(b: &'a Built, category: &str, gene: &str) -> Vec<&'a Value> {
    facts(b)
        .iter()
        .filter(|f| st(f, &["category"]) == category && st(f, &["gene"]) == gene)
        .collect()
}

fn coverage<'a>(b: &'a Built, gene: &str) -> Vec<&'a Value> {
    arr(&b.doc, "coverage")
        .iter()
        .filter(|c| st(c, &["id"]) == gene)
        .collect()
}

#[test]
fn ids_are_the_contract_hash_of_category_gene_and_key() {
    let (b, _) = run("ids", &full_sections());
    assert!(facts(&b).len() >= 10, "{}", facts(&b).len());
    for f in facts(&b) {
        let (cat, gene) = (st(f, &["category"]), st(f, &["gene"]));
        let key = match cat {
            "pgx" => gene.to_owned(),
            "hla" => st(f, &["value", "marker"]).to_owned(),
            "prs" => st(f, &["value", "pgs_id"]).to_owned(),
            "risk_marker" => gene.to_owned(),
            _ => st(&arr(f, "variants")[0], &["vrs_id"]).to_owned(),
        };
        assert_eq!(st(f, &["id"]), fact_id(cat, gene, &key), "{cat} {gene}");
    }
}

#[test]
fn every_variant_has_a_vrs_id_and_a_call_state() {
    let (b, _) = run("variants", &full_sections());
    let mut n = 0;
    for f in facts(&b) {
        for v in arr(f, "variants") {
            n += 1;
            assert!(st(v, &["vrs_id"]).starts_with("ga4gh:VA."), "{v:?}");
            assert!(!st(v, &["genotype", "call_state"]).is_empty(), "{v:?}");
        }
    }
    assert_eq!(
        n,
        3 + 2 + 2 + 3,
        "three ClinVar hits, APOE's two sites, LPA's two, the sites of ABCG2, VKORC1 and IFNL3"
    );
    let apoe = fact(&b, "risk_marker", "APOE");
    let states: Vec<&str> = arr(apoe[0], "variants")
        .iter()
        .map(|v| st(v, &["genotype", "call_state"]))
        .collect();
    assert_eq!(states, ["alt", "ref"]);
}

#[test]
fn clinvar_hits_are_carrier_acmg_sf_or_monogenic() {
    let (b, _) = run("clinvar", &full_sections());
    let cftr = |cat| fact(&b, cat, "CFTR");
    assert_eq!(
        cftr("carrier").len(),
        1,
        "het in a recessive carrier-list gene"
    );
    assert_eq!(
        cftr("monogenic_pathogenic").len(),
        1,
        "hom is not a carrier"
    );
    assert_eq!(st(cftr("carrier")[0], &["condition", "inheritance"]), "AR");
    assert_eq!(
        get(
            &arr(cftr("carrier")[0], "variants")[0],
            &["clinvar_variation_id"]
        ),
        Some(&Value::Int(7105))
    );
    assert_eq!(
        st(cftr("carrier")[0], &["evidence", "level"]),
        "E1",
        "3 stars"
    );
    assert_eq!(
        st(cftr("monogenic_pathogenic")[0], &["evidence", "level"]),
        "E2",
        "1 star"
    );
    assert_eq!(
        fact(&b, "acmg_sf", "BRCA2").len(),
        1,
        "on step 23's ACMG SF list"
    );
    assert_eq!(st(cftr("carrier")[0], &["confidence", "level"]), "high");
    // The wrong-reference hit and the conflicting one are left out, the first with a reason.
    assert_eq!(
        fact(&b, "carrier", "CFTR").len() + fact(&b, "monogenic_pathogenic", "CFTR").len(),
        2
    );
    assert!(
        b.warnings
            .iter()
            .any(|w| w.contains("117300008") && w.contains("no VRS identifier"))
    );
}

#[test]
fn sensitive_and_adult_onset_follow_ownhealth_and_stay_in_its_spans() {
    let (b, _) = run("sensitivity", &full_sections());
    let p = panels();
    let brca2 = fact(&b, "acmg_sf", "BRCA2")[0];
    assert_eq!(st(brca2, &["sensitivity", "level"]), "sensitive");
    assert_eq!(st(brca2, &["sensitivity", "reason"]), "acmg_sf_cancer");
    assert_eq!(
        st(
            fact(&b, "risk_marker", "APOE")[0],
            &["sensitivity", "level"]
        ),
        "adult_onset"
    );
    let alz = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000334")
        .unwrap();
    assert_eq!(st(alz, &["sensitivity", "level"]), "adult_onset");
    assert_eq!(
        st(fact(&b, "pgx", "CYP2C19")[0], &["sensitivity", "level"]),
        "normal"
    );
    // Importer rule 9: what a sensitive or carrier fact cites lies in OwnHealth's spans.
    for f in facts(&b) {
        let sensitive = st(f, &["sensitivity", "level"]) != "normal";
        for v in arr(f, "variants") {
            let pos = match get(v, &["pos"]) {
                Some(Value::Int(n)) => *n as u64,
                _ => 0,
            };
            if sensitive {
                assert!(p.in_sensitive_span(st(v, &["chrom"]), pos), "{f:?}");
            }
            if st(f, &["category"]) == "carrier" {
                assert!(p.in_carrier_span(st(v, &["chrom"]), pos), "{f:?}");
            }
        }
    }
}

#[test]
fn pgx_calls_carry_terms_and_guidance_and_cyp2d6_its_caller() {
    let (b, _) = run("pgx", &full_sections());
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*38/*38");
    let drugs: Vec<(&str, &str)> = arr(c19, "drug_guidance")
        .iter()
        .map(|g| (st(g, &["drug"]), st(g, &["source"])))
        .collect();
    assert!(drugs.contains(&("clopidogrel", "CPIC")), "{drugs:?}");
    // One-site genes: PharmCAT's label becomes a term; a phenotype that is not one is left out.
    assert_eq!(
        st(fact(&b, "pgx", "ABCG2")[0], &["value", "diplotype"]),
        "rs2231142 G/G"
    );
    let vk = fact(&b, "pgx", "VKORC1")[0];
    assert_eq!(st(vk, &["value", "diplotype"]), "rs9923231 C/C");
    assert!(get(vk, &["value", "phenotype"]).is_none());
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*4/*5");
    assert_eq!(st(d6, &["confidence", "level"]), "medium", "one caller");
    assert!(fact(&b, "pgx", "DPYD").is_empty(), "not called: no fact");
    assert!(fact(&b, "pgx", "HLA-B").is_empty(), "HLA comes from T1K");
    for f in facts(&b).iter().filter(|f| st(f, &["category"]) == "pgx") {
        let gene = st(f, &["gene"]);
        for k in ["diplotype", "phenotype"] {
            if let Some(Value::Str(t)) = get(f, &["value", k]) {
                assert!(term_ok(t, Some(gene)), "{gene} {k} {t}");
            }
        }
    }
}

#[test]
fn hla_prs_and_lpa() {
    let (b, _) = run("other", &full_sections());
    let hla = fact(&b, "hla", "HLA-B");
    let present: Vec<(&str, Option<&Value>)> = hla
        .iter()
        .map(|f| (st(f, &["value", "marker"]), get(f, &["value", "present"])))
        .collect();
    assert_eq!(
        present,
        [
            ("HLA-B*57:01", Some(&Value::Bool(false))),
            ("HLA-B*58:01", Some(&Value::Bool(true)))
        ],
        "drug alleles typed; not determined and disease alleles left out"
    );
    assert!(
        fact(&b, "hla", "HLA-A").is_empty(),
        "A*31:01 was not determined"
    );
    let prs: Vec<&str> = facts(&b)
        .iter()
        .filter(|f| st(f, &["category"]) == "prs")
        .map(|f| st(f, &["value", "pgs_id"]))
        .collect();
    assert_eq!(
        prs,
        ["PGS000018", "PGS000334"],
        "a score without a percentile is left out"
    );
    let cad = facts(&b)
        .iter()
        .find(|f| st(f, &["value", "pgs_id"]) == "PGS000018")
        .unwrap();
    assert_eq!(
        get(cad, &["value", "matched_pct"]),
        Some(&Value::Float(95.0))
    );
    assert_eq!(st(cad, &["confidence", "level"]), "medium");
    assert_eq!(
        st(fact(&b, "risk_marker", "LPA")[0], &["evidence", "level"]),
        "E2"
    );
}

#[test]
fn coverage_names_every_panel_gene_once_with_its_state() {
    let (b, _) = run("coverage", &full_sections());
    let p = panels();
    let ids: Vec<&str> = arr(&b.doc, "coverage")
        .iter()
        .map(|c| st(c, &["id"]))
        .collect();
    let mut want: Vec<&str> = p.acmg.iter().map(|(g, _)| g.as_str()).collect();
    want.extend(p.cpic.iter().map(String::as_str));
    want.extend(p.carrier.iter().map(|c| c.span.gene.as_str()));
    for g in &want {
        assert_eq!(ids.iter().filter(|i| *i == g).count(), 1, "{g}");
    }
    let one = |g: &str| coverage(&b, g)[0];
    let pms2 = one("PMS2");
    assert_eq!(
        (
            st(pms2, &["panel"]),
            st(pms2, &["state"]),
            st(pms2, &["reason"])
        ),
        ("acmg_sf_v3.3", "partial", "paralog")
    );
    assert_eq!(get(pms2, &["fraction_callable"]), Some(&Value::Float(0.81)));
    assert_eq!(st(one("DPYD"), &["reason"]), "required_positions_missing");
    assert_eq!(st(one("CYP2D6"), &["state"]), "partial");
    assert_eq!(
        st(one("COMT"), &["reason"]),
        "not_run",
        "PharmCAT does not call COMT"
    );
    // A call the file leaves out makes its gene partial, never "assessed".
    let hla_a = one("HLA-A");
    assert_eq!(
        (st(hla_a, &["state"]), st(hla_a, &["reason"])),
        ("partial", "other")
    );
    assert!(st(hla_a, &["note"]).contains("HLA-A*31:01"), "{hla_a:?}");
    let brca2 = one("BRCA2");
    assert_eq!(st(brca2, &["state"]), "partial");
    assert!(st(brca2, &["note"]).contains("chr13:1000000"), "{brca2:?}");
    assert!(st(one("CFTR"), &["note"]).contains("117300008"));
    let nameless = one("chr2:1000");
    assert_eq!(
        (st(nameless, &["scope"]), st(nameless, &["state"])),
        ("locus", "partial")
    );
    assert_eq!(st(one("BRCA1"), &["state"]), "assessed");
    assert_eq!(st(one("MT-RNR1"), &["state"]), "assessed");
    assert_eq!(
        (st(one("OR4F5"), &["panel"]), st(one("OR4F5"), &["state"])),
        ("callability", "not_assessed")
    );
    assert_eq!(st(one("GSTT1"), &["reason"]), "other");
    // Every gene with a PGx or HLA call has a row, never "not assessed"
    // beside its call: CYP3A4 is on no panel.
    for f in facts(&b) {
        if matches!(st(f, &["category"]), "pgx" | "hla") {
            let g = st(f, &["gene"]);
            assert_eq!(coverage(&b, g).len(), 1, "{g}");
            assert_ne!(st(one(g), &["state"]), "not_assessed", "{g}");
        }
    }
    let cyp3a4 = one("CYP3A4");
    assert_eq!(
        (st(cyp3a4, &["panel"]), st(cyp3a4, &["state"])),
        ("other", "assessed")
    );
}

#[test]
fn a_section_the_run_did_not_do_is_not_assessed_never_negative() {
    let (b, _) = run(
        "missing",
        r#""read_count":{"state":"ok","data":{}},"clinvar":{"state":"missing","data":{}},"prs":{"state":"missing","data":{}}"#,
    );
    assert!(facts(&b).is_empty(), "{:?}", facts(&b));
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    assert_eq!(st(coverage(&b, "CYP2C19")[0], &["reason"]), "not_run");
    for id in ["APOE", "LPA", "prs", "callability"] {
        assert_eq!(st(coverage(&b, id)[0], &["state"]), "not_assessed", "{id}");
    }
}

#[test]
fn files_and_provenance() {
    let (b, _) = run("files", &full_sections());
    let files = arr(&b.doc, "files");
    assert_eq!(
        files.len(),
        1,
        "the gVCF has no index here, so it is not listed"
    );
    assert_eq!(st(&files[0], &["role"]), "calls_vcf");
    assert_eq!(st(&files[0], &["sha256"]), sha256_hex(b"calls"));
    assert_eq!(st(&files[0], &["index_sha256"]), sha256_hex(b"calls index"));
    assert_eq!(
        st(&b.doc, &["provenance", "generated_utc"]),
        "2026-10-01T09:15:00Z"
    );
    assert_eq!(st(&b.doc, &["provenance", "version"]), "1.4.2");
    assert_eq!(
        st(&b.doc, &["provenance", "db_versions", "clinvar"]),
        "2026-09-28"
    );
    assert_eq!(st(&b.doc, &["subject", "declared_sex"]), "female");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn the_file_validates_against_ownhealths_schema() {
    let (b, _) = run("schema", &full_sections());
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // A positive control: the same document with one fact id broken.
    let mut bad = b.doc.clone();
    if let Value::Object(m) = &mut bad
        && let Some(Value::Array(f)) = m.get_mut("facts")
        && let Value::Object(first) = &mut f[0]
    {
        first.insert("id".into(), Value::Str("f_nothex".into()));
    }
    assert_eq!(og_dev::schema::validate(&schema, &bad).unwrap().len(), 1);
}

#[test]
fn the_vendored_files_are_ownhealths_byte_for_byte() {
    let dir = repo().join("assets/ownhealth");
    let table = std::fs::read_to_string(dir.join("VENDORED.tsv")).unwrap();
    let mut n = 0;
    for line in table.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        let bytes = std::fs::read(dir.join(c[0])).unwrap();
        assert_eq!(sha256_hex(&bytes), c[3], "{}", c[0]);
        n += 1;
    }
    assert_eq!(n, 2);
}

#[test]
fn pgx_and_hla_facts_carry_their_call_state() {
    let (b, _) = run("call-state", &full_sections());
    let state = |gene: &str| -> String {
        let f = fact(&b, "pgx", gene);
        assert_eq!(f.len(), 1, "{gene}");
        st(f[0], &["value", "call_state"]).to_owned()
    };
    // PharmCAT's reference alleles: Reference, *38 for CYP2C19, rsN reference (X).
    assert_eq!(state("CACNA1S"), "ref");
    assert_eq!(state("CYP2C19"), "ref");
    assert_eq!(state("ABCG2"), "ref");
    assert_eq!(state("VKORC1"), "ref");
    assert_eq!(state("CYP2D6"), "alt", "*4/*5");
    // A call whose words OwnHealth does not read is kept with its call_state.
    assert_eq!(state("MT-RNR1"), "ref");
    let mt = fact(&b, "pgx", "MT-RNR1")[0];
    assert!(
        get(mt, &["value", "diplotype"]).is_none() && get(mt, &["value", "phenotype"]).is_none()
    );
    // A one-site gene cites its site, which OwnHealth reads the call from.
    let vk = arr(fact(&b, "pgx", "VKORC1")[0], "variants");
    assert_eq!(vk.len(), 1);
    assert_eq!(
        (
            st(&vk[0], &["rsid"]),
            st(&vk[0], &["genotype", "call_state"]),
            st(&vk[0], &["genotype", "gt"])
        ),
        ("rs9923231", "ref", "0/0")
    );
    assert!(st(&vk[0], &["vrs_id"]).starts_with("ga4gh:VA."));
    assert!(arr(fact(&b, "pgx", "CYP2C19")[0], "variants").is_empty());
    // PharmCAT's placeholder phenotype is no phenotype: the call keeps its
    // call_state, and the summary does not show the word.
    let ifnl3 = fact(&b, "pgx", "IFNL3")[0];
    assert_eq!(state("IFNL3"), "ref");
    assert!(get(ifnl3, &["value", "phenotype"]).is_none());
    assert!(
        !st(ifnl3, &["summary"]).contains("n/a"),
        "{}",
        st(ifnl3, &["summary"])
    );
    let hla: Vec<(&str, &str)> = fact(&b, "hla", "HLA-B")
        .iter()
        .map(|f| (st(f, &["value", "marker"]), st(f, &["value", "call_state"])))
        .collect();
    assert_eq!(hla, [("HLA-B*57:01", "ref"), ("HLA-B*58:01", "alt")]);
    assert_eq!(og_facts::build::pgx_call_state("NAT2", "*4/*4"), "ref");
    assert_eq!(og_facts::build::pgx_call_state("TPMT", "*1/*3A"), "alt");
    assert_eq!(
        og_facts::build::pgx_call_state("TPMT", "*1/Unknown"),
        "no_call"
    );
}

/// The sections of `full_sections` with `name`'s replaced by `with`, or
/// dropped when `with` is empty.
fn swap(name: &str, with: &str) -> String {
    let all = full_sections();
    let key = format!("\"{name}\":{{\"state\"");
    let at = all.find(&key).unwrap_or_else(|| panic!("{name}"));
    // The section runs to the comma before the next top-level key, or the end.
    let rest = &all[at..];
    let mut depth = 0i32;
    let mut end = rest.len();
    for (i, c) in rest.char_indices() {
        match c {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    end = i + 1;
                    break;
                }
            }
            _ => {}
        }
    }
    let tail = rest[end..]
        .trim_start()
        .strip_prefix(',')
        .unwrap_or(&rest[end..]);
    let head = all[..at].trim_end();
    match (with.is_empty(), tail.trim().is_empty()) {
        (true, true) => head.trim_end_matches(',').to_owned(),
        (true, false) => format!("{head}{tail}"),
        (false, true) => format!("{head}{with}"),
        (false, false) => format!("{head}{with},{tail}"),
    }
}

#[test]
fn a_gene_is_assessed_only_with_evidence_that_it_was_read() {
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":0.11}}"#,
    );
    let (b, _) = run("low-depth", &low);
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "low_depth")
    );
    assert!(st(brca1, &["note"]).contains("0.11"), "{brca1:?}");
    let (b, _) = run("no-callability", &swap("callability", ""));
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    // Callability ran but the coverage step gave no mean depth: not proven either.
    let (b, _) = run(
        "no-depth",
        &swap("coverage", r#""coverage":{"state":"ok","data":{}}"#),
    );
    let brca1 = coverage(&b, "BRCA1")[0];
    assert_eq!(
        (st(brca1, &["state"]), st(brca1, &["reason"])),
        ("not_assessed", "not_run")
    );
    assert!(st(brca1, &["note"]).contains("mean depth"), "{brca1:?}");
    let (b, _) = run("read", &full_sections());
    assert_eq!(st(coverage(&b, "BRCA1")[0], &["state"]), "assessed");
}

#[test]
fn a_call_never_sits_beside_not_assessed_nor_assessed_with_an_allele_missing() {
    // Without step 16b, CACNA1S and RYR1 (on both the ACMG SF and CPIC
    // lists) take the screen's "not proven read" row; their PGx call makes
    // them partial, and the note keeps both parts.
    let (b, _) = run("call-no-callability", &swap("callability", ""));
    for f in facts(&b) {
        if matches!(st(f, &["category"]), "pgx" | "hla") {
            let g = st(f, &["gene"]);
            let row = coverage(&b, g)[0];
            assert!(
                matches!(st(row, &["state"]), "assessed" | "partial"),
                "{g}: {row:?}"
            );
        }
    }
    let cacna1s = coverage(&b, "CACNA1S")[0];
    assert_eq!(
        (st(cacna1s, &["state"]), st(cacna1s, &["reason"])),
        ("partial", "other")
    );
    let note = st(cacna1s, &["note"]);
    assert!(
        note.contains("PGx call") && note.contains("step 16b"),
        "{note}"
    );
    // PharmCAT could not call one allele: partial, on a panel gene and on a
    // gene no panel names.
    let one_unknown = full_sections()
        .replace(
            r#""gene":"CYP2C19","diplotype":"*38/*38""#,
            r#""gene":"CYP2C19","diplotype":"*38/Unknown""#,
        )
        .replace(
            r#""gene":"CYP3A4","diplotype":"*1/*1""#,
            r#""gene":"CYP3A4","diplotype":"*1/Unknown""#,
        );
    let (b, _) = run("call-one-unknown", &one_unknown);
    for g in ["CYP2C19", "CYP3A4"] {
        assert_eq!(
            st(fact(&b, "pgx", g)[0], &["value", "call_state"]),
            "no_call"
        );
        let row = coverage(&b, g)[0];
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "other"),
            "{g}"
        );
        assert!(st(row, &["note"]).contains("one allele"), "{row:?}");
    }
}

#[test]
fn a_run_from_a_bam_has_reads_and_a_vcf_only_run_is_capped() {
    // No read count (alignment was skipped), but mosdepth and callability ran.
    let (b, _) = run("from-bam", &swap("read_count", ""));
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
    assert_eq!(
        st(fact(&b, "carrier", "CFTR")[0], &["confidence", "level"]),
        "high"
    );
    let vcf_only = swap("callability", "");
    let vcf_only = vcf_only
        .replace(r#""read_count":{"state":"ok","data":{}},"#, "")
        .replace(
            r#""coverage":{"state":"ok","data":{"mean_depth":31.5}},"#,
            "",
        );
    let (b, _) = run("vcf-only", &vcf_only);
    assert_eq!(st(&b.doc, &["assay", "type"]), "vcf_only");
    let cftr = fact(&b, "carrier", "CFTR")[0];
    assert_eq!(st(cftr, &["confidence", "level"]), "medium");
    assert!(st(cftr, &["confidence", "basis"]).contains("VCF given as input"));
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "low"
    );
    assert_eq!(st(coverage(&b, "BRCA1")[0], &["state"]), "not_assessed");
}

#[test]
fn lpa_states_only_what_was_read() {
    let (b, _) = run("lpa", &full_sections());
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert_eq!(get(lpa, &["value", "risk_alleles"]), Some(&Value::Int(0)));
    assert!(!st(lpa, &["summary"]).contains("Measure"), "{lpa:?}");
    assert!(
        st(lpa, &["summary"]).contains("KIV-2 about 37 copies (95% interval 36.3 to 37.8)"),
        "{lpa:?}"
    );
    // Step 46 ran but read neither the KIV-2 count nor the sites (no traits table).
    let unread = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"not assessed","kiv2_copies":".","risk_alleles":0,"variants":[]}}"#,
    );
    let (b, _) = run("lpa-unread", &unread);
    assert!(fact(&b, "risk_marker", "LPA").is_empty());
    let row = coverage(&b, "LPA")[0];
    assert_eq!(
        (st(row, &["state"]), st(row, &["reason"])),
        ("not_assessed", "other")
    );
    // The KIV-2 count without the traits table: no sites, no risk allele count.
    let kiv2 = swap(
        "lpa",
        r#""lpa":{"state":"ok","source":"lpa/x.tsv","data":{"status":"estimated","kiv2_copies":"37.0","risk_alleles":0,"variants":[]}}"#,
    );
    let (b, _) = run("lpa-kiv2", &kiv2);
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(get(lpa, &["value", "risk_alleles"]).is_none(), "{lpa:?}");
    assert!(get(lpa, &["variants"]).is_none(), "{lpa:?}");
    // A site with no VRS identifier is not cited, and the coverage map says so.
    let mut p = panels();
    let rsid = p.lpa[0].rsid.clone();
    p.lpa[0].chrom = "chrUn".to_owned();
    let dir = folder("lpa-no-vrs", &full_sections());
    let b = build(SAMPLE, &dir, &p, &mut genome()).unwrap();
    let lpa = fact(&b, "risk_marker", "LPA")[0];
    assert!(!format!("{:?}", get(lpa, &["variants"])).contains(&rsid));
    // The one site left keys the fact, as OwnHealth's importer recomputes it.
    let cited = arr(lpa, "variants");
    assert_eq!(cited.len(), 1, "{lpa:?}");
    assert_eq!(
        st(lpa, &["id"]),
        fact_id("risk_marker", "LPA", st(&cited[0], &["vrs_id"]))
    );
    let row = coverage(&b, "LPA")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains(&rsid), "{row:?}");
}

#[test]
fn cyp2d6_is_high_only_when_two_callers_agree() {
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let disagree = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*4","Cyrius":"*1/*1"},"agree":false,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"x","source":null},"probable":null}"#;
    let dir = folder_with("d6-disagree", &called, disagree);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "medium"
    );
    // Two callers agree, but step 36 withheld the call (its depth check failed): no fact.
    let withheld = r#"{"calls":{"PharmCAT":"not called","pypgx":"*1/*1","Cyrius":"*1/*1"},"agree":true,
        "consensus":{"result":"indeterminate","passed_to_pharmcat":false,"reason":"the depth check failed","source":null},"probable":null}"#;
    let dir = folder_with("d6-withheld", &full_sections(), withheld);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert!(fact(&b, "pgx", "CYP2D6").is_empty());
    // The two read-level callers agree on another call than PharmCAT's, and
    // step 36 did not hand theirs to PharmCAT: the fact shows PharmCAT's call, unconfirmed.
    let other = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*1","Cyrius":"*1/*1"},"agree":true,
        "consensus":{"result":"*1/*1","passed_to_pharmcat":false,"reason":"x","source":null},"probable":null}"#;
    let dir = folder_with("d6-other", &called, other);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["confidence", "level"]), "medium");
    assert_eq!(st(d6, &["value", "diplotype"]), "*1/*4");
    // Not handed over, but PharmCAT called the same pair (in the other order): confirmed.
    let same = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*1","Cyrius":"*4/*1"},"agree":true,
        "consensus":{"result":"*4/*1","passed_to_pharmcat":false,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-same", &called, same);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "high"
    );
    let agree = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*1/*4","Cyrius":"*1/*4"},"agree":true,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-agree", &called, agree);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["confidence", "level"]),
        "high"
    );
    // PharmCAT's table says "not called", but step 36 handed it the agreed
    // call: the fact is the agreed call, and its gene is assessed, never
    // "not assessed" beside the call.
    let handed = r#"{"calls":{"PharmCAT":"not called","pypgx":"*1/*4","Cyrius":"*1/*4"},"agree":true,
        "consensus":{"result":"*1/*4","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-handed", &full_sections(), handed);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    assert_eq!(
        st(fact(&b, "pgx", "CYP2D6")[0], &["value", "diplotype"]),
        "*1/*4"
    );
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "assessed");
    // A probable call from one caller stays partial.
    let (b, _) = run("d6-probable", &full_sections());
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "partial");
}

#[test]
fn a_reference_without_grch38_names_is_refused() {
    let dir = std::env::temp_dir().join(format!("og-facts-{}-b37", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, b">1\nACGT\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), b"1\t4\t3\t4\t5\n").unwrap();
    let idx = og_intervals::fasta::Indexed::open(&fa).unwrap();
    let e = og_facts::check_build(&idx, &panels()).unwrap_err();
    assert!(e.contains("none of GRCh38's chromosomes"), "{e}");
    std::fs::write(&fa, b">chrM\nACGT\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), b"chrM\t4\t6\t4\t5\n").unwrap();
    let idx = og_intervals::fasta::Indexed::open(&fa).unwrap();
    assert!(
        og_facts::check_build(&idx, &panels())
            .unwrap_err()
            .contains("16569")
    );
}

#[test]
fn a_hit_naming_several_genes_is_filed_under_the_gene_step_23_names() {
    // ClinVar names two genes, both on the carrier list (an invented pair);
    // step 23 reports the hit under the second, BRCA1, its ACMG SF gene.
    let (r, a) = snv(43_050_000);
    let sections = full_sections()
        .replace(
            &format!(
                r#"{{"gene":"BRCA2","variant":"chr13:32320000 {}>{}"}}"#,
                snv(32_320_000).0,
                snv(32_320_000).1
            ),
            &format!(r#"{{"gene":"BRCA1","variant":"chr17:43050000 {r}>{a}"}}"#),
        )
        .replacen(
            "\"hits\":[",
            &format!(
                "\"hits\":[{},",
                hit(
                    "chr17",
                    43_050_000,
                    "G6PC1,BRCA1",
                    "het",
                    "Pathogenic",
                    2,
                    None
                )
            ),
            1,
        );
    let (b, _) = run("several-genes-sf", &sections);
    assert_eq!(fact(&b, "acmg_sf", "BRCA1").len(), 1, "{:?}", facts(&b));
    assert!(facts(&b).iter().all(|f| st(f, &["gene"]) != "G6PC1"));
    // The variant alone is not enough: BRCA2's hit, off step 23's list here, is not ACMG SF.
    assert_eq!(fact(&b, "acmg_sf", "BRCA2").len(), 0);
}

#[test]
fn a_hit_naming_several_genes_is_filed_under_the_one_on_the_carrier_list() {
    // ClinVar names NBR2, on no list, before CFTR, on the carrier list.
    let pos = 117_300_100;
    let sections = full_sections().replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{},",
            hit("chr7", pos, "NBR2,CFTR", "het", "Pathogenic", 2, None)
        ),
        1,
    );
    let (b, _) = run("several-genes-carrier", &sections);
    let at = format!("rs999{pos}");
    assert!(
        fact(&b, "carrier", "CFTR")
            .iter()
            .any(|f| format!("{f:?}").contains(&at)),
        "{:?}",
        facts(&b)
    );
    assert!(facts(&b).iter().all(|f| st(f, &["gene"]) != "NBR2"));
}

#[test]
fn a_hypomorph_on_the_carrier_list_is_never_a_carrier_finding_on_its_own() {
    // carrier_genes.tsv: RBM8A chr1:145927447:C:T is a hypomorph (TAR syndrome).
    let hypomorph = r#"{"stars":2,"chrom":"chr1","pos":145927447,"ref":"C","alt":"T","genotype":"het","gene":"RBM8A",
        "significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false,"rsids":["rs139428292"]}"#;
    let sections = full_sections().replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{hypomorph},{},",
            hit("chr1", 145_927_000, "RBM8A", "het", "Pathogenic", 2, None)
        ),
        1,
    );
    let dir = folder("hypomorph", &sections);
    let mut g = genome();
    g.0.insert(("chr1".to_owned(), 145_927_446), b'C');
    let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
    let carrier = fact(&b, "carrier", "RBM8A");
    assert_eq!(carrier.len(), 1, "the other allele is a carrier finding");
    assert!(
        facts(&b)
            .iter()
            .filter(|f| st(f, &["gene"]) == "RBM8A")
            .all(|f| !format!("{f:?}").contains("145927447")),
        "{:?}",
        fact(&b, "carrier", "RBM8A")
    );
    let row = coverage(&b, "RBM8A")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("hypomorph"), "{row:?}");
}

#[test]
fn a_sample_name_other_than_the_folders_is_refused() {
    let dir = folder("other-sample", &full_sections());
    let e = build("SYN-02", &dir, &panels(), &mut genome())
        .err()
        .expect("refused");
    assert!(e.contains("SYN-01") && e.contains("SYN-02"), "{e}");
}

#[test]
fn a_one_site_gene_whose_site_cannot_be_cited_is_partly_assessed() {
    // The reference disagrees with ABCG2's site (rs2231142, chr4:88131171 G),
    // so the site has no VRS identifier: the call stays, its gene is partial.
    let dir = folder("uncited-site", &full_sections());
    let mut g = genome();
    g.0.insert(("chr4".to_owned(), 88_131_170), b'A');
    let b = build(SAMPLE, &dir, &panels(), &mut g).expect("builds");
    let f = fact(&b, "pgx", "ABCG2");
    assert_eq!(f.len(), 1);
    assert!(arr(f[0], "variants").is_empty(), "{:?}", f[0]);
    assert_eq!(st(f[0], &["value", "call_state"]), "ref");
    let row = coverage(&b, "ABCG2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("rs2231142"), "{row:?}");
    // With the right base the site is cited and the gene assessed.
    let (b, _) = run("cited-site", &full_sections());
    assert_eq!(arr(fact(&b, "pgx", "ABCG2")[0], "variants").len(), 1);
    assert_eq!(st(coverage(&b, "ABCG2")[0], &["state"]), "assessed");
}

#[test]
fn coverage_note_keeps_the_unread_exon_when_present() {
    let sections = full_sections();
    let (before, _) = run("without-worst-exon", &sections);
    let baseline = coverage(&before, "PMS2")[0];
    let note = st(baseline, &["note"]);
    assert_eq!(
        note,
        "81.0% of the gene had 10 or more reads of mapping quality 20 or more (segdup)"
    );

    let sections = sections.replace(
        r#""share":0.81,"status":"not read""#,
        r#""share":0.81,"status":"exon not read","worst_exon":{"exon":"PMS2:exon3","share":0.412}"#,
    );
    let (after, _) = run("with-worst-exon", &sections);
    let row = coverage(&after, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    assert_eq!(
        st(row, &["note"]),
        format!("{note}. Exon PMS2:exon3 was not read (41.2% callable)")
    );
}

#[test]
fn coverage_note_keeps_unread_exons_without_clinvar() {
    let sections = swap("clinvar", r#""clinvar":{"state":"missing"}"#)
        .replace(
            r#""not_read":["#,
            r#""not_read":[
            {"gene":"PMS2","reasons":[],"share":0.95,"status":"exon not read",
             "worst_exon":{"exon":"PMS2:exon3","share":0.412}},
            {"gene":"GJB2","reasons":[],"share":0.95,"status":"exon not read",
             "worst_exon":{"exon":"GJB2:exon2","share":0.7}},"#,
        )
        .replace(
            r#"{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"},"#,
            "",
        );
    let (bundle, _) = run("unread-exons-without-clinvar", &sections);

    for (gene, panel, exon, share) in [
        ("PMS2", "acmg_sf_v3.3", "PMS2:exon3", "41.2"),
        ("GJB2", "carrier", "GJB2:exon2", "70.0"),
    ] {
        let row = coverage(&bundle, gene)[0];
        assert_eq!(st(row, &["panel"]), panel);
        assert_eq!(st(row, &["state"]), "not_assessed");
        assert_eq!(st(row, &["reason"]), "not_run");
        assert_eq!(
            st(row, &["note"]),
            format!(
                "the ClinVar screen (step 06) did not run. Exon {exon} was not read ({share}% callable)"
            )
        );
    }
}

#[test]
fn coverage_note_does_not_round_an_unread_exon_up_to_the_cutoff() {
    let sections = full_sections().replace(
        r#""share":0.81,"status":"not read""#,
        r#""share":0.95,"status":"exon not read","worst_exon":{"exon":"PMS2:exon3","share":0.8999}"#,
    );
    let (bundle, _) = run("unread-exon-below-cutoff", &sections);
    let row = coverage(&bundle, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    let note = st(row, &["note"]);
    assert!(
        note.contains("PMS2:exon3 was not read (89.9% callable)"),
        "{note}"
    );
}

#[test]
fn a_carrier_or_unread_gene_with_a_pgx_call_is_partly_assessed() {
    // CFTR and VKORC1 are on the CPIC and carrier lists. At mean depth 4.2
    // the carrier screen cannot show their reads were there, so the PGx call
    // makes them partial, never assessed; CYP2C19, on no carrier list, stays
    // assessed on its call.
    let cftr = r#"{"gene":"CFTR","diplotype":"No CPIC variants found/No CPIC variants found","phenotype":"n/a","status":"normal"},"#;
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":4.2}}"#,
    )
    .replacen("\"genes\":[", &format!("\"genes\":[{cftr}"), 1);
    let (b, _) = run("carrier-pgx-low-depth", &low);
    for g in ["VKORC1", "CFTR"] {
        let row = coverage(&b, g)[0];
        assert_eq!(
            (st(row, &["state"]), st(row, &["reason"])),
            ("partial", "low_depth"),
            "{g}: {row:?}"
        );
        let note = st(row, &["note"]);
        assert!(note.contains("PGx call") && note.contains("4.2"), "{note}");
    }
    assert_eq!(st(coverage(&b, "CYP2C19")[0], &["state"]), "assessed");
    // Step 16b could not read CYP2B6: its PGx call does not make it assessed.
    let cyp2b6 = r#"{"gene":"CYP2B6","diplotype":"*1/*1","phenotype":"Normal Metabolizer","status":"normal"},"#;
    let unread = full_sections()
        .replacen("\"genes\":[", &format!("\"genes\":[{cyp2b6}"), 1)
        .replacen(
            "\"not_read\":[",
            r#""not_read":[{"gene":"CYP2B6","reasons":["segdup"],"share":0.41,"status":"not read"},"#,
            1,
        );
    let (b, _) = run("unread-pgx", &unread);
    let row = coverage(&b, "CYP2B6")[0];
    // Step 16b's own reason and callable share stay on the row.
    assert_eq!(
        (st(row, &["state"]), st(row, &["reason"])),
        ("partial", "paralog"),
        "{row:?}"
    );
    assert_eq!(get(row, &["fraction_callable"]), Some(&Value::Float(0.41)));
    let note = st(row, &["note"]);
    assert!(
        note.contains("PGx call") && note.contains("41.0%"),
        "{note}"
    );
    // Read at full depth, VKORC1 is assessed, and CFTR's row names only the
    // hit the file left out.
    let (b, _) = run(
        "carrier-pgx-read",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{cftr}"), 1),
    );
    assert_eq!(st(coverage(&b, "VKORC1")[0], &["state"]), "assessed");
    assert!(!st(coverage(&b, "CFTR")[0], &["note"]).contains("PGx call"));
}

#[test]
fn an_x_linked_dominant_gene_is_never_a_carrier_finding() {
    // MECP2 is XLD in carrier_genes.tsv: a woman with one pathogenic change
    // can be affected, so the finding is monogenic, never "carrier".
    let pos = 154_030_000;
    let sections = full_sections().replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{},",
            hit("chrX", pos, "MECP2", "het", "Pathogenic", 2, None)
        ),
        1,
    );
    let (b, _) = run("xld", &sections);
    assert!(fact(&b, "carrier", "MECP2").is_empty(), "{:?}", facts(&b));
    assert_eq!(fact(&b, "monogenic_pathogenic", "MECP2").len(), 1);
}

#[test]
fn an_ambiguous_pgx_call_is_left_out_and_its_gene_partial() {
    let ambiguous = r#"{"gene":"CYP2C9","diplotype":"*1/*2 (1 of 2 possible)","phenotype":"ambiguous: one of Normal Metabolizer, Intermediate Metabolizer","status":"ambiguous"},"#;
    let (b, _) = run(
        "pgx-ambiguous",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{ambiguous}"), 1),
    );
    assert!(fact(&b, "pgx", "CYP2C9").is_empty(), "{:?}", facts(&b));
    let row = coverage(&b, "CYP2C9")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(
        st(row, &["note"]).contains("possible diplotypes"),
        "{row:?}"
    );
}

#[test]
fn an_incomplete_pgx_call_is_left_out_and_its_gene_partial() {
    // Issue #411, plat-49: step 27 marks CYP2C19 *38/*38 `incomplete` when
    // PharmCAT never read rs4244285 (the *2 site). That call is not proven
    // normal, so it brings no reference call and no standard-dose guidance:
    // it is left out like an ambiguous call, and its gene is partial.
    let normal = r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#;
    let sections = full_sections();
    assert!(sections.contains(normal));
    let (b, _) = run(
        "pgx-incomplete",
        &sections.replace(
            normal,
            r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer [incomplete: positions not read: rs4244285]","status":"incomplete"}"#,
        ),
    );
    assert!(fact(&b, "pgx", "CYP2C19").is_empty(), "{:?}", facts(&b));
    let row = coverage(&b, "CYP2C19")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("never read"), "{row:?}");
}

#[test]
fn a_non_normal_pgx_call_with_unread_positions_keeps_its_phenotype_at_medium_confidence() {
    // Issue #411, plat-49: a non-normal call stays non-normal with the mark
    // `[incomplete: positions not read: ...]` on its phenotype. The fact
    // keeps the phenotype without the mark, on the fact and on its
    // guidance; its confidence is medium and its gene partial.
    let nat2 = r#"{"gene":"NAT2","diplotype":"*1/*1","phenotype":"Rapid Metabolizer [incomplete: positions not read: rs200893121]","status":"non-normal"},"#;
    let (b, _) = run(
        "pgx-unread-non-normal",
        &full_sections().replacen("\"genes\":[", &format!("\"genes\":[{nat2}"), 1),
    );
    let found = fact(&b, "pgx", "NAT2");
    assert_eq!(found.len(), 1, "{:?}", facts(&b));
    let f = found[0];
    assert_eq!(st(f, &["value", "phenotype"]), "Rapid Metabolizer", "{f:?}");
    assert_eq!(st(f, &["confidence", "level"]), "medium", "{f:?}");
    assert!(
        st(f, &["confidence", "basis"]).contains("rs200893121"),
        "{f:?}"
    );
    let guidance = arr(f, "drug_guidance");
    assert!(!guidance.is_empty(), "{f:?}");
    for g in guidance {
        assert_eq!(st(g, &["phenotype"]), "Rapid Metabolizer", "{g:?}");
    }
    assert!(
        !b.warnings.iter().any(|w| w.starts_with("NAT2: phenotype")),
        "{:?}",
        b.warnings
    );
    let row = coverage(&b, "NAT2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    assert!(st(row, &["note"]).contains("rs200893121"), "{row:?}");
    // The call is in the file: the note names the unread position, never a
    // call that was left out.
    assert!(!st(row, &["note"]).contains("left out"), "{row:?}");
}

#[test]
fn guidance_belongs_to_the_call_the_fact_holds() {
    // PharmCAT's report holds an outside CYP2D6 call (*1/*3) that step 27
    // did not confirm; the fact holds pypgx's probable *4/*5, so none of
    // the *1/*3 guidance goes with it.
    let (b, _) = run("guidance-stale-outside", &full_sections());
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*4/*5");
    assert!(get(d6, &["drug_guidance"]).is_none(), "{d6:?}");
    // PharmCAT's own call keeps its guidance.
    assert!(!arr(fact(&b, "pgx", "CYP2C19")[0], "drug_guidance").is_empty());
}

#[test]
fn an_outside_call_step_27_did_not_confirm_brings_no_guidance_even_on_the_same_pair() {
    // The report's outside CYP2D6 call is *1/*3, step 27 did not confirm it,
    // and pypgx's probable call is the same *1/*3: the diplotypes match, so
    // only the outside rule keeps PharmCAT's guidance off the fact.
    let same = r#"{"calls":{"PharmCAT":"not called","pypgx":"*3/*1"},"agree":null,"consensus":null,
        "probable":{"diplotype":"*3/*1","phenotype":"Intermediate Metabolizer","label":"probable (one caller: pypgx)"}}"#;
    let dir = folder_with("guidance-outside-same", &full_sections(), same);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*3/*1");
    assert!(get(d6, &["drug_guidance"]).is_none(), "{d6:?}");
}

#[test]
fn a_called_row_holding_another_pair_than_the_report_brings_no_guidance() {
    // The report's CYP2C19 call (PharmCAT's own matcher, one diplotype) is
    // *38/*38, while the row of step 27 holds *1/*2: only the diplotype
    // check keeps the *38/*38 guidance off the *1/*2 fact.
    let other = full_sections().replace(
        r#"{"gene":"CYP2C19","diplotype":"*38/*38","phenotype":"Normal Metabolizer","status":"normal"}"#,
        r#"{"gene":"CYP2C19","diplotype":"*1/*2","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let (b, _) = run("guidance-other-pair", &other);
    let c19 = fact(&b, "pgx", "CYP2C19")[0];
    assert_eq!(st(c19, &["value", "diplotype"]), "*1/*2");
    assert!(get(c19, &["drug_guidance"]).is_none(), "{c19:?}");
}

#[test]
fn a_consensus_handed_over_replaces_an_ambiguous_cyp2d6_row() {
    // Step 27 marks CYP2D6 ambiguous, but the two read-level callers agree
    // on *4/*5 and step 36 handed it to PharmCAT: the fact is *4/*5 at high
    // confidence, without the ambiguous row's diplotype or phenotype.
    let ambiguous = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4 (1 of 2 possible)","phenotype":"ambiguous: one of Normal Metabolizer, Intermediate Metabolizer","status":"ambiguous"}"#,
    );
    let agreed = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*5","Cyrius":"*4/*5"},"agree":true,
        "consensus":{"result":"*4/*5","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-ambiguous-handed", &ambiguous, agreed);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*4/*5", "{d6:?}");
    assert!(get(d6, &["value", "phenotype"]).is_none(), "{d6:?}");
    assert_eq!(st(d6, &["confidence", "level"]), "high", "{d6:?}");
    assert!(format!("{:?}", get(d6, &["evidence", "tools"])).contains("Cyrius"));
    assert_eq!(st(coverage(&b, "CYP2D6")[0], &["state"]), "assessed");
}

#[test]
fn cftrs_no_cpic_variants_label_is_a_reference_call() {
    assert_eq!(
        og_facts::build::pgx_call_state("CFTR", "No CPIC variants found/No CPIC variants found"),
        "ref"
    );
    assert_eq!(
        og_facts::build::pgx_call_state("CFTR", "No CPIC variants found/G551D"),
        "alt"
    );
}

#[test]
fn a_left_out_hit_makes_a_not_assessed_gene_partial() {
    // At mean depth 4.2 GJB2 is not assessed; a GJB2 hit whose REF is not
    // the reference's is left out, so a call was made: the gene is partial.
    let pos = 20_190_000;
    let low = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":4.2}}"#,
    )
    .replacen(
        "\"hits\":[",
        &format!(
            "\"hits\":[{},",
            hit("chr13", pos, "GJB2", "het", "Pathogenic", 2, Some("N"))
        ),
        1,
    );
    let (b, _) = run("left-out-not-assessed", &low);
    let row = coverage(&b, "GJB2")[0];
    assert_eq!(st(row, &["state"]), "partial", "{row:?}");
    let note = st(row, &["note"]);
    assert!(note.contains("4.2") && note.contains("left out"), "{note}");
}

#[test]
fn a_sample_name_longer_than_ownhealth_holds_is_refused() {
    let long = "S".repeat(65);
    let dir = folder("long-sample", &full_sections().replace(SAMPLE, &long));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(SAMPLE, &long);
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let e = build(&long, &dir, &panels(), &mut genome())
        .err()
        .expect("refused");
    assert!(e.contains("65 characters"), "{e}");
}

#[test]
fn the_consensus_confirms_only_the_cyp2d6_call_it_agrees_with() {
    // PharmCAT's table holds *1/*4, while the two read-level callers agreed
    // on *4/*5 and step 36 handed theirs over: the fact keeps *1/*4, and
    // the consensus's high confidence and callers do not go with it.
    let called = full_sections().replace(
        r#"{"gene":"CYP2D6","diplotype":"Unknown/Unknown","phenotype":"No Result","status":"not called"}"#,
        r#"{"gene":"CYP2D6","diplotype":"*1/*4","phenotype":"Intermediate Metabolizer","status":"non-normal"}"#,
    );
    let other = r#"{"calls":{"PharmCAT":"*1/*4","pypgx":"*4/*5","Cyrius":"*4/*5"},"agree":true,
        "consensus":{"result":"*4/*5","passed_to_pharmcat":true,"reason":"pypgx and Cyrius agree","source":null},"probable":null}"#;
    let dir = folder_with("d6-passed-other", &called, other);
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    let d6 = fact(&b, "pgx", "CYP2D6")[0];
    assert_eq!(st(d6, &["value", "diplotype"]), "*1/*4");
    assert_eq!(st(d6, &["confidence", "level"]), "medium", "{d6:?}");
    assert!(!format!("{:?}", get(d6, &["evidence", "tools"])).contains("Cyrius"));
}

#[test]
fn an_exome_is_assay_type_wes() {
    // og summary marks an exome's coverage section `on_target` (the run
    // manifest says WES, or mosdepth's regions are a capture), so the mean
    // depth is the on-target one and the assay is an exome.
    let wes = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":99.0,"on_target":true}}"#,
    );
    let (b, _) = run("wes", &wes);
    assert_eq!(st(&b.doc, &["assay", "type"]), "wes");
    assert_eq!(
        get(&b.doc, &["assay", "mean_depth"]),
        Some(&Value::Float(99.0))
    );
    let schema_text =
        std::fs::read_to_string(repo().join("assets/ownhealth/genome-facts.v1.json")).unwrap();
    let schema = json::loads(&schema_text).unwrap();
    let errors = og_dev::schema::validate(&schema, &b.doc).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    // A whole genome's section has no `on_target` key; a false one is not an exome either.
    let wgs = swap(
        "coverage",
        r#""coverage":{"state":"ok","data":{"mean_depth":31.5,"on_target":false}}"#,
    );
    let (b, _) = run("wes-false", &wgs);
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn a_wes_manifest_is_an_exome_without_coverage() {
    // The run manifest says WES but no coverage section is ok (mosdepth was
    // not in --tools): the reads still make it a sequenced run, and the
    // manifest makes it an exome, as for og summary's Coverage::read.
    let dir = folder("wes-no-coverage", &swap("coverage", ""));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(
            r#"["run","git_commit","abc1234"]"#,
            r#"["run","git_commit","abc1234"],["run","model_type","WES"]"#,
        );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wes");
    // A WGS row is not an exome.
    let dir = folder("wgs-no-coverage", &swap("coverage", ""));
    let summary = std::fs::read_to_string(dir.join("summary.json"))
        .unwrap()
        .replace(
            r#"["run","git_commit","abc1234"]"#,
            r#"["run","git_commit","abc1234"],["run","model_type","WGS"]"#,
        );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let b = build(SAMPLE, &dir, &panels(), &mut genome()).expect("builds");
    assert_eq!(st(&b.doc, &["assay", "type"]), "wgs");
}

#[test]
fn secondary_findings_opt_out_refuses_a_previous_summary() {
    let panels = panels();
    let (myh7, _) = panels
        .sensitive
        .iter()
        .find(|(span, _)| span.gene == "MYH7")
        .unwrap();
    let cardiac = hit(
        &myh7.chrom,
        myh7.start + 1,
        "MYH7",
        "het",
        "Pathogenic",
        2,
        None,
    );
    let sections = format!(r#""clinvar":{{"state":"ok","data":{{"hits":[{cardiac}]}}}}"#);
    let cardiac_dir = folder("sf-opt-out-cardiac", &sections);
    let result = build(SAMPLE, &cardiac_dir, &panels, &mut genome()).unwrap();
    assert_eq!(fact(&result, "carrier", "MYH7").len(), 1);

    let (r, a) = snv(32_320_000);
    let sections = format!(
        "{},\"cpsr\":{{\"state\":\"ok\",\"data\":{{\"plp\":[{{\"gene\":\"BRCA2\",\"variant\":\"chr13:32320000 {r}>{a}\"}}]}}}}",
        full_sections(),
    );
    let d = folder("sf-opt-out", &sections);
    let result = build(SAMPLE, &d, &panels, &mut genome()).unwrap();
    assert_eq!(fact(&result, "acmg_sf", "BRCA2").len(), 1);
    std::fs::write(d.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let result = build(SAMPLE, &d, &panels, &mut genome());
    assert!(matches!(result, Err(e) if e.contains("filtered summary")));

    for dir in [&d, &cardiac_dir] {
        let path = dir.join("summary.json");
        let mut body = std::fs::read_to_string(&path).unwrap();
        body.insert_str(1, "\"secondary_findings\":false,");
        std::fs::write(path, body).unwrap();
    }
    let tgf = panels
        .sensitive
        .iter()
        .find(|(span, group)| span.gene == "TGFBR1" && group == "acmg_sf_cardiovascular")
        .unwrap()
        .0
        .clone();
    let pos = tgf.start + 1;
    let hit = hit(&tgf.chrom, pos, "TGFBR1", "het", "Pathogenic", 2, None);
    let (r, a) = snv(pos);
    let vascular_dir = folder(
        "sf-opt-out-tgfbr1",
        &format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{hit}]}}}},
            "cpsr":{{"state":"ok","data":{{"plp":[{{"gene":"TGFBR1","variant":"{}:{pos} {r}>{a}"}}]}}}}"#,
            tgf.chrom
        ),
    );
    let path = vascular_dir.join("summary.json");
    let mut body = std::fs::read_to_string(&path).unwrap();
    body.insert_str(1, "\"secondary_findings\":false,");
    std::fs::write(path, body).unwrap();
    let vascular = build(SAMPLE, &vascular_dir, &panels, &mut genome()).unwrap();
    let primary = fact(&vascular, "monogenic_pathogenic", "TGFBR1");
    assert_eq!(primary.len(), 1);
    assert_eq!(
        st(primary[0], &["sensitivity", "reason"]),
        "cancer_predisposition"
    );
    std::fs::remove_dir_all(vascular_dir).unwrap();

    let cancer = build(SAMPLE, &d, &panels, &mut genome()).unwrap();
    assert!(fact(&cancer, "acmg_sf", "BRCA2").is_empty());
    assert_eq!(fact(&cancer, "monogenic_pathogenic", "BRCA2").len(), 1);
    assert!(arr(&cancer.doc, "files").is_empty());
    let cardiac = build(SAMPLE, &cardiac_dir, &panels, &mut genome()).unwrap();
    assert!(facts(&cardiac).iter().all(|f| st(f, &["gene"]) != "MYH7"));
    std::fs::remove_dir_all(d).unwrap();
    std::fs::remove_dir_all(cardiac_dir).unwrap();
}

#[test]
fn secondary_findings_opt_out_preserves_cpic_coverage() {
    let dir = folder(
        "sf-opt-out-pgx",
        r#""cpic":{"state":"ok","data":{"genes":[
            {"gene":"RYR1","diplotype":"*1/*2","phenotype":"Malignant Hyperthermia Susceptibility","status":"non-normal"},
            {"gene":"CACNA1S","diplotype":"Reference/Reference","phenotype":"Uncertain Susceptibility","status":"normal"}
        ]}}"#,
    );
    std::fs::write(
        dir.join(og_summary::secondary_findings::PREFERENCE),
        "false\n",
    )
    .unwrap();
    let path = dir.join("summary.json");
    let mut summary = std::fs::read_to_string(&path).unwrap();
    summary.insert_str(1, "\"secondary_findings\":false,");
    std::fs::write(path, summary).unwrap();

    let built = build(SAMPLE, &dir, &panels(), &mut genome()).unwrap();
    for (gene, state) in [("RYR1", "alt"), ("CACNA1S", "ref")] {
        let rows = fact(&built, "pgx", gene);
        assert_eq!(rows.len(), 1, "{gene} PGx fact");
        assert_eq!(st(rows[0], &["value", "call_state"]), state, "{gene}");
        let covered = coverage(&built, gene);
        assert_eq!(covered.len(), 1, "{gene} coverage");
        assert_eq!(st(covered[0], &["panel"]), "cpic", "{gene}");
        assert_eq!(st(covered[0], &["state"]), "assessed", "{gene}");
    }
    assert!(coverage(&built, "MYH7").is_empty());
    std::fs::remove_dir_all(dir).unwrap();
}

const CALLABILITY_PERCENT_CASES: [(&str, f64, &str); 11] = [
    ("below", 0.8999, "89.9"),
    ("rounds-up", 0.89995, "89.9"),
    ("equal", 0.9, "90.0"),
    ("above", 0.90004, "90.0"),
    ("empty", 0.0, "0.0"),
    ("one-base", 1.0, "100.0"),
    ("ordinary", 0.4286, "42.9"),
    ("above-rounds", 0.9009, "90.1"),
    ("tiny", 5e-20, "<0.1"),
    ("under-precision", 0.0009, "<0.1"),
    ("at-precision", 0.001, "0.1"),
];

#[test]
fn coverage_keeps_unread_exons_for_each_hla_and_cpic_route() {
    let mut failures = Vec::new();
    for (tag, call_state, hla_state) in [
        ("present", "ok", "partial"),
        ("typed", "ok", "assessed"),
        ("missing", "missing", "not_assessed"),
    ] {
        let mut sections = full_sections()
            .replacen(
                "\"hla\":{\"state\":\"ok\"",
                &format!("\"hla\":{{\"state\":\"{call_state}\""),
                1,
            )
            .replacen(
                "\"cpic\":{\"state\":\"ok\"",
                &format!("\"cpic\":{{\"state\":\"{call_state}\""),
                1,
            );
        if tag == "typed" {
            sections = sections.replacen(r#""state":"not_determined""#, r#""state":"absent""#, 1);
        }
        for (edge, share, display) in CALLABILITY_PERCENT_CASES {
            let rows = ["HLA-A", "CYP2B6", "VKORC1", "GJB2", "OR4F5"].map(|gene| {
                format!(
                    r#"{{"gene":"{gene}","reasons":[],"share":0.95,"status":"exon not read","worst_exon":{{"exon":"{gene}:exon2","share":{share}}}}}"#
                )
            });
            let owned = format!(
                r#""not_read_owned":[{{"gene":"CYP2D6","owner":"pypgx","share":0.95,"status":"exon not read",
                    "worst_exon":{{"exon":"CYP2D6:exon2","share":{share}}}}}]"#
            );
            let sections = sections
                .replace(
                    r#"{"gene":"OR4F5","reasons":["segdup"],"share":0.0,"status":"not read"},"#,
                    "",
                )
                .replacen(
                    r#""not_read":["#,
                    &format!(r#""not_read":[{},"#, rows.join(",")),
                    1,
                )
                .replacen(r#""not_read_owned":[]"#, &owned, 1);
            let (bundle, _) = run(&format!("coverage-exon-path-{tag}-{edge}"), &sections);
            let pgx_state = if call_state == "ok" {
                "partial"
            } else {
                "not_assessed"
            };
            for (gene, state) in [
                ("HLA-A", hla_state),
                ("CYP2B6", "not_assessed"),
                ("VKORC1", pgx_state),
                ("CYP2D6", pgx_state),
                ("GJB2", "partial"),
                ("OR4F5", "partial"),
            ] {
                let row = coverage(&bundle, gene)[0];
                let exon = format!("{gene}:exon2 was not read ({display}% callable)");
                if st(row, &["state"]) != state
                    || get(row, &["note"]).is_none()
                    || st(row, &["note"]).matches(&exon).count() != 1
                {
                    failures.push(format!(
                        "{tag} {edge} {gene}: expected {state} with the exon once, got {row:?}"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn coverage_percentages_respect_the_cutoff_and_round_to_the_nearest_when_possible() {
    let mut failures = Vec::new();
    for (tag, share, display) in CALLABILITY_PERCENT_CASES {
        let sections = full_sections().replace(
            r#""share":0.81,"status":"not read""#,
            &format!(
                r#""share":{share},"status":"not read","worst_exon":{{"exon":"PMS2:exon3","share":{share}}}"#
            ),
        );
        let (bundle, _) = run(&format!("coverage-percent-{tag}"), &sections);
        let note = st(coverage(&bundle, "PMS2")[0], &["note"]);
        if !note.starts_with(&format!("{display}% of the gene"))
            || !note.ends_with(&format!("PMS2:exon3 was not read ({display}% callable)"))
        {
            failures.push(format!(
                "{tag}: expected {display}% for the body and exon, got {note}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn ownhealth_keeps_the_unread_exon_at_the_note_limit() {
    let reasons = "é".repeat(2500);
    let sections = full_sections().replace(
        r#"{"gene":"PMS2","reasons":["segdup"],"share":0.81,"status":"not read"}"#,
        &format!(
            r#"{{"gene":"PMS2","reasons":["segdup","{reasons}"],"share":0.81,"status":"not read",
                "worst_exon":{{"exon":"PMS2:exon3","share":0.89995}}}}"#
        ),
    );
    let (bundle, _) = run("unread-exon-with-long-note", &sections);
    let row = coverage(&bundle, "PMS2")[0];
    assert_eq!(st(row, &["state"]), "partial");
    assert_eq!(st(row, &["reason"]), "paralog");
    let note = st(row, &["note"]);
    assert!(note.chars().count() <= 2000);
    assert!(note.starts_with("81.0% of the gene had"));
    assert!(
        note.ends_with("Exon PMS2:exon3 was not read (89.9% callable)"),
        "the full exon must survive the note limit"
    );
}

#[test]
fn ownhealth_uses_nonzero_coverage_from_the_raw_body_counts() {
    use og_summary::collect::sections::{Callability, CatalogRow, Data};

    let catalog = [CatalogRow {
        gene: "PMS2".into(),
        hgnc_id: ".".into(),
        chrom: "chr7".into(),
        start: "0".into(),
        reasons: "segdup".into(),
        owner: ".".into(),
        table: None,
    }];
    let mut observed = Vec::new();
    for count in [0, 1] {
        let dir = folder(&format!("body-counts-{count}"), &full_sections());
        let table = dir.join("callability.tsv");
        std::fs::write(
            &table,
            format!("#chrom\tstart\tend\tregion\t10X\nchr7\t0\t50000\tPMS2\t{count}\n"),
        )
        .unwrap();
        let collected = Callability::read(&catalog, table.to_str().unwrap()).unwrap();
        let data = pycompat::json::dumps(
            &Data::Callability(collected).to_json(),
            &pycompat::json::Dump::default(),
        )
        .unwrap();
        let sections = swap(
            "callability",
            &format!(r#""callability":{{"state":"ok","data":{data}}}"#),
        );
        let (bundle, _) = run(&format!("fact-from-body-counts-{count}"), &sections);
        observed.push(st(coverage(&bundle, "PMS2")[0], &["state"]).to_owned());
    }
    assert_eq!(observed, ["not_assessed", "partial"]);
}

#[test]
fn ownhealth_distinguishes_dedicated_caller_run_states() {
    let mut failures = Vec::new();
    for (tag, status, expected_note) in [
        (
            "ran",
            r#","owner_status":"ran""#,
            "the dedicated caller (pypgx, step 32) ran",
        ),
        (
            "absent",
            r#","owner_status":"not run""#,
            "the dedicated caller (pypgx, step 32) did not run",
        ),
        (
            "stale",
            r#","owner_status":"from an earlier run""#,
            "the dedicated caller (pypgx, step 32) has a result from an earlier run",
        ),
        (
            "legacy",
            "",
            "run status of the dedicated caller (pypgx, step 32) is unknown",
        ),
        (
            "null",
            r#","owner_status":null"#,
            "run status of the dedicated caller (pypgx, step 32) is unknown",
        ),
    ] {
        for (share, positive) in [(0.0, false), (0.4286, true)] {
            let owned = format!(
                r#""not_read_owned":[{{"gene":"TESTGENE","owner":"pypgx","owner_step":"32"{status},"share":{share},"status":"not read"}}]"#
            );
            let sections = full_sections().replacen(r#""not_read_owned":[]"#, &owned, 1);
            let (bundle, _) = run(&format!("owner-{tag}-{positive}"), &sections);
            let row = coverage(&bundle, "TESTGENE")[0];
            let state = if positive || tag == "ran" {
                "partial"
            } else {
                "not_assessed"
            };
            if st(row, &["state"]) != state || !st(row, &["note"]).contains(expected_note) {
                failures.push(format!(
                    "{tag}, {share}: expected {state} and {expected_note}, got {row:?}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
