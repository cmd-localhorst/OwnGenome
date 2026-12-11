//! The privacy rules of `og mcp`, as pairs: two genome folders that differ
//! only in a result the server keeps closed must give the same bytes. Each
//! pair also has its control, the same pair with the result opened, which
//! must differ, so a pair that cannot tell the two apart fails.
//!
//! The summaries use the public synthetic fixture
//! `tests/parity/golden/summary-collect/all/all.json` and case-specific
//! synthetic rows. The gene lists come from the checkout's `assets/`.
//!
//! The red control (Guard's rust job): built with `planted-count-closed`,
//! og_findings counts one closed result, and `a_closed_act_result_leaves_no_trace`
//! must fail.

use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

const HASH: &str = "0123456789abcdef0123456789abcdef01234567";
const SHOWN: &str = "cd /d && /x/scripts/run-all.sh S1 male";
const OPTED_OUT: &str = "cd /d && CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S1 male";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn fixture() -> Value {
    let p = repo().join("tests/parity/golden/summary-collect/all/all.json");
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The fixture with only `sections` kept, its ClinVar hits limited to
/// `genes`, and its CPSR rows (results to act on) limited to `cpsr`.
fn summary(genes: &[&str], cpsr: &[&str]) -> Value {
    let mut v = fixture();
    let all = v["sections"].as_object().unwrap().clone();
    let mut kept = serde_json::Map::new();
    let mut clinvar = all["clinvar"].clone();
    let hits: Vec<Value> = clinvar["data"]["hits"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|h| genes.contains(&h["gene"].as_str().unwrap()))
        .cloned()
        .collect();
    assert_eq!(
        hits.len(),
        genes.len(),
        "the fixture has a hit in each of {genes:?}"
    );
    clinvar["data"]["count"] = json!(hits.len());
    clinvar["data"]["hits"] = Value::Array(hits);
    kept.insert("clinvar".into(), clinvar);
    if !cpsr.is_empty() {
        let mut c = all["cpsr"].clone();
        let plp: Vec<Value> = c["data"]["plp"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| cpsr.contains(&r["gene"].as_str().unwrap()))
            .cloned()
            .collect();
        c["data"]["plp"] = Value::Array(plp);
        kept.insert("cpsr".into(), c);
    }
    v["sections"] = Value::Object(kept);
    v
}

struct Genome {
    dir: PathBuf,
}

impl Drop for Genome {
    fn drop(&mut self) {
        let _ = std::fs::set_permissions(&self.dir, std::fs::Permissions::from_mode(0o700));
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The `logs/run_status.tsv` of a run started with `command`, with every
/// switch named on its `switches` line (`None`: no such line) and `extra`
/// meta lines.
fn status(command: &str, switches: Option<&str>, extra: &str) -> String {
    let switches = switches.map_or_else(String::new, |s| format!("meta\tswitches\t{s}\n"));
    format!(
        "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcommand\t{command}\n{switches}{extra}meta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\n"
    )
}

fn all_switches() -> String {
    og_recheck::rerun::SWITCHES.join(" ")
}

/// A genome folder with folder `S1` holding `summary` and a run started
/// with `command`.
fn genome(name: &str, summary: &Value, command: &str) -> Genome {
    genome_status(
        name,
        summary,
        &status(command, Some(&all_switches()), ""),
        None,
    )
}

/// A genome folder with folder `S1` holding `summary`, `run_status` as its
/// `logs/run_status.tsv`, and `saved` as its saved secondary-findings
/// preference.
fn genome_status(name: &str, summary: &Value, run_status: &str, saved: Option<&str>) -> Genome {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-mcp-privacy-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let s1 = dir.join("genomes/S1");
    std::fs::create_dir_all(s1.join("logs")).unwrap();
    std::fs::write(s1.join("summary.json"), summary.to_string()).unwrap();
    std::fs::write(s1.join("logs/run_status.tsv"), run_status).unwrap();
    if let Some(saved) = saved {
        std::fs::write(s1.join(".owngenome-secondary-findings"), saved).unwrap();
    }
    std::fs::create_dir_all(dir.join("state")).unwrap();
    Genome { dir }
}

fn server(g: &Genome, open: &[Kind]) -> Server {
    let settings = Settings {
        genome_dir: std::fs::canonicalize(g.dir.join("genomes")).unwrap(),
        state_dir: std::fs::canonicalize(g.dir.join("state")).unwrap(),
        assets: Some(repo().join("assets")),
        share: Share::Findings,
        samples: BTreeMap::from([("me".to_owned(), "S1".to_owned())]),
        open: BTreeMap::from([(
            "me".to_owned(),
            open.iter().copied().collect::<BTreeSet<_>>(),
        )]),
    };
    Server::new(og_mcp::env(settings, HASH).map_err(|e| e.0).unwrap())
}

/// The answer as the client gets it, and whether it is an error.
fn call(s: &Server, tool: &str, args: Value) -> (String, bool) {
    let Value::Object(a) = args else {
        panic!("arguments are an object")
    };
    let (r, _, _) = s.call(tool, Some(a)).expect("a listed tool");
    (serde_json::to_string(&r).unwrap(), r.is_error == Some(true))
}

fn structured(s: &Server, tool: &str, args: Value) -> Value {
    let Value::Object(a) = args else {
        panic!("arguments are an object")
    };
    let (r, _, _) = s.call(tool, Some(a)).expect("a listed tool");
    assert_ne!(r.is_error, Some(true), "{r:?}");
    r.structured_content.unwrap()
}

/// Every answer both tools give on the first pages.
fn answers(s: &Server) -> Vec<String> {
    let mut out = vec![call(s, "og_status", json!({})).0];
    for args in [
        json!({}),
        json!({"limit": 50}),
        json!({"level": "act"}),
        json!({"level": "review", "limit": 50}),
        json!({"limit": 1, "offset": 1}),
    ] {
        out.push(call(s, "og_findings", args).0);
    }
    out
}

fn ids(v: &Value) -> Vec<String> {
    v["items"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["id"].as_str().unwrap().to_owned())
        .collect()
}

fn synthetic_hit(gene: &str, chrom: &str, pos: u64, alleles: [&str; 2], genotype: &str) -> Value {
    json!({
        "gene": gene, "chrom": chrom, "pos": pos, "ref": alleles[0], "alt": alleles[1],
        "genotype": genotype, "significance": "Pathogenic", "stars": 3, "dp": 30, "gq": 90
    })
}

fn add_secondary_finding(summary: &mut Value, gene: &str, variant: &str, genotype: &str) {
    summary["sections"]["clinical"] = json!({
        "title": "Clinical filter", "step": "23", "state": "ok",
        "data": {"acmg_sf": {
            "version": "ACMG SF", "clinvar_hits": [{
                "gene": gene, "variant": variant, "genotype": genotype, "significance": "Pathogenic"
            }], "high_impact": [], "structural": [], "not_reported": []
        }}
    });
}

#[test]
fn dominant_ret_allele_stays_in_review_without_an_open_secondary_finding() {
    let mut v = summary(&[], &[]);
    let mut hit = synthetic_hit("RET", "chr10", 43610000, ["C", "T"], "het");
    hit["clinvar_condition"] = json!("Multiple endocrine neoplasia type 2");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    v["sections"]["carrier"] = json!({
        "title": "Carrier list", "step": "06", "state": "ok",
        "data": {"carriers": [{
            "gene": "RET", "variant": "chr10:43610000 C>T", "genotype": "het",
            "inheritance": "AR", "dominant": "AD", "condition": "Hirschsprung disease; and 1 other",
            "significance": "Pathogenic", "stars": 3
        }]}
    });
    let both = [Kind::Act, Kind::Sensitive];
    let no_sf = genome("ret-review", &v, SHOWN);
    let ret = |g: &Genome, open: &[Kind], level: &str| {
        structured(
            &server(g, open),
            "og_findings",
            json!({"gene": "RET", "level": level}),
        )
    };
    let review = ret(&no_sf, &both, "review");
    assert_eq!(ids(&review), ["clinvar-ret-chr10-43610000-c-t"], "{review}");
    assert_eq!(review["total"], 1);
    assert_eq!(ret(&no_sf, &both, "carrier")["total"], 0);

    add_secondary_finding(&mut v, "RET", "chr10:43610000 C>T", "het");
    let with_sf = genome("ret-act", &v, SHOWN);
    let act = ret(&with_sf, &both, "act");
    assert_eq!(ids(&act), ["sf-ret-chr10-43610000-c-t"], "{act}");
    assert_eq!(ret(&with_sf, &both, "review")["total"], 0);
    assert_eq!(ret(&with_sf, &both, "carrier")["total"], 0);
    let with_optout = genome("ret-optout", &v, OPTED_OUT);
    assert_eq!(ret(&with_optout, &both, "review")["total"], 0);
    assert_eq!(ret(&with_optout, &both, "carrier")["total"], 0);
    assert_eq!(ret(&with_optout, &both, "act")["total"], 0);
    let baseline = genome("ret-closed-baseline", &summary(&[], &[]), SHOWN);
    assert_eq!(
        answers(&server(&with_sf, &[Kind::Sensitive])),
        answers(&server(&baseline, &[Kind::Sensitive]))
    );
}

#[test]
fn a_grouped_finding_keeps_clinvar_evidence_after_cpsr_evidence() {
    let mut v = summary(&[], &["APC"]);
    let mut hit = synthetic_hit("APC", "chr5", 112000000, ["A", "G"], "het");
    hit["clinvar_condition"] = json!("Synthetic test condition");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    v["sections"]["cpsr"]["data"]["plp"][0] = json!({
        "gene": "APC", "variant": "chr5:112000000 A>G", "genotype": "het",
        "final": "Pathogenic", "authority": "CPSR", "clinvar": "Pathogenic",
        "cpsr": "Likely pathogenic", "inheritance": "AD"
    });
    let g = genome("merged-evidence", &v, SHOWN);
    let result = structured(
        &server(&g, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"gene": "APC"}),
    );
    assert_eq!(result["total"], 1, "{result}");
    let item = &result["items"][0];
    let evidence = item["evidence"].as_array().unwrap();
    assert!(
        evidence
            .iter()
            .any(|e| e["value"] == "Synthetic test condition"),
        "{item}"
    );
    assert!(item.get("evidence_omitted").is_none(), "{item}");
}

#[test]
fn same_allele_keeps_visible_source_genes() {
    let mut v = summary(&[], &[]);
    let hit = synthetic_hit("BRCA1,NBR2", "chr17", 1234567, ["A", "G"], "het");
    v["sections"]["clinvar"]["data"]["hits"] = json!([hit]);
    v["sections"]["clinvar"]["data"]["count"] = json!(1);
    let both = [Kind::Act, Kind::Sensitive];
    let before = genome("multi-gene-clinvar", &v, SHOWN);
    let for_gene = |g: &Genome, can_open: &[Kind], gene: &str| {
        structured(&server(g, can_open), "og_findings", json!({"gene": gene}))
    };
    assert_eq!(for_gene(&before, &both, "NBR2")["total"], 1);

    add_secondary_finding(&mut v, "BRCA1", "chr17:1234567 A>G", "het");
    let after = genome("multi-gene-grouped", &v, SHOWN);
    let act = for_gene(&after, &both, "BRCA1");
    assert_eq!(act["total"], 1, "{act}");
    assert_eq!(ids(&act), ["sf-brca1-chr17-1234567-a-g"], "{act}");
    let via_other_gene = for_gene(&after, &both, "NBR2");
    assert_eq!(ids(&via_other_gene), ids(&act), "{via_other_gene}");
    assert_eq!(for_gene(&after, &[Kind::Sensitive], "NBR2")["total"], 0);
}

#[test]
fn same_position_hfe_alleles_keep_separate_dispositions() {
    let mut v = summary(&[], &[]);
    let a = synthetic_hit("HFE", "chr6", 26092913, ["G", "A"], "hom");
    let t = synthetic_hit("HFE", "chr6", 26092913, ["G", "T"], "het");
    v["sections"]["clinvar"]["data"]["hits"] = json!([a, t]);
    v["sections"]["clinvar"]["data"]["count"] = json!(2);
    add_secondary_finding(&mut v, "HFE", "chr6:26092913 G>A", "hom");
    let g = genome("hfe-distinct-alleles", &v, SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let out = structured(&s, "og_findings", json!({"gene": "HFE"}));
    assert_eq!(out["total"], 2, "{out}");
    assert_eq!(out["counts"]["act"], 1);
    assert_eq!(out["counts"]["review"], 1);
    assert_eq!(
        ids(&out),
        ["sf-hfe-chr6-26092913-g-a", "clinvar-hfe-chr6-26092913-g-t"]
    );
    let review = structured(&s, "og_findings", json!({"gene": "HFE", "level": "review"}));
    assert_eq!(ids(&review), ["clinvar-hfe-chr6-26092913-g-t"], "{review}");
}

#[test]
fn secondary_findings_opted_out_leave_no_trace() {
    // BTD is an ACMG SF gene outside the sensitive list: only the run's
    // opt-out closes it, and it must close it although sensitive is open.
    let both = [Kind::Act, Kind::Sensitive];
    let a = genome("sf-a", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let b = genome("sf-b", &summary(&["CFTR", "GJB2", "BTD"], &[]), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
    let shown = genome("sf-shown", &summary(&["CFTR", "GJB2", "BTD"], &[]), SHOWN);
    let v = structured(&server(&shown, &both), "og_findings", json!({"limit": 50}));
    assert!(ids(&v).iter().any(|i| i.contains("btd")), "control: {v}");
    // An unknown setting (no command recorded) closes it too.
    let unknown = genome("sf-unknown", &summary(&["CFTR", "GJB2", "BTD"], &[]), "");
    assert_eq!(
        answers(&server(&a, &both))[1..],
        answers(&server(&unknown, &both))[1..]
    );
}

#[test]
fn a_closed_act_result_leaves_no_trace() {
    // APC: a result to act on (CPSR), in a gene no other row names.
    let sensitive = [Kind::Sensitive];
    let a = genome("act-a", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    let mut with_cpsr = summary(&["CFTR", "GJB2"], &["APC"]);
    let apc = &mut with_cpsr["sections"]["cpsr"]["data"]["plp"][0];
    apc["final"] = json!("Pathogenic");
    apc["clinvar"] = json!("Pathogenic");
    let b = genome("act-b", &with_cpsr, SHOWN);
    assert_eq!(
        answers(&server(&a, &sensitive)),
        answers(&server(&b, &sensitive))
    );
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({}),
    );
    assert!(
        v["items"].as_array().unwrap().iter().any(|item| {
            item["level"] == "act"
                && item["id"]
                    .as_str()
                    .is_some_and(|id| id.starts_with("cpsr-apc"))
        }),
        "control: {v}"
    );
    // A ClinVar hit in the gene of a closed result to act on is closed
    // with it (rule 4). Give MUTYH a confirmed synthetic secondary
    // finding so the fixture tests the act gate independently.
    let mut with_sf = summary(&["CFTR", "GJB2", "MUTYH"], &[]);
    let variant = "chr1:45332000 G>A";
    with_sf["sections"]["clinical"] = json!({
        "state": "ok",
        "data": { "acmg_sf": {
            "clinvar_hits": [{
                "gene": "MUTYH",
                "variant": variant,
                "genotype": "hom",
                "significance": "Pathogenic",
                "low_confidence": false,
                "clinical_assessment": {
                    "version": 4,
                    "outcome": "hom",
                    "witness": [variant]
                }
            }],
            "high_impact": []
        }}
    });
    let c = genome("act-c", &with_sf, SHOWN);
    let v = structured(
        &server(&c, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"limit": 50}),
    );
    assert!(
        v["items"].as_array().unwrap().iter().any(|item| {
            item["level"] == "act"
                && item["id"]
                    .as_str()
                    .is_some_and(|id| id.starts_with("sf-mutyh"))
        }),
        "control: {v}"
    );
    assert_eq!(
        answers(&server(&a, &sensitive)),
        answers(&server(&c, &sensitive))
    );
    // The shown rows still come back.
    let v = structured(&server(&b, &sensitive), "og_findings", json!({}));
    assert_eq!(v["total"], 2, "{v}");
    assert_eq!(v["closed"], json!(["act"]));
}

#[test]
fn conflicting_carrier_rows_still_hide_a_closed_act_result() {
    // This malformed summary gives the same allele two conflicting genotypes.
    let variant = "chr7:1000 C>T";
    let carrier = |genotype| {
        json!({
            "gene": "CFTR",
            "variant": variant,
            "genotype": genotype,
            "inheritance": "AR",
            "significance": "Pathogenic",
            "stars": 2
        })
    };
    let mut homozygous = carrier("hom");
    homozygous["clinical_assessment"] = json!({
        "version": 4,
        "outcome": "hom",
        "witness": [variant]
    });
    let baseline = summary(&["GJB2"], &[]);
    let mut conflicting = baseline.clone();
    conflicting["sections"]["carrier"] = json!({
        "title": "Carrier list",
        "step": "06",
        "state": "ok",
        "data": {
            "carriers": [carrier("het")],
            "hom_or_hemizygous": [homozygous]
        }
    });
    let a = genome("duplicate-carrier-a", &baseline, SHOWN);
    let b = genome("duplicate-carrier-b", &conflicting, SHOWN);
    let result = |g: &Genome, open: &[Kind]| {
        structured(&server(g, open), "og_findings", json!({"limit": 50}))
    };
    let sensitive = [Kind::Sensitive];
    assert_eq!(result(&a, &sensitive), result(&b, &sensitive));
    let opened = result(&b, &[Kind::Act, Kind::Sensitive]);
    assert_eq!(
        ids(&opened).iter().filter(|id| id.contains("cftr")).count(),
        1
    );
}

#[test]
fn an_unlisted_sample_is_refused_the_same_way() {
    let g = genome("unlisted", &summary(&["CFTR"], &[]), SHOWN);
    std::fs::create_dir_all(g.dir.join("genomes/S2")).unwrap();
    std::fs::copy(
        g.dir.join("genomes/S1/summary.json"),
        g.dir.join("genomes/S2/summary.json"),
    )
    .unwrap();
    let s = server(&g, &[]);
    for tool in ["og_status", "og_findings"] {
        let (none, e1) = call(&s, tool, json!({"sample": "nobody"}));
        let (folder, e2) = call(&s, tool, json!({"sample": "S2"}));
        let (real_folder, e3) = call(&s, tool, json!({"sample": "S1"}));
        assert!(
            e1 && e2 && e3,
            "{tool}: every name but the alias is refused"
        );
        assert_eq!(none, folder);
        assert_eq!(none, real_folder);
        assert!(none.contains("unknown_sample"));
        let (ok, e) = call(&s, tool, json!({"sample": "me"}));
        assert!(!e, "control: {ok}");
    }
}

#[test]
fn counts_pages_and_related_come_from_shown_rows_only() {
    // The whole fixture, sensitive closed: many rows hidden, among them
    // rows whose section or gene shown rows share.
    let g = genome("related", &fixture(), SHOWN);
    for open in [vec![Kind::Act], vec![Kind::Act, Kind::Sensitive]] {
        let s = server(&g, &open);
        let all = structured(&s, "og_findings", json!({"limit": 50}));
        let shown: BTreeSet<String> = ids(&all).into_iter().collect();
        assert_eq!(all["total"].as_u64().unwrap() as usize, shown.len());
        let counted: u64 = all["counts"]
            .as_object()
            .unwrap()
            .values()
            .map(|n| n.as_u64().unwrap())
            .sum();
        assert_eq!(
            counted as usize,
            shown.len(),
            "counts sum to the shown rows"
        );
        // Pages of 3 give the same rows, once each, in the same order.
        let mut paged = Vec::new();
        let mut offset = 0;
        loop {
            let p = structured(&s, "og_findings", json!({"limit": 3, "offset": offset}));
            if offset > 0 {
                assert!(p.get("counts").is_none(), "counts on the first page only");
                assert!(p["assessment"].get("not_assessed").is_none());
            }
            paged.extend(ids(&p));
            match p.get("next_offset").and_then(Value::as_u64) {
                Some(n) => offset = n,
                None => break,
            }
        }
        assert_eq!(paged, ids(&all));
        for item in all["items"].as_array().unwrap() {
            let related = item["related"].as_array().unwrap();
            assert!(related.len() <= 6);
            for r in related {
                assert!(
                    shown.contains(r.as_str().unwrap()),
                    "{r} is not a shown row"
                );
            }
        }
        // No synthetic card rows (P3), and no ClinVar hit listed twice
        // beside a shown clinical or carrier row of the same allele.
        assert!(shown.iter().all(|i| !i.starts_with("card-")));
        if open.contains(&Kind::Sensitive) {
            assert!(shown.contains("sf-apart-mutyh-chr1-45331556-c-t"));
            assert!(!shown.contains("clinvar-mutyh-chr1-45331556-c-t"));
            assert!(shown.contains("sf-brca1-chr17-43057100-c-t"));
            assert!(!shown.contains("clinvar-brca1-chr17-43057100-c-t"));
            assert!(shown.contains("carrier-cftr-chr7-117559590-atct-a"));
            assert!(!shown.contains("clinvar-cftr-chr7-117559590-atct-a"));
        } else {
            for hidden in ["BRCA1", "MUTYH", "MSH2"] {
                let text = all.to_string();
                assert!(!text.contains(hidden), "{hidden} is in the answer");
            }
        }
    }
}

#[test]
fn levels_are_the_five_finding_levels() {
    let g = genome("levels", &fixture(), SHOWN);
    let s = server(&g, &[Kind::Act, Kind::Sensitive]);
    let all = structured(&s, "og_findings", json!({"limit": 50}));
    let keys: Vec<&String> = all["counts"].as_object().unwrap().keys().collect();
    assert_eq!(keys, ["act", "carrier", "medicine", "review", "trust"]);
    for level in ["info", "chapter", "pgx", ""] {
        let (text, err) = call(&s, "og_findings", json!({"level": level}));
        assert!(err && text.contains("invalid_argument"), "{level}: {text}");
    }
    for args in [
        json!({"limit": 0}),
        json!({"limit": 51}),
        json!({"gene": "brca1"}),
        json!({"extra": 1}),
    ] {
        let (text, err) = call(&s, "og_findings", args.clone());
        assert!(err && text.contains("invalid_argument"), "{args}: {text}");
    }
    let v = structured(&s, "og_findings", json!({"gene": "CFTR", "limit": 50}));
    assert!(ids(&v).iter().all(|i| i.contains("cftr")), "{v}");
}

#[test]
fn a_child_or_an_unreadable_family_keeps_everything_closed() {
    let both = [Kind::Act, Kind::Sensitive];
    let g = genome("child", &summary(&["CFTR"], &["APC"]), SHOWN);
    let closed = |s: &Server| {
        structured(s, "og_status", json!({}))["samples"][0]["settings"]["closed"].clone()
    };
    assert_eq!(
        closed(&server(&g, &both)),
        json!([]),
        "an adult with no family"
    );
    // A family that lists S1 with parents: S1 is a child.
    let fam = g.dir.join("genomes/fam");
    std::fs::create_dir_all(&fam).unwrap();
    std::fs::write(
        fam.join("members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\nS1\tfemale\tdad\tmum\t\tyes\tyes\ndad\tmale\t\t\tmum\tyes\tno\nmum\tfemale\t\t\tdad\tyes\tno\n",
    )
    .unwrap();
    assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
    let v = structured(&server(&g, &both), "og_findings", json!({}));
    assert!(!v.to_string().contains("APC"), "{v}");
    std::fs::remove_dir_all(&fam).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    // A link at the top: the scan cannot see what it points at.
    std::os::unix::fs::symlink("/", g.dir.join("genomes/link")).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!(["act", "sensitive"]));
    std::fs::remove_file(g.dir.join("genomes/link")).unwrap();
    assert_eq!(closed(&server(&g, &both)), json!([]));
    // A folder the scan cannot open (only when not root, who opens all).
    if rustix::process::geteuid().is_root() {
        return;
    }
    let locked = g.dir.join("genomes/locked");
    std::fs::create_dir_all(&locked).unwrap();
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o000)).unwrap();
    let c = closed(&server(&g, &both));
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o700)).unwrap();
    assert_eq!(c, json!(["act", "sensitive"]));
}

#[test]
fn a_match_with_another_sample_leaves_no_trace() {
    // sample_qc names the other sample by its folder, which is outside the
    // one-sample alias boundary of this version.
    let both = [Kind::Act, Kind::Sensitive];
    let with_qc = |data: Value| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut q = fixture()["sections"]["sample_qc"].clone();
        for (k, x) in data.as_object().unwrap() {
            q["data"][k] = x.clone();
        }
        v["sections"]["sample_qc"] = q;
        v
    };
    let a = genome("qc-a", &with_qc(json!({})), SHOWN);
    for (name, data) in [
        ("qc-firm", json!({"same_person_as": "S2 (0.99)"})),
        (
            "qc-thin",
            json!({"same_person_as": "S2 (0.99)", "possible_same_person_as": "S2 (0.99)"}),
        ),
    ] {
        let s = with_qc(data);
        // Control: the report lists the match, under the other folder's name.
        let rows =
            og_live::results::findings(&pycompat::json::loads(&s.to_string()).unwrap()).unwrap();
        assert!(
            rows.iter().any(|r| r.title.contains("S2")),
            "control {name}: no row names S2"
        );
        let b = genome(name, &s, SHOWN);
        assert_eq!(
            answers(&server(&a, &both)),
            answers(&server(&b, &both)),
            "{name}"
        );
    }
}

#[test]
fn a_run_that_does_not_record_its_secondary_findings_setting_counts_as_unknown() {
    // BTD is an ACMG SF gene outside the sensitive list. The answers of a
    // run that opted out are the reference; og_status is left out, because
    // it names the setting (off or unknown).
    let both = [Kind::Act, Kind::Sensitive];
    let off = genome("sfr-off", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let expect = answers(&server(&off, &both))[1..].to_vec();
    let s = summary(&["CFTR", "GJB2", "BTD"], &[]);
    let all = all_switches();
    let without = |drop: &str| {
        all.split(' ')
            .filter(|n| *n != drop)
            .collect::<Vec<_>>()
            .join(" ")
    };
    let shown = status(SHOWN, Some(&all), "");
    let cases = [
        // An unset switch cannot be told from one the run did not record.
        ("sfr-no-switches", status(SHOWN, None, ""), None),
        (
            "sfr-no-sf-switch",
            status(SHOWN, Some(&without("CPSR_SECONDARY_FINDINGS")), ""),
            None,
        ),
        (
            "sfr-no-tools-switch",
            status(SHOWN, Some(&without("TOOLS")), ""),
            None,
        ),
        // run-all.sh passes its own arguments on to Nextflow.
        (
            "sfr-arg",
            status(
                &format!("{SHOWN} --cpsr_secondary_findings false"),
                Some(&all),
                "",
            ),
            None,
        ),
        (
            "sfr-arg-eq",
            status(
                &format!("{SHOWN} --cpsr_secondary_findings=false"),
                Some(&all),
                "",
            ),
            None,
        ),
        // The pipeline's saved preference, and its recorded setting.
        ("sfr-saved", shown.clone(), Some("false\n")),
        ("sfr-saved-bad", shown.clone(), Some("maybe\n")),
        (
            "sfr-meta",
            status(SHOWN, Some(&all), "meta\tcpsr_secondary_findings\tfalse\n"),
            None,
        ),
    ];
    for (name, run_status, saved) in cases {
        let g = genome_status(name, &s, &run_status, saved);
        assert_eq!(answers(&server(&g, &both))[1..], expect[..], "{name}");
    }
    // Controls: an explicit choice to show them shows BTD.
    for (name, run_status, saved) in [
        (
            "sfr-saved-true",
            status(OPTED_OUT, Some(&all), ""),
            Some("true\n"),
        ),
        (
            "sfr-meta-true",
            status(
                OPTED_OUT,
                Some(&all),
                "meta\tcpsr_secondary_findings\ttrue\n",
            ),
            None,
        ),
        ("sfr-recorded", shown, None),
    ] {
        let g = genome_status(name, &s, &run_status, saved);
        let v = structured(&server(&g, &both), "og_findings", json!({"limit": 50}));
        assert!(
            ids(&v).iter().any(|i| i.contains("btd")),
            "control {name}: {v}"
        );
    }
}

#[test]
fn every_gene_of_a_closed_structural_variant_is_veiled() {
    // A class 5 deletion (a result to act on) over GENE1 and GJB2. The
    // AnnotSV row names its first gene only, so a ClinVar row in GJB2 must
    // be hidden through the deletion's full gene list.
    let sensitive = [Kind::Sensitive];
    let with_sv = |genes: &[&str]| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut a = fixture()["sections"]["annotsv"].clone();
        let mut row = a["data"]["rows"][0].clone();
        row["genes"] = json!(genes);
        a["data"]["rows"] = json!([row]);
        a["data"]["count"] = json!(1);
        a["data"]["downgraded"] = json!([]);
        v["sections"]["annotsv"] = a;
        v
    };
    let b = genome("sv-b", &with_sv(&["GENE1", "GJB2"]), SHOWN);
    let c = genome("sv-c", &summary(&["CFTR"], &[]), SHOWN);
    assert_eq!(
        answers(&server(&b, &sensitive)),
        answers(&server(&c, &sensitive))
    );
    // Control: with act open, both the deletion and the GJB2 row show.
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"limit": 50}),
    );
    let got = ids(&v);
    assert!(got.iter().any(|i| i.starts_with("sv-")), "control: {v}");
    assert!(got.iter().any(|i| i.contains("gjb2")), "control: {v}");
    // The gene filter reads every gene of the deletion too.
    let v = structured(
        &server(&b, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({"gene": "GJB2", "limit": 50}),
    );
    assert!(
        ids(&v).iter().any(|i| i.starts_with("sv-")),
        "gene filter: {v}"
    );
}

#[test]
fn the_audit_names_the_sample_a_call_defaults_to() {
    let g = genome("audit-default", &summary(&["CFTR"], &[]), SHOWN);
    let s = server(&g, &[]);
    let alias = |args: Value| {
        let Value::Object(a) = args else {
            panic!("arguments are an object")
        };
        s.call("og_findings", Some(a)).expect("a listed tool").2
    };
    assert_eq!(alias(json!({})).as_deref(), Some("me"));
    assert_eq!(alias(json!({"sample": "me"})).as_deref(), Some("me"));
    // A name the config does not list is never written down.
    assert_eq!(alias(json!({"sample": "S1"})), None);
}

#[test]
fn the_saved_preference_wins_and_a_link_or_an_odd_command_is_unknown() {
    let both = [Kind::Act, Kind::Sensitive];
    let off = genome("sfp-off", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let expect = answers(&server(&off, &both))[1..].to_vec();
    let s = summary(&["CFTR", "GJB2", "BTD"], &[]);
    let all = all_switches();
    // A saved preference that is a link, even to a file that says false.
    let g = genome_status("sfp-link", &s, &status(SHOWN, Some(&all), ""), None);
    std::fs::write(g.dir.join("elsewhere"), "false\n").unwrap();
    std::os::unix::fs::symlink(
        g.dir.join("elsewhere"),
        g.dir.join("genomes/S1/.owngenome-secondary-findings"),
    )
    .unwrap();
    assert_eq!(answers(&server(&g, &both))[1..], expect[..], "link");
    // The switch given twice, and a launcher with no sample or sex.
    for (name, command) in [
        (
            "sfp-twice",
            "cd /d && CPSR_SECONDARY_FINDINGS=false CPSR_SECONDARY_FINDINGS=true /x/scripts/run-all.sh S1 male",
        ),
        // The shell keeps the last one, which is false here.
        (
            "sfp-twice-last",
            "cd /d && CPSR_SECONDARY_FINDINGS=true CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S1 male",
        ),
        ("sfp-bare", "cd /d && /x/scripts/run-all.sh"),
    ] {
        let g = genome_status(name, &s, &status(command, Some(&all), ""), None);
        assert_eq!(answers(&server(&g, &both))[1..], expect[..], "{name}");
    }
    // The saved preference is read first: a log the server cannot read
    // does not turn a saved "false" into "unknown".
    let big = format!("meta\tnote\t{}\n", "x".repeat(5 * 1024 * 1024));
    let g = genome_status(
        "sfp-big-log",
        &s,
        &status(SHOWN, Some(&all), &big),
        Some("false\n"),
    );
    let v = structured(&server(&g, &both), "og_status", json!({}));
    assert_eq!(
        v["samples"][0]["settings"]["secondary_findings"], "off",
        "{v}"
    );
}

#[test]
fn a_couple_screen_naming_the_partner_leaves_no_trace() {
    let both = [Kind::Act, Kind::Sensitive];
    let a = genome("couple-a", &summary(&["CFTR", "GJB2"], &[]), SHOWN);
    let mut s = summary(&["CFTR", "GJB2"], &[]);
    let mut c = fixture()["sections"]["couple"].clone();
    c["data"]["partner"] = json!("S2");
    s["sections"]["couple"] = c;
    // Control: the report names the partner.
    let rows = og_live::results::findings(&pycompat::json::loads(&s.to_string()).unwrap()).unwrap();
    assert!(
        rows.iter()
            .any(|r| r.evidence.iter().any(|(_, v)| v == "S2")),
        "control: no row names S2"
    );
    let b = genome("couple-b", &s, SHOWN);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
}

#[test]
fn a_hidden_row_takes_no_place_from_a_shown_one() {
    // ClinVar: as many shown hits as the page shows, with and without a
    // hidden BTD hit (secondary findings off) ahead of them.
    let both = [Kind::Act, Kind::Sensitive];
    let with_hits = |hidden: bool| {
        let mut v = summary(&["CFTR"], &[]);
        let base = v["sections"]["clinvar"]["data"]["hits"][0].clone();
        let mut hits: Vec<Value> = Vec::new();
        if hidden {
            let mut h = base.clone();
            h["gene"] = json!("BTD");
            hits.push(h);
        }
        for i in 0..og_render::sections::clinvar::HITS_SHOWN {
            let mut h = base.clone();
            h["gene"] = json!(format!("GENE{i:03}"));
            h["pos"] = json!(1000 + i);
            hits.push(h);
        }
        v["sections"]["clinvar"]["data"]["count"] = json!(hits.len());
        v["sections"]["clinvar"]["data"]["hits"] = Value::Array(hits);
        v
    };
    let a = genome("cap-a", &with_hits(false), OPTED_OUT);
    let b = genome("cap-b", &with_hits(true), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
    // Exomiser: the page lists three genes by rank. A hidden first gene
    // (BRCA1, sensitive) must not drop the third shown one or leave a gap
    // in the ranks.
    let sensitive_closed = [Kind::Act];
    let with_ranks = |genes: &[&str]| {
        let mut v = summary(&["CFTR"], &[]);
        let mut e = fixture()["sections"]["exomiser"].clone();
        let first = e["data"]["genes"][0].clone();
        let rows: Vec<Value> = genes
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let mut r = first.clone();
                r["gene"] = json!(g);
                r["rank"] = json!((i + 1).to_string());
                r
            })
            .collect();
        e["data"]["genes"] = Value::Array(rows);
        v["sections"]["exomiser"] = e;
        v
    };
    let a = genome("rank-a", &with_ranks(&["GENE2", "GENE3", "GENE4"]), SHOWN);
    let b = genome(
        "rank-b",
        &with_ranks(&["BRCA1", "GENE2", "GENE3", "GENE4"]),
        SHOWN,
    );
    assert_eq!(
        answers(&server(&a, &sensitive_closed)),
        answers(&server(&b, &sensitive_closed))
    );
}

#[test]
fn an_unreadable_row_leaves_no_trace() {
    // A structural variant whose gene list holds a value that cannot be
    // read: the page shows a placeholder, which may stand for a closed row.
    let both = [Kind::Act, Kind::Sensitive];
    let with_sv = |genes: Value| {
        let mut v = summary(&["CFTR", "GJB2"], &[]);
        let mut a = fixture()["sections"]["annotsv"].clone();
        let mut row = a["data"]["rows"][0].clone();
        row["genes"] = genes;
        a["data"]["rows"] = json!([row]);
        a["data"]["count"] = json!(1);
        a["data"]["downgraded"] = json!([]);
        v["sections"]["annotsv"] = a;
        v
    };
    let a = genome("unreadable-a", &summary(&["CFTR", "GJB2"], &[]), OPTED_OUT);
    let b = genome("unreadable-b", &with_sv(json!(["BRCA1", null])), OPTED_OUT);
    assert_eq!(answers(&server(&a, &both)), answers(&server(&b, &both)));
}

#[test]
fn a_demoted_cpsr_finding_stays_closed_with_act() {
    let before = genome("cpsr-without", &summary(&["CFTR"], &[]), SHOWN);
    let mut with_cpsr = summary(&["CFTR"], &["APC"]);
    let row = &mut with_cpsr["sections"]["cpsr"]["data"]["plp"][0];
    row["gene"] = json!("TESTCPSR");
    row["variant"] = json!("chr5:100 A>G");
    row["final"] = json!("Pathogenic");
    row["clinvar"] = json!("Uncertain significance");
    let after = genome("cpsr-with-review", &with_cpsr, SHOWN);
    assert_eq!(
        answers(&server(&before, &[Kind::Sensitive])),
        answers(&server(&after, &[Kind::Sensitive]))
    );
    let open = structured(
        &server(&after, &[Kind::Act, Kind::Sensitive]),
        "og_findings",
        json!({ "level": "review" }),
    );
    assert!(
        open["items"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| { item["level"] == "review" && item["gene"] == "TESTCPSR" }),
        "{open}"
    );
}
