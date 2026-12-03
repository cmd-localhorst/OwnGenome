//! The carrier report preserves step 06's quantitative quality evidence.

use indexmap::IndexMap;
use og_summary::collect::carrier::Carrier;
use og_summary::collect::clinvar::{Floor, HitRecords, HitsVcf};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

const MUTYH_A: (&str, i128, &str, &str) = ("chr1", 45_331_556, "C", "T");

/// One step 06 hit: Pathogenic with 2 stars, the FORMAT values given (GT
/// first), and `info` added to INFO.
fn hit(
    site: (&str, i128, &str, &str),
    gene: &str,
    fmt: &str,
    sample: &str,
    info: &str,
) -> Vec<String> {
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts{info}"
    );
    [
        site.0,
        &site.1.to_string(),
        ".",
        site.2,
        site.3,
        ".",
        "PASS",
        &info,
        fmt,
        sample,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

/// A hit with good call quality (GQ 50, DP 30).
fn good(site: (&str, i128, &str, &str), gene: &str, gt: &str, ps: Option<&str>) -> Vec<String> {
    match ps {
        Some(p) => hit(
            site,
            gene,
            "GT:GQ:DP:AD:PS",
            &format!("{gt}:50:30:15,15:{p}"),
            "",
        ),
        None => hit(site, gene, "GT:GQ:DP:AD", &format!("{gt}:50:30:15,15"), ""),
    }
}

fn no_deletions() -> DeletionInputs {
    DeletionInputs {
        annotsv: Ok(None),
        step35: Ok(None),
    }
}

fn list(hits: Vec<Vec<String>>, dels: &DeletionInputs) -> IndexMap<String, Value> {
    let h: Result<HitRecords, String> = Ok((Floor::default(), hits));
    obj(Carrier::read(ASSETS, &h, dels).unwrap().to_json())
}

fn obj(v: Value) -> IndexMap<String, Value> {
    match v {
        Value::Object(m) => m,
        x => panic!("{x:?}"),
    }
}

fn rows<'a>(m: &'a IndexMap<String, Value>, k: &str) -> Vec<&'a IndexMap<String, Value>> {
    let Some(Value::Array(a)) = m.get(k) else {
        panic!("{k}: {m:?}")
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

fn of<'a>(m: &'a IndexMap<String, Value>, k: &str, gene: &str) -> Vec<&'a IndexMap<String, Value>> {
    rows(m, k)
        .into_iter()
        .filter(|r| s(r, "gene") == gene)
        .collect()
}

#[test]
fn a_weak_call_keeps_its_low_confidence_mark() {
    let c = list(
        vec![hit(MUTYH_A, "MUTYH", "GT:GQ:DP", "0/1:1:1", "")],
        &no_deletions(),
    );
    let r = of(&c, "uncertain", "MUTYH");
    assert_eq!(r.len(), 1, "{c:?}");
    assert_eq!(
        r[0].get("low_confidence"),
        Some(&Value::Bool(true)),
        "{r:?}"
    );
    assert_eq!(r[0].get("gq"), Some(&Value::Int(1)));
    assert_eq!(r[0].get("dp"), Some(&Value::Int(1)));
    assert_eq!(s(r[0], "zygosity"), "unknown");

    let c = list(vec![good(MUTYH_A, "MUTYH", "0/1", None)], &no_deletions());
    let r = of(&c, "carriers", "MUTYH");
    assert_eq!(
        r[0].get("low_confidence"),
        Some(&Value::Bool(false)),
        "{r:?}"
    );
}

#[test]
fn the_hits_file_floor_judges_the_carrier_rows() {
    let dir = std::env::temp_dir().join(format!("og-i411-carrier-floor-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("S_clinvar_hits.vcf");
    let rec = hit(MUTYH_A, "MUTYH", "GT:GQ:DP:AD", "0/1:35:20:10,10", "").join("\t");
    std::fs::write(
        &path,
        format!(
            "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=40,DP=15\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{rec}\n"
        ),
    )
    .unwrap();
    let p = path.to_string_lossy().into_owned();
    let vcf = HitsVcf::read(p.clone(), p);
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(vcf.read.as_ref().unwrap().0, Floor { gq: 40, dp: 15 });
    let c = obj(Carrier::read(ASSETS, &vcf.read, &no_deletions())
        .unwrap()
        .to_json());
    let r = of(&c, "uncertain", "MUTYH");
    assert_eq!(r.len(), 1, "{c:?}");
    assert_eq!(
        r[0].get("low_confidence"),
        Some(&Value::Bool(true)),
        "GQ 35 is below the file's floor of GQ 40: {r:?}"
    );
}
