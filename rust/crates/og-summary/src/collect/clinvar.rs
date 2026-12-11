//! The ClinVar screen (step 06): each P/LP hit with its review stars, its
//! call quality against step 06's floor, gnomAD AF and rsIDs from step 13's
//! VEP output, and the cDNA read check, the cDNA scan and the always-report
//! deep intronic sites when step 06 wrote them. The conflicting records some
//! labs call pathogenic (step 06's `<s>_clinvar_conflicting.tsv`) go under
//! `conflicting`, apart from the hits: no count, tier or other section reads
//! them, and the key is there only when step 06 wrote the table.
//!
//! The hits VCF is small and three sections read it (this one, the ACMG
//! tier of the clinical section and the carrier list), so it is read once
//! ([`HitsVcf`]) and each section parses the rows it needs.

use super::text::{self, ReadError, digits, format_map, gt_of, info_map, py_max};
use indexmap::IndexMap;
pub use og_clinvar::array_source;
use og_clinvar::{ReviewStatus, combined_note, unverified_call, zygosity};
use pycompat::json::Value;
use std::collections::HashMap;

/// gnomAD AF above which a P/LP hit is marked common.
pub const COMMON_AF: f64 = 0.01;

/// Step 06's call floor: a hit whose GQ or DP is below it is low confidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Floor {
    pub gq: i128,
    pub dp: i128,
}

impl Default for Floor {
    fn default() -> Self {
        Floor { gq: 30, dp: 10 }
    }
}

impl Floor {
    fn to_json(self) -> Value {
        obj([("GQ", Value::Int(self.gq)), ("DP", Value::Int(self.dp))])
    }
}

/// `(GQ|DP)=(\d+)` over a header line: every match, the last one wins.
pub fn floor_values(line: &str, word_start: bool, floor: &mut Floor) {
    let b = line.as_bytes();
    for key in ["GQ=", "DP="] {
        let mut from = 0;
        while let Some(i) = line[from..].find(key).map(|i| i + from) {
            from = i + 1;
            if word_start && i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_') {
                continue;
            }
            let rest = &line[i + 3..];
            let n = rest.bytes().take_while(u8::is_ascii_digit).count();
            if n > 0
                && let Ok(v) = crate::int(&rest[..n])
            {
                // Python takes the matches in text order; with one key per
                // pass, the last of each key is the one that stays.
                if key == "GQ=" {
                    floor.gq = v;
                } else {
                    floor.dp = v;
                }
            }
        }
    }
}

/// A variant as `(chrom, pos, ref, alt)`.
pub type VarKey = (String, i128, String, String);
/// The hits VCF's call floor and data lines.
pub type HitRecords = (Floor, Vec<Vec<String>>);

// Carry a file-level array declaration with the parsed hits. This internal
// token keeps HitRecords and all published VCF/TSV fields compatible.
const ARRAY_ROW: &str = "PGP_OWNGENOME_ARRAY";

/// The hits VCF, read once: its call floor and its data lines.
#[derive(Debug, Clone)]
pub struct HitsVcf {
    /// The path (full) and the path relative to the sample folder.
    pub path: String,
    pub rel: String,
    /// The floor and the records, or the note of a file that cannot be read.
    pub read: Result<HitRecords, String>,
}

impl HitsVcf {
    pub fn read(path: String, rel: String) -> HitsVcf {
        let mut rows = text::EvidenceRows::default();
        let mut hits = Self::read_with_rows(path, rel, &mut rows);
        if hits.read.is_ok()
            && let Some(reason) = rows.diagnostic()
        {
            hits.read = Err(format!("{}: {reason}", crate::basename(&hits.path)));
        }
        hits
    }

    pub(super) fn read_with_rows(
        path: String,
        rel: String,
        rows: &mut text::EvidenceRows,
    ) -> HitsVcf {
        let mut floor = Floor::default();
        let mut header = true;
        let mut array = false;
        let mut recs: Vec<Vec<String>> = Vec::new();
        let read = text::each_line(&path, |l| {
            header &= l.starts_with("##");
            array |= header && array_source(l);
            if header && l.starts_with("##PGP_CALL_FLOOR=") {
                floor_values(l, false, &mut floor);
            }
            if !l.starts_with('#')
                && !l.is_empty()
                && let Some(fields) = rows.row(text::vcf_fields(l))
            {
                let mut record: Vec<String> = fields.into_iter().map(str::to_owned).collect();
                if array && let Some(info) = record.get_mut(7) {
                    if info.as_str() == "." {
                        info.clear();
                    } else if !info.is_empty() {
                        info.push(';');
                    }
                    info.push_str(ARRAY_ROW);
                }
                recs.push(record);
            }
        })
        .map(|()| (floor, recs))
        .map_err(|e: ReadError| e.unreadable(&path));
        HitsVcf { path, rel, read }
    }
}

/// Check source metadata without reading a whole sample VCF.
pub(super) fn has_array_header(path: &str) -> bool {
    use std::io::BufRead;
    let Ok(reader) = og_io::open(path) else {
        return false;
    };
    reader
        .lines()
        .map_while(Result::ok)
        .take_while(|line| line.starts_with("##"))
        .any(|line| array_source(&line))
}

/// One hit as `clinvar_row` reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub stars: u8,
    pub chrom: String,
    pub pos: i128,
    pub reference: String,
    pub alt: String,
    pub genotype: String,
    pub gene: String,
    pub significance: String,
    pub review_status: String,
    pub combined_allele: String,
    pub dp: Option<i128>,
    pub gq: Option<i128>,
    pub low_confidence: bool,
    pub call_evidence: Option<&'static str>,
    pub frequency: Option<Frequency>,
    pub cdna: Option<Value>,
    /// The conditions ClinVar names for the allele; `None` when the record
    /// carries neither `CLNDN` nor `CLNDISDB` (a hits VCF written before
    /// step 06 kept them, or a hand-built ClinVar file without them).
    pub conditions: Option<Vec<Condition>>,
}

/// Whether the condition labels ClinVar gives for an allele explicitly name
/// dominant or semidominant inheritance.
pub fn names_dominant_condition(condition: &str) -> bool {
    condition
        .split(|c: char| !c.is_ascii_alphanumeric())
        .any(|word| {
            word.eq_ignore_ascii_case("dominant") || word.eq_ignore_ascii_case("semidominant")
        })
}

/// One condition ClinVar names for an allele: its name (`CLNDN`, `_` read
/// as a space) and its database ids (`CLNDISDB`, such as `OMIM:171400` or
/// `MedGen:C0025269`), paired by their place in the `|` lists.
#[derive(Debug, Clone, PartialEq)]
pub struct Condition {
    pub name: String,
    pub ids: Vec<String>,
}

impl Condition {
    /// ClinVar's placeholders for a submission that names no condition.
    pub fn placeholder(&self) -> bool {
        matches!(
            self.name.to_ascii_lowercase().as_str(),
            "" | "not provided" | "not specified"
        )
    }
}

/// The conditions of one INFO field, `None` without `CLNDN` and `CLNDISDB`.
pub fn conditions(info: &HashMap<&str, &str>) -> Option<Vec<Condition>> {
    let (names, dbs) = (info.get("CLNDN"), info.get("CLNDISDB"));
    if names.is_none() && dbs.is_none() {
        return None;
    }
    let split = |v: Option<&&str>| -> Vec<String> {
        v.filter(|v| !v.is_empty() && **v != ".")
            .map(|v| v.split('|').map(str::to_owned).collect())
            .unwrap_or_default()
    };
    let (names, dbs) = (split(names), split(dbs));
    Some(
        (0..names.len().max(dbs.len()))
            .map(|i| Condition {
                name: names
                    .get(i)
                    .map(|n| n.replace('_', " ").trim().to_owned())
                    .filter(|n| n != ".")
                    .unwrap_or_default(),
                ids: dbs
                    .get(i)
                    .map(|d| {
                        d.split(',')
                            .map(str::trim)
                            .filter(|x| !x.is_empty() && *x != ".")
                            .map(str::to_owned)
                            .collect()
                    })
                    .unwrap_or_default(),
            })
            .collect(),
    )
}

/// The two summary fields of a hit's conditions: `clinvar_condition`, the
/// names ClinVar gives joined by " / " (its placeholders "not provided" and
/// "not specified" left out; null when no name is left), and
/// `clinvar_condition_ids`, the database ids of those conditions and of a
/// condition `CLNDISDB` gives ids for and `CLNDN` no name.
pub fn condition_fields(c: &[Condition]) -> [(&'static str, Value); 2] {
    let named: Vec<&Condition> = c.iter().filter(|x| !x.placeholder()).collect();
    let mut ids: Vec<Value> = Vec::new();
    let kept = c.iter().filter(|x| x.name.is_empty() || !x.placeholder());
    for id in kept.flat_map(|x| &x.ids) {
        let v = Value::Str(id.clone());
        if !ids.contains(&v) {
            ids.push(v);
        }
    }
    let names: Vec<&str> = named.iter().map(|x| x.name.as_str()).collect();
    [
        (
            "clinvar_condition",
            if names.is_empty() {
                Value::Null
            } else {
                Value::Str(names.join(" / "))
            },
        ),
        ("clinvar_condition_ids", Value::Array(ids)),
    ]
}

/// gnomAD and rsIDs of one hit from VEP.
#[derive(Debug, Clone, PartialEq)]
pub struct Frequency {
    pub exome: Option<f64>,
    pub genome: Option<f64>,
    pub rsids: Vec<String>,
}

impl Hit {
    /// `clinvar_row`: an error is the collector's note (a POS that is no
    /// integer).
    pub fn parse(r: &[String], floor: Floor) -> Result<Hit, String> {
        Self::parse_with_source(r, floor, false)
    }

    /// Read a standalone VCF hit using the original file's array provenance.
    pub fn parse_with_source(r: &[String], floor: Floor, array: bool) -> Result<Hit, String> {
        if r.len() < 8 {
            return Err("a ClinVar hit has fewer than eight VCF fields".into());
        }
        let info = if r.len() > 7 {
            info_map(&r[7])
        } else {
            HashMap::new()
        };
        let get = |k: &str| info.get(k).copied().unwrap_or("");
        let rev = get("CLNREVSTAT");
        let genes: Vec<&str> = get("GENEINFO")
            .split('|')
            .filter(|g| !g.is_empty())
            .map(|g| g.split(':').next().unwrap_or(""))
            .collect();
        let gt = gt_of(r);
        let fmt = if r.len() > 9 {
            format_map(&r[8], &r[9])
        } else {
            HashMap::new()
        };
        let dp = digits(fmt.get("DP").copied());
        let gq = digits(fmt.get("GQ").copied());
        let array = array || r[7].split(';').any(|item| item == ARRAY_ROW);
        let call_evidence = unverified_call(array, gq.is_some(), dp.is_some());
        let pos = text::pos(r)?;
        let s = |v: &str| v.replace('_', " ");
        let or_dot = |v: String| if v.is_empty() { ".".to_owned() } else { v };
        Ok(Hit {
            stars: ReviewStatus::parse(rev.as_bytes()).stars(),
            chrom: r[0].clone(),
            pos,
            reference: r[3].clone(),
            alt: r[4].clone(),
            genotype: String::from_utf8_lossy(&zygosity(gt.as_bytes())).into_owned(),
            gene: or_dot(genes.join(",")),
            significance: or_dot(s(get("CLNSIG"))),
            review_status: or_dot(s(rev)),
            combined_allele: String::from_utf8_lossy(&combined_note(
                get("PGP_JOINED_FROM").as_bytes(),
                get("PGP_PART_OF").as_bytes(),
                get("PGP_ONE_ALLELE").as_bytes(),
                gt.as_bytes(),
            ))
            .into_owned(),
            dp,
            gq,
            low_confidence: call_evidence.is_some()
                || gq.is_some_and(|v| v < floor.gq)
                || dp.is_some_and(|v| v < floor.dp),
            call_evidence,
            frequency: None,
            cdna: None,
            conditions: conditions(&info),
        })
    }

    pub fn key(&self) -> (String, i128, String, String) {
        (
            self.chrom.clone(),
            self.pos,
            self.reference.clone(),
            self.alt.clone(),
        )
    }

    /// `chrom:pos ref>alt`.
    pub fn variant(&self) -> String {
        format!(
            "{}:{} {}>{}",
            self.chrom, self.pos, self.reference, self.alt
        )
    }

    fn to_json(&self) -> Value {
        let mut m = IndexMap::new();
        let put = |m: &mut IndexMap<String, Value>, k: &str, v: Value| {
            m.insert(k.to_owned(), v);
        };
        put(&mut m, "stars", Value::Int(self.stars.into()));
        put(&mut m, "chrom", Value::Str(self.chrom.clone()));
        put(&mut m, "pos", Value::Int(self.pos));
        put(&mut m, "ref", Value::Str(self.reference.clone()));
        put(&mut m, "alt", Value::Str(self.alt.clone()));
        put(&mut m, "genotype", Value::Str(self.genotype.clone()));
        put(&mut m, "gene", Value::Str(self.gene.clone()));
        put(
            &mut m,
            "significance",
            Value::Str(self.significance.clone()),
        );
        put(
            &mut m,
            "review_status",
            Value::Str(self.review_status.clone()),
        );
        put(
            &mut m,
            "combined_allele",
            Value::Str(self.combined_allele.clone()),
        );
        put(&mut m, "dp", opt_int(self.dp));
        put(&mut m, "gq", opt_int(self.gq));
        put(&mut m, "low_confidence", Value::Bool(self.low_confidence));
        if let Some(evidence) = self.call_evidence {
            put(&mut m, "call_evidence", Value::Str(evidence.to_owned()));
        }
        if let Some(c) = &self.conditions {
            for (k, v) in condition_fields(c) {
                put(&mut m, k, v);
            }
        }
        if let Some(f) = &self.frequency {
            let af = py_max(f.exome.into_iter().chain(f.genome));
            put(&mut m, "gnomad_exome_af", opt_f(f.exome));
            put(&mut m, "gnomad_genome_af", opt_f(f.genome));
            put(
                &mut m,
                "rsids",
                Value::Array(f.rsids.iter().cloned().map(Value::Str).collect()),
            );
            put(&mut m, "af", opt_f(af));
            put(
                &mut m,
                "common",
                Value::Bool(af.is_some_and(|a| a > COMMON_AF)),
            );
        }
        if let Some(c) = &self.cdna {
            put(&mut m, "cdna", c.clone());
        }
        Value::Object(m)
    }
}

pub fn obj<'a>(pairs: impl IntoIterator<Item = (&'a str, Value)>) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

pub fn opt_int(x: Option<i128>) -> Value {
    x.map_or(Value::Null, Value::Int)
}

pub fn opt_f(x: Option<f64>) -> Value {
    x.map_or(Value::Null, Value::Float)
}

pub fn opt_s(x: Option<&str>) -> Value {
    x.map_or(Value::Null, |s| Value::Str(s.to_owned()))
}

// --- the cDNA read check, the scan, the deep intronic sites ----------------------

/// A row key of a cDNA check table: chrom and the alleles may be missing.
pub type CdnaKey = (Option<String>, i128, Option<String>, Option<String>);

/// `clinvar_cdna_checks`: the read check of each row, keyed by variant.
pub fn cdna_checks(path: &str) -> Result<HashMap<CdnaKey, Value>, String> {
    let rows = text::rows(path).map_err(|e| match e {
        ReadError::Os(_) => e.unreadable(path),
        ReadError::Other(n) => n,
    })?;
    let mut out = HashMap::new();
    for r in &rows {
        let Some(pos) = digits(text::cell(r, "pos")) else {
            continue;
        };
        let c = |k: &str| text::cell(r, k).map(str::to_owned);
        let or = |k: &str, d: &str| {
            Value::Str(
                text::cell(r, k)
                    .filter(|v| !v.is_empty())
                    .unwrap_or(d)
                    .to_owned(),
            )
        };
        let n = |k: &str| opt_int(digits(text::cell(r, k)));
        out.insert(
            (c("chrom"), pos, c("ref"), c("alt")),
            obj([
                ("check", or("cdna_check", "not_checked")),
                ("note", or("cdna_note", "")),
                ("alt_reads", n("alt_reads")),
                ("alt_clipped", n("alt_clipped")),
                ("ref_reads", n("ref_reads")),
                ("ref_clipped", n("ref_clipped")),
                (
                    "construct",
                    opt_s(text::cell(r, "construct_site").filter(|v| !v.is_empty())),
                ),
            ]),
        );
    }
    Ok(out)
}

/// The check of a variant the table does not hold.
pub fn not_in_table() -> Value {
    obj([
        ("check", Value::Str("not_checked".into())),
        ("note", Value::Str("not in the read-check table".into())),
        ("alt_reads", Value::Null),
        ("alt_clipped", Value::Null),
        ("ref_reads", Value::Null),
        ("ref_clipped", Value::Null),
    ])
}

pub fn cdna_key(chrom: &str, pos: i128, r: &str, a: &str) -> CdnaKey {
    (
        Some(chrom.to_owned()),
        pos,
        Some(r.to_owned()),
        Some(a.to_owned()),
    )
}

pub fn check_word(c: &Value) -> Option<&str> {
    match c {
        Value::Object(m) => match m.get("check") {
            Some(Value::Str(s)) => Some(s),
            _ => None,
        },
        _ => None,
    }
}

fn has_construct(c: &Value) -> bool {
    matches!(c, Value::Object(m) if m.get("construct").is_some_and(pycompat::value::truthy))
}

/// `clinvar_cdna_scan`: the scan's note and loci.
fn cdna_scan(path: &str) -> Result<Value, String> {
    let lines = text::lines(path).map_err(|e| e.unreadable(path))?;
    let note = lines
        .first()
        .and_then(|l| l.strip_prefix("# cdna_scan: "))
        .unwrap_or("")
        .to_owned();
    let body = lines
        .iter()
        .filter(|l| !l.starts_with('#'))
        .map(|l| Ok::<_, std::io::Error>(l.clone()));
    let mut loci = Vec::new();
    for r in pycompat::csv::DictReader::new(body, '\t', pycompat::csv::Quoting::Minimal) {
        let r = r.map_err(|e| format!("{}: {e}", e.exception()))?;
        let Some(start) = digits(text::cell(&r, "start")) else {
            continue;
        };
        let int0 = |k: &str| -> Result<Value, String> {
            match text::cell(&r, k).filter(|v| !v.is_empty()) {
                None => Ok(Value::Int(0)),
                Some(v) => crate::int(v)
                    .map(Value::Int)
                    .map_err(|e| format!("ValueError: {e}")),
            }
        };
        loci.push(obj([
            ("chrom", opt_s(text::cell(&r, "chrom"))),
            ("start", Value::Int(start)),
            ("end", int0("end")?),
            ("junctions", int0("junctions")?),
            ("reads", int0("reads")?),
            (
                "junction_list",
                Value::Str(text::cell_or(&r, "junction_list").to_owned()),
            ),
        ]));
    }
    Ok(obj([
        ("note", Value::Str(note)),
        ("loci", Value::Array(loci)),
    ]))
}

/// `clinvar_deep_intronic`: one row per always-report site.
fn deep_intronic(path: &str, hide: bool) -> Result<Value, String> {
    let rows = text::rows(path).map_err(|e| match e {
        ReadError::Os(_) => e.unreadable(path),
        ReadError::Other(n) => n,
    })?;
    let mut out = Vec::new();
    for r in &rows {
        if hide && text::cell(r, "gene").is_some_and(crate::secondary_findings::hides) {
            continue;
        }
        let Some(pos) = digits(text::cell(r, "pos")) else {
            continue;
        };
        let or = |k: &str, d: &str| {
            Value::Str(
                text::cell(r, k)
                    .filter(|v| !v.is_empty())
                    .unwrap_or(d)
                    .to_owned(),
            )
        };
        out.push(obj([
            ("chrom", opt_s(text::cell(r, "chrom"))),
            ("pos", Value::Int(pos)),
            ("ref", opt_s(text::cell(r, "ref"))),
            ("alt", opt_s(text::cell(r, "alt"))),
            ("gene", or("gene", ".")),
            ("hgvs", or("hgvs", "")),
            ("clinvar_id", or("clinvar_id", "")),
            ("call", or("call", "no call")),
            ("detail", or("detail", "")),
        ]));
    }
    Ok(Value::Array(out))
}

/// `<s>_clinvar_conflicting.tsv`: the conflicting records the sample carries
/// that some labs call pathogenic. A first line `# not checked: ...` (no
/// subset was installed) gives `checked` false with that note and a null
/// count, so it never reads as zero records.
fn conflicting(path: &str, hide: bool) -> Result<Value, String> {
    let lines = text::lines(path).map_err(|e| e.unreadable(path))?;
    let note = lines
        .first()
        .and_then(|l| l.strip_prefix("# "))
        .filter(|n| n.starts_with("not checked"))
        .map(str::to_owned);
    let body = lines
        .iter()
        .filter(|l| !l.starts_with('#'))
        .map(|l| Ok::<_, std::io::Error>(l.clone()));
    let mut rows = Vec::new();
    for r in pycompat::csv::DictReader::new(body, '\t', pycompat::csv::Quoting::Minimal) {
        let r = r.map_err(|e| format!("{}: {e}", e.exception()))?;
        if hide && text::cell(&r, "gene").is_some_and(crate::secondary_findings::hides) {
            continue;
        }
        let Some(pos) = digits(text::cell(&r, "pos")) else {
            continue;
        };
        let s = |k: &str| Value::Str(text::cell_or(&r, k).to_owned());
        let n = |k: &str| opt_int(digits(text::cell(&r, k)));
        let dot = |k: &str| text::cell(&r, k).filter(|v| !v.is_empty() && *v != ".");
        let ids = dot("condition_ids")
            .map(|v| v.split(',').map(|x| Value::Str(x.to_owned())).collect())
            .unwrap_or_default();
        rows.push(obj([
            ("chrom", s("chrom")),
            ("pos", Value::Int(pos)),
            ("ref", s("ref")),
            ("alt", s("alt")),
            ("genotype", s("genotype")),
            ("gene", s("gene")),
            ("clinvar_id", s("clinvar_id")),
            ("stars", n("stars")),
            ("review_status", s("review_status")),
            ("submissions", s("submissions")),
            ("plp_submissions", n("plp_submissions")),
            ("clinvar_condition", opt_s(dot("condition"))),
            ("clinvar_condition_ids", Value::Array(ids)),
            ("dp", n("dp")),
            ("gq", n("gq")),
            (
                "low_confidence",
                Value::Bool(text::cell(&r, "low_confidence") == Some("yes")),
            ),
        ]));
    }
    let checked = note.is_none();
    Ok(obj([
        ("checked", Value::Bool(checked)),
        ("note", opt_s(note.as_deref())),
        (
            "count",
            if checked {
                Value::Int(rows.len() as i128)
            } else {
                Value::Null
            },
        ),
        ("hits", Value::Array(rows)),
    ]))
}

#[cfg(test)]
mod conflicting_tests {
    use super::*;

    fn write(name: &str, body: &str) -> String {
        let dir =
            std::env::temp_dir().join(format!("og-summary-conflicting-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        std::fs::write(&p, body).unwrap();
        p.to_string_lossy().into_owned()
    }

    const HEAD: &str = "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\n";

    #[test]
    fn a_checked_table_lists_its_rows() {
        let p = write(
            "checked.tsv",
            &format!(
                "{HEAD}chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\tNeurofibromatosis, type 2\tMONDO:MONDO:0007039,OMIM:101000\t30\t20\tyes\n"
            ),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["checked"], Value::Bool(true));
        assert_eq!(v["note"], Value::Null);
        assert_eq!(v["count"], Value::Int(1));
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        let Value::Object(r) = &h[0] else {
            panic!("no row")
        };
        assert_eq!(r["pos"], Value::Int(100));
        assert_eq!(r["plp_submissions"], Value::Int(2));
        assert_eq!(r["stars"], Value::Int(1));
        assert_eq!(
            r["clinvar_condition"],
            Value::Str("Neurofibromatosis, type 2".into())
        );
        assert_eq!(
            r["clinvar_condition_ids"],
            Value::Array(vec![
                Value::Str("MONDO:MONDO:0007039".into()),
                Value::Str("OMIM:101000".into())
            ])
        );
        assert_eq!(r["low_confidence"], Value::Bool(true));
        let p = write("empty.tsv", HEAD);
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["count"], Value::Int(0));
    }

    #[test]
    fn a_table_that_was_not_checked_is_never_zero() {
        let p = write(
            "skip.tsv",
            &format!("# not checked: run setup.sh --refresh clinvar\n{HEAD}"),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["checked"], Value::Bool(false));
        assert_eq!(
            v["note"],
            Value::Str("not checked: run setup.sh --refresh clinvar".into())
        );
        assert_eq!(v["count"], Value::Null);
        assert_eq!(v["hits"], Value::Array(vec![]));
    }
}

// --- gnomAD AF and rsIDs from step 13's VEP output -----------------------------------

/// Where the frequencies came from, or why there are none.
#[derive(Debug, Clone, PartialEq)]
pub struct FrequencySource {
    pub source: Option<String>,
    pub note: Option<String>,
}

/// The VEP output's frequencies of every hit, in one pass per contig over
/// the hits sorted by position: one indexed query per hit position, served
/// by the reader's block cache when hits share a block.
pub fn vep_frequencies(vep: &str, keys: &[VarKey]) -> Result<HashMap<VarKey, Frequency>, String> {
    let mut fmt: Option<Vec<String>> = None;
    {
        let mut lines = og_io::Lines::new(
            og_io::open(vep).map_err(|e| crate::os_error(&e, vep))?,
            og_io::Utf8::Replace,
        );
        let mut line = String::new();
        while lines.read_line(&mut line).map_err(|e| e.to_string())? {
            if !line.starts_with('#') {
                break;
            }
            if line.starts_with("##INFO=<ID=CSQ") {
                fmt = line.split_once("Format: ").map(|(_, f)| {
                    f.split('"')
                        .next()
                        .unwrap_or("")
                        .split('|')
                        .map(str::to_owned)
                        .collect()
                });
                // `([^"]+)` needs one character: an empty format is none.
                if fmt
                    .as_ref()
                    .is_some_and(|f| f.len() == 1 && f[0].is_empty())
                {
                    fmt = None;
                }
            }
        }
    }
    let Some(fmt) = fmt.filter(|f| f.iter().any(|c| c == "Allele")) else {
        return Ok(HashMap::new());
    };
    let index = |c: &str| fmt.iter().position(|x| x == c);
    let cols = [index("gnomADe_AF"), index("gnomADg_AF")];
    let ev = index("Existing_variation");
    let allele_ix = index("Allele").unwrap_or(0);
    let mut sorted: Vec<&VarKey> = keys.iter().collect();
    sorted.sort();
    sorted.dedup();
    let mut out = HashMap::new();
    if sorted.is_empty() {
        return Ok(out);
    }
    let mut reader =
        og_io::tabix::Reader::with_index(vep, format!("{vep}.tbi")).map_err(|e| e.to_string())?;
    for key in sorted {
        let (chrom, pos, reference, alt) = key;
        let Ok(p) = u64::try_from(*pos) else { continue };
        if p == 0 {
            continue;
        }
        let lines: Vec<Vec<u8>> = reader
            .query(chrom, p - 1, p)
            .collect::<Result<_, _>>()
            .map_err(|e| e.to_string())?;
        for raw in lines {
            let line = String::from_utf8_lossy(&raw);
            let r: Vec<&str> = line.split('\t').collect();
            if r.len() < 3 || r[1].parse::<i128>().ok() != Some(*pos) {
                continue;
            }
            let alts: Vec<&str> = if r.len() > 7 {
                r[4].split(',').collect()
            } else {
                Vec::new()
            };
            if r.get(3) != Some(&reference.as_str()) || !alts.contains(&alt.as_str()) {
                continue;
            }
            // VEP's Allele drops the base an indel's alleles share.
            let first = |s: &str| s.chars().next();
            let snv = reference.chars().count() == 1 && alts.iter().all(|a| a.chars().count() == 1);
            let allele = if snv || alts.iter().any(|a| first(a) != first(reference)) {
                alt.clone()
            } else {
                let rest: String = alt.chars().skip(1).collect();
                if rest.is_empty() {
                    "-".to_owned()
                } else {
                    rest
                }
            };
            let mut got = [None, None];
            let mut ids: Vec<String> = Vec::new();
            for tr in info_map(r[7]).get("CSQ").copied().unwrap_or("").split(',') {
                let v: Vec<&str> = tr.split('|').collect();
                if v.len() != fmt.len() || (alts.len() > 1 && v[allele_ix] != allele) {
                    continue;
                }
                for (i, c) in cols.iter().enumerate() {
                    if let Some(c) = c
                        && got[i].is_none()
                    {
                        got[i] = py_max(
                            v[*c]
                                .split('&')
                                .filter_map(|x| pycompat::num::parse_float(x).ok()),
                        );
                    }
                }
                if let Some(e) = ev {
                    for x in v[e].split('&') {
                        if is_rsid(x) {
                            let x = x.to_lowercase();
                            if !ids.contains(&x) {
                                ids.push(x);
                            }
                        }
                    }
                }
            }
            ids.sort_by_key(|x| x[2..].parse::<u128>().unwrap_or(u128::MAX));
            out.insert(
                key.clone(),
                Frequency {
                    exome: got[0],
                    genome: got[1],
                    rsids: ids,
                },
            );
        }
    }
    Ok(out)
}

/// `(?i)rs\d+`, the whole field.
fn is_rsid(x: &str) -> bool {
    let b = x.as_bytes();
    b.len() > 2 && b[..2].eq_ignore_ascii_case(b"rs") && b[2..].iter().all(u8::is_ascii_digit)
}

// --- the section --------------------------------------------------------------------

/// The data of the ClinVar section.
#[derive(Debug, Clone, PartialEq)]
pub struct ClinVar {
    pub hits: Vec<Hit>,
    pub floor: Floor,
    pub frequency: FrequencySource,
    pub cdna: bool,
    pub cdna_scan: Option<Value>,
    pub deep_intronic: Option<Value>,
    /// Step 06's conflicting records some labs call pathogenic, when it
    /// wrote their table.
    pub conflicting: Option<Value>,
}

impl ClinVar {
    /// `sec_clinvar` over the hits read once. `side(rel)` is the file of
    /// another of step 06's or 13's outputs, found in the folder.
    pub fn read(
        hits: &HitsVcf,
        _dir: &str,
        side: &dyn Fn(&str) -> Option<(String, String)>,
        s: &str,
    ) -> Result<ClinVar, String> {
        Self::read_with_visibility(hits, side, s, false, &super::scan::FolderIndex::default())
    }

    pub(super) fn read_with_visibility(
        hits: &HitsVcf,
        side: &dyn Fn(&str) -> Option<(String, String)>,
        s: &str,
        hide: bool,
        index: &super::scan::FolderIndex,
    ) -> Result<ClinVar, String> {
        let (floor, recs) = match &hits.read {
            Ok((f, r)) => (*f, r),
            Err(e) => return Err(e.clone()),
        };
        let mut rows = Vec::new();
        for r in recs {
            rows.push(Hit::parse(r, floor)?);
        }
        rows.sort_by(|a, b| {
            b.stars
                .cmp(&a.stars)
                .then_with(|| a.chrom.cmp(&b.chrom))
                .then_with(|| a.pos.cmp(&b.pos))
        });
        let frequency = frequencies(side, s, &mut rows, index);
        let mut cdna = false;
        if let Some((p, _)) = side(&format!("clinvar/{s}_clinvar_cdna_check.tsv")) {
            let table = cdna_checks(&p)?;
            for x in &mut rows {
                x.cdna = Some(
                    table
                        .get(&cdna_key(&x.chrom, x.pos, &x.reference, &x.alt))
                        .cloned()
                        .unwrap_or_else(not_in_table),
                );
            }
            cdna = true;
        }
        let cdna_scan = match side(&format!("clinvar/{s}_clinvar_cdna_scan.tsv")) {
            Some((p, _)) => Some(cdna_scan(&p)?),
            None => None,
        };
        let deep_intronic = match side(&format!("clinvar/{s}_clinvar_deep_intronic.tsv")) {
            Some((p, _)) => Some(deep_intronic(&p, hide)?),
            None => None,
        };
        let conflicting = match side(&format!("clinvar/{s}_clinvar_conflicting.tsv")) {
            Some((p, _)) => Some(conflicting(&p, hide)?),
            None => None,
        };
        Ok(ClinVar {
            hits: rows,
            floor,
            frequency,
            cdna,
            cdna_scan,
            deep_intronic,
            conflicting,
        })
    }

    pub fn to_json(&self) -> Value {
        let sure: Vec<&Hit> = self.hits.iter().filter(|x| !x.low_confidence).collect();
        let by = (0..=4u8)
            .rev()
            .map(|k| {
                (
                    k.to_string(),
                    Value::Int(sure.iter().filter(|x| x.stars == k).count() as i128),
                )
            })
            .collect();
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("count".into(), Value::Int(sure.len() as i128));
        m.insert("by_stars".into(), Value::Object(by));
        m.insert(
            "hits".into(),
            Value::Array(self.hits.iter().map(Hit::to_json).collect()),
        );
        m.insert(
            "low_confidence".into(),
            Value::Int((self.hits.len() - sure.len()) as i128),
        );
        m.insert("call_floor".into(), self.floor.to_json());
        m.insert(
            "frequency".into(),
            obj([
                ("source", opt_s(self.frequency.source.as_deref())),
                ("note", opt_s(self.frequency.note.as_deref())),
                ("common_af", Value::Float(COMMON_AF)),
            ]),
        );
        if self.cdna {
            let checks: Vec<&Value> = self.hits.iter().filter_map(|x| x.cdna.as_ref()).collect();
            m.insert(
                "cdna_flagged".into(),
                Value::Int(
                    checks
                        .iter()
                        .filter(|c| check_word(c) == Some("flagged"))
                        .count() as i128,
                ),
            );
            m.insert(
                "construct_sites".into(),
                Value::Int(checks.iter().filter(|c| has_construct(c)).count() as i128),
            );
        }
        if let Some(v) = &self.cdna_scan {
            m.insert("cdna_scan".into(), v.clone());
        }
        if let Some(v) = &self.deep_intronic {
            m.insert("deep_intronic".into(), v.clone());
        }
        if let Some(v) = &self.conflicting {
            m.insert("conflicting".into(), v.clone());
        }
        Value::Object(m)
    }
}

/// `clinvar_frequencies`: puts the frequencies on each hit and says where
/// they came from.
fn frequencies(
    side: &dyn Fn(&str) -> Option<(String, String)>,
    s: &str,
    rows: &mut [Hit],
    index: &super::scan::FolderIndex,
) -> FrequencySource {
    let vep = side(&format!("vep/{s}_vep.vcf.gz"));
    let mut note = None;
    let mut found = HashMap::new();
    match &vep {
        None => note = Some("no VEP output (step 13) in this folder".to_owned()),
        Some((p, rel))
            if {
                let tbi = format!("{p}.tbi");
                !index.allows(&tbi) || !std::path::Path::new(&tbi).exists()
            } =>
        {
            note = Some(format!("{rel} has no .tbi index"));
        }
        Some((p, rel)) => {
            let keys: Vec<_> = rows.iter().map(Hit::key).collect();
            match vep_frequencies(p, &keys) {
                Ok(f) => found = f,
                Err(e) => note = Some(format!("{rel} could not be read: {e}")),
            }
        }
    }
    for x in rows.iter_mut() {
        x.frequency = Some(found.get(&x.key()).cloned().unwrap_or(Frequency {
            exome: None,
            genome: None,
            rsids: Vec::new(),
        }));
    }
    FrequencySource {
        source: if note.is_none() {
            vep.map(|(_, rel)| rel)
        } else {
            None
        },
        note,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floor_takes_the_last_value_of_each_key() {
        let mut f = Floor::default();
        floor_values("##PGP_CALL_FLOOR=GQ=20,DP=8,GQ=25", false, &mut f);
        assert_eq!(f, Floor { gq: 25, dp: 8 });
        let mut f = Floor::default();
        floor_values("##PGP_CALL_FLOOR=XGQ=5,DP=7", true, &mut f);
        assert_eq!(f, Floor { gq: 30, dp: 7 });
    }

    #[test]
    fn conditions_pair_names_with_their_ids() {
        let info = info_map(
            "GENEINFO=RET:5979;CLNDN=Hirschsprung_disease,_susceptibility_to,_1|not_provided;\
             CLNDISDB=MONDO:MONDO:0018309,OMIM:142623|MedGen:CN517202",
        );
        let c = conditions(&info).unwrap();
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].name, "Hirschsprung disease, susceptibility to, 1");
        assert_eq!(c[0].ids, ["MONDO:MONDO:0018309", "OMIM:142623"]);
        assert!(c[1].placeholder());
        let [(_, name), (_, ids)] = condition_fields(&c);
        assert_eq!(
            name,
            Value::Str("Hirschsprung disease, susceptibility to, 1".into())
        );
        assert_eq!(
            ids,
            Value::Array(vec![
                Value::Str("MONDO:MONDO:0018309".into()),
                Value::Str("OMIM:142623".into())
            ])
        );
        // Only placeholders: the field is there, with no name.
        let only = conditions(&info_map("CLNDN=not_provided;CLNDISDB=MedGen:CN517202")).unwrap();
        assert_eq!(condition_fields(&only)[0].1, Value::Null);
        assert_eq!(condition_fields(&only)[1].1, Value::Array(vec![]));
        // CLNDISDB without CLNDN: no name is made up, the ids are kept.
        let ids = conditions(&info_map("CLNDISDB=OMIM:142623")).unwrap();
        assert_eq!(
            condition_fields(&ids),
            [
                ("clinvar_condition", Value::Null),
                (
                    "clinvar_condition_ids",
                    Value::Array(vec![Value::Str("OMIM:142623".into())])
                ),
            ]
        );
        // Neither field: no conditions at all, so no new summary field.
        assert_eq!(conditions(&info_map("GENEINFO=RET:5979")), None);
        // CLNDN without CLNDISDB, as in a hand-built file.
        let bare = conditions(&info_map("CLNDN=Medullary_thyroid_carcinoma")).unwrap();
        assert_eq!(bare[0].name, "Medullary thyroid carcinoma");
        assert!(bare[0].ids.is_empty());
    }

    #[test]
    fn rsid_fields() {
        assert!(is_rsid("rs123"));
        assert!(is_rsid("RS9"));
        assert!(!is_rsid("rs"));
        assert!(!is_rsid("COSV1"));
    }
}
