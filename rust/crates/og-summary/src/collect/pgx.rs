//! The pharmacogenomics sections: PharmCAT (step 07), the CPIC table (step
//! 27), pypgx (step 32) and Cyrius (step 21), and the summary's `cyp2d6`
//! block, which sets the three CYP2D6 callers side by side by step 36's
//! rule (`og_steps::pgx_rules`).

use super::clinvar::{obj, opt_int, opt_s};
use super::model::{Section, State};
use super::scan::FolderIndex;
use super::sections::Data;
use super::text::{self, cell, stripped};
use indexmap::IndexMap;
use og_steps::pgx_rules::{CYP2D6_GT_OK, is_call, same_diplotype};
use og_steps::pypgx_summary::{LOW_GQ, NOT_CALLABLE, cyp2d6_phenotype};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use pycompat::text::{lower, strip, upper};
use std::fs::{self, File, Metadata};
use std::io::{self, Read};
use std::os::unix::fs::MetadataExt;

/// The label of pypgx's CYP2D6 call when it is the only usable one.
pub const PROBABLE: &str = "probable (one caller: pypgx)";
/// The rows of the CYP2D6 depth check the reports show.
pub const DEPTH_CHECK_KEYS: [&str; 9] = [
    "status",
    "gene_depth_all",
    "gene_depth_mapq1",
    "flank_depth_all",
    "flank_depth_mapq1",
    "gene_mapq1_share",
    "gene_mapq20_share",
    "body_mapq1_share",
    "body_mapq20_share",
];

fn rows_or_note(path: &str) -> Result<Vec<DictRow>, String> {
    text::rows(path).map_err(|e| e.note())
}

/// `row.get(key, "")`: `""` without the column, `None` for a short row.
fn get_default(r: &DictRow, key: &str) -> Value {
    match r.get(key) {
        None => Value::Str(String::new()),
        Some(v) => opt_s(v),
    }
}

/// `row[key]` as JSON: a `KeyError` note without the column.
fn need(r: &DictRow, key: &str) -> Result<Value, String> {
    text::need(r, key).map(opt_s)
}

/// Identity and timestamps of the file that supplied an output. Comparing
/// both timestamps, size, and inode catches edits and atomic replacements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct PgxFileStamp {
    identity: (u64, u64),
    size: u64,
    modified: (i64, i64),
    changed: (i64, i64),
}

impl PgxFileStamp {
    pub(super) fn from_metadata(meta: &Metadata) -> Self {
        Self {
            identity: (meta.dev(), meta.ino()),
            size: meta.len(),
            modified: (meta.mtime(), meta.mtime_nsec()),
            changed: (meta.ctime(), meta.ctime_nsec()),
        }
    }

    pub(super) fn mtime_ns(self) -> i128 {
        i128::from(self.modified.0) * 1_000_000_000 + i128::from(self.modified.1)
    }

    pub(super) fn mtime(self) -> f64 {
        pycompat::mtime::from_parts(self.modified.0, self.modified.1)
    }
}

fn read_stamped<T>(
    path: &str,
    io_note: impl Fn(&io::Error) -> String,
    read: impl FnOnce(&File, PgxFileStamp) -> Result<T, String>,
) -> Result<(T, PgxFileStamp), String> {
    let file = File::open(path).map_err(|e| io_note(&e))?;
    let stamp = || {
        file.metadata()
            .map(|m| PgxFileStamp::from_metadata(&m))
            .map_err(|e| io_note(&e))
    };
    let before = stamp()?;
    let data = read(&file, before)?;
    if stamp()? != before {
        return Err(format!(
            "{} changed while it was being read. Try again.",
            crate::basename(path)
        ));
    }
    Ok((data, before))
}

fn text_open_note(path: &str, error: &io::Error) -> String {
    text::ReadError::Os(crate::os_error(error, path)).note()
}

fn text_reader(path: &str, file: &File) -> Result<Box<dyn io::BufRead>, String> {
    file.try_clone()
        .and_then(og_io::reader)
        .map_err(|e| text_open_note(path, &e))
}

fn rows_from_file(path: &str, file: &File) -> Result<Vec<DictRow>, String> {
    text::rows_from(text_reader(path, file)?).map_err(|e| e.note())
}

pub(super) fn read_pharmcat_report(path: &str) -> Result<(Vec<u8>, PgxFileStamp), String> {
    let io_note =
        |e: &io::Error| format!("{}: {}", crate::basename(path), crate::os_error(e, path));
    read_stamped(path, io_note, |mut file, _| {
        let mut raw = Vec::new();
        file.read_to_end(&mut raw).map_err(|e| io_note(&e))?;
        Ok(raw)
    })
}

// --- PharmCAT ------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct PharmCat {
    pub version: String,
    pub html_report: bool,
}

/// `json.load` of a file opened as text: universal newlines, and Python's
/// `JSONDecodeError` text (`MSG: line L column C (char N)`, in code points).
fn json_load(raw: &str) -> Result<Value, String> {
    let text = raw.replace("\r\n", "\n").replace('\r', "\n");
    if text.starts_with('\u{feff}') {
        return Err(
            "Unexpected UTF-8 BOM (decode using utf-8-sig): line 1 column 1 (char 0)".into(),
        );
    }
    pycompat::json::loads(&text).map_err(|e| match e {
        pycompat::json::JsonError::Decode(what, at) => {
            let before = &text[..at.min(text.len())];
            let pos = before.chars().count();
            let line = before.matches('\n').count() + 1;
            let col = match before.rfind('\n') {
                Some(i) => before[i + 1..].chars().count() + 1,
                None => pos + 1,
            };
            format!("{what}: line {line} column {col} (char {pos})")
        }
        other => other.to_string(),
    })
}

impl PharmCat {
    pub fn read(path: &str) -> Result<PharmCat, String> {
        let (raw, _) = read_pharmcat_report(path)?;
        Self::from_bytes(path, raw)
    }

    pub(super) fn from_bytes(path: &str, raw: Vec<u8>) -> Result<PharmCat, String> {
        let body = String::from_utf8(raw)
            .map_err(|e| format!("{}: 'utf-8' codec can't decode: {e}", crate::basename(path)))?;
        let data = json_load(&body).map_err(|e| format!("{}: {e}", crate::basename(path)))?;
        let version = match &data {
            Value::Object(m) => match m.get("pharmcatVersion") {
                None => String::new(),
                Some(v) => pycompat::value::py_str(v).map_err(|e| e.to_string())?,
            },
            _ => String::new(),
        };
        let html = path.strip_suffix(".json").map(|p| format!("{p}.html"));
        Ok(PharmCat {
            version,
            html_report: html.is_some_and(crate::is_file),
        })
    }

    pub fn to_json(&self) -> Value {
        obj([
            ("version", Value::Str(self.version.clone())),
            ("html_report", Value::Bool(self.html_report)),
        ])
    }
}

// --- CPIC ----------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct CpicGene {
    pub gene: Value,
    pub diplotype: Value,
    pub phenotype: Value,
    pub status: Value,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Cpic {
    pub genes: Vec<CpicGene>,
    pub parse_failed: bool,
    pub warnings: Vec<String>,
}

impl Cpic {
    /// `sec_cpic`: the phenotype table and, beside it, the recommendation
    /// text's parse failure and warnings.
    pub fn read(path: &str, s: &str) -> Result<Cpic, String> {
        let rows = rows_or_note(path)?;
        let rec = Self::recommendations_path(path, s);
        let lines = if crate::is_file(&rec) {
            text::lines(&rec).map_err(|e| e.note())?
        } else {
            Vec::new()
        };
        Ok(Self::from_outputs(&rows, &lines))
    }

    fn recommendations_path(path: &str, s: &str) -> String {
        crate::join(
            text::dirname(path),
            &format!("{s}_cpic_recommendations.txt"),
        )
    }

    pub(super) fn read_with_index(
        path: &str,
        s: &str,
        index: &FolderIndex,
        report_mtime: Option<i128>,
    ) -> Result<(Cpic, PgxFileStamp), String> {
        let check = |stamp: PgxFileStamp| {
            if report_mtime.is_some_and(|report| stamp.mtime_ns() < report) {
                Err(
                    "CPIC output predates the selected PharmCAT report. Run step 27 again."
                        .to_owned(),
                )
            } else {
                Ok(())
            }
        };
        let (rows, stamp) = read_stamped(
            path,
            |e| text_open_note(path, e),
            |file, stamp| {
                check(stamp)?;
                rows_from_file(path, file)
            },
        )?;
        let rec = Self::recommendations_path(path, s);
        let lines = if index.is_file(&rec) {
            let (lines, _) = read_stamped(
                &rec,
                |e| text_open_note(&rec, e),
                |file, stamp| {
                    check(stamp)?;
                    text::lines_from(text_reader(&rec, file)?).map_err(|e| e.note())
                },
            )?;
            lines
        } else {
            Vec::new()
        };
        Ok((Self::from_outputs(&rows, &lines), stamp))
    }

    fn from_outputs(rows: &[DictRow], recommendations: &[String]) -> Cpic {
        let genes: Vec<CpicGene> = rows
            .iter()
            .map(|r| CpicGene {
                gene: get_default(r, "Gene"),
                diplotype: get_default(r, "Diplotype"),
                phenotype: get_default(r, "Phenotype"),
                status: get_default(r, "Status"),
            })
            .collect();
        let (mut warnings, mut failed) = (Vec::new(), false);
        for line in recommendations {
            if line.contains("PARSING FAILED") {
                failed = true;
            }
            let t = strip(line, None);
            if let Some(w) = t.strip_prefix("WARNING:") {
                warnings.push(strip(w, None).to_owned());
            }
        }
        let parse_failed = failed || genes.is_empty();
        Cpic {
            genes,
            parse_failed,
            warnings,
        }
    }

    fn count(&self, status: &str) -> Value {
        Value::Int(
            self.genes
                .iter()
                .filter(|g| matches!(&g.status, Value::Str(s) if s == status))
                .count() as i128,
        )
    }

    /// The CYP2D6 row, if the table has one.
    pub fn cyp2d6(&self) -> Option<&CpicGene> {
        self.genes
            .iter()
            .find(|g| matches!(&g.gene, Value::Str(s) if s == "CYP2D6"))
    }

    pub fn to_json(&self) -> Value {
        let mut pairs = vec![
            (
                "genes",
                Value::Array(
                    self.genes
                        .iter()
                        .map(|g| {
                            obj([
                                ("gene", g.gene.clone()),
                                ("diplotype", g.diplotype.clone()),
                                ("phenotype", g.phenotype.clone()),
                                ("status", g.status.clone()),
                            ])
                        })
                        .collect(),
                ),
            ),
            ("non_normal", self.count("non-normal")),
            ("ambiguous", self.count("ambiguous")),
            ("not_called", self.count("not called")),
            ("unclassified", self.count("unclassified")),
        ];
        // The genes whose call rests on positions PharmCAT never read
        // (step 27's `incomplete`). Written only when there is one, so a
        // summary without such a gene stays as it was; a reader takes a
        // missing count as 0.
        let incomplete = self.count("incomplete");
        if incomplete != Value::Int(0) {
            pairs.push(("incomplete", incomplete));
        }
        pairs.extend([
            ("parse_failed", Value::Bool(self.parse_failed)),
            (
                "warnings",
                Value::Array(self.warnings.iter().cloned().map(Value::Str).collect()),
            ),
        ]);
        obj(pairs)
    }
}

// --- pypgx ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Pypgx {
    pub genes_total: usize,
    pub genes_called: usize,
    pub cyp2d6: String,
    /// Gene (as JSON's key text) to the copy-number call or why none.
    pub cnv_call: IndexMap<String, String>,
    pub not_callable: Vec<Value>,
    pub low_gq: Vec<Value>,
    /// phenotype, defining_filter, quality of the CYP2D6 row.
    pub cyp2d6_evidence: Option<[String; 3]>,
    pub depth_check: Option<IndexMap<String, String>>,
    /// conflicts, one_tool_only, concordant.
    pub comparison: Option<[usize; 3]>,
    unresolved_comparisons: usize,
}

/// A JSON object key from a cell that may be `None` (`json.dumps` writes `null`).
fn key_text(v: Option<&str>) -> String {
    v.unwrap_or("null").to_owned()
}

impl Pypgx {
    pub fn read(path: &str, s: &str) -> Result<Pypgx, String> {
        let index = FolderIndex::default();
        let mut data = Self::from_rows(path, s, &index, &rows_or_note(path)?)?;
        let comp = Self::comparison_path(path, s);
        if index.is_file(&comp) {
            data.count_comparison(&rows_or_note(&comp)?);
        }
        Ok(data)
    }

    fn comparison_path(path: &str, s: &str) -> String {
        crate::join(text::dirname(path), &format!("{s}_pharmcat_comparison.tsv"))
    }

    pub(super) fn read_with_index(
        path: &str,
        s: &str,
        index: &FolderIndex,
        report_mtime: Option<i128>,
    ) -> Result<(Pypgx, PgxFileStamp), String> {
        let (rows, stamp) = read_stamped(
            path,
            |e| text_open_note(path, e),
            |file, _| rows_from_file(path, file),
        )?;
        let mut data = Self::from_rows(path, s, index, &rows)?;
        let comp = Self::comparison_path(path, s);
        if let Some(report) = report_mtime
            && index.is_file(&comp)
        {
            let minimum = report.max(stamp.mtime_ns());
            // The comparison is optional. A stale or unreadable copy
            // cannot establish agreement and does not hide step 32 itself.
            let rows = read_stamped(
                &comp,
                |e| text_open_note(&comp, e),
                |file, stamp| {
                    if stamp.mtime_ns() < minimum {
                        return Ok(None);
                    }
                    rows_from_file(&comp, file).map(Some)
                },
            )
            .ok()
            .and_then(|(rows, _)| rows);
            if let Some(rows) = rows
                && fs::metadata(path).is_ok_and(|meta| PgxFileStamp::from_metadata(&meta) == stamp)
            {
                data.count_comparison(&rows);
            }
        }
        Ok((data, stamp))
    }

    fn count_comparison(&mut self, rows: &[DictRow]) {
        let (mut conflicts, mut one_tool, mut concordant, mut unresolved) = (0, 0, 0, 0);
        for row in rows {
            match cell(row, "Match") {
                Some("No") => conflicts += 1,
                Some("pypgx only" | "PharmCAT only") => one_tool += 1,
                Some("Yes") => concordant += 1,
                Some("unresolved") => unresolved += 1,
                _ => {}
            }
        }
        self.comparison = Some([conflicts, one_tool, concordant]);
        self.unresolved_comparisons = unresolved;
    }

    fn from_rows(
        path: &str,
        s: &str,
        index: &FolderIndex,
        rows: &[DictRow],
    ) -> Result<Pypgx, String> {
        // A called gene is one whose diplotype is a call by
        // `og_steps::pgx_rules::is_call`, the rule of step 32's Status column
        // and of step 36: `*1/Indeterminate`, one allele or several
        // diplotypes are not.
        let called = rows
            .iter()
            .filter(|r| is_call(stripped(r, "Diplotype")))
            .count();
        let cyp_row = rows.iter().find(|r| cell(r, "Gene") == Some("CYP2D6"));
        let cyp = cyp_row.and_then(|r| cell(r, "Diplotype")).unwrap_or("");
        let mut cnv_call = IndexMap::new();
        for r in rows {
            let status = stripped(r, "Status");
            if upper(stripped(r, "Source")) != "BAM" || status == NOT_CALLABLE {
                continue;
            }
            let v = stripped(r, "CNV_call");
            let gene = key_text(text::need(r, "Gene")?);
            let call = if !matches!(v, "" | ".") && !v.starts_with("N/A") {
                v.to_owned()
            } else if lower(status) == "failed" || upper(stripped(r, "Diplotype")) == "FAILED" {
                "not called: pypgx failed".to_owned()
            } else if status.contains("depth check") || v.contains("depth check") {
                "not called: the CYP2D6 depth check failed".to_owned()
            } else {
                "not called: pypgx gave no copy-number call".to_owned()
            };
            cnv_call.insert(gene, call);
        }
        let mut not_callable = Vec::new();
        for r in rows
            .iter()
            .filter(|r| stripped(r, "Status") == NOT_CALLABLE)
        {
            not_callable.push(need(r, "Gene")?);
        }
        let mut low_gq = Vec::new();
        for r in rows.iter().filter(|r| stripped(r, "Quality") == LOW_GQ) {
            let gene = need(r, "Gene")?;
            let min = stripped(r, "Min_GQ");
            let min_gq = if pycompat::text::isdigit(min) {
                opt_int(crate::int(min).ok())
            } else {
                Value::Null
            };
            low_gq.push(obj([
                ("gene", gene),
                ("diplotype", Value::Str(stripped(r, "Diplotype").to_owned())),
                ("min_gq", min_gq),
                (
                    "weakest",
                    Value::Str(stripped(r, "Weakest_variant").to_owned()),
                ),
            ]));
        }
        let cyp2d6_evidence = cyp_row.map(|r| {
            [
                stripped(r, "Phenotype").to_owned(),
                stripped(r, "Defining_filter").to_owned(),
                stripped(r, "Quality").to_owned(),
            ]
        });
        let dir = text::dirname(path);
        let dc = crate::join(dir, &format!("{s}_cyp2d6_depth_check.tsv"));
        let depth_check = if index.is_file(&dc) {
            let mut kv: IndexMap<String, String> = IndexMap::new();
            for line in text::lines(&dc).map_err(|e| e.note())? {
                if let Some((k, v)) = line.split_once('\t') {
                    kv.insert(k.to_owned(), v.to_owned());
                }
            }
            Some(
                DEPTH_CHECK_KEYS
                    .iter()
                    .filter_map(|k| kv.get(*k).map(|v| ((*k).to_owned(), v.clone())))
                    .collect(),
            )
        } else {
            None
        };
        Ok(Pypgx {
            genes_total: rows.len(),
            genes_called: called,
            cyp2d6: if cyp.is_empty() { "not called" } else { cyp }.to_owned(),
            cnv_call,
            not_callable,
            low_gq,
            cyp2d6_evidence,
            depth_check,
            comparison: None,
            unresolved_comparisons: 0,
        })
    }

    pub fn to_json(&self) -> Value {
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("genes_total".into(), Value::Int(self.genes_total as i128));
        m.insert("genes_called".into(), Value::Int(self.genes_called as i128));
        m.insert("cyp2d6".into(), Value::Str(self.cyp2d6.clone()));
        m.insert(
            "cnv_call".into(),
            Value::Object(
                self.cnv_call
                    .iter()
                    .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                    .collect(),
            ),
        );
        m.insert(
            "not_callable".into(),
            Value::Array(self.not_callable.clone()),
        );
        m.insert("low_gq".into(), Value::Array(self.low_gq.clone()));
        if let Some([p, f, q]) = &self.cyp2d6_evidence {
            m.insert(
                "cyp2d6_evidence".into(),
                obj([
                    ("phenotype", Value::Str(p.clone())),
                    ("defining_filter", Value::Str(f.clone())),
                    ("quality", Value::Str(q.clone())),
                ]),
            );
        }
        if let Some(d) = &self.depth_check {
            m.insert(
                "depth_check".into(),
                Value::Object(
                    d.iter()
                        .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                        .collect(),
                ),
            );
        }
        if let Some([c, o, y]) = self.comparison {
            let mut counts = vec![
                ("conflicts", Value::Int(c as i128)),
                ("one_tool_only", Value::Int(o as i128)),
                ("concordant", Value::Int(y as i128)),
            ];
            if self.unresolved_comparisons > 0 {
                counts.push((
                    "unresolved",
                    Value::Int(self.unresolved_comparisons as i128),
                ));
            }
            m.insert("comparison".into(), obj(counts));
        }
        Value::Object(m)
    }
}

// --- Cyrius --------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Cyrius {
    pub genotype: String,
    /// `None` for a row cut short of the column.
    pub filter: Option<String>,
}

impl Cyrius {
    pub fn read(path: &str) -> Result<Cyrius, String> {
        let rows = rows_or_note(path)?;
        let r = rows.first();
        let genotype = r.and_then(|r| cell(r, "Genotype")).unwrap_or("");
        let filter = match r.map(|r| r.get("Filter")) {
            None | Some(None) => Some(String::new()),
            Some(Some(v)) => v.map(str::to_owned),
        };
        Ok(Cyrius {
            genotype: if genotype.is_empty() {
                "none"
            } else {
                genotype
            }
            .to_owned(),
            filter,
        })
    }

    pub fn to_json(&self) -> Value {
        obj([
            ("genotype", Value::Str(self.genotype.clone())),
            ("filter", opt_s(self.filter.as_deref())),
        ])
    }
}

// --- the cyp2d6 block ----------------------------------------------------------------

/// Step 36's CYP2D6 row, as the summary keeps it.
#[derive(Debug, Clone, PartialEq)]
pub struct Consensus {
    pub result: String,
    pub passed_to_pharmcat: bool,
    pub reason: String,
    pub source: Option<String>,
}

/// pypgx's call alone, labelled.
#[derive(Debug, Clone, PartialEq)]
pub struct Probable {
    pub diplotype: String,
    pub phenotype: String,
}

/// The `cyp2d6` block of summary.json.
#[derive(Debug, Clone, PartialEq)]
pub struct Cyp2d6 {
    pub pharmcat: Value,
    pub pypgx: Value,
    pub cyrius: Value,
    pub agree: Option<bool>,
    pub consensus: Option<Consensus>,
    pub probable: Option<Probable>,
}

/// The PyPGx evidence needed to keep a probable, one-caller CYP2D6 call.
pub fn verified_cyp2d6_evidence(
    depth_status: Option<&str>,
    defining_filter: Option<&str>,
    quality: Option<&str>,
) -> bool {
    depth_status == Some("ok") && defining_filter == Some("PASS") && quality == Some(CYP2D6_GT_OK)
}

/// `probable_cyp2d6`: pypgx's call when it is the only usable one.
fn probable(
    diplotype: &str,
    evidence: Option<&[String; 3]>,
    cyrius: Option<&Cyrius>,
    depth_status: Option<&str>,
) -> Option<Probable> {
    if !is_call(diplotype) {
        return None;
    }
    if let Some(c) = cyrius
        && is_call(&c.genotype)
        && c.filter.as_deref() == Some("PASS")
    {
        return None;
    }
    let [_, filter, quality] = evidence?;
    if !verified_cyp2d6_evidence(depth_status, Some(filter), Some(quality)) {
        return None;
    }
    Some(Probable {
        diplotype: strip(diplotype, None).to_owned(),
        phenotype: cyp2d6_phenotype(diplotype)?.to_owned(),
    })
}

/// `read_consensus`: step 36's CYP2D6 row, or `None` when the table is
/// missing, older than a caller's result it was made from, or has no
/// CYP2D6 row.
fn read_consensus(
    found: Option<(String, String)>,
    dir: &str,
    sources: [Option<&str>; 2],
) -> Result<Option<Consensus>, String> {
    let Some((p, rel)) = found else {
        return Ok(None);
    };
    let mtime = |x: &str| pycompat::mtime::mtime(x).map_err(|e| crate::os_error(&e, x));
    let own = mtime(&p)?;
    for src in sources.into_iter().flatten() {
        if mtime(&crate::join(dir, src))? > own {
            return Ok(None);
        }
    }
    let rows = text::rows(&p).map_err(|e| e.text())?;
    let Some(row) = rows.iter().find(|r| stripped(r, "Gene") == "CYP2D6") else {
        return Ok(None);
    };
    Ok(Some(Consensus {
        result: text::cell_or(row, "Result").to_owned(),
        passed_to_pharmcat: cell(row, "Outside_call") == Some("yes"),
        reason: text::cell_or(row, "Reason").to_owned(),
        source: Some(rel),
    }))
}

impl Cyp2d6 {
    /// `cyp2d6_block` over the three caller sections.
    pub fn new(
        cpic: &Section,
        pypgx: &Section,
        cyrius: &Section,
        consensus_at: Option<(String, String)>,
        dir: &str,
    ) -> Cyp2d6 {
        let pc = match &cpic.data {
            Some(Data::Cpic(c)) => c.cyp2d6(),
            _ => None,
        };
        let pd = match (&pypgx.data, pypgx.state) {
            (Some(Data::Pypgx(p)), State::Ok) => Some(p),
            _ => None,
        };
        let cy = match (&cyrius.data, cyrius.state) {
            (Some(Data::Cyrius(c)), State::Ok) => Some(c),
            _ => None,
        };
        let failed = |s: &Section| {
            (s.state == State::Failed).then(|| Value::Str(format!("failed (step {})", s.spec.step)))
        };
        let pg = pd.map(|p| p.cyp2d6.as_str());
        let pg_ok = pg.is_some_and(is_call);
        let cy_ok = cy.is_some_and(|c| is_call(&c.genotype) && c.filter.as_deref() == Some("PASS"));
        let cy_txt = cy.map(|c| {
            let mut t = c.genotype.clone();
            if is_call(&t) && !cy_ok {
                let f = c
                    .filter
                    .as_deref()
                    .filter(|f| !f.is_empty())
                    .unwrap_or("missing");
                t.push_str(&format!(" (not usable: Filter {f})"));
            }
            t
        });
        let pharmcat = match pc {
            Some(g) => {
                let st = &g.status;
                // A call that is not one result, or that rests on positions
                // PharmCAT never read, shows as its status.
                if matches!(st, Value::Str(s) if s == "not called" || s == "ambiguous" || s == "incomplete")
                {
                    st.clone()
                } else {
                    g.diplotype.clone()
                }
            }
            None => failed(cpic).unwrap_or(Value::Null),
        };
        let agree = match (pg_ok && cy_ok, pg, cy) {
            (true, Some(a), Some(c)) => Some(same_diplotype(a, &c.genotype)),
            _ => None,
        };
        let consensus = match read_consensus(
            consensus_at,
            dir,
            [pypgx.source.as_deref(), cyrius.source.as_deref()],
        ) {
            Ok(c) => c,
            Err(e) => Some(Consensus {
                result: "unreadable".into(),
                passed_to_pharmcat: false,
                reason: e,
                source: None,
            }),
        };
        let probable = match (pg_ok, pd) {
            (true, Some(p)) => probable(
                &p.cyp2d6,
                p.cyp2d6_evidence.as_ref(),
                cy,
                p.depth_check
                    .as_ref()
                    .and_then(|d| d.get("status"))
                    .map(String::as_str),
            ),
            _ => None,
        };
        Cyp2d6 {
            pharmcat,
            pypgx: failed(pypgx).unwrap_or_else(|| opt_s(pg)),
            cyrius: failed(cyrius).unwrap_or_else(|| opt_s(cy_txt.as_deref())),
            agree,
            consensus,
            probable,
        }
    }

    pub fn to_json(&self) -> Value {
        obj([
            (
                "calls",
                obj([
                    ("PharmCAT", self.pharmcat.clone()),
                    ("pypgx", self.pypgx.clone()),
                    ("Cyrius", self.cyrius.clone()),
                ]),
            ),
            ("agree", self.agree.map_or(Value::Null, Value::Bool)),
            (
                "consensus",
                self.consensus.as_ref().map_or(Value::Null, |c| {
                    obj([
                        ("result", Value::Str(c.result.clone())),
                        ("passed_to_pharmcat", Value::Bool(c.passed_to_pharmcat)),
                        ("reason", Value::Str(c.reason.clone())),
                        ("source", opt_s(c.source.as_deref())),
                    ])
                }),
            ),
            (
                "probable",
                self.probable.as_ref().map_or(Value::Null, |p| {
                    obj([
                        ("diplotype", Value::Str(p.diplotype.clone())),
                        ("phenotype", Value::Str(p.phenotype.clone())),
                        ("label", Value::Str(PROBABLE.into())),
                    ])
                }),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_errors_read_as_python_words_them() {
        assert_eq!(
            json_load("{\"pharmcatVersion\": ").unwrap_err(),
            "Expecting value: line 1 column 21 (char 20)"
        );
        assert_eq!(
            json_load("{\r\n\"é\": x").unwrap_err(),
            "Expecting value: line 2 column 6 (char 7)"
        );
        assert!(
            json_load("\u{feff}{}")
                .unwrap_err()
                .starts_with("Unexpected UTF-8 BOM")
        );
        assert!(json_load("[1]").is_ok());
    }

    /// The checks of step 32's probable CYP2D6 call, from
    /// tests/test_pgx_outside_calls.py, which tested the Python rule before
    /// this port replaced it.
    #[test]
    fn pypgx_alone_is_probable_only_on_clean_evidence() {
        let ev = |filter: &str, quality: &str| {
            Some([
                "Ultrarapid Metabolizer".to_owned(),
                filter.to_owned(),
                quality.to_owned(),
            ])
        };
        let cy = |g: &str, f: &str| Cyrius {
            genotype: g.into(),
            filter: Some(f.into()),
        };
        let p = |e: Option<[String; 3]>, c: Option<&Cyrius>, depth: &str| {
            probable("*2x2/*41", e.as_ref(), c, Some(depth))
        };
        assert_eq!(
            p(ev("PASS", CYP2D6_GT_OK), None, "ok"),
            Some(Probable {
                diplotype: "*2x2/*41".into(),
                phenotype: "Normal Metabolizer".into()
            })
        );
        let none = cy("None", "Not_assigned_to_haplotypes");
        assert!(
            p(ev("PASS", CYP2D6_GT_OK), Some(&none), "ok").is_some(),
            "Cyrius ran, no call"
        );
        assert!(
            p(ev("PASS", CYP2D6_GT_OK), None, "unreliable").is_none(),
            "a failed depth check"
        );
        let call = cy("*2x2/*41", "PASS");
        assert!(
            p(ev("PASS", CYP2D6_GT_OK), Some(&call), "ok").is_none(),
            "two callers decide"
        );
        for (filter, quality) in [
            ("PASS", "ok"),
            ("none", "N/A"),
            ("PASS", "CYP2D6 reference allele not verified"),
            ("PASS", "low-confidence: check the reads"),
            ("not PASS: chr22:42128945 C>T RefCall", "ok"),
            ("not in pypgx's table: *99", "ok"),
            ("PASS", "GQ not in the VCF: check the reads"),
        ] {
            assert!(
                p(ev(filter, quality), None, "ok").is_none(),
                "{filter} {quality}"
            );
        }
        assert!(
            p(None, None, "ok").is_none(),
            "a summary without the columns"
        );
        let verified = ev("PASS", CYP2D6_GT_OK);
        assert!(probable("*2x2/*41", verified.as_ref(), None, None).is_none());
        assert!(probable("None", verified.as_ref(), None, Some("ok")).is_none());
    }

    /// Step 27's phenotypes table with these rows, read as the summary reads
    /// it.
    fn cpic(rows: &str) -> Value {
        let dir = std::env::temp_dir().join(format!(
            "og-summary-pgx-incomplete-{}-{}",
            std::process::id(),
            rows.len()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let tsv = dir.join("S_phenotypes.tsv");
        std::fs::write(&tsv, format!("Gene\tDiplotype\tPhenotype\tStatus\n{rows}")).unwrap();
        let c = Cpic::read(&tsv.to_string_lossy(), "S").unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        c.to_json()
    }

    /// Issue #411, plat-49: a gene step 27 marks `incomplete` (its call rests
    /// on positions PharmCAT never read) is counted apart, never as normal or
    /// unclassified; a table with none writes no count, as before.
    #[test]
    fn a_gene_whose_call_rests_on_unread_positions_is_counted_as_incomplete() {
        let Value::Object(j) = cpic(
            "CYP2C19\t*1/*1\tNormal Metabolizer [incomplete: positions not read: rs4244285]\tincomplete\n\
             CYP2C9\t*1/*2\tIntermediate Metabolizer\tnon-normal\n\
             CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\n",
        ) else {
            panic!("not an object")
        };
        assert_eq!(j.get("incomplete"), Some(&Value::Int(1)), "{j:?}");
        assert_eq!(j.get("non_normal"), Some(&Value::Int(1)));
        assert_eq!(j.get("unclassified"), Some(&Value::Int(0)));
        let Some(Value::Array(genes)) = j.get("genes") else {
            panic!("no genes")
        };
        assert!(
            matches!(&genes[0], Value::Object(g)
                if g.get("status") == Some(&Value::Str("incomplete".into()))),
            "{genes:?}"
        );
        let Value::Object(j) = cpic("CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\n") else {
            panic!("not an object")
        };
        assert!(
            !j.contains_key("incomplete"),
            "no incomplete gene: the summary is as it was: {j:?}"
        );
    }

    #[test]
    fn the_depth_check_keeps_the_mean_depths_beside_the_shares() {
        let dir = std::env::temp_dir().join(format!("og-summary-pgx-depth-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let summary = dir.join("S_pypgx_summary.tsv");
        std::fs::write(
            &summary,
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
             CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("S_cyp2d6_depth_check.tsv"),
            "status\tok\n\
             message\tsynthetic depth check\n\
             gene_depth_all\t18.53\n\
             gene_depth_mapq1\t16.79\n\
             flank_depth_all\t29.68\n\
             flank_depth_mapq1\t29.67\n\
             gene_mapq1_share\t0.91\n\
             body_depth_all\tnot measured\n",
        )
        .unwrap();

        let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
        std::fs::remove_dir_all(&dir).unwrap();
        let depth = pypgx.unwrap().depth_check.unwrap();

        for (key, value) in [
            ("status", "ok"),
            ("gene_depth_all", "18.53"),
            ("gene_depth_mapq1", "16.79"),
            ("flank_depth_all", "29.68"),
            ("flank_depth_mapq1", "29.67"),
            ("gene_mapq1_share", "0.91"),
        ] {
            assert_eq!(
                depth.get(key).map(String::as_str),
                Some(value),
                "{key}: {depth:?}"
            );
        }
        assert!(!depth.contains_key("message"));
        assert!(!depth.contains_key("body_depth_all"));
    }
}
