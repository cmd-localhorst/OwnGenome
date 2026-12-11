//! Structural-variant calls and deletion evidence from AnnotSV and step 35.

use super::phase::{Evidence, Scope};
use super::text::{self, EvidenceRows, cell, rows};
use indexmap::IndexMap;
use og_cn::catalog::{Catalog, Locus};
use og_steps::sv::independent_depth::{
    DETAIL, RATIO, SOURCE, STATUS, legacy_large_copy_number, needs_review,
};
use og_steps::sv::postfilter::{
    CLINICAL_COMMON, CLINICAL_COMMON_EXACT, ConsensusSupport, DISRUPTED_GENES, Membership,
    SOURCE_FILTER,
};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use pycompat::text::isdigit;
use std::collections::HashMap;

/// A local structural or copy-number observation.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Deletion {
    pub loss: bool,
    pub chrom: String,
    pub start: i128,
    pub end: i128,
    /// Reported dosage and its expected baseline, when from a read-depth table.
    pub remaining: Option<usize>,
    /// The call's GT and phase set (AnnotSV only).
    pub gt: Option<String>,
}

/// A normalized VCF allele key.
pub type VKey = (String, i128, String, String);

/// One AnnotSV row as the two-hit and ACMG rules read it.
#[derive(Debug, Clone, PartialEq)]
pub struct SvRow {
    /// `SV_chrom:SV_start-SV_end` as AnnotSV writes it.
    pub sv: String,
    pub sv_type: Option<String>,
    pub gt: Option<String>,
    pub ps: Option<String>,
    pub acmg_class: Option<String>,
    pub genes: Vec<String>,
    pub filter_passed: Option<bool>,
    pub disrupted_genes: Vec<String>,
    pub caller: Option<String>,
    /// Callers supporting it in step 22's consensus; `None` without one.
    pub support: Option<i128>,
    /// The secondary-findings rule sets aside SVs with a common same-type
    /// BED record at identical boundaries.
    pub common: bool,
    pub clinical_common: Option<String>,
    pub independent_depth: Option<IndependentDepth>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct IndependentDepth {
    pub status: String,
    pub detail: String,
    pub source: String,
    pub ratio: Option<f64>,
}

impl IndependentDepth {
    pub(super) fn from_cells(read: impl Fn(&'static str) -> Option<String>) -> Option<Self> {
        let status = read(STATUS)?;
        if status.is_empty() {
            return None;
        }
        Some(Self {
            status,
            detail: read(DETAIL).unwrap_or_default(),
            source: read(SOURCE).unwrap_or_default(),
            ratio: read(RATIO)
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|v| v.is_finite() && *v >= 0.0),
        })
    }

    pub(super) fn fields(&self) -> [(&'static str, Value); 4] {
        [
            ("independent_depth_status", Value::Str(self.status.clone())),
            ("independent_depth_detail", Value::Str(self.detail.clone())),
            ("independent_depth_source", Value::Str(self.source.clone())),
            (
                "independent_depth_ratio",
                self.ratio.map_or(Value::Null, Value::Float),
            ),
        ]
    }

    fn needs_review(&self) -> bool {
        needs_review(&self.status)
    }
}

impl SvRow {
    fn depth_unresolved(&self) -> bool {
        self.independent_depth.as_ref().map_or_else(
            || legacy_large_copy_number(self.sv_type.as_deref().unwrap_or_default(), &self.sv),
            IndependentDepth::needs_review,
        )
    }

    pub(super) fn depth_review(&self) -> Option<String> {
        if !self.depth_unresolved() {
            return None;
        }
        let Some(evidence) = &self.independent_depth else {
            return Some("Independent depth not assessed in this result.".into());
        };
        Some(
            format!("Independent depth {}. {}", evidence.status, evidence.detail)
                .trim()
                .to_owned(),
        )
    }

    /// `str(acmg_class)`.
    pub fn class(&self) -> &str {
        self.acmg_class.as_deref().unwrap_or("None")
    }
}

/// Step 05's checked class 4 and 5 table: its class 4 and 5 rows, `None`
/// when there is no table, or the error text the rules print.
pub fn read_annotsv(
    at: Option<(String, String)>,
    consensus: Option<String>,
) -> Result<Option<Vec<SvRow>>, String> {
    let mut checked = text::EvidenceRows::default();
    let decoded = read_annotsv_with_rows(at, consensus, &mut checked)?;
    if let Some(reason) = checked.diagnostic() {
        return Err(reason);
    }
    Ok(decoded)
}

pub(super) fn read_annotsv_with_rows(
    at: Option<(String, String)>,
    consensus: Option<String>,
    checked: &mut text::EvidenceRows,
) -> Result<Option<Vec<SvRow>>, String> {
    let Some((p, _)) = at else {
        return Ok(None);
    };
    let size = std::fs::metadata(&p)
        .map_err(|e| crate::os_error(&e, &p))?
        .len();
    let rows = if size > 0 {
        rows(&p).map_err(|e| e.text())?
    } else {
        Vec::new()
    };
    const NEED: [&str; 9] = [
        "ACMG_class",
        "Caller",
        "Common",
        "Exon_edge",
        "Population_AF",
        "SV_chrom",
        "SV_end",
        "SV_start",
        "SV_type",
    ];
    if let Some(r) = rows.first()
        && NEED.iter().any(|k| r.get(k).is_none())
    {
        let list: Vec<String> = NEED.iter().map(|k| crate::repr(k)).collect();
        return Err(format!(
            "{} lacks a column of [{}]",
            crate::basename(&p),
            list.join(", ")
        ));
    }
    let rows = checked.collect(rows, |row| {
        if row.extra().is_some() || NEED.iter().any(|name| cell(&row, name).is_none()) {
            return Err("an AnnotSV record has missing or extra fields");
        }
        let integer = |k| cell(&row, k).and_then(|n| n.parse::<i128>().ok());
        match (
            cell(&row, "SV_chrom"),
            integer("SV_start"),
            integer("SV_end"),
        ) {
            (Some(chrom), Some(start), Some(end))
                if !matches!(chrom, "" | ".") && start >= 0 && end >= start =>
            {
                Ok(row)
            }
            _ => Err("an AnnotSV record has an invalid coordinate"),
        }
    });
    let support = consensus_support(&rows, consensus.as_deref());
    let py = |v: Option<&str>| v.unwrap_or("None").to_owned();
    let out = rows
        .iter()
        .zip(support)
        .map(|(r, support)| {
            // A sample name after FORMAT can also name an evidence column.
            let evidence = |name| {
                r.iter()
                    .take_while(|(key, _)| *key != "FORMAT")
                    .find_map(|(key, value)| (key == name).then_some(value))
            };
            let fmt = sample_format(r);
            let some = |k: &str| {
                fmt.get(k)
                    .filter(|v| !v.is_empty())
                    .map(|v| (*v).to_owned())
            };
            SvRow {
                sv: format!(
                    "{}:{}-{}",
                    py(cell(r, "SV_chrom")),
                    py(cell(r, "SV_start")),
                    py(cell(r, "SV_end"))
                ),
                sv_type: cell(r, "SV_type").map(str::to_owned),
                gt: some("GT"),
                ps: some("PS"),
                acmg_class: cell(r, "ACMG_class").map(str::to_owned),
                genes: text::cell_or(r, "Gene_name")
                    .split(';')
                    .filter(|g| !g.is_empty())
                    .map(str::to_owned)
                    .collect(),
                filter_passed: evidence(SOURCE_FILTER)
                    .zip(evidence(DISRUPTED_GENES))
                    .map(|(filter, _)| matches!(filter, None | Some("" | "." | "PASS"))),
                disrupted_genes: evidence(DISRUPTED_GENES)
                    .flatten()
                    .unwrap_or_default()
                    .split(';')
                    .filter(|gene| !gene.is_empty())
                    .map(str::to_owned)
                    .collect(),
                caller: cell(r, "Caller").map(str::to_owned),
                support,
                common: evidence(CLINICAL_COMMON_EXACT).flatten() == Some("yes"),
                clinical_common: evidence(CLINICAL_COMMON).flatten().map(str::to_owned),
                independent_depth: IndependentDepth::from_cells(|key| {
                    evidence(key).flatten().map(str::to_owned)
                }),
            }
        })
        .filter(|x| matches!(x.class(), "4" | "5"))
        .collect();
    Ok(Some(out))
}

/// The first sample's FORMAT values of an AnnotSV row: the column after
/// FORMAT in the header, none when that is `Annotation_mode` or absent.
fn sample_format(r: &DictRow) -> HashMap<&str, &str> {
    let keys: Vec<&str> = r.iter().map(|(k, _)| k).collect();
    let Some(i) = keys.iter().position(|k| *k == "FORMAT") else {
        return HashMap::new();
    };
    match keys.get(i + 1) {
        Some(&k) if k != "Annotation_mode" => {
            text::format_map(text::cell_or(r, "FORMAT"), text::cell_or(r, k))
        }
        _ => HashMap::new(),
    }
}

/// The support of each row from the SURVIVOR event containing its source
/// call. A row in no event has support 1. Support is unknown (`None`) when
/// the membership is not known and without a readable consensus file.
fn consensus_support(rows: &[DictRow], path: Option<&str>) -> Vec<Option<i128>> {
    let none = || vec![None; rows.len()];
    let Some(path) = path.filter(|p| crate::is_file(p)) else {
        return none();
    };
    let mut consensus = ConsensusSupport::default();
    if text::each_line(path, |line| consensus.add_line(line)).is_err() {
        return none();
    }
    rows.iter()
        .map(|row| {
            let get = |key| cell(row, key).unwrap_or_default();
            match consensus.membership(get("SV_chrom"), get("SV_type"), get("Caller"), get("ID")) {
                Membership::Member(callers) => Some(callers.len() as i128),
                Membership::NotMember => Some(1),
                Membership::Unknown => None,
            }
        })
        .collect()
}

/// What step 35 wrote that the rule reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Step35 {
    /// The interval table's deletions and duplications; `None` without it.
    pub intervals: Option<Vec<IndexMap<String, String>>>,
    /// The HBA table (metric to value); `None` without it.
    pub hba: Option<IndexMap<String, String>>,
    /// Parascopy's resolved SMN1 copy number at exon 7.
    pub smn1: Option<i128>,
}

/// SMN1 exon 7, c.840, GRCh38 1-based.
pub const SMN1_EXON7: (&str, i128) = ("chr5", 70951946);
/// The tables in paralogs/ that are not Parascopy catalog tables.
const NOT_CATALOG_TABLES: [&str; 2] = ["hba", "paraphase"];
const PARASCOPY_COLUMNS: [&str; 9] = [
    "chrom",
    "start",
    "end",
    "agCN",
    "agCN_filter",
    "agCN_qual",
    "psCN",
    "psCN_qual",
    "psCN_filter",
];
const INTERVAL_COLUMNS: [&str; 9] = [
    "locus", "name", "chrom", "start", "end", "status", "copies", "expected", "change",
];
const DOSAGE_COLUMNS: [&str; 6] = ["locus", "status", "copies", "estimate", "reason", "reading"];

/// Step 35's HBA or CYP21A2 table as metric to value; a table without a
/// status row reads as not assessed.
fn read_hba(path: &str, checked: &mut EvidenceRows) -> Result<IndexMap<String, String>, String> {
    let mut out = IndexMap::new();
    checked.lines(path, |line| {
        if line.is_empty() || line.starts_with('#') {
            return Ok(());
        }
        let (key, value) = line
            .split_once('\t')
            .filter(|(key, _)| !key.is_empty())
            .ok_or("a copy-number metric lacks a key or value field")?;
        if key != "metric" {
            out.insert(key.to_owned(), value.to_owned());
        }
        Ok(())
    })?;
    if !matches!(
        out.get("status").map(String::as_str),
        Some("called" | "not assessed")
    ) {
        out = IndexMap::from([
            ("status".to_owned(), "not assessed".to_owned()),
            (
                "message".to_owned(),
                format!("not assessed: {} has no status row", crate::basename(path)),
            ),
        ]);
    }
    Ok(out)
}

/// The psCN of SMN1 at exon 7 when Parascopy resolved it (filter PASS,
/// quality 20 or more, a whole number), as `parascopy_cn_at` reads it.
fn smn1_cn<'a>(rows: impl IntoIterator<Item = &'a DictRow>) -> Option<i128> {
    let (chrom, pos) = SMN1_EXON7;
    for r in rows {
        let (Some(c), Some(Ok(s)), Some(Ok(e))) = (
            cell(r, "chrom"),
            cell(r, "start").map(crate::int),
            cell(r, "end").map(crate::int),
        ) else {
            continue;
        };
        let mut regions = vec![(c.to_owned(), s + 1, e)];
        for h in text::cell(r, "homologous_regions")
            .filter(|v| !v.is_empty())
            .unwrap_or("*")
            .split(',')
        {
            let h = pycompat::text::strip(h, None);
            if let Some((hc, rest)) = h.split_once(':') {
                let a: String = rest.chars().take_while(char::is_ascii_digit).collect();
                let rest = &rest[a.len()..];
                if let Some(rest) = rest.strip_prefix('-') {
                    let b: String = rest.chars().take_while(char::is_ascii_digit).collect();
                    if !hc.is_empty() && !a.is_empty() && !b.is_empty() {
                        regions.push((hc.to_owned(), crate::int(&a).ok()?, crate::int(&b).ok()?));
                    }
                }
            }
        }
        let Some(idx) = regions
            .iter()
            .position(|(c, b, e)| c == chrom && *b <= pos && pos <= *e)
        else {
            continue;
        };
        let cns: Vec<&str> = text::cell_or(r, "psCN").split(',').collect();
        let quals: Vec<&str> = text::cell_or(r, "psCN_qual").split(',').collect();
        let cn = cns.get(idx).copied().unwrap_or("?");
        let q = quals
            .get(idx)
            .and_then(|q| pycompat::num::parse_float(q).ok());
        let filt = cell(r, "psCN_filter")
            .filter(|v| !v.is_empty())
            .unwrap_or(".");
        let ok = filt == "PASS" && q.is_some_and(|q| q >= 20.0) && isdigit(cn);
        return if ok { crate::int(cn).ok() } else { None };
    }
    None
}

/// What the rule takes from step 35's tables, in the order the Parascopy
/// section reads them, so the same fault stops it. `Ok(None)`: step 35
/// wrote no table.
const HBA_TARGETS: [(i128, i128); 2] = [(172_876, 173_710), (176_680, 177_522)];

fn target_scope(region: &str) -> Option<Scope> {
    let (chrom, span) = region.split_once(':')?;
    let (a, b) = span.split_once('-')?;
    let (a, b) = (a.parse().ok()?, b.parse().ok()?);
    (!matches!(chrom, "." | "") && a >= 0 && a <= b).then(|| Scope::Region(chrom.into(), a, b))
}

fn copy_number_catalog(tables: &str, assets: &str, evidence: &mut Evidence) -> Option<Catalog> {
    let path = crate::join(tables, "cn_loci.tsv");
    let fallback = crate::join(assets, "cn_loci.tsv");
    let path = if crate::is_file(&path) {
        &path
    } else {
        &fallback
    };
    // Catalog::load checks the complete file and rejects malformed or duplicate rows.
    evidence.read_file(
        Scope::All,
        "Step 35 copy-number targets",
        "cn_loci.tsv",
        |_| {
            Catalog::load(path)
                .map_err(|_| "the copy-number catalog is missing, unreadable or invalid".into())
        },
    )
}

fn read_paralog_loci(assets: &str, evidence: &mut Evidence) -> Option<Vec<DictRow>> {
    evidence.read_file(
        Scope::All,
        "Step 35 copy-number targets",
        "paralog_loci.tsv",
        |checked| {
            let rows = super::assets::asset_rows(assets, "paralog_loci.tsv")?;
            if rows.is_empty() {
                return Err("the target catalog has no rows".into());
            }
            Ok(checked.collect(rows, |row| {
                if cell(&row, "table").is_none_or(str::is_empty)
                    || cell(&row, "region").and_then(target_scope).is_none()
                {
                    return Err("a catalog target lacks an output name or interval");
                }
                Ok(row)
            }))
        },
    )
}

fn target_scopes(locus: &Locus) -> impl Iterator<Item = Scope> + '_ {
    locus.targets.iter().map(|segment| {
        Scope::Region(
            locus.chrom.clone(),
            segment.start.into(),
            segment.end.into(),
        )
    })
}

fn check_expected_targets<'a>(
    file: &str,
    path: Option<&str>,
    expected: impl Iterator<Item = &'a Locus>,
    evidence: &mut Evidence,
) {
    let data = path.and_then(|path| {
        evidence.read_file(Scope::All, "Step 35 copy number", file, |checked| {
            checked.table(path, &["locus"], Ok)
        })
    });
    let present: std::collections::BTreeSet<_> = data
        .as_deref()
        .unwrap_or_default()
        .iter()
        .filter_map(|row| cell(row, "locus"))
        .collect();
    for locus in expected {
        if !present.contains(locus.id.as_str()) {
            for scope in target_scopes(locus) {
                evidence.gap(
                    scope,
                    &format!("{} copy number", locus.id),
                    file,
                    "the expected target has no result",
                );
            }
        }
    }
}

pub(super) fn check_step35_files(
    output: impl Fn(&[String]) -> Option<String>,
    sample: &str,
    assets: &str,
    tables: &str,
    evidence: &mut Evidence,
) {
    let missing = |evidence: &mut Evidence, scope, file: String| {
        if output(std::slice::from_ref(&file)).is_none() {
            evidence.gap(
                scope,
                "Step 35 copy number",
                &file,
                "expected output is missing",
            );
        }
    };
    let hba = format!("paralogs/{sample}_hba_copy_number.tsv");
    for (a, b) in HBA_TARGETS {
        missing(evidence, Scope::Region("chr16".into(), a, b), hba.clone());
    }
    let cn_vcf = |suffix| format!("paralogs/{sample}_{suffix}");
    if let Some(catalog) = copy_number_catalog(tables, assets, evidence) {
        let intervals = cn_vcf("cn_intervals.tsv");
        check_expected_targets(
            &intervals,
            output(std::slice::from_ref(&intervals)).as_deref(),
            catalog
                .loci
                .values()
                .filter(|locus| locus.is_interval_row()),
            evidence,
        );
        let dosage = cn_vcf("cn_dosage.tsv");
        let names = ["HP", "LCE3BC", "CCL3L1"];
        if names.iter().any(|name| !catalog.loci.contains_key(*name)) {
            evidence.gap(
                Scope::All,
                "Step 35 dosage targets",
                "cn_loci.tsv",
                "an expected target is missing",
            );
        }
        check_expected_targets(
            &dosage,
            output(std::slice::from_ref(&dosage)).as_deref(),
            names.iter().filter_map(|name| catalog.loci.get(*name)),
            evidence,
        );
        let psv = cn_vcf("cyp21a2_psv.tsv");
        if output(std::slice::from_ref(&psv)).is_none() {
            if let Some(locus) = catalog.loci.get("CYP21A2") {
                for scope in target_scopes(locus) {
                    evidence.gap(
                        scope,
                        "CYP21A2 copy number",
                        &psv,
                        "expected output is missing",
                    );
                }
            } else {
                evidence.gap(
                    Scope::All,
                    "CYP21A2 copy number",
                    "cn_loci.tsv",
                    "the target is missing",
                );
            }
        }
    }
    if let Some(loci) = read_paralog_loci(assets, evidence) {
        for row in &loci {
            if let Some(table) = cell(row, "table") {
                let scope = cell(row, "region")
                    .and_then(target_scope)
                    .unwrap_or(Scope::All);
                missing(
                    evidence,
                    scope,
                    format!("paralogs/{sample}_{table}_copy_number.tsv"),
                );
            }
        }
    }
}

pub(super) fn read_step35(
    dir: &str,
    s: &str,
    assets: &str,
    catalog: &str,
    index: &super::scan::FolderIndex,
    evidence: &mut Evidence,
) -> Result<Option<Step35>, String> {
    let paralogs = crate::join(dir, "paralogs");
    let mut tables: Vec<(String, String)> = Vec::new();
    if index.allows(&paralogs)
        && let Ok(entries) = std::fs::read_dir(&paralogs)
    {
        for e in entries.flatten() {
            let Ok(name) = e.file_name().into_string() else {
                continue;
            };
            let Some(t) = name
                .strip_prefix(&format!("{s}_"))
                .and_then(|n| n.strip_suffix("_copy_number.tsv"))
            else {
                continue;
            };
            let p = crate::join(&paralogs, &name);
            if !NOT_CATALOG_TABLES.contains(&t) && index.is_file(&p) {
                tables.push((t.to_owned(), p));
            }
        }
    }
    tables.sort_by(|a, b| pycompat::mtime::py_cmp(&a.1, &b.1));
    let side = |n: &str| crate::join(&paralogs, &format!("{s}_{n}"));
    let (hp, ip, cp, dp) = (
        side("hba_copy_number.tsv"),
        side("cn_intervals.tsv"),
        side("cyp21a2_psv.tsv"),
        side("cn_dosage.tsv"),
    );
    let any = !tables.is_empty() || [&hp, &ip, &cp, &dp].iter().any(|p| index.is_file(p));
    if !any {
        return Ok(None);
    }
    let mut smn1 = None;
    let catalog_rows = if tables.is_empty() {
        Vec::new()
    } else {
        read_paralog_loci(assets, evidence).unwrap_or_default()
    };
    let hba = if index.is_file(&hp) {
        let table = evidence
            .read_file(
                Scope::All,
                "HBA copy number",
                crate::basename(&hp),
                |checked| read_hba(&hp, checked),
            )
            .unwrap_or_default();
        if table.get("status").is_none_or(|s| s != "called")
            || table
                .get("alpha_globin_genes")
                .is_none_or(|n| n.parse::<usize>().is_err())
        {
            for (a, b) in HBA_TARGETS {
                evidence.gap(
                    Scope::Region("chr16".into(), a, b),
                    "HBA copy number",
                    crate::basename(&hp),
                    "the target was not assessed",
                );
            }
        }
        Some(table)
    } else {
        None
    };
    let mut intervals = if index.is_file(&ip) {
        evidence
            .read_file(
                Scope::All,
                "Step 35 interval copy number",
                crate::basename(&ip),
                |checked| checked.table(&ip, &INTERVAL_COLUMNS, scoped_interval),
            )
            .map(|rows| {
                rows.into_iter()
                    .map(|(row, scope)| {
                        if cell(&row, "status") != Some("called")
                            || cell(&row, "copies").is_none_or(|cn| cn.parse::<usize>().is_err())
                        {
                            evidence.gap(
                                scope,
                                "Step 35 interval copy number",
                                crate::basename(&ip),
                                "the target was not assessed",
                            );
                        }
                        [
                            "locus", "name", "chrom", "start", "end", "copies", "expected",
                            "change",
                        ]
                        .into_iter()
                        .map(|k| (k.into(), text::cell_or(&row, k).into()))
                        .collect()
                    })
                    .collect()
            })
    } else {
        None
    };
    for (table, path) in &tables {
        let required = if table == "smn" {
            &PARASCOPY_COLUMNS[..]
        } else {
            &["chrom", "start", "end"]
        };
        let Some(data) = evidence.read_file(
            Scope::All,
            "Parascopy copy number",
            crate::basename(path),
            |checked| checked.table(path, required, scoped_interval),
        ) else {
            continue;
        };
        if data.is_empty() {
            let scope = catalog_rows
                .iter()
                .find(|row| cell(row, "table") == Some(table.as_str()))
                .and_then(|row| cell(row, "region"))
                .and_then(target_scope)
                .unwrap_or(Scope::All);
            evidence.gap(
                scope,
                "Parascopy copy number",
                crate::basename(path),
                "the target was not assessed",
            );
        }
        if table == "smn" {
            smn1 = smn1_cn(data.iter().map(|(row, _)| row));
            if smn1.is_none() {
                let (chrom, pos) = SMN1_EXON7;
                evidence.gap(
                    Scope::Region(chrom.into(), pos, pos),
                    "SMN1 copy number",
                    crate::basename(path),
                    "the target was not assessed",
                );
            }
        }
        for (row, scope) in data {
            if !matches!((cell(&row, "agCN_filter"), cell(&row, "agCN")),
                (Some("PASS"), Some(copies)) if copies.parse::<usize>().is_ok())
            {
                evidence.gap(
                    scope,
                    "Parascopy copy number",
                    crate::basename(path),
                    "the target was not assessed",
                );
            }
            let range = ["chrom", "start", "end"]
                .into_iter()
                .map(|key| (key.into(), text::cell_or(&row, key).into()));
            let record = std::iter::once(("locus".into(), table.clone()))
                .chain(range)
                .collect();
            intervals.get_or_insert_with(Vec::new).push(record);
        }
    }
    let mut measured = Vec::new();
    if index.is_file(&cp) {
        let table = evidence
            .read_file(
                Scope::All,
                "CYP21A2 copy number",
                crate::basename(&cp),
                |checked| read_hba(&cp, checked),
            )
            .unwrap_or_default();
        measured.push((
            "CYP21A2".to_owned(),
            &cp,
            table.get("status").is_some_and(|s| s == "called"),
        ));
    }
    if index.is_file(&dp)
        && let Some(data) = evidence.read_file(
            Scope::All,
            "Step 35 dosage",
            crate::basename(&dp),
            |checked| {
                checked.table(&dp, &DOSAGE_COLUMNS, |row| {
                    let locus = text::cell_or(&row, "locus");
                    if locus.is_empty() || locus == "." {
                        return Err("a dosage row has no locus".into());
                    }
                    let assessed = cell(&row, "status") == Some("called")
                        && cell(&row, "copies").is_some_and(|cn| cn.parse::<usize>().is_ok());
                    Ok((locus.to_owned(), &dp, assessed))
                })
            },
        )
    {
        measured.extend(data);
    }
    if !measured.is_empty()
        && let Some(catalog) = copy_number_catalog(catalog, assets, evidence)
    {
        for (locus, file, assessed) in measured {
            let target = catalog
                .loci
                .get(&locus)
                .ok_or("measured locus is missing from cn_loci.tsv")?;
            if !assessed {
                for scope in target_scopes(target) {
                    evidence.gap(
                        scope,
                        &format!("{locus} copy number"),
                        crate::basename(file),
                        "the target was not assessed",
                    );
                }
            }
            for segment in &target.targets {
                intervals.get_or_insert_with(Vec::new).push(IndexMap::from([
                    ("locus".into(), locus.clone()),
                    ("chrom".into(), target.chrom.clone()),
                    ("start".into(), segment.start.to_string()),
                    ("end".into(), segment.end.to_string()),
                ]));
            }
        }
    }
    Ok(Some(Step35 {
        intervals,
        hba,
        smn1,
    }))
}

/// The deletion inputs of the sample, read once for every rule that needs
/// them.
#[derive(Debug, Clone)]
pub struct DeletionInputs {
    pub annotsv: Result<Option<Vec<SvRow>>, String>,
    pub step35: Result<Option<Step35>, String>,
}

/// Keep every event, including normal dosage, gains and unclassified SVs.
/// The assessment checks overlap against the full reference allele.
pub(super) fn locus_records(inp: &DeletionInputs) -> (Vec<Deletion>, Vec<String>, Vec<String>) {
    let (mut out, mut read, mut unread) = (Vec::new(), Vec::new(), Vec::new());
    match &inp.annotsv {
        Err(e) => unread.push(format!("AnnotSV (step 05): {e}")),
        Ok(None) => unread.push("AnnotSV (step 05): no table".into()),
        Ok(Some(rows)) => {
            read.push("AnnotSV class 4 and 5 deletions (step 05)".into());
            if rows.iter().any(SvRow::depth_unresolved) {
                unread.push("AnnotSV has calls with unresolved independent depth".into());
            }
            for x in rows.iter().filter(|x| !x.depth_unresolved()) {
                let Some((chrom, span)) = x.sv.rsplit_once(':') else {
                    continue;
                };
                let Some((a, b)) = span.split_once('-') else {
                    continue;
                };
                let (Ok(start), Ok(end)) = (a.parse(), b.parse()) else {
                    continue;
                };
                let kind = x.sv_type.as_deref().unwrap_or("SV");
                out.push(Deletion {
                    loss: kind == "DEL",
                    chrom: chrom.into(),
                    start,
                    end,
                    remaining: None,
                    gt: x.gt.clone(),
                });
            }
        }
    }
    let st = match &inp.step35 {
        Ok(Some(st)) => st,
        Ok(None) => {
            unread.push("step 35's copy-number tables: none".into());
            return (out, read, unread);
        }
        Err(e) => {
            unread.push(format!("step 35's copy-number tables: {e}"));
            return (out, read, unread);
        }
    };
    if let Some(rows) = &st.intervals {
        read.push("step 35's interval table (read depth)".into());
        for r in rows {
            let f = |k: &str| r.get(k).map_or("", String::as_str);
            let (Ok(start), Ok(end)) = (f("start").parse(), f("end").parse()) else {
                continue;
            };
            out.push(Deletion {
                loss: f("change") == "deletion",
                chrom: f("chrom").into(),
                start,
                end,
                remaining: f("copies").parse().ok(),
                gt: None,
            });
        }
    } else {
        unread.push("step 35's interval table: none".into());
    }
    if st
        .hba
        .as_ref()
        .is_some_and(|m| m.get("status").is_some_and(|s| s == "called"))
    {
        read.push("step 35's HBA1/HBA2 count".into());
        // The count is across two paralogs. Both target regions veto
        // definitive wording without assigning the aggregate count to one.
        for (start, end) in HBA_TARGETS {
            out.push(Deletion {
                loss: false,
                chrom: "chr16".into(),
                start,
                end,
                remaining: None,
                gt: None,
            });
        }
    } else {
        unread.push("step 35's HBA1/HBA2 count: not called".into());
    }
    if let Some(cn) = st.smn1 {
        read.push("Parascopy's SMN1 count (step 35)".into());
        let (chrom, start) = SMN1_EXON7;
        out.push(Deletion {
            loss: cn < 2,
            chrom: chrom.into(),
            start,
            end: start,
            remaining: usize::try_from(cn).ok(),
            gt: None,
        });
    } else {
        unread.push("Parascopy's SMN1 count: not resolved".into());
    }
    (out, read, unread)
}

pub(super) fn read_sv_overlaps(
    path: &str,
    sample_vcf: bool,
    checked: &mut EvidenceRows,
) -> Result<Vec<Deletion>, String> {
    let mut records = Vec::new();
    let mut header = false;
    checked.lines(path, |line| {
        if line.starts_with('#') || line.is_empty() {
            header |= line.starts_with("#CHROM\tPOS\t");
            return Ok(());
        }
        let (fields, rest) = text::vcf_record(line)?;
        let [chrom, pos, _, rf, alts, _, _, info] = fields;
        let start = pos.parse::<i128>().map_err(|_| "invalid VCF position")?;
        if matches!(chrom, "" | ".")
            || chrom.chars().any(char::is_whitespace)
            || start < 1
            || rf.is_empty()
            || alts.is_empty()
        {
            return Err("invalid VCF coordinate".into());
        }
        let mut samples = rest.split('\t');
        let format = samples.next().unwrap_or_default();
        let sample = samples.next().unwrap_or_default();
        let format_has_cn = format.split(':').any(|key| key == "CN");
        let structural = info.split(';').any(|item| {
            item.split_once('=')
                .is_some_and(|(key, _)| matches!(key, "CN" | "SVTYPE" | "END" | "SVLEN"))
        }) || format_has_cn
            || alts.split(',').any(|alt| {
                alt.contains(['<', '[', ']'])
                    || (alt != "." && (alt.starts_with('.') || alt.ends_with('.')))
            });
        if sample_vcf && !structural {
            return Ok(());
        }
        let info = text::info_map(info);
        let has_cn = info.contains_key("CN") || format_has_cn;
        let has_span = info.contains_key("END") || info.contains_key("SVLEN");
        for (i, alt) in alts.split(',').enumerate() {
            let symbolic = alt.strip_prefix('<').and_then(|s| s.strip_suffix('>'));
            if sample_vcf && matches!(alt, "." | "*" | "<*>" | "<NON_REF>") {
                continue;
            }
            let single_breakend = alt.starts_with('.') || alt.ends_with('.');
            let kind = info.get("SVTYPE").copied().or(symbolic);
            let breakend = alt.contains(['[', ']']);
            if sample_vcf && kind.is_none() && !breakend && !single_breakend && !has_cn && !has_span
            {
                continue;
            }
            let number = |key| -> Result<Option<i128>, String> {
                let Some(value) = info.get(key) else {
                    return Ok(None);
                };
                let value = if value.contains(',') {
                    value
                        .split(',')
                        .nth(i)
                        .ok_or_else(|| format!("missing allele {key} value"))?
                } else {
                    value
                };
                if value == "." {
                    return Ok(None);
                }
                value
                    .parse()
                    .map(Some)
                    .map_err(|_| format!("invalid {key} value"))
            };
            let length = number("SVLEN")?.and_then(i128::checked_abs);
            let end = number("END")?.or_else(|| {
                (!matches!(kind, Some("INS" | "BND")))
                    .then_some(length)
                    .flatten()
                    .and_then(|len| start.checked_add(len))
            });
            let spans = kind.is_some_and(|kind| {
                kind.starts_with("CN")
                    || matches!(kind.split(':').next(), Some("DEL" | "DUP" | "INV"))
            });
            if end.is_some_and(|end| end < start)
                || (end.is_none() && rf.len() == 1 && (spans || has_span))
            {
                return Err("invalid structural variant span".into());
            }
            let end = end.unwrap_or(start.saturating_add(rf.len().saturating_sub(1) as i128));
            let info_cn = number("CN")?.and_then(|n| usize::try_from(n).ok());
            let alt_cn = symbolic.and_then(|alt| alt.strip_prefix("CN")?.parse().ok());
            let sample_cn = format
                .split(':')
                .zip(sample.split(':'))
                .find(|(key, _)| *key == "CN")
                .and_then(|(_, value)| value.parse::<usize>().ok());
            let record = Deletion {
                loss: kind.is_some_and(|k| k.split(':').next() == Some("DEL")),
                chrom: chrom.into(),
                start,
                end,
                remaining: None,
                gt: None,
            };
            if info_cn.is_none() && alt_cn.is_none() && sample_cn.is_none() {
                records.push(record);
            } else {
                // Keep disagreeing dosage readings so the assessment can mark the conflict.
                for copies in [info_cn, alt_cn, sample_cn].into_iter().flatten() {
                    records.push(Deletion {
                        remaining: Some(copies),
                        ..record.clone()
                    });
                }
            }
            if breakend || single_breakend || kind == Some("BND") {
                let (contig, pos) = breakend_mate(alt)
                    .ok_or("a structural breakend has an invalid or unlocated mate")?;
                records.push(Deletion {
                    loss: false,
                    chrom: contig.into(),
                    start: pos,
                    end: pos,
                    remaining: None,
                    gt: None,
                });
            }
        }
        Ok(())
    })?;
    if !header {
        return Err("invalid structural variant VCF header".into());
    }
    Ok(records)
}

fn breakend_mate(alt: &str) -> Option<(&str, i128)> {
    let first = alt.find(['[', ']'])?;
    let bracket = alt.as_bytes()[first] as char;
    let mut parts = alt.split(bracket);
    let left = parts.next()?;
    let mate = parts.next()?;
    let right = parts.next()?;
    if parts.next().is_some() || left.is_empty() == right.is_empty() {
        return None;
    }
    let (contig, pos) = mate.rsplit_once(':')?;
    let pos = pos.parse::<i128>().ok()?;
    (!matches!(contig, "" | ".")
        && !contig.contains(['[', ']'])
        && !contig.chars().any(char::is_whitespace)
        && pos > 0)
        .then_some((contig, pos))
}

pub(super) fn read_cnv_overlaps(
    path: &str,
    checked: &mut EvidenceRows,
) -> Result<Vec<Deletion>, String> {
    let mut records = Vec::new();
    checked.lines(path, |line| {
        if line.starts_with('#') || line.trim().is_empty() {
            return Ok(());
        }
        let mut fields = line.split_whitespace();
        if let (Some(kind @ ("deletion" | "duplication")), Some(region)) =
            (fields.next(), fields.next())
            && let Some((chrom, span)) = region.rsplit_once(':')
            && let Some((a, b)) = span.split_once('-')
            && let (Ok(start), Ok(end)) = (a.parse(), b.parse())
            && !matches!(chrom, "" | ".")
            && start > 0
            && end >= start
        {
            records.push(Deletion {
                loss: kind == "deletion",
                chrom: chrom.into(),
                start,
                end,
                remaining: None,
                gt: None,
            });
            return Ok(());
        }
        Err("invalid CNVpytor call".into())
    })?;
    Ok(records)
}

fn scoped_interval(row: DictRow) -> Result<(DictRow, Scope), String> {
    let (chrom, start, end) = read_interval(&row)?;
    let scope = Scope::Region(chrom.into(), start, end);
    Ok((row, scope))
}

fn read_interval(row: &pycompat::csv::DictRow) -> Result<(&str, i128, i128), String> {
    let coord = |k| cell(row, k).and_then(|s| s.parse::<i128>().ok());
    match (cell(row, "chrom"), coord("start"), coord("end")) {
        (Some(chrom), Some(start), Some(end))
            if !matches!(chrom, "." | "") && start >= 0 && end >= start =>
        {
            Ok((chrom, start, end))
        }
        _ => Err("invalid copy-number interval".into()),
    }
}

pub(super) fn read_mosaic_status(path: &str, checked: &mut EvidenceRows) -> Result<(), String> {
    let rows = checked.table(path, &["metric", "value"], Ok)?;
    if !rows
        .iter()
        .any(|row| cell(row, "metric") == Some("status") && cell(row, "value") == Some("assessed"))
    {
        return Err("missing mosaic copy-number evidence".into());
    }
    Ok(())
}

pub(super) fn read_mosaic_overlaps(
    path: &str,
    checked: &mut EvidenceRows,
) -> Result<Vec<Deletion>, String> {
    checked.table(path, &["chrom", "start", "end"], |row| {
        let (chrom, start, end) = read_interval(&row)?;
        Ok(Deletion {
            loss: false,
            chrom: chrom.into(),
            start,
            end,
            remaining: None,
            gt: None,
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn annotsv(name: &str, body: &str) -> Vec<SvRow> {
        let d = std::env::temp_dir().join(format!("og-two-hits-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("checked.tsv").to_string_lossy().into_owned();
        std::fs::write(&p, body).unwrap();
        let rows = read_annotsv(Some((p, "checked.tsv".into())), None)
            .unwrap()
            .unwrap();
        std::fs::remove_dir_all(d).unwrap();
        rows
    }

    #[test]
    fn source_filters_agree_with_the_sv_postfilter() {
        let mut text = String::from(
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\tGene_name\tSource_filter\tDisrupted_genes\tFORMAT\tS1\n",
        );
        for (i, filter) in ["", ".", "PASS", "LowQual"].into_iter().enumerate() {
            text.push_str(&format!(
                "{i}\t1\t100\t200\tDEL\t4\tmanta\tno\t\tno\tTEST\t{filter}\tTEST\tGT\t0/1\n"
            ));
        }
        let rows = annotsv("source-filter", &text);
        assert_eq!(
            rows.iter().map(|row| row.filter_passed).collect::<Vec<_>>(),
            [Some(true), Some(true), Some(true), Some(false)]
        );
    }

    #[test]
    fn only_exact_benign_bed_evidence_sets_aside_a_secondary_finding() {
        let head = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\tBenign_match\tClinical_common\tClinical_common_exact\tFORMAT\tS1\n";
        let rows = annotsv(
            "benign-match",
            &[
                head,
                "SAME\t1\t100\t200\tDEL\t4\tmanta\tno\t0.05\tyes\tsame\tyes\tyes\tGT\t0/1\n",
                "SHIFTED\t1\t110\t210\tDEL\t4\tmanta\tno\t0.05\tyes\tsame\tyes\tno\tGT\t0/1\n",
                "NESTED\t1\t120\t180\tDEL\t4\tmanta\tno\t0.05\tyes\tcontained\tno\tno\tGT\t0/1\n",
                "NODATA\t1\t120\t180\tDEL\t4\tmanta\tno\t\tno\tnone\tunknown\tunknown\tGT\t0/1\n",
            ]
            .concat(),
        );
        let common: Vec<bool> = rows.iter().map(|r| r.common).collect();
        assert_eq!(common, [true, false, false, false]);
        // A table written before exact matches were recorded cannot confirm
        // that the call has the same boundaries as the common record.
        let rows = annotsv(
            "no-benign-match",
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n\
             OLD\t1\t120\t180\tDEL\t4\tmanta\tno\t0.05\tyes\n",
        );
        assert!(!rows[0].common);
        // Both records still count as local SV evidence when checking whether
        // a small variant's dosage can be determined.
        let rows = annotsv(
            "benign-match-hits",
            &[
                head,
                "SAME\t1\t100\t200\tDEL\t4\tmanta\tno\t0.05\tyes\tsame\tyes\tyes\tGT\t0/1\n",
                "NESTED\t1\t120\t180\tDEL\t4\tmanta\tno\t0.05\tyes\tcontained\tno\tno\tGT\t0/1\n",
            ]
            .concat(),
        );
        let inp = DeletionInputs {
            annotsv: Ok(Some(rows)),
            step35: Ok(None),
        };
        let (found, _, _) = locus_records(&inp);
        assert_eq!(
            found.len(),
            2,
            "both population-common and rare calls veto a witness"
        );
        assert!(found.iter().all(|r| r.loss));
    }
}
