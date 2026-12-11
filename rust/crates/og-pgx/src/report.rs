//! PharmCAT's `report.json`, read into typed gene calls.
//!
//! PharmCAT 3.x writes `genes` as a flat `{gene: GeneReport}` map; 2.x
//! nested it by guidance source (`{source: {gene: GeneReport}}`); older
//! versions used a list, and some a `geneResults` list. All four are read.
//! A field of an unexpected JSON type reads as missing, where the Python
//! stopped with a traceback.

use crate::status::{Status, is_non_normal, is_normal};
use pycompat::json::Value;
use pycompat::text::{lower, strip};
use pycompat::value::{py_str, truthy};
use std::collections::HashMap;
use std::ops::RangeInclusive;

/// The allele names that mean "no call".
const NO_CALL_NAMES: [&str; 5] = ["", "unknown", "none", "?", "n/a"];

/// The genes step 36 (`og pgx outside-calls`) can pass to PharmCAT. Any
/// other outside call, such as MT-RNR1 from step 20's chrM calls, never
/// appears in its table, so the table cannot confirm or refute it.
pub const STEP36_GENES: [&str; 3] = ["CYP2D6", "HLA-A", "HLA-B"];

/// `str(v)` for a value Python formats into text; a value whose `repr` this
/// port does not carry reads as its JSON-free best effort.
pub fn text(v: &Value) -> String {
    py_str(v).unwrap_or_default()
}

/// `d.get(key)` when `d` is an object.
pub fn field<'a>(d: &'a Value, key: &str) -> Option<&'a Value> {
    match d {
        Value::Object(o) => o.get(key),
        _ => None,
    }
}

/// `d.get(key)` when it is true, as Python's `d.get(key) or ...` reads it.
pub fn truthy_field<'a>(d: &'a Value, key: &str) -> Option<&'a Value> {
    field(d, key).filter(|v| truthy(v))
}

/// The elements of a list field; anything else has none.
pub fn list<'a>(d: &'a Value, key: &str) -> &'a [Value] {
    match field(d, key) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// One gene of the report: what PharmCAT called and how to read it.
///
/// `labels` are all the diplotypes PharmCAT lists for the gene. More than
/// one means the data cannot tell them apart (positions missing from the
/// VCF, for example); when their phenotypes differ the gene is ambiguous and
/// its first diplotype must not be read as the result.
#[derive(Debug, Clone, PartialEq)]
pub struct GeneCall {
    pub gene: String,
    /// PharmCAT's `callSource` is `OUTSIDE`: another tool gave the call.
    pub outside: bool,
    /// The first diplotype, with `(1 of N possible)` when there are more.
    pub diplotype: String,
    pub phenotype: String,
    pub called: bool,
    pub labels: Vec<String>,
    /// The distinct phenotypes of the possible diplotypes, in order.
    pub phenotypes: Vec<String>,
    /// Where the phenotype came from, when not the gene level.
    pub note: Option<&'static str>,
    /// PharmCAT's `activityScore` of each possible diplotype, when it is a
    /// finite number.
    pub scores: Vec<Option<f64>>,
    /// The positions of a called gene that PharmCAT never read and that
    /// define an allele (see [`unread_positions`]). An allele defined there
    /// could not be called, so the call may hide it.
    pub unread: Vec<String>,
}

/// How many unread positions the phenotype's mark names before `and N more`.
const UNREAD_SHOWN: usize = 3;

impl GeneCall {
    /// A call with one possible diplotype.
    pub fn single(gene: String, diplotype: String, phenotype: String, called: bool) -> Self {
        GeneCall {
            gene,
            outside: false,
            labels: vec![diplotype.clone()],
            phenotypes: vec![phenotype.clone()],
            diplotype,
            phenotype,
            called,
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
        }
    }

    /// The phenotype as the table and the text show it, with its note, and
    /// `[incomplete: positions not read: ...]` when it is [`incomplete`].
    ///
    /// [`incomplete`]: GeneCall::incomplete
    pub fn shown(&self) -> String {
        let mut s = match self.note {
            Some(note) => format!("{} [{note}]", self.phenotype),
            None => self.phenotype.clone(),
        };
        if self.incomplete() {
            let mut names = self.unread[..self.unread.len().min(UNREAD_SHOWN)].join(", ");
            if self.unread.len() > UNREAD_SHOWN {
                names.push_str(&format!(" and {} more", self.unread.len() - UNREAD_SHOWN));
            }
            s.push_str(&format!(" [incomplete: positions not read: {names}]"));
        }
        s
    }

    /// Called, with possible diplotypes of different phenotypes.
    pub fn ambiguous(&self) -> bool {
        self.called && self.phenotypes.len() > 1
    }

    /// Called with one result that rests on positions PharmCAT never read.
    /// It is [`Status::Incomplete`] unless its phenotype names a changed
    /// function, which stays non-normal with its drug list.
    pub fn incomplete(&self) -> bool {
        self.called && !self.ambiguous() && !self.unread.is_empty()
    }

    pub fn status(&self) -> Status {
        if !self.called {
            Status::NotCalled
        } else if self.ambiguous() {
            Status::Ambiguous
        } else if self.incomplete() && !is_non_normal(&self.phenotype) {
            Status::Incomplete
        } else if is_normal(&self.phenotype) {
            Status::Normal
        } else if is_non_normal(&self.phenotype) {
            Status::NonNormal
        } else {
            Status::Unclassified
        }
    }

    /// An outside call of a gene step 36 passes on.
    pub fn step36_outside(&self) -> bool {
        self.outside && self.called && STEP36_GENES.contains(&self.gene.as_str())
    }
}

/// `float(value)` of an activity score, when it is a finite number (a NaN
/// would fall into the ultrarapid band).
pub fn score(v: &Value) -> Option<f64> {
    let x = match v {
        Value::Bool(b) => f64::from(u8::from(*b)),
        // An activity score is a small number; Python's float() of a huge
        // int is inf or an error, neither of which converts.
        #[allow(clippy::cast_precision_loss)]
        Value::Int(i) => *i as f64,
        Value::Float(x) => *x,
        Value::Str(s) => pycompat::num::parse_float(s).ok()?,
        _ => return None,
    };
    x.is_finite().then_some(x)
}

/// (label, phenotype, called) of one diplotype object.
fn one_diplotype(dip: &Value) -> (String, String, bool) {
    // A present allele: its name, or "" (a missing or null name, or an
    // allele that is not an object).
    let names: Vec<String> = ["allele1", "allele2"]
        .iter()
        .filter_map(|a| truthy_field(dip, a))
        .map(|a| {
            field(a, "name")
                .filter(|n| truthy(n))
                .map(text)
                .unwrap_or_default()
        })
        .collect();
    let label = match truthy_field(dip, "label") {
        Some(l) => text(l),
        None => {
            let joined = names
                .iter()
                .map(|n| if n.is_empty() { "?" } else { n.as_str() })
                .collect::<Vec<_>>()
                .join("/");
            if joined.is_empty() {
                "?".to_owned()
            } else {
                joined
            }
        }
    };
    let called = if names.is_empty() {
        !lower(&label).starts_with("unknown")
    } else {
        names
            .iter()
            .any(|n| !NO_CALL_NAMES.contains(&lower(strip(n, None)).as_str()))
    };
    let phenos: Vec<String> = match field(dip, "phenotypes") {
        Some(Value::Array(a)) => a.iter().filter(|p| truthy(p)).map(text).collect(),
        // Python iterates a string by its characters.
        Some(Value::Str(s)) => s.chars().map(String::from).collect(),
        Some(Value::Object(o)) => o.keys().filter(|k| !k.is_empty()).cloned().collect(),
        _ => Vec::new(),
    };
    let mut phenotype = if !phenos.is_empty() {
        phenos.join("; ")
    } else if let Some(p) = truthy_field(dip, "phenotype") {
        text(p)
    } else if called {
        "no phenotype assigned".to_owned()
    } else {
        "No Result".to_owned()
    };
    if !called && matches!(lower(strip(&phenotype, None)).as_str(), "no result" | "n/a") {
        phenotype = "No Result".to_owned();
    }
    (label, phenotype, called)
}

/// The positions of a gene object's `variants` that PharmCAT never read and
/// that define an allele: no `call` (PharmCAT 3.4.0 writes `"call": null`; a
/// missing field and a blank string are read the same way) and a non-empty
/// `alleles`, the alleles PharmCAT's definitions place there. Each is named
/// by its rsID, else `chromosome:position`, else its position, once, in the
/// report's order.
pub fn unread_positions(g: &Value) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for v in list(g, "variants") {
        if !matches!(v, Value::Object(_)) {
            continue;
        }
        let call = truthy_field(v, "call").map(text).unwrap_or_default();
        let defines = list(v, "alleles").iter().any(truthy);
        if !strip(&call, None).is_empty() || !defines {
            continue;
        }
        let pos = truthy_field(v, "position").map(text);
        let name = match (
            truthy_field(v, "dbSnpId"),
            truthy_field(v, "chromosome"),
            pos,
        ) {
            (Some(id), _, _) => text(id),
            (None, Some(chr), Some(pos)) => format!("{}:{pos}", text(chr)),
            (None, _, Some(pos)) => pos,
            (None, _, None) => "a position with no name".to_owned(),
        };
        if !out.contains(&name) {
            out.push(name);
        }
    }
    out
}

pub(crate) const CYP2C19_REVIEW: &str =
    "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";

pub(crate) fn cyp2c19_review_call() -> GeneCall {
    GeneCall::single(
        "CYP2C19".to_owned(),
        "Indeterminate".to_owned(),
        CYP2C19_REVIEW.to_owned(),
        false,
    )
}

/// PharmCAT lists the bases read at a variant even if its allele matcher
/// could not name a diplotype. This is review evidence only. The JSON
/// carries no GQ and cannot independently establish the full haplotypes.
///
/// A complete diploid call counts its A copies, including zero. With one
/// base unread, either dosage in the resulting range is possible.
fn cyp2c19_core_dosage(gene: &Value) -> Option<RangeInclusive<usize>> {
    let mut core = list(gene, "variants")
        .iter()
        .filter(|v| variant_has_rsid(v, "rs4244285"));
    let v = core.next()?;
    if core.next().is_some() {
        return None;
    }
    let Some(Value::Str(call)) = field(v, "call") else {
        return None;
    };
    let (first, second) = call.split_once(['/', '|'])?;
    if second.contains(['/', '|']) {
        return None;
    }
    let bases = [first, second];
    let copies = bases.iter().filter(|b| **b == "A").count();
    let unread = bases
        .iter()
        .filter(|base| !matches!(**base, "A" | "C" | "G" | "T"))
        .count();
    (unread < 2).then_some(copies..=copies + unread)
}

/// The rs4244285-A evidence of every CYP2C19 entry of a report together.
#[derive(Debug, Clone, PartialEq)]
enum CoreEvidence {
    /// No entry reads the marker.
    Absent,
    /// The entries that read the marker agree on this dosage range.
    Dosage(RangeInclusive<usize>),
    /// Two entries report different dosages.
    Conflict,
}

/// The marker evidence belongs to the sample. Check each CYP2C19 entry
/// against the dosage reported across all its guidance sources.
fn cyp2c19_report_evidence(genes: &Value) -> CoreEvidence {
    let mut evidence = CoreEvidence::Absent;
    visit_gene_entries(genes, |name, entry| {
        if name != "CYP2C19" {
            return;
        }
        if let Some(dosage) = cyp2c19_core_dosage(entry) {
            evidence = match &evidence {
                CoreEvidence::Absent => CoreEvidence::Dosage(dosage),
                CoreEvidence::Dosage(d) if *d == dosage => CoreEvidence::Dosage(dosage),
                _ => CoreEvidence::Conflict,
            };
        }
    });
    evidence
}

/// A partial PharmCAT call cannot corroborate an independent dosage.
pub(crate) fn cyp2c19_core_matches(data: &Value, copies: usize) -> bool {
    let Some(genes) = field(data, "genes") else {
        return false;
    };
    let mut found = false;
    let mut matches = true;
    visit_gene_entries(genes, |name, entry| {
        if name == "CYP2C19" {
            found = true;
            matches &= cyp2c19_core_dosage(entry) == Some(copies..=copies);
        }
    });
    found && matches
}

/// The gene name of an entry of a `genes` list: `geneSymbol`, else `gene`.
fn listed_gene_name(entry: &Value) -> String {
    field(entry, "geneSymbol")
        .or_else(|| field(entry, "gene"))
        .map_or_else(|| "Unknown".to_owned(), text)
}

/// Each gene entry of a `genes` section, in any layout [`parse_genes`]
/// reads gene objects from: a map (3.x or 2.x) or a list.
fn visit_gene_entries(genes: &Value, mut visit: impl FnMut(&str, &Value)) {
    match genes {
        Value::Object(_) => visit_gene_objects(genes, visit),
        Value::Array(entries) => {
            for entry in entries.iter().filter(|e| matches!(e, Value::Object(_))) {
                visit(&listed_gene_name(entry), entry);
            }
        }
        _ => {}
    }
}

fn visit_gene_objects(genes: &Value, mut visit: impl FnMut(&str, &Value)) {
    let Value::Object(genes) = genes else { return };
    for (key, value) in genes {
        let Value::Object(entry) = value else {
            continue;
        };
        if entry.contains_key("sourceDiplotypes")
            || entry.contains_key("recommendationDiplotypes")
            || (key == "CYP2C19" && entry.contains_key("variants"))
        {
            // PharmCAT 3.x: the key names the gene.
            visit(key, value);
        } else {
            // PharmCAT 2.x: the key names the guidance source.
            for (gene, value) in entry {
                visit(gene, value);
            }
        }
    }
}

/// The pinned PharmCAT 3.4.0 translation lists `*2` as the only named
/// CYP2C19 allele carrying rs4244285-A. Check the reported haplotypes,
/// regardless of which phenotype PharmCAT assigned.
fn explains_cyp2c19_core(dip: Option<&Value>, label: &str, dosage: &RangeInclusive<usize>) -> bool {
    let names = ["allele1", "allele2"].map(|key| {
        match dip
            .and_then(|d| field(d, key))
            .and_then(|allele| field(allele, "name"))
        {
            Some(Value::Str(name)) => Some(name.as_str()),
            _ => None,
        }
    });
    let (first, second) = match names {
        [Some(a), Some(b)] => (a, b),
        [None, None] => match label.split_once('/') {
            Some(names) => names,
            None => return false,
        },
        _ => return false,
    };
    let names = [strip(first, None), strip(second, None)];
    let copies = names.iter().filter(|name| **name == "*2").count();
    names
        .iter()
        .all(|name| !NO_CALL_NAMES.contains(&lower(name).as_str()) && !name.contains(['/', ';']))
        && *dosage == (copies..=copies)
}

/// Read the diplotype array, using the scalar fields as a fallback for list
/// entries. Hold CYP2C19 when the observed dosage conflicts or does not
/// establish the copy count required by its diplotypes.
fn diplotype_call(
    name: String,
    g: &Value,
    core: &CoreEvidence,
    allow_scalar: bool,
    held_call: &mut Option<GeneCall>,
) -> Option<GeneCall> {
    if !matches!(g, Value::Object(_)) {
        return None;
    }
    let source =
        truthy_field(g, "sourceDiplotypes").or_else(|| truthy_field(g, "recommendationDiplotypes"));
    let dips: Vec<&Value> = match source {
        Some(Value::Array(a)) => a.iter().filter(|d| matches!(d, Value::Object(_))).collect(),
        _ => Vec::new(),
    };
    let mut parsed: Vec<_> = dips.iter().map(|d| one_diplotype(d)).collect();
    if allow_scalar && parsed.is_empty() {
        let label = field(g, "diplotype").map_or_else(|| "N/A".to_owned(), text);
        let phenotype = field(g, "phenotype").map_or_else(|| "N/A".to_owned(), text);
        if label != "N/A" || phenotype != "N/A" {
            let called = label != "N/A" && label != "Unknown/Unknown";
            parsed.push((label, phenotype, called));
        }
    }
    let needs_review = name == "CYP2C19"
        && match core {
            CoreEvidence::Absent => false,
            CoreEvidence::Conflict => true,
            CoreEvidence::Dosage(dosage) => {
                parsed.is_empty()
                    || parsed
                        .iter()
                        .enumerate()
                        .any(|(index, (label, _, called))| {
                            !called
                                || !explains_cyp2c19_core(dips.get(index).copied(), label, dosage)
                        })
            }
        };

    let source = build_gene_call(name, g, &dips, parsed);
    if needs_review {
        // Keep the first held source that named a diplotype, even if an
        // earlier entry supplied only marker evidence.
        if held_call.is_none() {
            *held_call = source.filter(|call| call.called && !call.ambiguous());
        }
        Some(cyp2c19_review_call())
    } else {
        source
    }
}

fn build_gene_call(
    name: String,
    g: &Value,
    dips: &[&Value],
    parsed: Vec<(String, String, bool)>,
) -> Option<GeneCall> {
    let (first_label, first_phenotype, called) = parsed.first()?.clone();
    if dips.is_empty() {
        return Some(GeneCall::single(name, first_label, first_phenotype, called));
    }
    let mut phenotypes: Vec<String> = Vec::new();
    for (_, p, _) in &parsed {
        if !phenotypes.contains(p) {
            phenotypes.push(p.clone());
        }
    }
    let mut label = first_label;
    let mut phenotype = first_phenotype;
    if parsed.len() > 1 {
        label = format!("{label} (1 of {} possible)", parsed.len());
        if phenotypes.len() > 1 {
            let more = if phenotypes.len() > 5 { ", ..." } else { "" };
            phenotype = format!(
                "ambiguous: one of {}{more}",
                phenotypes[..phenotypes.len().min(5)].join(", ")
            );
        }
    }
    let outside = matches!(field(g, "callSource"), Some(Value::Str(s)) if s == "OUTSIDE");
    // An outside call reads no position; PharmCAT marks none of its
    // positions missing either.
    let unread = if called && !outside {
        unread_positions(g)
    } else {
        Vec::new()
    };
    Some(GeneCall {
        gene: name,
        outside,
        unread,
        diplotype: label,
        phenotype,
        called,
        labels: parsed.into_iter().map(|p| p.0).collect(),
        phenotypes,
        note: None,
        scores: dips
            .iter()
            .map(|d| field(d, "activityScore").and_then(score))
            .collect(),
    })
}

/// What [`parse_genes`] found.
#[derive(Debug, Clone, PartialEq)]
pub enum Parsed {
    /// The gene calls, one per gene, in the report's order.
    Ok(Vec<GeneCall>),
    /// A gene section in a known layout, but no gene diplotype in it.
    Empty,
    /// No gene section in any known layout.
    UnknownFormat,
}

/// The gene calls of a report.
pub fn parse_genes(data: &Value) -> Parsed {
    parse_genes_with_core_hold(data).0
}

/// The reconciled calls and, when available, the source CYP2C19 diplotype
/// that PharmCAT's own marker evidence held for review.
pub(crate) fn parse_genes_with_core_hold(data: &Value) -> (Parsed, Option<GeneCall>) {
    let Value::Object(top) = data else {
        return (Parsed::UnknownFormat, None);
    };
    let mut calls = Vec::new();
    let mut held_call = None;
    let core = top
        .get("genes")
        .map_or(CoreEvidence::Absent, cyp2c19_report_evidence);
    match top.get("genes") {
        Some(genes @ Value::Object(_)) => {
            visit_gene_objects(genes, |name, value| {
                calls.extend(diplotype_call(
                    name.to_owned(),
                    value,
                    &core,
                    false,
                    &mut held_call,
                ));
            });
        }
        Some(Value::Array(entries)) => {
            calls.extend(entries.iter().filter_map(|entry| {
                diplotype_call(listed_gene_name(entry), entry, &core, true, &mut held_call)
            }));
        }
        _ => match top.get("geneResults") {
            Some(Value::Array(results)) => {
                for gr in results.iter().filter(|g| matches!(g, Value::Object(_))) {
                    let get = |k: &str, d: &str| field(gr, k).map_or_else(|| d.to_owned(), text);
                    let dl = get("diplotype", "N/A");
                    let called = dl != "N/A" && dl != "Unknown/Unknown";
                    calls.push(GeneCall::single(
                        get("gene", "Unknown"),
                        dl,
                        get("phenotype", "N/A"),
                        called,
                    ));
                }
            }
            _ => return (Parsed::UnknownFormat, None),
        },
    }
    // The first entry of a gene stands for it, unless a later CYP2C19 entry
    // holds the gene for review: an entry without the position read must
    // not hide another entry's unexplained A.
    let review = |c: &GeneCall| c.gene == "CYP2C19" && !c.called && c.phenotype == CYP2C19_REVIEW;
    let mut out: Vec<GeneCall> = Vec::with_capacity(calls.len());
    for c in calls {
        match out.iter_mut().find(|o| o.gene == c.gene) {
            None => out.push(c),
            Some(o) if review(&c) && !review(o) => *o = c,
            Some(_) => {}
        }
    }
    let parsed = if out.is_empty() {
        Parsed::Empty
    } else {
        Parsed::Ok(out)
    };
    (parsed, held_call)
}

/// `{gene: [drug]}` from each gene's `relatedDrugs` (PharmCAT's gene-drug
/// links).
pub fn related_drugs(data: &Value) -> HashMap<String, Vec<String>> {
    let Some(Value::Object(genes)) = field(data, "genes") else {
        return HashMap::new();
    };
    genes
        .iter()
        .filter_map(|(name, g)| {
            let Some(Value::Array(rel)) = field(g, "relatedDrugs") else {
                return None;
            };
            let names: Vec<String> = rel
                .iter()
                .filter(|d| matches!(d, Value::Object(_)))
                .filter_map(|d| truthy_field(d, "name"))
                .map(text)
                .collect();
            (!names.is_empty()).then(|| (name.clone(), names))
        })
        .collect()
}

/// The entry of PharmCAT's `variants` list for `rsid` in `gene` (3.x flat
/// report), or `None` when the report lists none.
pub fn position_read<'a>(data: &'a Value, gene: &str, rsid: &str) -> Option<&'a Value> {
    let g = field(field(data, "genes")?, gene)?;
    let variants = match truthy_field(g, "variants") {
        Some(Value::Array(a)) => a.as_slice(),
        _ => &[],
    };
    variants.iter().find(|v| variant_has_rsid(v, rsid))
}

fn variant_has_rsid(variant: &Value, rsid: &str) -> bool {
    matches!(variant, Value::Object(_))
        && truthy_field(variant, "dbSnpId")
            .map(text)
            .unwrap_or_default()
            .split(|c: char| c == ';' || c == ',' || pycompat::text::is_space(c))
            .any(|id| id == rsid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    fn calls(json: &str) -> Vec<GeneCall> {
        match parse_genes(&loads(json).unwrap()) {
            Parsed::Ok(c) => c,
            other => panic!("{other:?}"),
        }
    }

    fn dip(a1: &str, a2: &str, phen: &str) -> String {
        format!(
            r#"{{"sourceDiplotypes": [{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{a1}/{a2}", "phenotypes": ["{phen}"]}}]}}"#
        )
    }

    #[test]
    fn every_layout_parses() {
        let g2 = format!(
            r#"{{"CYP2C19": {}, "CYP2D6": {}}}"#,
            dip("*1", "*2", "Intermediate Metabolizer"),
            dip("*1", "*1", "Normal Metabolizer")
        );
        assert_eq!(calls(&format!(r#"{{"genes": {g2}}}"#)).len(), 2);
        assert_eq!(
            calls(&format!(r#"{{"genes": {{"CPIC": {g2}, "DPWG": {g2}}}}}"#)).len(),
            2
        );
        let one = dip("*1", "*2", "Intermediate Metabolizer");
        let listed = format!(
            r#"{{"genes": [{}, "gene": "CYP2C19"}}]}}"#,
            &one[..one.len() - 1]
        );
        assert_eq!(calls(&listed)[0].gene, "CYP2C19");
        let rec = r#"{"genes": {"DPYD": {"recommendationDiplotypes": [{"label": "c.1905+1G>A/Reference", "phenotypes": ["Intermediate Metabolizer"]}]}}}"#;
        let c = &calls(rec)[0];
        assert_eq!(
            (c.diplotype.as_str(), c.status()),
            ("c.1905+1G>A/Reference", Status::NonNormal)
        );
        let old = r#"{"geneResults": [{"gene": "TPMT", "diplotype": "*1/*3A", "phenotype": "Intermediate Metabolizer"}, {"gene": "X", "diplotype": "Unknown/Unknown"}]}"#;
        let c = calls(old);
        assert!(c[0].called && !c[1].called);
        assert_eq!(c[1].phenotype, "N/A");
    }

    #[test]
    fn nothing_parsed_is_not_an_all_clear() {
        assert_eq!(
            parse_genes(&loads(r#"{"metadata": {}}"#).unwrap()),
            Parsed::UnknownFormat
        );
        assert_eq!(parse_genes(&loads("[]").unwrap()), Parsed::UnknownFormat);
        assert_eq!(
            parse_genes(&loads(r#"{"genes": {"CYP2D6": {"geneSymbol": "CYP2D6"}}}"#).unwrap()),
            Parsed::Empty
        );
    }

    #[test]
    fn possible_diplotypes_with_different_phenotypes_are_ambiguous() {
        let c = &calls(
            r#"{"genes": {"CYP2C19": {"sourceDiplotypes": [
              {"allele1": {"name": "*1"}, "allele2": {"name": "*1"}, "label": "*1/*1", "phenotypes": ["Normal Metabolizer"]},
              {"allele1": {"name": "*1"}, "allele2": {"name": "*2"}, "label": "*1/*2", "phenotypes": ["Intermediate Metabolizer"]}]}}}"#,
        )[0];
        assert_eq!(c.status(), Status::Ambiguous);
        assert_eq!(c.diplotype, "*1/*1 (1 of 2 possible)");
        assert_eq!(
            c.phenotype,
            "ambiguous: one of Normal Metabolizer, Intermediate Metabolizer"
        );
        assert_eq!(c.labels, ["*1/*1", "*1/*2"]);
    }

    #[test]
    fn one_diplotype_reads_no_call_names_and_missing_phenotypes() {
        let v = loads(
            r#"{"allele1": {"name": "Unknown"}, "allele2": {"name": " n/a "}, "phenotypes": []}"#,
        )
        .unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("Unknown/ n/a ".to_owned(), "No Result".to_owned(), false)
        );
        let v = loads(r#"{"allele1": {"name": "*1"}, "allele2": null}"#).unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("*1".to_owned(), "no phenotype assigned".to_owned(), true)
        );
        let v = loads(r#"{"label": "Unknown/Unknown", "phenotype": "n/a"}"#).unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("Unknown/Unknown".to_owned(), "No Result".to_owned(), false)
        );
        let v = loads(r#"{"allele1": {"name": null}, "allele2": {}}"#).unwrap();
        // An empty allele object is not a present allele.
        assert_eq!(one_diplotype(&v).0, "?");
    }

    #[test]
    fn activity_scores_are_finite_numbers() {
        for (v, want) in [
            ("1", Some(1.0)),
            ("1.5", Some(1.5)),
            ("\"1.0\"", Some(1.0)),
            ("\"\u{2265}3\"", None),
            ("\"NaN\"", None),
            ("null", None),
            ("true", Some(1.0)),
            ("[1]", None),
        ] {
            assert_eq!(score(&loads(v).unwrap()), want, "{v}");
        }
    }

    /// A CYP2C19 entry with one diplotype and, when `call` is given, the
    /// rs4244285 position read as `call`.
    fn cyp2c19(a1: &str, a2: &str, call: Option<&str>) -> String {
        let one = dip(a1, a2, "Some Metabolizer");
        match call {
            None => one,
            Some(call) => format!(
                r#"{}, "variants": [{{"dbSnpId": "rs4244285", "call": "{call}", "alleles": ["*2"]}}]}}"#,
                &one[..one.len() - 1]
            ),
        }
    }

    fn cyp2c19_call(json: &str) -> GeneCall {
        let c = calls(json);
        let mut c = c.into_iter().filter(|c| c.gene == "CYP2C19");
        let one = c.next().unwrap();
        assert!(c.next().is_none());
        one
    }

    fn held(c: &GeneCall) -> bool {
        !c.called && c.phenotype == CYP2C19_REVIEW
    }

    #[test]
    fn rs4244285_a_counts_whatever_the_other_called_base_is() {
        for (call, star2) in [
            ("A/C", "*17"),
            ("C/A", "*17"),
            ("A|T", "*17"),
            ("A/G", "*17"),
            ("A/A", "*2"),
            ("A/.", "*17"),
            ("A/", "*17"),
            ("A/.", "*2"),
            ("G/G", "*2"),
            ("G/.", "*17"),
        ] {
            let flat = format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19("*1", star2, Some(call))
            );
            assert!(held(&cyp2c19_call(&flat)), "{call} with *1/{star2}");
        }
        for (call, a1, a2) in [
            ("A/C", "*2", "*17"),
            ("T|A", "*1", "*2"),
            ("A/A", "*2", "*2"),
            ("G/G", "*1", "*17"),
            ("C/T", "*1", "*17"),
            ("./.", "*1", "*17"),
        ] {
            let flat = format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19(a1, a2, Some(call))
            );
            let c = cyp2c19_call(&flat);
            assert!(
                c.called && c.diplotype == format!("{a1}/{a2}"),
                "{call} with {a1}/{a2}"
            );
        }
    }

    #[test]
    fn a_partial_observation_does_not_establish_two_a_copies() {
        let flat = format!(
            r#"{{"genes": {{"CYP2C19": {}}}}}"#,
            cyp2c19("*2", "*2", Some(".|A"))
        );
        assert!(held(&cyp2c19_call(&flat)));
    }

    #[test]
    fn only_a_complete_call_corroborates_an_exact_dosage() {
        let flat = |call: &str| {
            loads(&format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19("*1", "*2", Some(call))
            ))
            .unwrap()
        };
        assert!(cyp2c19_core_matches(&flat("A/C"), 1));
        assert!(cyp2c19_core_matches(&flat("G|A"), 1));
        assert!(cyp2c19_core_matches(&flat("A/A"), 2));
        assert!(cyp2c19_core_matches(&flat("G/G"), 0));
        assert!(!cyp2c19_core_matches(&flat("A/C"), 2));
        for partial in ["A/.", "./A", "A/", "A", "G/.", "./.", "N/N"] {
            for copies in 0..=2 {
                assert!(
                    !cyp2c19_core_matches(&flat(partial), copies),
                    "{partial} {copies}"
                );
            }
        }
    }

    #[test]
    fn a_listed_cyp2c19_entry_corroborates_like_a_mapped_one() {
        let one = cyp2c19("*1", "*2", Some("G/A"));
        let listed = format!(
            r#"{{"genes": [{}, "geneSymbol": "CYP2C19"}}]}}"#,
            &one[..one.len() - 1]
        );
        let c = cyp2c19_call(&listed);
        assert!(c.called && c.diplotype == "*1/*2", "{c:?}");
        let data = loads(&listed).unwrap();
        assert!(cyp2c19_core_matches(&data, 1));
        assert!(!cyp2c19_core_matches(&data, 2));
        // `gene` names an entry without `geneSymbol`.
        let by_gene = listed.replace("geneSymbol", "gene");
        assert!(cyp2c19_core_matches(&loads(&by_gene).unwrap(), 1));
        // A listed entry with a partial call corroborates nothing.
        let partial = listed.replace("G/A", "A/.");
        assert!(!cyp2c19_core_matches(&loads(&partial).unwrap(), 1));
        // Control: another gene's entry is not CYP2C19's.
        let other = listed.replace("CYP2C19", "CYP2C9");
        assert!(!cyp2c19_core_matches(&loads(&other).unwrap(), 1));
    }

    #[test]
    fn listed_scalar_diplotypes_are_checked_against_marker_evidence() {
        let listed = |label: &str, marker: &str| {
            format!(
                r#"{{"genes": [{{"geneSymbol": "CYP2C19", "diplotype": "{label}",
                "phenotype": "Some Metabolizer", "variants": [{{"dbSnpId": "rs4244285",
                "call": "{marker}"}}]}}]}}"#
            )
        };
        for (label, marker) in [("*1/*2", "G/A"), ("*1/*17", "G/G")] {
            let call = cyp2c19_call(&listed(label, marker));
            assert!(call.called && call.diplotype == label, "{call:?}");
        }
        for (label, marker) in [("*1/*2", "G/G"), ("*1/*17", "G/A"), ("*2/*2", "A/.")] {
            assert!(
                held(&cyp2c19_call(&listed(label, marker))),
                "{label}: {marker}"
            );
        }
    }

    #[test]
    fn a_source_without_the_position_cannot_hide_an_unexplained_a() {
        let nested = |cpic: &str, dpwg: &str| {
            format!(
                r#"{{"genes": {{"CPIC": {{"CYP2C19": {cpic}}}, "DPWG": {{"CYP2C19": {dpwg}}}}}}}"#
            )
        };
        let unread = cyp2c19("*1", "*17", None);
        let unexplained = cyp2c19("*1", "*17", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&unread, &unexplained))));
        assert!(held(&cyp2c19_call(&nested(&unexplained, &unread))));
        // The A is the sample's: it holds a source that names another
        // diplotype even when the source reading it explains it.
        let explained = cyp2c19("*1", "*2", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&unread, &explained))));
        // Sources that report different dosages are held.
        let two = cyp2c19("*2", "*2", Some("A/A"));
        let one = cyp2c19("*1", "*2", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&one, &two))));
        let zero = cyp2c19("*1", "*2", Some("G/G"));
        assert!(held(&cyp2c19_call(&nested(&one, &zero))));
        assert!(held(&cyp2c19_call(&nested(&zero, &one))));
        // The same in a list.
        let entry = |e: &str| format!(r#"{}, "gene": "CYP2C19"}}"#, &e[..e.len() - 1]);
        let listed = format!(
            r#"{{"genes": [{}, {}]}}"#,
            entry(&unread),
            entry(&unexplained)
        );
        assert!(held(&cyp2c19_call(&listed)));
        // Without a reason for review the first source still stands.
        let c = cyp2c19_call(&nested(&explained, &cyp2c19("*1", "*2", None)));
        assert!(c.called && c.diplotype == "*1/*2", "{c:?}");
        let c = cyp2c19_call(&nested(
            &cyp2c19("*1", "*1", None),
            &cyp2c19("*1", "*17", None),
        ));
        assert_eq!(c.diplotype, "*1/*1");
        // A later held entry replaces an accepted first one, in its place.
        let mixed = format!(
            r#"{{"genes": {{"CPIC": {{"CYP2C19": {}, "CYP2D6": {}}}, "DPWG": {{"CYP2C19": {unexplained}}}}}}}"#,
            cyp2c19("*1", "*2", None),
            dip("*1", "*1", "Normal Metabolizer")
        );
        let c = calls(&mixed);
        assert_eq!(
            c.iter().map(|c| c.gene.as_str()).collect::<Vec<_>>(),
            ["CYP2C19", "CYP2D6"]
        );
        assert!(held(&c[0]));
    }

    #[test]
    fn a_position_is_found_by_its_rsid() {
        let d = loads(
            r#"{"genes": {"CYP4F2": {"variants": [{"dbSnpId": "rs1; rs2108622", "call": "C/T"}, {"dbSnpId": "rs2108622x"}]}}}"#,
        )
        .unwrap();
        assert_eq!(
            position_read(&d, "CYP4F2", "rs2108622").map(|v| text(field(v, "call").unwrap())),
            Some("C/T".to_owned())
        );
        assert!(position_read(&d, "CYP4F2", "rs2").is_none());
        assert!(position_read(&d, "VKORC1", "rs9923231").is_none());
    }
}
