//! The ACMG secondary-findings tier of the clinical section: the variants
//! that are secondary findings by the rule of their gene
//! (`assets/acmg_sf.tsv`, ACMG SF v3.3, Lee et al., Genet Med 2025).
//!
//! Three sources: step 06's ClinVar P/LP hits, the clinical filter's rare
//! HIGH-impact records (step 23, ranked MANE Select, then canonical, then
//! any transcript, as `og vcf csq-rank` ranks them) and step 05's class 4
//! and 5 SVs in the genes whose rule allows them. A variant of an SF gene
//! that its rule does not report is listed under `not_reported` with the
//! reason. The carrier list and the tier share the assessment of genotype
//! support, copy number and read-backed phase.

//! A ClinVar hit is mapped to its gene's rule through GENEINFO, which names
//! the gene, not the disease. So each ClinVar row keeps the condition
//! ClinVar names for the allele (step 06 copies `CLNDN` and `CLNDISDB`) and
//! the disease ACMG lists the gene for (`phenotype`). When every condition
//! named is another disease (a RET variant asserted for Hirschsprung
//! disease only, not for MEN2), the row carries `condition_not_acmg: true`.
//! The secondary-findings card sets it aside for review.
//!
//! HIGH-impact records are predictions for review. The `lof` column guides
//! review according to the disease mechanism. It is built from ClinGen
//! haploinsufficiency scores and the reviewed hand rows of
//! `assets/acmg_lof_overrides.tsv`. The predictions cannot supply an allele
//! for a recessive secondary finding.
//!
//! The `limit` column applies two footnotes of Table 1. TTN counts only a
//! truncating variant in its exons with high PSI (SF v3.2 footnote f); the
//! regions come from cardiodb's exon table, through `og dev build
//! acmg-lof`; a record lies in one when any base its REF spans does. A
//! ClinVar hit is truncating when its record in the clinical VCF is; a
//! hit that file does not hold is listed for review. An LMNA variant that
//! may be missense is listed for review when cardiac case evidence is
//! unavailable. The unresolved condition is saved in `rule_condition`.

use super::assets::{ACMG_SF_VERSION, Key, Limit, Lof, Rule, acmg_sf_rules, asset_rows};
use super::clinvar::{
    COMMON_AF, Condition, Floor, Hit, HitRecords, condition_fields, floor_values, obj, opt_int,
    opt_s,
};
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule as PhaseRule};
use super::text::{self, digits, format_map, gt_field, info_map};
use super::two_hits::{DeletionInputs, locus_records};
use indexmap::IndexMap;
use og_vcf::Gt;
use pycompat::json::Value;
use pycompat::text::isdigit;
use std::collections::{HashMap, HashSet};

/// Hold a rejected dosage witness for review. A single-allele rule can
/// still count a P/LP call independently of a stale pair.
pub fn saved_assessment_needs_review(row: &Value) -> bool {
    let single_allele_rule = matches!(
        row,
        Value::Object(fields)
            if matches!(
                fields.get("rule"),
                Some(Value::Str(rule))
                    if matches!(
                        rule.as_str(),
                        "All P and LP"
                            | "All P and LP (See text)"
                            | "All hemi, het, homozygous P and LP"
                    )
            )
    );
    phase::saved_dosage_needs_review(row)
        || (!single_allele_rule && phase::saved_pair_needs_review(row))
}

/// The genotype check's floors: step 06's GQ and DP, the alt read share a
/// heterozygote must lie within and a homozygous alt call must reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClinicalFloor {
    pub call: Floor,
    pub het_ab: (f64, f64),
    pub hom_ab: f64,
}

impl Default for ClinicalFloor {
    fn default() -> Self {
        ClinicalFloor {
            call: Floor::default(),
            het_ab: (0.2, 0.8),
            hom_ab: 0.8,
        }
    }
}

/// The length of the `[0-9.]+` run at the start of `s`.
fn run(s: &str) -> usize {
    s.bytes()
        .take_while(|c| c.is_ascii_digit() || *c == b'.')
        .count()
}

/// `re.search(KEY([0-9.]+)-([0-9.]+))` (with `pair`) or `KEY([0-9.]+)`:
/// the first place the whole pattern matches.
fn search<'a>(line: &'a str, key: &str, pair: bool) -> Option<(&'a str, Option<&'a str>)> {
    line.match_indices(key).find_map(|(i, _)| {
        let rest = &line[i + key.len()..];
        let n = run(rest);
        if n == 0 {
            return None;
        }
        if !pair {
            return Some((&rest[..n], None));
        }
        let hi = rest[n..].strip_prefix('-')?;
        let m = run(hi);
        (m > 0).then(|| (&rest[..n], Some(&hi[..m])))
    })
}

fn float(s: &str) -> Result<f64, String> {
    crate::float(s).map_err(|e| format!("ValueError: {e}"))
}

impl ClinicalFloor {
    /// Reads the floors `og vcf csq-rank` wrote into the header.
    pub fn read(lines: &[String]) -> Result<ClinicalFloor, String> {
        let mut f = ClinicalFloor::default();
        for l in lines.iter().take_while(|l| l.starts_with("##")) {
            if !l.starts_with("##PGP_CALL_FLOOR=") {
                continue;
            }
            floor_values(l, true, &mut f.call);
            if let Some((lo, Some(hi))) = search(l, "HET_AB=", true) {
                f.het_ab = (float(lo)?, float(hi)?);
            }
            if let Some((v, _)) = search(l, "HOM_AB=", false) {
                f.hom_ab = float(v)?;
            }
        }
        Ok(f)
    }
}

/// One ranked CSQ entry.
#[derive(Debug, Clone, PartialEq)]
pub struct CsqEntry {
    pub impact: String,
    pub gene: String,
    pub consequence: String,
}

/// `csq_rank`: the transcript class (MANE, CANONICAL or ANY), its entries,
/// and the frequency word (rare, common, unknown, or none when the CSQ has
/// no frequency field) from MAX_AF, else gnomADe_AF and gnomADg_AF, over
/// every entry.
pub fn csq_rank(fmt: &[String], csq: &str) -> (&'static str, Vec<CsqEntry>, &'static str) {
    let ix: HashMap<&str, usize> = fmt
        .iter()
        .enumerate()
        .map(|(i, k)| (k.as_str(), i))
        .collect();
    let entries: Vec<Vec<&str>> = csq
        .split(',')
        .filter(|t| !t.is_empty())
        .map(|t| t.split('|').collect::<Vec<_>>())
        .filter(|v| v.len() == fmt.len())
        .collect();
    let get = |v: &[&str], k: &str| ix.get(k).map_or("", |&i| v[i]).to_owned();
    let mane: Vec<&Vec<&str>> = entries
        .iter()
        .filter(|v| !get(v, "MANE_SELECT").is_empty())
        .collect();
    let canon: Vec<&Vec<&str>> = entries
        .iter()
        .filter(|v| get(v, "CANONICAL") == "YES")
        .collect();
    let (cls, chosen) = if !mane.is_empty() {
        ("MANE", mane)
    } else if !canon.is_empty() {
        ("CANONICAL", canon)
    } else {
        ("ANY", entries.iter().collect())
    };
    let fields: Vec<&str> = if ix.contains_key("MAX_AF") {
        vec!["MAX_AF"]
    } else {
        ["gnomADe_AF", "gnomADg_AF"]
            .into_iter()
            .filter(|f| ix.contains_key(f))
            .collect()
    };
    let afs: Vec<f64> = entries
        .iter()
        .flat_map(|v| {
            fields
                .iter()
                .flat_map(|f| {
                    get(v, f)
                        .split('&')
                        .filter_map(|a| pycompat::num::parse_float(a).ok())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let freq = if fields.is_empty() {
        "none"
    } else {
        match text::py_max(afs) {
            None => "unknown",
            Some(m) if m < COMMON_AF => "rare",
            Some(_) => "common",
        }
    };
    let out = chosen
        .iter()
        .map(|v| CsqEntry {
            impact: get(v, "IMPACT"),
            gene: get(v, "SYMBOL"),
            consequence: get(v, "Consequence").replace('&', ","),
        })
        .collect();
    (cls, out, freq)
}

/// The genotype check of one call: weak, the reasons, GQ, DP and AD.
pub fn call_check(
    fmt: &str,
    sample: &str,
    floor: &ClinicalFloor,
) -> (
    bool,
    Vec<String>,
    Option<i128>,
    Option<i128>,
    Option<String>,
) {
    let f = format_map(fmt, sample);
    let gq = digits(f.get("GQ").copied());
    let dp = digits(f.get("DP").copied());
    let ad = f.get("AD").copied().unwrap_or("");
    let mut why = Vec::new();
    if let Some(g) = gq
        && g < floor.call.gq
    {
        why.push(format!("GQ {g} < {}", floor.call.gq));
    }
    if let Some(d) = dp
        && d < floor.call.dp
    {
        why.push(format!("DP {d} < {}", floor.call.dp));
    }
    let alleles = f
        .get("GT")
        .and_then(|gt| Gt::parse(gt.as_bytes()))
        .and_then(|gt| gt.called_diploid());
    let depths: Vec<&str> = ad.split(',').collect();
    if let Some([a, b]) = alleles
        && depths.len() > 1
        && depths.iter().all(|x| isdigit(x))
    {
        let n: Vec<i128> = depths.iter().filter_map(|x| crate::int(x).ok()).collect();
        let tot: i128 = n.iter().sum();
        if tot != 0 {
            let ab = n[1..].iter().sum::<i128>() as f64 / tot as f64;
            let (lo, hi) = floor.het_ab;
            if (a == 0) != (b == 0) && !(lo <= ab && ab <= hi) {
                why.push(format!(
                    "alt reads {} of the depth on a heterozygote",
                    pycompat::fmt::fixed(ab, 2)
                ));
            } else if a == b && b != 0 && ab < floor.hom_ab {
                why.push(format!(
                    "alt reads {} of the depth on a homozygous call",
                    pycompat::fmt::fixed(ab, 2)
                ));
            }
        }
    }
    (
        !why.is_empty(),
        why,
        gq,
        dp,
        (!ad.is_empty()).then(|| ad.to_owned()),
    )
}

/// One record of the clinical VCF with a HIGH-impact ranked entry.
#[derive(Debug, Clone, PartialEq)]
pub struct HighRecord {
    pub genotype: String,
    pub ps: Option<String>,
    /// Gene to its first HIGH consequence.
    pub genes: IndexMap<String, String>,
    pub transcript: &'static str,
    pub frequency: &'static str,
    pub weak: bool,
    pub why: Vec<String>,
    pub gq: Option<i128>,
    pub dp: Option<i128>,
    pub ad: Option<String>,
}

impl HighRecord {
    fn partial_genotype(&self) -> bool {
        Gt::parse(self.genotype.as_bytes()).is_some_and(|gt| gt.is_partial())
    }

    /// AD can describe allele balance, but does not replace GQ or DP
    /// for deciding whether to count a clinical genotype.
    pub fn unverified(&self) -> bool {
        self.gq.is_none() && self.dp.is_none()
    }

    pub(super) fn call_evidence(&self) -> Option<&'static str> {
        let array = self.why.iter().any(|why| why == og_clinvar::ARRAY_REVIEW);
        og_clinvar::unverified_call(array, self.gq.is_some(), self.dp.is_some())
    }
}

/// The consequences that truncate the protein, as ACMG counts a truncating
/// TTN variant: nonsense, frameshift and canonical splice.
const TRUNCATING: [&str; 4] = [
    "stop_gained",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
];

/// Whether a ranked consequence (terms joined by `,`) truncates.
fn truncating(consequence: &str) -> bool {
    consequence.split(',').any(|c| TRUNCATING.contains(&c))
}

/// `chr2` and `2` name one chromosome.
fn same_chrom(a: &str, b: &str) -> bool {
    a.strip_prefix("chr").unwrap_or(a) == b.strip_prefix("chr").unwrap_or(b)
}

/// Compare the same allele across annotations using either chromosome spelling.
pub(super) fn same_allele(a: &Key, b: &Key) -> bool {
    same_chrom(&a.0, &b.0) && a.1 == b.1 && a.2 == b.2 && a.3 == b.3
}

/// Whether a candidate meets its gene's mechanism (`lof`) and footnote
/// (`limit`). `Err` excludes it, and `Ok(Some)` gives a condition still
/// needed for an ACMG finding. `high` says the candidate
/// is a HIGH-impact record; `consequence` is its ranked HIGH consequence
/// (for a ClinVar hit, that of its record in the clinical VCF, `None` when
/// that VCF has no HIGH-impact record of it); `clinical` is `None` when no
/// clinical VCF was read, else whether it holds a record of the variant.
fn gate(
    gene: &str,
    rule: &Rule,
    key: &Key,
    high: bool,
    consequence: Option<&str>,
    clinical: Option<bool>,
) -> Result<Option<String>, String> {
    if high && rule.lof == Lof::No {
        return Err(format!(
            "a predicted loss-of-function call does not count in {gene}: loss of function is not \
             how {gene} causes the disease ACMG lists it for (lof no in assets/acmg_sf.tsv, from \
             ClinGen's haploinsufficiency score); only a ClinVar P/LP variant counts"
        ));
    }
    let trunc = consequence.is_some_and(truncating);
    match &rule.limit {
        Limit::None => Ok(None),
        Limit::TruncatingIn { regions, name } => {
            let rule = format!(
                "SF v3.2 footnote f: {gene} is reported only for a nonsense, frameshift or \
                 canonical splice variant in an exon with high PSI, and OwnGenome counts one \
                 only in {name}"
            );
            // The bases the record's REF spans, POS to POS + len(REF) - 1: a
            // deletion that starts before a region and deletes into it (its
            // canonical splice site) lies in it.
            let last = key.1 + key.2.len().max(1) as i128 - 1;
            let inside = regions
                .iter()
                .any(|(c, start, end)| same_chrom(&key.0, c) && *start <= last && key.1 <= *end);
            if !inside {
                Err(format!("{rule}: this variant lies outside them"))
            } else if trunc {
                Ok(None)
            } else if high {
                Err(format!("{rule}: this call does not truncate the protein"))
            } else {
                match clinical {
                    Some(true) => Err(format!(
                        "{rule}: its record in the clinical VCF does not truncate the protein"
                    )),
                    Some(false) => Ok(Some(format!(
                        "{rule}. The clinical VCF holds no record of this variant, so its \
                         consequence is not known here: check that it truncates the protein."
                    ))),
                    None => Ok(Some(format!(
                        "{rule}. With no clinical VCF its consequence is not known here: check \
                         that it truncates the protein."
                    ))),
                }
            }
        }
        Limit::MissenseNeedsCaseEvidence if trunc => Ok(None),
        Limit::MissenseNeedsCaseEvidence if high => Ok(None),
        Limit::MissenseNeedsCaseEvidence => Ok(Some(format!(
            "SF v3.3 footnote e: ACMG reports a missense variant of {gene} only with case \
             evidence of cardiac disease, which OwnGenome cannot see; check that before you \
             read this as a finding"
        ))),
    }
}

/// The clinical VCF read once: its records count and its HIGH-impact
/// records. An error is the note of a file that cannot be read.
#[derive(Debug, Clone)]
pub struct ClinicalVcf {
    pub records: usize,
    /// Keyed by `(chrom, pos, ref, alt)`; an error is the collector's note
    /// (a POS that is no integer on a HIGH-impact record, a bad floor).
    pub high: Result<IndexMap<Key, HighRecord>, String>,
    /// The `(chrom, pos, ref, alt)` of every record, HIGH-impact or not, so
    /// a ClinVar hit the file holds with a consequence that does not
    /// truncate is told apart from one it does not hold at all. Step 23's
    /// clinical VCF has a few hundred records.
    pub held: HashSet<Key>,
}

impl ClinicalVcf {
    /// One pass over the file, line by line: a whole-genome clinical VCF
    /// is never held in memory.
    pub fn read(path: &str) -> Result<ClinicalVcf, String> {
        Self::read_with_visibility(path, false)
    }

    pub(super) fn read_with_visibility(path: &str, hide: bool) -> Result<ClinicalVcf, String> {
        let mut genes = crate::secondary_findings::VcfGenes::default();
        let mut records = 0;
        let mut scan = HighScan::default();
        text::each_line(path, |l| {
            if hide && genes.hides(l) {
                return;
            }
            if !l.starts_with('#') {
                records += 1;
            }
            scan.line(l);
        })
        .map_err(|e| e.unreadable(path))?;
        let held = std::mem::take(&mut scan.held);
        Ok(ClinicalVcf {
            records,
            high: scan.finish(),
            held,
        })
    }
}

/// `csq_high_impact_genes`, fed one line at a time. The floors come from
/// the header (`clinical_call_floor`), which ends at the first line that
/// does not start with `##`.
#[derive(Default)]
struct HighScan {
    array: bool,
    header: Vec<String>,
    floor: Option<Result<ClinicalFloor, String>>,
    fmt: Option<Vec<String>>,
    out: IndexMap<Key, HighRecord>,
    err: Option<String>,
    held: HashSet<Key>,
}

impl HighScan {
    fn line(&mut self, line: &str) {
        if self.floor.is_none() {
            if line.starts_with("##") {
                self.array |= super::clinvar::array_source(line);
                self.header.push(line.to_owned());
            } else {
                self.floor = Some(ClinicalFloor::read(&std::mem::take(&mut self.header)));
            }
        }
        if !line.starts_with('#') {
            let f: Vec<&str> = line.splitn(6, '\t').collect();
            if let (Some(c), Some(Ok(p)), Some(r), Some(a)) = (
                f.first(),
                f.get(1).map(|p| crate::int(p)),
                f.get(3),
                f.get(4),
            ) {
                self.held
                    .insert(((*c).to_owned(), p, (*r).to_owned(), (*a).to_owned()));
            }
        }
        if self.err.is_some() {
            return;
        }
        if line.starts_with("##INFO=<ID=CSQ") {
            self.fmt = line.split_once("Format: ").and_then(|(_, f)| {
                let f = f.split('"').next().unwrap_or("");
                (!f.is_empty()).then(|| f.split('|').map(str::to_owned).collect())
            });
            return;
        }
        let Some(Ok(floor)) = &self.floor else { return };
        let Some(fm) = self.fmt.as_ref() else { return };
        if line.starts_with('#')
            || !fm.iter().any(|c| c == "IMPACT")
            || !fm.iter().any(|c| c == "SYMBOL")
        {
            return;
        }
        if let Err(e) = high_record(fm, line, floor, self.array, &mut self.out) {
            self.err = Some(e);
        }
    }

    fn finish(mut self) -> Result<IndexMap<Key, HighRecord>, String> {
        let floor = self
            .floor
            .take()
            .unwrap_or_else(|| ClinicalFloor::read(&self.header));
        floor?;
        match self.err {
            Some(e) => Err(e),
            None => Ok(self.out),
        }
    }
}

/// One data line of `csq_high_impact_genes`.
fn high_record(
    fm: &[String],
    line: &str,
    floor: &ClinicalFloor,
    array: bool,
    out: &mut IndexMap<Key, HighRecord>,
) -> Result<(), String> {
    let r: Vec<String> = line.split('\t').map(str::to_owned).collect();
    if r.len() < 8 {
        return Ok(());
    }
    let (cls, entries, freq) = csq_rank(fm, info_map(&r[7]).get("CSQ").copied().unwrap_or(""));
    let mut genes: IndexMap<String, String> = IndexMap::new();
    for e in entries.into_iter().filter(|e| e.impact == "HIGH") {
        genes.entry(e.gene).or_insert(e.consequence);
    }
    if genes.is_empty() {
        return Ok(());
    }
    let gt = text::gt_of(&r).to_owned();
    let (weak, mut why, gq, dp, ad) = if r.len() > 9 {
        call_check(&r[8], &r[9], floor)
    } else {
        (false, Vec::new(), None, None, None)
    };
    if array {
        why.push(og_clinvar::ARRAY_REVIEW.to_owned());
    }
    let pos = text::pos(&r)?;
    out.insert(
        (r[0].clone(), pos, r[3].clone(), r[4].clone()),
        HighRecord {
            genotype: gt,
            ps: gt_field(&r, "PS"),
            genes,
            transcript: cls,
            frequency: freq,
            weak,
            why,
            gq,
            dp,
            ad,
        },
    );
    Ok(())
}

/// A source of a candidate variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Kind {
    ClinVar,
    High,
    Sv,
}

impl Kind {
    fn source(self) -> &'static str {
        match self {
            Kind::ClinVar => "ClinVar",
            Kind::High => "HIGH impact",
            Kind::Sv => "AnnotSV",
        }
    }
}

/// Evidence and display fields for one candidate.
struct Cand {
    kind: Kind,
    gene: String,
    fields: IndexMap<String, Value>,
    key: Option<Key>,
    gq: Option<i128>,
    dp: Option<i128>,
    ad: Option<String>,
    floor: Floor,
    flagged: bool,
    gt: String,
    disease: Disease,
    recessive_condition: bool,
    apart: Option<String>,
}

impl Cand {
    fn held_only(&self) -> bool {
        matches!(
            (&self.apart, self.fields.get("call_evidence")),
            (Some(apart), Some(Value::Str(held))) if apart == held
        )
    }
}

/// `CHROM:POS:REF:ALT` joined by `|`, as step 06 writes `PGP_JOINED_FROM`.
/// `sf_structural`: step 05's class 4 and 5 SVs in genes whose rule allows
/// them, and the class 4 or 5 deletions over a gene's sv_regions. Comparable
/// common events are excluded. A partial match or uncertain population
/// evidence stays available for review.
fn sf_structural(
    inp: &DeletionInputs,
    rules: &IndexMap<String, Rule>,
) -> (Vec<Cand>, bool, Option<String>) {
    let rows = match &inp.annotsv {
        Err(e) => {
            return (
                Vec::new(),
                false,
                Some(format!("the AnnotSV table could not be read: {e}")),
            );
        }
        Ok(None) => return (Vec::new(), false, None),
        Ok(Some(rows)) => rows,
    };
    if rows.iter().any(|x| !x.common && x.filter_passed.is_none()) {
        return (
            Vec::new(),
            false,
            Some("Step 5's table lacks source filter or gene disruption evidence. Rerun step 5 with source VCF FILTER values and a readable transcript BED, then verify the checked table contains Source_filter and Disrupted_genes.".into()),
        );
    }
    let mut out = Vec::new();
    for x in rows {
        if x.common
            || !matches!(x.class(), "4" | "5")
            || x.filter_passed != Some(true)
            || !x.gt.as_deref().is_some_and(phase::has_alt)
        {
            continue;
        }
        let (chrom, span) = x.sv.split_once(':').unwrap_or((&x.sv, ""));
        let (a, b) = span.split_once('-').unwrap_or((span, ""));
        let chrom = if chrom.starts_with("chr") {
            chrom.to_owned()
        } else {
            format!("chr{chrom}")
        };
        let mut hits: IndexMap<String, Option<String>> = IndexMap::new();
        for g in x.disrupted_genes.iter().filter(|g| x.genes.contains(g)) {
            if rules.get(g).is_some_and(|r| r.sv_cn) {
                hits.insert(g.clone(), None);
            }
        }
        let sv_type = x.sv_type.as_deref().unwrap_or("None");
        let (an, bn) = (
            isdigit(a).then(|| crate::int(a).ok()).flatten(),
            isdigit(b).then(|| crate::int(b).ok()).flatten(),
        );
        for (g, rule) in rules {
            for (c, rs, re, name) in &rule.sv_regions {
                if let (Some(an), Some(bn)) = (an, bn)
                    && sv_type == "DEL"
                    && x.disrupted_genes.iter().any(|gene| gene == "EPCAM")
                    && *c == chrom
                    && an <= *re
                    && bn >= *rs
                    && !hits.contains_key(g)
                {
                    hits.insert(g.clone(), Some(name.clone()));
                }
            }
        }
        hits.sort_keys();
        for (g, via) in hits {
            let mut f = IndexMap::new();
            f.insert("gene".into(), Value::Str(g.clone()));
            f.insert(
                "variant".into(),
                Value::Str(format!("{sv_type} {chrom}:{a}-{b}")),
            );
            f.insert("acmg_class".into(), Value::Str(x.class().to_owned()));
            f.insert("caller".into(), opt_s(x.caller.as_deref()));
            f.insert("support".into(), opt_int(x.support));
            f.insert("via".into(), opt_s(via.as_deref()));
            if let Some(depth) = &x.independent_depth {
                f.extend(depth.fields().map(|(key, value)| (key.to_owned(), value)));
            }
            let partial =
                x.gt.as_deref()
                    .and_then(|gt| Gt::parse(gt.as_bytes()))
                    .is_some_and(|gt| gt.is_partial());
            let apart = if partial {
                Some("The structural variant has a partial genotype. Confirm the genotype before interpreting it.".into())
            } else {
                match x.clinical_common.as_deref() {
                    Some("yes") => Some("A similar common structural variant overlaps this call. Confirm the breakpoints and coding effect before interpreting it.".into()),
                    Some("no") => None,
                    _ => Some("Population evidence for a comparable structural variant is incomplete. Review the breakpoints and coding effect.".into()),
                }
            };
            let apart = match (x.depth_review(), apart) {
                (Some(depth), Some(other)) => Some(format!("{depth} {other}")),
                (depth, other) => depth.or(other),
            };
            out.push(Cand {
                kind: Kind::Sv,
                gene: g,
                fields: f,
                key: None,
                gq: None,
                dp: None,
                ad: None,
                floor: Floor::default(),
                flagged: false,
                gt: String::new(),
                disease: Disease::default(),
                recessive_condition: false,
                apart,
            });
        }
    }
    (out, true, None)
}

/// The disease ACMG lists a gene for: its name (the `phenotype` column of
/// `assets/acmg_sf.tsv`) and the keys a ClinVar condition is matched by
/// (`phenotype_keys`): database ids such as `OMIM:171400`, Table 1's MIM
/// disorder numbers, and phrases looked for in ClinVar's condition names.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Phenotype {
    pub name: String,
    pub ids: Vec<String>,
    pub phrases: Vec<String>,
}

/// Database prefixes a key of `phenotype_keys` can be an id of.
const ID_PREFIXES: [&str; 4] = ["OMIM:", "MedGen:", "MONDO:", "Orphanet:"];

/// Condition names that ClinVar gives a whole panel of genes, not one
/// disease (normalized as [`words`] writes them). They say nothing for or
/// against the ACMG disease, so they never set the mark.
const PANEL_TERMS: [&str; 11] = [
    "not provided",
    "not specified",
    "see cases",
    "inborn genetic diseases",
    "hereditary cancer predisposing syndrome",
    "cardiovascular phenotype",
    "cardiac arrhythmia",
    "cardiomyopathy",
    "familial cardiomyopathy",
    "arrhythmogenic cardiomyopathy",
    "primary familial cardiomyopathy",
];

/// What follows the gene in ClinVar's name for every disease of one gene,
/// such as "RYR1-related disorder" (normalized as [`words`] writes them).
const UMBRELLA_TAILS: [&str; 5] = [
    "related disorder",
    "related disorders",
    "related condition",
    "related conditions",
    "related cancer predisposition",
];

/// Whether `name` only names `gene`, as "RYR1-related disorder" does on a
/// RYR1 hit. Like a panel term it says nothing for or against the ACMG
/// disease. Another gene's such name ("FBXO11-related disorders" on an
/// MSH6 hit) is not this.
fn umbrella(gene: &str, name: &str) -> bool {
    let (g, n) = (words(gene), words(name));
    !g.is_empty()
        && n.strip_prefix(g.as_str())
            .and_then(|tail| tail.strip_prefix(' '))
            .is_some_and(|tail| UMBRELLA_TAILS.contains(&tail))
}

/// A name as the matching reads it: lower case, and every run of
/// characters other than letters and digits one space.
pub fn words(s: &str) -> String {
    s.to_lowercase()
        .split(|c: char| !c.is_alphanumeric())
        .filter(|w| !w.is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}

/// Whether the label names a disease rather than a placeholder or panel term.
pub fn explicit_disease_name(gene: &str, name: &str) -> bool {
    let normalized = words(name);
    !normalized.is_empty() && !PANEL_TERMS.contains(&normalized.as_str()) && !umbrella(gene, name)
}

pub(super) fn explicit_disease(gene: &str, condition: &Condition) -> bool {
    !condition.placeholder() && explicit_disease_name(gene, &condition.name)
}

/// ClinVar sometimes qualifies a MONDO identifier with an extra namespace.
fn disease_id(id: &str) -> &str {
    id.strip_prefix("MONDO:MONDO:")
        .map_or(id, |_| &id["MONDO:".len()..])
}

/// ClinGen SF v3.3 lists a recessive condition as well as a dominant one
/// for these genes. A call restricted to the recessive condition needs two
/// alleles. Keep an independently matched dominant condition eligible.
fn recessive_condition(gene: &str, phenotype: &Phenotype, conditions: &[Condition]) -> bool {
    let (ids, phrases): (&[&str], &[&str]) = match gene {
        "KCNQ1" => (
            &["MONDO:0002441", "OMIM:220400"],
            &["jervell and lange nielsen syndrome"],
        ),
        "MLH1" | "MSH2" | "MSH6" | "PMS2" => (
            &[
                "MONDO:0010159",
                "OMIM:276300",
                "OMIM:619096",
                "OMIM:619097",
                "OMIM:619101",
            ],
            &[
                "mismatch repair cancer syndrome",
                "constitutional mismatch repair deficiency",
                "cmmrd",
            ],
        ),
        _ => return false,
    };
    let is_recessive = |c: &Condition| {
        c.ids.iter().any(|id| ids.contains(&disease_id(id)))
            || matches_phrase(&words(&c.name), phrases.iter().copied())
    };
    let mut supported = conditions.iter().filter(|c| phenotype.matches(c));
    supported
        .next()
        .is_some_and(|first| is_recessive(first) && supported.all(is_recessive))
}

fn matches_phrase<'a>(name: &str, phrases: impl Iterator<Item = &'a str>) -> bool {
    phrases.into_iter().any(|p| {
        name.match_indices(p)
            .any(|(i, _)| i == 0 || name.as_bytes()[i - 1] == b' ')
    })
}

impl Phenotype {
    /// Reads one row's two cells; `None` when the row has no keys (an
    /// `acmg_sf.tsv` without the columns, or a `.` cell).
    fn of(name: Option<&str>, keys: Option<&str>) -> Option<Phenotype> {
        let mut p = Phenotype {
            name: name
                .filter(|n| !matches!(*n, "" | "."))
                .unwrap_or("")
                .to_owned(),
            ..Phenotype::default()
        };
        for k in keys.unwrap_or("").split(';').map(str::trim) {
            if k.is_empty() || k == "." {
                continue;
            }
            if ID_PREFIXES.iter().any(|p| k.starts_with(p)) {
                p.ids.push(k.to_owned());
            } else {
                p.phrases.push(words(k));
            }
        }
        (!p.ids.is_empty() || !p.phrases.is_empty()).then_some(p)
    }

    /// Whether ClinVar's condition is this disease: one of its ids is a key,
    /// or a key phrase starts a word of its name ("multiple endocrine
    /// neoplasia type 2" is in "multiple endocrine neoplasia type 2a").
    pub fn matches(&self, c: &Condition) -> bool {
        c.ids
            .iter()
            .any(|id| self.ids.iter().any(|key| disease_id(key) == disease_id(id)))
            || self.matches_name(&c.name)
    }

    /// Whether a condition label matches one of this phenotype's configured phrases.
    pub fn matches_name(&self, name: &str) -> bool {
        matches_phrase(&words(name), self.phrases.iter().map(String::as_str))
    }

    /// The mark on a hit of `gene`: every condition ClinVar names for the
    /// allele is another disease. A placeholder, a panel term or a name
    /// that only names `gene` counts neither way, so a hit whose only
    /// condition is "not provided", "Hereditary cancer-predisposing
    /// syndrome" or "RYR1-related disorder" (on RYR1) is not marked. A
    /// condition with ids and no name never sets the mark, but its ids can
    /// still be the ACMG disease.
    pub fn other_disease(&self, gene: &str, conditions: &[Condition]) -> bool {
        conditions.iter().any(|c| explicit_disease(gene, c))
            && !conditions.iter().any(|c| self.matches(c))
    }

    /// The VCF class is aggregated for the variant, with no class attached
    /// to individual conditions. Use the existing phenotype keys and shared
    /// condition IDs so known synonyms do not look like competing diseases.
    fn ryr1_aggregate_review(&self, conditions: &[Condition]) -> Option<String> {
        const GENE: &str = "RYR1";
        let matched: Vec<_> = conditions.iter().filter(|c| self.matches(c)).collect();
        if matched.is_empty() {
            // RYR1 also causes myopathies. An umbrella condition alone provides
            // insufficient evidence for an ACMG malignant hyperthermia result.
            return (!conditions.iter().any(|c| explicit_disease(GENE, c)))
                .then(|| format!(
                    "ClinVar's aggregate classification lacks a specific condition for {}. Check the condition-specific classification.",
                    self.name
                ));
        }
        let competing: Vec<_> = conditions
            .iter()
            .filter(|c| {
                explicit_disease(GENE, c)
                    && !self.matches(c)
                    && !matched
                        .iter()
                        .any(|target| c.ids.iter().any(|id| target.ids.contains(id)))
            })
            .map(|c| c.name.as_str())
            .collect();
        (!competing.is_empty()).then(|| {
            format!(
                "ClinVar also lists {}. Check the condition-specific classification for {} because the VCF class is aggregated across conditions.",
                competing.join(" / "),
                self.name
            )
        })
    }
}

/// `{gene: phenotype}` of `acmg_sf.tsv`: the genes whose row has keys.
pub fn phenotypes(assets: &str) -> Result<HashMap<String, Phenotype>, String> {
    let mut out = HashMap::new();
    for r in asset_rows(assets, "acmg_sf.tsv")? {
        let cell = |k: &str| r.get(k).flatten();
        if let (Some(g), Some(p)) = (
            cell("gene"),
            Phenotype::of(cell("phenotype"), cell("phenotype_keys")),
        ) {
            out.insert(g.to_owned(), p);
        }
    }
    Ok(out)
}

/// What the ACMG tier reads.
pub struct Inputs<'a> {
    pub assets: &'a str,
    /// Step 06's floor and hits, or the note of a hits VCF that cannot be
    /// read; `None` without one.
    pub hits: Option<&'a Result<HitRecords, String>>,
    /// The clinical VCF, or its note; `None` without one.
    pub clinical: Option<&'a Result<ClinicalVcf, String>>,
    pub deletions: &'a DeletionInputs,
}

/// `acmg_sf_or_note`: the tier, or `Ok` of the unavailable form when a
/// list or an input cannot be read. An `Err` is the collector's note of the
/// whole clinical section.
pub fn acmg_sf(i: &Inputs) -> Result<Value, String> {
    acmg_sf_with_context(i, &Context::default())
}

pub(super) fn acmg_sf_with_context(i: &Inputs, context: &Context) -> Result<Value, String> {
    match tier(i, context)? {
        Ok(v) => Ok(v),
        Err(why) => Ok(obj([
            ("version", Value::Str(ACMG_SF_VERSION.into())),
            ("unavailable", Value::Str(why)),
            ("clinvar_hits", Value::Array(Vec::new())),
            ("high_impact", Value::Array(Vec::new())),
            ("structural", Value::Array(Vec::new())),
            ("not_reported", Value::Array(Vec::new())),
        ])),
    }
}

/// `acmg_sf_tier`: the outer error is the section's note, the inner one
/// the reason the tier is unavailable.
fn tier(i: &Inputs, context: &Context) -> Result<Result<Value, String>, String> {
    let rules = match acmg_sf_rules(i.assets) {
        Ok(r) => r,
        Err(e) => return Ok(Err(e)),
    };
    // The list was read just above, so its phenotypes read too.
    let pheno = phenotypes(i.assets).unwrap_or_default();
    let mut clinvar: Vec<Cand> = Vec::new();
    let mut unverified = HashMap::new();
    if let Some(h) = i.hits {
        let (floor, recs) = match h {
            Ok(x) => x,
            Err(e) => return Ok(Err(e.clone())),
        };
        for r in recs {
            let row = Hit::parse(r, *floor)?;
            if let Some(reason) = row.call_evidence {
                unverified.insert(row.key(), reason);
            }
            let info = info_map(&r[7]);
            if !info.get("CLNSIG").is_some_and(|significance| {
                significance
                    .split('|')
                    .any(|class| og_clinvar::conflicting::plp_class(class.as_bytes()))
            }) {
                continue;
            }
            let gt = text::gt_of(r).to_owned();
            for g in row.gene.split(',') {
                if !rules.contains_key(g) {
                    continue;
                }
                let mut f = IndexMap::new();
                f.insert("gene".into(), Value::Str(g.to_owned()));
                f.insert("variant".into(), Value::Str(row.variant()));
                f.insert("significance".into(), Value::Str(row.significance.clone()));
                f.insert("stars".into(), Value::Int(row.stars.into()));
                f.insert("low_confidence".into(), Value::Bool(row.low_confidence));
                if let Some(reason) = row.call_evidence {
                    f.insert("call_evidence".into(), Value::Str(reason.to_owned()));
                }
                if row.combined_allele != "." {
                    f.insert(
                        "combined_allele".into(),
                        Value::Str(row.combined_allele.clone()),
                    );
                }
                // The condition ClinVar names, and whether it is another
                // disease than the one ACMG lists the gene for: GENEINFO
                // alone would put a RET Hirschsprung hit in the MEN2 slot.
                // The card keeps such evidence outside its reported hits.
                let phenotype = pheno.get(g);
                let conditions = row.conditions.as_deref().unwrap_or_default();
                if row.conditions.is_some() {
                    for (k, v) in condition_fields(conditions) {
                        f.insert(k.into(), v);
                    }
                    if let Some(p) = phenotype {
                        f.insert("acmg_phenotype".into(), Value::Str(p.name.clone()));
                        f.insert(
                            "condition_not_acmg".into(),
                            Value::Bool(p.other_disease(g, conditions)),
                        );
                    }
                }
                // An aggregate RYR1 P/LP class can reflect myopathy even
                // when the same allele is VUS for malignant hyperthermia.
                let review = phenotype
                    .filter(|_| g == "RYR1")
                    .and_then(|p| p.ryr1_aggregate_review(conditions));
                if let Some(reason) = &review {
                    f.insert("rule_condition".into(), Value::Str(reason.clone()));
                }
                clinvar.push(Cand {
                    kind: Kind::ClinVar,
                    gene: g.to_owned(),
                    fields: f,
                    key: Some(row.key()),
                    gq: row.gq,
                    dp: row.dp,
                    ad: gt_field(r, "AD"),
                    floor: *floor,
                    flagged: false,
                    gt: gt.clone(),
                    disease: phenotype.map_or_else(Disease::default, |p| {
                        Disease::of(g, conditions, |c| p.matches(c))
                    }),
                    recessive_condition: phenotype
                        .is_some_and(|p| recessive_condition(g, p, conditions)),
                    apart: review.or_else(|| row.call_evidence.map(str::to_owned)),
                });
            }
        }
    }
    let mut high: Vec<Cand> = Vec::new();
    if let Some(c) = i.clinical {
        let c = match c {
            Ok(c) => c,
            Err(e) => return Ok(Err(e.clone())),
        };
        let mut recs: Vec<(&Key, &HighRecord)> =
            c.high.as_ref().map_err(Clone::clone)?.iter().collect();
        recs.sort_by(|a, b| a.0.cmp(b.0));
        for ((ch, pos, r, a), x) in recs {
            if x.frequency == "common" {
                continue;
            }
            let mut genes: Vec<(&String, &String)> = x.genes.iter().collect();
            genes.sort();
            for (g, cons) in genes {
                if !rules.contains_key(g) {
                    continue;
                }
                let mut f = IndexMap::new();
                f.insert("gene".into(), Value::Str(g.clone()));
                f.insert("variant".into(), Value::Str(format!("{ch}:{pos} {r}>{a}")));
                f.insert("consequence".into(), Value::Str(cons.clone()));
                f.insert("transcript".into(), Value::Str(x.transcript.into()));
                f.insert("frequency".into(), Value::Str(x.frequency.into()));
                f.insert(
                    "frequency_unknown".into(),
                    Value::Bool(x.frequency != "rare"),
                );
                f.insert("weak_call".into(), Value::Bool(x.weak));
                let key = (ch.clone(), *pos, r.clone(), a.clone());
                let unverified = x.call_evidence().map(|reason| {
                    if reason == og_clinvar::ARRAY_REVIEW {
                        reason
                    } else {
                        unverified.get(&key).copied().unwrap_or(reason)
                    }
                });
                if let Some(reason) = unverified {
                    f.insert("call_evidence".into(), Value::Str(reason.to_owned()));
                }
                if x.partial_genotype() {
                    f.insert("partial_genotype".into(), Value::Bool(true));
                }
                if x.unverified() {
                    f.insert("call_unverified".into(), Value::Bool(true));
                }
                f.insert(
                    "call_note".into(),
                    if x.why.is_empty() {
                        Value::Null
                    } else {
                        Value::Str(x.why.join("; "))
                    },
                );
                f.insert("gq".into(), opt_int(x.gq));
                f.insert("dp".into(), opt_int(x.dp));
                f.insert("ad".into(), opt_s(x.ad.as_deref()));
                high.push(Cand {
                    kind: Kind::High,
                    gene: g.clone(),
                    fields: f,
                    key: Some(key),
                    gq: x.gq,
                    dp: x.dp,
                    ad: x.ad.clone(),
                    floor: Floor::default(),
                    flagged: x.weak,
                    gt: x.genotype.clone(),
                    disease: Disease::default(),
                    recessive_condition: false,
                    apart: unverified.map(str::to_owned),
                });
            }
        }
    }
    // Each gene's mechanism and footnote: a HIGH-impact call in a gene where
    // loss of function is not the disease mechanism, or a TTN variant that
    // is no truncating one in the exons with high PSI, is listed apart and
    // counts nothing. A ClinVar hit reads its consequence from its record
    // in the clinical VCF.
    let clinical_vcf = match i.clinical {
        Some(Ok(c)) if c.high.is_ok() => Some(c),
        _ => None,
    };
    let clinical_high = clinical_vcf.and_then(|c| c.high.as_ref().ok());
    // A held call still gets its gene rule's review condition.
    for x in clinvar
        .iter_mut()
        .chain(high.iter_mut())
        .filter(|x| x.apart.is_none() || x.held_only())
    {
        let Some(k) = &x.key else { continue };
        let is_high = x.kind == Kind::High;
        let consequence = if is_high {
            match x.fields.get("consequence") {
                Some(Value::Str(s)) => Some(s.clone()),
                _ => None,
            }
        } else {
            clinical_high
                .and_then(|h| h.get(k))
                .and_then(|r| r.genes.get(&x.gene))
                .cloned()
        };
        let held = if is_high {
            Some(true)
        } else {
            clinical_vcf.map(|c| c.held.contains(k))
        };
        match gate(
            &x.gene,
            &rules[&x.gene],
            k,
            is_high,
            consequence.as_deref(),
            held,
        ) {
            Err(why) => x.apart = Some(why),
            Ok(Some(condition)) => {
                x.fields
                    .insert("rule_condition".into(), Value::Str(condition.clone()));
                x.apart = Some(condition);
            }
            Ok(None) => {}
        }
    }
    for x in clinvar.iter_mut().chain(high.iter_mut()) {
        if let Some(s) = x.key.as_ref().and_then(|k| rules[&x.gene].severity.get(k))
            && let Some(kind @ ("hypomorph" | "pseudodeficiency")) = s.kind.as_deref()
        {
            x.fields
                .insert("severity".into(), Value::Str(kind.to_owned()));
            x.apart = Some(format!("{}: {kind} allele", s.name));
        }
    }
    let (svs, sv_checked, sv_note) = sf_structural(i.deletions, &rules);

    let (evidence, _, _) = locus_records(i.deletions);
    let combined = i
        .hits
        .and_then(|h| h.as_ref().ok())
        .map_or_else(phase::CombinedAlleles::default, |(_, hits)| {
            phase::CombinedAlleles::from_hits(hits)
        });
    let mut by_gene = IndexMap::<(&str, bool), Vec<usize>>::new();
    let mut held_alternates = HashMap::<&str, Vec<&Key>>::new();
    for (i, x) in clinvar.iter().enumerate() {
        by_gene
            .entry((&x.gene, x.recessive_condition))
            .or_default()
            .push(i);
        if x.held_only()
            && !x.disease.mismatch
            && phase::has_alt(&x.gt)
            && let Some(key) = &x.key
            && !rules[&x.gene].severity.contains_key(key)
        {
            held_alternates.entry(&x.gene).or_default().push(key);
        }
    }
    let mut rows = Vec::new();
    for ((gene, recessive), indexes) in by_gene {
        let rule = &rules[gene];
        let mode = match (rule.report_if.as_str(), recessive) {
            ("hom_variant", _) => PhaseRule::SpecificHomozygous,
            ("biallelic", _) | (_, true) => PhaseRule::Recessive,
            ("hemizygous", _) => PhaseRule::Hemizygous,
            _ => PhaseRule::Single,
        };
        let calls: Vec<_> = indexes
            .iter()
            .map(|&i| {
                let x = &clinvar[i];
                let key = x.key.as_ref().expect("small candidate");
                Call {
                    key,
                    gt: &x.gt,
                    quality: Quality {
                        gq: x.gq,
                        dp: x.dp,
                        ad: x.ad.as_deref(),
                        floor: x.floor,
                        flagged: x.flagged,
                    },
                    disease: &x.disease,
                    excluded: x.apart.is_some() || rule.severity.contains_key(key),
                    specific: rule.variants.contains_key(key),
                    predicted: false,
                }
            })
            .collect();
        let mut result = phase::evaluate(gene, &calls, &evidence, context, mode, &combined);
        if mode == PhaseRule::Recessive
            && let Some(held) = held_alternates.get(gene)
        {
            for (call, row) in calls.iter().zip(&mut result.rows) {
                if !call.excluded
                    && !call.disease.mismatch
                    && row.genotype == Genotype::Het
                    && !matches!(row.decision, Some(Decision::Definitive(_)))
                    && held.iter().any(|key| {
                        !same_allele(key, call.key) && !combined.shares_call_sequence(key, call.key)
                    })
                {
                    row.decision = Some(Decision::Unclear);
                    row.report = false;
                }
            }
        }
        rows.extend(indexes.into_iter().zip(result.rows));
    }
    rows.sort_by_key(|(i, _)| *i);
    let mut clinvar_rows = Vec::new();
    let mut high_rows = Vec::new();
    let mut sv_rows = Vec::new();
    let mut not_reported = Vec::new();
    for (x, (_, row)) in clinvar.into_iter().zip(rows) {
        let rule = &rules[&x.gene];
        let held_only = x.held_only();
        let mut f = x.fields;
        f.insert("genotype".into(), Value::Str(row.genotype.word().into()));
        if !f.contains_key("rule_condition")
            && !f.contains_key("call_evidence")
            && !f.contains_key("severity")
        {
            row.record(&mut f);
        }
        let rule_text = if x.recessive_condition {
            "P and LP (2 variants)"
        } else {
            &rule.table_text
        };
        if row.report {
            f.insert("rule".into(), Value::Str(rule_text.to_owned()));
            f.insert("rule_note".into(), opt_s(rule.note.as_deref()));
            f.insert("severity".into(), Value::Null);
            clinvar_rows.push(Value::Object(f));
        } else {
            // A condition mismatch names the row before a held call does; a
            // rule condition, a gate or a severity reason still comes first.
            let mismatch = f.get("condition_not_acmg") == Some(&Value::Bool(true));
            let apart = x.apart.filter(|_| !(held_only && mismatch));
            let reason = apart.unwrap_or_else(|| {
                if f.get("condition_not_acmg") == Some(&Value::Bool(true)) {
                    let condition = match f.get("clinvar_condition") {
                        Some(Value::Str(name)) => name.as_str(),
                        _ => "unspecified",
                    };
                    format!("ClinVar lists {condition}. Check whether the variant is P/LP for the ACMG-listed condition.")
                } else if row.genotype == Genotype::Reference {
                    format!("no alt copy called (GT {})", x.gt)
                } else {
                    row.decision.as_ref().map_or_else(
                        || format!("{} is reported for {rule_text}", x.gene),
                        |decision| decision.message().to_owned(),
                    )
                }
            });
            f.insert("source".into(), Value::Str(x.kind.source().into()));
            f.insert("reason".into(), Value::Str(reason));
            not_reported.push(Value::Object(f));
        }
    }
    // Keep predictions in the review list without using them as evidence
    // of a pathogenic allele, including in the tentative recessive pairs.
    for x in high {
        let mut f = x.fields;
        f.insert(
            "genotype".into(),
            Value::Str(
                String::from_utf8_lossy(&og_clinvar::zygosity(x.gt.as_bytes())).into_owned(),
            ),
        );
        let excluded = x.apart.or_else(|| {
            (!phase::has_alt(&x.gt)).then(|| format!("no alt copy called (GT {})", x.gt))
        });
        if let Some(why) = excluded {
            f.insert("source".into(), Value::Str(Kind::High.source().into()));
            f.insert("reason".into(), Value::Str(why));
            not_reported.push(Value::Object(f));
            continue;
        }
        if rules[&x.gene].lof == Lof::Mark {
            f.insert("mechanism_note".into(), Value::Str(format!(
                "{}: disease is usually caused by missense variants, so loss of function is a less certain cause; confirm with clinical testing",
                x.gene
            )));
        }
        high_rows.push(Value::Object(f));
    }
    for x in svs {
        let rule = &rules[&x.gene];
        let mut f = x.fields;
        if let Some(reason) = x.apart {
            f.insert("source".into(), Value::Str(Kind::Sv.source().into()));
            f.insert("reason".into(), Value::Str(reason.clone()));
            f.insert("rule_condition".into(), Value::Str(reason));
            not_reported.push(Value::Object(f));
            continue;
        }
        f.insert("rule".into(), Value::Str(rule.table_text.clone()));
        f.insert("rule_note".into(), opt_s(rule.note.as_deref()));
        f.insert("severity".into(), Value::Null);
        sv_rows.push(Value::Object(f));
    }
    let flag =
        |x: &Value, k: &str| matches!(x, Value::Object(m) if m.get(k) == Some(&Value::Bool(true)));
    let sure = high_rows
        .iter()
        .filter(|x| {
            !(flag(x, "weak_call")
                || flag(x, "frequency_unknown")
                || flag(x, "call_unverified")
                || flag(x, "partial_genotype"))
        })
        .count();
    let unverified = not_reported
        .iter()
        .filter(|x| flag(x, "call_unverified"))
        .count();
    let weak = high_rows.iter().filter(|x| flag(x, "weak_call")).count();
    let unknown = high_rows
        .iter()
        .filter(|x| flag(x, "frequency_unknown"))
        .count();
    // A HIGH-impact call with nothing to judge it by is counted apart, and
    // only a run that has one gets the count.
    let mut tail = vec![("high_impact_frequency_unknown", Value::Int(unknown as i128))];
    if unverified > 0 {
        tail.push(("high_impact_unverified", Value::Int(unverified as i128)));
    }
    let partial = high_rows
        .iter()
        .filter(|x| flag(x, "partial_genotype"))
        .count();
    if partial > 0 {
        tail.push(("high_impact_partial", Value::Int(partial as i128)));
    }
    Ok(Ok(obj([
        ("version", Value::Str(ACMG_SF_VERSION.into())),
        ("genes_on_list", Value::Int(rules.len() as i128)),
        ("rules", Value::Str("assets/acmg_sf.tsv".into())),
        ("clinvar_hits", Value::Array(clinvar_rows)),
        ("clinvar_checked", Value::Bool(i.hits.is_some())),
        ("high_impact", Value::Array(high_rows)),
        ("high_impact_checked", Value::Bool(i.clinical.is_some())),
        ("high_impact_rare", Value::Int(sure as i128)),
        ("high_impact_weak", Value::Int(weak as i128)),
    ]
    .into_iter()
    .chain(tail)
    .chain([
        ("structural", Value::Array(sv_rows)),
        ("structural_checked", Value::Bool(sv_checked)),
        ("structural_note", opt_s(sv_note.as_deref())),
        ("not_reported", Value::Array(not_reported)),
        ("two_hit_note", Value::Null),
    ]))))
}

#[cfg(test)]
mod tests {
    use super::*;

    const SF_CASE_ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

    /// A supported P/LP call with only the supplied ClinVar condition.
    /// The collector receives a verified normalized allele.
    fn sf_case(
        assets: &str,
        gene: &str,
        condition: &str,
        id: Option<&str>,
        homozygous: bool,
        gt_override: Option<&str>,
    ) -> Value {
        let rules = acmg_sf_rules(assets).unwrap();
        let rule = &rules[gene];
        let (gt, ad, copies) = if homozygous
            || matches!(
                rule.report_if.as_str(),
                "biallelic" | "hom_variant" | "hemizygous"
            ) {
            ("1/1", "0,35", 2)
        } else {
            ("0/1", "17,18", 1)
        };
        let gt = gt_override.unwrap_or(gt);
        let key = match gene {
            "HFE" => rule
                .variants
                .first()
                .expect("specific HFE allele")
                .0
                .clone(),
            "TTN" => {
                let Limit::TruncatingIn { regions, .. } = &rule.limit else {
                    panic!("TTN truncating region missing");
                };
                let (chrom, start, _) = &regions[0];
                (chrom.clone(), start + 10, "C".into(), "T".into())
            }
            "GLA" | "OTC" | "ABCD1" => ("chrX".into(), 20_000_000, "C".into(), "T".into()),
            _ => ("chr1".into(), 1_000_000, "C".into(), "T".into()),
        };
        let (chrom, pos, reference, alt) = &key;
        let name = condition.replace(' ', "_");
        let mut info = format!(
            "GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN={name}"
        );
        if let Some(id) = id {
            info.push_str(";CLNDISDB=");
            info.push_str(id);
        }
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            vec![vec![
                chrom.clone(),
                pos.to_string(),
                ".".into(),
                reference.clone(),
                alt.clone(),
                ".".into(),
                "PASS".into(),
                info,
                "GT:GQ:DP:AD".into(),
                format!("{gt}:60:35:{ad}"),
            ]],
        ));
        let clinical = matches!(gene, "TTN" | "LMNA").then(|| {
            let mut record = rec(gt, Some(60), Some(35), Some(ad));
            record.genes.insert(gene.into(), "stop_gained".into());
            Ok(ClinicalVcf {
                records: 1,
                high: Ok(IndexMap::from([(key.clone(), record)])),
                held: HashSet::from([key.clone()]),
            })
        });
        let mut context = Context::production(assets);
        context.copies = (Some(2.0), Some(0.0));
        let normalized = (
            chrom.strip_prefix("chr").unwrap_or(chrom).to_owned(),
            *pos,
            reference.clone(),
            alt.clone(),
        );
        context.source = phase::SourceSites::Verified([(normalized, copies)].into_iter().collect());
        acmg_sf_with_context(
            &Inputs {
                assets,
                hits: Some(&hits),
                clinical: clinical.as_ref(),
                deletions: &DeletionInputs {
                    annotsv: Ok(None),
                    step35: Ok(None),
                },
            },
            &context,
        )
        .unwrap()
    }

    fn qualifying_sf_row(gene: &str, condition: &str, id: Option<&str>) -> Value {
        reported_sf_row(gene, condition, id, false)
    }

    fn reported_sf_row(gene: &str, condition: &str, id: Option<&str>, homozygous: bool) -> Value {
        reported_sf_row_with_gt(gene, condition, id, homozygous, None)
    }

    fn reported_sf_row_with_gt(
        gene: &str,
        condition: &str,
        id: Option<&str>,
        homozygous: bool,
        gt_override: Option<&str>,
    ) -> Value {
        let summary = sf_case(SF_CASE_ASSETS, gene, condition, id, homozygous, gt_override);
        let Value::Object(fields) = &summary else {
            panic!("{gene}: {summary:?}");
        };
        let Some(Value::Array(reported)) = fields.get("clinvar_hits") else {
            panic!("{gene}: {summary:?}");
        };
        assert_eq!(
            reported.len(),
            1,
            "{gene}, {condition}, {id:?}: {summary:?}"
        );
        let Value::Object(row) = &reported[0] else {
            panic!("{gene}: {reported:?}");
        };
        assert_eq!(row.get("gene"), Some(&Value::Str(gene.into())));
        assert_ne!(row.get("condition_not_acmg"), Some(&Value::Bool(true)));
        reported[0].clone()
    }

    #[test]
    fn hfe_specific_homozygote_has_the_same_witness_when_phased() {
        let report = |gt| {
            reported_sf_row_with_gt(
                "HFE",
                "HFE-related hemochromatosis",
                Some("OMIM:235200"),
                false,
                Some(gt),
            )
        };
        let unphased = report("1/1");
        let phased = report("1|1");
        assert_eq!(unphased, phased);
        assert!(matches!(
            phase::interpretation(&phased),
            Some((phase::TWO, _))
        ));
    }

    #[test]
    fn every_acmg_sf_v3_3_table_one_disorder_can_report() {
        // MIM disorder identifiers from ACMG SF v3.3 Table 1 (PMID 40568962).
        // Keep these expectations independent of the asset edited by the pipeline.
        let table = "
            APC:175100 RET:155240,171400,162300 BRCA1:604370 BRCA2:612555 PALB2:114480
            SDHD:168000 SDHAF2:601650 SDHC:605373 SDHB:115310 MAX:171300 TMEM127:171300
            BMPR1A:174900 SMAD4:175050 TP53:151623 MLH1:609310 MSH2:120435 MSH6:614350
            PMS2:614337 MEN1:131100 MUTYH:608456 NF2:101000 STK11:175200 PTEN:158350
            RB1:180200 TSC1:191100 TSC2:613254 VHL:193300 WT1:194070
            FBN1:154700 TGFBR1:609192 TGFBR2:610168 SMAD3:613795 ACTA2:611788 MYH11:132900
            PKP2:609040 DSP:607450 DSC2:610476 TMEM43:604400 DSG2:610193
            RYR2:604772 CASQ2:611938 TRDN:615441
            TNNT2:601494 LMNA:115200 FLNC:617047 TTN:604145 BAG3:613881 DES:604765
            RBM20:613172 TNNC1:611879 PLN:609909 COL3A1:130050 LDLR:143890 APOB:144010
            PCSK9:603776 MYH7:192600 MYBPC3:115197 TNNI3:613690 TPM1:115196 MYL3:608751
            ACTC1:612098 PRKAG2:600858 MYL2:608758 KCNQ1:192500 KCNH2:613688
            SCN5A:603830,601144 CALM1:616247 CALM2:616249 CALM3:618782
            BTD:253260 CYP27A1:213700 GLA:301500 HFE:235200 OTC:311250 GAA:232300
            ABCD1:300100 ACVRL1:600376 ENG:187300 TTR:105210 RYR1:145600 CACNA1S:601887
            HNF1A:600496 RPE65:204100,613794 ATP7B:277900
        ";
        let phenotypes = phenotypes(SF_CASE_ASSETS).unwrap();
        let rules = acmg_sf_rules(SF_CASE_ASSETS).unwrap();
        let mut seen = HashSet::new();
        for entry in table.split_whitespace() {
            let (gene, ids) = entry.split_once(':').unwrap();
            assert!(seen.insert(gene), "{gene} occurs twice in the test table");
            let phenotype = &phenotypes[gene];
            for disorder in ids.split(',') {
                let id = format!("OMIM:{disorder}");
                assert!(phenotype.ids.contains(&id), "{gene} must recognize {id}");
                qualifying_sf_row(gene, &phenotype.name, Some(&id));
            }
        }
        assert_eq!(seen.len(), 84);
        assert_eq!(seen.len(), rules.len());
        assert!(rules.keys().all(|gene| seen.contains(gene.as_str())));
    }

    #[test]
    fn every_clingen_sf_v3_3_reportable_pair_has_matching_keys_and_a_positive_witness() {
        let snapshot =
            include_str!("../../../../../tests/fixtures/acmg/clingen-sf-v3.3-reportable.tsv");
        let phenotypes = phenotypes(SF_CASE_ASSETS).unwrap();
        let rules = acmg_sf_rules(SF_CASE_ASSETS).unwrap();
        let mut lines = snapshot.lines().filter(|line| !line.starts_with('#'));
        assert_eq!(
            lines.next(),
            Some("gene\thgnc_id\tcondition\tmondo\tinheritance")
        );
        let mut pairs = HashSet::new();
        let mut genes = HashSet::new();
        for line in lines {
            let fields: Vec<_> = line.split('\t').collect();
            let [gene, _, condition, mondo, inheritance] = fields.as_slice() else {
                panic!("{line}")
            };
            assert!(pairs.insert((*gene, *mondo, *inheritance)), "{line}");
            genes.insert(*gene);
            let phenotype = &phenotypes[*gene];
            assert!(
                phenotype.matches(&Condition {
                    name: (*condition).to_owned(),
                    ids: Vec::new()
                }),
                "{line}: no name alias"
            );
            let biallelic = *inheritance == "AR";
            reported_sf_row(gene, condition, None, biallelic);
            for id in [(*mondo).to_owned(), format!("MONDO:{mondo}")] {
                assert!(
                    phenotype.matches(&Condition {
                        name: String::new(),
                        ids: vec![id.clone()]
                    }),
                    "{line}: no ID alias for {id}"
                );
                let row = reported_sf_row(gene, "", Some(&id), biallelic);
                if biallelic {
                    let (meaning, _) = phase::interpretation(&row)
                        .unwrap_or_else(|| panic!("{line}: no biallelic witness"));
                    assert_eq!(meaning, phase::TWO, "{line}");
                }
                // A label that independently misses the keys exercises the
                // disease veto through the MONDO alias rather than the name.
                reported_sf_row(gene, "alternate submitted label", Some(&id), biallelic);
            }
            if biallelic && rules[*gene].report_if == "any" {
                let rejected = sf_case(SF_CASE_ASSETS, gene, condition, Some(mondo), false, None);
                let Value::Object(fields) = rejected else {
                    panic!("{line}")
                };
                assert_eq!(
                    fields["clinvar_hits"],
                    Value::Array(Vec::new()),
                    "{line}: one allele is insufficient"
                );
            }
        }
        assert_eq!(pairs.len(), 104);
        assert_eq!(genes.len(), 81);
    }

    #[test]
    fn short_qt_and_smooth_muscle_dysfunction_fail_with_the_701_keys_restored() {
        let shipped = std::fs::read_to_string(format!("{SF_CASE_ASSETS}/acmg_sf.tsv")).unwrap();
        let mut reverted = String::new();
        for line in shipped.lines() {
            let (gene, _) = line.split_once('\t').unwrap_or_default();
            let exact = match gene {
                "KCNH2" => "OMIM:613688; long qt; romano ward",
                "ACTA2" => {
                    "OMIM:611788; aortic aneurysm; thoracic aortic; aortic dissection; aortopathy"
                }
                _ => "",
            };
            if exact.is_empty() {
                reverted.push_str(line);
            } else {
                let mut columns: Vec<_> = line.split('\t').collect();
                columns[12] = exact;
                reverted.push_str(&columns.join("\t"));
            }
            reverted.push('\n');
        }
        let dir = std::env::temp_dir().join(format!("og-sf-clingen-red-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("acmg_sf.tsv"), reverted).unwrap();
        std::fs::copy(
            format!("{SF_CASE_ASSETS}/par_grch38.bed"),
            dir.join("par_grch38.bed"),
        )
        .unwrap();
        let assets = dir.to_str().unwrap();
        for (gene, condition, id, omim, continuing, other) in [
            (
                "KCNH2",
                "Short QT syndrome 1",
                "MONDO:0000453",
                "OMIM:609620",
                "Long QT syndrome 2",
                "Brugada syndrome",
            ),
            (
                "ACTA2",
                "Multisystemic smooth muscle dysfunction syndrome",
                "MONDO:0013452",
                "OMIM:613834",
                "Familial thoracic aortic aneurysm and aortic dissection",
                "Moyamoya disease",
            ),
        ] {
            let previous = phenotypes(assets).unwrap();
            assert!(
                !previous[gene].matches(&Condition {
                    name: String::new(),
                    ids: vec![id.to_owned()]
                }),
                "{gene}: previous keys must miss {id}"
            );
            for (name, database_id) in [(condition, None), ("alternate submitted label", Some(id))]
            {
                let rejected = sf_case(assets, gene, name, database_id, false, None);
                assert!(
                    matches!(&rejected, Value::Object(f) if f["clinvar_hits"] == Value::Array(Vec::new())),
                    "{gene}: reverted keys must set the variant aside: {rejected:?}"
                );
                qualifying_sf_row(gene, name, database_id);
            }
            qualifying_sf_row(gene, "", Some(id));
            qualifying_sf_row(gene, "alternate submitted label", Some(omim));
            qualifying_sf_row(gene, continuing, None);
            let vetoed = sf_case(SF_CASE_ASSETS, gene, other, None, false, None);
            assert!(
                matches!(&vetoed, Value::Object(f) if f["clinvar_hits"] == Value::Array(Vec::new())),
                "{gene}: unrelated condition must remain in review"
            );
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn the_cardiac_footnote_phenotypes_can_report_by_name_alone() {
        // Table 1 footnotes b, c, d, g and h, including ClinVar's two
        // word orders for cardiomyopathy and CPVT.
        for (genes, aliases) in [
            (
                &["DSP", "MYH7", "SCN5A"][..],
                &["Dilated cardiomyopathy", "Cardiomyopathy, dilated"][..],
            ),
            (
                &["TRDN"][..],
                &["Long QT syndrome", "Triadin knockout syndrome"][..],
            ),
            (
                &["TNNT2", "FLNC", "PLN"][..],
                &[
                    "Hypertrophic cardiomyopathy",
                    "Cardiomyopathy, hypertrophic",
                ][..],
            ),
            (
                &["PLN"][..],
                &[
                    "Arrhythmogenic right ventricular cardiomyopathy",
                    "Cardiomyopathy, arrhythmogenic right ventricular",
                    "Arrhythmogenic right ventricular dysplasia",
                ][..],
            ),
            (
                &["CALM1", "CALM2", "CALM3"][..],
                &[
                    "Catecholaminergic polymorphic ventricular tachycardia",
                    "Ventricular tachycardia, catecholaminergic polymorphic",
                    "CPVT",
                ][..],
            ),
        ] {
            for gene in genes {
                for alias in aliases {
                    qualifying_sf_row(gene, alias, None);
                }
            }
        }

        qualifying_sf_row(
            "CALM1",
            "Catecholaminergic polymorphic ventricular tachycardia 4",
            None,
        );
        qualifying_sf_row(
            "CALM3",
            "Ventricular tachycardia, catecholaminergic polymorphic 6",
            None,
        );

        let row = qualifying_sf_row("TRDN", "Long QT syndrome", None);
        let (meaning, witness) = phase::interpretation(&row).expect("homozygous TRDN witness");
        assert_eq!(meaning, phase::TWO);
        assert_eq!(witness, ["chr1:1000000 C>T"]);
    }

    fn fmt(s: &str) -> Vec<String> {
        s.split('|').map(str::to_owned).collect()
    }

    #[test]
    fn mane_then_canonical_then_any() {
        let f = fmt("Allele|IMPACT|SYMBOL|Consequence|CANONICAL|MANE_SELECT|gnomADe_AF");
        let (c, e, q) = csq_rank(
            &f,
            "T|HIGH|A|stop_gained|YES||0.5,T|LOW|A|synonymous_variant||NM_1|0.001",
        );
        assert_eq!((c, q), ("MANE", "common"));
        assert_eq!(e.len(), 1);
        assert_eq!(e[0].impact, "LOW");
        let (c, _, q) = csq_rank(&f, "T|HIGH|A|stop_gained&splice|YES||");
        assert_eq!((c, q), ("CANONICAL", "unknown"));
        let f2 = fmt("Allele|IMPACT|SYMBOL|Consequence");
        let (c, e, q) = csq_rank(&f2, "T|HIGH|A|a&b");
        assert_eq!((c, q), ("ANY", "none"));
        assert_eq!(e[0].consequence, "a,b");
    }

    #[test]
    fn optional_phase_prefix_cannot_bypass_alt_read_check() {
        let floor = ClinicalFloor::default();
        let ordinary = call_check("GT:GQ:DP:AD", "0/1:60:30:29,1", &floor);
        let prefixed = call_check("GT:GQ:DP:AD", "/0|1:60:30:29,1", &floor);
        assert!(ordinary.0);
        assert_eq!(ordinary, prefixed);
    }

    #[test]
    fn the_genotype_check() {
        let f = ClinicalFloor::default();
        let (weak, why, gq, dp, ad) = call_check("GT:GQ:DP:AD", "0/1:20:30:25,5", &f);
        assert!(weak);
        assert_eq!(
            why,
            [
                "GQ 20 < 30",
                "alt reads 0.17 of the depth on a heterozygote"
            ]
        );
        assert_eq!((gq, dp, ad.as_deref()), (Some(20), Some(30), Some("25,5")));
        let (weak, why, ..) = call_check("GT:AD", "1|1:5,15", &f);
        assert!(weak);
        assert_eq!(why, ["alt reads 0.75 of the depth on a homozygous call"]);
        let (weak, ..) = call_check("GT:GQ:DP:AD", "0/1:40:30:15,15", &f);
        assert!(!weak);
    }

    #[test]
    fn a_condition_matches_by_id_or_by_a_phrase_at_a_word_start() {
        let p = Phenotype::of(
            Some("MEN2"),
            Some("OMIM:171400; multiple endocrine neoplasia type 2; men2"),
        )
        .unwrap();
        let c = |name: &str, ids: &[&str]| Condition {
            name: name.into(),
            ids: ids.iter().map(|s| (*s).to_owned()).collect(),
        };
        assert!(p.matches(&c("Multiple endocrine neoplasia, type 2a", &[])));
        assert!(p.matches(&c("MEN2B", &[])));
        assert!(p.matches(&c("Something else", &["OMIM:171400"])));
        assert!(!p.matches(&c("Hirschsprung disease 1", &["OMIM:142623"])));
        // A phrase inside a word is no match.
        assert!(!p.matches(&c("xmen2", &[])));
        let hd = [c(
            "Hirschsprung disease, susceptibility to, 1",
            &["OMIM:142623"],
        )];
        assert!(p.other_disease("RET", &hd));
        // A placeholder or a panel term counts neither way.
        assert!(!p.other_disease("RET", &[c("not provided", &[])]));
        assert!(!p.other_disease("RET", &[c("Hereditary cancer-predisposing syndrome", &[])]));
        assert!(!p.other_disease("RET", &[c("Cardiac arrhythmia", &[])]));
        assert!(p.other_disease("RET", &[hd[0].clone(), c("not provided", &[])]));
        // One condition of the ACMG disease is enough.
        assert!(!p.other_disease("RET", &[hd[0].clone(), c("MEN2A", &[])]));
        assert!(!p.other_disease("RET", &[]));
        // A name that only names the hit's own gene counts neither way;
        // another gene's such name, or a disease named after it, does.
        for own in [
            "RET-related disorder",
            "RET-related disorders",
            "RET related condition",
            "RET-related conditions",
            "RET-related cancer predisposition",
        ] {
            assert!(!p.other_disease("RET", &[c(own, &[])]), "{own}");
        }
        assert!(p.other_disease("RET", &[c("GLA-related disorder", &[])]));
        assert!(p.other_disease("RET", &[c("RET-related myopathy", &[])]));
        assert!(p.other_disease("RET", &[c("RET-related disorder", &[]), hd[0].clone()]));
        assert!(!umbrella("", "related disorder"));
        // A condition with ids and no name never sets the mark, and its ids
        // can still be the ACMG disease.
        assert!(!p.other_disease("RET", &[c("", &["OMIM:142623"])]));
        assert!(!p.other_disease("RET", &[hd[0].clone(), c("", &["OMIM:171400"])]));
        assert!(p.other_disease("RET", &[hd[0].clone(), c("", &["OMIM:1"])]));
        assert_eq!(Phenotype::of(Some("x"), Some(".")), None);
        assert_eq!(
            words("Ehlers-Danlos syndrome, type IV"),
            "ehlers danlos syndrome type iv"
        );
    }

    fn rec(gt: &str, gq: Option<i128>, dp: Option<i128>, ad: Option<&str>) -> HighRecord {
        HighRecord {
            genotype: gt.into(),
            ps: None,
            genes: IndexMap::new(),
            transcript: "MANE",
            frequency: "rare",
            weak: false,
            why: Vec::new(),
            gq,
            dp,
            ad: ad.map(str::to_owned),
        }
    }

    /// An allele-depth count alone leaves a clinical call unverified.
    #[test]
    fn a_call_with_nothing_to_judge_it_by_is_unverified() {
        assert!(rec("0/1", None, None, None).unverified());
        assert!(rec("0/1", None, None, Some(".")).unverified());
        assert!(rec("0/1", None, None, Some("0,0")).unverified());
        assert!(rec("1", None, None, Some("3,4")).unverified());
        assert!(!rec("0/1", Some(50), None, None).unverified());
        assert!(!rec("0/1", None, Some(30), None).unverified());
        assert!(rec("0|1", None, None, Some("15,15")).unverified());
        let mut w = rec("0/1", None, None, None);
        w.weak = true;
        assert!(w.unverified());
    }

    #[test]
    fn the_gate_of_a_gene_mechanism_and_footnote() {
        let rule = |lof, limit| Rule {
            report_if: "any".into(),
            variants: IndexMap::new(),
            sv_cn: false,
            sv_regions: Vec::new(),
            severity: IndexMap::new(),
            table_text: "All P and LP".into(),
            note: None,
            lof,
            limit,
        };
        let k = |chrom: &str, pos| (chrom.to_owned(), pos, "C".to_owned(), "T".to_owned());
        let no = rule(Lof::No, Limit::None);
        assert!(
            gate(
                "PCSK9",
                &no,
                &k("chr1", 5),
                true,
                Some("stop_gained"),
                Some(true)
            )
            .is_err()
        );
        assert_eq!(
            gate("PCSK9", &no, &k("chr1", 5), false, None, Some(false)),
            Ok(None)
        );
        let ttn = rule(
            Lof::Yes,
            Limit::TruncatingIn {
                regions: vec![("chr2".into(), 100, 200), ("chr2".into(), 300, 400)],
                name: "the TTN exons with PSI over 90%".into(),
            },
        );
        let stop = |pos| {
            gate(
                "TTN",
                &ttn,
                &k("chr2", pos),
                true,
                Some("stop_gained"),
                Some(true),
            )
        };
        // Each end of each region counts; the base beyond it does not.
        for pos in [100, 150, 200, 300, 400] {
            assert_eq!(stop(pos), Ok(None), "{pos}");
        }
        for pos in [99, 201, 250, 299, 401] {
            let e = stop(pos).unwrap_err();
            assert!(
                e.contains("outside") && e.contains("footnote f"),
                "{pos}: {e}"
            );
        }
        // A record counts by the bases its REF spans, not by its POS alone: a
        // frameshift deletion that starts 3 bp before a region and deletes
        // into it (its canonical splice site) counts; one whose REF ends a
        // base before the region does not.
        let del = |pos, r: &str| {
            gate(
                "TTN",
                &ttn,
                &("chr2".to_owned(), pos, r.to_owned(), "C".to_owned()),
                true,
                Some("frameshift_variant"),
                Some(true),
            )
        };
        assert_eq!(del(97, "CAAAAA"), Ok(None), "97 CAAAAA reaches 101");
        assert_eq!(del(97, "CAAA"), Ok(None), "97 CAAA reaches 100");
        assert!(del(97, "CAA").is_err(), "97 CAA ends at 99");
        assert_eq!(del(399, "CAAAAA"), Ok(None), "399 CAAAAA starts inside");
        assert!(del(401, "CAAAAA").is_err(), "401 starts past the end");
        assert_eq!(
            gate(
                "TTN",
                &ttn,
                &k("2", 150),
                true,
                Some("frameshift_variant"),
                Some(true)
            ),
            Ok(None)
        );
        assert!(
            gate(
                "TTN",
                &ttn,
                &k("chr3", 150),
                true,
                Some("stop_gained"),
                Some(true)
            )
            .is_err()
        );
        assert!(
            gate(
                "TTN",
                &ttn,
                &k("chr2", 150),
                true,
                Some("start_lost"),
                Some(true)
            )
            .is_err()
        );
        // A ClinVar hit: its record in the clinical VCF decides; a record
        // that does not truncate sets it apart, and a missing record leaves
        // a condition to check before the allele can meet the rule.
        let e = gate("TTN", &ttn, &k("chr2", 150), false, None, Some(true)).unwrap_err();
        assert!(e.contains("does not truncate"), "{e}");
        assert_eq!(
            gate(
                "TTN",
                &ttn,
                &k("chr2", 150),
                false,
                Some("stop_gained,splice_region_variant"),
                Some(true)
            ),
            Ok(None)
        );
        assert!(
            matches!(gate("TTN", &ttn, &k("chr2", 150), false, None, Some(false)), Ok(Some(c)) if c.contains("holds no record") && c.contains("not known"))
        );
        assert!(
            matches!(gate("TTN", &ttn, &k("chr2", 150), false, None, None), Ok(Some(c)) if c.contains("no clinical VCF") && c.contains("not known"))
        );
        // Outside the regions even a ClinVar hit with no record is apart.
        assert!(gate("TTN", &ttn, &k("chr2", 250), false, None, Some(false)).is_err());
        let lmna = rule(Lof::Yes, Limit::MissenseNeedsCaseEvidence);
        assert!(
            matches!(gate("LMNA", &lmna, &k("chr1", 1), false, None, Some(false)), Ok(Some(c)) if c.contains("footnote e"))
        );
        assert_eq!(
            gate(
                "LMNA",
                &lmna,
                &k("chr1", 1),
                false,
                Some("stop_gained"),
                Some(true)
            ),
            Ok(None)
        );
        assert_eq!(
            gate(
                "LMNA",
                &lmna,
                &k("chr1", 1),
                true,
                Some("start_lost"),
                Some(true)
            ),
            Ok(None)
        );
    }

    #[test]
    fn the_floors_of_the_header() {
        let l = |s: &str| vec![s.to_owned(), "#CHROM".to_owned()];
        let f = ClinicalFloor::read(&l(
            "##PGP_CALL_FLOOR=GQ=20,DP=5,HET_AB=0.25-0.75,HOM_AB=0.9",
        ))
        .unwrap();
        assert_eq!(f.call, Floor { gq: 20, dp: 5 });
        assert_eq!((f.het_ab, f.hom_ab), ((0.25, 0.75), 0.9));
        assert!(ClinicalFloor::read(&l("##PGP_CALL_FLOOR=HOM_AB=0..9")).is_err());
    }
}
