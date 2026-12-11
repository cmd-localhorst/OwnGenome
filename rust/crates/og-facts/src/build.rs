//! The facts document of one finished sample folder, from its stable
//! contract files (docs/output-contract.md): `summary.json`, the ClinVar hits
//! table, PharmCAT's report, and the calls VCF and gVCF it lists by hash.
//!
//! What goes in, and how each field is decided, is in docs/ownhealth.md. In
//! short: the ClinVar P/LP hits (as `acmg_sf`, `carrier` or
//! `monogenic_pathogenic`), the PGx calls with their CPIC and DPWG guidance,
//! the drug-relevant HLA alleles, the polygenic scores, APOE and Lp(a). A
//! section the run did not produce adds no fact; the coverage map says
//! `not_assessed` for what it would have covered.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Read;
use std::path::Path;

use og_summary::callability::{
    CALLABLE_SHARE, OwnerStatus, format_percent, has_callable_bases, load_summary,
};
use pycompat::json::{self, Value};

use crate::panels::{Carrier, Panels, Site};
use crate::rules::{MAX_TEXT, clean_text, drug_ok, fact_id, gene_ok, hex, sha256_hex, term_ok};
use crate::vrs::{self, Bases};
use og_summary::collect::{
    acmg::{Phenotype, explicit_disease_name},
    carrier::{condition_key, matches_condition},
    clinvar::names_dominant_condition,
    phase,
};
use og_summary::secondary_findings;

/// The genome the calls were made on, read for VRS normalisation.
pub trait Genome {
    /// The bases `[beg, end)` of `chrom`, 0-based.
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String>;
}

/// One chromosome of a [`Genome`] as VRS reads it.
struct On<'a> {
    genome: &'a mut dyn Genome,
    chrom: &'a str,
    len: u64,
}

impl Bases for On<'_> {
    fn chrom_len(&self) -> u64 {
        self.len
    }
    fn get(&mut self, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        let mut b = self.genome.get(self.chrom, beg, end)?;
        b.make_ascii_uppercase();
        Ok(b)
    }
}

/// The document and what was left out of it, one line each.
pub struct Built {
    pub doc: Value,
    pub warnings: Vec<String>,
}

/// The ACMG SF version the rules of `assets/acmg_sf.tsv` follow.
pub const ACMG_SF: &str = "acmg_sf_v3.3";

fn s(text: &str) -> Value {
    Value::Str(text.to_owned())
}

fn obj<const N: usize>(pairs: [(&str, Value); N]) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

/// Sets `key` on an object.
fn put(o: &mut Value, key: &str, v: Value) {
    if let Value::Object(m) = o {
        m.insert(key.to_owned(), v);
    }
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

fn text<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    match get(v, path) {
        Some(Value::Str(t)) => Some(t),
        _ => None,
    }
}

/// A number, also from a string ("76.9" in the PRS table).
fn number(v: Option<&Value>) -> Option<f64> {
    match v {
        Some(Value::Int(n)) => Some(*n as f64),
        Some(Value::Float(x)) if x.is_finite() => Some(*x),
        Some(Value::Str(t)) => t.trim().parse().ok().filter(|x: &f64| x.is_finite()),
        _ => None,
    }
}

fn int(v: Option<&Value>) -> Option<i128> {
    match v {
        Some(Value::Int(n)) => Some(*n),
        Some(Value::Str(t)) => t.trim().parse().ok(),
        _ => None,
    }
}

fn list<'a>(v: &'a Value, path: &[&str]) -> &'a [Value] {
    match get(v, path) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// The data of a section of summary.json when its state is `ok`.
fn section<'a>(summary: &'a Value, name: &str) -> Option<&'a Value> {
    let sec = get(summary, &["sections", name])?;
    (text(sec, &["state"]) == Some("ok")).then(|| get(sec, &["data"]))?
}

/// `2026-11-16 04:19 UTC` (summary.json) as `2026-11-16T04:19:00Z`.
pub fn iso_utc(t: &str) -> Option<String> {
    let t = t.trim().strip_suffix("UTC")?.trim();
    let (date, time) = t.split_once(' ')?;
    let ok = |p: &str, n: usize| p.len() == n && p.bytes().all(|b| b.is_ascii_digit());
    let d: Vec<&str> = date.split('-').collect();
    let h: Vec<&str> = time.split(':').collect();
    let date_ok = d.len() == 3 && ok(d[0], 4) && ok(d[1], 2) && ok(d[2], 2);
    let time_ok = (2..=3).contains(&h.len()) && h.iter().all(|p| ok(p, 2));
    (date_ok && time_ok).then(|| {
        let sec = h.get(2).copied().unwrap_or("00");
        format!("{date}T{}:{}:{sec}Z", h[0], h[1])
    })
}

/// sha256 and size of a file, read in 1 MiB pieces.
fn file_sha256(path: &Path) -> Result<(String, u64), String> {
    use sha2::{Digest, Sha256};
    let mut f = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut n = 0u64;
    loop {
        let k = f
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if k == 0 {
            break;
        }
        h.update(&buf[..k]);
        n += k as u64;
    }
    Ok((hex(&h.finalize()), n))
}

/// What the build needs to know as it goes.
struct Ctx<'a> {
    panels: &'a Panels,
    genome: &'a mut dyn Genome,
    facts: Vec<Value>,
    ids: HashSet<String>,
    warnings: Vec<String>,
    /// vcf_only: the run started from a VCF, so no read-level checks.
    vcf_only: bool,
    /// What a finding the build left out does to the coverage map: the
    /// gene (or `chrom:pos` locus) and a note naming the call.
    left_out: Vec<(String, String)>,
}

impl Ctx<'_> {
    fn push(&mut self, fact: Value) -> bool {
        let id = text(&fact, &["id"]).unwrap_or_default().to_owned();
        if !self.ids.insert(id) {
            return false;
        }
        self.facts.push(fact);
        true
    }

    fn warn(&mut self, w: String) {
        self.warnings.push(w);
    }

    /// A finding the file cannot hold: a warning, and its gene (or locus)
    /// is `partial` in the coverage map, so "no finding" never stands for
    /// a call that was made and left out.
    fn leave_out(&mut self, id: &str, call: &str, why: &str) {
        self.warn(format!("{call}: left out, {why}"));
        self.left_out.push((
            id.to_owned(),
            format!("{call} was left out of this file: {why}"),
        ));
    }

    /// The VRS identifier of `chrom:pos ref>alt` on GRCh38.
    fn vrs_id(&mut self, chrom: &str, pos: u64, ref_: &str, alt: &str) -> Result<String, String> {
        let Some((refget, len)) = self.panels.refget.get(chrom).cloned() else {
            return Err(format!("{chrom} is not a GRCh38 chromosome"));
        };
        let mut on = On {
            genome: &mut *self.genome,
            chrom,
            len,
        };
        let allele = vrs::normalize(&mut on, pos, ref_, alt)?;
        Ok(vrs::allele_id(&refget, &allele))
    }
}

/// The schema's `inheritance` for a table's value, when it has one.
fn inheritance(t: &str) -> Option<&'static str> {
    match t {
        "AD" => Some("AD"),
        "AR" => Some("AR"),
        "XL" | "XLR" | "XLD" => Some("XL"),
        "MT" => Some("MT"),
        _ => None,
    }
}

fn gt_of(zygosity: &str) -> Option<&'static str> {
    match zygosity {
        "het" => Some("0/1"),
        "hom" => Some("1/1"),
        "hemi" => Some("1"),
        _ => None,
    }
}

enum CarrierCondition<'a> {
    Matched(&'a str),
    Unspecified,
    Other,
}

/// Use a named panel condition when one matches. ClinVar can also list
/// related conditions for the same allele. An explicit dominant assertion
/// takes precedence over the recessive-carrier interpretation.
fn carrier_condition<'a>(
    panel: &Carrier,
    named: &'a str,
    phenotype: Option<&Phenotype>,
) -> CarrierCondition<'a> {
    if panel.inheritance == "AR" && names_dominant_condition(named) {
        return CarrierCondition::Other;
    }
    let mut result = CarrierCondition::Unspecified;
    for label in named.split(" / ").map(str::trim) {
        if matches_condition(&panel.span.gene, &panel.condition, label)
            || phenotype.is_some_and(|p| p.matches_name(label))
        {
            return CarrierCondition::Matched(label);
        }
        if explicit_disease_name(&panel.span.gene, label) {
            result = CarrierCondition::Other;
        }
    }
    result
}

fn carrier_rows(summary: &Value) -> impl Iterator<Item = &Value> {
    section(summary, "carrier").into_iter().flat_map(|data| {
        ["carriers", "hom_or_hemizygous", "uncertain"]
            .into_iter()
            .flat_map(move |k| list(data, &[k]))
    })
}

fn clinvar_review_stars(stars: i128) -> String {
    if stars == 1 {
        "1 star".to_owned()
    } else {
        format!("{stars} stars")
    }
}

/// Combine two distinct, export-checked variants from a saved trans witness.
fn trans_fact(gene: &str, left: &Value, right: &Value) -> Option<Value> {
    let variants = [left, right].map(|f| list(f, &["variants"])[0].clone());
    if text(&variants[0], &["vrs_id"]) == text(&variants[1], &["vrs_id"]) {
        return None;
    }
    if text(left, &["category"]) != text(right, &["category"]) {
        return None;
    }
    let mut combined = left.clone();
    let name = |fact| text(fact, &["condition", "name"]).map(|name| condition_key(gene, name));
    let same_condition = name(left) == name(right)
        && get(left, &["condition", "inheritance"]) == get(right, &["condition", "inheritance"]);
    if !same_condition && let Value::Object(fields) = &mut combined {
        fields.shift_remove("condition");
    }
    let weaker_evidence = [
        text(left, &["evidence", "level"]),
        text(right, &["evidence", "level"]),
    ]
    .into_iter()
    .flatten()
    .max()
    .unwrap_or("E3");
    let phase_evidence = "The carrier assessment supports variants on separate copies.";
    let review_stars = [left, right]
        .map(|fact| int(get(fact, &["evidence", "clinvar_stars"])).map(clinvar_review_stars));
    let native = match review_stars {
        [Some(first), Some(second)] => {
            format!("ClinVar review, variant 1: {first}, variant 2: {second}. {phase_evidence}")
        }
        _ => phase_evidence.to_owned(),
    };
    let evidence = obj([("level", s(weaker_evidence)), ("native", s(&native))]);
    put(&mut combined, "variants", Value::Array(variants.into()));
    put(
        &mut combined,
        "summary",
        s(&format!(
            "The carrier assessment supports two {gene} variants on separate copies. Confirm both variants and their phase with clinical testing, and review the result with a clinician."
        )),
    );
    put(&mut combined, "evidence", evidence);
    put(
        &mut combined,
        "confidence",
        obj([
            ("level", s("medium")),
            (
                "basis",
                s(
                    "The carrier assessment supports the phase. Confirm the research result clinically.",
                ),
            ),
        ]),
    );
    Some(combined)
}

/// OwnHealth accepts a pair's fact ID only when it derives from a cited allele.
/// Prefer a free endpoint. If both are assigned, look for a free endpoint
/// through the earlier pairs before deciding the new pair cannot be represented.
fn assign_trans_id<'a>(
    pair: usize,
    endpoints: &[[&'a str; 2]],
    assigned: &mut HashMap<&'a str, usize>,
    reserved: &HashSet<String>,
    visited: &mut HashSet<&'a str>,
) -> bool {
    for id in endpoints[pair] {
        if !reserved.contains(id) && !assigned.contains_key(id) && visited.insert(id) {
            assigned.insert(id, pair);
            return true;
        }
    }
    for id in endpoints[pair] {
        if reserved.contains(id) || !visited.insert(id) {
            continue;
        }
        if let Some(previous) = assigned.get(id).copied()
            && assign_trans_id(previous, endpoints, assigned, reserved, visited)
        {
            assigned.insert(id, pair);
            return true;
        }
    }
    false
}

/// The ClinVar P/LP hits of step 06.
fn clinvar_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(data) = section(summary, "clinvar") else {
        return;
    };
    // ClinVar VariationIDs, from the hits table (its clinvar_id column).
    let mut variation: BTreeMap<String, i128> = BTreeMap::new();
    let table = dir.join(format!("clinvar/{sample}_clinvar_hits.tsv"));
    if let Ok(t) = std::fs::read_to_string(&table) {
        for line in t.lines().skip(1) {
            let c: Vec<&str> = line.split('\t').collect();
            if let (Some(k), Some(Ok(id))) = (c.get(..4), c.get(5).map(|x| x.parse::<i128>())) {
                variation.insert(k.join(":"), id);
            }
        }
    }
    // The hits step 23 reports under ACMG SF v3.3 (its report_if rules met),
    // each with the gene it reports it under.
    let hide = secondary_findings::filtered(summary);
    let sf: HashSet<(&str, &str)> = list(
        summary,
        &["sections", "clinical", "data", "acmg_sf", "clinvar_hits"],
    )
    .iter()
    .filter(|h| get(h, &["condition_not_acmg"]) != Some(&Value::Bool(true)))
    .filter(|h| !og_summary::collect::acmg::saved_assessment_needs_review(h))
    .filter_map(|h| Some((text(h, &["variant"])?, text(h, &["gene"])?)))
    .collect();
    let condition_mismatch =
        |hit: &Value| get(hit, &["condition_not_acmg"]) == Some(&Value::Bool(true));
    let acmg_cards: [&[&str]; 2] = [
        &["sections", "clinical", "data", "acmg_sf"],
        &["sections", "acmg_sf", "data"],
    ];
    let mismatches: HashSet<_> = acmg_cards
        .into_iter()
        .filter_map(|path| get(summary, path))
        .flat_map(|card| {
            ["clinvar_hits", "not_reported"]
                .into_iter()
                .flat_map(move |key| list(card, &[key]))
        })
        .filter(|hit| condition_mismatch(hit))
        .filter_map(|hit| Some((text(hit, &["variant"])?, text(hit, &["gene"])?)))
        .collect();
    let primary: HashSet<(&str, &str)> = if hide {
        list(summary, &["sections", "cpsr", "data", "plp"])
            .iter()
            .filter_map(|h| Some((text(h, &["variant"])?, text(h, &["gene"])?)))
            .collect()
    } else {
        HashSet::new()
    };
    let mut carrier_by_gene = BTreeMap::<&str, BTreeMap<&str, &Value>>::new();
    for row in carrier_rows(summary) {
        if let (Some(gene), Some(variant)) = (text(row, &["gene"]), text(row, &["variant"])) {
            carrier_by_gene
                .entry(gene)
                .or_default()
                .insert(variant, row);
        }
    }
    let mut trans_facts = BTreeMap::<&str, (BTreeMap<String, Value>, BTreeSet<[&str; 2]>)>::new();
    let floor_gq = int(get(data, &["call_floor", "GQ"])).unwrap_or(30);
    let floor_dp = int(get(data, &["call_floor", "DP"])).unwrap_or(10);
    for h in list(data, &["hits"]) {
        let (Some(chrom), Some(pos), Some(r), Some(a)) = (
            text(h, &["chrom"]),
            int(get(h, &["pos"])).and_then(|p| u64::try_from(p).ok()),
            text(h, &["ref"]),
            text(h, &["alt"]),
        ) else {
            continue;
        };
        let at = format!("{chrom}:{pos} {r}>{a}");
        let sig = text(h, &["significance"]).unwrap_or_default();
        let lower = sig.to_ascii_lowercase();
        if !lower.contains("pathogenic") || lower.contains("conflicting") {
            continue;
        }
        // ClinVar can name several genes: take the one step 23 reports the
        // hit under, else one on the carrier list, else the first.
        let genes: Vec<&str> = text(h, &["gene"])
            .unwrap_or_default()
            .split(['|', ',', '&', ';'])
            .map(str::trim)
            .collect();
        if hide && genes.iter().any(|gene| secondary_findings::hides(gene)) {
            continue;
        }
        let is_sf = |g: &str| !hide && sf.contains(&(at.as_str(), g));
        let is_primary = |g: &str| primary.contains(&(at.as_str(), g));
        let gene = genes
            .iter()
            .find(|g| is_sf(g) || is_primary(g))
            .or_else(|| genes.iter().find(|g| ctx.panels.carrier_gene(g).is_some()))
            .or(genes.first())
            .copied()
            .unwrap_or_default()
            .to_owned();
        if !gene_ok(&gene) {
            let locus = format!("{chrom}:{pos}");
            ctx.leave_out(
                &locus,
                &format!("{sig} {at}"),
                &format!("no HGNC gene symbol ({gene:?})"),
            );
            continue;
        }
        if condition_mismatch(h) || mismatches.contains(&(at.as_str(), gene.as_str())) {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                "the ClinVar condition needs review before assigning a panel condition",
            );
            continue;
        }
        let lacks_read_quality = int(get(h, &["gq"])).is_none() && int(get(h, &["dp"])).is_none();
        if let Some(reason) = text(h, &["call_evidence"])
            .or_else(|| lacks_read_quality.then_some("No genotype quality or read depth"))
        {
            ctx.leave_out(&gene, &format!("{sig} {gene} {at}"), reason);
            continue;
        }
        let zygosity = text(h, &["genotype"]).unwrap_or("unknown");
        let vrs_id = match ctx.vrs_id(chrom, pos, r, a) {
            Ok(id) => id,
            Err(e) => {
                ctx.leave_out(
                    &gene,
                    &format!("{sig} {gene} {at}"),
                    &format!("no VRS identifier ({e})"),
                );
                continue;
            }
        };
        let carrier = ctx.panels.carrier_gene(&gene);
        let named_condition = text(h, &["clinvar_condition"]).unwrap_or_default();
        let in_panel = carrier.is_some_and(|c| c.span.holds(chrom, pos));
        let carrier_row = carrier_by_gene
            .get_key_value(gene.as_str())
            .and_then(|(&gene, rows)| Some((gene, *rows.get(at.as_str())?)));
        let carrier_mismatch = carrier_row
            .and_then(|(_, row)| get(row, &["carrier_condition_mismatch"]))
            == Some(&Value::Bool(true));
        let condition = if carrier_mismatch {
            CarrierCondition::Other
        } else {
            carrier.map_or(CarrierCondition::Other, |c| {
                carrier_condition(c, named_condition, ctx.panels.acmg_phenotypes.get(&gene))
            })
        };
        let matched_condition = match condition {
            CarrierCondition::Matched(name) => Some(name),
            _ => None,
        };
        let assessment = carrier_row.and_then(|(_, row)| phase::interpretation(row));
        let phase_unresolved = assessment
            .as_ref()
            .is_some_and(|(meaning, _)| *meaning == phase::UNCLEAR);
        let assessed_genotype = carrier_row.and_then(|(_, row)| text(row, &["genotype"]));
        let genotype_unclear =
            phase_unresolved && (gt_of(zygosity).is_none() || assessed_genotype != Some(zygosity));
        let x_het = in_panel
            && zygosity == "het"
            && carrier.is_some_and(|c| matches!(c.inheritance.as_str(), "XL" | "XLR" | "XLD"));
        let ar_het =
            in_panel && zygosity == "het" && carrier.is_some_and(|c| c.inheritance == "AR");
        let carrier_het = ar_het
            && !matches!(condition, CarrierCondition::Other)
            && assessment.is_none()
            && carrier_row.is_none_or(|(_, row)| text(row, &["genotype"]) == Some("het"))
            && !is_primary(&gene);
        let key = format!("{chrom}:{pos}:{r}:{a}");
        if let Some((_, kind)) = carrier
            .and_then(|c| c.set_aside.iter().find(|(k, _)| *k == key))
            .filter(|_| in_panel && zygosity == "het" && !is_primary(&gene) && !is_sf(&gene))
        {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                &format!(
                    "a {kind} allele, which the carrier list sets aside: never a carrier finding on its own"
                ),
            );
            continue;
        }
        let category = if is_sf(&gene) {
            "acmg_sf"
        } else if carrier_het {
            "carrier"
        } else {
            "monogenic_pathogenic"
        };
        let group = ctx.panels.sensitive_group(&gene).map(str::to_owned);
        if group.is_some() && !ctx.panels.in_sensitive_span(chrom, pos) {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                &format!("outside OwnHealth's span of {gene}, which gates its lookups"),
            );
            continue;
        }
        let stars = int(get(h, &["stars"])).unwrap_or(0).clamp(0, 4);
        let level = match stars {
            2.. => "E1",
            1 => "E2",
            _ => "E3",
        };
        let (dp, gq) = (int(get(h, &["dp"])), int(get(h, &["gq"])));
        let low = get(h, &["low_confidence"]) == Some(&Value::Bool(true));
        let (conf, basis) = match (dp, gq) {
            _ if genotype_unclear => (
                "medium",
                format!(
                    "The observed site call was {zygosity}. The carrier assessment could not resolve the genotype."
                ),
            ),
            _ if ctx.vcf_only => (
                "medium",
                "a call from a VCF given as input; the reads were not checked here".to_owned(),
            ),
            (Some(d), Some(g)) if !low && g >= floor_gq && d >= floor_dp => {
                ("high", format!("GQ {g}, DP {d}"))
            }
            (Some(d), Some(g)) => (
                "medium",
                format!("GQ {g}, DP {d}: below the call floor of GQ {floor_gq} and DP {floor_dp}"),
            ),
            _ => (
                "medium",
                "no depth or genotype quality on the call".to_owned(),
            ),
        };
        let mut genotype = obj([
            ("call_state", s("alt")),
            (
                "zygosity",
                s(if !genotype_unclear && gt_of(zygosity).is_some() {
                    zygosity
                } else {
                    "unknown"
                }),
            ),
        ]);
        if !genotype_unclear && let Some(g) = gt_of(zygosity) {
            put(&mut genotype, "gt", s(g));
        }
        if let Some(d) = dp {
            put(&mut genotype, "dp", Value::Int(d));
        }
        if let Some(g) = gq {
            put(&mut genotype, "gq", Value::Int(g));
        }
        let mut variant = obj([
            ("chrom", s(chrom)),
            ("pos", Value::Int(i128::from(pos))),
            ("ref", s(r)),
            ("alt", s(a)),
        ]);
        if let Some(rs) = list(h, &["rsids"]).iter().find_map(|x| match x {
            Value::Str(t)
                if t.starts_with("rs")
                    && t[2..].bytes().all(|b| b.is_ascii_digit())
                    && t.len() > 2 =>
            {
                Some(t.clone())
            }
            _ => None,
        }) {
            put(&mut variant, "rsid", Value::Str(rs));
        }
        put(&mut variant, "vrs_id", s(&vrs_id));
        if let Some(id) = variation.get(&format!("{chrom}:{pos}:{r}:{a}")) {
            put(&mut variant, "clinvar_variation_id", Value::Int(*id));
        }
        put(&mut variant, "genotype", genotype);
        let star_text = clinvar_review_stars(stars);
        let call_label = if genotype_unclear {
            format!("observed site call: {zygosity}")
        } else {
            zygosity.to_owned()
        };
        let confirmed = format!(
            "ClinVar lists a {lower} {gene} variant ({call_label}), reviewed at {star_text}. Confirm the research result with clinical testing."
        );
        let mut summary_text = match category {
            "carrier" => match matched_condition {
                Some(name) => format!(
                    "ClinVar lists one {lower} {gene} variant for {name}. Ask a genetic counsellor about reproductive risk and whether testing a partner would help."
                ),
                None => format!(
                    "{confirmed} This is a possible carrier finding from the recessive panel. The ClinVar condition is unspecified. Ask a genetic counsellor to confirm the condition and what the variant means."
                ),
            },
            "acmg_sf" => format!(
                "{sig} {gene} variant ({call_label}), a gene on the ACMG secondary-findings list v3.3. ClinVar \
                 review: {star_text}. A result from research-grade sequencing: a clinical test confirms it."
            ),
            _ if ar_het && carrier_mismatch => format!(
                "{confirmed} The carrier assessment held this variant for condition review."
            ),
            _ if assessment
                .as_ref()
                .is_some_and(|(meaning, _)| *meaning == phase::UNPHASED) =>
            {
                format!(
                    "{confirmed} The carrier assessment could not establish which copies carry the variants."
                )
            }
            _ => confirmed,
        };
        if genotype_unclear {
            summary_text.push_str(" The carrier assessment could not resolve the genotype.");
        } else if phase_unresolved {
            summary_text.push_str(
                " The carrier assessment could not resolve which copies carry the variants.",
            );
        }
        if x_het {
            summary_text.push_str(" People with one changed copy of an X-linked gene can have signs. Ask a clinician about health implications and how the variant can be passed on.");
        }
        let mut fact = obj([
            ("id", s(&fact_id(category, &gene, &vrs_id))),
            ("category", s(category)),
            ("gene", s(&gene)),
            ("variants", Value::Array(vec![variant])),
            ("summary", s(&clean_text(&summary_text))),
        ]);
        let cond = match (carrier, category, matched_condition) {
            (Some(c), "carrier" | "monogenic_pathogenic", Some(name))
                if in_panel && !is_primary(&gene) =>
            {
                let mut o = obj([("name", s(&clean_text(name)))]);
                if let Some(i) = inheritance(&c.inheritance) {
                    put(&mut o, "inheritance", s(i));
                }
                Some(o)
            }
            (_, "monogenic_pathogenic", _) if !is_primary(&gene) && !named_condition.is_empty() => {
                Some(obj([("name", s(&clean_text(named_condition)))]))
            }
            (_, "acmg_sf", _) => ctx
                .panels
                .acmg
                .iter()
                .find(|(g, _)| *g == gene)
                .and_then(|(_, i)| inheritance(i))
                .map(|i| obj([("inheritance", s(i))])),
            _ => None,
        };
        if let Some(c) = cond {
            put(&mut fact, "condition", c);
        }
        put(
            &mut fact,
            "evidence",
            obj([
                ("level", s(level)),
                (
                    "native",
                    s(&clean_text(&format!("ClinVar {sig}, {star_text}"))),
                ),
                ("clinvar_stars", Value::Int(stars)),
            ]),
        );
        put(
            &mut fact,
            "confidence",
            obj([("level", s(conf)), ("basis", s(&basis))]),
        );
        let sens = match &group {
            Some(g) => obj([
                ("level", s("sensitive")),
                (
                    "reason",
                    s(if hide && g.starts_with("acmg_sf_") {
                        "cancer_predisposition"
                    } else {
                        g
                    }),
                ),
            ]),
            None => obj([("level", s("normal"))]),
        };
        put(&mut fact, "sensitivity", sens);
        put(&mut fact, "confirm_clinically", Value::Bool(true));
        put(&mut fact, "origin", origin(summary, "clinvar", "06"));
        if matches!(category, "monogenic_pathogenic" | "acmg_sf")
            && ar_het
            && !matches!(condition, CarrierCondition::Other)
            && let Some((assessed_gene, _)) = carrier_row
            && let Some((phase::TWO, witness)) = assessment
            && let [a, b] = witness.as_slice()
        {
            let mut keys = [*a, *b];
            keys.sort_unstable();
            let (by_allele, witnesses) = trans_facts.entry(assessed_gene).or_default();
            by_allele.insert(at, fact);
            witnesses.insert(keys);
        } else {
            ctx.push(fact);
        }
    }
    for (gene, (by_allele, witnesses)) in trans_facts {
        let mut seen = HashSet::new();
        let mut candidates = Vec::new();
        let mut endpoints = Vec::new();
        for [a, b] in witnesses {
            let (Some(left), Some(right)) = (by_allele.get(a), by_allele.get(b)) else {
                continue;
            };
            let [Some(left_id), Some(right_id)] = [left, right].map(|fact| text(fact, &["id"]))
            else {
                continue;
            };
            let [Some(left_vrs), Some(right_vrs)] =
                [left, right].map(|fact| text(list(fact, &["variants"]).first()?, &["vrs_id"]))
            else {
                continue;
            };
            let mut key = [left_vrs, right_vrs];
            key.sort_unstable();
            if seen.insert(key)
                && let Some(combined) = trans_fact(gene, left, right)
            {
                candidates.push(combined);
                endpoints.push([left_id, right_id]);
            }
        }

        let mut assigned = HashMap::new();
        for index in 0..candidates.len() {
            assign_trans_id(
                index,
                &endpoints,
                &mut assigned,
                &ctx.ids,
                &mut HashSet::new(),
            );
        }
        if assigned.len() < candidates.len() {
            ctx.warn(format!(
                "The export lists {} of {} supported phase pairs for {gene}. Review the carrier assessment for the full phase evidence.",
                assigned.len(),
                candidates.len()
            ));
        }
        let mut ids = vec![None; candidates.len()];
        for (id, index) in assigned {
            ids[index] = Some(id);
        }
        let mut paired = HashSet::new();
        for ((mut fact, ends), id) in candidates.into_iter().zip(endpoints).zip(ids) {
            if let Some(id) = id {
                put(&mut fact, "id", s(id));
                if ctx.push(fact) {
                    paired.extend(ends.map(str::to_owned));
                }
            }
        }
        for fact in by_allele.into_values() {
            if !paired.contains(text(&fact, &["id"]).unwrap_or_default()) {
                ctx.push(fact);
            }
        }
    }
}

/// The PGx calls of steps 07, 27, 32 and 36 (summary.json's `cpic` and
/// `cyp2d6`), with PharmCAT's CPIC and DPWG guidance for the called
/// diplotype.
fn pgx_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(cpic) = section(summary, "cpic") else {
        return;
    };
    let report_path = get(summary, &["sections", "pharmcat"])
        .and_then(|p| text(p, &["source"]))
        .map(|p| dir.join(p));
    let report = report_path
        .as_ref()
        .and_then(|p| std::fs::read_to_string(p).ok())
        .and_then(|t| json::loads(&t).ok());
    let (calls, guidance) = match &report {
        Some(r) => (
            match og_pgx::report::parse_genes(r) {
                og_pgx::report::Parsed::Ok(c) => c,
                _ => Vec::new(),
            },
            og_pgx::guidance::drug_guidance(r),
        ),
        None => (Vec::new(), Default::default()),
    };
    let pharmcat = section(summary, "pharmcat")
        .and_then(|d| text(d, &["version"]))
        .unwrap_or("unknown version")
        .to_owned();
    let low_gq: Vec<(String, String)> = section(summary, "pypgx")
        .map(|d| {
            list(d, &["low_gq"])
                .iter()
                .filter_map(|x| {
                    Some((
                        text(x, &["gene"])?.to_owned(),
                        text(x, &["weakest"])?.to_owned(),
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    for row in list(cpic, &["genes"]) {
        let Some(gene) = text(row, &["gene"]) else {
            continue;
        };
        if gene.starts_with("HLA-") || !gene_ok(gene) {
            continue; // HLA comes from T1K (hla_facts)
        }
        let status = text(row, &["status"]).unwrap_or_default();
        let mut diplotype = text(row, &["diplotype"]).unwrap_or_default().to_owned();
        let mut phenotype = text(row, &["phenotype"]).unwrap_or_default().to_owned();
        let mut tools = vec![s("PharmCAT")];
        // Step 36's agreed or probable call stands in for PharmCAT's.
        let mut step36 = false;
        let (mut conf, mut basis) = if gene == "CYP2D6" {
            // High only when two callers agree (below).
            (
                if ctx.vcf_only { "low" } else { "medium" },
                if ctx.vcf_only {
                    "CYP2D6 from a VCF: copy number and hybrids are not seen".to_owned()
                } else {
                    format!(
                        "PharmCAT {pharmcat}; not confirmed by two read-level callers that agree"
                    )
                },
            )
        } else {
            ("high", format!("PharmCAT {pharmcat} on the genome's calls"))
        };
        if gene == "CYP2D6" {
            let cyp = get(summary, &["cyp2d6"]);
            let consensus = cyp.and_then(|c| text(c, &["consensus", "result"]));
            let passed = cyp.and_then(|c| get(c, &["consensus", "passed_to_pharmcat"]))
                == Some(&Value::Bool(true));
            let probable = cyp
                .and_then(|c| get(c, &["probable"]))
                .filter(|p| matches!(p, Value::Object(_)));
            // Step 36 handed the agreed call to PharmCAT, or PharmCAT's own
            // call is the one the two read-level callers agree on.
            if let Some(c) = consensus
                && cyp.and_then(|c| get(c, &["agree"])) == Some(&Value::Bool(true))
                && ((passed && matches!(status, "not called" | "ambiguous"))
                    || (status != "not called" && same_diplotype(&diplotype, c)))
            {
                let reason = cyp
                    .and_then(|c| text(c, &["consensus", "reason"]))
                    .unwrap_or("two callers agree");
                if !ctx.vcf_only {
                    (conf, basis) = ("high", reason.to_owned());
                }
                tools.extend([s("pypgx"), s("Cyrius")]);
                step36 = true;
                if status == "not called" || status == "ambiguous" {
                    diplotype = c.to_owned();
                    phenotype.clear();
                }
            } else if status == "not called"
                && let Some(p) = probable
            {
                let pypgx = section(summary, "pypgx");
                let supported = og_summary::collect::pgx::verified_cyp2d6_evidence(
                    pypgx.and_then(|d| text(d, &["depth_check", "status"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "defining_filter"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "quality"])),
                );
                let called = text(p, &["diplotype"]).unwrap_or_default();
                let named = text(p, &["phenotype"]);
                if !supported
                    || !cyp
                        .and_then(|c| text(c, &["calls", "pypgx"]))
                        .is_some_and(|d| same_diplotype(d, called))
                    || named.is_none()
                    || named != og_steps::pypgx_summary::cyp2d6_phenotype(called)
                {
                    let source = dir.join(format!("pypgx/{sample}_pypgx_summary.tsv"));
                    let current = source.to_str().is_some_and(|path| {
                        use og_summary::collect::pgx::{Pypgx, verified_cyp2d6_evidence};
                        Pypgx::read(path, sample).is_ok_and(|row| {
                            same_diplotype(&row.cyp2d6, called)
                                && row.cyp2d6_evidence.is_some_and(|[_, filter, quality]| {
                                    verified_cyp2d6_evidence(
                                        row.depth_check
                                            .as_ref()
                                            .and_then(|depth| depth.get("status"))
                                            .map(String::as_str),
                                        Some(&filter),
                                        Some(&quality),
                                    )
                                })
                        })
                    });
                    let recovery = if current {
                        "the saved probable PyPGx call lacks verified CYP2D6 evidence. Regenerate the summary"
                    } else {
                        "the saved probable PyPGx call lacks verified CYP2D6 evidence. Rerun step 32 with the updated caller, then regenerate the summary"
                    };
                    ctx.leave_out(gene, gene, recovery);
                    continue;
                }
                diplotype = called.to_owned();
                phenotype = named.unwrap_or_default().to_owned();
                let label = text(p, &["label"]).unwrap_or("probable, one caller");
                (conf, basis) = (
                    if ctx.vcf_only { "low" } else { "medium" },
                    label.to_owned(),
                );
                tools = vec![s("pypgx")];
                step36 = true;
            } else if status == "not called" {
                continue;
            }
        } else if status == "not called" {
            continue;
        }
        // Step 27 marks a gene ambiguous when its possible diplotypes have
        // different phenotypes: no single result, so no call goes in, and
        // the gene is partial.
        if status == "ambiguous" && !step36 {
            ctx.leave_out(
                gene,
                &format!("{gene} {diplotype}"),
                "PharmCAT could not tell its possible diplotypes apart, and their phenotypes differ",
            );
            continue;
        }
        // Step 27 marks a called gene incomplete when its call rests on
        // positions PharmCAT never read and its phenotype names no changed
        // function: a normal call there is not proven, so no call goes in,
        // as for an ambiguous gene, and the gene is partial.
        if status == "incomplete" {
            ctx.leave_out(
                gene,
                &format!("{gene} {diplotype}"),
                "PharmCAT never read a position that defines one of its alleles, so its call is not proven",
            );
            continue;
        }
        // A non-normal call keeps step 27's mark of the positions PharmCAT
        // never read on its phenotype. The fact keeps the phenotype without
        // it, at medium confidence, and the gene is partial.
        if let Some((base, rest)) = phenotype.split_once(" [incomplete: positions not read: ") {
            let unread = rest.trim_end_matches(']').to_owned();
            phenotype = base.to_owned();
            (conf, basis) = (
                "medium",
                format!("PharmCAT never read a defining position: {unread}"),
            );
            // The call stays in the file, so its coverage note names the
            // position, not a call left out.
            ctx.warn(format!("{gene}: PharmCAT never read {unread}"));
            ctx.left_out.push((
                gene.to_owned(),
                format!("PharmCAT never read {unread}, which defines an allele of {gene}, so the call may hide that allele"),
            ));
        }
        if let Some((_, weakest)) = low_gq.iter().find(|(g, _)| g == gene)
            && conf == "high"
        {
            (conf, basis) = (
                "medium",
                format!("a defining site has a low genotype quality: {weakest}"),
            );
        }
        // genomics.md 2.2 rule 1: a call without variants[] carries its own
        // call_state; a one-site gene also cites its site.
        let call_state = pgx_call_state(gene, &diplotype);
        let site = ctx.panels.pgx_site(gene).cloned();
        let shown = single_site(&diplotype);
        let mut variants = Vec::new();
        if let Some(site) = &site
            && let Some(bases) = shown.strip_prefix(&format!("{} ", site.rsid))
            && bases
                .split('/')
                .all(|b| !b.is_empty() && b.bytes().all(|x| b"ACGT".contains(&x)))
        {
            // An uncited site leaves the call standing and its gene partial.
            match site_variant(ctx, site, "called", bases) {
                Ok(v) => variants.push(v),
                Err(e) => ctx.leave_out(
                    gene,
                    &format!("{gene} site {}", site.rsid),
                    &format!("no VRS identifier ({e})"),
                ),
            }
        }
        let mut value = obj([]);
        if term_ok(&shown, Some(gene)) {
            put(&mut value, "diplotype", s(&shown));
        } else if !shown.is_empty() {
            ctx.warn(format!(
                "{gene}: diplotype {shown:?} left out, not a term OwnHealth reads"
            ));
        }
        // PharmCAT's placeholders say it named no phenotype, so the word is
        // left out, never counted as a finding; value.call_state stays.
        if PHENOTYPE_PLACEHOLDERS.contains(&phenotype.trim().to_lowercase().as_str()) {
            phenotype.clear();
        }
        let pheno_ok = term_ok(&phenotype, Some(gene));
        if pheno_ok {
            put(&mut value, "phenotype", s(&phenotype));
        } else if !phenotype.is_empty() {
            ctx.warn(format!(
                "{gene}: phenotype {phenotype:?} left out, not a term OwnHealth reads"
            ));
        }
        put(&mut value, "call_state", s(call_state));
        // PharmCAT's guidance for the diplotype it called, only when that
        // is the call this fact holds: none for a CYP2D6 call PharmCAT did
        // not make, and none from an outside call step 27 did not confirm.
        let mut dg = Vec::new();
        let mut seen = HashSet::new();
        let mut omitted = HashSet::new();
        let mut guidance_limits = Vec::new();
        let held = diplotype.split(" (1 of ").next().unwrap_or_default();
        if let Some(call) = calls.iter().find(|c| {
            c.gene == gene
                && c.called
                && !c.ambiguous()
                && !(c.outside && status == "not called")
                && same_diplotype(&c.labels[0], held)
        }) && let Some(entries) = guidance.get(gene)
        {
            let matching = og_pgx::guidance::matching(call, entries);
            for g in &matching.common {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if !drug_ok(&drug)
                    || !seen.insert((
                        drug.clone(),
                        src,
                        g.class.as_str(),
                        g.population.as_str(),
                        g.rec.as_str(),
                    ))
                {
                    continue;
                }
                if matching.unscoped_conflict(g) {
                    if omitted.insert((drug.clone(), src)) {
                        let note = format!(
                            "{src} guidance for {drug} has conflicting recommendations without full population or indication labels. See the PharmCAT report and the current guideline."
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                    }
                    continue;
                }
                let class = if g.class.trim().is_empty() {
                    "not rated"
                } else {
                    g.class.trim()
                };
                let mut o = obj([("drug", s(&drug)), ("source", s(src)), ("level", s(class))]);
                if pheno_ok {
                    put(&mut o, "phenotype", s(&phenotype));
                }
                let recommendation = match (g.population.as_str(), g.rec.trim()) {
                    ("", rec) => rec.to_owned(),
                    (scope, "") => format!("Population or indication: {scope}."),
                    (scope, rec) => format!("{scope}: {rec}"),
                };
                if !recommendation.is_empty() {
                    if recommendation.chars().count() <= MAX_TEXT {
                        put(&mut o, "recommendation", s(&clean_text(&recommendation)));
                    } else {
                        let note = format!(
                            "{src} guidance for {drug} exceeds the export's text limit. See the PharmCAT report for the full recommendation."
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                        continue;
                    }
                }
                dg.push(o);
            }
            for g in matching.varying {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if drug_ok(&drug) && omitted.insert((drug, src)) {
                    let note = og_pgx::guidance::varying_guidance_note(g);
                    ctx.warn(format!("{gene}: {note}"));
                    guidance_limits.push(s(&note));
                }
            }
        }
        let on_cpic = ctx.panels.cpic.iter().any(|g| g == gene);
        let (level, native) = if on_cpic {
            ("E1", "CPIC guideline gene")
        } else {
            ("E2", "PharmCAT call; no CPIC guideline for this gene")
        };
        let what = [shown.as_str(), phenotype.as_str()]
            .iter()
            .filter(|x| !x.is_empty())
            .copied()
            .collect::<Vec<_>>()
            .join(": ");
        let mut fact = obj([
            ("id", s(&fact_id("pgx", gene, gene))),
            ("category", s("pgx")),
            ("gene", s(gene)),
        ]);
        if !variants.is_empty() {
            put(&mut fact, "variants", Value::Array(variants));
        }
        put(&mut fact, "value", value);
        put(
            &mut fact,
            "summary",
            s(&clean_text(&format!("{gene} {what}."))),
        );
        if !dg.is_empty() {
            put(&mut fact, "drug_guidance", Value::Array(dg));
        }
        if !guidance_limits.is_empty() {
            put(&mut fact, "limitations", Value::Array(guidance_limits));
        }
        put(
            &mut fact,
            "evidence",
            obj([
                ("level", s(level)),
                ("native", s(native)),
                ("tools", Value::Array(tools)),
            ]),
        );
        put(
            &mut fact,
            "confidence",
            obj([("level", s(conf)), ("basis", s(&clean_text(&basis)))]),
        );
        put(&mut fact, "sensitivity", obj([("level", s("normal"))]));
        put(&mut fact, "origin", origin(summary, "cpic", "27"));
        ctx.push(fact);
    }
}

/// The phenotypes PharmCAT writes when it names none.
const PHENOTYPE_PLACEHOLDERS: &[&str] = &[
    "n/a",
    "no result",
    "indeterminate",
    "unclassified",
    "no phenotype assigned",
];

/// The call_state of a star-allele call: `ref` when every allele is the
/// gene's reference allele as PharmCAT names it (`*1`, `Reference`, `B
/// (reference)`, `rsN reference (X)`, CYP2C19 `*38`, NAT2 `*4`, and CFTR's
/// `No CPIC variants found`: PharmCAT read its sites and found none of the
/// variants CPIC names), `no_call`
/// when an allele is unknown, else `alt`.
pub fn pgx_call_state(gene: &str, diplotype: &str) -> &'static str {
    let alleles: Vec<&str> = diplotype.split('/').map(str::trim).collect();
    let unknown = |a: &str| {
        a.is_empty() || a == "?" || matches!(a.to_lowercase().as_str(), "unknown" | "indeterminate")
    };
    let reference = |a: &str| {
        a.to_lowercase().contains("reference")
            || matches!(a, "*1" | "*1A" | "*1.001")
            || (gene == "CYP2C19" && a == "*38")
            || (gene == "NAT2" && a == "*4")
            || a.eq_ignore_ascii_case("No CPIC variants found")
    };
    if alleles.iter().any(|a| unknown(a)) {
        "no_call"
    } else if alleles.iter().all(|a| reference(a)) {
        "ref"
    } else {
        "alt"
    }
}

/// PharmCAT's diplotype of a one-site gene, `rsN reference (X)/rsN variant
/// (Y)`, as `rsN X/Y`, a term OwnHealth reads; any other diplotype unchanged.
fn single_site(diplotype: &str) -> String {
    let half = |h: &str| -> Option<(String, String)> {
        let (rs, rest) = h.trim().split_once(' ')?;
        let base = rest.trim().strip_suffix(')')?.rsplit_once('(')?.1;
        let ok = rs.len() > 2
            && rs.starts_with("rs")
            && rs[2..].bytes().all(|b| b.is_ascii_digit())
            && !base.is_empty()
            && base.bytes().all(|b| b"ACGT".contains(&b));
        ok.then(|| (rs.to_owned(), base.to_owned()))
    };
    match diplotype.split_once('/').map(|(a, b)| (half(a), half(b))) {
        Some((Some((rs, a)), Some((rs2, b)))) if rs == rs2 => format!("{rs} {a}/{b}"),
        _ => diplotype.to_owned(),
    }
}

/// The drug-relevant HLA alleles, subject to the run's outside-call
/// decision and the second caller when it ran.
fn hla_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(hla) = section(summary, "hla") else {
        return;
    };
    let loci = list(hla, &["loci"]);
    let conflicting =
        |gene: &str| og_summary::collect::group_c::saved_t1k_rows_conflict(loci, gene);
    let path = dir.join(format!("pgx_consensus/{sample}_pgx_consensus.tsv"));
    let consensus = match std::fs::read_to_string(&path) {
        Ok(contents) => og_pgx::tables::parse_consensus(&contents)
            .map(|rows| Some((rows, sha256_hex(contents.as_bytes()))))
            .map_err(|e| e.to_string()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e.to_string()),
    };
    let consensus = match consensus {
        Ok(snapshot) => snapshot,
        Err(e) => {
            let why = format!("cannot read step 36: {e}");
            ctx.warn(why.clone());
            for gene in ["HLA-A", "HLA-B"] {
                if conflicting(gene)
                    || loci.iter().any(|locus| {
                        text(locus, &["gene"]) == Some(gene)
                            && !list(locus, &["alleles"]).is_empty()
                    })
                {
                    ctx.leave_out(gene, gene, &why);
                }
            }
            return;
        }
    };
    let saved_digest = text(hla, &["step36_sha256"]);
    let same_consensus = consensus
        .as_ref()
        .is_some_and(|(_, digest)| saved_digest == Some(digest.as_str()));
    let optitype = get(hla, &["optitype"]);
    for a in list(hla, &["derived", "alleles"]) {
        if text(a, &["kind"]) != Some("drug") {
            continue;
        }
        let (Some(allele), Some(state)) = (text(a, &["allele"]), text(a, &["state"])) else {
            continue;
        };
        let gene = format!("HLA-{}", allele.split('*').next().unwrap_or_default());
        if !gene_ok(&gene) {
            continue;
        }
        let marker = format!("HLA-{allele}");
        if conflicting(&gene) {
            ctx.leave_out(
                &gene,
                &marker,
                "T1K reported conflicting rows for this locus",
            );
            continue;
        }
        if saved_digest.is_some() && !same_consensus {
            ctx.leave_out(
                &gene,
                &marker,
                "step 36 differs from the saved HLA summary; regenerate the summary",
            );
            continue;
        }
        let locus = loci
            .iter()
            .find(|l| text(l, &["gene"]) == Some(gene.as_str()));
        let alleles: Vec<Value> = locus
            .map(|l| list(l, &["alleles"]).to_vec())
            .unwrap_or_default();
        let step36 = consensus
            .as_ref()
            .and_then(|(rows, _)| rows.iter().find(|row| row.gene == gene));
        let comparison = optitype.and_then(|o| {
            list(o, &["genes"])
                .iter()
                .find(|row| text(row, &["gene"]) == Some(gene.as_str()))
        });
        let agrees = comparison.and_then(|row| text(row, &["agree"])) == Some("yes");
        let passed = step36.is_some_and(|row| row.passed);
        // Legacy agreement rows could duplicate one OptiType call.
        // The current producer explicitly records two OptiType copies.
        let agreement =
            step36.filter(|row| row.passed && row.reason.starts_with("T1K and OptiType (step 08)"));
        let risk = &allele[allele.find('*').unwrap_or(allele.len())..];
        let suffix_agrees = state == "present"
            && same_consensus
            && comparison.and_then(|row| text(row, &["agree"])) == Some("no")
            && comparison
                .and_then(|row| text(row, &["optitype"]))
                .is_some_and(|other| {
                    agreement.is_some_and(|row| same_diplotype(other, &row.result))
                        && og_steps::pgx_rules::hla_marker_suffix_agreement(
                            &gene,
                            &alleles
                                .iter()
                                .filter_map(|v| text(v, &[]))
                                .collect::<Vec<_>>(),
                            other,
                            risk,
                        )
                });
        let corroborated = (agrees || suffix_agrees)
            && agreement.is_some_and(|row| {
                alleles.len() != 1
                    || row.reason.split("; ").any(|note| {
                        note == "OptiType called two copies of T1K's one reported allele"
                    })
            });
        if alleles.len() == 1 && corroborated {
            let optitype_pair = comparison.and_then(|row| text(row, &["optitype"]));
            if !same_consensus || optitype_pair != step36.map(|row| row.result.as_str()) {
                ctx.leave_out(
                    &gene,
                    &marker,
                    "step 36 cannot corroborate the saved HLA typing; regenerate the summary",
                );
                continue;
            }
        }
        let complete = alleles.len() == 2 || (alleles.len() == 1 && corroborated);
        let unresolved = step36.is_none_or(|row| {
            !row.passed
                && row.result == "indeterminate"
                && row.reason == "T1K reports one allele: homozygous or a missing second copy"
        });
        // A matching legacy T1K-only call preserves the observed marker,
        // with no evidence about the second copy.
        let legacy_positive = optitype.is_none()
            && matches!(alleles.as_slice(), [Value::Str(called)] if called.split(',').all(|name| {
                let name = name.trim();
                let name = name.strip_prefix("HLA-").unwrap_or(name);
                !name.ends_with(['N', 'Q'])
                    && (name == allele
                        || name.strip_prefix(allele).is_some_and(|tail| tail.starts_with(':')))
            }))
            && step36.is_some_and(|row| {
                row.passed
                    && row.reason == "T1K (step 08): one allele, read as homozygous"
                    && row.result.split_once('/') == Some((risk, risk))
            });
        // Presence needs one observed copy. An unresolved second copy
        // still prevents a complete diplotype and any inference of absence.
        let lone_positive = state == "present"
            && alleles.len() == 1
            && number(locus.and_then(|l| list(l, &["quality"]).first())).is_some_and(|q| q > 0.0)
            && (optitype.is_none() || agrees)
            && (unresolved || legacy_positive);
        let gap = if let Some(row) = step36.filter(|row| !row.passed && !lone_positive) {
            Some(format!("step 36 withheld the gene ({})", row.reason))
        } else if consensus.is_some() && step36.is_none() && !lone_positive {
            Some("step 36 has no decision for this gene".to_owned())
        } else if alleles.len() == 2
            && step36.is_some_and(|row| {
                row.passed
                    && !og_steps::pgx_rules::hla_consensus_matches_t1k(
                        &gene,
                        &alleles
                            .iter()
                            .filter_map(|v| text(v, &[]))
                            .collect::<Vec<_>>(),
                        &row.result,
                    )
            })
        {
            Some("step 36 disagrees with the saved T1K alleles. Regenerate the summary".to_owned())
        } else if optitype.is_some() && !agrees && !suffix_agrees {
            Some(match comparison.and_then(|row| text(row, &["agree"])) {
                Some("no") => "T1K and OptiType disagree".to_owned(),
                _ => "OptiType did not corroborate the T1K call".to_owned(),
            })
        } else if locus.and_then(|l| get(l, &["withheld_from_pharmcat"]))
            == Some(&Value::Bool(true))
        {
            Some("T1K's result was withheld from PharmCAT".to_owned())
        } else if locus.and_then(|l| get(l, &["low_confidence"])) == Some(&Value::Bool(true)) {
            Some("T1K's result is low confidence".to_owned())
        } else if alleles.len() == 1 && agrees && agreement.is_some() && !corroborated {
            Some("step 36 lacks proof of two OptiType calls. Rerun step 36 and regenerate the summary".to_owned())
        } else if !complete && !lone_positive {
            Some("T1K did not resolve two alleles".to_owned())
        } else {
            None
        };
        if let Some(mut why) = gap {
            if state == "present" {
                why.push_str("; T1K observed this marker, with the result unresolved");
            }
            ctx.leave_out(&gene, &marker, &why);
            continue;
        }
        let state = if alleles.len() == 1 && corroborated {
            let diplotype = step36.and_then(|row| row.result.split_once('/'));
            match diplotype {
                Some((first, second)) if first == second && first.starts_with('*') => {
                    if first == risk { "present" } else { "absent" }
                }
                _ => "uncertain",
            }
        } else {
            state
        };
        let present = match state {
            "present" => true,
            "absent" => false,
            _ => {
                ctx.leave_out(
                    &gene,
                    &marker,
                    "the HLA typing could not say whether the marker is present",
                );
                continue;
            }
        };
        if lone_positive {
            ctx.leave_out(
                &gene,
                &format!("{gene} second allele"),
                "T1K did not resolve the second allele",
            );
        }
        let association = text(a, &["association"]).unwrap_or_default();
        let citation = text(a, &["citation"]).unwrap_or_default();
        let found = if lone_positive {
            "detected in a T1K allele. The second allele is unresolved"
        } else if present {
            "detected"
        } else {
            "not detected"
        };
        let pmids: Vec<Value> = text(a, &["pmids"])
            .unwrap_or_default()
            .split(',')
            .filter_map(|p| p.trim().parse::<i128>().ok().map(Value::Int))
            .collect();
        let mut evidence = obj([("level", s("E1")), ("native", s("CPIC guideline allele"))]);
        if !pmids.is_empty() {
            put(&mut evidence, "pmids", Value::Array(pmids));
        }
        let mut tools = vec![s("T1K")];
        if corroborated {
            tools.push(s("OptiType"));
        }
        put(&mut evidence, "tools", Value::Array(tools));
        let fact = obj([
            ("id", s(&fact_id("hla", &gene, &marker))),
            ("category", s("hla")),
            ("gene", s(&gene)),
            (
                "value",
                obj([
                    ("alleles", Value::Array(alleles)),
                    ("marker", s(&marker)),
                    ("present", Value::Bool(present)),
                    ("call_state", s(if present { "alt" } else { "ref" })),
                ]),
            ),
            (
                "summary",
                s(&clean_text(&format!(
                    "{marker} {found}. Linked to {association} ({citation})."
                ))),
            ),
            ("evidence", evidence),
            (
                "confidence",
                obj([
                    ("level", s("medium")),
                    (
                        "basis",
                        s(if lone_positive {
                            "T1K observed this marker on one reported allele. The second allele is unresolved."
                        } else if corroborated {
                            "T1K typing corroborated by OptiType and accepted by step 36"
                        } else if passed {
                            "T1K typing from reads, accepted by step 36"
                        } else {
                            "T1K typing from reads; no step 36 decision available"
                        }),
                    ),
                ]),
            ),
            ("sensitivity", obj([("level", s("normal"))])),
            ("origin", origin(summary, "hla", "08")),
        ]);
        ctx.push(fact);
    }
}

/// `{step, file}`: the step and the file a section of summary.json read.
fn origin(summary: &Value, name: &str, step: &str) -> Value {
    let file = get(summary, &["sections", name])
        .and_then(|sec| text(sec, &["source"]))
        .unwrap_or_default();
    obj([("step", s(step)), ("file", s(file))])
}

/// The polygenic scores of step 25.
fn prs_facts(ctx: &mut Ctx<'_>, summary: &Value) {
    let Some(prs) = section(summary, "prs") else {
        return;
    };
    for row in list(prs, &["scores"]) {
        let (Some(pgs), Some(pct)) = (text(row, &["pgs_id"]), number(get(row, &["percentile"])))
        else {
            continue;
        };
        if !pgs.starts_with("PGS") {
            continue;
        }
        let condition = text(row, &["condition"]).unwrap_or_default();
        let group = text(row, &["group"]).unwrap_or("reference");
        let evaluated: Vec<Value> = list(row, &["evaluated_in"]).to_vec();
        let inside = evaluated.iter().any(|e| e == &s(group));
        let matched = match (number(get(row, &["matched"])), number(get(row, &["total"]))) {
            (Some(m), Some(t)) if t > 0.0 => Some((m / t * 1000.0).round() / 10.0),
            _ => None,
        };
        let conf = if matched.is_some_and(|m| m >= 90.0) && inside {
            "medium"
        } else {
            "low"
        };
        let basis = format!(
            "matched {} of the score's variants; {group} ancestry {} the groups it was evaluated in",
            matched.map_or("an unknown share".to_owned(), |m| format!("{m}%")),
            if inside { "inside" } else { "outside" }
        );
        let mut value = obj([
            ("condition", s(&clean_text(condition))),
            ("pgs_id", s(pgs)),
            ("percentile", Value::Float(pct)),
            ("most_similar_pop", s(group)),
            ("evaluated_in", Value::Array(evaluated)),
        ]);
        if let Some(m) = matched {
            put(&mut value, "matched_pct", Value::Float(m));
        }
        let adult = condition.to_lowercase().contains("alzheimer");
        let pct_text = pycompat::fmt::repr(pct);
        let mut fact = obj([
            ("id", s(&fact_id("prs", "", pgs))),
            ("category", s("prs")),
            ("value", value),
            (
                "summary",
                s(&clean_text(&format!(
                    "{condition}: higher than {pct_text}% of the {group} reference group for this score."
                ))),
            ),
            (
                "evidence",
                obj([
                    ("level", s("E3")),
                    ("native", s(&format!("PGS Catalog score {pgs}"))),
                    ("tools", Value::Array(vec![s("pgsc_calc")])),
                ]),
            ),
            (
                "confidence",
                obj([("level", s(conf)), ("basis", s(&basis))]),
            ),
            (
                "limitations",
                Value::Array(vec![s(&format!(
                    "A percentile within the {group} reference group, not an absolute risk."
                ))]),
            ),
        ]);
        put(
            &mut fact,
            "sensitivity",
            if adult {
                obj([
                    ("level", s("adult_onset")),
                    ("reason", s("Alzheimer's disease score")),
                ])
            } else {
                obj([("level", s("normal"))])
            },
        );
        put(&mut fact, "origin", origin(summary, "prs", "25"));
        ctx.push(fact);
    }
}

/// `called` with genotype `G/A` at a site of `ref>alt` as a VCF genotype.
fn site_genotype(site: &Site, status: &str, genotype: &str) -> Value {
    let state = match status {
        "called" => {
            let copies = genotype
                .split(['/', '|'])
                .filter(|b| *b == site.alt)
                .count();
            if copies == 0 { "ref" } else { "alt" }
        }
        "not_covered" | "not covered" => "not_covered",
        _ => "no_call",
    };
    let mut g = obj([("call_state", s(state))]);
    if status == "called" {
        let alleles: Vec<&str> = genotype.split(['/', '|']).collect();
        let copies = alleles.iter().filter(|b| **b == site.alt).count();
        let gt: Vec<&str> = alleles
            .iter()
            .map(|b| if *b == site.alt { "1" } else { "0" })
            .collect();
        put(&mut g, "gt", s(&gt.join("/")));
        let zyg = match (alleles.len(), copies) {
            (1, 0) | (2, 0) => "ref",
            (1, _) => "hemi",
            (_, 1) => "het",
            _ => "hom",
        };
        put(&mut g, "zygosity", s(zyg));
    }
    g
}

/// Two diplotypes name the same pair of alleles, in either order.
fn same_diplotype(a: &str, b: &str) -> bool {
    fn pair(d: &str) -> Vec<&str> {
        let mut v: Vec<&str> = d.split('/').map(str::trim).collect();
        v.sort_unstable();
        v
    }
    pair(a) == pair(b)
}

fn site_variant(
    ctx: &mut Ctx<'_>,
    site: &Site,
    status: &str,
    genotype: &str,
) -> Result<Value, String> {
    let vrs_id = ctx.vrs_id(&site.chrom, site.pos, &site.ref_, &site.alt)?;
    Ok(obj([
        ("chrom", s(&site.chrom)),
        ("pos", Value::Int(i128::from(site.pos))),
        ("ref", s(&site.ref_)),
        ("alt", s(&site.alt)),
        ("rsid", s(&site.rsid)),
        ("vrs_id", s(&vrs_id)),
        ("genotype", site_genotype(site, status, genotype)),
    ]))
}

/// APOE from step 42's rule (traits section): the e2/e3/e4 pair.
fn apoe_fact(ctx: &mut Ctx<'_>, summary: &Value) -> bool {
    let Some(traits) = section(summary, "traits") else {
        return false;
    };
    let rows = list(traits, &["apoe"]);
    let rule = rows
        .iter()
        .find(|r| text(r, &["rsid"]).is_some_and(|x| x.contains('+')));
    let Some(pair) = rule
        .filter(|r| text(r, &["status"]) == Some("called"))
        .and_then(|r| text(r, &["genotype"]))
        .filter(|g| term_ok(g, Some("APOE")))
        .map(str::to_owned)
    else {
        return false;
    };
    let mut variants = Vec::new();
    for site in ctx.panels.apoe.clone() {
        let row = rows
            .iter()
            .find(|r| text(r, &["rsid"]) == Some(site.rsid.as_str()));
        let status = row
            .and_then(|r| text(r, &["status"]))
            .unwrap_or("not_covered");
        let genotype = row.and_then(|r| text(r, &["genotype"])).unwrap_or_default();
        match site_variant(ctx, &site, status, genotype) {
            Ok(v) => variants.push(v),
            Err(e) => {
                ctx.warn(format!(
                    "APOE: left out, no VRS identifier for {} ({e})",
                    site.rsid
                ));
                return false;
            }
        }
    }
    let e4 = pair.contains("e4");
    let reading = rule.and_then(|r| text(r, &["reading"])).unwrap_or_default();
    let fact = obj([
        ("id", s(&fact_id("risk_marker", "APOE", "APOE"))),
        ("category", s("risk_marker")),
        ("gene", s("APOE")),
        ("variants", Value::Array(variants)),
        ("value", obj([("haplotype", s(&pair))])),
        (
            "summary",
            s(&clean_text(&format!(
                "APOE {pair}. {reading} It is not a diagnosis."
            ))),
        ),
        (
            "evidence",
            obj([
                ("level", s("E2")),
                ("native", s("replicated association with effect size")),
                (
                    "pmids",
                    Value::Array(vec![Value::Int(8346443), Value::Int(9343467)]),
                ),
            ]),
        ),
        (
            "confidence",
            obj([
                ("level", s(if ctx.vcf_only { "medium" } else { "high" })),
                ("basis", s("both sites read from the gVCF")),
            ]),
        ),
        // Every APOE result is adult-onset, e4 or not: a hidden row only
        // when e4 is there would itself say e4 is there.
        (
            "sensitivity",
            obj([
                ("level", s("adult_onset")),
                ("reason", s(if e4 { "APOE e4" } else { "APOE result" })),
            ]),
        ),
        ("origin", origin(summary, "traits", "42")),
    ]);
    ctx.push(fact);
    true
}

/// Lp(a) from step 46 (the KIV-2 count) and step 42's two LPA sites. Only
/// what was read goes in: a site with no step 42 row is not cited, the rs10455872
/// G count needs a called genotype, and with neither a KIV-2 count nor a
/// called site there is no fact. `None` when written, else why not.
fn lpa_fact(ctx: &mut Ctx<'_>, summary: &Value) -> Option<&'static str> {
    let Some(lpa) = section(summary, "lpa") else {
        return Some("the Lp(a) step (46) did not run");
    };
    let mut variants = Vec::new();
    let mut called = Vec::new();
    for site in ctx.panels.lpa.clone() {
        let Some(row) = list(lpa, &["variants"])
            .iter()
            .find(|r| text(r, &["rsid"]) == Some(site.rsid.as_str()))
        else {
            continue;
        };
        let status = text(row, &["status"]).unwrap_or_default();
        let genotype = text(row, &["genotype"]).unwrap_or_default();
        if status == "called" {
            called.push(site.rsid.clone());
        }
        match site_variant(ctx, &site, status, genotype) {
            Ok(v) => variants.push(v),
            Err(e) => ctx.leave_out(
                "LPA",
                &format!("LPA {}", site.rsid),
                &format!("no VRS identifier ({e})"),
            ),
        }
    }
    let copies = (text(lpa, &["status"]) == Some("estimated"))
        .then(|| number(get(lpa, &["kiv2_copies"])))
        .flatten();
    if copies.is_none() && called.is_empty() {
        return Some(
            "neither the KIV-2 count (step 46) nor the two LPA sites (step 42) could be read",
        );
    }
    let mut value = obj([]);
    let mut parts = Vec::new();
    if let Some(n) = og_summary::lpa::evidence(lpa).g_copies {
        put(&mut value, "risk_alleles", Value::Int(n));
        parts.push(format!(
            "{n} G {} at {}",
            if n == 1 { "copy" } else { "copies" },
            og_summary::lpa::G_MARKER
        ));
    }
    let c_called = called.iter().any(|rsid| rsid == og_summary::lpa::C_MARKER);
    if c_called {
        parts.push(
            "rs3798220 genotype observed; association varies across study populations".to_owned(),
        );
    }
    if let Some(c) = copies {
        put(&mut value, "kiv2_copies", Value::Float(c));
        let (lo, hi) = (
            number(get(lpa, &["ci95_low"])),
            number(get(lpa, &["ci95_high"])),
        );
        let mut kiv2 = format!("KIV-2 about {c} copies");
        if let (Some(lo), Some(hi)) = (lo, hi) {
            put(&mut value, "kiv2_ci95_low", Value::Float(lo));
            put(&mut value, "kiv2_ci95_high", Value::Float(hi));
            kiv2.push_str(&format!(" (95% interval {lo} to {hi})"));
        }
        if text(lpa, &["class"]) == Some("low") {
            kiv2.push_str(", a low total count associated with higher Lp(a) on average");
        }
        parts.push(kiv2);
    } else {
        parts.push("KIV-2 count not estimated".to_owned());
    }
    // genomics.md 2.1: a finding that cites one site is keyed by its VRS
    // identifier, so when one LPA site is left out the other one keys it.
    let key = match variants.as_slice() {
        [one] => text(one, &["vrs_id"]).unwrap_or("LPA").to_owned(),
        _ => "LPA".to_owned(),
    };
    let mut fact = obj([
        ("id", s(&fact_id("risk_marker", "LPA", &key))),
        ("category", s("risk_marker")),
        ("gene", s("LPA")),
    ]);
    if !variants.is_empty() {
        put(&mut fact, "variants", Value::Array(variants));
    }
    put(&mut fact, "value", value);
    put(
        &mut fact,
        "summary",
        s(&clean_text(&format!("LPA: {}.", parts.join("; ")))),
    );
    put(
        &mut fact,
        "evidence",
        obj([
            ("level", s("E2")),
            ("native", s("replicated association with effect size")),
            (
                "pmids",
                Value::Array(vec![Value::Int(20032323), Value::Int(27831500)]),
            ),
        ]),
    );
    let basis = if copies.is_some() {
        "KIV-2 count is a read-depth estimate with an interval"
    } else {
        "observed LPA marker genotypes only"
    };
    put(
        &mut fact,
        "confidence",
        obj([("level", s("medium")), ("basis", s(basis))]),
    );
    let mut limitations = vec![s("A blood test measures Lp(a).")];
    if c_called {
        limitations.push(s(og_summary::lpa::C_MARKER_CAVEAT));
    }
    put(&mut fact, "limitations", Value::Array(limitations));
    put(&mut fact, "sensitivity", obj([("level", s("normal"))]));
    put(&mut fact, "origin", origin(summary, "lpa", "46"));
    ctx.push(fact);
    None
}

/// One coverage row.
fn cov(
    id: &str,
    panel: &str,
    state: &str,
    reason: Option<&str>,
    fraction: Option<f64>,
    note: Option<String>,
) -> Value {
    let mut o = obj([
        ("scope", s("gene")),
        ("id", s(id)),
        ("panel", s(panel)),
        ("state", s(state)),
    ]);
    if let Some(r) = reason {
        put(&mut o, "reason", s(r));
    }
    if let Some(f) = fraction {
        put(&mut o, "fraction_callable", Value::Float(f));
    }
    if let Some(n) = note {
        put(&mut o, "note", s(&clean_text(&n)));
    }
    o
}

fn unread_exon_note(e: &Value, min_share: f64, limit: usize) -> Option<String> {
    let exon = text(e, &["worst_exon", "exon"])?;
    let share = number(get(e, &["worst_exon", "share"]))?;
    let percent = format_percent(share, min_share);
    let suffix = format!(" was not read ({percent}% callable)");
    let max_name = limit.saturating_sub("Exon ".len() + suffix.chars().count());
    let name: String = exon.chars().take(max_name).collect();
    Some(format!("Exon {name}{suffix}"))
}

fn dedicated_caller_note(e: &Value) -> Option<String> {
    let owner = text(e, &["owner"])?;
    let caller = match text(e, &["owner_step"]) {
        Some(step) => format!("{owner}, step {step}"),
        None => owner.to_owned(),
    };
    let (prefix, suffix) = match OwnerStatus::from_row(e) {
        OwnerStatus::Ran => ("the dedicated caller (", ") ran"),
        OwnerStatus::NotRun => ("the dedicated caller (", ") did not run"),
        OwnerStatus::Earlier => (
            "the dedicated caller (",
            ") has a result from an earlier run",
        ),
        OwnerStatus::Unknown => ("run status of the dedicated caller (", ") is unknown"),
    };
    // Bound a saved caller label so both the status and an exon can fit.
    let max_caller = MAX_TEXT / 2 - prefix.len() - suffix.len();
    let caller: String = caller.chars().take(max_caller).collect();
    Some(format!("{prefix}{caller}{suffix}"))
}

/// The callability catalogue's verdict on a gene short reads did not read.
fn callability_row(id: &str, panel: &str, e: &Value, min_share: f64) -> Value {
    let share = number(get(e, &["share"]));
    let reasons: Vec<&str> = list(e, &["reasons"])
        .iter()
        .filter_map(|r| match r {
            Value::Str(t) => Some(t.as_str()),
            _ => None,
        })
        .collect();
    let current_owner_run =
        text(e, &["owner"]).is_some() && OwnerStatus::from_row(e) == OwnerStatus::Ran;
    let state = if share.is_some_and(has_callable_bases) || current_owner_run {
        "partial"
    } else {
        "not_assessed"
    };
    let Some(share) = share else {
        return cov(
            id,
            panel,
            state,
            Some("other"),
            None,
            Some("not on the reference this run used".to_owned()),
        );
    };
    let reason = if reasons
        .iter()
        .any(|r| matches!(*r, "segdup" | "collapsed" | "false_duplication"))
    {
        "paralog"
    } else if reasons.contains(&"ALT-only") {
        "other"
    } else {
        "low_depth"
    };
    let percent = format_percent(share, min_share);
    let mut note =
        format!("{percent}% of the gene had 10 or more reads of mapping quality 20 or more");
    if !reasons.is_empty() {
        note.push_str(&format!(" ({})", reasons.join(", ")));
    }
    cov(id, panel, state, Some(reason), Some(share), Some(note))
}

/// Every gene of the fixed panels once (ACMG SF, then CPIC, then carrier),
/// then every catalogue gene the run could not read.
fn coverage(ctx: &Ctx<'_>, summary: &Value) -> Vec<Value> {
    let call = section(summary, "callability");
    let mut unread: BTreeMap<String, &Value> = BTreeMap::new();
    if let Some(c) = call {
        for e in list(c, &["not_read"])
            .iter()
            .chain(list(c, &["not_read_owned"]))
        {
            if let Some(g) = text(e, &["gene"]) {
                unread.insert(g.to_owned(), e);
            }
        }
    }
    let min_share = call
        .and_then(|c| number(get(c, &["min_share"])))
        .unwrap_or(CALLABLE_SHARE);
    let clinvar = section(summary, "clinvar").is_some();
    let cpic = section(summary, "cpic");
    let hla = section(summary, "hla");
    // A gene counts as assessed by the ClinVar screen only with evidence
    // that its reads were there: the callability catalogue ran, and the
    // genome's mean depth reached its depth floor.
    let min_depth = call
        .and_then(|c| number(get(c, &["min_depth"])))
        .unwrap_or(10.0);
    let depth = section(summary, "coverage").and_then(|c| number(get(c, &["mean_depth"])));
    let unproven: Option<(&str, String)> = match (call, depth) {
        (None, _) => Some((
            "not_run",
            "gene callability (step 16b) did not run, so whether this gene was read is not known"
                .to_owned(),
        )),
        (_, None) => Some((
            "not_run",
            "the coverage step (16) did not report a mean depth, so whether this gene was read is not known"
                .to_owned(),
        )),
        (_, Some(d)) if d < min_depth => Some((
            "low_depth",
            format!("the genome's mean depth is {d}, below the {min_depth} reads a gene needs"),
        )),
        _ => None,
    };
    let mut rows = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    let screen = |gene: &str, panel: &str| -> Value {
        if !clinvar {
            return cov(
                gene,
                panel,
                "not_assessed",
                Some("not_run"),
                None,
                Some("the ClinVar screen (step 06) did not run".to_owned()),
            );
        }
        match (unread.get(gene), &unproven) {
            (Some(e), _) => callability_row(gene, panel, e, min_share),
            (None, Some((reason, note))) => cov(
                gene,
                panel,
                "not_assessed",
                Some(reason),
                None,
                Some(note.clone()),
            ),
            (None, None) => cov(gene, panel, "assessed", None, None, None),
        }
    };
    let hide = secondary_findings::filtered(summary);
    for (gene, _) in &ctx.panels.acmg {
        if hide && secondary_findings::hides(gene) {
            // Only CPIC can report coverage for an opted-out gene.
            if !ctx.panels.cpic.contains(gene) {
                seen.insert(gene.clone());
            }
        } else if seen.insert(gene.clone()) {
            rows.push(screen(gene, if hide { "other" } else { ACMG_SF }));
        }
    }
    for gene in &ctx.panels.cpic {
        if !seen.insert(gene.clone()) {
            continue;
        }
        let row = if gene.starts_with("HLA-") {
            let typed = hla.is_some_and(|h| {
                list(h, &["loci"]).iter().any(|l| {
                    text(l, &["gene"]) == Some(gene.as_str()) && !list(l, &["alleles"]).is_empty()
                })
            });
            if typed {
                cov(gene, "cpic", "assessed", None, None, None)
            } else {
                cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("not_run"),
                    None,
                    Some("HLA typing (step 08) did not type this gene".to_owned()),
                )
            }
        } else if let Some(c) = cpic {
            let r = list(c, &["genes"])
                .iter()
                .find(|r| text(r, &["gene"]) == Some(gene.as_str()));
            // A call PharmCAT's table does not hold (CYP2D6 from step 36):
            // the agreed call of two read-level callers, or a probable one.
            let own = ctx.facts.iter().find(|f| {
                text(f, &["category"]) == Some("pgx") && text(f, &["gene"]) == Some(gene.as_str())
            });
            let agreed = own.is_some_and(|f| {
                list(f, &["evidence", "tools"])
                    .iter()
                    .any(|t| matches!(t, Value::Str(x) if x == "Cyrius"))
            });
            match r.and_then(|r| text(r, &["status"])) {
                None => cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("not_run"),
                    None,
                    Some("PharmCAT does not call this gene".to_owned()),
                ),
                Some("not called") if agreed => cov(gene, "cpic", "assessed", None, None, None),
                Some("not called") if own.is_some() => cov(
                    gene,
                    "cpic",
                    "partial",
                    Some("other"),
                    None,
                    Some("a probable call from one caller; PharmCAT made none".to_owned()),
                ),
                Some("not called") => cov(
                    gene,
                    "cpic",
                    "not_assessed",
                    Some("required_positions_missing"),
                    None,
                    Some("PharmCAT made no call".to_owned()),
                ),
                Some(_) => cov(gene, "cpic", "assessed", None, None, None),
            }
        } else {
            cov(
                gene,
                "cpic",
                "not_assessed",
                Some("not_run"),
                None,
                Some("the PGx steps (07, 27) did not run".to_owned()),
            )
        };
        // A call stands on the sites that define it. The rest of a carrier
        // gene is the ClinVar screen's, and a gene step 16b could not read
        // keeps that verdict: neither reads "assessed" on the call alone.
        let rest = if gene.starts_with("HLA-") || (hide && secondary_findings::hides(gene)) {
            None
        } else if ctx.panels.carrier_gene(gene).is_some() {
            Some(screen(gene, "carrier"))
        } else {
            unread
                .get(gene)
                .map(|e| callability_row(gene, "cpic", e, min_share))
        };
        let rest = rest.filter(|r| text(r, &["state"]) != Some("assessed"));
        let mut row = row;
        if let Some(rest) = rest
            && let Some(why) = text(&rest, &["note"])
        {
            // An assessed call takes the rest's reason and callable share
            // (step 16b's paralog and 41%, say); a row already partial for
            // its own reason keeps "other", as it has two.
            let (note, from) = match (text(&row, &["state"]), text(&row, &["note"])) {
                (Some("assessed"), _) => (
                    Some(format!(
                        "the PGx call stands on the sites that define it; for the rest of the gene, {why}"
                    )),
                    Some(&rest),
                ),
                (Some("partial"), Some(old)) => (
                    Some(format!("{old}; for the rest of the gene, {why}")),
                    None,
                ),
                _ => (None, None),
            };
            if let Some(note) = note {
                put(&mut row, "state", s("partial"));
                put(
                    &mut row,
                    "reason",
                    s(from.and_then(|r| text(r, &["reason"])).unwrap_or("other")),
                );
                if let Some(f) = from.and_then(|r| get(r, &["fraction_callable"])) {
                    put(&mut row, "fraction_callable", f.clone());
                }
                put(&mut row, "note", s(&clean_text(&note)));
            }
        }
        rows.push(row);
    }
    for c in &ctx.panels.carrier {
        if seen.insert(c.span.gene.clone()) {
            rows.push(screen(&c.span.gene, "carrier"));
        }
    }
    if call.is_none() {
        rows.push(obj([
            ("scope", s("panel")),
            ("id", s("callability")),
            ("panel", s("callability")),
            ("state", s("not_assessed")),
            ("reason", s("not_run")),
            ("note", s("gene callability (step 16b) did not run, so hard genes the run could not read are not listed")),
        ]));
    }
    for (gene, e) in &unread {
        if seen.insert(gene.clone()) {
            rows.push(callability_row(gene, "callability", e, min_share));
        }
    }
    // A gene with a PGx or HLA call that no panel names (CYP3A4 has DPWG
    // guidance only) gets a row; a low-confidence call is partial. A gene
    // with a call never reads "not assessed" beside it (the ClinVar screen
    // could not show CACNA1S was read, but PharmCAT called its sites), nor
    // "assessed" when PharmCAT could not call one allele.
    for f in &ctx.facts {
        let (Some(gene), Some(cat @ ("pgx" | "hla"))) =
            (text(f, &["gene"]), text(f, &["category"]))
        else {
            continue;
        };
        if seen.insert(gene.to_owned()) {
            rows.push(match text(f, &["confidence", "level"]) {
                Some("low") => cov(
                    gene,
                    "other",
                    "partial",
                    Some("other"),
                    None,
                    text(f, &["confidence", "basis"]).map(str::to_owned),
                ),
                _ => cov(gene, "other", "assessed", None, None, None),
            });
        }
        let Some(r) = rows.iter_mut().find(|r| text(r, &["id"]) == Some(gene)) else {
            continue;
        };
        let old = text(r, &["note"]).map(str::to_owned);
        let note = match text(r, &["state"]) {
            Some("not_assessed") => {
                let what = if cat == "pgx" {
                    "PGx call"
                } else {
                    "HLA typing"
                };
                format!(
                    "the {what} stands on the sites that define it; for the rest of the gene, {}",
                    old.as_deref().unwrap_or("not assessed")
                )
            }
            Some("assessed") if text(f, &["value", "call_state"]) == Some("no_call") => {
                "PharmCAT could not call one allele".to_owned()
            }
            _ => continue,
        };
        put(r, "state", s("partial"));
        put(r, "reason", s("other"));
        put(r, "note", s(&clean_text(&note)));
    }
    // A call the file leaves out makes its gene partial, never "assessed,
    // no finding"; a gene or locus no panel names gets a row of its own.
    for (id, note) in &ctx.left_out {
        let row = rows
            .iter_mut()
            .find(|r| text(r, &["id"]) == Some(id.as_str()));
        match row {
            Some(r) => {
                // A gene with a call the file left out is partial, never
                // "assessed" nor "not assessed": the call was made.
                if text(r, &["state"]) != Some("partial") {
                    put(r, "state", s("partial"));
                    put(r, "reason", s("other"));
                }
                let n = match text(r, &["note"]) {
                    Some(old) => format!("{old}; {note}"),
                    None => note.clone(),
                };
                put(r, "note", s(&clean_text(&n)));
            }
            None => {
                let mut r = cov(
                    id,
                    "other",
                    "partial",
                    Some("other"),
                    None,
                    Some(note.clone()),
                );
                if id.contains(':') {
                    put(&mut r, "scope", s("locus"));
                }
                rows.push(r);
            }
        }
    }
    // Keep the panel's state and reason. Add the independent coverage facts
    // after the row is built so every panel keeps the same evidence.
    for row in &mut rows {
        let Some(e) = text(row, &["id"]).and_then(|gene| unread.get(gene)) else {
            continue;
        };
        let caller = dedicated_caller_note(e);
        let caller_len = caller.as_ref().map_or(0, |note| note.chars().count() + 2);
        let exon = unread_exon_note(e, min_share, MAX_TEXT - caller_len);
        let evidence = [caller, exon]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join(". ");
        if evidence.is_empty() {
            continue;
        }
        let room = MAX_TEXT.saturating_sub(evidence.chars().count() + 2);
        let prefix: String = text(row, &["note"])
            .unwrap_or_default()
            .chars()
            .take(room)
            .collect();
        let prefix = prefix.trim_end_matches(|c: char| c == '.' || c.is_whitespace());
        let note = if prefix.is_empty() {
            evidence
        } else {
            format!("{prefix}. {evidence}")
        };
        put(row, "note", s(&clean_text(&note)));
    }
    rows
}

/// A locus the run did not assess, as a coverage row.
fn locus(id: &str, why: &str) -> Value {
    let reason = if why.contains("did not run") {
        "not_run"
    } else {
        "other"
    };
    obj([
        ("scope", s("locus")),
        ("id", s(id)),
        ("panel", s("other")),
        ("state", s("not_assessed")),
        ("reason", s(reason)),
        ("note", s(why)),
    ])
}

/// The database versions of the run: the manifest's `data` rows, PharmCAT's
/// version and data version, and the ACMG SF list.
fn db_versions(summary: &Value, dir: &Path) -> Value {
    let mut m = obj([]);
    for row in list(summary, &["manifest"]) {
        if let Value::Array(c) = row
            && let [Value::Str(kind), Value::Str(key), Value::Str(val)] = c.as_slice()
            && kind == "data"
        {
            put(&mut m, key, s(val));
        }
    }
    if let Some(Value::Str(c)) = get(&m, &["clinvar_file_date"]).cloned() {
        put(
            &mut m,
            "clinvar",
            s(c.split_whitespace().next().unwrap_or_default()),
        );
    }
    if let Some(v) = section(summary, "pharmcat").and_then(|d| text(d, &["version"])) {
        put(&mut m, "pharmcat", s(v));
    }
    let report = get(summary, &["sections", "pharmcat", "source"])
        .and_then(|p| match p {
            Value::Str(p) => std::fs::read_to_string(dir.join(p)).ok(),
            _ => None,
        })
        .and_then(|t| json::loads(&t).ok());
    if let Some(dv) = report.as_ref().and_then(|r| text(r, &["dataVersion"])) {
        put(&mut m, "pharmcat_data", s(dv));
        // PharmCAT's data release carries the CPIC tables it quotes.
        put(&mut m, "cpic", s(dv.get(..10).unwrap_or(dv)));
    }
    put(&mut m, "acmg_sf", s("v3.3"));
    m
}

/// The calls VCF and gVCF with their tabix indexes, by hash.
fn files(sample: &str, dir: &Path) -> Result<Vec<Value>, String> {
    let mut out = Vec::new();
    for (role, rel) in [
        ("calls_vcf", format!("vcf/{sample}.vcf.gz")),
        ("gvcf", format!("vcf/{sample}.g.vcf.gz")),
    ] {
        let (path, index) = (dir.join(&rel), dir.join(format!("{rel}.tbi")));
        if !path.is_file() || !index.is_file() {
            continue;
        }
        let (sha, bytes) = file_sha256(&path)?;
        let (isha, _) = file_sha256(&index)?;
        out.push(obj([
            ("role", s(role)),
            ("path", s(&rel)),
            ("sha256", s(&sha)),
            ("index_path", s(&format!("{rel}.tbi"))),
            ("index_sha256", s(&isha)),
            ("bytes", Value::Int(i128::from(bytes))),
        ]));
    }
    Ok(out)
}

/// The facts document of the sample folder `dir`.
pub fn build(
    sample: &str,
    dir: &Path,
    panels: &Panels,
    genome: &mut dyn Genome,
) -> Result<Built, String> {
    let path = dir.join("summary.json");
    let raw = std::fs::read_to_string(&path)
        .map_err(|e| format!("{}: {e} (step 24 writes it)", path.display()))?;
    let summary = load_summary(&raw).map_err(|e| format!("{}: {e}", path.display()))?;
    let hide = secondary_findings::filtered(&summary);
    if !secondary_findings::enabled(dir).map_err(|e| e.to_string())? && !hide {
        return Err("secondary findings are off. Generate a filtered summary first.".into());
    }
    // The folder's own sample, or the file would carry one person's
    // findings under another's name.
    if let Some(named) = text(&summary, &["sample"]).filter(|n| *n != sample) {
        return Err(format!(
            "{}: the summary of sample {named}, not {sample}",
            path.display()
        ));
    }
    // OwnHealth's schema holds a sample id of at most 64 characters, and
    // the file must carry the folder's own name, never a shortened one.
    if sample.chars().count() > 64 {
        return Err(format!(
            "the sample name {sample} has {} characters; the OwnHealth file holds at most 64",
            sample.chars().count()
        ));
    }
    let declared = match text(&summary, &["run", "declared_sex"]) {
        Some("female") => "female",
        Some("male") => "male",
        _ => "unknown",
    };
    // Reads were there when a section that needs the BAM is: the read
    // count (alignment), the depth (mosdepth) or the callability catalogue.
    // A run that starts from a BAM has no read count but has the other two.
    let reads = ["read_count", "coverage", "callability"]
        .iter()
        .any(|k| section(&summary, k).is_some());
    let mut ctx = Ctx {
        panels,
        genome,
        facts: Vec::new(),
        ids: HashSet::new(),
        warnings: Vec::new(),
        vcf_only: !reads,
        left_out: Vec::new(),
    };
    clinvar_facts(&mut ctx, sample, dir, &summary);
    pgx_facts(&mut ctx, sample, dir, &summary);
    hla_facts(&mut ctx, sample, dir, &summary);
    prs_facts(&mut ctx, &summary);
    let apoe = apoe_fact(&mut ctx, &summary);
    let lpa = lpa_fact(&mut ctx, &summary);
    let mut cover = coverage(&ctx, &summary);
    if !apoe {
        cover.push(locus(
            "APOE",
            "the traits panel (step 42) did not read both APOE sites",
        ));
    }
    if let Some(why) = lpa {
        cover.push(locus("LPA", why));
    }
    if section(&summary, "prs").is_none() {
        cover.push(obj([
            ("scope", s("panel")),
            ("id", s("prs")),
            ("panel", s("other")),
            ("state", s("not_assessed")),
            ("reason", s("not_run")),
            ("note", s("polygenic scores (step 25) did not run")),
        ]));
    }
    let generated = text(&summary, &["generated_utc"])
        .and_then(iso_utc)
        .ok_or_else(|| {
            format!(
                "{}: generated_utc is not 'YYYY-MM-DD HH:MM UTC'",
                path.display()
            )
        })?;
    let manifest = |key: &str| -> Option<String> {
        list(&summary, &["manifest"]).iter().find_map(|r| match r {
            Value::Array(c) => match c.as_slice() {
                [Value::Str(k), Value::Str(n), Value::Str(v)] if k == "run" && n == key => {
                    Some(v.clone())
                }
                _ => None,
            },
            _ => None,
        })
    };
    let mut provenance = obj([
        ("pipeline", s("OwnGenome")),
        (
            "version",
            s(&manifest("pipeline_version").unwrap_or_else(|| "unknown".to_owned())),
        ),
    ]);
    if let Some(c) = manifest("git_commit") {
        put(&mut provenance, "commit", s(&c));
    }
    put(&mut provenance, "generated_utc", s(&generated));
    put(&mut provenance, "db_versions", db_versions(&summary, dir));
    // An exome by og summary's Coverage::read rule: the run manifest says WES
    // first, else og summary read the mean depth over the capture regions
    // (`on_target`: mosdepth's regions are a capture). The manifest row alone
    // counts when no coverage section is ok (mosdepth not in --tools).
    let exome = manifest("model_type").as_deref() == Some("WES")
        || section(&summary, "coverage")
            .is_some_and(|c| matches!(get(c, &["on_target"]), Some(Value::Bool(true))));
    let mut assay = obj([
        (
            "type",
            s(match (reads, exome) {
                (false, _) => "vcf_only",
                (true, true) => "wes",
                (true, false) => "wgs",
            }),
        ),
        ("build", s("GRCh38")),
    ]);
    if let Some(d) = section(&summary, "coverage").and_then(|c| number(get(c, &["mean_depth"]))) {
        put(&mut assay, "mean_depth", Value::Float(d));
    }
    let doc = obj([
        ("schema", s("ownhealth.genome-facts/v1")),
        (
            "subject",
            obj([("sample_id", s(sample)), ("declared_sex", s(declared))]),
        ),
        ("assay", assay),
        ("provenance", provenance),
        (
            "files",
            Value::Array(if hide {
                Vec::new()
            } else {
                files(sample, dir)?
            }),
        ),
        ("coverage", Value::Array(cover)),
        ("facts", Value::Array(std::mem::take(&mut ctx.facts))),
    ]);
    Ok(Built {
        doc,
        warnings: ctx.warnings,
    })
}

#[cfg(test)]
mod trans_id_tests {
    use super::*;

    #[test]
    fn reassigns_a_cited_id_when_only_an_earlier_pair_has_a_free_endpoint() {
        let endpoints = [["A", "B"], ["C", "D"], ["A", "C"], ["B", "D"], ["B", "C"]];
        let mut assigned = HashMap::new();
        let reserved = HashSet::new();
        for pair in 0..4 {
            assert!(assign_trans_id(
                pair,
                &endpoints,
                &mut assigned,
                &reserved,
                &mut HashSet::new()
            ));
        }
        assert_eq!(assigned.len(), 4);
        assert_eq!(assigned.values().copied().collect::<HashSet<_>>().len(), 4);
        assert!(
            assigned
                .iter()
                .all(|(id, pair)| endpoints[*pair].contains(id))
        );
        let before = assigned.clone();
        assert!(!assign_trans_id(
            4,
            &endpoints,
            &mut assigned,
            &reserved,
            &mut HashSet::new()
        ));
        assert_eq!(assigned, before);
    }
}
