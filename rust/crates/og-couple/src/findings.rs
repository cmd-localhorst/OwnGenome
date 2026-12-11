//! Each partner's carrier findings, one reader per step output: step 06's
//! ClinVar hits, step 19's Delly deletions, step 09's repeats, step 35's
//! SMN1 copy number and CYP21A2 table.

use crate::files::{each_line, info_get, int, is_digits, sample_vcf};
use crate::list::{CarrierList, GeneIndex};
use og_io::Utf8;
use og_pedigree::{Die, Par};
use og_steps::sv::{
    DEPTH_MIN_SIZE, Rdcn, Sex, SvKind, delly_par, depth_contradicts, sample_call_holds,
};
use og_summary::collect::clinvar::{Condition, Floor, Hit, floor_values};
use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::sync::LazyLock;

/// A structural variant is 50 bp or longer. A shorter Delly deletion is
/// left to the small-variant caller and counts only through ClinVar.
pub const SV_MIN_SIZE: i64 = 50;
/// A benign loss record of 1% or more (AnnotSV's own `-benignAF` default)
/// is a common deletion.
pub const COMMON_AF: f64 = 0.01;
/// A Delly deletion matches a common one when each covers at least half
/// of the other.
pub const COMMON_OVERLAP_PERCENT: i64 = 50;
/// A Delly deletion longer than this needs read depth to show the loss
/// (`og_steps::sv::depth_contradicts`).
pub const DEPTH_MIN: i64 = DEPTH_MIN_SIZE;
/// The repeat loci of the list: the smallest repeat count counted as a
/// carrier finding, and the repeat unit.
const REPEATS: [(&str, i64, &str); 2] = [("FMR1", 55, "CGG"), ("FXN", 66, "GAA")];
/// GRCh38's pseudoautosomal regions as a BED (0-based start, end), the rows
/// of `assets/par_grch38.bed`: the screen's PARs when no `--par-bed` is
/// given, so a male's call in PAR1 is never read as hemizygous.
pub const GRCH38_PAR: [(&str, i64, i64); 4] = [
    ("chrX", 10000, 2781479),
    ("chrX", 155701382, 156030895),
    ("chrY", 10000, 2781479),
    ("chrY", 56887902, 57217415),
];

/// The pseudoautosomal regions the screen reads: the `--par-bed` file, or
/// GRCh38's when none is given.
pub enum Pars {
    File(Par),
    Grch38,
}

impl Pars {
    pub fn read(path: Option<&str>) -> Result<Pars, Die> {
        Ok(match path {
            Some(p) => Pars::File(Par::read(Some(p))?),
            None => Pars::Grch38,
        })
    }

    /// Whether the 1-based `pos` on `chrom` is in a PAR.
    pub fn contains(&self, chrom: &str, pos: i64) -> bool {
        match self {
            Pars::File(p) => p.contains(chrom, pos),
            Pars::Grch38 => GRCH38_PAR
                .iter()
                .any(|&(c, s, e)| c == chrom && s < pos && pos <= e),
        }
    }
}

/// One carrier finding of one person in one gene.
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub gene: String,
    pub text: String,
    /// On how many of the person's copies: 1 or 2.
    pub copies: u8,
    /// The name of a low-function allele of the list's severity column: it
    /// counts only beside a full loss of function in the partner.
    pub hypomorph: Option<String>,
    /// A call below step 06's floor (GQ or DP): it still counts, marked.
    pub low: bool,
    /// A single condition from an unambiguous P/LP ClinVar record.
    pub condition: Option<Condition>,
    /// FMR1 CGG evidence has its own transmission rules.
    pub fmr1_repeat: Option<usize>,
    /// Expanded FMR1 alleles whose interval lies in the premutation band.
    pub fmr1_premutations: u8,
    /// A complete genotype eligible for a transmission model.
    pub modelable_gt: bool,
}

impl Finding {
    pub fn new(gene: &str, text: String, copies: u8) -> Finding {
        Finding {
            gene: gene.to_owned(),
            text,
            copies,
            hypomorph: None,
            low: false,
            condition: None,
            fmr1_repeat: None,
            fmr1_premutations: 0,
            modelable_gt: false,
        }
    }
}

/// How many copies a call carries, as the reports word it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Zygosity {
    Het,
    Hom,
    Hemizygous,
}

impl Zygosity {
    pub fn word(self) -> &'static str {
        match self {
            Zygosity::Het => "het",
            Zygosity::Hom => "hom",
            Zygosity::Hemizygous => "hemizygous",
        }
    }

    /// The copies a finding of this zygosity is on.
    pub fn copies(self) -> u8 {
        if self == Zygosity::Het { 1 } else { 2 }
    }
}

fn sex_chrom(chrom: &str) -> bool {
    matches!(chrom, "chrX" | "chrY")
}

/// The zygosity of a GT, or `None` when it carries no alt allele. A `.`
/// allele still counts in the ploidy: step 06 splits a GT 1/2 record into
/// `./1` halves, and each half is one copy, never hom. A haploid call on an
/// autosome (GT `1`) is one copy too: nothing shows that the other copy
/// carries the change. So is a haploid call in a PAR, where a male has two
/// copies as on an autosome.
pub fn zygosity(gt: &str, chrom: &str, sex: Option<&str>, in_par: bool) -> Option<Zygosity> {
    let alleles: Vec<&str> = gt.split(['/', '|']).filter(|a| !a.is_empty()).collect();
    let alt = alleles.iter().filter(|a| !matches!(**a, "0" | ".")).count();
    if alt == 0 {
        return None;
    }
    if sex_chrom(chrom) && sex == Some("male") && !in_par {
        return Some(Zygosity::Hemizygous);
    }
    if alleles.len() == 1 {
        return Some(if sex_chrom(chrom) && !in_par {
            Zygosity::Hemizygous
        } else {
            Zygosity::Het
        });
    }
    Some(if alt == alleles.len() {
        Zygosity::Hom
    } else {
        Zygosity::Het
    })
}

/// One alt allele and one missing one: `1/.`, `./1`, `1|.`.
fn half_call(gt: &str) -> bool {
    let b = gt.as_bytes();
    if b.len() != 3 || !matches!(b[1], b'/' | b'|') {
        return false;
    }
    let alt = |c: u8| (b'1'..=b'9').contains(&c);
    (alt(b[0]) && b[2] == b'.') || (b[0] == b'.' && alt(b[2]))
}

/// A haploid call: one allele, as `1`.
fn haploid(gt: &str) -> bool {
    !gt.is_empty() && !gt.contains(['/', '|'])
}

/// Step 06 gets aggregate VCV classification. Require one named or identified
/// condition before treating it as evidence for an explicit gene–disease pair.
fn single_condition(hit: &Hit) -> Option<Condition> {
    if !matches!(
        hit.significance.as_str(),
        "Pathogenic" | "Likely pathogenic" | "Pathogenic/Likely pathogenic"
    ) {
        return None;
    }
    let mut conditions = hit
        .conditions
        .as_deref()?
        .iter()
        .filter(|c| !c.placeholder() || (c.name.is_empty() && !c.ids.is_empty()));
    let condition = conditions.next()?;
    conditions.next().is_none().then(|| condition.clone())
}

/// The mark of a call below step 06's floor, as the reports word it.
fn low_text(h: &Hit) -> String {
    let vals: Vec<String> = [("GQ", h.gq), ("DP", h.dp)]
        .iter()
        .filter_map(|(k, v)| v.map(|v| format!("{k} {v}")))
        .collect();
    format!("low-confidence call ({}): check the reads", vals.join(", "))
}

/// `1 star`, `2 stars`.
fn stars_text(n: u8) -> String {
    format!("{n} star{}", if n == 1 { "" } else { "s" })
}

/// Q318X as defined by step 35's GRCh38 CYP21A2 PSV catalog.
fn cyp21a2_q318x(hit: &Hit) -> bool {
    static SITE: LazyLock<(String, og_cn::catalog::PsvSite)> = LazyLock::new(|| {
        let row = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../bin/cn_loci.tsv"
        ))
        .lines()
        .find(|row| row.starts_with("CYP21A2\t"))
        .expect("the bundled copy-number catalog contains CYP21A2");
        let locus = og_cn::catalog::parse_row(&row.split('\t').collect::<Vec<_>>())
            .expect("the bundled CYP21A2 catalog row is valid");
        let site = locus
            .psv
            .into_iter()
            .find(|site| site.name == "PSV_Q318X")
            .expect("CYP21A2 defines the Q318X PSV");
        (locus.chrom, site)
    });
    let (chrom, site) = &*SITE;
    plain_chrom(&hit.chrom) == plain_chrom(chrom)
        && i64::try_from(hit.pos).ok() == Some(site.gene_pos + 1)
        && hit.reference.as_bytes().eq_ignore_ascii_case(&site.gene)
        && hit.alt.as_bytes().eq_ignore_ascii_case(&site.pseudo)
}

/// Step 06's hits of one person.
pub struct Clinvar {
    pub findings: Vec<Finding>,
    /// Every hit, in a listed gene or not.
    pub total: usize,
    /// Evidence that cannot establish carrier status on its own, including
    /// low-function alleles, pseudodeficiency alleles, and unassigned Q318X.
    pub aside: Vec<String>,
}

/// Step 06's hits in listed genes. Preserve uncertain and low-function
/// alleles for review without using them in a transmission model.
pub fn clinvar(
    path: &str,
    sample: &str,
    list: &CarrierList,
    sex: Option<&str>,
    par: &Pars,
) -> Result<Clinvar, Die> {
    let mut out = Clinvar {
        findings: Vec::new(),
        total: 0,
        aside: Vec::new(),
    };
    let mut held_genes = HashSet::new();
    let floor = Cell::new(Floor::default());
    let array = Cell::new(false);
    let leading_phase = Cell::new(false);
    let metadata = |line: &str| {
        if let Some(version) = line.strip_prefix("##fileformat=VCFv4.") {
            leading_phase.set(version.parse::<u32>().is_ok_and(|minor| minor >= 4));
        }
        if og_summary::collect::clinvar::array_source(line) {
            array.set(true);
        }
        if line.starts_with("##PGP_CALL_FLOOR=") {
            let mut values = floor.get();
            floor_values(line, false, &mut values);
            floor.set(values);
        }
    };
    let record = |r: &[&str], column: usize| {
        let selected = r[..9].iter().copied().chain([r[column]]);
        let owned: Vec<String> = selected.map(str::to_owned).collect();
        let h = Hit::parse_with_source(&owned, floor.get(), array.get())
            .map_err(|e| Die::one(format!("{path}: {e}")))?;
        let sample_field = |field: &str| {
            r[8].split(':')
                .zip(r[column].split(':'))
                .find_map(|(key, value)| (key == field).then_some(value))
        };
        let gt = sample_field("GT").ok_or_else(|| {
            Die::one(format!(
                "{path}: ClinVar VCF for {sample} not assessed: missing GT"
            ))
        })?;
        // VCF 4.4 added a phasing indicator before the first allele. Strip
        // just that indicator so malformed internal separators still fail.
        let gt = if leading_phase.get() {
            gt.strip_prefix(['/', '|']).unwrap_or(gt)
        } else {
            gt
        };
        let allele_count = r[4].split(',').count();
        if !gt.split(['/', '|']).all(|a| {
            a == "."
                || a.parse::<usize>()
                    .is_ok_and(|n| n <= allele_count && n.to_string() == a)
        }) {
            return Err(Die::one(format!(
                "{path}: ClinVar VCF for {sample} not assessed: invalid GT"
            )));
        }
        let has_alt = gt.split(['/', '|']).any(|a| !matches!(a, "." | "0"));
        if !has_alt {
            return Ok(());
        }
        out.total += 1;
        let pos = i64::try_from(h.pos)
            .map_err(|_| Die::one(format!("{path}: POS {} is out of range", h.pos)))?;
        let Some(z) = zygosity(gt, &h.chrom, sex, par.contains(&h.chrom, pos)) else {
            return Ok(());
        };
        let modelable_gt = allele_count == 1
            && match z {
                Zygosity::Het => matches!(gt, "0/1" | "1/0" | "0|1" | "1|0"),
                Zygosity::Hom => matches!(gt, "1/1" | "1|1"),
                Zygosity::Hemizygous => sex == Some("male") && matches!(gt, "1" | "1/1" | "1|1"),
            };
        let variant = format!("{}:{} {}>{}", h.chrom, h.pos, h.reference, h.alt);
        let low = if h.low_confidence {
            format!(", {}", low_text(&h))
        } else {
            String::new()
        };
        for g in h.gene.split(',') {
            let Some(gene) = list.get(g) else { continue };
            if h.call_evidence.is_some() {
                held_genes.insert(gene.name.as_str());
            }
            // A ClinVar classification describes the sequence change. Short
            // reads cannot place it on the sole CYP21A2 copy of a chromosome.
            if g == "CYP21A2" && cyp21a2_q318x(&h) {
                let mut note = format!(
                    "{variant} in CYP21A2 (Q318X), {}. Carrier status requires CYP21A2 copy assignment",
                    h.significance
                );
                if let Some(reason) = h.call_evidence {
                    note.push_str(". ");
                    note.push_str(reason);
                }
                out.aside.push(note);
                continue;
            }
            if let Some(reason) = h.call_evidence {
                out.aside
                    .push(format!("{variant} {} in {g}: {reason}", z.word()));
                continue;
            }
            if let Some(sev) = gene.alleles.get(&h.key()) {
                let kind = sev.kind.as_deref().unwrap_or("");
                out.aside.push(format!(
                    "{variant} {} in {g}: {}, a {kind} allele",
                    z.word(),
                    sev.name
                ));
                if kind == "hypomorph" {
                    let mut f = Finding::new(
                        g,
                        format!(
                            "{variant} {}, {}, a hypomorph allele{low}",
                            z.word(),
                            sev.name
                        ),
                        z.copies(),
                    );
                    f.hypomorph = Some(sev.name.clone());
                    f.low = h.low_confidence;
                    out.findings.push(f);
                }
                continue;
            }
            let ident = match r[2] {
                "." | "" => String::new(),
                id => format!(", ClinVar {id}"),
            };
            // A split half call counts as het (one copy) but reads as the
            // other reports word it.
            let words = if z == Zygosity::Het && half_call(gt) {
                format!("one copy, other copy not called ref ({gt})")
            } else if z == Zygosity::Het && haploid(gt) {
                format!("one copy, a haploid call ({gt})")
            } else {
                z.word().to_owned()
            };
            let names = h
                .conditions
                .iter()
                .flatten()
                .filter(|c| !c.placeholder())
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>()
                .join(" / ");
            let cond = if names.is_empty() {
                String::new()
            } else {
                format!(", {names}")
            };
            let text = format!(
                "{variant} {words}, {}, {}{ident}{cond}{low}",
                h.significance,
                stars_text(h.stars)
            );
            let mut f = Finding::new(g, text, z.copies());
            f.low = h.low_confidence;
            f.modelable_gt = modelable_gt
                && h.gq.is_some()
                && h.dp.is_some()
                && matches!(r[6], "PASS" | ".")
                && sample_field("FT").is_none_or(|ft| matches!(ft, "" | "PASS" | "."))
                && info_get(r[7], "PGP_PART_OF").is_none()
                && info_get(r[7], "PGP_ONE_ALLELE").is_none()
                // The joined row does not verify that its parts are in cis.
                && info_get(r[7], "PGP_JOINED_FROM").is_none();
            // VCV 17011 includes both dominant and recessive assertions.
            // A projected recessive name alone cannot resolve p.Arg75Trp.
            let r75w = g == "GJB2"
                && (r[2].split(';').any(|id| id == "17011")
                    || (plain_chrom(&h.chrom) == "13"
                        && h.pos == 20_189_359
                        && h.reference.eq_ignore_ascii_case("G")
                        && h.alt.eq_ignore_ascii_case("A")));
            if !r75w && !h.gene.contains(',') {
                f.condition = single_condition(&h);
            }
            out.findings.push(f);
        }
        Ok(())
    };
    sample_vcf(path, sample, false, metadata, record)?;
    // A held alternate can leave the supported genotype insufficient for
    // a transmission model, even though the supported finding still counts.
    for finding in &mut out.findings {
        if held_genes.contains(finding.gene.as_str()) {
            finding.modelable_gt = false;
        }
    }
    Ok(out)
}

/// Coding-transcript exons grouped by chromosome and gene, in BED coordinates.
type ExonSpans = (Vec<i64>, Vec<i64>);
pub struct Exons {
    spans: HashMap<String, HashMap<String, ExonSpans>>,
    pub has_unnamed: bool,
}

impl Exons {
    pub fn read(path: &str) -> Result<Exons, Die> {
        let mut by: HashMap<(String, String), Vec<(i64, i64)>> = HashMap::new();
        let mut has_unnamed = false;
        each_line(path, Utf8::Replace, |line| {
            if line.trim().is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                return Ok(());
            }
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 3 {
                has_unnamed = true;
                return Ok(());
            }
            let s = int(c[1].trim(), path)?;
            let e = int(c[2].trim(), path)?;
            if s < 0 || e <= s {
                return Err(Die::one(format!("{path}: invalid exon span {s}-{e}")));
            }
            // The setup BED keeps these coordinates for the cDNA reader.
            // They are outside the coding-transcript coverage assessment.
            if c.get(3).is_some_and(|name| name.trim() == "noncoding") {
                return Ok(());
            }
            let Some(gene) = c
                .get(3)
                .map(|name| name.trim())
                .filter(|name| !matches!(*name, "." | ""))
            else {
                has_unnamed = true;
                return Ok(());
            };
            by.entry((plain_chrom(c[0]).to_owned(), gene.to_owned()))
                .or_default()
                .push((s, e));
            Ok(())
        })?;
        let mut merged = HashMap::<String, HashMap<String, ExonSpans>>::new();
        for ((chrom, gene), mut iv) in by {
            iv.sort_unstable();
            let mut m: Vec<(i64, i64)> = Vec::new();
            for (s, e) in iv {
                match m.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => m.push((s, e)),
                }
            }
            merged
                .entry(chrom)
                .or_default()
                .insert(gene, m.into_iter().unzip());
        }
        Ok(Exons {
            spans: merged,
            has_unnamed,
        })
    }

    pub fn has_gene_names(&self) -> bool {
        !self.spans.is_empty()
    }

    /// How many merged exons for this gene overlap the half-open [s0, e0).
    pub fn hit(&self, chrom: &str, gene: &str, s0: i64, e0: i64) -> usize {
        let Some((starts, ends)) = self
            .spans
            .get(plain_chrom(chrom))
            .and_then(|by| by.get(gene))
        else {
            return 0;
        };
        let i = ends.partition_point(|&e| e <= s0);
        starts[i..].iter().take_while(|&&s| s < e0).count()
    }
}

fn plain_chrom(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// AnnotSV's benign loss set: per chromosome (without `chr`), the records
/// of [`COMMON_AF`] or more, sorted.
pub struct Benign {
    by: HashMap<String, Vec<(i64, i64)>>,
    /// How many records are common.
    pub count: usize,
}

impl Benign {
    /// Reads the BED (chrom, start, end, source, coordinates, AF). A record
    /// without a numeric frequency is not taken as common.
    pub fn read(path: &str) -> Result<Benign, Die> {
        let mut by: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
        let mut count = 0;
        each_line(path, Utf8::Replace, |line| {
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 6
                || line.starts_with('#')
                || line.starts_with("track")
                || !is_digits(c[1])
                || !is_digits(c[2])
            {
                return Ok(());
            }
            let Ok(af) = pycompat::num::parse_float(c[5]) else {
                return Ok(());
            };
            if af >= COMMON_AF {
                by.entry(plain_chrom(c[0]).to_owned())
                    .or_default()
                    .push((int(c[1], path)?, int(c[2], path)?));
                count += 1;
            }
            Ok(())
        })?;
        for v in by.values_mut() {
            v.sort_unstable();
        }
        Ok(Benign { by, count })
    }

    /// Whether the 0-based half-open `[s0, e0)` and a common deletion each
    /// cover at least half of the other.
    pub fn matches(&self, chrom: &str, s0: i64, e0: i64) -> bool {
        let Some(rows) = self.by.get(plain_chrom(chrom)) else {
            return false;
        };
        let size = e0 - s0;
        // A match is at most twice as long, so it starts no earlier than that.
        let from = rows.partition_point(|r| r.0 < s0 - size * 100 / COMMON_OVERLAP_PERCENT - 1);
        rows[from..]
            .iter()
            .take_while(|r| r.0 < e0)
            .any(|&(bs, be)| {
                let ov = e0.min(be) - s0.max(bs);
                ov > 0
                    && ov * 100 >= COMMON_OVERLAP_PERCENT * size
                    && ov * 100 >= COMMON_OVERLAP_PERCENT * (be - bs)
            })
    }
}

/// The Delly deletions set aside over an exon of a listed gene.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct DellySkips {
    /// Shorter than [`SV_MIN_SIZE`].
    pub short: usize,
    /// Longer than [`DEPTH_MIN_SIZE`], and read depth does not show the loss.
    pub no_loss: usize,
    /// Matching a common deletion of the benign set.
    pub common: usize,
}

/// `re.search(r"(?:^|;)KEY=(VALUE)", info)`: the first `KEY=` segment
/// whose value has a match for `value` (the matched part).
fn info_first<'a>(info: &'a str, key: &str, value: fn(&str) -> &str) -> Option<&'a str> {
    info.split(';').find_map(|kv| {
        let v = kv.strip_prefix(key)?.strip_prefix('=')?;
        let m = &v[..value(v).len()];
        (!m.is_empty()).then_some(m)
    })
}

/// `[^;]+`: a segment's value is all of it.
fn whole(v: &str) -> &str {
    v
}

/// `\d+`: the leading digits.
fn digits(v: &str) -> &str {
    &v[..v.bytes().take_while(u8::is_ascii_digit).count()]
}

fn sv_sex(sex: Option<&str>) -> Sex {
    match sex {
        Some("male") => Sex::Male,
        Some("female") => Sex::Female,
        _ => Sex::Unknown,
    }
}

/// PASS Delly deletions overlapping a named coding-transcript exon, and
/// the counts of calls set aside. Overlap alone is candidate evidence.
pub fn delly(
    path: &str,
    sample: &str,
    index: &GeneIndex,
    exons: &Exons,
    sex: Option<&str>,
    par: &Pars,
    benign: Option<&Benign>,
) -> Result<(Vec<Finding>, DellySkips), Die> {
    let mut out = Vec::new();
    let mut skip = DellySkips::default();
    let over_exon = |chrom: &str, pos: i64, end: i64| {
        index
            .overlapping(chrom, pos + 1, end)
            .iter()
            .any(|&(gs, ge, g)| exons.hit(chrom, g, pos.max(gs - 1), end.min(ge)) > 0)
    };
    let record = |r: &[&str], column: usize| {
        if r[6] != "PASS" {
            return Ok(());
        }
        let svtype = info_first(r[7], "SVTYPE", whole);
        let end = info_first(r[7], "END", digits);
        let (Some("DEL"), Some(end)) = (svtype, end) else {
            return Ok(());
        };
        let fmt: Vec<&str> = r[8].split(':').collect();
        let vals: Vec<&str> = r[column].split(':').collect();
        let call_field = |key| {
            fmt.iter()
                .position(|&name| name == key)
                .and_then(|i| vals.get(i).copied())
                .unwrap_or_default()
        };
        let gt = call_field("GT");
        if !sample_call_holds(gt, call_field("FT")) {
            return Ok(());
        }
        let chrom = r[0];
        let pos = int(r[1], path)?;
        let end = int(end, path)?;
        let depth_in_par = delly_par(chrom, pos, end, |chr, offset| par.contains(chr, offset));
        let size = end - pos;
        if size < SV_MIN_SIZE {
            skip.short += usize::from(over_exon(chrom, pos, end));
            return Ok(());
        }
        // Read depth must show the loss of a long deletion: RDCN below the
        // copies a normal region has (og_steps::sv::depth_contradicts).
        if depth_contradicts(
            SvKind::Del,
            chrom,
            size,
            Rdcn::from_format(&fmt, &vals),
            sv_sex(sex),
            depth_in_par,
        ) {
            skip.no_loss += usize::from(over_exon(chrom, pos, end));
            return Ok(());
        }
        // The deleted bases POS+1 to END are the 0-based [POS, END).
        if benign.is_some_and(|b| b.matches(chrom, pos, end)) {
            skip.common += usize::from(over_exon(chrom, pos, end));
            return Ok(());
        }
        for (gs, ge, g) in index.overlapping(chrom, pos + 1, end) {
            let from = pos.max(gs - 1);
            let to = end.min(ge);
            let n = exons.hit(chrom, g, from, to);
            if n == 0 {
                continue;
            }
            let gene_in_par = par.contains(chrom, from + 1) && par.contains(chrom, to);
            let Some(z) = zygosity(gt, chrom, sex, gene_in_par) else {
                continue;
            };
            let span = if size >= 1000 {
                format!("{} kb", pycompat::fmt::fixed(size as f64 / 1000.0, 1))
            } else {
                format!("{size} bp")
            };
            let text = format!(
                "deletion {chrom}:{}-{end} ({span}) {}, {n} exon{} of the gene (Delly candidate)",
                pos + 1,
                z.word(),
                if n == 1 { "" } else { "s" }
            );
            out.push(Finding::new(g, text, z.copies()));
        }
        Ok(())
    };
    sample_vcf(path, sample, false, |_| {}, record)?;
    Ok((out, skip))
}

/// FMR1 and FXN alleles in their expanded range (ExpansionHunter).
pub fn repeats(path: &str, sample: &str, list: &CarrierList) -> Result<Vec<Finding>, Die> {
    let mut out = Vec::new();
    let record = |r: &[&str], column: usize| {
        let locus = info_get(r[7], "VARID")
            .filter(|v| !v.is_empty())
            .or_else(|| info_get(r[7], "REPID"))
            .unwrap_or("");
        let Some(&(_, least, unit)) = REPEATS.iter().find(|(l, _, _)| *l == locus) else {
            return Ok(());
        };
        if !list.contains(locus) {
            return Ok(());
        }
        let fmt: Vec<&str> = r[8].split(':').collect();
        let vals: Vec<&str> = r[column].split(':').collect();
        let cn = fmt
            .iter()
            .position(|k| *k == "REPCN")
            .and_then(|i| vals.get(i));
        if locus == "FMR1" {
            let ci = fmt
                .iter()
                .position(|k| *k == "REPCI")
                .and_then(|i| vals.get(i));
            if let Some(finding) = fmr1(cn.copied().unwrap_or("."), ci.copied(), r[6]) {
                out.push(finding);
            }
            return Ok(());
        }
        let Some(cn) = cn else { return Ok(()) };
        let big: Vec<i64> = cn
            .split('/')
            .filter(|x| is_digits(x))
            .filter_map(|x| x.parse().ok())
            .filter(|&x| x >= least)
            .collect();
        if big.is_empty() {
            return Ok(());
        }
        let two = big.len() > 1;
        let text = format!(
            "{locus} {unit} repeat {cn}, {} allele{} expanded (66 or more) (ExpansionHunter estimate)",
            if two { "two" } else { "one" },
            if two { "s" } else { "" }
        );
        out.push(Finding::new(
            locus,
            text,
            u8::try_from(big.len()).unwrap_or(u8::MAX),
        ));
        Ok(())
    };
    sample_vcf(path, sample, true, |_| {}, record)?;
    Ok(out)
}

/// Each FMR1 repeat estimate and its own interval, including a repeat
/// whose interval reaches the expanded range even if its estimate does not.
fn fmr1(cn: &str, ci: Option<&str>, filter: &str) -> Option<Finding> {
    let band = |n: i64| match n {
        0..=44 => "normal range",
        45..=54 => "intermediate range",
        55..=200 => "premutation range",
        _ => "full mutation range",
    };
    let estimates: Vec<_> = cn.split('/').collect();
    let intervals: Vec<_> = ci
        .unwrap_or("")
        .split('/')
        .map(|r| {
            let (lo, hi) = r.split_once('-')?;
            let (lo, hi) = (lo.parse::<i64>().ok()?, hi.parse::<i64>().ok()?);
            (0 <= lo && lo <= hi).then_some((lo, hi))
        })
        .collect();
    let mut expanded = 0u8;
    let mut premutations = 0u8;
    let mut candidate = intervals.iter().flatten().any(|&(_, hi)| hi >= 55);
    let mut unresolved = !matches!(filter, "PASS" | ".") || intervals.len() != estimates.len();
    let mut alleles = Vec::new();
    for (i, estimate) in estimates.iter().enumerate() {
        let size = estimate.parse::<i64>().ok().filter(|&n| n >= 0);
        let reported_interval = intervals.get(i).copied().flatten();
        candidate |= size.is_some_and(|n| n >= 55);
        let Some(n) = size else {
            unresolved = true;
            let label = reported_interval.map_or_else(
                || "unresolved repeat estimate".to_owned(),
                |(lo, hi)| format!("unresolved repeat estimate ({lo}–{hi} interval)"),
            );
            alleles.push(label);
            continue;
        };
        let interval = reported_interval.filter(|&(lo, hi)| lo <= n && n <= hi);
        let label = if let Some((lo, hi)) = interval {
            expanded += u8::from(lo >= 55);
            premutations += u8::from(lo >= 55 && hi <= 200);
            unresolved |= band(lo) != band(hi);
            if band(lo) == band(hi) {
                format!("{n} CGG ({lo}–{hi}, {})", band(n))
            } else {
                format!("{n} CGG ({lo}–{hi}, unresolved repeat band)")
            }
        } else {
            expanded += u8::from(n >= 55);
            unresolved = true;
            if let Some((lo, hi)) = reported_interval {
                format!(
                    "{n} CGG ({}, reported interval {lo}–{hi} conflicts with the estimate)",
                    band(n)
                )
            } else {
                format!("{n} CGG ({}, no usable interval)", band(n))
            }
        };
        alleles.push(label);
    }
    if !candidate {
        return None;
    }
    for (lo, hi) in intervals.into_iter().skip(estimates.len()).flatten() {
        alleles.push(format!(
            "unresolved repeat interval without an estimate ({lo}–{hi})"
        ));
    }
    let mut f = Finding::new(
        "FMR1",
        format!(
            "FMR1 {} (ExpansionHunter estimate, FILTER {filter})",
            alleles.join(" / ")
        ),
        expanded,
    );
    f.fmr1_repeat = Some(estimates.len());
    f.fmr1_premutations = premutations;
    f.modelable_gt = !unresolved && matches!(estimates.len(), 1 | 2);
    f.low = unresolved;
    Some(f)
}

/// SMN1 copy number from step 35's table (the one rule, `og_cn::smn`):
/// the findings, and the text of what was read.
pub fn smn(path: &str, list: &CarrierList) -> Result<(Vec<Finding>, String), Die> {
    let p = og_cn::smn::read(Some(path), og_cn::smn::SMN1_EXON7.0, &[])
        .map_err(|e| Die::one(format!("{path}: {e}")))?;
    // Step 35 writes a row it could not assess with the filter "not
    // assessed: <reason>"; the reason is what the reader needs.
    if let Some(reason) = p
        .text
        .strip_suffix("), not resolved")
        .and_then(|t| t.split_once("filter not assessed: "))
        .map(|(_, r)| r)
    {
        return Ok((
            Vec::new(),
            format!("SMN1 not assessed: {reason}; copy number not resolved"),
        ));
    }
    let cn = match p.pscn {
        Some(cn) if list.contains("SMN1") => cn,
        _ => return Ok((Vec::new(), format!("SMN1 copy number {}", p.text))),
    };
    if cn >= 2 {
        return Ok((Vec::new(), format!("SMN1 {cn} copies")));
    }
    let word = if cn == 1 { "copy" } else { "copies" };
    let text = format!("SMN1 {cn} {word} (Parascopy: {})", p.text);
    Ok((
        vec![Finding::new("SMN1", text, if cn == 1 { 1 } else { 2 })],
        format!("SMN1 {cn} {word}"),
    ))
}

/// Step 35's CYP21A2 table (metric, value), a later metric over an earlier.
fn cyp21a2_table(path: &str) -> Result<HashMap<String, String>, Die> {
    let mut t = HashMap::new();
    each_line(path, Utf8::Replace, |line| {
        if let Some((k, v)) = line.split_once('\t')
            && k != "metric"
        {
            t.insert(k.to_owned(), v.to_owned());
        }
        Ok(())
    })?;
    Ok(t)
}

/// Python's `repr()` of an optional string, for a message.
fn py_repr(v: Option<&str>) -> String {
    match v {
        None => "None".to_owned(),
        Some(s) if s.contains('\'') && !s.contains('"') => format!("\"{s}\""),
        Some(s) => format!("'{}'", s.replace('\\', "\\\\").replace('\'', "\\'")),
    }
}

/// What step 35's CYP21A2 table says.
pub struct Cyp21a2 {
    pub findings: Vec<Finding>,
    /// Why carrier status could not be assessed or resolved from this input.
    pub gap: Option<String>,
}

/// CYP21A2 from depth and PSV sites (step 35's `<id>_cyp21a2_psv.tsv`). A
/// deletion or a possible conversion is a finding on one copy, on two when
/// a site has no CYP21A2 copy left. An isolated Q318X deficit with extra
/// RCCX modules needs copy assignment before it can count.
pub fn cyp21a2(path: &str, list: &CarrierList) -> Result<Cyp21a2, Die> {
    let t = cyp21a2_table(path)?;
    let get = |k: &str| t.get(k).map_or(".", String::as_str);
    let status = t.get("status").map(String::as_str);
    if !matches!(status, Some("called" | "not assessed")) {
        return Err(Die::one(format!(
            "{path}: not step 35's CYP21A2 table (og cn call --locus CYP21A2)"
        )));
    }
    if status != Some("called") {
        let text = format!("CYP21A2 not assessed ({})", get("reason"));
        // The table's message says, for a BAM without multi-mapping reads,
        // that the aligner and not the genome stopped the call; an older
        // table has only the reason code.
        let gap = match get("message").strip_prefix("not assessed: ") {
            Some(_) => format!("CYP21A2 {}", get("message")),
            None => text.clone(),
        };
        return Ok(Cyp21a2 {
            findings: Vec::new(),
            gap: Some(gap),
        });
    }
    let what = format!(
        "CYP21A2 {} copies, RCCX module total {} of {}",
        get("cyp21a2_copies"),
        get("module_total"),
        get("expected_total")
    );
    let kind = t.get("finding").map(String::as_str);
    if !matches!(
        kind,
        Some("none" | "deletion" | "conversion" | "pseudogene_deletion")
    ) {
        return Err(Die::one(format!(
            "{path}: a called CYP21A2 table with the finding {} (none, deletion, conversion or pseudogene_deletion)",
            py_repr(kind)
        )));
    }
    let mut findings = Vec::new();
    if matches!(kind, Some("deletion" | "conversion")) && list.contains("CYP21A2") {
        let sites = get("conversion_sites");
        let extra_modules = get("module_total")
            .parse::<u64>()
            .ok()
            .zip(get("expected_total").parse::<u64>().ok())
            .is_some_and(|(total, expected)| expected > 0 && total > expected);
        // Q318X can sit beside a functional copy on a duplicated chromosome
        // (Kleinle et al., PMID 19773403). Short reads do not allocate copies.
        if kind == Some("conversion")
            && extra_modules
            && matches!(sites.trim(), "PSV_Q318X" | "Q318X")
        {
            let mut gap = format!(
                "CYP21A2 carrier status unresolved: a Q318X PSV deficit with {} RCCX modules ({} expected) can occur when a functional CYP21A2 copy shares the same chromosome.",
                get("module_total"),
                get("expected_total")
            );
            let site = get("psv_PSV_Q318X");
            if !matches!(site, "" | ".") {
                gap.push_str(&format!(" Q318X site evidence: {site}."));
            }
            gap.push_str(" Clinical testing with MLPA and copy-specific sequencing can help resolve the copy arrangement");
            return Ok(Cyp21a2 {
                findings,
                gap: Some(gap),
            });
        }
        let text = if kind == Some("deletion") {
            format!(
                "CYP21A2 deletion from depth and PSV sites ({what}): the 30 kb chimeric deletion pattern"
            )
        } else {
            format!(
                "possible CYP21A2 conversion at {} ({what}, PSV sites)",
                sites.replace("PSV_", "")
            )
        };
        let two = t.get("cyp21a2_copies").map(String::as_str) == Some("0");
        findings.push(Finding::new(
            "CYP21A2",
            format!("{text}; unconfirmed, short reads"),
            if two { 2 } else { 1 },
        ));
    }
    Ok(Cyp21a2 {
        findings,
        gap: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zygosity_counts_a_missing_allele_in_the_ploidy() {
        let z = |gt, chrom, sex| zygosity(gt, chrom, sex, false);
        // A split half call (./1, the GT 1/2 record step 06 splits) is one copy.
        assert_eq!(z("./1", "chr7", Some("female")), Some(Zygosity::Het));
        assert_eq!(z("1|.", "chr7", Some("male")), Some(Zygosity::Het));
        assert_eq!(z("1/1", "chr7", Some("female")), Some(Zygosity::Hom));
        assert_eq!(z("1", "chrX", Some("female")), Some(Zygosity::Hemizygous));
        // A haploid call on an autosome is one copy, never hom.
        assert_eq!(z("1", "chr7", Some("male")), Some(Zygosity::Het));
        assert!(haploid("1") && !haploid("0/1") && !haploid(""));
        // So is a haploid call in a PAR: a male has two copies there.
        assert_eq!(
            zygosity("1", "chrX", Some("male"), true),
            Some(Zygosity::Het)
        );
        assert_eq!(
            zygosity("1", "chrX", Some("female"), true),
            Some(Zygosity::Het)
        );
        assert_eq!(z("./1", "chrX", Some("male")), Some(Zygosity::Hemizygous));
        assert_eq!(z("./.", "chr7", Some("female")), None);
        assert_eq!(z("./0", "chr7", Some("female")), None);
        assert_eq!(z("", "chr7", None), None);
        assert!(half_call("./1") && half_call("2|.") && !half_call("0/1") && !half_call("./."));
    }

    #[test]
    fn the_built_in_pars_are_the_assets() {
        let bed = std::fs::read_to_string(format!(
            "{}/../../../assets/par_grch38.bed",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap();
        let rows: Vec<(String, i64, i64)> = bed
            .lines()
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                (
                    c[0].to_owned(),
                    c[1].parse().unwrap(),
                    c[2].parse().unwrap(),
                )
            })
            .collect();
        let built: Vec<(String, i64, i64)> = GRCH38_PAR
            .iter()
            .map(|&(c, s, e)| (c.to_owned(), s, e))
            .collect();
        assert_eq!(built, rows);
        let p = Pars::Grch38;
        assert!(p.contains("chrX", 10001) && p.contains("chrX", 2781479));
        assert!(
            !p.contains("chrX", 10000)
                && !p.contains("chrX", 2781480)
                && !p.contains("chr7", 20000)
        );
    }

    #[test]
    fn exons_merge_and_count() {
        let mut m = HashMap::new();
        m.insert(
            "1".to_owned(),
            HashMap::from([("GENE".to_owned(), (vec![10, 50], vec![20, 60]))]),
        );
        let e = Exons {
            spans: m,
            has_unnamed: false,
        };
        assert_eq!(e.hit("chr1", "GENE", 0, 100), 2);
        assert_eq!(e.hit("chr1", "GENE", 20, 50), 0);
        assert_eq!(e.hit("chr1", "GENE", 19, 51), 2);
        assert_eq!(e.hit("chr1", "OTHER", 0, 100), 0);
        assert_eq!(e.hit("chr2", "GENE", 0, 100), 0);
    }

    #[test]
    fn info_first_takes_the_first_key() {
        assert_eq!(
            info_first("IMPRECISE;SVTYPE=DEL;END=5;END=9", "END", digits),
            Some("5")
        );
        assert_eq!(info_first("END=x;END=7z", "END", digits), Some("7"));
        assert_eq!(info_first("CIEND=1;XEND=3", "END", digits), None);
        assert_eq!(
            info_first("SVTYPE=;SVTYPE=DEL", "SVTYPE", whole),
            Some("DEL")
        );
        assert_eq!(info_get("A=1;A=2", "A"), Some("2"));
    }
}
