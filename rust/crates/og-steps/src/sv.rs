//! `og sv add-callers` and `og sv postfilter`: step 05's structural
//! variants on their way into AnnotSV and the checks a class 4 or 5 call
//! needs after it (port of `bin/cnvpytor_to_vcf.py` and
//! `bin/annotsv_postfilter.py`).
//!
//! - [`add_callers`]: the base VCF (Manta's calls) again, plus the Delly
//!   and CNVpytor deletions and duplications no call already in it covers.
//! - [`postfilter`]: AnnotSV's class 4 and 5 rows with their caller, the
//!   exon-edge, population and depth checks, and the region rules.
//!
//! This module holds the rules both share, and that step 39's couple
//! screen (`og couple screen`) applies too: the read-depth rule for a
//! long Delly call ([`depth_contradicts`]), whether a record is a call the
//! sample carries ([`call_holds`]) and the reciprocal-overlap index
//! ([`OverlapIndex`]).

pub mod add_callers;
pub mod consensus_check;
pub mod independent_depth;
pub mod postfilter;
pub mod survivor_prep;

use std::collections::{BTreeMap, HashMap};

/// A Delly DEL or DUP longer than this many bp needs its read depth to
/// agree: its FORMAT RDCN (Delly's read-depth copy number) must be below
/// (DEL) or above (DUP) the copies a normal region has. 1,000 bp is
/// Delly's own line between small and large SVs in its read counts
/// (`src/delly.h`, `indelsize`); short-read Delly can mark PASS a long SV
/// whose RDCN shows no change, and a short one rests on split reads alone.
pub const DEPTH_MIN_SIZE: i64 = 1000;

/// The type of a call, as the rules read it: `DUP:TANDEM` is a DUP.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SvKind {
    Del,
    Dup,
    Other,
}

impl SvKind {
    /// The symbolic ALT the type writes (`<DEL>`, `<DUP>`).
    pub fn alt(self) -> &'static str {
        match self {
            SvKind::Del => "<DEL>",
            SvKind::Dup => "<DUP>",
            SvKind::Other => ".",
        }
    }
}

/// The sample's sex, which sets the normal copies on chrX and chrY.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    /// Not given: 1 and 2 copies both count as normal on chrX and chrY
    /// outside the PARs.
    Unknown,
}

impl Sex {
    /// `male`, `female` or `` (not given); anything else is `None`.
    pub fn parse(s: &str) -> Option<Sex> {
        match s {
            "male" => Some(Sex::Male),
            "female" => Some(Sex::Female),
            "" => Some(Sex::Unknown),
            _ => None,
        }
    }
}

/// Delly's read-depth copy number of a call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rdcn {
    /// The record has no RDCN field (not Delly 2.x): never held against
    /// the call.
    Absent,
    /// The field is there but says nothing: `.`, empty, negative (no reads
    /// in the flanks) or not a whole number of copies.
    NoEvidence,
    /// A whole number of copies.
    Copies(u64),
}

impl Rdcn {
    /// RDCN of a Delly record's first sample: `keys` are FORMAT's, `vals`
    /// the sample's. The first `RDCN` key counts, and a value the sample
    /// column does not reach is `.`.
    pub fn from_format(keys: &[&str], vals: &[&str]) -> Rdcn {
        let Some(i) = keys.iter().position(|&k| k == "RDCN") else {
            return Rdcn::Absent;
        };
        let cn = vals.get(i).copied().unwrap_or(".");
        if cn.is_empty() || !cn.bytes().all(|b| b.is_ascii_digit()) {
            return Rdcn::NoEvidence;
        }
        // Digits only: a value past u64 is more copies than any normal.
        Rdcn::Copies(cn.parse().unwrap_or(u64::MAX))
    }

    /// RDCN read as a number (an AnnotSV cell): a finite whole number of
    /// zero or more is copies, any other number no evidence.
    pub fn from_number(v: f64) -> Rdcn {
        if v.is_finite() && v >= 0.0 && v.fract() == 0.0 {
            // `as` saturates: 1e300 copies is u64::MAX copies.
            Rdcn::Copies(v as u64)
        } else {
            Rdcn::NoEvidence
        }
    }
}

/// Whether a Delly DEL or DUP of `len` bp has a read depth that does not
/// show the change: not below the normal copies for a DEL, not above them
/// for a DUP. The normal is 1 on a male's chrX or chrY when both breakpoints
/// are outside the PARs and 2 elsewhere. With no sex, either 1 or 2 is
/// plausible if both breakpoints are outside the PARs. An RDCN cannot
/// support a chrY call with a female sex declaration. A call of
/// [`DEPTH_MIN_SIZE`] bp or less, or with no RDCN field, is never
/// contradicted. [`Rdcn::NoEvidence`] always contradicts a longer call.
pub fn depth_contradicts(
    kind: SvKind,
    chrom: &str,
    len: i64,
    rdcn: Rdcn,
    sex: Sex,
    in_par: bool,
) -> bool {
    if len <= DEPTH_MIN_SIZE {
        return false;
    }
    let cn = match rdcn {
        Rdcn::Absent => return false,
        Rdcn::NoEvidence => return true,
        Rdcn::Copies(n) => n,
    };
    if is_y(chrom) && sex == Sex::Female {
        return true;
    }
    let sex_chrom = (chrom_key(chrom).eq_ignore_ascii_case("X") || is_y(chrom)) && !in_par;
    let (low, high) = match (sex_chrom, sex) {
        (true, Sex::Male) => (1, 1),
        (true, Sex::Unknown) => (1, 2),
        _ => (2, 2),
    };
    if kind == SvKind::Del {
        cn >= high
    } else {
        cn <= low
    }
}

/// Whether either DEL/DUP breakpoint uses PAR ploidy in Delly 2.8.
///
/// Delly selects the larger endpoint ploidy. Its VCF writer emits its
/// internal breakpoint offsets directly as POS and END for these SVs.
/// PAR membership takes a 1-based base position, hence one is added.
pub fn delly_par(chrom: &str, pos: i64, end: i64, contains: impl Fn(&str, i64) -> bool) -> bool {
    let key = chrom_key(chrom);
    let canonical = if key.eq_ignore_ascii_case("X") {
        "chrX"
    } else if key.eq_ignore_ascii_case("Y") {
        "chrY"
    } else {
        return false;
    };
    contains(canonical, pos.saturating_add(1)) || contains(canonical, end.saturating_add(1))
}

/// Whether this is a chrY alias.
pub fn is_y(chrom: &str) -> bool {
    chrom_key(chrom).eq_ignore_ascii_case("Y")
}

/// The GT of a record's first sample (`./.` when there is none).
pub fn first_gt<'a>(fields: &[&'a str]) -> &'a str {
    if fields.len() < 10 {
        return "./.";
    }
    let Some(i) = fields[8].split(':').position(|k| k == "GT") else {
        return "./.";
    };
    match fields[9].split(':').nth(i) {
        Some(v) if !v.is_empty() => v,
        _ => "./.",
    }
}

/// Whether a record has FILTER `PASS` or `.` and its first sample
/// has a called alternate allele and no failing FT. Sites-only records
/// (`n_samples` 0) have no sample filter or genotype to check.
pub fn call_holds(fields: &[&str], n_samples: usize) -> bool {
    if !matches!(fields.get(6).copied(), Some("PASS" | ".")) {
        return false;
    }
    if n_samples == 0 {
        return true;
    }
    let ft = fields
        .get(8)
        .and_then(|fmt| fmt.split(':').position(|k| k == "FT"))
        .and_then(|i| fields.get(9)?.split(':').nth(i));
    sample_call_holds(first_gt(fields), ft.unwrap_or_default())
}

/// A called ALT and no failing sample filter.
pub fn sample_call_holds(gt: &str, ft: &str) -> bool {
    matches!(ft, "" | "." | "PASS")
        && gt.split(['/', '|']).any(|allele| {
            allele.bytes().all(|b| b.is_ascii_digit()) && allele.bytes().any(|b| b != b'0')
        })
}

/// Calls by contig and type, for the reciprocal-overlap check: each group
/// keeps its calls sorted by start, with the longest call's length, so a
/// query looks only at the calls that can reach it.
#[derive(Debug, Default)]
pub struct OverlapIndex {
    groups: HashMap<(String, SvKind), Group>,
}

#[derive(Debug, Default)]
struct Group {
    by_start: BTreeMap<i64, Vec<i64>>,
    max_len: i64,
}

impl OverlapIndex {
    /// Adds the call `start..end`.
    pub fn add(&mut self, chrom: &str, kind: SvKind, start: i64, end: i64) {
        let g = self.groups.entry((chrom.to_owned(), kind)).or_default();
        g.by_start.entry(start).or_default().push(end);
        g.max_len = g.max_len.max(end - start);
    }

    /// Whether a call of the same type on the same contig overlaps
    /// `start..end` by at least `frac` of the longer of the two.
    pub fn covers(&self, chrom: &str, kind: SvKind, start: i64, end: i64, frac: f64) -> bool {
        let Some(g) = self.groups.get(&(chrom.to_owned(), kind)) else {
            return false;
        };
        let len = (end - start).max(1);
        let lo = start - g.max_len;
        if lo >= end {
            return false;
        }
        g.by_start.range(lo..end).any(|(&s, ends)| {
            ends.iter().any(|&e| {
                let overlap = e.min(end) - s.max(start);
                overlap > 0 && overlap as f64 >= frac * (e - s).max(len) as f64
            })
        })
    }
}

/// A chromosome name without `chr` (any case): AnnotSV writes them so,
/// step 22 with it.
pub fn chrom_key(c: &str) -> &str {
    match c.get(..3) {
        Some(p) if p.eq_ignore_ascii_case("chr") => &c[3..],
        _ => c,
    }
}

/// The value of the first `key=value` item of a `;`-separated INFO, or
/// `""` (also for a flag).
pub fn info_value<'a>(info: &'a str, key: &str) -> &'a str {
    info.split(';')
        .find_map(|kv| {
            let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
            (k == key).then_some(v)
        })
        .unwrap_or("")
}

/// GRCh38's centromeres and heterochromatin: the acen, gvar and stalk rows
/// of UCSC's cytoBand.hg38.txt (the file setup.sh installs as
/// reference/cytoBand.hg38.txt), neighbouring rows merged, as (chrom,
/// 0-based start, exclusive end). Reads there map badly, so a run of
/// homozygosity or a copy number call over them is mostly an artefact.
/// Regenerate with
///   gzip -cd cytoBand.txt.gz | awk '$1 ~ /^chr([0-9]+|X|Y)$/ && $5 ~ /^(acen|gvar|stalk)$/' \
///     | sort -k1,1V -k2,2n | awk '{ if ($1 == c && $2 == e) e = $3; else { if (c != "") printf "%s:%d-%d ", c, s, e;
///       c = $1; s = $2; e = $3 } } END { print c ":" s "-" e }'
pub const MASKED_BANDS: [(&str, i128, i128); 25] = [
    ("chr1", 121_700_000, 143_200_000),
    ("chr2", 91_800_000, 96_000_000),
    ("chr3", 87_800_000, 98_600_000),
    ("chr4", 48_200_000, 51_800_000),
    ("chr5", 46_100_000, 51_400_000),
    ("chr6", 58_500_000, 62_600_000),
    ("chr7", 58_100_000, 62_100_000),
    ("chr8", 43_200_000, 47_200_000),
    ("chr9", 42_200_000, 61_500_000),
    ("chr10", 38_000_000, 41_600_000),
    ("chr11", 51_000_000, 55_800_000),
    ("chr12", 33_200_000, 37_800_000),
    ("chr13", 0, 18_900_000),
    ("chr14", 0, 18_200_000),
    ("chr15", 0, 20_500_000),
    ("chr16", 35_300_000, 47_000_000),
    ("chr17", 22_700_000, 27_400_000),
    ("chr18", 15_400_000, 21_500_000),
    ("chr19", 19_900_000, 31_900_000),
    ("chr20", 25_700_000, 30_400_000),
    ("chr21", 0, 13_000_000),
    ("chr22", 0, 17_400_000),
    ("chrX", 58_100_000, 63_800_000),
    ("chrY", 10_300_000, 10_600_000),
    ("chrY", 26_600_000, 57_227_415),
];

/// Why a CNVpytor call is unsuitable for clinical review.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CnvExclusion {
    Gap,
    MaskedBand,
    FemaleY,
}

/// The reference-gap limit used by both the CNVpytor summary and step 05.
pub fn cnvpytor_exclusion(
    chrom: &str,
    start: i128,
    end: i128,
    pn: Option<f64>,
    sex: Sex,
) -> Option<CnvExclusion> {
    if pn.is_some_and(|fraction| fraction >= 0.5) {
        Some(CnvExclusion::Gap)
    } else if masked_overlap(chrom, start, end) > 0 {
        Some(CnvExclusion::MaskedBand)
    } else if sex == Sex::Female && is_y(chrom) {
        Some(CnvExclusion::FemaleY)
    } else {
        None
    }
}

/// Bases of the 1-based, inclusive span inside the GRCh38 masked bands.
pub fn masked_overlap(chrom: &str, start: i128, end: i128) -> i128 {
    let key = chrom_key(chrom);
    MASKED_BANDS
        .iter()
        .filter(|(c, ..)| c[3..].eq_ignore_ascii_case(key))
        .map(|(_, a, b)| (end.min(*b) - start.saturating_sub(1).max(*a)).max(0))
        .sum()
}

#[cfg(test)]
mod tests;
