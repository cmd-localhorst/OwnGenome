//! Technical copy-number evidence from the same alignment, independently
//! measured and normalized from the SV callers' estimates.

use std::{
    array,
    collections::{HashMap, HashSet},
    fs::{self, File},
    io::{self, BufRead, BufReader},
    os::unix::fs::MetadataExt,
    path::Path,
};

use sha2::{Digest, Sha256};

use super::{SvKind, chrom_key, info_value, masked_overlap};

pub const DEFAULT_MIN_BP: usize = 1_000_000;
pub const STATUS: &str = "Independent_depth_status";
pub const DETAIL: &str = "Independent_depth_detail";
pub const SOURCE: &str = "Independent_depth_source";
pub const RATIO: &str = "Independent_depth_ratio";
pub const METHOD: &str = "mosdepth WGS 500 bp, fast-mode, MAPQ >= 0 (SV depth v1)";
const WINDOW: usize = 500;
const BLOCK: usize = 100_000 / WINDOW;
const GC_BINS: usize = 21;
const MASKED: u8 = u8::MAX;

pub fn needs_review(status: &str) -> bool {
    matches!(status, "conflicting" | "missing" | "inconclusive")
}

/// A saved result without depth is explicitly unassessed in the initial
/// validation range, even when it predates the optional depth fields.
pub fn legacy_large_copy_number(kind: &str, locus: &str) -> bool {
    (kind == "DEL" || kind.starts_with("DUP"))
        && locus
            .rsplit_once(':')
            .and_then(|(_, span)| span.split_once('-'))
            .and_then(|(start, end)| {
                Some((start.parse::<usize>().ok()?, end.parse::<usize>().ok()?))
            })
            .is_some_and(|(start, end)| end.saturating_sub(start) >= DEFAULT_MIN_BP)
}

#[derive(Debug)]
pub struct Options {
    pub vcf: String,
    pub windows: Option<String>,
    pub manifest: Option<String>,
    pub alignment: Option<String>,
    pub reference: Option<String>,
    pub fai: Option<String>,
    pub mask: Option<String>,
    pub min_bp: usize,
}

#[derive(Clone, Debug)]
pub struct Evidence {
    pub status: &'static str,
    pub detail: String,
    pub source: &'static str,
    pub ratio: Option<f64>,
}

impl Evidence {
    fn new(status: &'static str, detail: impl Into<String>) -> Self {
        Self {
            status,
            detail: detail.into(),
            source: "",
            ratio: None,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Candidate<'a> {
    pub chrom: &'a str,
    pub id: &'a str,
    pub caller: &'a str,
    pub kind: SvKind,
    pub start: i64,
    pub end: i64,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Span {
    chr: usize,
    start: usize,
    end: usize,
}

fn autosome(chrom: &str) -> Option<usize> {
    let n: usize = chrom_key(chrom).parse().ok()?;
    (1..=22).contains(&n).then(|| n - 1)
}

fn panel(chrom: &str) -> bool {
    matches!(chrom_key(chrom), "X" | "Y")
}

pub fn assess<'a>(
    options: &Options,
    candidates: impl Iterator<Item = Candidate<'a>>,
) -> Vec<Evidence> {
    let candidates: Vec<_> = candidates.collect();
    let mut result = Vec::with_capacity(candidates.len());
    let mut eligible = Vec::new();
    for (index, c) in candidates.iter().enumerate() {
        let span_len = c.end.saturating_sub(c.start);
        let evidence = if c.kind == SvKind::Other {
            Evidence::new("not_applicable", "This method measures DEL and DUP.")
        } else if c.start < 0 || span_len <= 0 {
            Evidence::new("inconclusive", "The annotation has no usable interval.")
        } else if span_len.unsigned_abs() < options.min_bp as u64 {
            Evidence::new(
                "not_applicable",
                "Below the configured minimum interval size.",
            )
        } else if panel(c.chrom) {
            Evidence::new(
                "inconclusive",
                "X/Y require separate ploidy and PAR baselines, including intervals that cross a PAR.",
            )
        } else if autosome(c.chrom).is_none() {
            Evidence::new(
                "not_applicable",
                "No diploid autosomal baseline for this contig.",
            )
        } else {
            eligible.push(index);
            Evidence::new("inconclusive", "No unique matching source VCF interval.")
        };
        result.push(evidence);
    }
    if eligible.is_empty() {
        return result;
    }
    let windows = match inputs(options) {
        Ok(windows) => windows,
        Err(evidence) => {
            for index in eligible {
                result[index] = evidence.clone();
            }
            return result;
        }
    };
    let evaluated = evaluate(options, windows, &candidates, &eligible, &mut result);
    if let Err(detail) = evaluated {
        for index in eligible {
            result[index] = Evidence::new("inconclusive", detail);
        }
    }
    result
}

fn alignment_stamp(meta: &fs::Metadata) -> String {
    format!(
        "{}:{}:{}:{}:{:09}",
        meta.dev(),
        meta.ino(),
        meta.len(),
        meta.mtime(),
        meta.mtime_nsec()
    )
}

fn checksum(path: &str) -> io::Result<String> {
    let mut file = BufReader::new(File::open(path)?);
    let mut hash = Sha256::new();
    loop {
        let bytes = file.fill_buf()?;
        let n = bytes.len();
        if n == 0 {
            break;
        }
        hash.update(bytes);
        file.consume(n);
    }
    Ok(hash.finalize().iter().map(|b| format!("{b:02x}")).collect())
}

fn inputs<'a>(o: &'a Options) -> Result<&'a str, Evidence> {
    let invalid = |detail| Evidence::new("inconclusive", detail);
    let Some(windows) = o.windows.as_deref() else {
        return Err(Evidence::new(
            "missing",
            "No independent mosdepth windows were supplied.",
        ));
    };
    if !Path::new(windows).is_file() {
        return Err(Evidence::new(
            "missing",
            "The mosdepth windows are missing.",
        ));
    }
    let Some((manifest, alignment, reference)) = o
        .manifest
        .as_deref()
        .zip(o.alignment.as_deref())
        .zip(o.reference.as_deref())
        .map(|((m, a), r)| (m, a, r))
    else {
        return Err(invalid(
            "Cannot bind these mosdepth windows to the SV alignment and reference.",
        ));
    };
    let data = fs::read_to_string(manifest)
        .map_err(|_| invalid("Mosdepth provenance manifest is missing or unreadable."))?;
    let fields: Vec<_> = data.trim_end().split('\t').collect();
    let [
        "own-genome-alignment-v1",
        mode,
        bam_stamp,
        ref_stamp,
        digest,
    ] = fields.as_slice()
    else {
        return Err(invalid(
            "Mosdepth provenance manifest has an unsupported format.",
        ));
    };
    if *mode == "capture" {
        return Err(Evidence::new(
            "not_applicable",
            "Capture windows cannot validate a WGS span.",
        ));
    }
    if *mode != "wgs-500-fast-mapq0" {
        return Err(invalid("Mosdepth window mode is unknown."));
    }
    for (path, expected) in [(alignment, *bam_stamp), (reference, *ref_stamp)] {
        let current = fs::metadata(path).map_err(|_| {
            invalid("The alignment or reference used by the SV workflow is unavailable.")
        })?;
        if alignment_stamp(&current) != expected {
            return Err(invalid(
                "Mosdepth alignment or reference has changed or belongs to a different file.",
            ));
        }
    }
    if checksum(windows).as_deref().ok() != Some(*digest) {
        return Err(invalid(
            "The mosdepth windows have changed or belong to another provenance manifest.",
        ));
    }
    Ok(windows)
}

fn source_spans(
    vcf: &str,
    candidates: &[Candidate<'_>],
    eligible: &[usize],
) -> io::Result<HashMap<usize, Span>> {
    let mut by_key: HashMap<_, Vec<_>> = HashMap::new();
    for &index in eligible {
        let c = candidates[index];
        if !matches!(c.id, "" | ".") {
            by_key
                .entry((autosome(c.chrom), c.id, c.caller, c.kind))
                .or_default()
                .push(index);
        }
    }
    let mut found = HashMap::new();
    let mut ambiguous = HashSet::new();
    let mut line = String::new();
    let mut input = og_io::open(vcf)?;
    while input.read_line(&mut line)? > 0 {
        if line.starts_with('#') {
            line.clear();
            continue;
        }
        let mut cols = line.trim_end().split('\t');
        if let (Some(chrom), Some(pos), Some(id), Some(_), Some(alt), Some(info)) = (
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.nth(2),
        ) && let Some(chr) = autosome(chrom)
        {
            // Approximating a projected sequence allele or complex breakend
            // by a symbolic copy-number interval could measure the wrong span.
            let kind = match alt {
                "<DEL>" => SvKind::Del,
                "<DUP>" | "<DUP:TANDEM>" => SvKind::Dup,
                _ => SvKind::Other,
            };
            if let Some(matches) = by_key.get(&(Some(chr), id, info_value(info, "SVCALLER"), kind))
                && let (Ok(pos), Ok(end)) =
                    (pos.parse::<i64>(), info_value(info, "END").parse::<i64>())
            {
                let (Some(left), Some(right)) = (ci(info, "CIPOS"), ci(info, "CIEND")) else {
                    line.clear();
                    continue;
                };
                // AnnotSV can widen the output interval using the CIPOS/CIEND
                // bounds. Match it to the same event, then measure its inner
                // span, away from both uncertain breakpoints. Accepting both
                // representations also covers pre-AnnotSV synthetic fixtures.
                for &index in matches {
                    let c = candidates[index];
                    if ![
                        pos,
                        pos.saturating_sub(1),
                        pos.saturating_add(left.0),
                        pos.saturating_add(left.0).saturating_sub(1),
                    ]
                    .contains(&c.start)
                        || ![end, end.saturating_add(right.1)].contains(&c.end)
                    {
                        continue;
                    }
                    let (Ok(start), Ok(inner_end)) = (
                        usize::try_from(pos.saturating_add(left.1)),
                        usize::try_from(end.saturating_add(right.0)),
                    ) else {
                        continue;
                    };
                    if pos < 1
                        || pos >= end
                        || start >= inner_end
                        || inner_end - start < ((end - pos) as usize).div_ceil(2)
                    {
                        continue;
                    }
                    if found
                        .insert(
                            index,
                            Span {
                                chr,
                                start,
                                end: inner_end,
                            },
                        )
                        .is_some()
                    {
                        ambiguous.insert(index);
                    }
                }
            }
        }
        line.clear();
    }
    found.retain(|i, _| !ambiguous.contains(i));
    Ok(found)
}

fn ci(info: &str, key: &str) -> Option<(i64, i64)> {
    let value = info_value(info, key);
    if value.is_empty() || value == "." {
        return Some((0, 0));
    }
    let (a, b) = value.split_once(',')?;
    let (a, b) = (a.parse::<i64>().ok()?, b.parse::<i64>().ok()?);
    (a <= b).then_some((a.min(0), b.max(0)))
}

type Depths = [Vec<f32>; 22];
type Gc = [Vec<u8>; 22];
type Ranges = [Vec<(usize, usize)>; 22];

fn evaluate(
    o: &Options,
    windows: &str,
    candidates: &[Candidate<'_>],
    eligible: &[usize],
    result: &mut [Evidence],
) -> Result<(), &'static str> {
    let mut spans =
        source_spans(&o.vcf, candidates, eligible).map_err(|_| "Cannot read the source SV VCF.")?;
    spans.retain(|&index, span| {
        if span.end - span.start >= o.min_bp {
            true
        } else {
            result[index] = Evidence::new(
                "not_applicable",
                "The usable source interval is below the configured minimum size.",
            );
            false
        }
    });
    if spans.is_empty() {
        return Ok(());
    }
    let (Some(reference), Some(fai), Some(mask)) =
        (o.reference.as_deref(), o.fai.as_deref(), o.mask.as_deref())
    else {
        return Err("A reference, its index and a matching difficult-region mask are required.");
    };
    let lengths =
        lengths(fai).ok_or("The reference index needs unique lengths for all autosomes.")?;
    let mask_id = checksum(mask).map_err(|_| "Cannot fingerprint the reference mask.")?;
    let mask =
        read_mask(mask, &lengths).ok_or("Invalid or incompatible GRCh38 difficult-region mask.")?;
    let gc = reference_gc(reference, &lengths, &mask)
        .map_err(|_| "The reference FASTA and index disagree or cannot be read.")?;
    let depths = read_depths(windows, &lengths)
        .map_err(|_| "Mosdepth windows are corrupt or do not cover the expected WGS grid.")?;
    let mut excluded = Ranges::default();
    for span in spans.values() {
        excluded[span.chr].push((span.start / WINDOW, span.end.div_ceil(WINDOW)));
    }
    for ranges in &mut excluded {
        merge(ranges);
    }
    let baselines = baselines(&depths, &gc, &excluded);
    let mut cache = HashMap::new();
    for (index, span) in spans {
        let c = candidates[index];
        let evidence = cache.entry((span, c.kind)).or_insert_with(|| {
            measure(span, c.kind, &depths, &gc, &excluded, &baselines, &mask_id)
        });
        result[index] = evidence.clone();
    }
    Ok(())
}

fn lengths(fai: &str) -> Option<[usize; 22]> {
    let mut result = [0; 22];
    for line in fs::read_to_string(fai).ok()?.lines() {
        let mut f = line.split('\t');
        if let Some(chr) = autosome(f.next()?) {
            let len = f.next()?.parse().ok()?;
            if len == 0 || len > 300_000_000 || result[chr] != 0 {
                return None;
            }
            result[chr] = len;
        }
    }
    result.iter().all(|&n| n > 0).then_some(result)
}

fn merge(ranges: &mut Vec<(usize, usize)>) {
    ranges.sort_unstable();
    let mut n = 0;
    for i in 0..ranges.len() {
        let (start, end) = ranges[i];
        if n > 0 && start <= ranges[n - 1].1 {
            ranges[n - 1].1 = ranges[n - 1].1.max(end);
        } else {
            ranges[n] = (start, end);
            n += 1;
        }
    }
    ranges.truncate(n);
}

fn overlaps(ranges: &[(usize, usize)], start: usize, end: usize) -> bool {
    let after = ranges.partition_point(|(_, b)| *b <= start);
    ranges.get(after).is_some_and(|(a, _)| *a < end)
}

fn read_mask(path: &str, lengths: &[usize; 22]) -> Option<Ranges> {
    let mut result = Ranges::default();
    for line in og_io::open(path).ok()?.lines() {
        let line = line.ok()?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split('\t');
        let Some(chr) = autosome(f.next()?) else {
            continue;
        };
        let start = f.next()?.parse().ok()?;
        let end = f.next()?.parse().ok()?;
        if start >= end || end > lengths[chr] {
            return None;
        }
        result[chr].push((start, end));
    }
    for ranges in &mut result {
        merge(ranges);
    }
    result.iter().all(|r| !r.is_empty()).then_some(result)
}

fn reference_gc(reference: &str, lengths: &[usize; 22], mask: &Ranges) -> io::Result<Gc> {
    let mut input = og_io::open(reference)?;
    let mut line = Vec::new();
    let mut result = Gc::default();
    let mut chr = None;
    let mut seen = [false; 22];
    let names: [String; 22] = array::from_fn(|c| (c + 1).to_string());
    let mut position = 0;
    let mut known = 0;
    let mut gc = 0;
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "reference dictionary mismatch");
    loop {
        line.clear();
        let n = input.read_until(b'\n', &mut line)?;
        if n == 0 || line.first() == Some(&b'>') {
            if let Some(prev) = chr
                && position != lengths[prev]
            {
                return Err(invalid());
            }
            if n == 0 {
                break;
            }
            chr = std::str::from_utf8(&line[1..])
                .ok()
                .and_then(|s| s.split_ascii_whitespace().next())
                .and_then(autosome);
            if let Some(c) = chr {
                if std::mem::replace(&mut seen[c], true) {
                    return Err(invalid());
                }
                result[c].reserve(lengths[c] / WINDOW);
            }
            position = 0;
            known = 0;
            gc = 0;
        } else if let Some(c) = chr {
            for base in line.trim_ascii_end() {
                known += usize::from(matches!(
                    base,
                    b'A' | b'T' | b'G' | b'C' | b'a' | b't' | b'g' | b'c'
                ));
                gc += usize::from(matches!(base, b'G' | b'C' | b'g' | b'c'));
                position += 1;
                if position % WINDOW == 0 {
                    let start = position - WINDOW;
                    let bin = if known != WINDOW
                        || overlaps(&mask[c], start, position)
                        || masked_overlap(&names[c], start as i128 + 1, position as i128) > 0
                    {
                        MASKED
                    } else {
                        ((gc * (GC_BINS - 1) + WINDOW / 2) / WINDOW) as u8
                    };
                    result[c].push(bin);
                    known = 0;
                    gc = 0;
                }
            }
        }
    }
    if seen.iter().all(|&s| s) {
        Ok(result)
    } else {
        Err(invalid())
    }
}

fn read_depths(windows: &str, lengths: &[usize; 22]) -> io::Result<Depths> {
    let mut input = og_io::open(windows)?;
    let mut line = String::new();
    let mut depths = Depths::default();
    let mut offsets = [0; 22];
    let mut names: [Option<String>; 22] = array::from_fn(|_| None);
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid mosdepth window grid");
    while input.read_line(&mut line)? > 0 {
        let mut cols = line.trim_end().split('\t');
        let chrom = cols.next().ok_or_else(invalid)?;
        if let Some(chr) = autosome(chrom) {
            let name = names[chr].get_or_insert_with(|| chrom.to_owned());
            let start: usize = cols
                .next()
                .and_then(|v| v.parse().ok())
                .ok_or_else(invalid)?;
            let end: usize = cols
                .next()
                .and_then(|v| v.parse().ok())
                .ok_or_else(invalid)?;
            let depth: f32 = cols
                .next()
                .and_then(|v| v.parse().ok())
                .ok_or_else(invalid)?;
            if name != chrom
                || start != offsets[chr]
                || start >= lengths[chr]
                || end != (start + WINDOW).min(lengths[chr])
                || cols.next().is_some()
                || !depth.is_finite()
                || depth < 0.0
            {
                return Err(invalid());
            }
            offsets[chr] = end;
            if end - start == WINDOW {
                depths[chr].push(depth);
            }
        }
        line.clear();
    }
    if offsets == *lengths {
        Ok(depths)
    } else {
        Err(invalid())
    }
}

type Baselines = [[Option<f64>; GC_BINS]; 22];

fn median(values: &mut [f64]) -> f64 {
    values.sort_unstable_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2.0
}

fn baselines(depth: &Depths, gc: &Gc, excluded: &Ranges) -> Baselines {
    let mut chrom_gc = [[None; GC_BINS]; 22];
    for chr in 0..22 {
        let mut samples: [Vec<f64>; GC_BINS] = array::from_fn(|_| Vec::new());
        for (i, (&d, &bin)) in depth[chr].iter().zip(&gc[chr]).enumerate().step_by(10) {
            if bin != MASKED && !overlaps(&excluded[chr], i, i + 1) {
                samples[usize::from(bin)].push(f64::from(d));
            }
        }
        for (slot, sample) in chrom_gc[chr].iter_mut().zip(&mut samples) {
            if sample.len() >= 30 {
                let d = median(sample);
                if d >= 10.0 {
                    *slot = Some(d);
                }
            }
        }
    }
    array::from_fn(|chr| {
        array::from_fn(|bin| {
            let mut controls: Vec<_> = chrom_gc
                .iter()
                .enumerate()
                .filter(|(index, _)| *index != chr)
                .filter_map(|(_, bins)| bins[bin])
                .collect();
            if controls.len() < 5 {
                return None;
            }
            let center = median(&mut controls);
            let spread = controls[controls.len() * 9 / 10] - controls[controls.len() / 10];
            (spread / center < 0.25).then_some(center)
        })
    })
}

struct Profile {
    bins: usize,
    blocks: Vec<(usize, f64)>,
}

fn profile(
    chr: usize,
    span: std::ops::Range<usize>,
    depth: &Depths,
    gc: &Gc,
    baselines: &Baselines,
    excluded: &[(usize, usize)],
) -> Profile {
    let mut p = Profile {
        bins: 0,
        blocks: Vec::new(),
    };
    let bins = depth[chr].iter().zip(&gc[chr]);
    let mut samples = Vec::with_capacity(BLOCK);
    let start = span.start.min(depth[chr].len());
    let end = span.end.min(depth[chr].len());
    for block in (start..end).step_by(BLOCK) {
        samples.clear();
        for (i, (&d, &g)) in bins
            .clone()
            .enumerate()
            .skip(block)
            .take(BLOCK.min(end - block))
        {
            if g != MASKED
                && !overlaps(excluded, i, i + 1)
                && let Some(b) = baselines[chr][usize::from(g)]
            {
                samples.push(f64::from(d) / b);
            }
        }
        if samples.len() >= BLOCK / 4 {
            p.bins += samples.len();
            p.blocks.push((block, median(&mut samples)));
        }
    }
    p
}

fn measure(
    span: Span,
    kind: SvKind,
    depth: &Depths,
    gc: &Gc,
    excluded: &Ranges,
    baselines: &Baselines,
    mask_id: &str,
) -> Evidence {
    let Span { chr, start, end } = span;
    let start = start.div_ceil(WINDOW);
    let end = end / WINDOW;
    let mut e = Evidence::new(
        "inconclusive",
        "Insufficient usable windows or GC-matched controls.",
    );
    e.source = METHOD;
    if end <= start || end > depth[chr].len() {
        return e;
    }
    let target = profile(chr, start..end, depth, gc, baselines, &[]);
    let len = end - start;
    let thirds = [start + len / 3, start + 2 * len / 3, end];
    let distributed = thirds.iter().enumerate().all(|(i, &upper)| {
        let lower = if i == 0 { start } else { thirds[i - 1] };
        target
            .blocks
            .iter()
            .any(|&(block, _)| (lower..upper).contains(&block))
    });
    let count = target.blocks.len();
    let quality = format!(
        "{}/{} windows, {count} blocks, mask sha256 {mask_id}",
        target.bins, len
    );
    if target.bins * 2 < len || count < 5 || !distributed {
        e.detail = format!("Insufficient distributed usable windows or GC controls ({quality}).");
        return e;
    }
    let mut ratios: Vec<_> = target.blocks.into_iter().map(|(_, ratio)| ratio).collect();
    let center = median(&mut ratios);
    let low = ratios[ratios.len() / 10];
    let high = ratios[(ratios.len() - 1) * 9 / 10];
    e.ratio = Some(center);
    for range in [
        start.saturating_sub(2_000)..start,
        end..end.saturating_add(2_000),
    ] {
        let local = profile(chr, range, depth, gc, baselines, &excluded[chr]);
        if local.blocks.len() >= 5 {
            let mut local: Vec<_> = local.blocks.into_iter().map(|(_, d)| d).collect();
            if !(0.85..=1.15).contains(&median(&mut local)) {
                e.detail = format!("Local and genome-wide controls disagree ({quality}).");
                return e;
            }
        }
    }
    let (status, reason) = if (kind == SvKind::Dup && low > 1.12)
        || (kind == SvKind::Del && high < 0.88)
    {
        (
            "supported",
            "Coherent depth change in the called direction. The ratio measures average dosage and may include mosaicism.",
        )
    } else if low >= 0.90 && high <= 1.10 {
        (
            "conflicting",
            "Near-normal depth conflicts with a whole-interval constitutional one-copy change. Low-level mosaicism remains possible.",
        )
    } else if (kind == SvKind::Dup && high < 0.88) || (kind == SvKind::Del && low > 1.12) {
        (
            "conflicting",
            "Coherent depth change in the opposite direction.",
        )
    } else {
        (
            "inconclusive",
            "Weak or heterogeneous depth change. Mosaicism or a smaller event is possible.",
        )
    };
    e.status = status;
    e.detail = format!("{reason} Block p10–p90 {low:.3}–{high:.3}; {quality}.");
    e
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{io::Write, process::Command};

    #[test]
    fn large_profiles_are_directional_and_keep_mosaics_for_review() {
        let span = Span {
            chr: 0,
            start: 500_000,
            end: 2_500_000,
        };
        let mut depth = Depths::default();
        depth[0] = vec![40.0; 6_000];
        let mut gc = Gc::default();
        gc[0] = vec![10; 6_000];
        let baseline = [[Some(40.0); GC_BINS]; 22];
        let excluded = Ranges::default();
        for (kind, inside, status) in [
            (SvKind::Dup, 60.0, "supported"),
            (SvKind::Dup, 80.0, "supported"),
            (SvKind::Del, 20.0, "supported"),
            (SvKind::Del, 0.0, "supported"),
            (SvKind::Dup, 41.0, "conflicting"),
            (SvKind::Dup, 36.0, "conflicting"),
            (SvKind::Dup, 44.4, "inconclusive"),
            (SvKind::Dup, 47.0, "supported"),
            (SvKind::Del, 21.7, "supported"),
            (SvKind::Del, 60.0, "conflicting"),
        ] {
            depth[0][span.start / WINDOW..span.end / WINDOW].fill(inside);
            let e = measure(span, kind, &depth, &gc, &excluded, &baseline, "test");
            assert_eq!(e.status, status, "{kind:?} at {inside}x: {e:?}");
            assert_eq!(e.ratio, Some(f64::from(inside) / 40.0));
        }

        // Even a strong signal is inconclusive if usable coverage occupies
        // only one part of the call or the flanks disagree with the baseline.
        gc[0][2_000..5_000].fill(MASKED);
        assert_eq!(
            measure(span, SvKind::Dup, &depth, &gc, &excluded, &baseline, "test").status,
            "inconclusive"
        );
        gc[0].fill(10);
        depth[0][..1_000].fill(80.0);
        let e = measure(span, SvKind::Dup, &depth, &gc, &excluded, &baseline, "test");
        assert!(e.detail.contains("controls disagree"));
    }

    #[test]
    fn hg002_published_normal_depth_examples_conflict_with_constitutional_gains() {
        // Public HG002 coverage values from issue #1829. These constant mock
        // block profiles exercise the statistical decision, not a BAM replay.
        for (inside, left, right) in [
            (42.1, 32.2, 42.4),
            (43.6, 43.0, 41.6),
            (43.5, 44.5, 42.6),
            (43.8, 44.7, 42.4),
        ] {
            let span = Span {
                chr: 0,
                start: 0,
                end: 1_000_000,
            };
            let mut depth = Depths::default();
            depth[0] = [vec![inside; 2_000], vec![right; 500]].concat();
            let mut gc = Gc::default();
            gc[0] = vec![10; 2_500];
            let baseline = [[Some(42.3); GC_BINS]; 22];
            let observed = measure(
                span,
                SvKind::Dup,
                &depth,
                &gc,
                &Ranges::default(),
                &baseline,
                "test",
            );
            assert_eq!(observed.status, "conflicting", "{left}/{inside}/{right}");
        }
    }

    #[test]
    fn provenance_and_wgs_grid_are_required() {
        let temp = std::env::temp_dir().join(format!("og-depth-wgs-{}", std::process::id()));
        fs::create_dir_all(&temp).unwrap();
        let path = |name| temp.join(name).into_os_string().into_string().unwrap();
        let (bam, reference, fai, mask, windows, vcf) = (
            path("alignment.bam"),
            path("ref.fa"),
            path("ref.fa.fai"),
            path("mask.bed"),
            path("regions.bed"),
            path("input.vcf"),
        );
        fs::write(&bam, "alignment stand-in").unwrap();
        fs::write(
            &vcf,
            "chr1\t100000\tbig\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=700000;SVCALLER=delly\n",
        )
        .unwrap();
        let mut fa = io::BufWriter::new(File::create(&reference).unwrap());
        let mut sizes = File::create(&fai).unwrap();
        let mut masks = File::create(&mask).unwrap();
        let mut bed = io::BufWriter::new(File::create(&windows).unwrap());
        let sequence = "ACGT".repeat(125);
        for chr in 1..=22 {
            writeln!(fa, ">chr{chr}").unwrap();
            writeln!(sizes, "chr{chr}\t800000").unwrap();
            writeln!(masks, "chr{chr}\t0\t500").unwrap();
            for start in (0..800_000).step_by(WINDOW) {
                writeln!(fa, "{sequence}").unwrap();
                writeln!(bed, "chr{chr}\t{start}\t{}\t40", start + WINDOW).unwrap();
            }
        }
        fa.flush().unwrap();
        bed.flush().unwrap();
        let manifest = format!("{windows}.provenance.tsv");
        let make_manifest = || {
            // Verify that the exact helper used by Shell and Nextflow produces
            // a format the Rust consumer recognizes.
            let helper = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../scripts/lib/alignment-provenance.sh");
            assert!(
                Command::new("bash")
                    .args([
                        "-e",
                        "-c",
                        r#"
                    source "$1"
                    write_alignment_provenance wgs-500-fast-mapq0 "$2" "$3" "$4" \
                        "$(alignment_input_stamp "$2")" "$(alignment_input_stamp "$3")"
                "#,
                        "bash"
                    ])
                    .arg(helper)
                    .args([&bam, &reference, &windows])
                    .status()
                    .unwrap()
                    .success()
            );
        };
        let candidate = Candidate {
            chrom: "1",
            id: "big",
            caller: "delly",
            kind: SvKind::Dup,
            start: 100_000,
            end: 700_000,
        };
        let mut o = Options {
            vcf,
            windows: None,
            manifest: Some(manifest),
            alignment: Some(bam.clone()),
            reference: Some(reference.clone()),
            fai: Some(fai),
            mask: Some(mask),
            min_bp: 500_000,
        };
        let read = |o: &Options| assess(o, [candidate].into_iter()).remove(0);
        assert_eq!(read(&o).status, "missing");
        o.windows = Some(windows.clone());
        assert_eq!(read(&o).status, "inconclusive"); // historical windows
        make_manifest();
        let evidence = read(&o);
        assert_eq!(evidence.status, "conflicting", "{evidence:?}");
        assert_eq!(evidence.ratio, Some(1.0));

        let class45 = path("class45.tsv");
        let out = path("checked.tsv");
        fs::write(&class45, concat!(
            "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tINFO\tFORMAT\tS\tAnnotation_mode\n",
            "big\t1\t100000\t700000\tDUP\t5\tSVCALLER=delly;END=700000\tGT:RDCN\t0/1:8\tfull\n",
        )).unwrap();
        let argv = [
            "--class45",
            &class45,
            "--depth-vcf",
            &o.vcf,
            "--depth-alignment",
            &bam,
            "--depth-reference",
            &reference,
            "--depth-fai",
            o.fai.as_deref().unwrap(),
            "--depth-mask",
            o.mask.as_deref().unwrap(),
            "--depth-min-bp",
            "500000",
            "--depth-regions",
            &windows,
            "--depth-manifest",
            o.manifest.as_deref().unwrap(),
            "--out",
            &out,
        ]
        .map(str::to_owned);
        assert_eq!(crate::sv::postfilter::cli(&argv), 0);
        let table = fs::read_to_string(out).unwrap();
        let mut lines = table.lines();
        let fields: HashMap<_, _> = lines
            .next()
            .unwrap()
            .split('\t')
            .zip(lines.next().unwrap().split('\t'))
            .collect();
        assert_eq!(fields[STATUS], "conflicting");
        assert_eq!(fields["AnnotSV_class"], "5");
        assert_eq!(fields["ACMG_class"], "5");
        assert_eq!(fields["Depth_support"], "unknown");
        assert_eq!(fields["S"], "0/1:8");

        o.min_bp = DEFAULT_MIN_BP;
        assert_eq!(read(&o).status, "not_applicable");
        assert_eq!(
            assess(
                &o,
                [Candidate {
                    chrom: "X",
                    end: 2_000_000,
                    ..candidate
                }]
                .into_iter()
            )[0]
            .status,
            "inconclusive"
        );
        o.min_bp = 500_000;
        fs::write(&bam, "different alignment contents").unwrap();
        assert!(
            read(&o)
                .detail
                .contains("alignment or reference has changed")
        );
        make_manifest();
        fs::write(&windows, "chr1\t0\t500\t40\n").unwrap();
        assert!(read(&o).detail.contains("windows have changed"));
        make_manifest();
        assert!(read(&o).detail.contains("expected WGS grid"));
        fs::remove_dir_all(&temp).unwrap();
    }
}
