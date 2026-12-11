//! The answer for one region: a site's genotype, or a gene's variants and
//! how much of it has a call; then the annotation and the reports.

use crate::Error;
use crate::query::{contig_name, is_rsid, norm_chrom};
use crate::resolve::Row;
use crate::summary::{self, Summary};
use crate::vcf::{Csq, Entry, Rec, Region};
use pycompat::{fmt, text};
use std::collections::BTreeSet;

/// CSQ fields worth printing, in order, with their label.
const CSQ_SHOW: [(&str, &str); 12] = [
    ("Consequence", "consequence"),
    ("IMPACT", "impact"),
    ("HGVSc", "HGVSc"),
    ("HGVSp", "HGVSp"),
    ("Existing_variation", "known as"),
    ("ClinVar_CLNSIG", "ClinVar (pipeline's ClinVar file)"),
    ("ClinVar_CLNREVSTAT", "ClinVar review status"),
    ("ClinVar_CLNDN", "ClinVar condition"),
    ("CLIN_SIG", "clinical significance (VEP cache)"),
    ("gnomADg_AF", "gnomAD genomes AF"),
    ("gnomADe_AF", "gnomAD exomes AF"),
    ("MAX_AF", "highest population AF"),
];

/// What one region's answer reads.
pub struct Ask<'a> {
    /// The query as given.
    pub query: &'a str,
    pub row: &'a Row,
    pub gvcf: &'a Region,
    pub ann: Option<&'a Region>,
    pub summary: Option<&'a Summary>,
    pub hide_secondary: bool,
}

/// Appends the answer to `out`. On an error, `out` holds what was written
/// before it, as the Python had printed it.
pub fn write(a: &Ask, out: &mut String) -> Result<(), Error> {
    if a.row.kind == "site" {
        site(a, out)
    } else {
        gene(a, out)
    }
}

fn push(out: &mut String, line: impl AsRef<str>) {
    out.push_str(line.as_ref());
    out.push('\n');
}

/// The CSQ entry to print: of `gene` when given; then the most severe
/// IMPACT, and among those VEP's PICK, MANE Select, the canonical
/// transcript, else the first.
fn pick<'a>(entries: Vec<Entry<'a>>, gene: Option<&str>) -> Option<Entry<'a>> {
    let mut entries = entries;
    if let Some(g) = gene {
        let up = text::upper(g);
        let mine: Vec<Entry> = entries
            .iter()
            .filter(|e| text::upper(e.get("SYMBOL")) == up)
            .cloned()
            .collect();
        if !mine.is_empty() {
            entries = mine;
        }
    }
    let rank = |e: &Entry| match e.get("IMPACT") {
        "HIGH" => 0,
        "MODERATE" => 1,
        "LOW" => 2,
        "MODIFIER" => 3,
        _ => 4,
    };
    let best = entries.iter().map(rank).min()?;
    let entries: Vec<Entry> = entries.into_iter().filter(|e| rank(e) == best).collect();
    let tests: [&dyn Fn(&Entry) -> bool; 3] = [
        &|e| e.get("PICK") == "1",
        &|e| !e.get("MANE_SELECT").is_empty(),
        &|e| e.get("CANONICAL") == "YES",
    ];
    for t in tests {
        if let Some(e) = entries.iter().find(|e| t(e)) {
            return Some(e.clone());
        }
    }
    entries.into_iter().next()
}

/// heterozygous, homozygous, hemizygous, half call or no call.
fn zygosity<T: PartialEq>(bases: &[Option<T>]) -> &'static str {
    let called: Vec<&T> = bases.iter().flatten().collect();
    if bases.is_empty() || called.is_empty() {
        "no call"
    } else if called.len() < bases.len() {
        "half call"
    } else if bases.len() == 1 {
        "hemizygous"
    } else if called.iter().all(|b| *b == called[0]) {
        "homozygous"
    } else {
        "heterozygous"
    }
}

fn fmt_gt(bases: &[Option<&str>], phased: bool) -> String {
    if bases.is_empty() {
        return ".".into();
    }
    let parts: Vec<&str> = bases.iter().map(|b| b.unwrap_or(".")).collect();
    parts.join(if phased { "|" } else { "/" })
}

fn depth_text(r: &Rec) -> String {
    let mut parts = Vec::new();
    for (k, label) in [
        ("DP", "depth"),
        ("MIN_DP", "lowest depth in the block"),
        ("GQ", "genotype quality"),
    ] {
        if let Some(v) = r.fmt(k).filter(|v| !v.is_empty() && *v != ".") {
            parts.push(format!("{label} {v}"));
        }
    }
    if !r.qual.is_empty() && r.qual != "." && !r.is_block() {
        parts.push(format!("QUAL {}", r.qual));
    }
    if parts.is_empty() {
        "no depth or quality recorded".into()
    } else {
        parts.join(", ")
    }
}

fn filtered(r: &Rec) -> bool {
    !matches!(r.filter.as_str(), "PASS" | "." | "")
}

/// Evidence that prevents a genotype from being used as a call. A missing
/// depth or quality field is common in imported genotype files.
fn call_problem(r: &Rec) -> Option<&'static str> {
    let value = |key| r.fmt(key).and_then(|v| v.parse::<i64>().ok());
    let depth = if r.is_block() {
        value("MIN_DP").or_else(|| value("DP"))
    } else {
        value("DP")
    };
    if depth == Some(0) {
        Some("zero read depth")
    } else if value("GQ").is_some_and(|gq| gq < 20) {
        Some("genotype quality below 20")
    } else if filtered(r) {
        Some("record failed the caller's filter")
    } else {
        None
    }
}

/// True when a `GT=0` reference block at `chrom:pos` is biologically haploid:
/// mitochondrial contigs always, and non-PAR chrX/chrY unless the sample is known
/// to be female. Autosomes and PAR regions are diploid.
fn biologically_haploid(chrom: &str, pos: u64, summary: Option<&Summary>) -> bool {
    if !og_io::one_copy(chrom.as_bytes(), pos) {
        return false;
    }
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    if matches!(c, "M" | "MT") {
        return true;
    }
    !matches!(summary::inferred_sex(summary), Some("female"))
}

/// The genotype lines of one position of the gVCF.
fn site_genotype(
    gvcf: &Region,
    chrom: &str,
    pos: u64,
    ref_: &str,
    summary: Option<&Summary>,
) -> Result<Vec<String>, Error> {
    let cover: Vec<&Rec> = gvcf
        .records
        .iter()
        .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
        .collect();
    if cover.is_empty() {
        return Ok(vec![
            "genotype: no call (no gVCF record covers this position)".into(),
        ]);
    }
    let has_alt = |r: &&Rec| r.has_alt_call().unwrap_or(false);
    let usable_alt = |r: &&Rec| has_alt(r) && call_problem(r).is_none();
    let r = cover
        .iter()
        .find(|r| r.pos == pos && !r.is_block() && usable_alt(r))
        .or_else(|| cover.iter().find(|r| r.pos == pos && !r.is_block()))
        .or_else(|| cover.iter().find(|r| !r.is_block() && usable_alt(r)))
        // A held spanning ALT conflicts with an overlapping reference block.
        .or_else(|| cover.iter().find(|r| !r.is_block() && has_alt(r)))
        .or_else(|| {
            cover
                .iter()
                .find(|r| r.is_block() && call_problem(r).is_none())
        })
        .or_else(|| cover.iter().find(|r| r.is_block()))
        .unwrap_or(&cover[0]);
    let (bases, phased) = r.bases()?;
    let mut lines = Vec::new();
    let at = format!("{}:{}-{}", contig_name(&r.chrom), r.pos, r.end);
    if let Some(problem) = call_problem(r)
        && bases.iter().any(Option::is_some)
    {
        let raw_gt = r.fmt("GT").unwrap_or(".");
        lines.push(format!(
            "genotype: no usable call ({problem}; VCF GT {raw_gt})"
        ));
    } else if r.is_block() {
        if !r.has_call()? {
            lines.push(format!(
                "genotype: no call (reference block {at} has no genotype)"
            ));
        } else {
            let (idx, phased) = r.gt()?;
            // The table's base, else the block's own when it starts here;
            // an empty one reads as none.
            let base = if !ref_.is_empty() && ref_ != "." {
                ref_
            } else if r.pos == pos {
                r.ref_.as_str()
            } else {
                ""
            };
            let base = if base.is_empty() { "ref" } else { base };
            let is_ref = |i: &Option<i128>| *i == Some(0);
            let gt = idx
                .iter()
                .map(|i| if is_ref(i) { base } else { "." })
                .collect::<Vec<_>>()
                .join(if phased { "|" } else { "/" });
            let what = if idx.iter().all(is_ref) {
                if idx.len() == 1 && biologically_haploid(chrom, pos, summary) {
                    "hemizygous reference"
                } else {
                    "homozygous reference"
                }
            } else {
                let marks: Vec<Option<u8>> = idx.iter().map(|i| is_ref(i).then_some(0)).collect();
                zygosity(&marks)
            };
            lines.push(format!(
                "genotype: {gt} ({what}, inside the reference block {at})"
            ));
        }
    } else if r.pos != pos {
        lines.push(format!(
            "genotype: this position lies inside the variant called at {}:{} {}>{}, genotype {} ({})",
            contig_name(&r.chrom),
            r.pos,
            r.ref_,
            r.real_alts().join(","),
            fmt_gt(&bases, phased),
            zygosity(&bases)
        ));
    } else {
        let alts = r.real_alts().join(",");
        lines.push(format!(
            "genotype: {} ({}; REF {}, ALT {})",
            fmt_gt(&bases, phased),
            zygosity(&bases),
            r.ref_,
            if alts.is_empty() { "." } else { &alts }
        ));
    }
    lines.push(format!("evidence: {}", depth_text(r)));
    if filtered(r) {
        lines.push(format!(
            "filter: {} (the caller did not pass this call; read it as uncertain)",
            r.filter
        ));
    }
    Ok(lines)
}

/// VEP writes a comma inside a value as `&`; ClinVar writes spaces as `_`.
/// Then `re.sub(r"\s*,\s*", ", ", v).strip()`.
fn clinvar_text(v: &str) -> String {
    let v = v.replace('&', ",").replace('_', " ");
    let parts: Vec<&str> = v.split(',').collect();
    let last = parts.len() - 1;
    let parts: Vec<&str> = parts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let p = if i > 0 {
                p.trim_start_matches(text::is_space)
            } else {
                p
            };
            if i < last {
                p.trim_end_matches(text::is_space)
            } else {
                p
            }
        })
        .collect();
    text::strip(&parts.join(", "), None).to_owned()
}

fn annotation_lines(
    r: &Rec,
    fields: &Csq,
    gene: Option<&str>,
    indent: &str,
    hide_secondary: bool,
) -> Vec<String> {
    use og_summary::secondary_findings::hides;

    let entries = r.csq(fields);
    let hide_clinvar = hide_secondary
        && (gene.is_some_and(hides)
            || ["PGP_GENE", "GENEINFO"]
                .iter()
                .any(|key| r.info_str(key).is_some_and(hides))
            || entries.iter().any(|e| hides(e.get("SYMBOL"))));
    let e = pick(entries, gene);
    let mut out = Vec::new();
    let get = |k: &str| e.as_ref().map_or("", |e| e.get(k));
    let sym = get("SYMBOL");
    if !sym.is_empty() {
        out.push(format!("{indent}gene: {sym}"));
    }
    for (k, label) in CSQ_SHOW {
        let v = get(k);
        let v = if k.starts_with("ClinVar_") || k == "CLIN_SIG" {
            if hide_clinvar {
                continue;
            }
            clinvar_text(v)
        } else {
            v.replace('&', ", ")
        };
        if !v.is_empty() {
            out.push(format!("{indent}{label}: {v}"));
        }
    }
    for k in ["CLNSIG", "CLNREVSTAT", "CLNDN"] {
        if !hide_clinvar
            && let Some(v) = r.info_str(k).filter(|v| !v.is_empty())
            && get(&format!("ClinVar_{k}")).is_empty()
        {
            out.push(format!("{indent}ClinVar {k}: {}", v.replace('_', " ")));
        }
    }
    if !fields.is_empty() && e.is_none() {
        out.push(format!("{indent}(no VEP annotation on this record)"));
    }
    out
}

fn site(a: &Ask, out: &mut String) -> Result<(), Error> {
    let chrom = norm_chrom(&a.row.chrom);
    let pos = a.row.start;
    let from = if a.row.source.is_empty() {
        String::new()
    } else {
        format!("; from {}", a.row.source)
    };
    push(
        out,
        format!(
            "== {}: {}:{pos} (GRCh38{from})",
            a.query,
            contig_name(&chrom)
        ),
    );
    for line in site_genotype(a.gvcf, &chrom, pos, &a.row.ref_, a.summary)? {
        push(out, format!("  {line}"));
    }
    let mut genes = BTreeSet::new();
    let mut rsid = is_rsid(a.query).then(|| a.query.to_ascii_lowercase());
    match a.ann {
        None => push(
            out,
            "  annotation: no annotated VCF (step 13), so no consequence, ClinVar or gnomAD",
        ),
        Some(ann) => {
            let recs: Vec<&Rec> = ann
                .records
                .iter()
                .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
                .collect();
            if recs.is_empty() {
                push(
                    out,
                    "  annotation: no variant of this sample here in the annotated VCF (it holds only the \
                     sample's variant calls); ClinVar and gnomAD are not read for a reference or no-call site",
                );
            }
            for r in recs {
                let (bases, phased) = r.bases()?;
                push(
                    out,
                    format!(
                        "  variant: {}:{} {}>{} {} ({})",
                        contig_name(&r.chrom),
                        r.pos,
                        r.ref_,
                        r.alts.join(","),
                        fmt_gt(&bases, phased),
                        zygosity(&bases)
                    ),
                );
                for line in annotation_lines(r, &ann.csq, None, "    ", a.hide_secondary) {
                    push(out, line);
                }
                genes.extend(r.symbols(&ann.csq));
                if rsid.is_none() {
                    rsid = r
                        .ids(&ann.csq)
                        .iter()
                        .map(|i| text::lower(i))
                        .find(|i| i.starts_with("rs"));
                }
            }
        }
    }
    push(out, "  in the reports:");
    for line in summary::lines(a.summary, &genes, rsid.as_deref())? {
        push(out, line);
    }
    Ok(())
}

/// Count intervals covered by a usable variant or an uncontradicted reference block.
fn covered(gvcf: &Region, chrom: &str, start: u64, end: u64) -> Result<u64, Error> {
    enum Evidence {
        Variant,
        Block,
        HeldAlt,
    }

    let mut bounds = Vec::new();
    for r in &gvcf.records {
        let first = r.pos.max(start);
        let last = r.end.min(end);
        if r.chrom != chrom || first > last {
            continue;
        }
        let usable = if call_problem(r).is_none() {
            let (bases, _) = r.bases()?;
            !bases.is_empty()
                && bases
                    .iter()
                    .all(|base| !matches!(base, None | Some("<*>" | "<NON_REF>" | "*")))
        } else {
            false
        };
        let evidence = match (usable, r.is_block()) {
            (true, true) => Evidence::Block,
            (true, false) => Evidence::Variant,
            // A half call containing a real ALT contradicts reference
            // coverage even though it cannot establish full coverage.
            (false, false) if r.has_alt_call().unwrap_or(false) => Evidence::HeldAlt,
            _ => continue,
        };
        let after_last = u128::from(last) + 1;
        let source = evidence as usize;
        bounds.push((u128::from(first), source, 1));
        bounds.push((after_last, source, -1));
    }
    bounds.sort_unstable();
    let mut active = [0_i64; 3];
    let mut total = 0;
    let mut previous = u128::from(start);
    for (position, source, change) in bounds {
        // As in a site query, a held ALT masks a reference block. A
        // separate usable variant can still support a call at that position.
        let [variants, blocks, held_alts] = active;
        if variants > 0 || (blocks > 0 && held_alts == 0) {
            total += position - previous;
        }
        active[source] += change;
        previous = position;
    }
    u64::try_from(total).map_err(|_| Error::other("genotype coverage exceeds the coordinate limit"))
}

fn gene(a: &Ask, out: &mut String) -> Result<(), Error> {
    let chrom = norm_chrom(&a.row.chrom);
    let (start, end) = (a.row.start, a.row.end);
    let gene = a.query;
    let source = if a.row.source.is_empty() {
        "gene span"
    } else {
        &a.row.source
    };
    push(
        out,
        format!(
            "== {gene}: {}:{start}-{end} (GRCh38; {source})",
            contig_name(&chrom)
        ),
    );
    let span = (end + 1)
        .checked_sub(start)
        .filter(|&s| s > 0)
        .ok_or_else(|| Error::other(format!("the gene span {start}-{end} is empty")))?;
    let cov = covered(a.gvcf, &chrom, start, end)?;
    push(
        out,
        format!(
            "  gVCF: {} of {} bases have a usable genotype call ({}%)",
            fmt::int_grouped(i128::from(cov)),
            fmt::int_grouped(i128::from(span)),
            fmt::fixed(100.0 * cov as f64 / span as f64, 1)
        ),
    );
    let mut listed = 0;
    let inside = |r: &&Rec| r.chrom == chrom && r.end >= start && r.pos <= end;
    if let Some(ann) = a.ann {
        push(out, "  variants called in the gene (annotated VCF):");
        let up = text::upper(gene);
        for r in ann.records.iter().filter(inside) {
            if !ann.csq.is_empty() && !r.symbols(&ann.csq).iter().any(|s| text::upper(s) == up) {
                continue;
            }
            let (bases, phased) = r.bases()?;
            let ids = r.ids(&ann.csq).join(",");
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {} ({}; {}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.alts.join(","),
                    fmt_gt(&bases, phased),
                    zygosity(&bases),
                    if ids.is_empty() { "no rsID" } else { &ids },
                    depth_text(r)
                ),
            );
            for line in annotation_lines(r, &ann.csq, Some(gene), "      ", a.hide_secondary) {
                push(out, line);
            }
            listed += 1;
        }
    } else {
        push(
            out,
            "  variants called in the gene (gVCF; no annotated VCF from step 13, so no consequence, ClinVar or gnomAD):",
        );
        for r in a.gvcf.records.iter().filter(inside) {
            if r.is_block() || !r.has_alt_call()? {
                continue;
            }
            let (bases, phased) = r.bases()?;
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {} ({}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.real_alts().join(","),
                    fmt_gt(&bases, phased),
                    zygosity(&bases),
                    depth_text(r)
                ),
            );
            listed += 1;
        }
    }
    if listed == 0 {
        push(out, "  - no variants listed in this file");
    }
    push(out, "  in the reports:");
    let genes = BTreeSet::from([gene.to_owned()]);
    for line in summary::lines(a.summary, &genes, None)? {
        push(out, line);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clinvar_text_is_python_re_sub() {
        assert_eq!(
            clinvar_text("criteria_provided&_multiple_submitters"),
            "criteria provided, multiple submitters"
        );
        assert_eq!(clinvar_text("a , b,c "), "a, b, c");
        assert_eq!(clinvar_text("a, ,b"), "a, , b");
        assert_eq!(clinvar_text(""), "");
    }

    #[test]
    fn coverage_is_a_union() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT\t0/1"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT\t0/0"),
                rec("chr7\t106\t.\tC\t<*>\t0\t.\tEND=106\tGT\t./."),
            ],
        };
        // 100-104 by the deletion, 101-103 again by the block: 5 bases, not 8.
        assert_eq!(covered(&g, "7", 100, 109).unwrap(), 5);
    }

    #[test]
    fn incomplete_alt_masks_a_reference_block_but_not_a_usable_variant() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let mut g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t1/.:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        assert_eq!(covered(&g, "7", 101, 103).unwrap(), 0);
        g.records
            .push(rec("chr7\t102\t.\tG\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"));
        assert_eq!(covered(&g, "7", 101, 103).unwrap(), 1);
    }

    #[test]
    fn reversed_intervals_do_not_subtract_from_valid_coverage() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:40:28"),
                rec("chr7\t150\t.\tA\t<*>\t0\t.\tEND=121\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        assert_eq!(covered(&g, "7", 100, 200).unwrap(), 101);
    }

    #[test]
    fn site_and_gene_require_reference_evidence() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=109\tGT:GQ:MIN_DP\t0/0:1:0"),
                rec("chr7\t110\t.\tA\t<*>\t0\t.\tEND=119\tGT:GQ:MIN_DP\t0/0:19:25"),
                rec("chr7\t120\t.\tA\t<*>\t0\t.\tEND=129\tGT:GQ:DP:MIN_DP\t0/0:50:30:0"),
                rec("chr7\t130\t.\tA\t<*>\t0\t.\tEND=139\tGT:GQ:MIN_DP\t0/.:50:25"),
                rec("chr7\t140\t.\tA\t<*>\t0\t.\tEND=149\tGT:GQ:MIN_DP\t0/0:50:25"),
                rec("chr7\t150\t.\tA\tC,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:50:0"),
            ],
        };
        let site = |pos| site_genotype(&g, "7", pos, "A", None).unwrap();
        let uncovered = site(105);
        assert_eq!(
            uncovered[0],
            "genotype: no usable call (zero read depth; VCF GT 0/0)"
        );
        assert!(uncovered[1].contains("lowest depth in the block 0, genotype quality 1"));
        assert!(site(115)[0].contains("genotype quality below 20"));
        assert!(site(125)[0].contains("zero read depth"));
        assert!(site(135)[0].contains("A/. (half call"));
        assert!(site(145)[0].contains("A/A (homozygous reference"));
        assert!(site(150)[0].contains("zero read depth"));
        assert_eq!(covered(&g, "7", 100, 109).unwrap(), 0);
        assert_eq!(covered(&g, "7", 100, 150).unwrap(), 10);
    }

    #[test]
    fn zygosity_names() {
        assert_eq!(zygosity(&[Some("A"), Some("T")]), "heterozygous");
        assert_eq!(zygosity(&[Some("A"), None]), "half call");
        assert_eq!(zygosity(&[Some("A")]), "hemizygous");
        assert_eq!(zygosity::<&str>(&[None, None]), "no call");
        assert_eq!(zygosity::<&str>(&[]), "no call");
    }

    #[test]
    fn site_genotype_prefers_usable_same_position_alt() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t115\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:0:40"),
                rec("chr7\t115\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
            ],
        };
        let site = |region| site_genotype(region, "7", 115, "A", None).unwrap();
        assert_eq!(site(&g)[0], "genotype: A/T (heterozygous; REF A, ALT T)");
        let held_only = Region {
            csq: Csq::default(),
            records: vec![rec("chr7\t115\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:0:40")],
        };
        assert_eq!(
            site(&held_only)[0],
            "genotype: no usable call (zero read depth; VCF GT 0/1)"
        );
    }

    #[test]
    fn site_genotype_prefers_overlapping_deletion_over_gvcf_ref_block() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        let lines = site_genotype(&g, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: this position lies inside the variant called at chr7:100 ACGTA>A, genotype ACGTA/A (heterozygous)"
        );
    }

    #[test]
    fn site_genotype_labels_haploid_gvcf_ref_block_hemizygous_reference() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25"),
                rec("chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:50:25"),
            ],
        };
        let hap = site_genotype(&g, "X", 101_399_747, "C", None).unwrap();
        assert_eq!(
            hap[0],
            "genotype: C (hemizygous reference, inside the reference block chrX:101399700-101399800)"
        );
        let dip = site_genotype(&g, "1", 150, "A", None).unwrap();
        assert_eq!(
            dip[0],
            "genotype: A/A (homozygous reference, inside the reference block chr1:100-200)"
        );
    }

    #[test]
    fn site_genotype_distinguishes_uncalled_and_held_overlapping_alleles() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        // Probe 1a: RefCall 0/0 upstream candidate deletion + passing 0/0 ref block.
        let g_refcall = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA,<*>\t0\tRefCall\t.\tGT:DP:GQ\t0/0:30:40"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        let lines = site_genotype(&g_refcall, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: G/G (homozygous reference, inside the reference block chr7:101-103)"
        );

        // Probe 1b: LowQual ./. upstream candidate deletion + passing 0/0 ref block.
        let g_lowqual = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA,<*>\t0\tLowQual\t.\tGT:DP:GQ\t./.:5:0"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        let lines = site_genotype(&g_lowqual, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: G/G (homozygous reference, inside the reference block chr7:101-103)"
        );

        // A held 0/1 deletion conflicts with the overlapping 0/0 block.
        for filter in ["PASS", "LowQual"] {
            let held = Region {
                csq: Csq::default(),
                records: vec![
                    rec(&format!(
                        "chr7\t100\t.\tACGTA\tA\t10\t{filter}\t.\tGT:DP:GQ\t0/1:10:10"
                    )),
                    rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
                ],
            };
            let lines = site_genotype(&held, "7", 102, "G", None).unwrap();
            assert_eq!(
                lines[0], "genotype: no usable call (genotype quality below 20; VCF GT 0/1)",
                "{filter}"
            );
            assert_eq!(covered(&held, "7", 100, 105).unwrap(), 0, "{filter}");
        }
        assert_eq!(covered(&g_refcall, "7", 100, 105).unwrap(), 3);
        assert_eq!(covered(&g_lowqual, "7", 100, 105).unwrap(), 3);

        // Passing called variant wins over an earlier filtered called variant.
        let g_pass_over_filt = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t10\tLowQual\t.\tGT:DP:GQ\t0/1:10:10"),
                rec("chr7\t100\t.\tACGTA\tAC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        let lines = site_genotype(&g_pass_over_filt, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: this position lies inside the variant called at chr7:100 ACGTA>AC, genotype ACGTA/AC (heterozygous)"
        );
        assert_eq!(covered(&g_pass_over_filt, "7", 100, 105).unwrap(), 5);
    }

    #[test]
    fn site_genotype_hemizygous_reference_only_at_biologically_haploid_sites() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let run_site = |chrom: &str, pos: u64, ref_: &str, line: &str, sex: Option<&str>| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(line)],
            };
            let row = Row {
                kind: "site",
                chrom: chrom.into(),
                start: pos,
                end: pos,
                ref_: ref_.into(),
                source: "position".into(),
            };
            let summary = sex.map(|sx| {
                Ok(pycompat::json::loads(&format!(
                    r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{"inferred_sex":"{sx}"}}}}}}}}"#
                ))
                .unwrap())
            });
            let mut out = String::new();
            write(
                &Ask {
                    query: "q",
                    row: &row,
                    gvcf: &g,
                    ann: None,
                    summary: summary.as_ref(),
                    hide_secondary: false,
                },
                &mut out,
            )
            .unwrap();
            out.lines().nth(1).unwrap().trim().to_owned()
        };

        // Probe 2a: autosome GT=0 caller oddity stays homozygous reference.
        assert_eq!(
            run_site(
                "chr1",
                150,
                "A",
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (homozygous reference, inside the reference block chr1:100-200)"
        );
        // Probe 2b: chrX PAR1 GT=0 caller oddity stays homozygous reference even in a male.
        assert_eq!(
            run_site(
                "chrX",
                100_100,
                "A",
                "chrX\t100000\t.\tA\t<*>\t0\t.\tEND=100200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (homozygous reference, inside the reference block chrX:100000-100200)"
        );
        // Female sample on non-PAR chrX stays homozygous reference.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: C (homozygous reference, inside the reference block chrX:101399700-101399800)"
        );
        // Male sample on non-PAR chrX is hemizygous reference.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: C (hemizygous reference, inside the reference block chrX:101399700-101399800)"
        );
        // chrM is hemizygous reference regardless of sex.
        assert_eq!(
            run_site(
                "chrM",
                1555,
                "A",
                "chrM\t1500\t.\tA\t<*>\t0\t.\tEND=1600\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: A (hemizygous reference, inside the reference block chrM:1500-1600)"
        );
    }
}
