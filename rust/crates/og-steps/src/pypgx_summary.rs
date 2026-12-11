//! Step 32's summary of pypgx's results (`docs/32-pypgx.md`).
//!
//! ```text
//! og pgx pypgx-summary --outbase DIR --bam-genes "G ..." --vcf-genes "G ..."
//!                      --vcf VCF --out SUMMARY.tsv [--not-callable GENE ...]
//!                      [--gq-floor 20] [--pypgx-data DIR]
//! ```
//!
//! Per gene: the diplotype, phenotype and copy-number call pypgx wrote in
//! `DIR/<gene>/results.zip`, and for each star allele called the variants
//! that define it (pypgx's core variants on GRCh38), looked up in the VCF
//! pypgx read: how many it holds, the lowest GQ among them, the weakest one
//! with its AD, their FILTER, and `low-confidence: check the reads` when one
//! has a GQ below the floor. A gene in `--not-callable` (GSTT1 on a
//! reference without ALT contigs) is not callable on this reference, not
//! FAILED.
//!
//! It reads pypgx's own files instead of running pypgx's Python: the
//! results archive is a zip whose `data.tsv` is the sample table `pypgx
//! print-data` prints, and the star-allele definitions and phenotype rules
//! are pypgx's packaged `allele-table.csv` and `gene-table.csv`, found
//! beside the `pypgx` on `PATH` (`--pypgx-data` names the folder). The VCF
//! is read through its tabix index. pandas reads those tables, so a cell
//! pandas reads as missing (`N/A`, `NA`, empty, ...) is missing here too.
//!
//! This is `bin/pgx_outside_calls.py pypgx-summary` rewritten. On purpose:
//! a VCF without an index, or pypgx tables that cannot be found, give one
//! WARNING and `not looked up`, where the Python stopped with a traceback;
//! the summary is written whole or not at all.

use std::collections::HashSet;
use std::fmt::Write as _;
use std::io::{self, BufRead, Read, Write};
use std::path::{Path, PathBuf};

use og_io::Utf8;
use pycompat::csv::{Quoting, Reader};

use crate::pgx_rules::{self, CYP2D6_GT_OK, Error, NO_CALL, TextLines, is_call, strip};

/// The summary's columns. `Core_dosage` comes last, so readers that count
/// columns keep the first eleven where they were: on the CYP2C19 row it is
/// the rs4244285-A copy number (`0`, `1` or `2`) that the VCF's passing
/// genotypes agree on, and it is empty everywhere else and whenever no
/// dosage was verified. `Defining_variants` is display text only.
pub const SUMMARY_HEADER: [&str; 12] = [
    "Gene",
    "Diplotype",
    "Phenotype",
    "CNV_call",
    "Source",
    "Status",
    "Defining_variants",
    "Min_GQ",
    "Weakest_variant",
    "Defining_filter",
    "Quality",
    "Core_dosage",
];
/// The status of a gene the reference cannot hold.
pub const NOT_CALLABLE: &str = "not callable on this reference";
/// The quality flag of a call resting on a variant below the GQ floor.
pub const LOW_GQ: &str = "low-confidence: check the reads";
/// The quality flag of a call resting on a variant the VCF gives no GQ.
pub const NO_GQ: &str = "GQ not in the VCF: check the reads";
/// The GQ below which a defining variant flags the call.
pub const DEFAULT_GQ_FLOOR: i64 = 20;

/// The cells pandas' `read_csv` reads as missing (pandas 2.3, the pypgx
/// 0.26.0 image).
const PANDAS_NA: [&str; 19] = [
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN",
    "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
];

fn pandas_na(s: &str) -> bool {
    PANDAS_NA.contains(&s)
}

// --- star alleles and their evidence -----------------------------------------

/// The star alleles of a pypgx diplotype, each once: `*2x2/*4` gives `*2`,
/// `*4` (a copy count is not an allele), `*36+*10/*4` gives `*36`, `*10`,
/// `*4`; a no-call gives none.
pub fn star_alleles(diplotype: &str) -> Vec<String> {
    let d = strip(diplotype);
    if NO_CALL.contains(&pycompat::text::lower(d).as_str()) || !d.contains('/') {
        return Vec::new();
    }
    let mut out: Vec<String> = Vec::new();
    for half in d.split('/') {
        for a in half.split('+') {
            let a = without_copy_count(strip(a));
            if !a.is_empty() && !out.iter().any(|x| x == a) {
                out.push(a.to_owned());
            }
        }
    }
    out
}

/// `re.sub(r"x(\d+|N)$", "", a)`: a trailing copy count cut.
fn without_copy_count(a: &str) -> &str {
    if let Some(head) = a.strip_suffix("xN") {
        return head;
    }
    let digits = a.len() - a.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if digits > 0 && a[..a.len() - digits].ends_with('x') {
        return &a[..a.len() - digits - 1];
    }
    a
}

/// The predicted CYP2D6 phenotype for a diplotype independently of its
/// analytical evidence. Activity values are from the versioned CPIC snapshot,
/// and the cutoffs are CPIC's 2026 Table 1 (doi:10.1002/cpt.70291).
pub fn cyp2d6_phenotype(diplotype: &str) -> Option<&'static str> {
    const ACTIVITY: &str = include_str!("../data/cyp2d6-cpic.tsv");
    fn allele_score(allele: &str) -> Option<f64> {
        let allele = strip(allele);
        let lookup = |name: &str| {
            ACTIVITY
                .lines()
                .filter_map(|line| line.split_once('\t'))
                .find(|(a, _)| *a == name)
                .and_then(|(_, value)| value.trim_start_matches('≥').parse::<f64>().ok())
        };
        lookup(allele).or_else(|| {
            let (base, copies) = allele.rsplit_once('x')?;
            if copies.parse::<u32>().ok()? >= 3 {
                lookup(&format!("{base}x≥3"))
            } else {
                None
            }
        })
    }

    let (a, b) = diplotype.split_once('/')?;
    let score = allele_score(a)? + allele_score(b)?;
    Some(if score > 2.25 {
        "Ultrarapid Metabolizer"
    } else if score >= 1.25 {
        "Normal Metabolizer"
    } else if score > 0.0 {
        "Intermediate Metabolizer"
    } else {
        "Poor Metabolizer"
    })
}

/// Qualify the evidence for a one-caller result and interpret its phenotype.
/// The called variants do not establish that a chromosome carries *1, because
/// that allele has no defining ALT on GRCh38. Keep the raw diplotype for Cyrius
/// comparison, but require positive evidence before giving it a phenotype here.
fn cyp2d6_evidence(diplotype: &str, evidence: &mut [String]) -> &'static str {
    if star_alleles(diplotype).iter().any(|a| a == "*1") {
        const REFERENCE_UNVERIFIED: &str = "CYP2D6 reference allele not verified";
        if matches!(evidence[3].as_str(), "PASS" | "none") {
            evidence[3] = REFERENCE_UNVERIFIED.to_owned();
        } else {
            let _ = write!(evidence[3], "; {REFERENCE_UNVERIFIED}");
        }
    } else if evidence[3] == "PASS" && evidence[4] == "ok" {
        evidence[4] = CYP2D6_GT_OK.to_owned();
        return cyp2d6_phenotype(diplotype).unwrap_or("Indeterminate (no CPIC activity value)");
    }
    "Indeterminate (CYP2D6 variant evidence)"
}

/// Whether a complete GT names the defining ALT. A listed ALT is not a
/// sample call, and a partially missing genotype cannot establish it.
fn genotype_calls_alt(genotype: &str, alt: usize, n_alts: usize) -> bool {
    let mut present = false;
    for a in genotype.split(['/', '|']) {
        let Ok(i) = a.parse::<usize>() else {
            return false;
        };
        if i > n_alts {
            return false;
        }
        present |= i == alt;
    }
    present
}

/// What the VCF says at one defining variant.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    /// The FILTER column (`PASS`, `.`, or the filters).
    pub filter: String,
    /// The first sample's GQ, when it has one.
    pub gq: Option<i64>,
    /// The first sample's AD, `.` without one.
    pub ad: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AltSupport {
    Homozygous,
    Heterozygous,
    Phased { phase_set: PhaseSet, first: bool },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PhaseSet {
    Implicit,
    Explicit(u32),
}

struct Observation {
    site: Site,
    gt: String,
    phase_set: Option<PhaseSet>,
    alt: usize,
    allele_count: usize,
    sample_pass: bool,
}

impl Observation {
    fn mentions_alt(&self) -> bool {
        self.gt
            .split(['/', '|'])
            .any(|a| a.parse::<usize>().ok() == Some(self.alt))
    }

    fn site_diploid_gt(&self) -> Option<(Option<usize>, Option<usize>)> {
        if self.site.filter != "PASS" || !self.sample_pass {
            return None;
        }
        let allele = |a: &str| {
            if a == "." {
                Some(None)
            } else {
                a.parse::<usize>()
                    .ok()
                    .filter(|&i| i < self.allele_count)
                    .map(Some)
            }
        };
        let (a, b) = self.gt.split_once(['/', '|'])?;
        Some((allele(a)?, allele(b)?))
    }

    fn meets_gq_floor(&self, floor: i64) -> bool {
        self.site.gq.is_some_and(|gq| gq >= floor)
    }

    fn diploid_gt(&self, floor: i64) -> Option<(Option<usize>, Option<usize>)> {
        self.meets_gq_floor(floor)
            .then(|| self.site_diploid_gt())
            .flatten()
    }

    fn diploid(&self, floor: i64) -> Option<(usize, usize)> {
        let (a, b) = self.diploid_gt(floor)?;
        Some((a?, b?))
    }

    fn alt_copies(&self, floor: i64) -> Option<usize> {
        let (a, b) = self.diploid(floor)?;
        Some(usize::from(a == self.alt) + usize::from(b == self.alt))
    }

    fn alt_dosage_bounds(&self, floor: i64) -> Option<std::ops::RangeInclusive<usize>> {
        let (a, b) = self.diploid_gt(floor)?;
        let alleles = [a, b];
        let known_alt = alleles.into_iter().filter(|a| *a == Some(self.alt)).count();
        let unknown = alleles.into_iter().filter(Option::is_none).count();
        Some(known_alt..=known_alt + unknown)
    }

    fn support(&self, floor: i64) -> Option<AltSupport> {
        let (a, b) = self.diploid(floor)?;
        if a == self.alt && b == self.alt {
            return Some(AltSupport::Homozygous);
        }
        // One copy carries the defining ALT. The other copy may be REF or
        // another ALT at this position; the phase check decides the rest.
        if a != self.alt && b != self.alt {
            return None;
        }
        Some(match self.phase_set.filter(|_| self.gt.contains('|')) {
            Some(phase_set) => AltSupport::Phased {
                phase_set,
                first: a == self.alt,
            },
            None => AltSupport::Heterozygous,
        })
    }
}

/// CPIC's current labels apply to these exact diplotypes once the source
/// caller and the genotype evidence support their copy count and phase.
fn thiopurine_phenotype(
    gene: &str,
    diplotype: &str,
    mut support: impl FnMut(&str) -> Result<Option<AltSupport>, Error>,
) -> Result<Option<&'static str>, Error> {
    const PHENOTYPES: &str = include_str!("../data/thiopurine-cpic.tsv");
    let Some((a, b)) = diplotype.split_once('/') else {
        return Ok(None);
    };
    let mut alleles = [strip(a), strip(b)];
    alleles.sort_unstable();
    let Some(phenotype) = PHENOTYPES.lines().find_map(|line| {
        let mut fields = line.split('\t');
        let (g, a, b, phenotype) = (
            fields.next()?,
            fields.next()?,
            fields.next()?,
            fields.next()?,
        );
        (g == gene && [a, b] == alleles).then_some(phenotype)
    }) else {
        return Ok(None);
    };
    let first = support(alleles[0])?;
    let supported = if alleles[0] == alleles[1] {
        first == Some(AltSupport::Homozygous)
    } else {
        let second = support(alleles[1])?;
        matches!((first, second), (
            Some(AltSupport::Phased {phase_set: p, first: a}),
            Some(AltSupport::Phased {phase_set: q, first: b}),
        ) if p == q && a != b)
    };
    Ok(Some(if supported {
        phenotype
    } else {
        "Indeterminate (thiopurine diplotype evidence)"
    }))
}

const CYP2C19_STAR2_CORE: &str = "10-94781859-G-A";
const CYP2C19_REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";

/// Return evidence for a verified dosage, an observed ALT, or an
/// incomplete diploid GT at the matching marker with passing filters.
fn cyp2c19_marker(rows: &[Observation], floor: i64) -> Option<(&Observation, Option<usize>)> {
    let dosage = cyp2c19_verified_dosage(rows, floor);
    let observed = rows
        .iter()
        .find(|row| {
            row.alt_copies(floor)
                .is_some_and(|copies| copies > 0 || dosage == Some(0))
        })
        .or_else(|| rows.iter().find(|row| row.mentions_alt()))
        .or_else(|| {
            rows.iter().find(|row| match row.site_diploid_gt() {
                Some((Some(_), None) | (None, Some(_))) => true,
                // A fully missing GT keeps the existing quality requirement.
                Some((None, None)) => row.meets_gq_floor(floor),
                _ => false,
            })
        })?;
    Some((observed, dosage))
}

/// A complete passing GT establishes the rs4244285-A copy number. Known
/// alleles on each passing matching record must permit that number. Zero
/// additionally requires that no matching record names the ALT.
fn cyp2c19_verified_dosage(rows: &[Observation], floor: i64) -> Option<usize> {
    let copies = rows.iter().find_map(|row| row.alt_copies(floor))?;
    if rows
        .iter()
        .filter_map(|row| row.alt_dosage_bounds(floor))
        .any(|bounds| !bounds.contains(&copies))
        || (copies == 0 && rows.iter().any(Observation::mentions_alt))
    {
        return None;
    }
    Some(copies)
}

fn cyp2c19_core_explained(
    diplotype: &str,
    copies: usize,
    mut variants: impl FnMut(&str) -> Option<Vec<String>>,
) -> bool {
    if !is_call(diplotype) {
        return false;
    }
    let Some((first, second)) = diplotype.split_once('/') else {
        return false;
    };
    let mut has_core = |allele| {
        variants(strip(allele)).map(|vs| {
            vs.iter()
                .any(|v| v.trim_start_matches("chr") == CYP2C19_STAR2_CORE)
        })
    };
    matches!((has_core(first), has_core(second)), (Some(a), Some(b)) if usize::from(a) + usize::from(b) == copies)
}

/// `chr22:42128945 C>T` for pypgx's `22-42128945-C-T`.
fn variant_name(v: &str) -> String {
    let v = v.replacen("chr", "", 1);
    let p: Vec<&str> = v.splitn(4, '-').collect();
    match p.as_slice() {
        [c, pos, r, a] => format!("chr{c}:{pos} {r}>{a}"),
        _ => format!("chr{v}"),
    }
}

/// The five evidence cells (`Defining_variants Min_GQ Weakest_variant
/// Defining_filter Quality`) of one call. `variants_of(allele)`: the
/// variants pypgx defines it by, empty for one defined by none (`*1`, a
/// deletion), `None` for one pypgx's table lacks. `lookup(variant)`: the
/// VCF's record there, `None` when it has none.
pub fn defining_evidence(
    diplotype: &str,
    mut variants_of: impl FnMut(&str) -> Option<Vec<String>>,
    mut lookup: impl FnMut(&str) -> Result<Option<Site>, Error>,
    floor: i64,
) -> Result<[String; 5], Error> {
    let na = || "N/A".to_owned();
    let alleles = star_alleles(diplotype);
    if alleles.is_empty() {
        return Ok([na(), na(), na(), na(), na()]);
    }
    let (mut variants, mut unknown): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    for a in &alleles {
        match variants_of(a) {
            None => unknown.push(a.clone()),
            Some(vs) => {
                for v in vs {
                    if !variants.contains(&v) {
                        variants.push(v);
                    }
                }
            }
        }
    }
    let not_in_table =
        (!unknown.is_empty()).then(|| format!("not in pypgx's table: {}", unknown.join(", ")));
    if variants.is_empty() {
        return Ok(match not_in_table {
            Some(t) => ["unknown".to_owned(), na(), na(), t, na()],
            None => ["none".to_owned(), na(), na(), "none".to_owned(), na()],
        });
    }
    let (mut found, mut missing, mut not_pass) = (Vec::new(), Vec::new(), Vec::new());
    for v in &variants {
        let name = variant_name(v);
        let Some(site) = lookup(v)? else {
            missing.push(name);
            continue;
        };
        if site.filter != "PASS" {
            let f = if site.filter == "." {
                "no filter"
            } else {
                site.filter.as_str()
            };
            not_pass.push(format!("{name} {f}"));
        }
        found.push((site.gq, name, site.ad));
    }
    let with_gq: Vec<(i64, &String, &String)> = found
        .iter()
        .filter_map(|(gq, name, ad)| gq.map(|g| (g, name, ad)))
        .collect();
    let weakest = with_gq.iter().min().copied();
    let filt = if missing.is_empty() && not_pass.is_empty() && unknown.is_empty() {
        "PASS".to_owned()
    } else {
        let mut parts = Vec::new();
        if !not_pass.is_empty() {
            parts.push(format!("not PASS: {}", not_pass.join(", ")));
        }
        if !missing.is_empty() {
            parts.push(format!("not in the VCF: {}", missing.join(", ")));
        }
        parts.extend(not_in_table);
        parts.join("; ")
    };
    let quality = if weakest.is_some_and(|w| w.0 < floor) {
        LOW_GQ
    } else if with_gq.len() < found.len() {
        NO_GQ
    } else {
        "ok"
    };
    Ok([
        format!("{}/{} in the VCF", found.len(), variants.len()),
        weakest.map_or_else(na, |w| w.0.to_string()),
        weakest.map_or_else(na, |(gq, name, ad)| format!("{name} GQ {gq} AD {ad}")),
        filt,
        quality.to_owned(),
    ])
}

// --- pypgx's tables ------------------------------------------------------------

/// pypgx's gene and allele tables: what `has_phenotype` and `list_variants`
/// read.
pub struct Tables {
    /// Per gene: a target gene, and one with a phenotype rule.
    genes: Vec<(String, bool, bool)>,
    /// `(gene, star allele, GRCh38 core variants)`, in the table's order.
    alleles: Vec<(String, String, Option<String>)>,
}

/// The rows of a comma-separated table with a header, as `pd.read_csv`
/// reads them for the columns asked for.
fn csv_columns(path: &Path, cols: &[&str]) -> Result<Vec<Vec<String>>, Error> {
    let shown = path.display().to_string();
    let lines = TextLines::open(&shown, Utf8::Strict)?;
    let mut rows = Reader::new(lines, ',', Quoting::Minimal);
    let header = match rows.next() {
        Some(h) => h.map_err(|e| Error(format!("{shown}: {e}")))?,
        None => return Err(Error(format!("{shown} is empty"))),
    };
    let at: Vec<usize> = cols
        .iter()
        .map(|c| {
            header
                .iter()
                .position(|h| h == c)
                .ok_or_else(|| Error(format!("{shown} has no {c} column")))
        })
        .collect::<Result<_, _>>()?;
    let mut out = Vec::new();
    for row in rows {
        let row = row.map_err(|e| Error(format!("{shown}: {e}")))?;
        if row.iter().all(String::is_empty) {
            continue;
        }
        out.push(
            at.iter()
                .map(|&i| row.get(i).cloned().unwrap_or_default())
                .collect(),
        );
    }
    Ok(out)
}

impl Tables {
    /// Reads `gene-table.csv` and `allele-table.csv` from `dir`.
    pub fn read(dir: &Path) -> Result<Tables, Error> {
        let genes = csv_columns(
            &dir.join("gene-table.csv"),
            &["Gene", "Target", "PhenotypeMethod"],
        )?
        .into_iter()
        .map(|r| {
            let [gene, target, method] = <[String; 3]>::try_from(r).expect("three columns");
            (
                gene,
                target.eq_ignore_ascii_case("true"),
                !pandas_na(&method),
            )
        })
        .collect();
        let alleles = csv_columns(
            &dir.join("allele-table.csv"),
            &["Gene", "StarAllele", "GRCh38Core"],
        )?
        .into_iter()
        .map(|r| {
            let [gene, allele, core] = <[String; 3]>::try_from(r).expect("three columns");
            (gene, allele, (!pandas_na(&core)).then_some(core))
        })
        .collect();
        Ok(Tables { genes, alleles })
    }

    fn target(&self, gene: &str) -> bool {
        self.genes.iter().any(|(g, t, _)| g == gene && *t)
    }

    /// `pypgx.has_phenotype(gene)`; `Err` names a gene that is not one of
    /// pypgx's target genes, where pypgx raises.
    pub fn has_phenotype(&self, gene: &str) -> Result<bool, String> {
        if !self.target(gene) {
            return Err(format!("{gene} is not one of pypgx's target genes"));
        }
        Ok(self.genes.iter().any(|(g, _, p)| g == gene && *p))
    }

    /// `pypgx.list_variants(gene, alleles=[allele], mode="core",
    /// assembly="GRCh38")`, or `None` where pypgx raises (not a target gene,
    /// an allele its table lacks).
    pub fn core_variants(&self, gene: &str, allele: &str) -> Option<Vec<String>> {
        if !self.target(gene) {
            return None;
        }
        let (_, _, core) = self
            .alleles
            .iter()
            .find(|(g, a, _)| g == gene && a == allele)?;
        let mut vs: Vec<String> = core
            .as_deref()
            .map(|c| c.split(',').map(str::to_owned).collect())
            .unwrap_or_default();
        vs.sort_by_key(|v| sort_key(v));
        vs.dedup();
        Some(vs)
    }
}

/// fuc's `sort_variants` order: chromosome (1 to 22, X, Y, M), position,
/// REF, ALT.
fn sort_key(v: &str) -> (usize, String, u64, String, String) {
    let p: Vec<&str> = v.splitn(4, '-').collect();
    let chrom = p.first().copied().unwrap_or_default();
    let bare = chrom.strip_prefix("chr").unwrap_or(chrom);
    let rank = match bare {
        "X" => 23,
        "Y" => 24,
        "M" | "MT" => 25,
        n => n
            .parse::<usize>()
            .ok()
            .filter(|n| (1..=22).contains(n))
            .unwrap_or(26),
    };
    let pos = p.get(1).and_then(|x| x.parse().ok()).unwrap_or(0);
    let s = |i: usize| p.get(i).copied().unwrap_or_default().to_owned();
    (rank, chrom.to_owned(), pos, s(2), s(3))
}

/// pypgx's packaged tables beside the `pypgx` on `PATH`:
/// `<prefix>/bin/pypgx` and `<prefix>/lib/pythonX.Y/site-packages/pypgx/api/data`,
/// for the Python its `#!` line names (an image may hold a versioned directory
/// link beside the version it points to), else the newest Python that has them.
fn find_data() -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    let exe = std::env::split_paths(&path)
        .map(|d| d.join("pypgx"))
        .find(|p| p.is_file())?;
    let lib = exe.parent()?.parent()?.join("lib");
    let data = |version: &str| lib.join(version).join("site-packages/pypgx/api/data");
    let has = |p: &Path| p.join("allele-table.csv").is_file();
    let mut first = String::new();
    if let Ok(f) = std::fs::File::open(&exe) {
        let _ = io::BufReader::new(f).take(256).read_line(&mut first);
    }
    let named = first
        .strip_prefix("#!")
        .and_then(|l| l.split_whitespace().next())
        .and_then(|i| i.rsplit('/').next())
        .map(data)
        .filter(|p| has(p));
    named.or_else(|| {
        let version = |name: &str| -> Option<(u32, u32)> {
            let (a, b) = name.strip_prefix("python")?.split_once('.')?;
            Some((a.parse().ok()?, b.parse().ok()?))
        };
        std::fs::read_dir(&lib)
            .ok()?
            .filter_map(Result::ok)
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().into_owned();
                Some((version(&name)?, data(&name)))
            })
            .filter(|(_, p)| has(p))
            .max_by_key(|(v, _)| *v)
            .map(|(_, p)| p)
    })
}

// --- results.zip ---------------------------------------------------------------

/// The first sample's cells of a pypgx results archive, by column name:
/// what `pypgx print-data` prints, a cell pandas reads as missing printed
/// empty.
fn read_results(path: &Path) -> Result<Vec<(String, String)>, String> {
    let mut zip = og_setup::zip::Archive::open(path).map_err(|e| e.to_string())?;
    let parent = zip
        .entries()
        .first()
        .map(|e| e.name.split('/').next().unwrap_or_default().to_owned())
        .ok_or("the archive is empty")?;
    let mut member = |name: &str| -> Result<String, String> {
        let full = format!("{parent}/{name}");
        let e = zip
            .find(&full)
            .cloned()
            .ok_or_else(|| format!("no {full} in the archive"))?;
        let mut body = Vec::new();
        zip.copy_to(&e, &mut body).map_err(|e| e.to_string())?;
        String::from_utf8(body).map_err(|e| format!("{full}: {e}"))
    };
    let meta = member("metadata.txt")?;
    let kind = meta
        .lines()
        .filter_map(|l| strip(l).split_once('='))
        .rev()
        .find(|(k, _)| *k == "SemanticType")
        .map(|(_, v)| v.to_owned())
        .unwrap_or_default();
    if !kind.contains("SampleTable") {
        return Err(format!("the archive holds {kind}, not a sample table"));
    }
    let data = member("data.tsv")?;
    let lines = data
        .split_inclusive('\n')
        .map(|l| Ok::<_, io::Error>(l.to_owned()));
    let mut rows = Reader::new(lines, '\t', Quoting::Minimal);
    let mut next = || -> Result<Vec<String>, String> {
        rows.next()
            .transpose()
            .map_err(|e| e.to_string())
            .map(Option::unwrap_or_default)
    };
    let (header, first) = (next()?, next()?);
    Ok(header
        .into_iter()
        .zip(first)
        .map(|(h, v)| (h, if pandas_na(&v) { String::new() } else { v }))
        .collect())
}

// --- the VCF ---------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum ObservationSearch {
    First,
    UniqueAllele,
    AllMatching,
}

/// The VCF pypgx read, looked up by variant through its tabix index.
pub struct Vcf {
    reader: og_io::tabix::Reader,
    contigs: HashSet<String>,
}

impl Vcf {
    /// Opens a bgzipped VCF with its `.tbi` or `.csi`, and reads the
    /// contigs its index and its header name (a header may have no
    /// `##contig` lines).
    pub fn open(path: &str) -> io::Result<Vcf> {
        let reader = og_io::tabix::Reader::open(path)?;
        let mut contigs: HashSet<String> = reader.index().names().iter().cloned().collect();
        let mut head = og_io::open(path)?;
        let mut line = String::new();
        loop {
            line.clear();
            if head.read_line(&mut line)? == 0 || !line.starts_with('#') {
                break;
            }
            if let Some(rest) = line.strip_prefix("##contig=<") {
                let id = rest
                    .trim_end()
                    .trim_end_matches('>')
                    .split(',')
                    .find_map(|kv| kv.strip_prefix("ID="));
                if let Some(id) = id {
                    contigs.insert(id.to_owned());
                }
            }
        }
        Ok(Vcf { reader, contigs })
    }

    /// The first record at pypgx's `22-42128945-C-T` with that REF and that
    /// ALT among its ALTs: its FILTER and the first sample's GQ and AD.
    /// CYP2D6 also requires a complete genotype naming the ALT and
    /// reports a failed sample FT as failed defining-variant evidence.
    pub fn lookup(&mut self, v: &str, require_called_alt: bool) -> io::Result<Option<Site>> {
        self.observations(v, require_called_alt, ObservationSearch::First)
            .map(|mut rows| rows.pop().map(|row| row.site))
    }

    /// A clinical marker lookup checks single-sample records. CYP2C19
    /// reads every record with the requested REF and ALT at a split site.
    fn observations(
        &mut self,
        v: &str,
        require_called_alt: bool,
        search: ObservationSearch,
    ) -> io::Result<Vec<Observation>> {
        let p: Vec<&str> = v.splitn(4, '-').collect();
        let [chrom, pos, r, a] = p.as_slice() else {
            return Ok(Vec::new());
        };
        let chrom = chrom.replacen("chr", "", 1);
        let with = format!("chr{chrom}");
        let c = if self.contigs.contains(&with) {
            with
        } else if self.contigs.contains(&chrom) {
            chrom
        } else {
            return Ok(Vec::new());
        };
        let Ok(pos) = pos.parse::<u64>() else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        let mut matched_allele = false;
        for line in self.reader.query(&c, pos.saturating_sub(1), pos) {
            let line = line?;
            let line = String::from_utf8_lossy(&line);
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 8 || f[1].parse::<u64>().ok() != Some(pos) {
                continue;
            }
            if f[3] != *r {
                continue;
            }
            let Some(alt) = f[4].split(',').position(|x| x == *a) else {
                continue;
            };
            if search == ObservationSearch::UniqueAllele
                && (std::mem::replace(&mut matched_allele, true) || f.len() != 10)
            {
                return Ok(Vec::new());
            }
            if search == ObservationSearch::AllMatching && f.len() != 10 {
                continue;
            }
            let filter = if f[6].is_empty() { "." } else { f[6] };
            let format_index = |key: &str| f.get(8)?.split(':').position(|k| k == key);
            let sample = |key: &str| f.get(9)?.split(':').nth(format_index(key)?);
            let sample_filter = sample("FT").filter(|f| !matches!(*f, "" | "." | "PASS"));
            let n_alts = f[4].split(',').count();
            if require_called_alt
                && !sample("GT").is_some_and(|gt| genotype_calls_alt(gt, alt + 1, n_alts))
            {
                continue;
            }
            let gq = sample("GQ")
                .and_then(|g| pycompat::num::parse_float(g).ok())
                .filter(|g| g.is_finite())
                .map(|g| g.trunc() as i64);
            let ad = match sample("AD") {
                None | Some("" | ".") => ".".to_owned(),
                Some(ad) => ad
                    .split(',')
                    .map(|x| match x.parse::<i64>() {
                        Ok(n) => n.to_string(),
                        Err(_) => x.to_owned(),
                    })
                    .collect::<Vec<_>>()
                    .join(","),
            };
            let observation = Observation {
                site: Site {
                    filter: match sample_filter.filter(|_| {
                        (require_called_alt || search == ObservationSearch::AllMatching)
                            && filter == "PASS"
                    }) {
                        Some(ft) => format!("sample FT {ft}"),
                        None => filter.to_owned(),
                    },
                    gq,
                    ad,
                },
                gt: sample("GT").unwrap_or("").to_owned(),
                phase_set: match (format_index("PS"), format_index("PSL")) {
                    // VCF defines phased GTs without PS as one implicit
                    // set. An explicitly missing PS or a per-allele PSL
                    // cannot establish either of the supported phase sets.
                    (None, None) => Some(PhaseSet::Implicit),
                    (Some(_), None) => sample("PS")
                        .and_then(|ps| ps.parse().ok())
                        .map(PhaseSet::Explicit),
                    _ => None,
                },
                alt: alt + 1,
                allele_count: n_alts + 1,
                sample_pass: sample_filter.is_none(),
            };
            found.push(observation);
            if search == ObservationSearch::First {
                break;
            }
        }
        Ok(found)
    }
}

// --- the summary ---------------------------------------------------------------

/// What `og pgx pypgx-summary` reads.
#[derive(Debug, Clone)]
pub struct Args {
    pub outbase: String,
    pub bam_genes: Vec<String>,
    pub vcf_genes: Vec<String>,
    pub vcf: String,
    pub out: String,
    pub not_callable: Vec<String>,
    pub gq_floor: i64,
    pub pypgx_data: Option<String>,
}

/// Writes the summary; the stdout text, with its WARNING lines on `err`.
pub fn summary(a: &Args, err: &mut dyn Write) -> Result<String, Error> {
    let genes: Vec<&String> = a.bam_genes.iter().chain(&a.vcf_genes).collect();
    let data = a.pypgx_data.as_ref().map(PathBuf::from).or_else(find_data);
    let tables = match data.as_deref().map(Tables::read) {
        Some(Ok(t)) => Some(t),
        Some(Err(e)) => {
            let _ = writeln!(
                err,
                "WARNING: could not read pypgx gene table ({e}); phenotypes left as pypgx wrote them and the defining variants are not looked up"
            );
            None
        }
        None => {
            let _ = writeln!(
                err,
                "WARNING: no pypgx tables beside the pypgx on PATH (give --pypgx-data); phenotypes left as pypgx wrote them and the defining variants are not looked up"
            );
            None
        }
    };
    // pypgx writes Indeterminate for a gene it has no phenotype rule for:
    // say that instead, so the label is not read as an undecided call.
    let mut no_rule: HashSet<&str> = HashSet::new();
    if let Some(t) = &tables {
        for g in &genes {
            match t.has_phenotype(g) {
                Ok(true) => {}
                Ok(false) => {
                    no_rule.insert(g.as_str());
                }
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "WARNING: could not read pypgx gene table ({e}); phenotypes left as pypgx wrote them"
                    );
                    no_rule.clear();
                    break;
                }
            }
        }
    }
    let mut vcf = if tables.is_some() || genes.iter().any(|g| g.as_str() == "CYP2C19") {
        match Vcf::open(&a.vcf) {
            Ok(v) => Some(v),
            Err(e) => {
                let _ = writeln!(
                    err,
                    "WARNING: cannot read {} ({e}); the defining variants are not looked up",
                    a.vcf
                );
                None
            }
        }
    } else {
        None
    };
    let mut rows: Vec<Vec<String>> = Vec::new();
    let na = || "N/A".to_owned();
    for gene in &genes {
        let gene = gene.as_str();
        let source = if a.bam_genes.iter().any(|g| g == gene) {
            "BAM"
        } else {
            "VCF"
        };
        let head = |d: &str, p: &str, c: &str, status: &str| {
            [gene, d, p, c, source, status].map(str::to_owned).to_vec()
        };
        if a.not_callable.iter().any(|g| g == gene) {
            let mut r = head("N/A", "N/A", "N/A", NOT_CALLABLE);
            r.extend(std::iter::repeat_with(na).take(5));
            r.push(String::new());
            rows.push(r);
            continue;
        }
        let results = Path::new(&a.outbase).join(gene).join("results.zip");
        let failed = !results.is_file();
        if failed && gene != "CYP2C19" {
            let mut r = head("FAILED", "N/A", "N/A", "failed");
            r.extend(std::iter::repeat_with(na).take(5));
            r.push(String::new());
            rows.push(r);
            continue;
        }
        let mut diplotype = if failed { "FAILED".to_owned() } else { na() };
        let (mut phenotype, mut cnv) = (na(), na());
        if !failed {
            match read_results(&results) {
                Err(e) => {
                    let _ = writeln!(err, "WARNING: cannot read {gene}'s results.zip: {e}");
                }
                Ok(cells) => {
                    let col = |k: &str| cells.iter().find(|(h, _)| h == k).map(|(_, v)| v.clone());
                    diplotype = col("Genotype").filter(|v| !v.is_empty()).unwrap_or_else(na);
                    phenotype = col("Phenotype")
                        .filter(|v| !v.is_empty())
                        .unwrap_or_else(na);
                    if no_rule.contains(gene) {
                        phenotype = "no pypgx phenotype rule".to_owned();
                    }
                    // Copy number is called from read depth: meaningful only for
                    // the BAM-based genes, pypgx's own value, never a guess.
                    if source == "BAM" {
                        cnv = col("CNV").unwrap_or_else(|| {
                            let _ = writeln!(err, "WARNING: {gene} results have no CNV column");
                            na()
                        });
                    }
                }
            }
        }
        let mut evidence = match (&tables, &mut vcf, failed) {
            (_, _, true) => std::iter::repeat_with(na).take(5).collect(),
            (Some(t), Some(v), false) => defining_evidence(
                &diplotype,
                |allele| t.core_variants(gene, allele),
                |variant| {
                    v.lookup(variant, gene == "CYP2D6")
                        .map_err(|e| Error::io(&e, &a.vcf))
                },
                a.gq_floor,
            )?
            .to_vec(),
            _ => {
                let mut e = vec!["not looked up".to_owned()];
                e.extend(std::iter::repeat_with(na).take(4));
                e
            }
        };
        if matches!(gene, "TPMT" | "NUDT15")
            && let Some(p) = thiopurine_phenotype(gene, &diplotype, |allele| {
                let (Some(t), Some(v)) = (&tables, &mut vcf) else {
                    return Ok(None);
                };
                let Some(defining) = t.core_variants(gene, allele) else {
                    return Ok(None);
                };
                let [variant] = defining.as_slice() else {
                    return Ok(None);
                };
                v.observations(variant, true, ObservationSearch::UniqueAllele)
                    .map(|mut rows| rows.pop().and_then(|row| row.support(a.gq_floor)))
                    .map_err(|e| Error::io(&e, &a.vcf))
            })?
        {
            phenotype = p.to_owned();
        }
        let mut core_dosage = String::new();
        if gene == "CYP2C19"
            && let Some(v) = &mut vcf
        {
            let rows = match v.observations(
                CYP2C19_STAR2_CORE,
                false,
                ObservationSearch::AllMatching,
            ) {
                Ok(rows) => rows,
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "WARNING: could not query CYP2C19 rs4244285 in {} ({e}); no verified core dosage",
                        a.vcf
                    );
                    Vec::new()
                }
            };
            let marker = cyp2c19_marker(&rows, a.gq_floor);
            if let Some((_, Some(copies))) = marker {
                core_dosage = copies.to_string();
            }
            if let Some((row, dosage)) = marker
                && dosage.is_none_or(|copies| {
                    !tables.as_ref().is_some_and(|t| {
                        cyp2c19_core_explained(&diplotype, copies, |allele| {
                            t.core_variants(gene, allele)
                        })
                    })
                })
            {
                let (observation, mut reason) = if dosage == Some(0) {
                    (
                        "rs4244285-A absent (0 copies)".to_owned(),
                        format!(
                            "Verified rs4244285-A dosage of 0 does not support the caller diplotype {diplotype}"
                        ),
                    )
                } else if let Some(copies) = dosage {
                    (
                        format!(
                            "rs4244285-A observed ({copies} {})",
                            if copies == 1 { "copy" } else { "copies" }
                        ),
                        if tables.is_none() {
                            format!(
                                "PyPGx allele definitions are unavailable to check the caller diplotype {diplotype} against rs4244285-A"
                            )
                        } else {
                            format!(
                                "rs4244285-A is not accounted for by the caller diplotype {diplotype}"
                            )
                        },
                    )
                } else {
                    (
                        "rs4244285-A needs verification".to_owned(),
                        format!(
                            "Incomplete, conflicting or low-quality rs4244285 genotype for the caller diplotype {diplotype}"
                        ),
                    )
                };
                if failed {
                    reason =
                        "PyPGx produced no results archive to check against rs4244285-A".to_owned();
                }
                if !matches!(row.site.filter.as_str(), "PASS" | ".") {
                    reason.push_str(&format!(" ({})", row.site.filter));
                }
                if evidence[4] == LOW_GQ {
                    let _ = write!(evidence[3], "; CYP2C19 review: {reason}");
                } else {
                    evidence[0] = observation;
                    evidence[1] = row.site.gq.map(|gq| gq.to_string()).unwrap_or_else(na);
                    evidence[2] = format!("chr10:94781859 G>A GT {} AD {}", row.gt, row.site.ad);
                    evidence[3] = reason;
                    // The reports still list a weak marker when the core
                    // site is itself the low-confidence observation.
                    evidence[4] = if row.site.gq.is_some_and(|gq| gq < a.gq_floor) {
                        LOW_GQ
                    } else {
                        "diplotype needs review"
                    }
                    .to_owned();
                }
                if !failed {
                    diplotype = "Indeterminate".to_owned();
                }
                phenotype = CYP2C19_REVIEW.to_owned();
            }
        }
        let status = if failed {
            "failed"
        } else if is_call(&diplotype) {
            if gene == "CYP2D6" {
                phenotype = cyp2d6_evidence(&diplotype, &mut evidence).to_owned();
            }
            "called"
        } else {
            "no call"
        };
        let mut r = head(&diplotype, &phenotype, &cnv, status);
        r.extend(evidence);
        r.push(core_dosage);
        rows.push(r);
    }
    let mut w = pycompat::csv::Writer::new(Vec::new(), '\t');
    let _ = w.write_row(SUMMARY_HEADER);
    for r in &rows {
        let _ = w.write_row(r);
    }
    let fail = |e: io::Error| Error::io(&e, &a.out);
    let mut f = og_io::AtomicFile::create(&a.out).map_err(fail)?;
    f.write_all(&w.into_inner()).map_err(fail)?;
    f.commit().map_err(fail)?;
    let called = rows.iter().filter(|r| r[5] == "called").count();
    let mut log = format!("Genes called: {called}/{}\n", rows.len());
    let low: Vec<String> = rows
        .iter()
        .filter(|r| r[10] == LOW_GQ)
        .map(|r| format!("{} {} ({})", r[0], r[1], r[8]))
        .collect();
    if !low.is_empty() {
        let _ = writeln!(
            log,
            "WARNING: star alleles resting on a variant below GQ {}, check the reads: {}",
            a.gq_floor,
            low.join("; ")
        );
    }
    Ok(log)
}

const USAGE: &str =
    "usage: og pgx pypgx-summary --outbase OUTBASE --bam-genes BAM_GENES --vcf-genes VCF_GENES
                            --vcf VCF --out OUT [--not-callable NOT_CALLABLE] [--gq-floor GQ_FLOOR]
                            [--pypgx-data DIR]
";

/// `og pgx pypgx-summary ARGS`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let req = ["--outbase", "--bam-genes", "--vcf-genes", "--vcf", "--out"];
    let o = match pgx_rules::parse(
        args,
        USAGE,
        "og pgx pypgx-summary",
        &[
            "--outbase",
            "--bam-genes",
            "--vcf-genes",
            "--vcf",
            "--out",
            "--not-callable",
            "--gq-floor",
            "--pypgx-data",
        ],
        &[],
        &req,
        err,
    ) {
        Ok(o) => o,
        Err(code) => return code,
    };
    let gq_floor = match o.get("--gq-floor") {
        None => DEFAULT_GQ_FLOOR,
        Some(v) => match pycompat::num::parse_int(v)
            .ok()
            .and_then(|n| i64::try_from(n).ok())
        {
            Some(n) => n,
            None => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og pgx pypgx-summary: error: argument --gq-floor: invalid int value: {}",
                    og_filters::py_repr(v)
                );
                return 2;
            }
        },
    };
    let words = |n: &str| -> Vec<String> {
        pycompat::text::split(o.get(n).unwrap_or_default(), None, None)
            .into_iter()
            .map(str::to_owned)
            .collect()
    };
    let a = Args {
        outbase: o.get("--outbase").unwrap_or_default().to_owned(),
        bam_genes: words("--bam-genes"),
        vcf_genes: words("--vcf-genes"),
        vcf: o.get("--vcf").unwrap_or_default().to_owned(),
        out: o.get("--out").unwrap_or_default().to_owned(),
        not_callable: o.all("--not-callable"),
        gq_floor,
        pypgx_data: o.get("--pypgx-data").map(str::to_owned),
    };
    let r = summary(&a, err);
    pgx_rules::finish(r, out, err)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cpic_cyp2d6_phenotype_includes_updated_activity_values() {
        for (diplotype, expected) in [
            ("*2x2/*41", "Normal Metabolizer"),
            ("*9/*2x2", "Normal Metabolizer"),
            ("*17/*41x2", "Intermediate Metabolizer"),
            ("*4/*36+*10", "Intermediate Metabolizer"),
            ("*1x4/*4", "Ultrarapid Metabolizer"),
            ("*4/*5", "Poor Metabolizer"),
        ] {
            assert_eq!(cyp2d6_phenotype(diplotype), Some(expected), "{diplotype}");
        }
        assert_eq!(
            cyp2d6_phenotype("*2x2/*2x2"),
            Some("Ultrarapid Metabolizer")
        );
        assert_eq!(cyp2d6_phenotype("*1/*10x3"), None);
        assert_eq!(cyp2d6_phenotype("*1xN/*4"), None);
        assert_eq!(cyp2d6_phenotype("*2/*22"), None);
    }

    #[test]
    fn cyp2d6_evidence_requires_positive_support_for_the_alleles() {
        for (dip, filter, quality, expected) in [
            ("*2x2/*41", "PASS", "ok", "Normal Metabolizer"),
            (
                "*1/*1",
                "none",
                "N/A",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
            (
                "*1/*4",
                "PASS",
                "ok",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
            (
                "*2/*4",
                "missing",
                "ok",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
        ] {
            let mut evidence = ["", "", "", filter, quality].map(str::to_owned);
            assert_eq!(cyp2d6_evidence(dip, &mut evidence), expected, "{dip}");
            assert_eq!(evidence[4] == CYP2D6_GT_OK, dip == "*2x2/*41", "{dip}");
        }
    }

    fn alt_observation(gt: &str, phase_set: Option<PhaseSet>, gq: Option<i64>) -> Observation {
        Observation {
            site: Site {
                filter: "PASS".to_owned(),
                gq,
                ad: "13,14".to_owned(),
            },
            gt: gt.to_owned(),
            alt: 1,
            allele_count: 2,
            phase_set,
            sample_pass: true,
        }
    }

    #[test]
    fn thiopurine_phenotypes_require_complete_diplotype_evidence() {
        let phased = |gt, ps| alt_observation(gt, ps, Some(40)).support(20);
        let unresolved = Some("Indeterminate (thiopurine diplotype evidence)");
        let tpmt = |gt, gq| {
            thiopurine_phenotype("TPMT", "*8/*8", |_| {
                Ok(alt_observation(gt, None, gq).support(20))
            })
            .unwrap()
        };
        assert_eq!(tpmt("1/1", Some(40)), Some("Intermediate Metabolizer"));
        assert_eq!(tpmt("0/1", Some(40)), unresolved);
        assert_eq!(tpmt("./1", Some(40)), unresolved);
        assert_eq!(tpmt("1/1", None), unresolved);
        assert_eq!(tpmt("1/1", Some(19)), unresolved);
        let nudt15 = |other| {
            thiopurine_phenotype("NUDT15", "*5/*3", |a| {
                Ok(if a == "*3" {
                    phased("0|1", Some(PhaseSet::Explicit(100)))
                } else {
                    other
                })
            })
            .unwrap()
        };
        assert_eq!(
            nudt15(phased("1|0", Some(PhaseSet::Explicit(100)))),
            Some("Poor Metabolizer")
        );
        assert_eq!(
            nudt15(phased("0|1", Some(PhaseSet::Explicit(100)))),
            unresolved
        );
        assert_eq!(
            nudt15(phased("1|0", Some(PhaseSet::Explicit(200)))),
            unresolved
        );
        assert_eq!(
            nudt15(phased("1/0", Some(PhaseSet::Explicit(100)))),
            unresolved
        );
        assert_eq!(nudt15(phased("1|0", None)), unresolved);
        assert_eq!(
            thiopurine_phenotype("NUDT15", "*3/*5x2", |_| unreachable!()).unwrap(),
            None
        );
        assert_eq!(
            thiopurine_phenotype("TPMT", "*1/*8", |_| unreachable!()).unwrap(),
            None
        );
    }

    #[test]
    fn nudt15_phase_accepts_another_alt_on_the_other_copy() {
        let multi = |gt: &str, ps| {
            let mut o = alt_observation(gt, ps, Some(40));
            o.allele_count = 3;
            o.support(20)
        };
        let same = Some(PhaseSet::Explicit(100));
        assert_eq!(
            multi("2|1", same),
            Some(AltSupport::Phased {
                phase_set: PhaseSet::Explicit(100),
                first: false
            })
        );
        assert_eq!(
            multi("1|2", same),
            Some(AltSupport::Phased {
                phase_set: PhaseSet::Explicit(100),
                first: true
            })
        );
        assert_eq!(multi("1/2", same), Some(AltSupport::Heterozygous));
        assert_eq!(multi("2|2", same), None);
        assert_eq!(multi("2|0", same), None);
        let nudt15 = |star3: &str| {
            thiopurine_phenotype("NUDT15", "*3/*5", |a| {
                Ok(if a == "*3" {
                    multi(star3, same)
                } else {
                    alt_observation("1|0", same, Some(40)).support(20)
                })
            })
            .unwrap()
        };
        assert_eq!(nudt15("2|1"), Some("Poor Metabolizer"));
        assert_eq!(
            nudt15("1|2"),
            Some("Indeterminate (thiopurine diplotype evidence)")
        );
    }

    #[test]
    fn cyp2c19_core_dosage_is_only_what_passing_records_agree_on() {
        let obs = |gt: &str, gq| alt_observation(gt, None, gq);
        let failed = |gt: &str| {
            let mut o = obs(gt, Some(45));
            o.sample_pass = false;
            o
        };
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45))], 20),
            Some(1)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("1/1", Some(45))], 20),
            Some(2)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45))], 20),
            Some(0)
        );
        assert_eq!(cyp2c19_verified_dosage(&[], 20), None);
        assert_eq!(cyp2c19_verified_dosage(&[obs("0/1", Some(12))], 20), None);
        assert_eq!(cyp2c19_verified_dosage(&[obs("1/.", Some(45))], 20), None);
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45)), obs("1/1", Some(45))], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), failed("0/1")], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), obs("./1", Some(12))], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), obs("0/.", Some(45))], 20),
            Some(0)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45)), failed("1/1")], 20),
            Some(1)
        );
        for rows in [
            vec![obs("0/1", Some(45))],
            vec![obs("1/1", Some(45))],
            vec![obs("0/1", Some(12))],
            vec![obs("0/1", Some(45)), obs("1/1", Some(45))],
            vec![obs("0/1", Some(45)), failed("1/1")],
        ] {
            let (_, held) = cyp2c19_marker(&rows, 20).unwrap();
            assert_eq!(held, cyp2c19_verified_dosage(&rows, 20));
        }
    }

    #[test]
    fn cyp2c19_keeps_the_core_alt_unresolved_when_no_allele_accounts_for_it() {
        let variants = |allele: &str| {
            Some(if allele == "*2" {
                vec![CYP2C19_STAR2_CORE.to_owned()]
            } else {
                vec![]
            })
        };
        assert!(!cyp2c19_core_explained("*38/*38", 1, variants));
        assert!(!cyp2c19_core_explained("No call", 1, variants));
        assert!(!cyp2c19_core_explained("*2/*38", 2, variants));
        assert!(cyp2c19_core_explained("*38/*2", 1, variants));
        assert_eq!(alt_observation("0/0", None, Some(45)).support(20), None);
        let low = alt_observation("0/1", None, Some(5));
        assert!(low.mentions_alt());
        assert_eq!(low.support(20), None);
        let partial = alt_observation("1/.", None, Some(45));
        assert!(partial.mentions_alt());
        assert_eq!(partial.support(20), None);
        assert_eq!(
            alt_observation("0/1", None, Some(45)).support(20),
            Some(AltSupport::Heterozygous)
        );
    }

    #[test]
    fn defining_alt_must_be_found_in_complete_gt() {
        for genotype in ["0/0", "0/2", "./.", "1|.", "0|3"] {
            assert!(!genotype_calls_alt(genotype, 1, 2), "{genotype}");
        }
        for genotype in ["0/1", "1|0", "2|1"] {
            assert!(genotype_calls_alt(genotype, 1, 2), "{genotype}");
        }
    }

    #[test]
    fn star_alleles_of_a_diplotype() {
        assert_eq!(star_alleles("*2x2/*4"), ["*2", "*4"]);
        assert_eq!(star_alleles("*36+*10/*10"), ["*36", "*10"]);
        assert_eq!(star_alleles("*1xN/*4"), ["*1", "*4"]);
        assert!(star_alleles("Indeterminate").is_empty());
        assert!(star_alleles("*1").is_empty());
    }

    fn defs(a: &str) -> Option<Vec<String>> {
        let v = |xs: &[&str]| Some(xs.iter().map(|x| (*x).to_owned()).collect());
        match a {
            "*1" => v(&[]),
            "*2" => v(&["10-94775367-A-G", "10-94781859-G-A"]),
            "*17" => v(&["10-94761900-C-T"]),
            _ => None,
        }
    }

    fn vcf(
        gq: Option<i64>,
        filt: &str,
        drop: &str,
    ) -> impl FnMut(&str) -> Result<Option<Site>, Error> {
        let filt = filt.to_owned();
        let drop = drop.to_owned();
        move |v: &str| {
            let site = |f: &str, gq, ad: &str| Site {
                filter: f.to_owned(),
                gq,
                ad: ad.to_owned(),
            };
            Ok(match v {
                _ if v == drop => None,
                "10-94775367-A-G" => Some(site("PASS", Some(48), "20,19")),
                "10-94781859-G-A" => Some(site(&filt, gq, "26,3")),
                "10-94761900-C-T" => Some(site("PASS", Some(60), "0,31")),
                _ => None,
            })
        }
    }

    fn ev(d: &str, gq: Option<i64>, filt: &str, drop: &str) -> [String; 5] {
        defining_evidence(d, defs, vcf(gq, filt, drop), DEFAULT_GQ_FLOOR).unwrap()
    }

    #[test]
    fn a_low_gq_defining_variant_flags_the_call() {
        let e = ev("*2/*17", Some(12), "PASS", "");
        assert_eq!(e[4], LOW_GQ);
        assert_eq!(e[1..3], ["12", "chr10:94781859 G>A GQ 12 AD 26,3"]);
        assert_eq!((e[0].as_str(), e[3].as_str()), ("3/3 in the VCF", "PASS"));
        assert_eq!(ev("*2/*17", Some(50), "PASS", "")[4], "ok");
        assert_eq!(ev("*2/*17", Some(19), "PASS", "")[4], LOW_GQ);
        assert_eq!(ev("*2/*17", Some(20), "PASS", "")[4], "ok");
        assert_eq!(ev("*2/*17", None, "PASS", "")[4], NO_GQ);
    }

    #[test]
    fn missing_unfiltered_and_unknown_variants_are_named() {
        assert_eq!(
            ev("*2/*17", Some(50), "PASS", "10-94775367-A-G")[3],
            "not in the VCF: chr10:94775367 A>G"
        );
        assert_eq!(
            ev("*2/*17", Some(50), "RefCall", "")[3],
            "not PASS: chr10:94781859 G>A RefCall"
        );
        assert_eq!(
            ev("*2/*17", Some(50), ".", "")[3],
            "not PASS: chr10:94781859 G>A no filter"
        );
        assert_eq!(
            ev("*1/*1", Some(50), "PASS", ""),
            ["none", "N/A", "N/A", "none", "N/A"]
        );
        assert_eq!(
            ev("*2/*99", Some(50), "PASS", "")[3],
            "not in pypgx's table: *99"
        );
        assert_eq!(
            ev("*98/*99", Some(50), "PASS", ""),
            [
                "unknown",
                "N/A",
                "N/A",
                "not in pypgx's table: *98, *99",
                "N/A"
            ]
        );
        assert_eq!(
            ev("Indeterminate", Some(50), "PASS", ""),
            ["N/A", "N/A", "N/A", "N/A", "N/A"]
        );
    }

    #[test]
    fn core_variants_sorted_and_unknowns_refused() {
        let t = Tables {
            genes: vec![
                ("CYP2C19".into(), true, true),
                ("GSTM1".into(), true, false),
                ("CYP2D7".into(), false, false),
            ],
            alleles: vec![
                (
                    "CYP2C19".into(),
                    "*2".into(),
                    Some("10-94781859-G-A,10-94775367-A-G".into()),
                ),
                ("CYP2C19".into(), "*1".into(), None),
            ],
        };
        assert_eq!(
            t.core_variants("CYP2C19", "*2").unwrap(),
            ["10-94775367-A-G", "10-94781859-G-A"]
        );
        assert_eq!(
            t.core_variants("CYP2C19", "*1").unwrap(),
            Vec::<String>::new()
        );
        assert_eq!(t.core_variants("CYP2C19", "*99"), None);
        assert_eq!(t.core_variants("CYP2D7", "*1"), None);
        assert_eq!(t.has_phenotype("GSTM1"), Ok(false));
        assert!(t.has_phenotype("CYP2D7").is_err());
    }

    fn clinical_evidence_vcf() -> Vcf {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/fixtures/pgx/summary/clinical-evidence.vcf.gz"
        );
        Vcf::open(path).unwrap()
    }

    #[test]
    fn sample_filter_withholds_cyp2d6_verification_without_changing_generic_lookup() {
        let mut vcf = clinical_evidence_vcf();
        let failed = "22-42128945-C-T";
        let passing = "22-42128946-C-T";
        assert_eq!(vcf.lookup(failed, false).unwrap().unwrap().filter, "PASS");
        let evidence = |vcf: &mut Vcf, marker: &str| {
            defining_evidence(
                "*2x2/*41",
                |allele| {
                    Some(vec![if allele == "*2" {
                        marker.to_owned()
                    } else {
                        "22-42128947-C-T".to_owned()
                    }])
                },
                |variant| Ok(vcf.lookup(variant, true).unwrap()),
                20,
            )
            .unwrap()
        };
        let mut evidence_failed = evidence(&mut vcf, failed);
        assert!(evidence_failed[3].contains("sample FT LowGQ"));
        cyp2d6_evidence("*2x2/*41", &mut evidence_failed);
        assert_ne!(evidence_failed[4], CYP2D6_GT_OK);
        let mut evidence_passing = evidence(&mut vcf, passing);
        cyp2d6_evidence("*2x2/*41", &mut evidence_passing);
        assert_eq!(evidence_passing[4], CYP2D6_GT_OK);
    }

    #[test]
    fn cyp2c19_keeps_matching_split_records_and_detects_conflicting_dosage() {
        let mut vcf = clinical_evidence_vcf();
        for (marker, matches, copies) in [
            (CYP2C19_STAR2_CORE, 1, Some(1)),
            ("10-94781860-G-A", 2, Some(1)),
            ("10-94781861-G-A", 2, None),
        ] {
            let rows = vcf
                .observations(marker, false, ObservationSearch::AllMatching)
                .unwrap();
            assert_eq!(rows.len(), matches, "{marker}");
            let (observed, dosage) = cyp2c19_marker(&rows, 20).unwrap();
            assert!(observed.mentions_alt(), "{marker}");
            assert_eq!(dosage, copies, "{marker}");
        }
    }

    #[test]
    fn unique_marker_lookup_ignores_unrelated_alts_at_the_same_position() {
        let mut vcf = clinical_evidence_vcf();
        let rows = vcf
            .observations("10-94781859-G-A", true, ObservationSearch::UniqueAllele)
            .unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].gt, "0/1");
        let duplicates = vcf
            .observations("10-94781861-G-A", true, ObservationSearch::UniqueAllele)
            .unwrap();
        assert!(
            duplicates.is_empty(),
            "conflicting readings of the same ALT"
        );
    }

    #[test]
    fn thiopurine_phase_set_uses_vcf_implicit_phase_and_rejects_missing_ps() {
        let mut vcf = clinical_evidence_vcf();
        for (second, expected) in [
            ("13-48045719-C-T", "Poor Metabolizer"),
            (
                "13-48045720-C-T",
                "Indeterminate (thiopurine diplotype evidence)",
            ),
            (
                "13-48045721-C-T",
                "Indeterminate (thiopurine diplotype evidence)",
            ),
        ] {
            let phenotype = thiopurine_phenotype("NUDT15", "*3/*5", |allele| {
                let marker = if allele == "*3" {
                    "13-48037766-A-G"
                } else {
                    second
                };
                Ok(vcf
                    .observations(marker, true, ObservationSearch::UniqueAllele)
                    .unwrap()
                    .pop()
                    .and_then(|row| row.support(20)))
            })
            .unwrap();
            assert_eq!(phenotype, Some(expected), "{second}");
        }
    }

    #[test]
    fn a_vcf_without_contig_lines_is_still_looked_up() {
        let path = format!(
            "{}/../../../tests/fixtures/pgx/summary/no-contig.vcf.gz",
            env!("CARGO_MANIFEST_DIR")
        );
        let mut v = Vcf::open(&path).unwrap();
        let site = v.lookup("10-94781859-G-A", false).unwrap().unwrap();
        assert_eq!(site.gq, Some(12));
        assert_eq!(site.filter, "PASS");
    }
}
