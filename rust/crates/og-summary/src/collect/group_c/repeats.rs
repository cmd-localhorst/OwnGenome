//! Step 09 (ExpansionHunter) and 9b (Stranger, the RFC1 and other motif
//! counts): every locus with its counts, how well each allele was sized,
//! Stranger's grade, the intermediate zone, the reduced-penetrance range,
//! and what the counts of CFTR's TG and poly-T tracts and UGT1A1's TA
//! repeat mean.

use super::super::model::State;
use super::util::{
    Obj, asset_rows, bin_rows, cells, count, get_default, s, strs, table, vcf_lines,
};
use super::{Ctx, Out};
use indexmap::IndexMap;
use pycompat::json::Value;

/// The five loci the report names first.
pub const EH_LOCI: [&str; 5] = ["HTT", "FMR1", "C9ORF72", "ATXN1", "DMPK"];
/// Fewer spanning reads than this: a low-confidence size.
const MIN_SPANNING: i128 = 2;
const MOTIF_KEYS: [&str; 7] = [
    "verdict",
    "note",
    "dominant_motif",
    "dominant_class",
    "dominant_share",
    "motif_shares",
    "repeat_reads",
];
/// The repeats STRchive leaves out, read when step 09 sized them.
const EXTRA_SETUP: &str = "STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>";
const LRP12_REVIEW_MIN: i128 = 50;
const LRP12_CITATION: &str = "Hobara et al., PMID 39013564, and Naruse et al., PMID 42788121";
const PRNP_CITATION: &str = "https://www.vallabhminikel.org/publications/goldman-vallabh-2022-genetic-counseling-for-prion-disease.pdf";
const ZFHX3_CITATION: &str = "https://pubmed.ncbi.nlm.nih.gov/38035881/";
const TAF1_CITATION: &str = "https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/";
const TAF1_REFERENCE_NOTE: &str = "This reference repeat is outside the disease-associated TAF1 SVA insertion. Step 50 screens the insertion site if it was assessed. A nearby SVA call needs targeted clinical confirmation of the insertion.";
const CFTR_R117H: &str = "rs78655421";
const CFTR_SOURCE: &str = "Deignan et al. 2020, PMID 32404922";
const UGT1A1_SOURCE: &str = "Gammal et al. 2016, PMID 26417955";
const HTTLPR_READING: &str = "not tested by any step. CPIC's 2023 SSRI guideline (Bousman et al. 2023, PMID 37032427) found that the data on SLC6A4 do not support its use in antidepressant prescribing, so a result would carry no recommendation.";

/// How well ExpansionHunter sized an allele, worst first; a locus takes
/// the worst of its alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Sizing {
    NoCall,
    FlankingOnly,
    InRepeat,
    LowConfidence,
    Sized,
    Unknown,
}

impl Sizing {
    pub fn word(self) -> &'static str {
        match self {
            Sizing::NoCall => "no_call",
            Sizing::FlankingOnly => "flanking_only",
            Sizing::InRepeat => "in_repeat",
            Sizing::LowConfidence => "low_confidence",
            Sizing::Sized => "sized",
            Sizing::Unknown => "unknown",
        }
    }

    fn of(w: &str) -> Option<Sizing> {
        [
            Sizing::NoCall,
            Sizing::FlankingOnly,
            Sizing::InRepeat,
            Sizing::LowConfidence,
            Sizing::Sized,
            Sizing::Unknown,
        ]
        .into_iter()
        .find(|z| z.word() == w)
    }

    /// Sized well enough to read a count.
    fn read(self) -> bool {
        matches!(self, Sizing::Sized | Sizing::Unknown)
    }
}

fn str_int(x: &str) -> Option<i128> {
    crate::int(x).ok()
}

/// The reads behind one allele: ExpansionHunter's ADSP, ADFL and ADIR.
struct Reads<'a> {
    spanning: &'a str,
    flanking: &'a str,
    in_repeat: &'a str,
}

impl Reads<'_> {
    /// No spanning and no flanking read, and at least one in-repeat read:
    /// the estimate rests on reads made only of repeat, so the allele is
    /// longer than a read, whatever SO says.
    fn in_repeat_only(&self) -> bool {
        let zero = |x: &str| str_int(x) == Some(0);
        zero(self.spanning) && zero(self.flanking) && str_int(self.in_repeat).is_some_and(|n| n > 0)
    }
}

/// One allele's sizing from ExpansionHunter's SO, read counts and REPCI.
fn allele_sizing(
    so: &str,
    reads: &Reads<'_>,
    ci: &str,
    cn: &str,
    path_min: Option<i128>,
) -> Sizing {
    let Some(n) = str_int(cn) else {
        return Sizing::NoCall;
    };
    if reads.in_repeat_only() {
        return Sizing::InRepeat;
    }
    match so {
        "" | "." => return Sizing::Unknown,
        "FLANKING" => return Sizing::FlankingOnly,
        "INREPEAT" => return Sizing::InRepeat,
        _ => {}
    }
    let hi = if ci.is_empty() {
        None
    } else {
        str_int(ci.rsplit('-').next().unwrap_or(ci))
    };
    let few = str_int(reads.spanning).is_some_and(|a| a < MIN_SPANNING);
    let reaches = matches!((path_min, hi), (Some(m), Some(h)) if n < m && m <= h);
    if few || reaches {
        Sizing::LowConfidence
    } else {
        Sizing::Sized
    }
}

/// A per-allele FORMAT value as `n` parts; one value serves every allele.
fn split_n(x: &str, n: usize) -> Vec<String> {
    let parts: Vec<&str> = if x.is_empty() {
        Vec::new()
    } else {
        x.split('/').collect()
    };
    if parts.len() == n {
        parts.into_iter().map(str::to_owned).collect()
    } else if parts.len() == 1 {
        vec![parts[0].to_owned(); n]
    } else {
        vec![String::new(); n]
    }
}

/// `bin/str_intermediate_ranges.tsv` by locus.
fn ranges(c: &Ctx<'_>) -> Result<IndexMap<String, IndexMap<String, String>>, String> {
    let mut out = IndexMap::new();
    for r in bin_rows(&c.table("str_intermediate_ranges.tsv"))? {
        let k = r
            .get("locus")
            .cloned()
            .ok_or_else(|| super::util::key_error("locus"))?;
        out.insert(k, r);
    }
    Ok(out)
}

/// A range of reduced penetrance of `assets/str_penetrance_ranges.tsv`.
struct Penetrance {
    locus: String,
    min: i128,
    max: i128,
    label: String,
    citation: String,
}

/// `assets/str_penetrance_ranges.tsv`. An assets folder without it (a
/// staged copy of some tables) labels nothing; a table that is there but
/// cannot be read, has no row, or has a range whose min is above its max
/// makes the section unreadable.
fn penetrance(c: &Ctx<'_>) -> Result<Vec<Penetrance>, String> {
    const NAME: &str = "str_penetrance_ranges.tsv";
    let rows = match asset_rows(c.assets, NAME) {
        Ok(r) => r,
        Err(e) if e.starts_with(&format!("{NAME} is not in ")) => return Ok(Vec::new()),
        Err(e) => return Err(e),
    };
    let cell = |r: &pycompat::csv::DictRow, k: &str| -> Result<String, String> {
        r.get(k)
            .flatten()
            .map(str::to_owned)
            .ok_or_else(|| super::util::key_error(k))
    };
    let num = |r: &pycompat::csv::DictRow, k: &str| -> Result<i128, String> {
        crate::int(&cell(r, k)?).map_err(|e| super::super::sections::py_error("ValueError", &e))
    };
    // A table with no row (a header alone, whatever its columns) labels
    // nothing, so it is as broken as one with a bad row.
    if rows.is_empty() {
        return Err(super::super::sections::py_error(
            "ValueError",
            &format!("{NAME} has no range"),
        ));
    }
    rows.iter()
        .map(|r| {
            let p = Penetrance {
                locus: cell(r, "locus")?,
                min: num(r, "min")?,
                max: num(r, "max")?,
                label: cell(r, "label")?,
                citation: cell(r, "citation")?,
            };
            if p.min > p.max {
                return Err(super::super::sections::py_error(
                    "ValueError",
                    &format!("{NAME}: {} has min {} above max {}", p.locus, p.min, p.max),
                ));
            }
            Ok(p)
        })
        .collect()
}

fn mtime(p: &str) -> Result<f64, String> {
    pycompat::mtime::mtime(p).map_err(|e| super::util::os_note(&crate::os_error(&e, p)))
}

/// The motif table `name` unless it is older than Stranger's file.
fn motif_table(c: &Ctx<'_>, name: &str, after: &str) -> Result<Option<super::util::Table>, String> {
    let Some(p) = c.find1(format!("expansion_hunter/{}_{name}", c.s())) else {
        return Ok(None);
    };
    if mtime(&p.path)? < mtime(after)? {
        return Ok(None);
    }
    table(&p.path, false).map(Some)
}

fn motif_row(r: &pycompat::csv::DictRow) -> Value {
    MOTIF_KEYS
        .iter()
        .fold(Obj::new(), |o, k| o.set(k, get_default(r, k, ".")))
        .val()
}

/// `{locus: reason}` of the loci the catalog step 09 ran on gives no
/// thresholds (its NoThresholds field), from the copy beside its VCF.
fn not_graded(c: &Ctx<'_>) -> IndexMap<String, String> {
    let mut out = IndexMap::new();
    let Some(p) = c.find1(format!("expansion_hunter/{}_eh_catalog.json", c.s())) else {
        return out;
    };
    let Ok(text) = std::fs::read(&p.path).map(String::from_utf8) else {
        return out;
    };
    let Ok(Ok(Value::Array(cat))) = text.map(|t| pycompat::json::loads(&t)) else {
        return out;
    };
    for e in cat {
        let Value::Object(m) = e else { continue };
        let (Some(id), Some(why)) = (m.get("LocusId"), m.get("NoThresholds")) else {
            continue;
        };
        if pycompat::value::truthy(id)
            && pycompat::value::truthy(why)
            && let (Value::Str(id), Ok(why)) = (id, pycompat::value::py_str(why))
        {
            out.insert(id.clone(), why);
        }
    }
    out
}

/// Clinical interpretation of measured counts where a Stranger size bin is
/// misleading. Both catalogs reach this policy through the same FORMAT fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ClinicalBand {
    status: &'static str,
    note: &'static str,
    citation: &'static str,
}

fn clinical_band(locus: &str, n: i128) -> Option<ClinicalBand> {
    let (status, note, citation) = match locus {
        "LRP12" if (46..LRP12_REVIEW_MIN).contains(&n) => (
            "uncertain",
            "The significance of 46–49 LRP12 CGG repeats is uncertain. Confirm the repeat size if clinically relevant.",
            LRP12_CITATION,
        ),
        "LRP12" if n >= LRP12_REVIEW_MIN => (
            "uncertain",
            "The repeat count or its interval does not resolve a clinical size range. Confirm with a clinical test.",
            LRP12_CITATION,
        ),
        "ATXN1" if (39..=44).contains(&n) => (
            "uncertain",
            "CAT interruptions can change the meaning of 39–44 repeats. This screen does not determine their pattern.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1184/",
        ),
        "PHOX2B" if (21..=23).contains(&n) => (
            "uncertain",
            "The clinical significance of 21–23 polyalanine repeats is uncertain.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1427/",
        ),
        "PHOX2B" if (24..=25).contains(&n) => (
            "review",
            "24–25 polyalanine repeats are associated with congenital central hypoventilation syndrome, which can present later or with milder symptoms. Confirm with a clinical test.",
            "https://doi.org/10.1186/s13023-020-01460-2",
        ),
        "PABPN1" if n == 11 => (
            "review",
            "An 11-repeat GCN allele can be associated with oculopharyngeal muscular dystrophy. Clinical effects depend on the genotype and can be mild or late-onset.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1126/",
        ),
        "FMR1" if (45..=54).contains(&n) => (
            "intermediate",
            "45–54 CGG repeats are in the intermediate range. Transmission can change repeat length.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "FMR1" if (55..=200).contains(&n) => (
            "review",
            "55–200 CGG repeats are in the premutation size range. Confirm the repeat size and methylation if the result matters clinically.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "FMR1" if n > 200 => (
            "review",
            "More than 200 CGG repeats is in the full-mutation size range. This screen does not measure methylation or exclude mosaicism.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "C9ORF72" if (20..=60).contains(&n) => (
            "uncertain",
            "Smaller C9ORF72 expansions have uncertain clinical significance. Available studies disagree on the meaning of intermediate sizes. Clinical testing can confirm the size.",
            "https://doi.org/10.1002/acn3.51895",
        ),
        "C9ORF72" if n >= 61 => (
            "review",
            "The size estimate is in a range reported with C9ORF72-related ALS and frontotemporal dementia. A clinical assay can confirm the result. A repeat count cannot predict who will develop symptoms.",
            "https://www.ncbi.nlm.nih.gov/books/NBK268647/",
        ),
        "ATXN2" if (33..=34).contains(&n) => (
            "review",
            "33–34 repeats have reduced penetrance for spinocerebellar ataxia type 2. A clinical test can confirm the size and repeat sequence.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1275/",
        ),
        "ATXN7" if (34..=36).contains(&n) => (
            "review",
            "34–36 repeats have reduced penetrance for spinocerebellar ataxia type 7. Clinical testing can confirm the size.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1256/",
        ),
        "TBP" if (41..=48).contains(&n) => (
            "review",
            "41–48 repeats have reduced penetrance for spinocerebellar ataxia type 17. The repeat result needs clinical context.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1438/",
        ),
        "FGF14" if (250..=300).contains(&n) => (
            "review",
            "Pure GAA tracts of 250–300 repeats have reduced penetrance for SCA27B. This screen does not establish repeat purity or exact length. A clinical assay can confirm both.",
            "https://www.ncbi.nlm.nih.gov/books/NBK599589/",
        ),
        "FGF14" if n > 300 => (
            "review",
            "Pure GAA tracts above 300 repeats are associated with SCA27B. This screen does not establish repeat purity or exact length. A clinical assay can confirm both.",
            "https://www.ncbi.nlm.nih.gov/books/NBK599589/",
        ),
        "PRNP" if (5..=8).contains(&n) => (
            "uncertain",
            "The reference has four octapeptide units in this tract, excluding the adjacent nonapeptide. Five to eight units would mean one to four additional octapeptides, of uncertain clinical significance. Targeted PRNP testing can confirm the sequence and number of inserted repeats.",
            PRNP_CITATION,
        ),
        "PRNP" if n >= 9 => (
            "uncertain",
            "The estimate suggests five or more additional octapeptides relative to the four-unit reference tract, but the evidence does not resolve the insertion. Confirm the repeat sequence and size with a clinical PRNP test.",
            PRNP_CITATION,
        ),
        "ZFHX3" if (27..=41).contains(&n) => (
            "intermediate",
            "The estimate is in the catalog's intermediate ZFHX3 size band. The clinical significance depends on the repeat sequence and clinical context.",
            ZFHX3_CITATION,
        ),
        "ZFHX3" if n >= 42 => (
            "review",
            "Short-read estimates of 42 or more GGC repeats have been reported in people with SCA4. Clinical testing can confirm the repeat length and check for interruptions. The estimate alone cannot predict whether symptoms will develop.",
            ZFHX3_CITATION,
        ),
        _ => return None,
    };
    Some(ClinicalBand {
        status,
        note,
        citation,
    })
}

/// A lower bound at or above this range supports clinical confirmation,
/// even if another allele falls in a less conclusive range.
fn higher_range(locus: &str, lower: i128) -> Option<ClinicalBand> {
    let (boundary, note, citation) = match locus {
        "LRP12" => (
            LRP12_REVIEW_MIN,
            "This reaches the range reported in people with LRP12-related neuromuscular disease. A clinical laboratory can confirm the expansion. Diagnosis also depends on clinical findings.",
            LRP12_CITATION,
        ),
        "ATXN1" => (
            45,
            "This is above the 39–44 range. A clinical test can confirm the expansion and check for CAT interruptions.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1184/",
        ),
        "PHOX2B" => (
            26,
            "This falls in a disease-associated size range and warrants clinical confirmation.",
            "https://doi.org/10.1186/s13023-020-01460-2",
        ),
        "PABPN1" => (
            12,
            "This falls in a disease-associated size range and warrants clinical confirmation.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1126/",
        ),
        "FMR1" => (
            201,
            "This is in the FMR1 full-mutation size range. A clinical test can confirm repeat size, sequence interruptions, methylation and mosaicism.",
            "https://doi.org/10.1038/s41436-021-01115-y",
        ),
        "C9ORF72" => (
            61,
            "This falls in a size range associated with C9ORF72-related ALS and frontotemporal dementia. There is no validated diagnostic cutoff. Confirm the expansion with a clinical assay.",
            "https://doi.org/10.1002/acn3.51895",
        ),
        "ATXN2" => (
            35,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 2. Confirm the size and repeat sequence clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1275/",
        ),
        "ATXN7" => (
            37,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 7. Confirm the repeat size clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1256/",
        ),
        "TBP" => (
            49,
            "This is above the range of reduced penetrance for spinocerebellar ataxia type 17. Confirm the repeat size clinically.",
            "https://www.ncbi.nlm.nih.gov/books/NBK1438/",
        ),
        "PRNP" => (
            9,
            "This is at least five additional octapeptides relative to the four-unit reference tract, excluding the adjacent nonapeptide. Insertions of this size are associated with inherited prion disease. Confirm the repeat sequence and size with a clinical PRNP test.",
            PRNP_CITATION,
        ),
        "ZFHX3" => (
            46,
            "Short-read estimates in this range have been reported in people with SCA4. Confirm the repeat length and check for interruptions with a clinical test. The estimate alone cannot predict whether symptoms will develop.",
            ZFHX3_CITATION,
        ),
        _ => return None,
    };
    (lower >= boundary).then_some(ClinicalBand {
        status: "action",
        note,
        citation,
    })
}

fn apply_clinical_policy(
    locus: &str,
    alleles: &[&str],
    intervals: &[String],
    sizing: &[Sizing],
    passed: bool,
    item: &mut Obj,
) -> Option<&'static str> {
    let mut most_severe = None::<ClinicalBand>;
    let mut allele_status = Vec::new();
    let mut notes = Vec::new();
    let mut higher_notes = Vec::new();
    let mut higher_citation = None;
    for ((allele, interval), size) in alleles.iter().zip(intervals).zip(sizing) {
        let limits = interval.split_once('-').and_then(|(lo, hi)| {
            let (lo, hi) = (str_int(lo)?, str_int(hi)?);
            (lo <= hi).then_some((lo, hi))
        });
        let Some(n) = str_int(allele) else {
            allele_status.push("unresolved");
            continue;
        };
        if passed
            && matches!(size, Sizing::Sized | Sizing::InRepeat)
            && let Some((lo, hi)) = limits
            && lo <= n
            && n <= hi
            && let Some(higher) = higher_range(locus, lo)
        {
            let measure = if *size == Sizing::InRepeat {
                format!("In-repeat reads support at least {lo} repeats.")
            } else {
                format!("A sized allele has {n} repeats (estimated interval {lo}–{hi}).")
            };
            let note = format!("{measure} {}", higher.note);
            if !higher_notes.contains(&note) {
                higher_notes.push(note);
            }
            higher_citation = Some(higher.citation);
            allele_status.push(higher.status);
            continue;
        }
        let only_uncertain = "The repeat count or its interval does not resolve a clinical size range. Confirm with a clinical test.";
        let band_at_estimate_or_bounds = clinical_band(locus, n).or_else(|| {
            limits.and_then(|(lo, hi)| clinical_band(locus, lo).or(clinical_band(locus, hi)))
        });
        let Some(mut band) = band_at_estimate_or_bounds.or_else(|| {
            higher_range(locus, n)
                .or_else(|| limits.and_then(|(_, hi)| higher_range(locus, hi)))
                .map(|higher| ClinicalBand {
                    status: "uncertain",
                    note: only_uncertain,
                    citation: higher.citation,
                })
        }) else {
            allele_status.push("unclassified");
            continue;
        };
        if !passed
            || *size != Sizing::Sized
            || !limits.is_some_and(|(lo, hi)| {
                lo <= n
                    && n <= hi
                    && clinical_band(locus, lo) == Some(band)
                    && clinical_band(locus, hi) == Some(band)
            })
        {
            band.status = "uncertain";
            band.note = match locus {
                "FGF14" => {
                    "The short-read estimate does not resolve a clinical size range. Confirm both repeat size and GAA purity with a clinical assay before interpreting this FGF14 result."
                }
                "C9ORF72" => {
                    "The repeat estimate does not resolve a size range. Smaller C9ORF72 expansions have uncertain clinical significance, and there is no validated diagnostic cutoff. Confirm with a clinical assay."
                }
                "PRNP" => {
                    "The evidence cannot resolve how many octapeptides are present relative to the four-unit reference tract. Targeted PRNP testing can confirm the repeat sequence and size."
                }
                "ZFHX3" if n >= 42 || limits.is_some_and(|(_, hi)| hi >= 42) => {
                    "This estimate overlaps sizes reported in people with SCA4. Short reads do not resolve the size range or interruption pattern here. Confirm the result with clinical testing."
                }
                _ => only_uncertain,
            };
        }
        allele_status.push(band.status);
        if !notes.contains(&band.note) {
            notes.push(band.note);
        }
        let rank = |s| match s {
            "review" => 3,
            "uncertain" => 2,
            _ => 1,
        };
        if most_severe.is_none_or(|previous| rank(band.status) > rank(previous.status)) {
            most_severe = Some(band);
        }
    }
    let citation = higher_citation.or_else(|| most_severe.map(|band| band.citation))?;
    if locus == "PABPN1"
        && alleles == ["11", "11"]
        && most_severe.is_some_and(|band| band.status == "review")
    {
        notes.push("An 11/11 result is biallelic and merits clinical confirmation.");
    }
    notes.extend(higher_notes.iter().map(String::as_str));
    let status = if higher_notes.is_empty() {
        most_severe?.status
    } else {
        "action"
    };
    item.put("clinical_status", s(status));
    item.put("clinical_allele_status", s(&allele_status.join("/")));
    item.put("clinical_note", s(&notes.join(" ")));
    item.put("clinical_citation", s(citation));
    Some(status)
}

/// Older STRchive catalogs and their existing VCFs may still grade these
/// entries. The source ID identifies the association, independently of the
/// display name in the catalog.
fn withheld_strchive_grade(source_id: &str) -> Option<&'static str> {
    Some(match source_id {
        "DMD_DMD" => "STRchive evidence for this repeat is refuted.",
        "FRA12A_DIP2B" | "ALS_NIPA1" => "STRchive evidence for this repeat is disputed.",
        "aFTLD-U_GOLGA8A" => "STRchive describes this repeat as a risk association.",
        _ => return None,
    })
}

/// One locus as the reports read it.
struct Locus {
    json: Obj,
    locus: String,
}

/// A missing or partial GT cannot supply a trustworthy REPCN.
fn called_genotype(gt: &str, ploidy: usize) -> bool {
    let mut alleles = gt.split(['/', '|']);
    alleles.clone().count() == ploidy && alleles.all(|a| a.parse::<u32>().is_ok())
}

/// One repeat tract's two point estimates and their intervals.
type RepeatPair = [(u64, u64, u64); 2];

fn sized_pair(counts: &[&str], intervals: &[String], sizing: &[Sizing]) -> Option<RepeatPair> {
    let ([a, b], [a_ci, b_ci], [Sizing::Sized, Sizing::Sized]) = (counts, intervals, sizing) else {
        return None;
    };
    let estimate = |n: &str, interval: &str| {
        let (lo, hi) = interval.split_once('-')?;
        // Each measured tract is bounded by the input repeat count type.
        let [n, lo, hi] = [n, lo, hi].map(|x| x.parse::<u32>().ok().map(u64::from));
        let (n, lo, hi) = (n?, lo?, hi?);
        (lo <= n && n <= hi).then_some((n, lo, hi))
    };
    Some([estimate(a, a_ci)?, estimate(b, b_ci)?])
}

/// The GRCh38 SCA8 tracts in STRchive v2.28.0 and ExpansionHunter 5.0.0.
fn sca8_component_matches_catalog(
    variant: &str,
    chrom: &str,
    pos: &str,
    end: Option<&str>,
    motif: Option<&str>,
) -> bool {
    // ExpansionHunter writes the catalog start as POS (the 1-based left
    // anchor), the catalog end as END, and the reference-oriented unit as RU.
    // STRchive extends the CTG interval by one base compared with bundled EH.
    matches!(chrom, "chr13" | "13")
        && matches!(
            (variant, pos, end, motif),
            ("ATXN8OS_CTA", "70139353", Some("70139383"), Some("CTA"))
                | (
                    "ATXN8OS",
                    "70139383",
                    Some("70139428" | "70139429"),
                    Some("CTG")
                )
        )
}

/// SCA8 ranges use CTA + CTG on each allele. ExpansionHunter emits unphased
/// genotypes, so pairing is only determined if one tract has equal counts.
fn sca8_interpretation(cta: Option<RepeatPair>, ctg: Option<RepeatPair>) -> (&'static str, String) {
    let unresolved = || {
        (
            "not_graded",
            "SCA8 interpretation needs the combined CTA and CTG size on each allele. The component calls do not resolve both same-copy totals.".to_owned(),
        )
    };
    let (Some(a), Some(b)) = (cta, ctg) else {
        return unresolved();
    };
    let (equal, other) = if a[0].0 == a[1].0 {
        (a, b)
    } else if b[0].0 == b[1].0 {
        (b, a)
    } else {
        return unresolved();
    };
    // The two interval estimates of the equal-count tract need not be the
    // same. Use their outer bounds for each possible assignment.
    let (lo, hi) = (equal[0].1.min(equal[1].1), equal[0].2.max(equal[1].2));
    let n = equal[0].0;
    let [a, b] = other.map(|e| n + e.0);
    let (status, meaning) = if other.iter().any(|e| e.1 + lo >= 54) {
        (
            "review",
            "A combined size is in a range reported in people with SCA8. Penetrance varies and clinical testing can confirm the result.",
        )
    } else if other.iter().all(|e| e.1 + lo >= 15 && e.2 + hi <= 50) {
        (
            "normal",
            "Both estimated intervals lie within the usual 15–50 combined repeat range.",
        )
    } else {
        (
            "uncertain",
            "The combined intervals do not establish a clear SCA8 size range.",
        )
    };
    (
        status,
        format!("Estimated combined CTA + CTG lengths are {a}/{b} repeats. {meaning}"),
    )
}

const FLAGGED_FIELDS: &[&str] = &[
    "locus",
    "repeat_count",
    "status",
    "sizing",
    "penetrance",
    "penetrance_label",
    "penetrance_citation",
    "clinical_status",
    "clinical_allele_status",
    "clinical_note",
    "clinical_citation",
    "rfc1_motif",
    "motif",
];

/// Step 09's ExpansionHunter VCF, or Stranger's copy of it with a grade per
/// locus when it is not older than the VCF.
pub fn expansions(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let eh = c.find(&[
        format!("expansion_hunter/{s_}_eh.vcf"),
        format!("expansion_hunter/{s_}.vcf"),
        "expansion_hunter/*_eh.vcf".to_owned(),
    ]);
    let mut st = c.find(&[
        format!("expansion_hunter/{s_}_eh_stranger.vcf"),
        "expansion_hunter/*_eh_stranger.vcf".to_owned(),
    ]);
    let outdated = match (&st, &eh) {
        (Some(a), Some(b)) => mtime(&a.path)? < mtime(&b.path)?,
        _ => false,
    };
    if outdated {
        st = None;
    }
    let Some(p) = st.clone().or(eh) else {
        return Ok(None);
    };
    let ranges = ranges(c)?;
    let penetrance = penetrance(c)?;
    let stp = st.as_ref().map(|f| f.path.as_str());
    let rfc1 = match stp {
        Some(after) => {
            motif_table(c, "rfc1_motif.tsv", after)?.and_then(|t| t.rows.first().map(motif_row))
        }
        None => None,
    };
    let mut motifs: IndexMap<String, Value> = IndexMap::new();
    if let Some(after) = stp
        && let Some(t) = motif_table(c, "str_motifs.tsv", after)?
    {
        for r in &t.rows {
            if let Some(l) = r.get("locus").flatten().filter(|l| !l.is_empty()) {
                motifs.insert(l.to_owned(), motif_row(r));
            }
        }
    }
    let ungraded = if st.is_some() {
        not_graded(c)
    } else {
        IndexMap::new()
    };
    let mut records = Vec::new();
    vcf_lines(&p.path, |l| records.push(cells(l)))?;
    let (mut loci, mut flagged, mut no_status, mut graded_none) = (
        Vec::<Locus>::new(),
        Vec::new(),
        0,
        IndexMap::<String, String>::new(),
    );
    let mut tested = 0;
    let (mut sca8_cta, mut sca8_ctg) = (Vec::new(), Vec::new());
    let mut sca8_identity_verified = true;
    for r in &records {
        if r.len() < 10 {
            continue;
        }
        tested += 1;
        let info: IndexMap<&str, &str> = r[7]
            .split(';')
            .map(|kv| kv.split_once('=').unwrap_or((kv, "")))
            .collect();
        let get = |k: &str| info.get(k).copied().filter(|v| !v.is_empty());
        let lid = get("REPID")
            .or(get("VARID"))
            .map_or_else(|| format!("{}:{}", r[0], r[1]), str::to_owned);
        let rep = get("VARID").map_or_else(|| lid.clone(), str::to_owned);
        let fmt: Vec<&str> = r[8].split(':').collect();
        let val: Vec<&str> = r[9].split(':').collect();
        let field = |k: &str| {
            fmt.iter()
                .position(|f| *f == k)
                .and_then(|i| val.get(i))
                .copied()
                .unwrap_or("")
        };
        let repcn = field("REPCN");
        let counts: Vec<&str> = repcn.split('/').collect();
        let called = called_genotype(field("GT"), counts.len())
            && counts.iter().all(|n| str_int(n).is_some_and(|v| v >= 0));
        let counts = if called { counts } else { Vec::new() };
        let n = counts.len().max(1);
        let path_min = info.get("STR_PATHOLOGIC_MIN").and_then(|v| str_int(v));
        let cn_list: Vec<&str> = if counts.is_empty() {
            vec!["."]
        } else {
            counts.clone()
        };
        let (sp, fl, ir) = (
            split_n(field("ADSP"), n),
            split_n(field("ADFL"), n),
            split_n(field("ADIR"), n),
        );
        let sources = split_n(field("SO"), n);
        let intervals = split_n(field("REPCI"), n);
        let sized_against = |path_min| {
            sources
                .iter()
                .zip(&intervals)
                .zip(&cn_list)
                .enumerate()
                .map(|(i, ((so, ci), cn))| {
                    let reads = Reads {
                        spanning: &sp[i],
                        flanking: &fl[i],
                        in_repeat: &ir[i],
                    };
                    allele_sizing(so, &reads, ci, cn, path_min)
                })
                .collect::<Vec<Sizing>>()
        };
        let sizing = sized_against(if rep == "LRP12" {
            Some(LRP12_REVIEW_MIN)
        } else {
            path_min
        });
        let raw_status: Vec<&str> = if st.is_some() {
            info.get("STR_STATUS")
                .copied()
                .unwrap_or("")
                .split(',')
                .filter(|x| !x.is_empty() && *x != ".")
                .collect()
        } else {
            Vec::new()
        };
        let status = if called { raw_status.as_slice() } else { &[] };
        let worst = sizing.iter().copied().min().unwrap_or(Sizing::NoCall);
        let dots = |k: &str| {
            info.get(k)
                .copied()
                .unwrap_or("")
                .trim_matches('.')
                .to_owned()
        };
        let mut item = Obj::new()
            .set("locus", s(&rep))
            .set("repeat_count", s(if called { repcn } else { "." }))
            .set("status", s(&status.join(",")))
            .set("normal_max", s(&dots("STR_NORMAL_MAX")))
            .set("pathologic_min", s(&dots("STR_PATHOLOGIC_MIN")))
            .set("support", s(field("SO")))
            .set("adsp", s(field("ADSP")))
            .set("ci", s(field("REPCI")))
            .set("sizing", s(worst.word()))
            .set(
                "allele_sizing",
                s(&sizing
                    .iter()
                    .map(|z| z.word())
                    .collect::<Vec<_>>()
                    .join("/")),
            )
            .set("zone", s(""))
            .set("zone_label", s(""))
            .set("zone_citation", s(""));
        let sized: Vec<i128> = counts
            .iter()
            .zip(&sizing)
            .filter(|(_, z)| z.read())
            .filter_map(|(c, _)| str_int(c))
            .collect();
        if let Some(rng) = ranges.get(&rep) {
            let bound = |k: &str| -> Result<i128, String> {
                let v = rng.get(k).ok_or_else(|| super::util::key_error(k))?;
                crate::int(v).map_err(|e| super::super::sections::py_error("ValueError", &e))
            };
            if !sized.is_empty() {
                let (lo, hi) = (bound("intermediate_min")?, bound("intermediate_max")?);
                if sized.iter().any(|c| lo <= *c && *c <= hi) {
                    let cell =
                        |k: &str| rng.get(k).cloned().ok_or_else(|| super::util::key_error(k));
                    item.put(
                        "zone",
                        s(&format!(
                            "{}-{}",
                            cell("intermediate_min")?,
                            cell("intermediate_max")?
                        )),
                    );
                    item.put("zone_label", s(&cell("label")?));
                    item.put("zone_citation", s(&cell("citation")?));
                }
            }
        }
        // Stranger grades a count against two thresholds only, so a count of
        // reduced penetrance reads as plain full_mutation or pre_mutation.
        if let Some(p) = penetrance
            .iter()
            .find(|p| p.locus == rep && sized.iter().any(|c| p.min <= *c && *c <= p.max))
        {
            item.put("penetrance", s(&format!("{}-{}", p.min, p.max)));
            item.put("penetrance_label", s(&p.label));
            item.put("penetrance_citation", s(&p.citation));
        }
        let abnormal = status.iter().any(|x| *x != "normal");
        if matches!(rep.as_str(), "ATXN8OS_CTA" | "ATXN8OS") {
            let valid_identity = (lid == rep || lid == "ATXN8OS")
                && sca8_component_matches_catalog(&rep, &r[0], &r[1], get("END"), get("RU"));
            sca8_identity_verified &= valid_identity;
            let measured = if valid_identity
                && r[6] == "PASS"
                && called
                && sources.iter().all(|so| so == "SPANNING")
                && sp
                    .iter()
                    .all(|n| str_int(n).is_some_and(|n| n >= MIN_SPANNING))
            {
                sized_pair(&counts, &intervals, &sized_against(None))
            } else {
                None
            };
            if rep == "ATXN8OS_CTA" {
                sca8_cta.push(measured);
            } else {
                sca8_ctg.push((loci.len(), called, abnormal, measured));
            }
        }
        let taf1_reference =
            matches!(rep.as_str(), "TAF1" | "XDP_TAF1") || get("SourceId") == Some("XDP_TAF1");
        let withheld = taf1_reference.then_some(TAF1_REFERENCE_NOTE).or_else(|| {
            get("SourceId")
                .filter(|_| get("Source") == Some("STRchive"))
                .and_then(withheld_strchive_grade)
                .or_else(|| {
                    ungraded.get(&lid).map(String::as_str).filter(|why| {
                        why.starts_with("STRchive evidence is")
                            || why.starts_with("STRchive describes a risk association")
                    })
                })
        });
        if taf1_reference {
            item.put("clinical_status", s("not_graded"));
            item.put("clinical_note", s(TAF1_REFERENCE_NOTE));
            item.put("clinical_citation", s(TAF1_CITATION));
        }
        let mut clinical_status = None;
        if st.is_some() {
            if let Some(why) = withheld {
                if !taf1_reference {
                    item.put("clinical_status", s("not_graded"));
                    item.put("clinical_note", s(why));
                    item.put("clinical_citation", s("https://strchive.org/"));
                }
                clinical_status = Some("not_graded");
            } else if matches!(
                rep.as_str(),
                "ATXN1"
                    | "PHOX2B"
                    | "PABPN1"
                    | "FMR1"
                    | "C9ORF72"
                    | "ATXN2"
                    | "ATXN7"
                    | "TBP"
                    | "FGF14"
                    | "LRP12"
                    | "PRNP"
                    | "ZFHX3"
            ) {
                // Stranger's raw cutoff can differ between catalogs. The
                // clinical rules compare the interval with their own boundaries.
                let mut passed = r[6] == "PASS";
                let mut clinical_sizing = sized_against(None);
                if matches!(rep.as_str(), "PRNP" | "ZFHX3") {
                    passed &= called && cn_list.len() == 2;
                    for (i, size) in clinical_sizing.iter_mut().enumerate() {
                        let supported = match *size {
                            Sizing::Sized => {
                                sources[i] == "SPANNING"
                                    && str_int(&sp[i]).is_some_and(|depth| depth >= MIN_SPANNING)
                            }
                            Sizing::InRepeat => {
                                str_int(&ir[i]).is_some_and(|depth| depth >= MIN_SPANNING)
                            }
                            _ => true,
                        };
                        if !supported {
                            *size = Sizing::LowConfidence;
                        }
                    }
                }
                if rep == "PRNP" {
                    // EH's POS is the preceding base. This record is the four
                    // octapeptide units, and the nonapeptide has a separate row.
                    passed &= matches!(r[0].as_str(), "chr20" | "20")
                        && r[1] == "4699397"
                        && get("END") == Some("4699493")
                        && get("REF") == Some("4")
                        && get("RU") == Some("CCTCATGGTGGTGGCTGGGGGCAG");
                }
                clinical_status = apply_clinical_policy(
                    &rep,
                    &cn_list,
                    &intervals,
                    &clinical_sizing,
                    passed,
                    &mut item,
                );
            }
        }
        // The motif keys follow the clinical keys, in the order of the flagged list.
        if rep == "RFC1" && st.is_some() && abnormal {
            item.put(
                "rfc1_motif",
                rfc1.clone().unwrap_or_else(|| {
                    Obj::new()
                        .set("verdict", s("not_checked"))
                        .set("note", s("no motif count beside Stranger's output (step 9b runs it with the sample's BAM): confirm the flag with repeat-primed PCR"))
                        .val()
                }),
            );
        }
        if rep != "RFC1"
            && abnormal
            && let Some(m) = motifs.get(&rep)
        {
            item.put("motif", m.clone());
        }
        if st.is_some() {
            if let Some(why) = withheld.or_else(|| {
                status
                    .is_empty()
                    .then(|| ungraded.get(&lid))
                    .flatten()
                    .map(String::as_str)
            }) {
                item.put("not_graded", s(why));
                graded_none
                    .entry(lid.clone())
                    .or_insert_with(|| why.to_owned());
            } else if (clinical_status.is_some() || abnormal)
                && !matches!(rep.as_str(), "ATXN8OS" | "ATXN8OS_CTA")
            {
                flagged.push(loci.len());
            } else if raw_status.is_empty() {
                no_status += 1;
            }
        }
        loci.push(Locus {
            json: item,
            locus: rep,
        });
    }
    let cta = match sca8_cta.as_slice() {
        [measurement] if sca8_ctg.len() == 1 => *measurement,
        _ => None,
    };
    for (i, called, abnormal, ctg) in sca8_ctg {
        if !called {
            continue;
        }
        let (mut status, note) = if sca8_identity_verified {
            sca8_interpretation(cta, ctg)
        } else {
            (
                "not_graded",
                "Could not verify the SCA8 CTA and CTG component coordinates and repeat motifs against the GRCh38 catalog.".to_owned(),
            )
        };
        if sca8_identity_verified && status == "not_graded" && abnormal {
            status = "uncertain";
        }
        let item = &mut loci[i].json;
        item.put("clinical_status", s(status));
        item.put("clinical_note", s(&note));
        item.put(
            "clinical_citation",
            s("https://www.ncbi.nlm.nih.gov/books/NBK1268/"),
        );
        if st.is_some() && matches!(status, "review" | "uncertain") {
            flagged.push(i);
        }
    }
    flagged.sort_unstable();
    let flagged = flagged
        .into_iter()
        .map(|i| {
            let mut item = Obj::new();
            for &k in FLAGGED_FIELDS {
                if let Some(v) = loci[i].json.0.get(k) {
                    item.put(k, v.clone());
                }
            }
            item.val()
        })
        .collect();
    let by_unsorted = by_locus(loci.iter().map(|l| (&l.locus, &l.json)));
    loci.sort_by(|a, b| {
        let rank = |l: &str| {
            EH_LOCI
                .iter()
                .position(|k| *k == l)
                .unwrap_or(EH_LOCI.len())
        };
        rank(&a.locus)
            .cmp(&rank(&b.locus))
            .then_with(|| a.locus.cmp(&b.locus))
    });
    let key_loci = EH_LOCI
        .iter()
        .map(|k| {
            Obj::new()
                .set("locus", s(k))
                .set(
                    "repeat_count",
                    by_unsorted
                        .get(*k)
                        .map_or_else(|| s("not in output"), |l| l.repeat_count.clone()),
                )
                .val()
        })
        .collect();
    let word = |l: &Locus, k: &str| match l.json.0.get(k) {
        Some(Value::Str(x)) => x.clone(),
        _ => String::new(),
    };
    let unsized_: Vec<String> = loci
        .iter()
        .filter(|l| !Sizing::of(&word(l, "sizing")).is_some_and(Sizing::read))
        .map(|l| l.locus.clone())
        .collect();
    let intermediate: Vec<String> = loci
        .iter()
        .filter(|l| !word(l, "zone").is_empty())
        .map(|l| l.locus.clone())
        .collect();
    let readings = readings(c, &by_unsorted, State::Ok, State::Ok)?;
    let mut out = Obj::new()
        .set("records", count(tested))
        .set("key_loci", Value::Array(key_loci))
        .set(
            "loci",
            Value::Array(loci.into_iter().map(|l| l.json.val()).collect()),
        )
        .set("stranger", Value::Bool(st.is_some()))
        .set("stranger_outdated", Value::Bool(outdated))
        .set("unsized", strs(&unsized_))
        .set("intermediate", strs(&intermediate))
        .set("readings", readings);
    if st.is_some() {
        out.put("flagged", Value::Array(flagged));
        out.put("no_status", count(no_status));
        out.put(
            "not_graded",
            Value::Object(
                graded_none
                    .iter()
                    .map(|(k, why)| (k.clone(), s(why)))
                    .collect(),
            ),
        );
    }
    // The grades STRchive does not support are withheld above, per record.
    // The reports withhold them by locus name only in a summary without this.
    out.put("withheld_by_source", Value::Bool(true));

    Ok(Some((p, out.val())))
}

/// What a reading needs of a locus: its count and how well it was sized.
#[derive(Debug, Clone)]
struct Sized {
    repeat_count: Value,
    sizing: Option<Sizing>,
}

/// `{locus: l}` over loci in this order, the last of a name kept.
fn by_locus<'a>(loci: impl Iterator<Item = (&'a String, &'a Obj)>) -> IndexMap<String, Sized> {
    loci.map(|(k, o)| {
        let get = |f: &str| o.0.get(f).cloned().unwrap_or(Value::Null);
        let sizing = match get("sizing") {
            Value::Str(w) => Sizing::of(&w),
            _ => None,
        };
        (
            k.clone(),
            Sized {
                repeat_count: get("repeat_count"),
                sizing,
            },
        )
    })
    .collect()
}

/// The two counts of a sized record, sorted.
fn counts(item: Option<&Sized>) -> Option<[i128; 2]> {
    let item = item?;
    if !item.sizing.is_some_and(Sizing::read) {
        return None;
    }
    let Value::Str(rc) = &item.repeat_count else {
        return None;
    };
    let mut c: Vec<Option<i128>> = rc.split('/').map(str_int).collect();
    if c.len() == 1 && c[0].is_some() {
        c.push(c[0]);
    }
    match c[..] {
        [Some(a), Some(b)] => Some(if a <= b { [a, b] } else { [b, a] }),
        _ => None,
    }
}

fn text_of(v: &Value) -> String {
    match v {
        Value::Str(x) => x.clone(),
        other => pycompat::value::py_str(other).unwrap_or_default(),
    }
}

fn sizing_text(item: &Sized) -> String {
    item.sizing.map_or("None", Sizing::word).to_owned()
}

/// What a section state other than ok says about another step's table.
fn other_state(st: State) -> &'static str {
    match st {
        State::Stale => "from an earlier run",
        State::Failed => "its step failed in the last run",
        _ => "unreadable",
    }
}

/// R117H's genotype in step 42's traits table: (genotype, why not read,
/// a note on a table of an earlier run).
fn r117h(c: &Ctx<'_>, state: State) -> (Option<String>, String, String) {
    if matches!(state, State::Failed | State::Unreadable) {
        return (
            None,
            format!("step 42's traits table is {}", other_state(state)),
            String::new(),
        );
    }
    let row = c
        .find1(format!("traits/{}_traits.tsv", c.s()))
        .and_then(|p| table(&p.path, false).ok())
        .and_then(|t| {
            t.rows
                .into_iter()
                .find(|r| r.get("rsid").flatten() == Some(CFTR_R117H))
        });
    let called = row.as_ref().map(|r| {
        (
            super::util::or(r, "status", ""),
            super::util::or(r, "genotype", ""),
        )
    });
    match called {
        Some((st, gt)) if st == "called" => (
            Some(gt),
            String::new(),
            if state == State::Stale {
                " (R117H from step 42's traits table of an earlier run)".into()
            } else {
                String::new()
            },
        ),
        _ => (
            None,
            "no step 42 traits row for rs78655421 was called".into(),
            String::new(),
        ),
    }
}

fn a_copies(gt: &str) -> usize {
    gt.split('/').filter(|x| *x == "A").count()
}

fn cftr(c: &Ctx<'_>, by: &IndexMap<String, Sized>, traits: State) -> Value {
    let out = Obj::new()
        .set("locus", s("CFTR"))
        .set("repeat", s("intron 9 (legacy IVS8) TG and poly-T tract"))
        .set("source", s(CFTR_SOURCE));
    let not_sized = |o: Obj, reading: String| {
        o.set("status", s("not_sized"))
            .set("genotype", s("."))
            .set("phase", s("."))
            .set("reading", s(&reading))
            .val()
    };
    let (Some(tg), Some(t)) = (by.get("CFTR_TG"), by.get("CFTR_T")) else {
        return not_sized(
            out,
            format!(
                "not in step 09's output: {EXTRA_SETUP} adds the tract to the catalog (docs/09-str-expansions.md)."
            ),
        );
    };
    let (Some(a), Some(b)) = (counts(Some(tg)), counts(Some(t))) else {
        return not_sized(
            out,
            format!(
                "ExpansionHunter did not size both tracts (TG {}, {}; poly-T {}, {}): not read.",
                text_of(&tg.repeat_count),
                sizing_text(tg),
                text_of(&t.repeat_count),
                sizing_text(t)
            ),
        );
    };
    let pairs: Vec<String> = if a[0] == a[1] || b[0] == b[1] {
        vec![format!("TG{}-{}T/TG{}-{}T", a[0], b[0], a[1], b[1])]
    } else {
        vec![
            format!("TG{}-{}T/TG{}-{}T", a[0], b[0], a[1], b[1]),
            format!("TG{}-{}T/TG{}-{}T", a[1], b[0], a[0], b[1]),
        ]
    };
    let genotype = if pairs.len() == 1 {
        pairs[0].clone()
    } else {
        format!("TG{}/TG{} {}T/{}T", a[0], a[1], b[0], b[1])
    };
    let ints = |x: [i128; 2]| Value::Array(x.iter().map(|v| Value::Int(*v)).collect());
    let out = out
        .set("status", s("read"))
        .set("genotype", s(&genotype))
        .set("pairings", strs(&pairs))
        .set("tg", ints(a))
        .set("poly_t", ints(b));
    let five = b.iter().filter(|n| **n == 5).count();
    let mut other: Vec<i128> = b
        .iter()
        .copied()
        .filter(|n| !matches!(n, 5 | 7 | 9))
        .collect();
    other.sort_unstable();
    other.dedup();
    let odd = if other.is_empty() {
        String::new()
    } else {
        format!(
            " A poly-T length of {} is none of the usual 5T, 7T and 9T.",
            other
                .iter()
                .map(|n| format!("{n}T"))
                .collect::<Vec<_>>()
                .join(", ")
        )
    };
    let (r117, why, note) = r117h(c, traits);
    let r117_text = s(r117.as_deref().filter(|x| !x.is_empty()).unwrap_or("."));
    if five == 0 {
        let mut line = format!(
            "No 5T copy ({}T/{}T): the tract adds no 5T allele of its own. The poly-T length still matters beside R117H, which is milder and of variable penetrance on a 7T or 9T copy and CF-causing with 5T in cis.",
            b[0], b[1]
        );
        match &r117 {
            None => line += &format!(" R117H was not read ({why})."),
            Some(g) if a_copies(g) == 2 => {
                let copies = if b[0] == b[1] {
                    format!("both {}T copies", b[0])
                } else {
                    format!("both copies ({}T and {}T)", b[0], b[1])
                };
                line += &format!(" R117H ({g}) is read: it sits on {copies}.{note}");
            }
            Some(g) if a_copies(g) > 0 => {
                let copies = if b[0] == b[1] {
                    format!("{}T", b[0])
                } else {
                    format!("{}T or {}T", b[0], b[1])
                };
                line += &format!(
                    " R117H ({g}) is read: with no 5T copy it sits on a {copies} copy.{note}"
                );
            }
            Some(_) => line += &format!(" No R117H copy.{note}"),
        }
        return out
            .set("five_t", Value::Bool(false))
            .set("phase", s("not_needed"))
            .set("r117h", r117_text)
            .set("reading", s(&(line + &odd)))
            .val();
    }
    let tg_text = if pairs.len() == 1 {
        let tgs: Vec<i128> = if a[0] == a[1] { vec![a[0]] } else { a.to_vec() };
        format!(
            "{}{}",
            tgs.iter()
                .map(|x| format!("TG{x}"))
                .collect::<Vec<_>>()
                .join(" and "),
            if five == 1 {
                " on the 5T copy"
            } else {
                " on the 5T copies"
            }
        )
    } else {
        format!(
            "TG{} or TG{} on the 5T copy, not told by the counts ({})",
            a[0],
            a[1],
            pairs.join(" or ")
        )
    };
    let line = format!(
        "5T: {five} copy{} with the 5T poly-T tract, {tg_text}. 5T lowers the splicing of exon 10 and is a variable-penetrance allele: with TG12 or TG13 on the same copy it more often causes CBAVD or another CFTR-related disorder when the other copy carries a CF-causing variant.",
        if five > 1 { "s" } else { "" }
    );
    let (phase, text) = match &r117 {
        None => (
            "not_read",
            format!(" R117H was not read ({why}), so whether it sits on the 5T copy is not known."),
        ),
        Some(g) => {
            let n = a_copies(g);
            let (p, t) = if n == 0 {
                (
                    "not_needed",
                    " No R117H copy: the 5T is read on its own.".to_owned(),
                )
            } else if n == 2 || five == 2 {
                (
                    "in_cis",
                    format!(
                        " R117H ({g}) and 5T share a copy: R117H with 5T in cis is a CF-causing allele of variable penetrance."
                    ),
                )
            } else {
                (
                    "unknown",
                    " One R117H copy and one 5T copy: phase unknown. R117H lies 17.6 kb from the tract, farther than a read pair spans, so whether they share a copy (in cis, a CF-causing allele of variable penetrance) or not (in trans) is not read; testing a parent tells them apart.".to_owned(),
                )
            };
            (p, t + &note)
        }
    };
    out.set("five_t", Value::Bool(true))
        .set("phase", s(phase))
        .set("r117h", r117_text)
        .set("reading", s(&(line + &text + &odd)))
        .val()
}

fn ugt1a1_name(n: i128) -> Option<&'static str> {
    match n {
        6 => Some("*36"),
        7 => Some("*1"),
        8 => Some("*28"),
        9 => Some("*37"),
        _ => None,
    }
}

fn ugt1a1(c: &Ctx<'_>, by: &IndexMap<String, Sized>, cpic: State) -> Value {
    let out = Obj::new()
        .set("locus", s("UGT1A1"))
        .set("repeat", s("promoter TA repeat"))
        .set("source", s(UGT1A1_SOURCE));
    let not_sized = |o: Obj, reading: String| {
        o.set("status", s("not_sized"))
            .set("genotype", s("."))
            .set("pharmcat", s("."))
            .set("agreement", s("not_compared"))
            .set("reading", s(&reading))
            .val()
    };
    let Some(item) = by.get("UGT1A1") else {
        return not_sized(
            out,
            format!(
                "not in step 09's output: {EXTRA_SETUP} adds the repeat to the catalog (docs/09-str-expansions.md). PharmCAT (step 7) still reads UGT1A1 *28."
            ),
        );
    };
    let Some(cn) = counts(Some(item)) else {
        return not_sized(
            out,
            format!(
                "ExpansionHunter did not size the repeat ({}, {}): not read.",
                text_of(&item.repeat_count),
                sizing_text(item)
            ),
        );
    };
    let names: Vec<String> = cn
        .iter()
        .map(|n| ugt1a1_name(*n).map_or_else(|| format!("TA{}", n - 1), str::to_owned))
        .collect();
    let genotype = names.join("/");
    let dec = names.iter().filter(|n| *n == "*28" || *n == "*37").count();
    let ta = cn
        .iter()
        .map(|n| format!("TA{}", n - 1))
        .collect::<Vec<_>>()
        .join("/");
    let out = out
        .set("status", s("read"))
        .set("genotype", s(&genotype))
        .set(
            "ta_units",
            Value::Array(cn.iter().map(|v| Value::Int(*v)).collect()),
        );
    let mut reading = format!(
        "{genotype} ({ta}, {}/{} TA units as ExpansionHunter counts them): ",
        cn[0], cn[1]
    );
    if !cn.iter().all(|n| ugt1a1_name(*n).is_some()) {
        reading += "a TA length outside TA5 to TA8 is not a named allele here, so its function is not read and it is not compared with PharmCAT (step 7).";
        return out
            .set("pharmcat", s("."))
            .set("agreement", s("not_compared"))
            .set("reading", s(&reading))
            .val();
    }
    reading += &if dec == 0 {
        "no decreased-function TA allele.".to_owned()
    } else {
        format!(
            "{dec} decreased-function allele{} (*28 and *37 are decreased function).",
            if dec > 1 { "s" } else { "" }
        )
    };
    let (mut pc, mut agreement) = (".".to_owned(), "not_compared");
    let readable = !matches!(cpic, State::Failed | State::Unreadable);
    let row = c
        .find1(format!("cpic/{}_phenotypes.tsv", c.s()))
        .filter(|_| readable)
        .and_then(|p| table(&p.path, false).ok())
        .and_then(|t| {
            t.rows
                .into_iter()
                .find(|r| r.get("Gene").flatten() == Some("UGT1A1"))
        });
    // Step 27 can keep a non-normal status when it flags unread positions.
    let incomplete = row.as_ref().is_some_and(|r| {
        r.get("Status").flatten() == Some("incomplete")
            || r.get("Phenotype")
                .flatten()
                .is_some_and(|p| p.contains(" [incomplete: positions not read: "))
    });
    if let Some(row) = row
        && !incomplete
    {
        let d = super::util::or(&row, "Diplotype", "");
        let d = pycompat::num::py_strip(&d);
        pc = if d.is_empty() {
            ".".into()
        } else {
            d.to_owned()
        };
        let alleles: Vec<&str> = pc.split('/').collect();
        if alleles.len() == 2
            && !pc.contains("possible")
            && super::util::or(&row, "Status", "") != "not called"
        {
            let n = alleles
                .iter()
                .filter(|a| {
                    a.split(['+', ' ', '[', ']'])
                        .any(|x| x == "*28" || x == "*37")
                })
                .count();
            agreement = if n == dec { "agrees" } else { "differs" };
        }
    }
    let old = if cpic == State::Stale && agreement != "not_compared" {
        " (step 27's table is from an earlier run)"
    } else {
        ""
    };
    reading += &match agreement {
        "agrees" => {
            format!(" PharmCAT (step 7) called {pc}: the same number of *28 and *37 copies{old}.")
        }
        "differs" => format!(
            " PharmCAT (step 7) called {pc}, a different number of *28 and *37 copies{old}: read the reads at chr2:233760234 before using either."
        ),
        _ if incomplete => {
            " Not compared with PharmCAT because it did not read all defining positions.".to_owned()
        }
        _ if !readable => format!(
            " Not compared with PharmCAT (step 27's table is {}).",
            other_state(cpic)
        ),
        _ => " Not compared with PharmCAT (no unambiguous UGT1A1 call from step 27).".to_owned(),
    };
    out.set("pharmcat", s(&pc))
        .set("agreement", s(agreement))
        .set("reading", s(&reading))
        .val()
}

/// What the counts of the extra repeats mean, and the 5-HTTLPR line no
/// step can test.
fn readings(
    c: &Ctx<'_>,
    by: &IndexMap<String, Sized>,
    traits: State,
    cpic: State,
) -> Result<Value, String> {
    Ok(Value::Array(vec![
        cftr(c, by, traits),
        ugt1a1(c, by, cpic),
        Obj::new()
            .set("locus", s("SLC6A4"))
            .set("repeat", s("5-HTTLPR promoter length polymorphism"))
            .set("status", s("not_tested"))
            .set("genotype", s("."))
            .set("reading", s(HTTLPR_READING))
            .set("source", s("Bousman et al. 2023, PMID 37032427"))
            .val(),
    ]))
}

/// The post pass: the readings again, with the traits and CPIC states, over
/// the loci as the section lists them. An error is a reading that could
/// not be made; the section's data is then left as it was.
pub fn post(c: &Ctx<'_>, v: &mut Value, traits: State, cpic: State) -> Result<(), String> {
    let Value::Object(m) = v else { return Ok(()) };
    let loci: Vec<(String, Obj)> = match m.get("loci") {
        Some(Value::Array(xs)) => xs
            .iter()
            .filter_map(|x| match x {
                Value::Object(o) => match o.get("locus") {
                    Some(Value::Str(l)) => Some((l.clone(), Obj(o.clone()))),
                    _ => None,
                },
                _ => None,
            })
            .collect(),
        _ => return Ok(()),
    };
    let by = by_locus(loci.iter().map(|(k, o)| (k, o)));
    let r = readings(c, &by, traits, cpic)?;
    m.insert("readings".into(), r);
    Ok(())
}
