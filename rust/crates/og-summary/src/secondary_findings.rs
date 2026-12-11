//! The sample's secondary-findings preference and its reporting scope.
//! CPSR runs panel 0. A gene already on that panel is a primary target.

use indexmap::IndexMap;
pub use og_runlog::files::{FIELD, PREFERENCE, filtered, secondary_findings_enabled as enabled};
use og_steps::sv::chrom_key;
use pycompat::json::Value;
use std::collections::HashMap;
use std::sync::LazyLock;

pub const REPORT_MARKER: &str = r#"<meta name="owngenome-secondary-findings" content="false">"#;
pub const REPORT_PENDING: &str = "The saved report is hidden until a filtered report is ready.";
pub const ANNOTSV_SPANS_MARKER: &str =
    r#"<meta name="owngenome-annotsv-spans-filtered" content="true">"#;
const ANNOTSV_SPANS_FIELD: &str = "annotsv_spans_filtered";

/// A renderer may attest to the span filter only for a filtered source
/// summary whose AnnotSV rows already pass it.
pub fn can_mark_annotsv_spans_filtered(summary: &Value) -> bool {
    filtered(summary) && !crate::collect::group_c::saved_annotsv_has_withheld_spans(summary)
}

/// Write the preference and, when applicable, the span-filter provenance
/// into a generated JSON sidecar.
pub fn mark_filtered_sidecar(fields: &mut IndexMap<String, Value>, summary: &Value) {
    if filtered(summary) {
        fields.insert(FIELD.into(), Value::Bool(false));
        if can_mark_annotsv_spans_filtered(summary) {
            fields.insert(ANNOTSV_SPANS_FIELD.into(), Value::Bool(true));
        }
    }
}

/// A legacy sidecar carries both opt-out attestations on its own bytes.
pub fn annotsv_spans_filtered(sidecar: &Value) -> bool {
    filtered(sidecar)
        && matches!(sidecar, Value::Object(fields)
            if fields.get(ANNOTSV_SPANS_FIELD) == Some(&Value::Bool(true)))
}

const ACMG: &str = include_str!("../../../../assets/acmg_sf.tsv");
const PRIMARY: &str = include_str!("../../../../assets/cpsr_acmg_primary.txt");
const GENE_SEPARATORS: [char; 5] = ['|', ',', ';', '&', ' '];

static SECONDARY_ONLY: LazyLock<Vec<&'static str>> = LazyLock::new(|| {
    let primary: Vec<_> = PRIMARY.lines().filter(|l| !l.starts_with('#')).collect();
    ACMG.lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| line.split_once('\t').map(|(gene, _)| gene))
        .filter(|gene| *gene != "gene" && !primary.contains(gene))
        .collect()
});

/// True if any named gene is a secondary target only. Withhold a row with
/// mixed annotations as a unit so its condition and variant do not reappear
/// under a second name. CPSR has its own row for a primary cancer finding.
pub fn hides(genes: &str) -> bool {
    genes.split(GENE_SEPARATORS).any(|gene| {
        let symbol = gene.split(':').next().unwrap_or_default();
        SECONDARY_ONLY
            .iter()
            .any(|gene| gene.eq_ignore_ascii_case(symbol))
    })
}

// Prefer the pipeline's GENCODE spans where available. The OwnHealth
// catalog supplies the remaining spans it knows, without promoter padding.
const SENSITIVE_SPANS: &str = include_str!("../../../../assets/ownhealth/sensitive_genes.tsv");
const CARRIER_SPANS: &str = include_str!("../../../../assets/carrier_genes.tsv");
const OTHER_SF_SPANS: &str = include_str!("../../../../assets/acmg_sf_extra_spans.tsv");

struct GeneSpan {
    chrom: &'static str,
    start: u64,
    end: u64,
}

static SECONDARY_SPANS: LazyLock<HashMap<&'static str, GeneSpan>> = LazyLock::new(|| {
    [SENSITIVE_SPANS, CARRIER_SPANS, OTHER_SF_SPANS]
        .into_iter()
        .flat_map(str::lines)
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let mut cells = line.split('\t');
            let gene = cells.next()?;
            if !SECONDARY_ONLY.contains(&gene) {
                return None;
            }
            let chrom = chrom_key(cells.next()?);
            let start = cells.next()?.parse().ok()?;
            let end = cells.next()?.parse().ok()?;
            Some((gene, GeneSpan { chrom, start, end }))
        })
        .collect()
});

pub(crate) fn no_assigned_genes(genes: &str) -> bool {
    genes
        .split(GENE_SEPARATORS)
        .all(|gene| matches!(gene.trim(), "" | "."))
}

/// AnnotSV records normally start at the anchor before the affected span.
/// Projected deletions start at the first deleted base. Ends are inclusive.
pub(crate) fn hides_annotsv_span(chrom: &str, start: &str, end: &str, projected: bool) -> bool {
    let (Ok(start), Ok(end)) = (start.trim().parse::<u64>(), end.trim().parse::<u64>()) else {
        return false;
    };
    let Some(start) = start.checked_sub(u64::from(projected)) else {
        return false;
    };
    let chrom = chrom_key(chrom.trim());
    start < end
        && SECONDARY_SPANS.values().any(|gene| {
            chrom.eq_ignore_ascii_case(gene.chrom) && start < gene.end && gene.start <= end
        })
}

/// Raw readouts that can carry unfiltered variants. Managed results still
/// show the filtered findings from these steps.
pub fn raw_result(path: &str) -> bool {
    matches!(
        path.split('/').next(),
        Some(
            "clinvar"
                | "clinical"
                | "slivar"
                | "cpsr"
                | "annotsv"
                | "sv_merged"
                | "exomiser"
                | "couple"
                | "mei"
                | "recheck"
                | "facts"
                | "history"
        )
    )
}

fn has_hidden_gene(value: &Value) -> bool {
    match value {
        Value::Str(gene) => hides(gene),
        Value::Array(genes) => genes.iter().any(has_hidden_gene),
        _ => false,
    }
}

/// Filter other result collections which carry a gene or genes per row.
pub(crate) fn prune_rows(value: &mut Value) {
    match value {
        Value::Object(fields) => {
            fields.retain(|key, value| !hides(key) && !hidden_row(value));
            fields.values_mut().for_each(prune_rows);
        }
        Value::Array(rows) => {
            rows.retain(|row| !hidden_row(row));
            rows.iter_mut().for_each(prune_rows);
        }
        _ => {}
    }
}

fn hidden_row(row: &Value) -> bool {
    let Value::Object(fields) = row else {
        return false;
    };
    ["gene", "genes", "symbol", "gene_name", "locus"]
        .iter()
        .any(|key| fields.get(*key).is_some_and(has_hidden_gene))
}

/// Gene annotations in a clinical or prioritized VCF. Read the CSQ header
/// once and use the same symbol field on every transcript in a record.
#[derive(Default)]
pub struct VcfGenes {
    symbol: Option<usize>,
}

impl VcfGenes {
    /// Read the CSQ header or test a record for a secondary-only gene.
    pub fn hides(&mut self, line: &str) -> bool {
        if line.starts_with("##INFO=<ID=CSQ") {
            self.symbol = line
                .split_once("Format: ")
                .and_then(|(_, format)| format.split('"').next())
                .and_then(|format| format.split('|').position(|name| name == "SYMBOL"));
        }
        if line.starts_with('#') {
            return false;
        }
        let Some(info) = line.split('\t').nth(7) else {
            return false;
        };
        let info = crate::collect::text::info_map(info);
        ["PGP_GENE", "GENEINFO"]
            .iter()
            .any(|tag| info.get(tag).is_some_and(|genes| hides(genes)))
            || self.symbol.is_some_and(|slot| {
                info.get("CSQ").is_some_and(|csq| {
                    csq.split(',')
                        .any(|transcript| transcript.split('|').nth(slot).is_some_and(hides))
                })
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    #[test]
    fn annotsv_span_catalog_covers_every_secondary_only_gene() {
        for gene in SECONDARY_ONLY.iter() {
            let span = &SECONDARY_SPANS[gene];
            assert!(
                span.start > 0 && span.start <= span.end,
                "invalid span for {gene}"
            );
        }
        assert!(!hides_annotsv_span("chr17", "43044800", "43045000", false));
        assert!(hides_annotsv_span("Chr12", "51906907", "51906908", false));
        assert!(!hides_annotsv_span("12", "51923361", "51923362", false));
        assert!(hides_annotsv_span("12", "51900000", "52000000", false));
        assert!(!hides_annotsv_span("Y", "51900000", "52000000", false));
    }

    #[test]
    fn pruning_hides_secondary_gene_names_regardless_of_case() {
        assert!(hides("BRCA1|myh7:1"));
        assert!(!hides("brca1"));

        let mut value = loads(
            r#"{"by_gene":{"mYh7":{"count":1},"brca1":{"count":2}},
                "rows":[{"genes":["CFTR","myh7"]},{"gene":"brca1"}]}"#,
        )
        .unwrap();
        prune_rows(&mut value);
        let expected =
            loads(r#"{"by_gene":{"brca1":{"count":2}},"rows":[{"gene":"brca1"}]}"#).unwrap();
        assert_eq!(value, expected);
    }
}
