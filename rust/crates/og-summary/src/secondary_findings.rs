//! The sample's secondary-findings preference and its reporting scope.
//! CPSR runs panel 0. A gene already on that panel is a primary target.

pub use og_runlog::files::{FIELD, PREFERENCE, filtered, secondary_findings_enabled as enabled};
use pycompat::json::Value;
use std::sync::LazyLock;

pub const REPORT_MARKER: &str = r#"<meta name="owngenome-secondary-findings" content="false">"#;
pub const REPORT_PENDING: &str = "The saved report is hidden until a filtered report is ready.";

const ACMG: &str = include_str!("../../../../assets/acmg_sf.tsv");
const PRIMARY: &str = include_str!("../../../../assets/cpsr_acmg_primary.txt");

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
    genes.split(['|', ',', ';', '&', ' ']).any(|gene| {
        let symbol = gene.split(':').next().unwrap_or_default();
        SECONDARY_ONLY
            .iter()
            .any(|gene| gene.eq_ignore_ascii_case(symbol))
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
