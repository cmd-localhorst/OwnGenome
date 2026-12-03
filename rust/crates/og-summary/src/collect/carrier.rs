//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::assets::carrier_genes;
use super::clinvar::{Floor, Hit, HitRecords, VarKey, condition_fields, obj, opt_int};
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, locus_records};
use indexmap::IndexMap;
use pycompat::json::Value;

/// The section's data: the list, or why it could not be made.
#[derive(Debug, Clone, PartialEq)]
pub struct Carrier(pub Value);

struct Raw {
    key: VarKey,
    gt: String,
    ad: Option<String>,
    gq: Option<i128>,
    dp: Option<i128>,
    disease: Disease,
    aside: bool,
    item: IndexMap<String, Value>,
}

impl Carrier {
    /// `carrier_list_or_note`. An `Err` is the collector's note (a hit
    /// whose POS is no integer).
    pub fn read(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
    ) -> Result<Carrier, String> {
        Self::read_with_context(assets, hits, deletions, &Context::default())
    }

    pub(super) fn read_with_context(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
        context: &Context,
    ) -> Result<Carrier, String> {
        let unavailable = |e: String| Carrier(obj([("unavailable", Value::Str(e))]));
        let genes = match carrier_genes(assets) {
            Ok(g) => g,
            Err(e) => return Ok(unavailable(e)),
        };
        // The hits file's own call floor (`##PGP_CALL_FLOOR`), as the
        // ClinVar section judges the same rows.
        let (floor, recs): (Floor, _) = match hits {
            Ok((f, r)) => (*f, r),
            Err(e) => return Ok(unavailable(e.clone())),
        };
        let phenotypes = super::acmg::phenotypes(assets).unwrap_or_default();
        let mut items = Vec::new();
        let mut groups: IndexMap<String, Vec<usize>> = IndexMap::new();
        for r in recs {
            let row = Hit::parse(r, floor)?;
            let gt = text::gt_of(r).to_owned();
            let key = row.key();
            for g in row.gene.split(',') {
                let Some(x) = genes.get(g) else { continue };
                let mut item = IndexMap::new();
                item.insert("gene".into(), Value::Str(g.to_owned()));
                item.insert("variant".into(), Value::Str(row.variant()));
                item.insert("significance".into(), Value::Str(row.significance.clone()));
                item.insert("stars".into(), Value::Int(row.stars.into()));
                item.insert("gq".into(), opt_int(row.gq));
                item.insert("dp".into(), opt_int(row.dp));
                item.insert("low_confidence".into(), Value::Bool(row.low_confidence));
                item.insert("inheritance".into(), Value::Str(x.inheritance.clone()));
                item.insert("condition".into(), Value::Str(x.condition.clone()));
                if let Some(dom) = &x.dominant {
                    item.insert("dominant".into(), Value::Str(dom.clone()));
                }
                // The list's condition is the gene's; ClinVar's is the
                // allele's, which can be another disease of the same gene.
                if let Some(c) = &row.conditions {
                    for (k, v) in condition_fields(c) {
                        item.insert(k.into(), v);
                    }
                    if let Some(p) = phenotypes.get(g) {
                        item.insert(
                            "condition_not_acmg".into(),
                            Value::Bool(p.other_disease(g, c)),
                        );
                    }
                }
                if row.combined_allele != "." {
                    item.insert(
                        "combined_allele".into(),
                        Value::Str(row.combined_allele.clone()),
                    );
                }
                let sev = x.severity.get(&key);
                if let Some(s) = sev {
                    item.insert(
                        "kind".into(),
                        s.kind.clone().map_or(Value::Null, Value::Str),
                    );
                    item.insert("name".into(), Value::Str(s.name.clone()));
                }
                groups.entry(g.to_owned()).or_default().push(items.len());
                items.push(Raw {
                    key: key.clone(),
                    gt: gt.clone(),
                    ad: gt_field(r, "AD"),
                    gq: row.gq,
                    dp: row.dp,
                    disease: Disease::of(
                        g,
                        row.conditions.as_deref().unwrap_or_default(),
                        |condition| {
                            super::acmg::words(&condition.name) == super::acmg::words(&x.condition)
                                || phenotypes.get(g).is_some_and(|p| p.matches(condition))
                        },
                    ),
                    aside: sev.is_some(),
                    item,
                });
            }
        }
        let (evidence, read, unread) = locus_records(deletions);
        let mut rows = Vec::new();
        for (gene, indexes) in &groups {
            let calls: Vec<_> = indexes
                .iter()
                .map(|&i| {
                    let raw = &items[i];
                    Call {
                        key: &raw.key,
                        gt: &raw.gt,
                        quality: Quality {
                            gq: raw.gq,
                            dp: raw.dp,
                            ad: raw.ad.as_deref(),
                            floor,
                            flagged: false,
                        },
                        disease: &raw.disease,
                        excluded: raw.aside,
                        specific: false,
                        predicted: false,
                    }
                })
                .collect();
            let rule = if genes[gene].inheritance == "AR" {
                Rule::Recessive
            } else {
                Rule::Single
            };
            let result = phase::evaluate(gene, &calls, &evidence, context, rule);
            rows.extend(indexes.iter().copied().zip(result.rows));
        }
        rows.sort_by_key(|(i, _)| *i);
        let (mut carriers, mut both, mut set_aside, mut uncertain) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (raw, (_, row)) in items.into_iter().zip(rows) {
            let mut item = raw.item;
            item.insert("genotype".into(), Value::Str(row.genotype.word().into()));
            item.insert("zygosity".into(), Value::Str(row.genotype.word().into()));
            row.record(&mut item);
            let item = Value::Object(item);
            if raw.aside {
                set_aside.push(item);
            } else if row.decision == Some(Decision::Unclear) || row.genotype == Genotype::Unknown {
                uncertain.push(item);
            } else {
                match row.genotype {
                    Genotype::Hom => both.push(item),
                    Genotype::Het => carriers.push(item),
                    Genotype::Unknown | Genotype::Reference => {}
                }
            }
        }
        let strs = |v: Vec<String>| Value::Array(v.into_iter().map(Value::Str).collect());
        let mut card = obj([
            ("genes_on_list", Value::Int(genes.len() as i128)),
            ("list", Value::Str("assets/carrier_genes.tsv".into())),
            ("carriers", Value::Array(carriers)),
            ("hom_or_hemizygous", Value::Array(both)),
            ("set_aside", Value::Array(set_aside)),
            (
                "two_hits",
                obj([
                    ("genes", Value::Array(Vec::new())),
                    ("deletions_read", strs(read)),
                    ("deletions_not_read", strs(unread)),
                ]),
            ),
        ]);
        if !uncertain.is_empty()
            && let Value::Object(fields) = &mut card
        {
            fields.insert("uncertain".into(), Value::Array(uncertain));
        }
        Ok(Carrier(card))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}
