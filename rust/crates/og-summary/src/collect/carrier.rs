//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::acmg::{same_allele, words};
use super::assets::carrier_genes;
use super::clinvar::{
    Floor, Hit, HitRecords, VarKey, condition_fields, names_dominant_condition, obj, opt_int,
};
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
    unverified: bool,
    item: IndexMap<String, Value>,
}

/// An explicit panel condition or a recognized name for that gene's condition.
pub fn matches_condition(gene: &str, panel: &str, label: &str) -> bool {
    let name = words(label);
    if name.is_empty() {
        return false;
    }
    let explicit = panel.split_once("; and ").map_or(panel, |(names, _)| names);
    explicit
        .split(';')
        .any(|condition| words(condition) == name)
        || match gene {
            "GJB2" => is_dfnb1a(&name) || name == "autosomal recessive gjb2 related disorders",
            "DMD" => matches!(
                name.as_str(),
                "duchenne muscular dystrophy" | "becker muscular dystrophy" | "dystrophinopathy"
            ),
            "HBB" => matches!(
                name.as_str(),
                "sickle cell disease"
                    | "sickle cell anemia"
                    | "sickle cell anaemia"
                    | "sickle cell trait"
                    | "hb ss disease"
                    | "hbs disease"
                    | "hemoglobin s disease"
                    | "beta thalassemia"
                    | "beta thalassemia trait"
                    | "beta thalassemia major"
                    | "beta thalassemia intermedia"
            ),
            _ => false,
        }
}

/// Specific names for the same GJB2 recessive condition, after normalization.
pub(super) fn is_dfnb1a(name: &str) -> bool {
    matches!(
        name,
        "dfnb1a"
            | "autosomal recessive nonsyndromic hearing loss 1a"
            | "deafness autosomal recessive 1a"
            | "nonsyndromic hearing loss recessive dfnb1a"
    )
}

/// Canonical name used to compare two condition labels for one gene.
pub fn condition_key(gene: &str, label: &str) -> String {
    let name = words(label);
    if gene == "GJB2" && is_dfnb1a(&name) {
        "dfnb1a".to_owned()
    } else if gene == "HBB" && name == "sickle cell anaemia" {
        "sickle cell anemia".to_owned()
    } else {
        name
    }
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
                if let Some(reason) = row.call_evidence {
                    item.insert("call_evidence".into(), Value::Str(reason.to_owned()));
                }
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
                let conditions = row.conditions.as_deref().unwrap_or_default();
                let dominant = x.inheritance == "AR"
                    && conditions.iter().any(|c| names_dominant_condition(&c.name));
                groups.entry(g.to_owned()).or_default().push(items.len());
                items.push(Raw {
                    key: key.clone(),
                    gt: gt.clone(),
                    ad: gt_field(r, "AD"),
                    gq: row.gq,
                    dp: row.dp,
                    disease: Disease::of(g, conditions, |condition| {
                        !dominant
                            && (matches_condition(g, &x.condition, &condition.name)
                                || phenotypes.get(g).is_some_and(|p| p.matches(condition)))
                    }),
                    aside: sev.is_some(),
                    unverified: row.call_evidence.is_some(),
                    item,
                });
            }
        }
        let (evidence, read, unread) = locus_records(deletions);
        let combined = phase::CombinedAlleles::from_hits(recs);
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
                        excluded: raw.aside || raw.unverified,
                        specific: false,
                        predicted: false,
                    }
                })
                .collect();
            let rule = if gene == "ABCD1" {
                Rule::Hemizygous
            } else if genes[gene].inheritance == "AR" {
                Rule::Recessive
            } else {
                Rule::Single
            };
            let mut result = phase::evaluate(gene, &calls, &evidence, context, rule, &combined);
            let held_alternates: Vec<_> = indexes
                .iter()
                .map(|&i| &items[i])
                .filter(|raw| {
                    raw.unverified && !raw.aside && !raw.disease.mismatch && phase::has_alt(&raw.gt)
                })
                .map(|raw| &raw.key)
                .collect();
            for (call, row) in calls.iter().zip(&mut result.rows) {
                if !call.excluded
                    && !call.disease.mismatch
                    && row.genotype == Genotype::Het
                    && matches!(row.decision, None | Some(Decision::Unphased(_)))
                    && held_alternates.iter().any(|key| {
                        !same_allele(key, call.key) && !combined.shares_call_sequence(key, call.key)
                    })
                {
                    // A distinct held allele needs confirmation before this can be called carrier-only.
                    row.decision = Some(Decision::Unclear);
                }
            }
            rows.extend(indexes.iter().copied().zip(result.rows));
        }
        rows.sort_by_key(|(i, _)| *i);
        let (mut carriers, mut both, mut set_aside, mut uncertain) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (raw, (_, mut row)) in items.into_iter().zip(rows) {
            if !raw.aside
                && row.genotype == Genotype::Het
                && context.verified_one_copy_x_het(&raw.key)
            {
                row.genotype = Genotype::Unknown;
                row.decision = Some(Decision::Unclear);
            }
            let mut item = raw.item;
            item.insert("genotype".into(), Value::Str(row.genotype.word().into()));
            item.insert("zygosity".into(), Value::Str(row.genotype.word().into()));
            if !raw.unverified {
                row.record(&mut item);
            }
            let mismatch = raw.disease.mismatch && row.genotype != Genotype::Reference;
            if mismatch {
                item.insert("carrier_condition_mismatch".into(), Value::Bool(true));
            }
            let item = Value::Object(item);
            if raw.aside {
                set_aside.push(item);
            } else if mismatch
                || raw.unverified
                || row.decision == Some(Decision::Unclear)
                || row.genotype == Genotype::Unknown
            {
                uncertain.push(item);
            } else {
                match row.genotype {
                    Genotype::Hom | Genotype::Hemi => both.push(item),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

    #[test]
    fn gjb2_recessive_alias_passes_a_read_backed_trans_assessment() {
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let dir = Dir::new("gjb2-alias-phase");
        let phase = dir.put(
            "phase.tsv",
            format!(
                "{}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tGENE\tCIS_READS\tTRANS_READS\tPHASE\nS\tchr13\t20189400\tA\tT\t20189500\tG\tA\tGJB2\t0\t12\ttrans\n",
                og_bam::comphet::PROVENANCE_COLUMN,
            ),
        );
        let mut context = Context::production(assets);
        context.source = phase::SourceSites::Supplied;
        context.load_phase(&phase, "S", "phase.tsv").unwrap();
        let hits = Ok((
            Floor::default(),
            [
                ("20189400", "A", "T", "DFNB1A"),
                ("20189500", "G", "A", "Deafness,_autosomal_recessive_1A"),
            ]
                .map(|(pos, reference, alternate, label)| {
                    let info = format!(
                        "GENEINFO=GJB2:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNDN={label}"
                    );
                    [
                        "chr13",
                        pos,
                        ".",
                        reference,
                        alternate,
                        ".",
                        "PASS",
                        &info,
                        "GT:GQ:DP:AD",
                        "0/1:60:30:15,15",
                    ]
                    .map(str::to_owned)
                    .to_vec()
                })
                .to_vec(),
        ));
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            step35: Ok(None),
        };
        let result = Carrier::read_with_context(assets, &hits, &deletions, &context)
            .unwrap()
            .to_json();
        let Value::Object(fields) = &result else {
            panic!("{result:?}");
        };
        let Some(Value::Array(rows)) = fields.get("carriers") else {
            panic!("{result:?}");
        };
        assert_eq!(rows.len(), 2, "{result:?}");
        for row in rows {
            assert!(
                matches!(phase::interpretation(row), Some((phase::TWO, witness))
                if witness == ["chr13:20189400 A>T", "chr13:20189500 G>A"]),
                "{row:?}"
            );
        }
    }
}
