use super::clinvar::text_or_null;
use super::*;
use crate::widgets;
use og_render::sections::{acmg_sf, carrier, clinvar::D, comphet, cpsr, parascopy, smn1, two_hits};

fn sf_rows(summary: &Summary, sf: &Value) -> Read<Vec<acmg_sf::Row>> {
    if !truthy(sf) || truthy(val(sf, "unavailable")) {
        return Ok(Vec::new());
    }
    let consensus = truthy(val(data(summary, "annotsv"), "consensus"));
    acmg_sf::rows(&D::new(sf, "clinical.acmg_sf"), consensus)
}

fn carrier_rows(carrier: &Value) -> impl Iterator<Item = &Value> {
    rows(val(carrier, "carriers"))
        .iter()
        .chain(rows(val(carrier, "hom_or_hemizygous")))
        .chain(rows(val(carrier, "uncertain")))
}

fn two_hit_genes(carrier: &Value) -> impl Iterator<Item = &Value> {
    rows(val(val(carrier, "two_hits"), "genes"))
        .iter()
        .filter(|g| !matches!(val(g, "clinical_assessment"), Value::Object(_)))
        .map(|g| {
            if matches!(g, Value::Str(_)) {
                g
            } else {
                val(g, "gene")
            }
        })
        .filter(|g| matches!(g, Value::Str(_)))
}

fn smn1_pair(summary: &Summary) -> &Value {
    val(data(summary, "paralogs"), "smn1")
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "clinical-filter" => {
            let clinical = summary.section("clinical");
            if clinical.state.ran() {
                let d = clinical.data;
                let bi = val(d, "by_impact");
                out.fact(
                    "Variants after the clinical filter",
                    cell(val(d, "variants")),
                );
                out.fact(
                    "By impact (high / moderate / low)",
                    ["HIGH", "MODERATE", "LOW"]
                        .map(|k| default(bi, k, "0"))
                        .join(" / "),
                );
                out.fact("Genes", cell(val(d, "genes")));
            }
            if og_summary::secondary_findings::filtered(summary.root()) {
                return Ok(out);
            }
            let Some(record) = acmg_sf::selected(summary)? else {
                return Ok(out);
            };
            let sf = record.v;
            out.lines = acmg_sf::apart_lines(&record)?;
            if truthy(val(sf, "unavailable")) {
                out.attention = true;
            } else {
                let rows = sf_rows(summary, sf)?
                    .into_iter()
                    .map(|(gene, variant, kind, rule)| {
                        [gene, variant, kind, rule]
                            .into_iter()
                            .map(|t| cell(&s(&t)))
                            .collect()
                    })
                    .collect();
                out.table(&["Gene", "Variant", "Kind", "Rule"], rows);
                let high = if truthy(val(sf, "high_impact_checked")) {
                    format!(
                        "{}{}",
                        acmg_sf::high_rare(&record)?,
                        acmg_sf::high_apart(&record)?
                    )
                } else {
                    "not checked".into()
                };
                let version = text_or(val(sf, "version"), "ACMG SF");
                out.fact(
                    format!("{version}: ClinVar P/LP in its genes"),
                    list(val(sf, "clinvar_hits")).len().to_string(),
                );
                out.fact("High-impact rare variants in its genes", high);
                out.attention = ["clinvar_hits", "high_impact", "structural", "not_reported"]
                    .iter()
                    .any(|k| truthy(val(sf, k)));
            }
        }
        "cpsr" => {
            let sec = summary.section("cpsr");
            let d = sec.data;
            out.fact(
                "CPSR report",
                if truthy(val(d, "html_report")) {
                    "Ran"
                } else {
                    "No HTML"
                },
            );
            for (k, v) in fields(val(d, "classification")) {
                out.fact(k.replace('_', " "), cell(v));
            }
            let rows = array(d, "plp")?
                .iter()
                .map(|x| {
                    let mut r = row(x, &["gene", "variant", "final"]);
                    r.push(text_or(val(x, "clinvar"), "."));
                    r.push(
                        if truthy(val(x, "low_confidence")) {
                            "low confidence"
                        } else {
                            "."
                        }
                        .into(),
                    );
                    r
                })
                .collect();
            out.table(&["Gene", "Variant", "Final class", "ClinVar", "Call"], rows);
            let dbs = summary.get("databases").unwrap_or(&Value::Null);
            out.lines = cpsr::lines(&D::of(&sec), &D::new(dbs, "databases"))?;
            out.links = vec!["cpsr"];
        }
        "slivar" => {
            let sec = summary.section("slivar");
            let d = sec.data;
            out.facts(
                d,
                &[
                    ("Prioritized variants", "prioritized"),
                    ("Compound-het candidate variants", "compound_het_variants"),
                    ("Compound-het candidate genes", "compound_het_genes"),
                ],
            );
            if get(d, "compound_het_phase").is_some() {
                out.lines = comphet::phase_text(&D::of(&sec))?;
            }
        }
        "exomiser" => {
            let d = summary.section("exomiser").data;
            let terms = array(d, "terms")?
                .iter()
                .map(|t| format!("{} ({})", text(val(t, "label")), text(val(t, "id"))))
                .collect::<Vec<_>>()
                .join(", ");
            out.fact("Symptoms searched", text_or(&s(&terms), "none"));
            let mut hits = Vec::new();
            for g in array(d, "genes")? {
                object_row(g)?;
                let variants = array(g, "variants")?;
                let entries = if variants.is_empty() {
                    &[Value::Null]
                } else {
                    variants
                };
                for v in entries {
                    let mut r = row(g, &["rank", "gene", "moi", "exomiser_score"]);
                    r.push(if truthy(val(v, "hgvs")) {
                        cell(val(v, "hgvs"))
                    } else {
                        cell(val(v, "variant"))
                    });
                    r.extend(row(v, &["genotype", "acmg", "disease"]));
                    hits.push(r);
                }
            }
            out.table(
                &[
                    "Rank",
                    "Gene",
                    "Inheritance",
                    "Score",
                    "Variant",
                    "Genotype",
                    "ACMG",
                    "Disease",
                ],
                hits,
            );
        }
        "carrier-list" => {
            let sec = summary.section("carrier");
            let d = sec.data;
            if truthy(val(d, "unavailable")) {
                out.lines = carrier::lines(&D::of(&sec))?;
                out.attention = true;
            } else {
                let calls = array(d, "carriers")?
                    .iter()
                    .chain(array(d, "hom_or_hemizygous")?)
                    .chain(rows(val(d, "uncertain")));
                let rows: Vec<_> = calls
                    .map(|c| {
                        let mut cells = row(
                            c,
                            &[
                                "gene",
                                "variant",
                                "genotype",
                                "significance",
                                "stars",
                                "inheritance",
                                "condition",
                            ],
                        );
                        let mut result = og_summary::collect::phase::interpretation(c)
                            .map_or_else(|| ".".to_owned(), |(meaning, _)| meaning.to_owned());
                        let notes = two_hits::evidence_notes(&D::new(c, "carrier"))?;
                        if !notes.is_empty() {
                            result.push_str(&format!(" ({notes})"));
                        }
                        cells.push(result);
                        Ok(cells)
                    })
                    .collect::<Read<Vec<_>>>()?;
                out.fact("Genes on the carrier list", cell(val(d, "genes_on_list")));
                out.fact("Carrier findings", array(d, "carriers")?.len().to_string());
                let two = val(d, "two_hits");
                let genes = array(two, "genes")?;
                let genes_text = genes
                    .iter()
                    .map(|g| match g {
                        Value::Str(t) => t.clone(),
                        _ => default(g, "gene", "."),
                    })
                    .collect::<Vec<_>>()
                    .join(", ");
                out.fact(
                    "Genes with deletion and sequence findings",
                    text_or(&s(&genes_text), "none"),
                );
                out.table(
                    &[
                        "Gene",
                        "Variant",
                        "Genotype",
                        "Significance",
                        "Stars",
                        "Inheritance",
                        "Condition",
                        "Interpretation",
                    ],
                    rows,
                );
                let two = D::new(two, "carrier.two_hits");
                out.lines = two_hits::lines(Some(&two))?;
                out.attention = !genes.is_empty() || truthy(val(d, "uncertain"));
            }
        }
        "couple" => {
            let d = summary.section("couple").data;
            out.fact("Partner", cell(val(d, "partner")));
            let shared = array(d, "shared")?;
            let x_linked = array(d, "x_linked")?;
            out.fact("Genes where both carry a change", shared.len().to_string());
            out.fact("X-linked findings", x_linked.len().to_string());
            out.fact(
                "Genes where only one partner carries a change",
                format!(
                    "{}, unless the other partner carries something the screen does not see",
                    default(d, "one_partner", "0")
                ),
            );
            let rows = [("Both carry", shared), ("X-linked", x_linked)]
                .into_iter()
                .flat_map(|(label, items)| {
                    items.iter().map(move |x| {
                        let mut r = vec![label.to_owned()];
                        r.extend(row(
                            x,
                            &["gene", "condition", "risk", "own", "partner_findings"],
                        ));
                        r
                    })
                })
                .collect();
            out.table(
                &[
                    "Result",
                    "Gene",
                    "Condition",
                    "Chance for a child",
                    "This person",
                    "Partner",
                ],
                rows,
            );
        }
        "paralogs" => {
            let parascopy = summary.section("parascopy");
            let pc = data(summary, "parascopy");
            if parascopy.state.ran() {
                out.lines = parascopy::text_lines(&parascopy)?;
                if truthy(val(pc, "smn1_marker")) {
                    out.fact("SMN1 copies", default(val(pc, "smn1"), "text", "."));
                    out.fact(
                        "SMN1 g.27134T>G silent-carrier marker",
                        smn1::marker_state(val(pc, "smn1_marker"))?,
                    );
                }
            }
            let p = data(summary, "paralogs");
            if string(smn1_pair(summary), "agree") == "disagree"
                && let Some(verdict) = smn1::smn1_text(smn1_pair(summary))?
            {
                out.lines.push(format!("SMN1 by both tools: {verdict}"));
            }
            let genes = array(p, "genes")?;
            out.fields_table(
                &["Gene", "Copies", "Status", "Detail"],
                genes,
                &["gene", "copy_number", "status", "detail"],
            );
            out.extra("widget", widgets::copies(genes, pc));
        }
        _ => unreachable!(),
    }
    Ok(out)
}

pub(super) fn clinical_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let selected = acmg_sf::selected(summary);
    let selection_error = selected.as_ref().err();
    let sf_record = selected.as_ref().ok().and_then(Option::as_ref);
    let sf = sf_record.map_or(&Value::Null, |record| record.v);
    let car = data(summary, "carrier");
    let two_hit: BTreeSet<_> = two_hit_genes(car)
        .map(str_val)
        .filter(|g| !g.is_empty())
        .collect();
    let mut sf_list = text_or(val(sf, "version"), "ACMG SF");
    if matches!(val(sf, "high_impact_checked"), Value::Bool(false)) {
        sf_list = format!("{sf_list}; {}", acmg_sf::CLINVAR_ONLY);
    }
    let displayed = || -> Read<_> {
        let Some(sf_record) = sf_record else {
            return Ok(Vec::new());
        };
        let rows = sf_rows(summary, sf)?;
        // No rows means no card to read the marks from (step 23 did not
        // run, or the card is unavailable).
        let counted = if rows.is_empty() {
            Vec::new()
        } else {
            acmg_sf::counted(sf_record)?
        };
        rows.into_iter()
            .zip(counted)
            .map(|(r, counted)| {
                let condition = acmg_sf::listed_condition(sf_record, &r.0)?;
                Ok((acmg_sf::lede(&r.0, condition.as_deref(), counted), r))
            })
            .collect::<Read<Vec<_>>>()
    };
    match selection_error.cloned().map_or_else(displayed, Err) {
        Ok(rows) => {
            for (lede, (gene, variant, genotype, why)) in rows {
                found.push(
                    Finding::new(
                        Level::Act,
                        "clinical-filter",
                        &["sf", &gene, &variant],
                        format!("Secondary finding in {gene}"),
                        lede,
                    )
                    .gene(&s(&gene))
                    .detail(format!(
                        "{gene} {variant} {}",
                        if genotype == "." { "" } else { &genotype }
                    ))
                    .variant(VariantKey::parse(&variant))
                    .event_if_none(EventKey::parse(&variant))
                    .evidence("Variant", &s(&variant))
                    .evidence("Genotype", &s(&genotype))
                    .evidence("Reporting list", &s(&sf_list))
                    .evidence("Why it is reported", &s(&why)),
                );
            }
        }
        Err(err) => found.push(unreadable(
            "clinical-filter",
            Level::Act,
            found.len(),
            error_kind(&err),
        )),
    }
    for row in rows(val(sf, "not_reported")) {
        if let Some((meaning, _)) = og_summary::collect::phase::interpretation(row) {
            let gene = val(row, "gene");
            let g = text_or_null(gene);
            let variant = text_or_null(val(row, "variant"));
            found.push(
                Finding::new(
                    Level::Review,
                    "clinical-filter",
                    &["sf-apart", &g, &variant],
                    format!("{g}: {meaning}"),
                    format!("{g} {variant}: {meaning}."),
                )
                .gene(gene)
                .variant(VariantKey::parse(&variant))
                .event_if_none(EventKey::parse(&variant))
                .evidence("Variant", &s(&variant))
                .evidence("Evidence gaps", val(row, "evidence_notes")),
            );
        }
    }
    for x in rows(val(data(summary, "cpsr"), "plp")) {
        add_row(found, "cpsr", Level::Act, || {
            object_row(x)?;
            let gene = val(x, "gene");
            let variant = val(x, "variant");
            Ok(Some(Finding::new(Level::Act, "cpsr", &["cpsr", &text_or_null(gene), &text_or_null(variant)],
                format!("Cancer predisposition ({})", text(gene)),
                format!("CPSR grades this change in {} as {}: it can raise the risk of some cancers. It is not a diagnosis of cancer.",
                    text(gene), text(val(x, "final")))).gene(gene)
                .variant(VariantKey::parse(&text_or_null(variant)))
                .detail(format!("{} {}", text(gene), text(variant)))
                .evidence_fields(x, &[("Class", "final"), ("ClinVar", "clinvar")])
                .evidence("Call", &if truthy(val(x, "low_confidence")) { s("low confidence") } else { Value::Null })))
        });
    }
    for gene in two_hit {
        // The alleles the carrier list reads in the gene: their ClinVar rows
        // are these two hits, not findings of their own.
        let alleles = carrier_rows(car)
            .filter(|c| str_val(val(c, "gene")) == gene)
            .chain(
                rows(val(val(car, "two_hits"), "genes"))
                    .iter()
                    .filter(|g| str_val(val(g, "gene")) == gene),
            )
            .filter_map(|c| VariantKey::parse(&text_or_null(val(c, "variant"))))
            .collect();
        found.push(
            Finding::new(
                Level::Act,
                "carrier-list",
                &["two-hits", gene],
                format!("Two changes in {gene}"),
                format!("{gene}: {}.", og_summary::collect::phase::UNPHASED),
            )
            .gene(&s(gene))
            .absorbs(alleles),
        );
    }
}

fn is_dominant_carrier_only(c: &Value) -> bool {
    let gt = text_or(val(c, "genotype"), "");
    if matches!(gt.as_str(), "hom" | "hemizygous") {
        return false;
    }
    if og_summary::collect::phase::interpretation(c).is_some() {
        return false;
    }
    let pair = text_or(val(c, "pair"), "");
    if pair == "two hits" || pair.starts_with("possible two hits") {
        return false;
    }
    matches!(str_val(val(c, "dominant")), "AD" | "SD")
}

/// A gene whose X-linked condition is dominant, by the list's dominant
/// column or its inheritance column: one changed copy can cause signs.
fn is_x_dominant(c: &Value) -> bool {
    str_val(val(c, "dominant")) == "XLD" || str_val(val(c, "inheritance")) == "XLD"
}

pub(super) fn family_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let car = data(summary, "carrier");
    let paired: Vec<_> = two_hit_genes(car).collect();
    for c in carrier_rows(car) {
        add_row(found, "carrier-list", Level::Act, || {
            object_row(c)?;
            let gene = val(c, "gene");
            if paired.contains(&gene) {
                return Ok(None);
            }
            let g = text(gene);
            let variant = val(c, "variant");
            let gt = text_or(val(c, "genotype"), "");
            let condition = val(c, "condition");
            let key = ["carrier", &text_or_null(gene), &text_or_null(variant)];
            let evidence = [
                ("Significance", "significance"),
                ("Stars", "stars"),
                ("Inheritance", "inheritance"),
            ];
            let result = og_summary::collect::phase::interpretation(c);
            let name = text_or(condition, &g);
            let (level, title, lede) = if let Some((meaning, _)) = &result {
                let level = if *meaning == og_summary::collect::phase::TWO {
                    Level::Act
                } else {
                    Level::Review
                };
                (
                    level,
                    format!("{g}: {meaning}"),
                    format!("{name}: {meaning}."),
                )
            } else {
                let of = || {
                    format!(
                        "a gene of {} ({})",
                        text_or(condition, "a condition on the carrier list"),
                        text_or(val(c, "inheritance"), "inheritance not given")
                    )
                };
                if matches!(gt.as_str(), "hom" | "hemizygous") {
                    let (title, copies) = if gt == "hom" {
                        ("two changed copies", "two changed copies")
                    } else {
                        ("the only copy changed", "no unchanged copy")
                    };
                    (
                        Level::Act,
                        format!("{name}: {title}"),
                        format!(
                            "This genome has {copies} of {g}, {}. That is not the pattern of a carrier: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else if names_dominant_condition(val(c, "clinvar_condition")) {
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. ClinVar also names a dominant or semidominant condition for this change, where one changed copy can be enough to cause signs, so this is not read as a carrier result: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else if is_x_dominant(c) {
                    (
                        Level::Review,
                        format!("{name}: one changed copy"),
                        format!(
                            "This genome has one changed copy of {g}, {}. In an X-linked dominant condition one changed copy can be enough to cause signs, so this is not read as a carrier result: a doctor or genetic counsellor reads it.",
                            of()
                        ),
                    )
                } else {
                    (
                        Level::Carrier,
                        format!("{name} carrier"),
                        format!("This sample has a heterozygous carrier finding in {g}."),
                    )
                }
            };
            let finding = Finding::new(level, "carrier-list", &key, title, lede)
                .detail(format!("{g} {} {gt}", text_or(variant, "")))
                .evidence("Genotype", &s(&gt));
            let call = if truthy(val(c, "low_confidence")) {
                s("low confidence: check the reads")
            } else {
                Value::Null
            };
            let dom = str_val(val(c, "dominant"));
            let dom_carrier_only = is_dominant_carrier_only(c);
            let ctx = {
                let cond = text_or(condition, &g);
                let inh = text_or(val(c, "inheritance"), "inheritance not given");
                if matches!(dom, "AD" | "SD" | "XLD") {
                    format!("{cond} ({inh}; dominant {dom})")
                } else {
                    format!("{cond} ({inh})")
                }
            };
            let meaning = result.as_ref().map_or(Value::Null, |(word, _)| s(word));
            let witness = result.map_or(Value::Null, |(_, keys)| {
                if keys.is_empty() {
                    Value::Null
                } else {
                    s(&keys.join(" and "))
                }
            });
            Ok(Some(
                finding
                    .gene(gene)
                    .variant(VariantKey::parse(&text_or_null(variant)))
                    .merge_only(dom_carrier_only)
                    .carrier_context(ctx)
                    .dominant_condition(val(c, "clinvar_condition"))
                    .evidence_fields(c, &evidence)
                    .evidence("ClinVar condition", val(c, "clinvar_condition"))
                    .evidence("Call", &call)
                    .evidence("Evidence gaps", val(c, "evidence_notes"))
                    .evidence("Interpretation", &meaning)
                    .evidence("Supporting variants", &witness),
            ))
        });
    }
    let cp = data(summary, "couple");
    for key in ["shared", "x_linked"] {
        for x in rows(val(cp, key)) {
            add_row(found, "couple", Level::Review, || {
                object_row(x)?;
                let gene = val(x, "gene");
                let g = text(gene);
                let label = if key == "shared" {
                    format!("Both partners carry {g}")
                } else {
                    format!("X-linked finding in {g}")
                };
                Ok(Some(
                    Finding::new(
                        Level::Carrier,
                        "couple",
                        &["couple", key, &text_or_null(gene)],
                        label,
                        format!(
                            "{}: {} for each pregnancy, with {}.",
                            text_or(val(x, "condition"), &g),
                            text_or(val(x, "risk"), "see the couple screen"),
                            text(val(cp, "partner"))
                        ),
                    )
                    .gene(gene)
                    .evidence("Chance for a child", val(x, "risk"))
                    .evidence("Partner", val(cp, "partner")),
                ))
            });
        }
    }
    add_row(found, "paralogs", Level::Review, || {
        let pair = smn1_pair(summary);
        if string(pair, "agree") == "disagree" && smn1::smn1_text(pair)?.is_some() {
            return Ok(None);
        }
        let mut called = None;
        for g in array(data(summary, "paralogs"), "genes")? {
            object_row(g)?;
            if string(g, "gene") == "SMN1" && string(g, "status") == "called" && called.is_none() {
                called = Some(val(g, "copy_number"));
            }
        }
        let (one, by) = if let Some(cn) = called {
            (text(cn) == "1", "Paraphase")
        } else {
            (
                num(Some(val(val(data(summary, "parascopy"), "smn1"), "cn"))) == Some(1.0),
                "Parascopy",
            )
        };
        Ok(one.then(|| Finding::new(Level::Carrier, "paralogs", &["smn1"], "Spinal muscular atrophy carrier (SMN1)",
            "One copy of SMN1 where most people have two: a carrier of spinal muscular atrophy, not affected.")
            .gene(&s("SMN1")).evidence("SMN1 copies", &s("1")).evidence("Called by", &s(by))))
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(sections: &str) -> Summary {
        Summary::parse(&format!(r#"{{"sections": {{{sections}}}}}"#)).unwrap()
    }

    /// The evidence of a finding as "label: value" lines.
    fn evidence_of(f: &Finding) -> Vec<String> {
        f.evidence
            .iter()
            .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
            .collect()
    }

    /// A ClinVar hit in BRCA1 on the SF card: one ClinVar P/LP hit whose
    /// condition step 6 copied, so it carries the disease ACMG lists.
    const BRCA1: &str = r#""clinical": {"state": "ok", "data": {"variants": 1, "acmg_sf": {
        "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact": [], "high_impact_checked": true,
        "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43045712 G>A", "genotype": "het",
          "significance": "Pathogenic", "stars": 3, "low_confidence": false,
          "clinvar_condition": "Hereditary breast ovarian cancer syndrome", "clinvar_condition_ids": [],
          "acmg_phenotype": "hereditary breast and ovarian cancer", "condition_not_acmg": false,
          "rule": "All P and LP", "rule_note": null, "severity": null}]}}}"#;

    /// The SF finding opens in plain words: the gene is one doctors report
    /// even unasked, the disease it is listed for, and that this is no
    /// diagnosis. The list's name and the ClinVar class stay in the
    /// evidence rows.
    #[test]
    fn the_sf_finding_says_why_in_plain_words() {
        let mut found = Vec::new();
        clinical_findings(&parse(BRCA1), &mut found);
        let f = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the SF finding");
        assert!(
            f.text.contains("hereditary breast and ovarian cancer"),
            "{}",
            f.text
        );
        assert!(f.text.contains("not a diagnosis"), "{}", f.text);
        assert!(f.text.contains("certified laboratory"), "{}", f.text);
        assert!(!f.text.contains("ACMG"), "{}", f.text);
        let ev = evidence_of(f);
        assert!(
            ev.contains(&"Reporting list: ACMG SF v3.3".to_owned()),
            "{ev:?}"
        );
        assert!(
            ev.iter().any(|e| e.starts_with(
                "Why it is reported: ClinVar Pathogenic; \
                ClinVar condition: Hereditary breast ovarian cancer syndrome"
            )),
            "{ev:?}"
        );
    }

    /// A carrier row below the call floor, and two heterozygous hits of one
    /// recessive gene, show the mark and the pair on the carrier finding; a
    /// row with neither gains no evidence line.
    #[test]
    fn a_carrier_finding_shows_its_call_and_its_pair() {
        let summary = parse(
            r#""carrier": {"state": "ok", "data": {"genes_on_list": 3, "set_aside": [], "hom_or_hemizygous": [],
              "carriers": [
                {"gene": "GENE1", "variant": "chr1:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition one", "low_confidence": true},
                {"gene": "GENE2", "variant": "chr2:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition two", "low_confidence": false,
                 "pair": "possible two hits", "phase": "phase unknown"},
                {"gene": "GENE3", "variant": "chr3:100 C>T", "genotype": "het", "significance": "Pathogenic",
                 "stars": 2, "inheritance": "AR", "condition": "Condition three", "low_confidence": false}]}}"#,
        );
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        let ev = |gene: &str| {
            evidence_of(
                found
                    .iter()
                    .find(|f| f.gene == s(gene))
                    .expect("the carrier finding"),
            )
        };
        assert!(ev("GENE1").contains(&"Call: low confidence: check the reads".to_owned()));
        assert!(
            ev("GENE2")
                .iter()
                .any(|e| e.contains(og_summary::collect::phase::UNPHASED))
        );
        assert!(
            !ev("GENE3")
                .iter()
                .any(|e| e.starts_with("Call") || e.starts_with("Second hit")),
            "{:?}",
            ev("GENE3")
        );
    }
    /// Carrier rows of one recessive gene, as the carrier list writes them:
    /// `pair` and `phase` given as `(pair, phase)`, either one `None`.
    fn carriers(rows: &[(&str, Option<&str>, Option<&str>)]) -> Summary {
        let rows: Vec<String> = rows
            .iter()
            .enumerate()
            .map(|(i, (gene, pair, phase))| {
                let opt = |k: &str, v: &Option<&str>| match v {
                    Some(v) => format!(r#", "{k}": "{v}""#),
                    None => String::new(),
                };
                format!(
                    r#"{{"gene": "{gene}", "variant": "chr1:{} C>T", "genotype": "het",
                     "significance": "Pathogenic", "stars": 2, "inheritance": "AR",
                     "condition": "Condition of {gene}", "low_confidence": false{}{}}}"#,
                    100 + i,
                    opt("pair", pair),
                    opt("phase", phase)
                )
            })
            .collect();
        parse(&format!(
            r#""carrier": {{"state": "ok", "data": {{"genes_on_list": 3, "set_aside": [],
              "hom_or_hemizygous": [], "carriers": [{}]}}}}"#,
            rows.join(", ")
        ))
    }

    /// Two hits that read-backed phase puts on different copies are no
    /// carrier finding: the row opens with both copies hit, at the level
    /// of a homozygous row. Two hits on one copy (cis) stay a carrier.
    #[test]
    fn a_cached_trans_label_remains_provisional() {
        let trans = "in trans: read-backed phase puts them on different copies (phase set 77)";
        let cis = "two heterozygous variants in cis: read-backed phase puts them on the same copy \
                   (phase set 9), so one copy is hit";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                ("ATP7B", Some("two hits"), Some(trans)),
                ("ATP7B", Some("two hits"), Some(trans)),
                ("CFTR", None, Some(cis)),
                ("CFTR", None, Some(cis)),
            ]),
            &mut found,
        );
        let pair: Vec<_> = found.iter().filter(|f| f.gene == s("ATP7B")).collect();
        assert_eq!(pair.len(), 2);
        for finding in pair {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(finding.text.contains(og_summary::collect::phase::UNPHASED));
            assert!(!finding.text.contains("both copies are hit"));
        }
    }

    /// Two hits whose phase is unknown may sit on one copy: the row says
    /// so, never "not affected" and never "both copies are hit", and asks
    /// for a review. A pair that needs a low-confidence call says to
    /// confirm it.
    #[test]
    fn an_unphased_pair_may_sit_on_one_copy() {
        let unknown = "phase unknown: no read-backed phase links the variants, so they may sit \
                       on the same copy (cis)";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                ("MUTYH", Some("possible two hits"), Some(unknown)),
                ("MUTYH", Some("possible two hits"), Some(unknown)),
                (
                    "GAA",
                    Some("possible two hits (low-confidence call)"),
                    Some(unknown),
                ),
                (
                    "GAA",
                    Some("possible two hits (low-confidence call)"),
                    Some(unknown),
                ),
            ]),
            &mut found,
        );
        let pairs: Vec<_> = found
            .iter()
            .filter(|f| f.gene == s("MUTYH") || f.gene == s("GAA"))
            .collect();
        assert_eq!(pairs.len(), 4);
        for finding in &found {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(
                finding.text.contains(og_summary::collect::phase::UNPHASED),
                "{}",
                finding.text
            );
        }
    }

    /// A ClinVar hit with a low-confidence call, and a HIGH-impact row the
    /// card lists apart (a weak call, a call with no GQ, DP or AD, unknown
    /// frequency), are not said to be counted by the gene's rule; a sound
    /// call is.
    #[test]
    fn an_sf_row_listed_apart_is_not_said_to_count() {
        let row = |gene: &str, marks: &str| {
            format!(
                r#"{{"gene": "{gene}", "variant": "chr2:100 C>T", "genotype": "het",
                 "consequence": "stop_gained", "transcript": "MANE", "frequency": "rare",
                 "rule": "All P and LP", "rule_note": null, "severity": null{marks}}}"#
            )
        };
        let high = [
            row(
                "MSH2",
                r#", "weak_call": true, "call_note": "alt reads 0.07""#,
            ),
            row("MYBPC3", r#", "call_unverified": true"#),
            row("PKP2", r#", "frequency_unknown": true"#),
            row("MLH1", ""),
        ]
        .join(", ");
        let summary = parse(&format!(
            r#""clinical": {{"state": "ok", "data": {{"variants": 4, "acmg_sf": {{
                "version": "ACMG SF v3.3", "genes_on_list": 84, "clinvar_hits": [
                  {{"gene": "BRCA2", "variant": "chr13:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": true}},
                  {{"gene": "BRCA1", "variant": "chr17:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false}}],
                "high_impact": [{high}], "high_impact_checked": true}}}}}}"#
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let text = |gene: &str| {
            found
                .iter()
                .find(|f| f.title == format!("Secondary finding in {gene}"))
                .map(|f| f.text.clone())
                .expect("the SF finding")
        };
        for gene in ["BRCA2", "MSH2", "MYBPC3", "PKP2"] {
            let t = text(gene);
            assert!(!t.contains("reporting rule counts"), "{gene}: {t}");
            assert!(t.contains("needs checking first"), "{gene}: {t}");
        }
        for gene in ["BRCA1", "MLH1"] {
            assert!(
                text(gene).contains("the gene's reporting rule counts"),
                "{gene}"
            );
        }
    }
    /// A pair whose trans proof needs a low-confidence call does have a
    /// phase: the row says so, asks to confirm the call, and never claims
    /// that no phase links the two or that both copies are hit.
    #[test]
    fn a_trans_pair_through_a_weak_call_asks_to_confirm_it() {
        let phase = "a call below the call floor (low confidence) is one of them, so confirm it \
                     first; in trans: read-backed phase puts them on different copies (phase set 5)";
        let mut found = Vec::new();
        family_findings(
            &carriers(&[
                (
                    "RPE65",
                    Some("possible two hits (low-confidence call)"),
                    Some(phase),
                ),
                (
                    "RPE65",
                    Some("possible two hits (low-confidence call)"),
                    Some(phase),
                ),
            ]),
            &mut found,
        );
        let pair: Vec<_> = found.iter().filter(|f| f.gene == s("RPE65")).collect();
        assert_eq!(pair.len(), 2);
        for finding in &found {
            assert!(finding.level == Level::Review, "{}", finding.title);
            assert!(
                finding.text.contains(og_summary::collect::phase::UNPHASED),
                "{}",
                finding.text
            );
            assert!(!finding.text.contains("both copies are hit"));
        }
    }
    /// A run whose step 23 wrote no card shows the step 6 card's findings,
    /// as both reports do: a pathogenic BRCA1 hit is a secondary finding,
    /// not only a carrier row.
    #[test]
    fn a_step6_card_gives_the_secondary_findings_without_step_23() {
        let summary = parse(
            r#""clinical": {"state": "missing"},
               "acmg_sf": {"state": "ok", "data": {"version": "ACMG SF v3.3", "genes_on_list": 84,
                 "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
                   {"gene": "BRCA1", "variant": "chr17:100 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false}]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let f = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the SF finding");
        assert!(f.level == Level::Act);
        assert!(f.text.contains("reporting rule counts"), "{}", f.text);
        assert_eq!(
            f.key,
            Some(Key::Allele(VariantKey::parse("17:100 C>T").unwrap()))
        );
    }
    /// No SF card, or a card with no rows (unavailable), adds no finding:
    /// in particular not "A row of this section could not be read".
    #[test]
    fn no_sf_card_or_an_unavailable_one_adds_no_finding() {
        for clinical in [
            r#""clinical": {"state": "ok", "data": {"variants": 4}}"#,
            r#""clinical": {"state": "ok", "data": {"acmg_sf": {"unavailable": "no VEP output"}}}"#,
        ] {
            let mut found = Vec::new();
            clinical_findings(&parse(clinical), &mut found);
            assert!(found.is_empty(), "{clinical}");
        }
    }
}
