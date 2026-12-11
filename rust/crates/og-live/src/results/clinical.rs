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

const COUPLE_RERUN: &str = "Rerun step 39 for a condition-specific assessment.";

fn current_couple_assessment(row: &Value) -> bool {
    matches!(string(row, "genotype_model"), "." | "ar_het_cross")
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
                let (clinvar, suffix) = acmg_sf::clinvar_count(&record)?;
                out.fact(
                    format!("{version}: ClinVar P/LP in its genes"),
                    format!("{clinvar}{suffix}"),
                );
                out.fact("Rare HIGH-impact predictions for review", high);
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
                        let held = str_val(val(c, "call_evidence"));
                        let meaning = carrier_interpretation(c).map(|(meaning, _)| meaning);
                        let mut result = match (meaning, held) {
                            (Some(meaning), "") => meaning.to_owned(),
                            (None, "") => ".".to_owned(),
                            (Some(meaning), held)
                                if meaning.trim_end_matches('.') != held.trim_end_matches('.') =>
                            {
                                format!("{}. {held}", meaning.trim_end_matches('.'))
                            }
                            (_, held) => held.to_owned(),
                        };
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
            out.fact("Shared-gene findings", shared.len().to_string());
            out.fact("X-linked findings", x_linked.len().to_string());
            out.fact(
                "Genes with findings in one partner",
                default(d, "one_partner", "0"),
            );
            let rows = [("Both have findings", shared), ("X-linked", x_linked)]
                .into_iter()
                .flat_map(|(label, items)| {
                    items.iter().map(move |x| {
                        let current = current_couple_assessment(x);
                        vec![
                            label.to_owned(),
                            cell(val(x, "gene")),
                            if current {
                                cell(val(x, "condition"))
                            } else {
                                ".".to_owned()
                            },
                            if current {
                                cell(val(x, "risk"))
                            } else {
                                COUPLE_RERUN.to_owned()
                            },
                            cell(val(x, "own")),
                            cell(val(x, "partner_findings")),
                        ]
                    })
                })
                .collect();
            out.table(
                &[
                    "Result",
                    "Gene",
                    "Condition",
                    "Reproductive assessment",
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
                Ok((
                    acmg_sf::lede(&r.0, condition.as_deref(), counted),
                    counted,
                    r,
                ))
            })
            .collect::<Read<Vec<_>>>()
    };
    match selection_error.cloned().map_or_else(displayed, Err) {
        Ok(rows) => {
            for (lede, counted, (gene, variant, genotype, why)) in rows {
                found.push(
                    Finding::new(
                        if counted { Level::Act } else { Level::Review },
                        "clinical-filter",
                        &["sf", &gene, &variant],
                        if counted {
                            format!("Secondary finding in {gene}")
                        } else {
                            format!("Variant to review in {gene}")
                        },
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
                    .evidence(
                        if counted {
                            "Why it is reported"
                        } else {
                            "Evidence to review"
                        },
                        &s(&why),
                    ),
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
        if matches!(
            str_val(val(row, "severity")),
            "hypomorph" | "pseudodeficiency"
        ) {
            continue;
        }
        let rule_condition = str_val(val(row, "rule_condition"));
        let saved = str_val(val(row, "reason"));
        let held = match get(row, "call_evidence") {
            Some(Value::Str(held)) => Some(held.as_str()),
            _ => None,
        };
        let reason_is_hold =
            held.is_some_and(|held| held.trim_end_matches('.') == saved.trim_end_matches('.'));
        let reason = if !rule_condition.is_empty() {
            Some(rule_condition)
        } else if !reason_is_hold
            && (truthy(val(row, "condition_not_acmg")) || (held.is_some() && !saved.is_empty()))
        {
            Some(saved).filter(|text| !text.is_empty())
        } else if let Some(reason) = held {
            let gene = val(row, "gene");
            let g = text_or_null(gene);
            let variant = text_or_null(val(row, "variant"));
            found.push(
                Finding::new(
                    Level::Review,
                    "clinical-filter",
                    &["sf-apart", &g, &variant],
                    format!("Unconfirmed variant in {g}"),
                    format!("{g} {variant}. {reason}."),
                )
                .gene(gene)
                .variant(VariantKey::parse(&variant))
                .evidence("Call", &s(reason)),
            );
            continue;
        } else {
            og_summary::collect::phase::interpretation(row).map(|(meaning, _)| meaning)
        };
        if let Some(meaning) = reason {
            let gene = val(row, "gene");
            let g = text_or_null(gene);
            let variant = text_or_null(val(row, "variant"));
            let mut text = format!("{g} {variant}: {}.", meaning.trim_end_matches('.'));
            // Keep the confirmation hold beside a distinct gene-rule reason.
            if let Some(held) =
                held.filter(|held| held.trim_end_matches('.') != meaning.trim_end_matches('.'))
            {
                text.push_str(&format!(" {}.", held.trim_end_matches('.')));
            }
            let mut finding = Finding::new(
                Level::Review,
                "clinical-filter",
                &["sf-apart", &g, &variant],
                format!("{g}: {meaning}"),
                text,
            )
            .gene(gene)
            .variant(VariantKey::parse(&variant))
            .event_if_none(EventKey::parse(&variant))
            .evidence("Variant", &s(&variant))
            .evidence("Evidence gaps", val(row, "evidence_notes"));
            if let Some(held) = held {
                finding = finding.evidence("Call", &s(held));
            }
            found.push(finding);
        }
    }
    let cpsr_rows = rows(val(data(summary, "cpsr"), "plp"));
    for x in cpsr_rows {
        add_row(found, "cpsr", Level::Review, || {
            object_row(x)?;
            Ok(Some(cpsr_finding(x, cpsr_rows)))
        });
    }
    for gene in two_hit {
        // The alleles the carrier list reads in the gene: their ClinVar rows
        // are these two hits, not findings of their own.
        let alleles = carrier_rows(car)
            .filter(|c| str_val(val(c, "gene")) == gene && get(c, "call_evidence").is_none())
            .chain(
                rows(val(val(car, "two_hits"), "genes"))
                    .iter()
                    .filter(|g| str_val(val(g, "gene")) == gene),
            )
            .filter_map(|c| VariantKey::parse(&text_or_null(val(c, "variant"))))
            .collect();
        found.push(
            Finding::new(
                Level::Review,
                "carrier-list",
                &["two-hits", gene],
                format!("Deletion and sequence finding in {gene}"),
                format!("{gene}: {}.", og_summary::collect::phase::UNCLEAR),
            )
            .gene(&s(gene))
            .absorbs(alleles),
        );
    }
}

fn cpsr_finding(row: &Value, rows: &[Value]) -> Finding {
    use og_summary::collect::cpsr::{classifications_disagree, is_pathogenic_class};

    const COMPARE_CLASSES: &str = "Compare the classifications before drawing a conclusion.";

    let gene = val(row, "gene");
    let variant = val(row, "variant");
    let gene_name = text_or_null(gene);
    let variant_label = text_or_null(variant);
    let final_class = str_val(val(row, "final"));
    let final_plp = is_pathogenic_class(final_class);
    let clinvar = str_val(val(row, "clinvar"));
    let cpsr = str_val(val(row, "cpsr"));
    let disagreement = classifications_disagree(clinvar, cpsr)
        || classifications_disagree(clinvar, final_class)
        || classifications_disagree(cpsr, final_class);
    let recessive = str_val(val(row, "inheritance")).eq_ignore_ascii_case("AR");
    let heterozygous = matches!(
        str_val(val(row, "genotype")).to_ascii_lowercase().as_str(),
        "heterozygous" | "het" | "0/1" | "1/0" | "0|1" | "1|0"
    );
    let low_confidence = truthy(val(row, "low_confidence"));
    let flagged_reads = str_val(val(val(row, "cdna"), "check")) == "flagged";
    let authority = str_val(val(row, "authority"));
    let held = match get(row, "call_evidence") {
        Some(Value::Str(reason)) => Some(reason.as_str()),
        _ => None,
    };
    let mut description = if let Some(reason) = held {
        format!(
            "{gene_name} {variant_label}. {}.",
            reason.trim_end_matches('.')
        )
    } else if authority.is_empty() {
        format!("CPSR reports {gene_name} as {final_class}.")
    } else {
        format!(
            "CPSR reports {gene_name} as {final_class}, with {authority} as the classification source."
        )
    };
    let (level, title) = if held.is_some() {
        (
            Level::Review,
            format!("Unconfirmed CPSR match in {gene_name}"),
        )
    } else if disagreement || !final_plp {
        description.push(' ');
        description.push_str(COMPARE_CLASSES);
        (
            Level::Review,
            format!("CPSR classification review ({gene_name})"),
        )
    } else if low_confidence || flagged_reads {
        description.push_str(" This call needs confirmation.");
        (Level::Review, format!("CPSR call for review ({gene_name})"))
    } else if recessive {
        let mut other_pathogenic_calls = rows.iter().filter(|other| {
            val(other, "gene") == gene
                && val(other, "variant") != variant
                && is_pathogenic_class(str_val(val(other, "final")))
        });
        let held_partner = other_pathogenic_calls
            .clone()
            .any(|other| matches!(get(other, "call_evidence"), Some(Value::Str(_))));
        if heterozygous && other_pathogenic_calls.next().is_none() {
            description.push_str(
                " CPSR found one heterozygous variant of this class in this recessive gene. \
                 This is compatible with carrier status.",
            );
            (
                Level::Carrier,
                format!("Possible carrier finding ({gene_name})"),
            )
        } else {
            if heterozygous && held_partner {
                description.push_str(concat!(
                    " Another variant of this class in the same gene needs confirmation.",
                    " Review the combined genotype after confirmation."
                ));
            } else {
                description
                    .push_str(" The genotype and phase need review for this recessive condition.");
            }
            (
                Level::Review,
                format!("CPSR recessive finding ({gene_name})"),
            )
        }
    } else {
        description.push_str(
            " This is a variant classification. Personal cancer risk depends on the \
             associated condition, the genotype, and other clinical evidence.",
        );
        (Level::Act, format!("Cancer predisposition ({gene_name})"))
    };
    let (key, detail) = if held.is_some() {
        ("cpsr-array", String::new())
    } else {
        ("cpsr", format!("{gene_name} {variant_label}"))
    };
    let mut finding = Finding::new(
        level,
        "cpsr",
        &[key, &gene_name, &variant_label],
        title,
        description,
    )
    .gene(gene)
    .variant(VariantKey::parse(&variant_label))
    .detail(detail)
    .evidence_fields(
        row,
        &[
            ("Class", "final"),
            ("Classification source", "authority"),
            ("ClinVar", "clinvar"),
            ("CPSR's own class", "cpsr"),
            ("Genotype", "genotype"),
            ("Inheritance", "inheritance"),
        ],
    )
    .evidence(
        "Call",
        &if let Some(reason) = held {
            s(reason)
        } else if low_confidence {
            s("low confidence")
        } else {
            Value::Null
        },
    );
    // The comparison stays with the evidence when another source presents the allele.
    if held.is_some() && disagreement {
        finding = finding.evidence("CPSR classification conflict", &s(COMPARE_CLASSES));
    }
    finding.close_with_act = true;
    finding
}

fn definitive_carrier_assessment(meaning: &str) -> bool {
    matches!(
        meaning,
        og_summary::collect::phase::TWO | og_summary::collect::phase::HEMI
    )
}

fn carrier_interpretation(row: &Value) -> Option<(&'static str, Vec<&str>)> {
    carrier::interpretation(row).filter(|(meaning, _)| {
        !matches!(get(row, "call_evidence"), Some(Value::Str(_)))
            || !definitive_carrier_assessment(meaning)
    })
}

fn is_dominant_carrier_only(c: &Value) -> bool {
    let gt = text_or(val(c, "genotype"), "");
    if matches!(gt.as_str(), "hom" | "hemizygous") {
        return false;
    }
    if matches!(get(c, "call_evidence"), Some(Value::Str(_)))
        || carrier::interpretation(c).is_some()
    {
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
            if paired.contains(&gene) && get(c, "call_evidence").is_none() {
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
            const DMD_FOLLOW_UP: &str = "Ask a clinician about confirmation, cardiac assessment and how the variant can be passed on.";
            let result = carrier_interpretation(c);
            let name = text_or(condition, &g);
            let (level, title, lede) = if let Some((meaning, _)) = &result {
                let level = if definitive_carrier_assessment(meaning) {
                    Level::Act
                } else {
                    Level::Review
                };
                let lede = if g == "DMD"
                    && gt == "het"
                    && *meaning == og_summary::collect::phase::UNCLEAR
                    && matches!(str_val(val(c, "inheritance")), "XL" | "XLR")
                {
                    format!("{name}: {meaning}. {DMD_FOLLOW_UP}")
                } else {
                    format!("{name}: {meaning}.")
                };
                (level, format!("{g}: {meaning}"), lede)
            } else if let Some(Value::Str(reason)) = get(c, "call_evidence") {
                (
                    Level::Review,
                    format!("Unconfirmed variant in {g}"),
                    format!("{g}. {reason}."),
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
                } else if matches!(str_val(val(c, "inheritance")), "XL" | "XLR") {
                    let follow_up = if g == "DMD" {
                        DMD_FOLLOW_UP
                    } else {
                        "Ask a clinician about confirmation, health implications and how the variant can be passed on."
                    };
                    (
                        Level::Review,
                        format!("{g}: X-linked finding"),
                        format!(
                            "This sample has one changed copy of {g}. People with one changed copy can have signs of an X-linked condition. {follow_up}"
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
            let call = if let Some(reason) = get(c, "call_evidence") {
                reason.clone()
            } else if truthy(val(c, "low_confidence")) {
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
                    format!("Both partners have findings in {g}")
                } else {
                    format!("X-linked finding in {g}")
                };
                let current = current_couple_assessment(x);
                let risk = if current {
                    val(x, "risk")
                } else {
                    &Value::Null
                };
                let interpretation = if current {
                    val(x, "explanation")
                } else {
                    &Value::Null
                };
                Ok(Some(
                    Finding::new(
                        Level::Review,
                        "couple",
                        &["couple", key, &text_or_null(gene)],
                        label,
                        text_or(risk, COUPLE_RERUN),
                    )
                    .gene(gene)
                    .evidence(
                        "Condition",
                        if current {
                            val(x, "condition")
                        } else {
                            &Value::Null
                        },
                    )
                    .evidence("Interpretation", interpretation)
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

    #[test]
    fn an_unclear_dmd_carrier_keeps_the_cardiac_follow_up() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{"uncertain":[
              {"gene":"DMD","variant":"chrX:32000001 A>C","genotype":"het",
               "inheritance":"XL","condition":"Duchenne muscular dystrophy",
               "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}}
            ]}}"#,
        );
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        assert!(found[0].text.contains("result unclear"));
        assert!(found[0].text.contains("cardiac assessment"));
        assert!(matches!(found[0].level, Level::Review));
    }

    #[test]
    fn the_carrier_card_shows_the_confirmation_hold_in_its_table() {
        let summary = parse(
            r#""carrier":{"state":"ok","data":{
                "carriers":[{"gene":"DEMO","variant":"chr1:110 A>G","genotype":"het",
                    "clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}}],
                "uncertain":[{"gene":"DEMO","variant":"chr1:120 A>T","genotype":"het",
                    "call_evidence":"Confirm the synthetic call"}]
            }}"#,
        );
        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let items = rows(val(&table, "rows"));
        assert_eq!(list(&items[0])[7], s(og_summary::collect::phase::UNCLEAR));
        assert_eq!(list(&items[1])[7], s("Confirm the synthetic call"));
    }

    #[test]
    fn held_clinical_carrier_table_keeps_mismatch_and_hold_once() {
        let (mismatch, _) =
            carrier::interpretation(&obj([("carrier_condition_mismatch", Value::Bool(true))]))
                .unwrap();
        let summary = parse(&format!(
            r#""carrier":{{"state":"ok","data":{{
                "carriers":[
                    {{"variant":"chr1:110 A>G","carrier_condition_mismatch":true}},
                    {{"variant":"chr1:111 A>G"}}
                ],
                "uncertain":[
                    {{"variant":"chr1:120 A>T","carrier_condition_mismatch":true,
                      "call_evidence":"Confirm the synthetic call"}},
                    {{"variant":"chr1:121 A>T","carrier_condition_mismatch":true,
                      "call_evidence":"{mismatch}."}}
                ]
            }}}}"#
        ));
        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let interpretations: Vec<_> = rows(val(&table, "rows"))
            .iter()
            .map(|row| str_val(&list(row)[7]))
            .collect();
        assert_eq!(
            interpretations,
            [
                mismatch.to_owned(),
                ".".to_owned(),
                format!("{mismatch}. Confirm the synthetic call"),
                format!("{mismatch}."),
            ]
        );
    }

    #[test]
    fn held_saved_carrier_assessments_withhold_definitive_wording() {
        use og_summary::collect::phase::{HEMI, TWO};

        let hold = "Confirm the synthetic call";
        let (mismatch, _) =
            carrier::interpretation(&obj([("carrier_condition_mismatch", Value::Bool(true))]))
                .unwrap();
        let summary = parse(&format!(
            r#""carrier":{{"state":"ok","data":{{"uncertain":[
              {{"gene":"DEMO","variant":"chr1:110 A>G","genotype":"het","call_evidence":"{hold}",
                "clinical_assessment":{{"version":7,"outcome":"trans",
                    "witness":["chr1:110 A>G","chr1:111 C>T"]}}}},
              {{"gene":"ABCD1","variant":"chrX:120 A>G","genotype":"hemi","call_evidence":"{hold}",
                "clinical_assessment":{{"version":4,"outcome":"hemi","witness":["chrX:120 A>G"]}}}},
              {{"gene":"DEMO","variant":"chr1:115 A>C","genotype":"hom","call_evidence":"{hold}",
                "carrier_condition_mismatch":true,
                "clinical_assessment":{{"version":4,"outcome":"hom","witness":["chr1:115 A>C"]}}}},
              {{"gene":"DEMO","variant":"chr1:116 A>G","genotype":"hom",
                "clinical_assessment":{{"version":4,"outcome":"hom","witness":["chr1:116 A>G"]}}}},
              {{"gene":"ABCD1","variant":"chrX:121 C>T","genotype":"hemi",
                "clinical_assessment":{{"version":4,"outcome":"hemi","witness":["chrX:121 C>T"]}}}}
            ]}}}}"#
        ));
        let mut found = Vec::new();
        family_findings(&summary, &mut found);
        assert_eq!(found.len(), 5);
        for (finding, definitive) in found[..2].iter().zip([TWO, HEMI]) {
            assert_eq!(finding.level, Level::Review);
            assert!(finding.text.contains(hold));
            assert!(!finding.title.contains(definitive));
            assert!(!finding.text.contains(definitive));
            let evidence = evidence_of(finding);
            assert!(evidence.contains(&format!("Call: {hold}")));
            assert!(
                !evidence
                    .iter()
                    .any(|line| line.starts_with("Interpretation:"))
            );
            assert!(
                !evidence
                    .iter()
                    .any(|line| line.starts_with("Supporting variants:"))
            );
        }
        assert_eq!(found[2].level, Level::Review);
        let evidence = evidence_of(&found[2]);
        assert!(evidence.contains(&format!("Call: {hold}")));
        assert!(evidence.contains(&format!("Interpretation: {mismatch}")));
        for (finding, definitive) in found[3..].iter().zip([TWO, HEMI]) {
            assert_eq!(finding.level, Level::Act);
            assert!(finding.text.contains(definitive));
        }

        let table = card("carrier-list", &summary).unwrap().table.unwrap();
        let interpretations: Vec<_> = rows(val(&table, "rows"))
            .iter()
            .map(|row| str_val(&list(row)[7]))
            .collect();
        let both = format!("{mismatch}. {hold}");
        assert_eq!(interpretations, [hold, hold, &both, TWO, HEMI]);
    }

    #[test]
    fn couple_card_withholds_stale_assessments_and_keeps_current_evidence() {
        let summary = parse(
            r#""couple":{"state":"ok","data":{"partner":"B","shared":[
               {"gene":"GJB2","condition":"old condition","risk":"1 in 4 per pregnancy",
                "own":"a finding","partner_findings":"another finding"},
               {"gene":"CYP21A2","condition":"Condition-specific review",
                "genotype_model":".","risk":"condition-specific review"}
            ],"x_linked":[
               {"gene":"FMR1","condition":"Fragile X syndrome","genotype_model":".",
                "risk":"expanded allele transmission, conditional"}
            ],"one_partner":0}}"#,
        );
        let adapter = card("couple", &summary).unwrap();
        let table = adapter.table.unwrap();
        let items = rows(val(&table, "rows"));
        assert_eq!(list(&items[0])[2], s("."));
        assert_eq!(list(&items[0])[3], s(COUPLE_RERUN));
        assert_eq!(list(&items[0])[4], s("a finding"));
        assert_eq!(list(&items[1])[3], s("condition-specific review"));
        assert_eq!(
            list(&items[2])[3],
            s("expanded allele transmission, conditional")
        );
    }

    #[test]
    fn cpsr_keeps_disagreement_and_recessive_carrier_separate_from_cancer_risk() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[
              {"gene":"APC","variant":"5:100 A>G","final":"Benign","authority":"ClinVar",
               "clinvar":"Benign","cpsr":"Pathogenic","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"BRCA1","variant":"17:100 A>G","final":"Likely_Pathogenic","authority":"ClinVar",
               "clinvar":"Likely_Pathogenic","cpsr":"Likely Benign","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"MUTYH","variant":"1:100 A>G","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Pathogenic","genotype":"heterozygous","inheritance":"AR"},
              {"gene":"MLH1","variant":"3:100 A>G","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"VUS","genotype":"heterozygous","inheritance":"AD"},
              {"gene":"APC","variant":"5:101 G>A","final":"Pathogenic","authority":"ClinVar",
               "clinvar":"Pathogenic","cpsr":"Likely_Pathogenic","genotype":"heterozygous","inheritance":"AD"}
            ]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 5);
        assert!(found[0].level == Level::Review);
        assert!(found[0].text.contains("Benign"));
        assert!(!found[0].text.contains("cancer risk"));
        assert!(found[1].level == Level::Review);
        assert!(
            found[1]
                .text
                .contains("ClinVar as the classification source")
        );
        assert!(found[2].level == Level::Carrier);
        assert!(found[2].text.contains("compatible with carrier status"));
        assert!(evidence_of(&found[2]).contains(&"Genotype: heterozygous".to_owned()));
        assert!(found[3].level == Level::Review);
        assert!(found[3].text.contains("reports MLH1 as Pathogenic"));
        assert!(
            evidence_of(&found[3])
                .iter()
                .any(|line| line.contains("VUS"))
        );
        assert!(found[4].level == Level::Act);
    }

    #[test]
    fn held_clinical_cpsr_conflict_keeps_evidence_after_merging() {
        let summary = parse(
            r#""cpsr":{"state":"ok","data":{"plp":[{
                "gene":"DEMO","variant":"chr1:120 A>G","final":"Pathogenic",
                "authority":"ClinVar","clinvar":"Pathogenic","cpsr":"Benign",
                "genotype":"het","inheritance":"AD","low_confidence":true,
                "call_evidence":"Confirm the synthetic call"
            }]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        let held = found.pop().unwrap();
        assert_eq!(held.level, Level::Review);
        assert_eq!(held.title, "Unconfirmed CPSR match in DEMO");
        assert!(held.close_with_act);
        assert!(held.text.contains("Confirm the synthetic call"));
        let evidence = evidence_of(&held);
        for expected in [
            "Class: Pathogenic",
            "Classification source: ClinVar",
            "ClinVar: Pathogenic",
            "CPSR's own class: Benign",
            "Genotype: het",
            "Inheritance: AD",
            "Call: Confirm the synthetic call",
            "CPSR classification conflict: Compare the classifications before drawing a conclusion.",
        ] {
            assert_eq!(
                evidence
                    .iter()
                    .filter(|line| line.as_str() == expected)
                    .count(),
                1,
                "{expected}: {evidence:?}"
            );
        }

        let independent = Finding::new(
            Level::Act,
            "clinvar",
            &["independent"],
            "Supported variant",
            "",
        )
        .variant(VariantKey::parse("chr1:120 A>G"));
        let merged = resolve_group(
            &summary,
            None,
            vec![independent, held],
            &mut HashSet::new(),
            true,
        )
        .unwrap();
        assert_eq!(merged.level, Level::Act);
        assert!(merged.close_with_act);
        let evidence = evidence_of(&merged);
        for expected in [
            "CPSR's own class: Benign",
            "CPSR call: Confirm the synthetic call",
            "CPSR classification conflict: Compare the classifications before drawing a conclusion.",
        ] {
            assert_eq!(
                evidence
                    .iter()
                    .filter(|line| line.as_str() == expected)
                    .count(),
                1,
                "{expected}: {evidence:?}"
            );
        }
        let mut repeated = Vec::new();
        clinical_findings(&summary, &mut repeated);
        clinical_findings(&summary, &mut repeated);
        let repeated = resolve_group(&summary, None, repeated, &mut HashSet::new(), true).unwrap();
        let comparison = "CPSR classification conflict: Compare the classifications before drawing a conclusion.";
        let evidence = evidence_of(&repeated);
        assert_eq!(
            evidence
                .iter()
                .filter(|line| line
                    .contains("Compare the classifications before drawing a conclusion."))
                .count(),
            1,
            "{evidence:?}"
        );
        assert!(evidence.iter().any(|line| line == comparison));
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

    #[test]
    fn array_secondary_and_cancer_matches_are_review_cards() {
        let summary = parse(
            r#""acmg_sf": {"state": "ok", "data": {
            "version": "ACMG SF v3.3", "clinvar_hits": [], "high_impact": [], "structural": [],
            "not_reported": [{"gene": "BRCA1", "variant": "chr17:43000001 G>A",
              "call_evidence": "Genotyping array call. Confirm with clinical testing"}]}},
            "cpsr": {"state": "ok", "data": {"plp": [{"gene": "BRCA1",
              "variant": "chr17:43000001 G>A",
              "call_evidence": "Genotyping array call. Confirm with clinical testing"}]}}"#,
        );
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        let review = found
            .iter()
            .filter(|item| item.title.starts_with("Unconfirmed"));
        assert_eq!(review.clone().count(), 2);
        assert!(review.clone().all(|item| item.level == Level::Review));
        assert!(
            review
                .clone()
                .all(|item| item.text.contains("Confirm with clinical testing"))
        );
        assert!(
            !found
                .iter()
                .any(|item| item.title.starts_with("Secondary finding in"))
        );
    }

    #[test]
    fn merged_clinvar_high_and_cpsr_call_without_quality_stays_review() {
        use og_summary::collect::{Group, Input, group_b};
        use std::path::Path;

        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let sample = std::env::temp_dir().join(format!("og-live-untyped-{}", std::process::id()));
        for folder in ["vcf", "clinvar", "clinical", "cpsr"] {
            std::fs::create_dir_all(sample.join(folder)).unwrap();
        }
        let source = "##fileformat=VCFv4.2\n##source=DeepVariant\n";
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let site = "chr17\t43000001\t.\tG\tA\t.\tPASS";
        let high_only = "chr17\t43000002\t.\tG\tT\t.\tPASS";
        let btd =
            "chr3\t15645186\t.\tG\tC\t.\tPASS\tGENEINFO=BTD:1122;CLNSIG=Pathogenic\tGT\t0/1\n";
        std::fs::write(
            sample.join("vcf/S.vcf"),
            format!(
                "{source}{header}{site}\t.\tGT:AD\t0/1:18,17\n{high_only}\t.\tGT:AD\t0/1:18,17\n"
            ),
        )
        .unwrap();
        std::fs::write(
            sample.join("clinvar/S_clinvar_hits.vcf"),
            format!("{source}{header}{site}\tGENEINFO=BRCA1:672;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\tGT:AD\t0/1:18,17\n{btd}"),
        ).unwrap();
        std::fs::write(
            sample.join("clinical/S_clinical.vcf.gz"),
            format!("{source}##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|IMPACT|SYMBOL|Consequence|gnomADe_AF\">\n{header}{site}\tCSQ=A|HIGH|BRCA1|stop_gained|0.0001\tGT:AD\t0/1:18,17\n{high_only}\tCSQ=T|HIGH|BRCA1|stop_gained|0.0001\tGT:AD\t0/1:18,17\n"),
        ).unwrap();
        std::fs::write(
            sample.join("cpsr/S.cpsr.grch38.classification.tsv.gz"),
            "VAR_ID\tSYMBOL\tCLASSIFICATION\tDP_CONTROL\n17_43000001_G_A\tBRCA1\tPathogenic\t35\n17_43000001_G_C\tBRCA1\tPathogenic\t35\n17_43000002_G_T\tBRCA1\tLikely_pathogenic\t35\n",
        ).unwrap();
        let summary = group_b::collect(&Input {
            sample: "S".into(),
            sample_dir: sample.display().to_string(),
            declared_sex: None,
            assets: root.join("assets").display().to_string(),
            group: Group::B,
            tables: root.join("bin").display().to_string(),
        })
        .unwrap()
        .to_json();
        std::fs::remove_dir_all(&sample).unwrap();
        let acmg = val(val(val(&summary, "sections"), "acmg_sf"), "data");
        let apart = rows(val(acmg, "not_reported"));
        for source in ["ClinVar", "HIGH impact"] {
            assert!(apart.iter().any(|row| {
                str_val(val(row, "source")) == source
                    && str_val(val(row, "call_evidence"))
                        .contains("No genotype quality or read depth")
            }));
        }
        let hypo = apart
            .iter()
            .find(|row| str_val(val(row, "gene")) == "BTD")
            .unwrap();
        assert_eq!(str_val(val(hypo, "severity")), "hypomorph");
        assert!(str_val(val(hypo, "reason")).contains("p.Asp444His"));
        assert!(str_val(val(hypo, "call_evidence")).contains("No genotype quality or read depth"));
        assert!(
            !apart
                .iter()
                .any(|row| str_val(val(row, "source")) == "ClinVar"
                    && str_val(val(row, "variant")).contains("43000002"))
        );
        let sources = crate::results::findings(&summary).unwrap();
        assert!(
            !sources
                .iter()
                .any(|row| row.section == "clinical-filter" && row.gene.as_deref() == Some("BTD"))
        );
        assert!(sources.iter().any(|row| row.section == "cpsr"
            && row.level == "review"
            && row.text.contains("43000002 G>T")));
        for section in ["clinvar", "clinical-filter", "cpsr"] {
            assert!(
                sources
                    .iter()
                    .any(|row| row.section == section && row.level == "review"),
                "{section}: {sources:?}"
            );
        }
        let page = crate::results::build("S", &summary, None).unwrap();
        let merged = rows(val(&page, "findings"));
        let held: Vec<_> = merged
            .iter()
            .filter(|row| {
                str_val(val(row, "gene")) == "BRCA1"
                    && text(val(row, "text")).contains("No genotype quality or read depth")
            })
            .collect();
        assert_eq!(held.len(), 2, "{merged:?}");
        assert!(
            held.iter()
                .all(|row| str_val(val(row, "level")) == "review")
        );
        assert!(sources.iter().any(|r| r.section == "cpsr"
            && r.level == "act"
            && r.detail.as_ref().is_some_and(|d| d.contains("G>C"))));
    }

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
                .any(|e| e.contains(og_summary::collect::phase::UNCLEAR))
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
            assert!(finding.text.contains(og_summary::collect::phase::UNCLEAR));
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
                finding.text.contains(og_summary::collect::phase::UNCLEAR),
                "{}",
                finding.text
            );
        }
    }

    /// Predictions and open clinical evidence remain at Review, even if
    /// an older summary listed them with its positive findings.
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
                    "significance": "Pathogenic", "low_confidence": false}},
                  {{"gene": "APC", "variant": "chr5:100 C>T", "genotype": "unknown",
                    "significance": "Pathogenic", "low_confidence": false}},
                  {{"gene": "TTN", "variant": "chr2:178600000 C>T", "genotype": "het",
                    "significance": "Pathogenic", "low_confidence": false,
                    "rule_condition": "TTN truncation has not been established"}}],
                "high_impact": [{high}], "high_impact_checked": true,
                "not_reported": [
                  {{"gene": "LMNA", "variant": "chr1:156130000 C>T",
                    "rule_condition": "LMNA cardiac case evidence is unavailable"}}]}}}}}}"#
        ));
        let mut found = Vec::new();
        clinical_findings(&summary, &mut found);
        for gene in ["BRCA2", "APC", "MSH2", "MYBPC3", "PKP2", "MLH1", "TTN"] {
            let finding = found
                .iter()
                .find(|f| f.title == format!("Variant to review in {gene}"))
                .expect("the review finding");
            assert!(finding.level == Level::Review, "{gene}");
            assert!(finding.text.contains("needs checking first"), "{gene}");
        }
        let positive = found
            .iter()
            .find(|f| f.title == "Secondary finding in BRCA1")
            .expect("the positive control");
        assert!(positive.level == Level::Act);
        assert!(positive.text.contains("the gene's reporting rule counts"));
        let lmna = found
            .iter()
            .find(|f| f.gene == s("LMNA"))
            .expect("the set-aside LMNA row is still visible");
        assert!(lmna.level == Level::Review);
        assert!(
            lmna.text
                .contains("LMNA cardiac case evidence is unavailable")
        );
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
                finding.text.contains(og_summary::collect::phase::UNCLEAR),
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
