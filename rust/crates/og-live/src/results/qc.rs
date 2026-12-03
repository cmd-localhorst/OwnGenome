use super::*;
use og_render::sections::qc;
use og_summary::callability::{CALLABLE_SHARE, OwnerCounts, OwnerStatus, format_percent};
use pycompat::fmt::fixed;

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "qc" => {
            let coverage = summary.section("coverage");
            let sex = summary.section("sex_check");
            let sample = summary.section("sample_qc");
            let reads = summary.section("read_count");
            if let Some(n) = num(coverage.get("mean_depth")?) {
                out.fact("Mean depth", format!("{}x", fixed(n, 1)));
            }
            if reads.state.ran() {
                let tail = if string(reads.data, "read_count_check") == "mismatch" {
                    " (reads lost: see the report)"
                } else {
                    ""
                };
                out.fact(
                    "Reads kept by alignment",
                    format!("{}{tail}", qc::read_count_text(&reads)?),
                );
            }
            let inferred = val(sex.data, "inferred_sex");
            if truthy(inferred) {
                out.fact("Inferred sex (indexcov)", cell(inferred));
            }
            let run = summary.get("run").unwrap_or(&Value::Null);
            out.fact(
                "Declared sex",
                text_or(val(run, "declared_sex"), "not declared"),
            );
            if sample.state.ran() {
                let d = sample.data;
                let sex_check = string(d, "sex_check");
                let result = match sex_check {
                    "ok" => "Declared and measured sex agree".into(),
                    "mismatch" => "Declared and measured sex differ".into(),
                    "not_checked" => format!(
                        "Not checked: {}",
                        text_or(val(d, "sex_check_reason"), "no reason given")
                    ),
                    _ => text_or(val(d, "sex_check"), "."),
                };
                out.fact(
                    "Sex from the reads (somalier)",
                    format!("{}. {result}", text_or(val(d, "inferred_sex"), ".")),
                );
                let contam = string(d, "contamination");
                let contam_uncertain = qc::contamination_is_uncertain(&sample)?;
                let contamination = if contam == "ok" && !contam_uncertain {
                    format!(
                        "Below the contamination flag (FREEMIX {}, flag above {})",
                        text(val(d, "freemix")),
                        text(val(d, "freemix_warn_above"))
                    )
                } else {
                    qc::freemix_text(&sample)?
                };
                out.fact("Contamination (VerifyBamID2)", contamination);
                let identity = qc::identity_uncertainty(&sample)?;
                if let Some(ref result) = identity {
                    out.fact("Sample identity", result);
                }
                let (firm, possible) = qc::same_person(&sample)?;
                if let Some(ref p) = firm {
                    out.fact("The same person as", p);
                }
                if let Some(ref p) = possible {
                    out.fact(qc::POSSIBLE_MATCH, p);
                }
                out.attention = sex_check == "mismatch"
                    || contam == "warn"
                    || contam_uncertain
                    || identity.is_some()
                    || firm.is_some()
                    || possible.is_some();
            }
            out.lines = qc::karyotype_lines(summary)?;
            out.attention |= !out.lines.is_empty();
            out.links = vec!["multiqc", "fastp", "_fastp"];
        }
        "callability" => {
            let d = summary.section("callability").data;
            let genes = array(d, "not_read")?;
            out.fact(
                "Hard-to-read genes read",
                format!(
                    "{} of {}",
                    text(val(d, "read")),
                    text(val(d, "catalog_genes"))
                ),
            );
            out.fact(
                "Not read, no other step calls them",
                genes.len().to_string(),
            );
            let owned = array(d, "not_read_owned")?;
            let counts = OwnerCounts::from_rows(owned);
            out.fact(
                "Not read here, called by a step of their own",
                counts.ran.to_string(),
            );
            if counts.ran + counts.no_result > 0 {
                out.fact(
                    "Not read here, their own step gave no result",
                    counts.no_result.to_string(),
                );
            }
            if counts.unknown > 0 {
                out.fact(
                    "Not read here, dedicated caller status unknown",
                    counts.unknown.to_string(),
                );
            }
            // The report's rule: one decimal, never at the bar when under it.
            let min = num(get(d, "min_share")).unwrap_or(CALLABLE_SHARE);
            let pct = |v: Option<&Value>| num(v).map(|n| format!("{}%", format_percent(n, min)));
            let render_row = |g: &Value| {
                object_row(g)?;
                let share = pct(get(g, "share")).unwrap_or_else(|| ".".into());
                let w = val(g, "worst_exon");
                let status = match pct(get(w, "share")) {
                    Some(p) if truthy(val(w, "exon")) => {
                        format!("exon {} not read, {p}", text(val(w, "exon")))
                    }
                    _ => cell(val(g, "status")),
                };
                let owner = string(g, "owner");
                let why = if owner.is_empty() {
                    let reasons = array(g, "reasons")?
                        .iter()
                        .map(text)
                        .collect::<Vec<_>>()
                        .join(", ");
                    cell(&s(&reasons))
                } else {
                    let status = OwnerStatus::from_row(g).word();
                    match string(g, "owner_step") {
                        "" => format!("{owner} ({status})"),
                        step => format!("{owner} (step {step} {status})"),
                    }
                };
                Ok(vec![cell(val(g, "gene")), status, share, why])
            };
            let owned_rows = owned.iter().map(render_row).collect::<Read<_>>()?;
            let ordinary_rows = genes.iter().map(render_row).collect::<Read<_>>()?;
            out.table = Some(table(
                &["Gene", "Status", "Bases read", "Why"],
                [owned_rows, ordinary_rows],
            ));
        }
        "variants" => {
            out.facts(
                summary.section("variants").data,
                &[
                    ("Total variants", "total"),
                    ("PASS variants", "pass"),
                    ("SNPs", "snps"),
                    ("Indels", "indels"),
                ],
            );
            out.links = vec!["vep"];
        }
        _ => unreachable!(),
    }
    Ok(out)
}

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    let d = data(summary, "sample_qc");
    if string(d, "sex_check") == "mismatch" {
        found.push(Finding::new(Level::Trust, "qc", &["sex"], "Declared and measured sex differ",
            "The sex the reads show differs from the one declared: a swapped or mislabelled sample, or a real sex-chromosome difference.")
            .evidence_fields(d, &[("Declared", "declared_sex"), ("From the reads", "inferred_sex")]));
    }
    if string(d, "contamination") == "warn" {
        add_row(found, "qc", Level::Review, || {
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["contamination"],
                    "Another person's DNA may be mixed in",
                    qc::freemix_text(&summary.section("sample_qc"))?,
                )
                .evidence("FREEMIX", val(d, "freemix")),
            ))
        });
    }
    if truthy(val(d, "same_person_as")) {
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            let (firm, _) = qc::same_person(&sample)?;
            let Some(firm) = firm else {
                return Ok(None);
            };
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["same-person"],
                    format!("The same person as {firm}"),
                    "Two runs of this server hold the same genome.",
                )
                .evidence("Matches", &Value::Str(firm)),
            ))
        });
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            let (_, possible) = qc::same_person(&sample)?;
            let Some(possible) = possible else {
                return Ok(None);
            };
            // With identity uncertain, its reason; else the pair shares
            // too few sites.
            let detail = qc::identity_uncertainty(&sample)?.unwrap_or_else(|| {
                "The two samples share too few genotyped sites to call them the same person."
                    .to_owned()
            });
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["possible-same-person"],
                    format!("{} {possible}", qc::POSSIBLE_MATCH),
                    detail,
                )
                .evidence("Matches", &Value::Str(possible)),
            ))
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn live_qc_facts_qualify_uncertain_evidence() {
        let summary = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "contamination":"ok","freemix":"0.0010",
                "contamination_confidence":"uncertain",
                "contamination_confidence_reason":"FREEMIX rests on 300 markers",
                "identity":"uncertain","identity_reason":"only 300 shared sites",
                "same_person_as":"S2 (0.99)"
            }}}}"#,
        )
        .unwrap();
        let shown = card("qc", &summary).unwrap();
        assert_eq!(
            shown.facts[2..],
            [
                strings([
                    "Contamination (VerifyBamID2)",
                    "uncertain (FREEMIX 0.0010): FREEMIX rests on 300 markers",
                ]),
                strings(["Sample identity", "uncertain (only 300 shared sites)"]),
                strings(["Possible match to", "S2 (0.99)"]),
            ]
        );
        assert!(shown.attention);

        let summary = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "contamination":"ok","freemix":"0.0010",
                "contamination_confidence":"uncertain",
                "contamination_confidence_reason":"FREEMIX rests on 300 markers",
                "identity":"checked"
            }}}}"#,
        )
        .unwrap();
        assert!(card("qc", &summary).unwrap().attention);
    }

    /// Step 33's own table for S with these pairs, as a summary with only
    /// the `sample_qc` identity rows.
    fn from_step_33(tag: &str, pairs: &str) -> Summary {
        use og_summary::qc::{FREEMIX_WARN, Inputs, table};
        let d = std::env::temp_dir().join(format!("og-live-thin-{}-{tag}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let (sp, pp) = (d.join("s.samples.tsv"), d.join("s.pairs.tsv"));
        std::fs::write(
            &sp,
            "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\t\
original_pedigree_sex\tgt_depth_mean\tn_hom_ref\tn_het\tn_hom_alt\tp_middling_ab\t\
X_depth_mean\tX_n\tX_hom_ref\tX_het\tX_hom_alt\tY_depth_mean\tY_n\n\
S\tS\t-9\t-9\t1\t-9\t-9\t30.0\t5000\t6000\t4000\t0.010\t15.0\t39\t0\t0\t39\t14.0\t5\n",
        )
        .unwrap();
        std::fs::write(&pp, pairs).unwrap();
        let rows = table(&Inputs {
            sample: "S",
            samples_tsv: sp.to_str().unwrap(),
            pairs_tsv: pp.to_str(),
            freemix_warn: FREEMIX_WARN,
            ..Inputs::default()
        })
        .unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let data = rows
            .iter()
            .filter(|(k, _)| k.contains("identity") || k.contains("same_person"))
            .map(|(k, v)| format!("\"{k}\": \"{v}\""))
            .collect::<Vec<_>>()
            .join(", ");
        Summary::parse(&format!(
            r#"{{"sections":{{"sample_qc":{{"state":"ok","data":{{{data}}}}}}}}}"#
        ))
        .unwrap()
    }

    fn titles(summary: &Summary) -> Vec<(String, String)> {
        let mut found = Vec::new();
        findings(summary, &mut found);
        found.into_iter().map(|f| (f.id, f.title)).collect()
    }

    #[test]
    fn live_callability_card_matches_the_report() {
        // GENEA reads 89.9%, under the 90% bar; GENEB passed on its body but
        // not on an exon; GENEC's own step did not run, GENED's did.
        let summary = Summary::parse(
            r#"{"sections":{"callability":{"state":"ok","data":{
                "min_depth":10,"min_mapq":20,"min_share":0.9,"catalog_genes":120,"read":116,
                "not_read":[
                    {"gene":"GENEA","hgnc_id":"HGNC:1","reasons":["paralog"],"share":0.8988,"status":"not read"},
                    {"gene":"GENEB","hgnc_id":"HGNC:2","reasons":["paralog"],"share":0.95,"status":"exon not read",
                     "worst_exon":{"exon":"GENEB:exon3","share":0.41}}],
                "not_read_owned":[
                    {"gene":"GENEC","owner":"parascopy","owner_step":"35","owner_status":"not run","share":0.3,"status":"not read"},
                    {"gene":"GENED","owner":"pypgx","owner_step":"32","owner_status":"ran","share":0.8,"status":"not read"}],
                "not_on_reference":[]
            }}}}"#,
        )
        .unwrap();
        let shown = card("callability", &summary).unwrap();
        assert_eq!(
            shown.facts[1..],
            [
                strings(["Not read, no other step calls them", "2"]),
                strings(["Not read here, called by a step of their own", "1"]),
                strings(["Not read here, their own step gave no result", "1"]),
            ]
        );
        let table = shown.table.unwrap();
        assert_eq!(
            val(&table, "rows"),
            &Value::Array(vec![
                strings(["GENEC", "not read", "30.0%", "parascopy (step 35 not run)"]),
                strings(["GENED", "not read", "80.0%", "pypgx (step 32 ran)"]),
                strings(["GENEA", "not read", "89.9%", "paralog"]),
                strings([
                    "GENEB",
                    "exon GENEB:exon3 not read, 41.0%",
                    "95.0%",
                    "paralog"
                ]),
            ])
        );

        // A summary from before owner_status has no confirmed result.
        let summary = Summary::parse(
            r#"{"sections":{"callability":{"state":"ok","data":{
                "min_share":0.9,"catalog_genes":120,"read":119,"not_read":[],
                "not_read_owned":[{"gene":"GENED","owner":"pypgx","share":0.8,"status":"not read"}]
            }}}}"#,
        )
        .unwrap();
        assert_eq!(
            card("callability", &summary).unwrap().facts[2..],
            [
                strings(["Not read here, called by a step of their own", "0"]),
                strings(["Not read here, dedicated caller status unknown", "1"]),
            ]
        );
    }

    #[test]
    fn live_callability_shows_body_and_exon_percentage_edges() {
        for (share, display) in [
            (0.8999, "89.9%"),
            (0.89995, "89.9%"),
            (0.9, "90.0%"),
            (0.90004, "90.0%"),
            (0.0, "0.0%"),
            (5e-20, "<0.1%"),
            (0.0009, "<0.1%"),
            (0.001, "0.1%"),
            (1.0, "100.0%"),
            (0.4286, "42.9%"),
        ] {
            let summary = Summary::parse(&format!(
                r#"{{"sections":{{"callability":{{"state":"ok","data":{{
                    "min_share":0.9,"catalog_genes":1,"read":0,"not_read_owned":[],
                    "not_read":[{{"gene":"GENE","reasons":[],"share":{share},"status":"exon not read",
                        "worst_exon":{{"exon":"GENE:exon1","share":{share}}}}}]
                }}}}}}}}"#
            ))
            .unwrap();
            let table = card("callability", &summary).unwrap().table.unwrap();
            let exon = format!("exon GENE:exon1 not read, {display}");
            assert_eq!(
                val(&table, "rows"),
                &Value::Array(vec![strings(["GENE", &exon, display, "."])]),
                "{share}"
            );
        }
    }

    #[test]
    fn live_callability_shows_owned_bodies_and_exons_before_the_table_limit() {
        let ordinary = r#"{"gene":"GENE","reasons":[],"share":0.3,"status":"not read"}"#;
        let genes = (0..201)
            .map(|i| ordinary.replace("GENE", &format!("GENE{i}")))
            .collect::<Vec<_>>()
            .join(",");
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"callability":{{"state":"ok","data":{{
                "min_share":0.9,"catalog_genes":203,"read":0,"not_read":[{genes}],
                "not_read_owned":[
                    {{"gene":"RAN","owner":"pypgx","owner_step":"32","owner_status":"ran",
                      "share":0.89995,"status":"not read",
                      "worst_exon":{{"exon":"RAN:exon2","share":0.4286}}}},
                    {{"gene":"NOTRUN","owner":"parascopy","owner_step":"35","owner_status":"not run",
                      "share":0.95,"status":"exon not read",
                      "worst_exon":{{"exon":"NOTRUN:exon3","share":0.89995}}}}]
            }}}}}}}}"#
        ))
        .unwrap();
        let shown = card("callability", &summary).unwrap();
        let table = shown.table.unwrap();
        let displayed = rows(val(&table, "rows"));
        assert_eq!(
            displayed.len(),
            202,
            "both owned rows and the first 200 ordinary rows"
        );
        assert_eq!(rows(&displayed[201])[0], s("GENE199"));
        assert_eq!(val(&table, "more"), &Value::Int(1));
        assert_eq!(
            &rows(val(&table, "rows"))[..2],
            &[
                strings([
                    "RAN",
                    "exon RAN:exon2 not read, 42.9%",
                    "89.9%",
                    "pypgx (step 32 ran)"
                ]),
                strings([
                    "NOTRUN",
                    "exon NOTRUN:exon3 not read, 89.9%",
                    "95.0%",
                    "parascopy (step 35 not run)"
                ]),
            ]
        );
    }

    #[test]
    fn live_qc_shows_a_thin_pair_as_a_possible_match_beside_a_firm_one() {
        // T: the same person on 12,000 shared sites; U: 0.97 on 300; V:
        // unrelated on 15,000. Identity is `checked`.
        let summary = from_step_33(
            "mixed",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.97\t0\t300\t300\nS\tV\t0.1\t9\t300\t15000\n",
        );
        let shown = card("qc", &summary).unwrap();
        let tail = &shown.facts[shown.facts.len() - 2..];
        assert_eq!(
            tail,
            [
                strings(["The same person as", "T (0.99)"]),
                strings([
                    "Possible match to",
                    "U (0.97) (on fewer than 1,000 shared sites)"
                ]),
            ]
        );
        assert!(shown.attention);
        let t = titles(&summary);
        assert_eq!(
            t.iter()
                .map(|(_, title)| title.as_str())
                .collect::<Vec<_>>(),
            [
                "The same person as T (0.99)",
                "Possible match to U (0.97) (on fewer than 1,000 shared sites)"
            ],
            "{t:?}"
        );
        assert_ne!(t[0].0, t[1].0, "two findings, two ids: {t:?}");

        // Both pairs on enough sites: one firm finding, no possible one.
        let summary = from_step_33(
            "firm",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.95\t0\t300\t1000\n",
        );
        let shown = card("qc", &summary).unwrap();
        assert_eq!(
            shown.facts.last(),
            Some(&strings(["The same person as", "T (0.99), U (0.95)"]))
        );
        let t = titles(&summary);
        assert_eq!(t.len(), 1, "{t:?}");
        assert_eq!(t[0].1, "The same person as T (0.99), U (0.95)");
    }
}
