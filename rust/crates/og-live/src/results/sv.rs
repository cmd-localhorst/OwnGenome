use super::clinvar::text_or_null;
use super::*;
use crate::{state::mito_origin_needs_review, widgets};
use og_render::sections::{
    annotsv, chip, clinvar::D, lpa, mei, mito, mocha, sex_loss, smn1, str as repeats, vntyper,
};
use pycompat::fmt::fixed;

/// A class 4-5 row's benign-set AF for its finding: "no frequency data"
/// when step 05 says AnnotSV gave none, never blank, which would read as
/// rare. Null (no evidence line) for a row from before step 05 wrote its
/// per-record evidence, whatever its AF, so such a finding reads as before.
fn frequency(x: &Value) -> Read<Value> {
    let row = D::new(x, "AnnotSV row");
    if annotsv::no_frequency(&row)? {
        return Ok(s("no frequency data (unknown, not the same as rare)"));
    }
    if !annotsv::has_evidence(&row)? {
        return Ok(Value::Null);
    }
    Ok(match val(x, "population_af") {
        Value::Null => Value::Null,
        af => s(&format!(
            "{} (AnnotSV's aggregate over the benign records listed)",
            text(af)
        )),
    })
}

/// Step 05's `Benign_match` of a row in words, as the card's checks say it
/// ("only larger SVs around it"); null without the key.
fn benign_records(x: &Value) -> Read<Value> {
    Ok(match D::new(x, "AnnotSV row").opt("benign_match")? {
        Some(m) => s(annotsv::benign_match_text(m.string()?)),
        None => Value::Null,
    })
}

fn annotsv_support(summary: &Summary, x: &D<'_>) -> Read<String> {
    annotsv::support_text(x, truthy(val(data(summary, "annotsv"), "consensus")))
}

fn repeat_status(locus: &Value) -> Read<&str> {
    if string(locus, "sizing") == "no_call" {
        return Ok("");
    }
    let status = val(locus, "status");
    if !truthy(status) {
        return Ok("");
    }
    match status {
        Value::Str(s) => Ok(s),
        _ => Err(Malformed("repeat status is not a string".into())),
    }
}

fn repeat_flags(status: &str) -> impl Iterator<Item = &str> {
    status
        .split(',')
        .filter(|x| !x.is_empty() && *x != "normal")
}

fn benign_rfc1(locus: &Value) -> bool {
    string(locus, "locus") == "RFC1"
        && string(val(locus, "rfc1_motif"), "verdict") == "benign_motif"
}

/// Count independently supported expansion-sized alleles. An estimated lower
/// bound can support an expansion without determining its exact size.
fn supported_expansions(locus: &Value) -> usize {
    let Ok(min) = string(locus, "pathologic_min").parse::<u64>() else {
        return 0;
    };
    let intervals: Vec<_> = string(locus, "ci").split('/').collect();
    string(locus, "repeat_count")
        .split('/')
        .zip(string(locus, "allele_sizing").split('/'))
        .enumerate()
        .filter(|&(i, (count, sizing))| {
            let ci = if intervals.len() == 1 {
                intervals[0]
            } else {
                intervals.get(i).copied().unwrap_or("")
            };
            matches!(sizing, "sized" | "in_repeat")
                && count.parse::<u64>().is_ok_and(|n| n >= min)
                && ci
                    .split('-')
                    .next()
                    .and_then(|n| n.parse::<u64>().ok())
                    .is_some_and(|n| n >= min)
        })
        .count()
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "structural-variants" => {
            let m = summary.section("manta").data;
            let dl = summary.section("delly").data;
            let cn = summary.section("cnvpytor").data;
            let sv = summary.section("sv_consensus").data;
            let a = summary.section("annotsv").data;
            out.fact(
                "Manta SVs (total / PASS)",
                format!("{} / {}", default(m, "total", "."), default(m, "pass", ".")),
            );
            out.fact(
                "Delly SVs (total / PASS)",
                format!(
                    "{} / {}",
                    default(dl, "total", "."),
                    default(dl, "pass", ".")
                ),
            );
            out.fact(
                "CNVpytor CNVs (significant)",
                format!(
                    "{} ({})",
                    default(cn, "total", "."),
                    default(cn, "significant", ".")
                ),
            );
            out.fact("Consensus SVs (2+ callers)", cell(val(sv, "consensus")));
            out.fact("AnnotSV class 4 and 5", cell(val(a, "count")));
            let mut rows = Vec::new();
            for x in array(a, "rows")? {
                object_row(x)?;
                let record = D::new(x, "AnnotSV row");
                let mut r = row(x, &["type", "sv", "gt", "length", "acmg_class"]);
                let genes = if matches!(val(x, "genes"), Value::Null) {
                    ".".into()
                } else {
                    annotsv::genes_text(&record)?
                };
                let flags = if record.has("exon_edge") {
                    annotsv::flags(&record)?.join("; ")
                } else {
                    ".".into()
                };
                r.extend([
                    cell(&s(&genes)),
                    cell(&s(&annotsv::support_text(
                        &record,
                        truthy(val(a, "consensus")),
                    )?)),
                    cell(&s(&flags)),
                ]);
                rows.push(r);
            }
            out.table(
                &[
                    "Type", "Where", "Genotype", "Length", "Class", "Genes", "Support", "Checks",
                ],
                rows,
            );
            if truthy(a) {
                // Step 05's per-record evidence and unknown frequencies, said
                // only when a row carries them, as the report says them.
                let d = D::new(a, "sections.annotsv.data");
                if let Some(n) = annotsv::same_size_common(&d)? {
                    out.fact(annotsv::SAME_SIZE_LABEL, n);
                }
                // The SVs step 05's rules moved from class 4 or 5 to class 3
                // (an MHC or repeat-locus call, say): the count and one line
                // each, in the report's words and order, so the move is seen.
                if let Some(down) = d.opt("downgraded")? {
                    out.fact(annotsv::MOVED_LABEL, down.len()?.to_string());
                    out.lines.push(annotsv::MOVED_HEAD.to_owned());
                    for x in down.items()? {
                        out.lines.push(annotsv::moved_text(&x)?);
                    }
                }
                if annotsv::shows_evidence_note(&d)? {
                    out.lines.push(annotsv::BENIGN_EVIDENCE_NOTE.to_owned());
                }
            }
            out.attention = truthy(val(a, "count"));
        }
        "mei" => {
            let d = summary.section("mei").data;
            let sites = array(d, "sites")?;
            out.fact("Insertions called", cell(val(d, "calls")));
            let elements = fields(val(d, "by_element"))
                .map(|(k, v)| format!("{k} {}", text(v)))
                .collect::<Vec<_>>()
                .join(", ");
            out.fact("By element", text_or(&s(&elements), "none"));
            // The call MEGAnE made at the site, so "call filtered out (LC)"
            // names the flagged call as the report does.
            let cells = sites
                .iter()
                .map(|site| {
                    let mut cells = row(
                        site,
                        &[
                            "gene",
                            "element",
                            "condition",
                            "inheritance",
                            "status",
                            "mean_depth",
                            "call",
                        ],
                    );
                    if mei::taf1_candidate(site) {
                        cells[4] = mei::TAF1_CANDIDATE.to_owned();
                    }
                    cells
                })
                .collect();
            out.table(
                &[
                    "Gene",
                    "Element",
                    "Condition",
                    "Inheritance",
                    "Window status",
                    "Depth",
                    "Call",
                ],
                cells,
            );
            out.attention = sites
                .iter()
                .any(|x| !matches!(string(x, "status"), "" | "not seen"));
        }
        "expansions" => {
            let d = summary.section("expansions").data;
            let mut outside = 0;
            let mut rows = Vec::new();
            let mut gauge = Vec::new();
            let mut penetrance = Vec::new();
            for l in array(d, "loci")? {
                object_row(l)?;
                let taf1 = repeats::taf1_reference_repeat(l)?;
                let flagged = !taf1 && repeat_flags(repeat_status(l)?).next().is_some();
                outside += usize::from(flagged);
                let zone = val(l, "zone");
                let clinical = repeats::clinical_status(l)?;
                let withheld = repeats::withheld_in_saved_summary(d, l)?;
                let no_call = string(l, "sizing") == "no_call";
                out.attention |= !no_call
                    && !benign_rfc1(l)
                    && !withheld
                    && !matches!(clinical.as_str(), "normal" | "not_graded")
                    && (flagged || truthy(zone) || !clinical.is_empty());
                let status = if no_call {
                    "no call".to_owned()
                } else {
                    repeats::reading_status(d, l)?
                };
                let shown = match status.as_str() {
                    "" => "not graded".to_owned(),
                    "not graded" | "not sized" | "no call" => status.clone(),
                    _ => format!("\"{status}\""),
                };
                // Stranger reads a count of reduced penetrance as a plain full
                // mutation: the range says what it is.
                let note = if withheld && !taf1 {
                    None
                } else {
                    repeats::clinical_text(l)?.or(repeats::penetrance_text(l)?)
                };
                let shown = match note {
                    Some(p) => format!("{shown}; {p}"),
                    None if benign_rfc1(l) => {
                        "Motif evidence does not support the RFC1 size flag".to_owned()
                    }
                    None => shown,
                };
                let count = if matches!(val(l, "repeat_count"), Value::Str(_)) {
                    repeats::count(l)?
                } else {
                    cell(val(l, "repeat_count"))
                };
                let mut r = vec![cell(val(l, "locus")), cell(&s(&count)), shown];
                if taf1 {
                    r.extend([".".to_owned(), ".".to_owned()]);
                } else {
                    r.extend(row(l, &["normal_max", "pathologic_min"]));
                }
                r.extend(row(l, &["ci", "sizing"]));
                r.push(if truthy(zone) {
                    format!("{} ({})", text(val(l, "zone_label")), text(zone))
                } else {
                    ".".into()
                });
                rows.push(r);
                if !taf1 {
                    gauge.push((l.clone(), status));
                    penetrance.push(val(l, "penetrance").clone());
                }
            }
            out.fact("Loci tested", cell(val(d, "records")));
            out.fact(
                "Outside Stranger's \"normal\"",
                if truthy(val(d, "stranger")) {
                    outside.to_string()
                } else {
                    "Stranger not run".into()
                },
            );
            for (label, key) in [
                ("In an intermediate zone", "intermediate"),
                ("Not sized from short reads", "unsized"),
            ] {
                let value = array(d, key)?
                    .iter()
                    .map(text)
                    .collect::<Vec<_>>()
                    .join(", ");
                out.fact(label, text_or(&s(&value), "none"));
            }
            out.table(
                &[
                    "Locus",
                    "Repeats",
                    "Report interpretation",
                    "Catalog normal max",
                    "Catalog upper cutoff",
                    "95% interval",
                    "Sizing",
                    "Intermediate zone",
                ],
                rows,
            );
            let mut widget = widgets::str_gauge(gauge);
            // person.js names a locus's range of reduced penetrance under its
            // gauge; a locus without one carries no key.
            if let Value::Object(w) = &mut widget
                && let Some(Value::Array(loci)) = w.get_mut("loci")
            {
                for (g, p) in loci.iter_mut().zip(penetrance) {
                    if let Value::Object(g) = g
                        && truthy(&p)
                    {
                        g.insert("penetrance".into(), p);
                    }
                }
            }
            out.extra("widget", widget);
        }
        "vntyper" => {
            let sec = summary.section("vntyper");
            out.facts(
                sec.data,
                &[
                    ("Result", "status"),
                    ("Confidence", "confidence"),
                    ("Mean depth over the repeat", "vntr_mean_depth"),
                ],
            );
            out.lines = vntyper::lines(&sec)?;
            out.attention = matches!(string(sec.data, "status"), "positive" | "possible");
        }
        "mito" => {
            let sec = summary.section("mito");
            let d = sec.data;
            out.facts(
                d,
                &[
                    ("PASS variants on chrM", "pass"),
                    ("Heteroplasmic sites", "heteroplasmic"),
                ],
            );
            let a = val(d, "annotation");
            if let Some(n) = get(a, "clinvar_plp") {
                out.fact("ClinVar pathogenic or likely pathogenic", cell(n));
            }
            let unresolved_filter = get(a, "clinvar_plp_unresolved_filter")
                .filter(|n| num(Some(n)).is_some_and(|n| n > 0.0));
            if let Some(n) = unresolved_filter {
                out.fact(mito::UNRESOLVED_PLP_LABEL, cell(n));
            }
            let sites = array(d, "heteroplasmic_sites")?;
            let flagged = |x: &Value, key: &str| truthy(val(x, key));
            let has_flags = sites
                .iter()
                .any(|x| flagged(x, "origin_edge") || flagged(x, "low_af"));
            let rows = sites
                .iter()
                .map(|x| {
                    let mut row = vec![
                        format!(
                            "m.{}{}>{}",
                            text(val(x, "pos")),
                            text(val(x, "ref")),
                            text(val(x, "alt"))
                        ),
                        num(get(x, "af"))
                            .map_or_else(|| ".".into(), |n| format!("{}%", fixed(n * 100.0, 1))),
                    ];
                    if has_flags {
                        // Same wording as the HTML report's Flags column (og-render mito.rs).
                        let mut flags = Vec::new();
                        if flagged(x, "origin_edge") {
                            flags.push("origin edge");
                        }
                        if flagged(x, "low_af") {
                            flags.push("low AF (<10%)");
                        }
                        row.push(flags.join("; "));
                    }
                    row
                })
                .collect();
            if has_flags {
                out.table(&["Site", "Allele fraction", "Flags"], rows);
            } else {
                out.table(&["Site", "Allele fraction"], rows);
            }
            out.lines = mito::mito_lines(&sec)?;
            out.attention = num(get(a, "clinvar_plp")).is_some_and(|n| n > 0.0)
                || array(d, "confirmed")?
                    .iter()
                    .any(mito::confirmed_sample_call)
                || mito_origin_needs_review(d)
                || unresolved_filter.is_some();
        }
        "lpa" => {
            let sec = summary.section("lpa");
            let d = sec.data;
            let message = string(d, "message");
            let repeats = if string(d, "status") == "estimated" {
                format!(
                    "{} ({})",
                    text(val(d, "kiv2_copies")),
                    lpa::interval_text(
                        message,
                        &text(val(d, "ci95_low")),
                        &text(val(d, "ci95_high"))
                    )
                )
            } else {
                cell(val(d, "status"))
            };
            out.fact("KIV-2 repeats", repeats);
            out.fact("Class", cell(val(d, "class")));
            if truthy(val(d, "null_allele")) {
                out.fact(
                    "KIV-2 4925G>A null allele",
                    smn1::marker_state(val(d, "null_allele"))?,
                );
            }
            out.lines = lpa::lines(&sec)?;
            out.attention = og_summary::lpa::evidence(d).has_signal();
            let mut widget = widgets::lpa(d);
            // The whisker's label says what the interval covers (step 46's
            // message); person.js reads it, a widget without it keeps "95%
            // interval".
            if let (Value::Object(w), Some(label)) = (&mut widget, lpa::interval_label(message)) {
                w.insert("interval".into(), s(label));
            }
            out.extra("widget", widget);
        }
        "chip" => {
            let sec = summary.section("chip");
            let d = sec.data;
            let calls = array(d, "calls")?;
            out.fact("CHIP calls", calls.len().to_string());
            out.fact(
                "Typical detection limit at this depth (VAF)",
                cell(val(d, "median_limit")),
            );
            out.fields_table(
                &["Gene", "Change", "VAF", "Alt reads", "Depth", "Status"],
                calls,
                &[
                    "gene",
                    "protein_change",
                    "vaf",
                    "alt_reads",
                    "depth",
                    "status",
                ],
            );
            out.lines = chip::lines(&sec, &text(val(summary.root(), "sample")))?;
            out.attention = !calls.is_empty();
            out.extra("widget", widgets::chip(array(d, "genes")?, calls));
        }
        "mosaic" => {
            let sec = summary.section("mosaic_sex_loss");
            let d = sec.data;
            let call = string(d, "call");
            let label = match call {
                "not_detected" => "not detected above 10%",
                "gain" => "an extra copy, not a loss",
                "not_estimated" => "not estimated",
                _ => call,
            };
            out.fact(
                text_or(val(d, "chrom"), "chrY or chrX"),
                if label.is_empty() { "." } else { label },
            );
            out.lines.push(text_or(val(d, "reason"), ""));
            out.lines.extend(sex_loss::lines(&sec)?);
            out.attention = matches!(call, "detected" | "gain");
        }
        "mosaic-mca" => {
            let sec = summary.section("mosaic");
            let d = sec.data;
            let calls = array(d, "calls")?;
            out.fact("Status", cell(val(d, "status")));
            out.fact(
                "Calls reported",
                get(d, "calls_reported").map_or_else(|| calls.len().to_string(), cell),
            );
            out.fact("Smallest cell fraction it can see", cell(val(d, "floor")));
            out.fields_table(
                &[
                    "Chromosome",
                    "Start",
                    "End",
                    "Length (Mb)",
                    "Type",
                    "Cell fraction",
                ],
                calls,
                &[
                    "chrom",
                    "start",
                    "end",
                    "length_mb",
                    "type",
                    "cell_fraction",
                ],
            );
            out.lines = mocha::lines(&sec)?;
            out.attention = !calls.is_empty();
        }
        _ => unreachable!(),
    }
    Ok(out)
}

pub(super) fn findings(summary: &Summary, page: bool, found: &mut Vec<Finding>) {
    for x in rows(val(data(summary, "annotsv"), "rows")) {
        add_row(found, "structural-variants", Level::Act, || {
            object_row(x)?;
            let genes = array(x, "genes")?;
            let gene = genes.first().unwrap_or(&Value::Null);
            let all = genes
                .iter()
                .map(|g| match g {
                    Value::Str(t) => Ok(t.as_str()),
                    _ => Err(Malformed("gene is not a string".into())),
                })
                .collect::<Read<Vec<_>>>()?;
            let genes = all.join(", ");
            let kind = text_or(val(x, "type"), "structural change");
            let class = val(x, "acmg_class");
            let gt = val(x, "gt");
            let depth_only = str_val(val(x, "caller")) == "cnvpytor"
                && matches!(str_val(gt), "" | "." | "./." | ".|.");
            let genotype = if depth_only {
                s("unresolved (read-depth evidence)")
            } else {
                gt.clone()
            };
            let sv = val(x, "sv");
            let length = num(get(x, "length"))
                .or_else(|| string(x, "length").trim().parse().ok())
                .filter(|n| n.is_finite())
                .unwrap_or(0.0)
                .abs() as i128;
            let length = pycompat::fmt::int_grouped(length);
            let summary_genes = if genes.is_empty() { "no gene" } else { &genes };
            let evidence = D::new(x, "AnnotSV row");
            let large_cn = annotsv::large_copy_number(str_val(val(x, "type")), str_val(sv));
            let review_depth = annotsv::depth_needs_review(&evidence, large_cn)?;
            let depth = annotsv::depth_text(&evidence, large_cn)?;
            Ok(Some(Finding::new(if text(class) == "5" && !depth_only && !review_depth { Level::Act } else { Level::Review },
                "structural-variants", &["sv", &text_or_null(sv)], format!("Large {kind} over {summary_genes}"),
                format!("A {kind} of {length} bases that AnnotSV ranks class {}. Short reads can misplace large changes: confirm it.", text(class)))
                .gene(gene)
                .genes(&all)
                .detail(text_or(sv, ""))
                .event(EventKey::from_parts(str_val(val(x, "type")), str_val(sv)))
                .evidence("Class", class).evidence("Callers", &s(&annotsv_support(summary, &D::new(x, "AnnotSV row"))?))
                .evidence("Genotype", &genotype)
                .evidence("Independent depth", &depth.as_deref().map_or(Value::Null, s))
                .evidence("Benign records", &benign_records(x)?)
                .evidence_fields(x, &[("Same-size benign record at 1% or more", "clinical_common")])
                .evidence("Benign-set AF", &frequency(x)?)
                .viewer(text_or(sv, "").replace(' ', ""))))
        });
    }
    let expansions = data(summary, "expansions");
    for l in rows(val(expansions, "loci")) {
        add_row(found, "expansions", Level::Act, || {
            object_row(l)?;
            let clinical = repeats::clinical_status(l)?;
            if clinical == "not_graded"
                || clinical == "normal"
                || string(l, "sizing") == "no_call"
                || repeats::withheld_in_saved_summary(expansions, l)?
                || benign_rfc1(l)
            {
                return Ok(None);
            }
            let mut flags = repeat_flags(repeat_status(l)?);
            let first = flags.next();
            if first.is_none() && !truthy(val(l, "zone")) && clinical.is_empty() {
                return Ok(None);
            }
            let full = first
                .filter(|s| s.contains("full"))
                .or_else(|| flags.find(|s| s.contains("full")));
            let what = match full.or(first) {
                Some("pre_mutation") => "catalog intermediate size band".to_owned(),
                Some("full_mutation") => "full-mutation range".to_owned(),
                Some(s) => s.replace('_', " "),
                None => format!("{} range", text_or(val(l, "zone_label"), "intermediate")),
            };
            let count = if truthy(val(l, "repeat_count")) {
                repeats::count(l)?
            } else {
                "not given".into()
            };
            let locus = val(l, "locus");
            let name = text(locus);
            let recessive = matches!(name.as_str(), "RFC1" | "FXN") && full.is_some();
            let expansion_count = if recessive {
                supported_expansions(l)
            } else {
                0
            };
            let needs_second = recessive && expansion_count < 2;
            let note = repeats::clinical_text(l)?;
            let act = (clinical == "action"
                || clinical.is_empty() && note.is_none() && full.is_some())
                && !needs_second;
            let next = if act {
                "See a clinical geneticist."
            } else {
                "Clinical meaning depends on the locus and the quality of the repeat estimate. A genetic counsellor can help interpret the result."
            };
            let sizing = val(l, "allele_sizing");
            // A count Stranger reads as a full mutation can sit in a range of
            // reduced penetrance (HTT 36-39). Each allele is read on its own:
            // the title follows the most severe one, so a pair with an allele
            // above the range (or one not sized) keeps Stranger's reading,
            // and the sentence names the allele of reduced penetrance.
            let alleles = repeats::penetrance_alleles(l)?;
            let (title, said) = if let Some(note) = note {
                // The card retains the source. Keep the compact finding's stored
                // note and the recollection message for older summaries.
                let stored = val(l, "clinical_note");
                let said = if truthy(stored) {
                    format!("{name} has {count} repeats. {}", text(stored))
                } else {
                    format!("The {name} repeat estimate is {count}. {note}")
                };
                (format!("{name} repeat result"), said)
            } else if needs_second {
                let result = if expansion_count == 1 {
                    "This screen supports one expansion-sized allele"
                } else {
                    "This screen cannot establish how many alleles are expanded"
                };
                (
                    format!("{name} repeat evidence to review"),
                    format!(
                        "{name} has {count} estimated repeats. {result}. The associated recessive condition requires a disease-causing change on both copies."
                    ),
                )
            } else {
                match repeats::penetrance_text(l)? {
                    Some(p) if matches!(alleles, Some((_, false))) => (
                        format!("{name} repeat in a reduced-penetrance range"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\", but {p}. {next}"
                        ),
                    ),
                    Some(p) => (
                        format!("{name} repeat in the {what}"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\"; {p}. {next}"
                        ),
                    ),
                    None => (
                        format!("{name} repeat in the {what}"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\". {next}"
                        ),
                    ),
                }
            };
            Ok(Some(
                Finding::new(
                    if act { Level::Act } else { Level::Review },
                    "expansions",
                    &["str", &text_or_null(locus)],
                    title,
                    said,
                )
                .gene(locus)
                .detail(format!("{name} {count} repeats"))
                .evidence("Repeats", &s(&count))
                .evidence_fields(
                    l,
                    &[
                        ("95% interval", "ci"),
                        ("Stranger upper cutoff", "pathologic_min"),
                        ("Reduced penetrance", "penetrance"),
                    ],
                )
                .evidence(
                    "Sizing",
                    if truthy(sizing) {
                        sizing
                    } else {
                        val(l, "sizing")
                    },
                ),
            ))
        });
    }
    let vn = data(summary, "vntyper");
    let status = string(vn, "status");
    if matches!(status, "positive" | "possible") {
        found.push(
            Finding::new(
                if status == "positive" {
                    Level::Act
                } else {
                    Level::Review
                },
                "vntyper",
                &["muc1", status],
                format!("MUC1 kidney gene: {status}"),
                format!(
                    "VNtyper reads the MUC1 repeat as {status}; it needs a clinical confirmation."
                ),
            )
            .gene(&s("MUC1"))
            .evidence("Confidence", val(vn, "confidence")),
        );
    }
    let lp = data(summary, "lpa");
    let lpa_evidence = og_summary::lpa::evidence(lp);
    if lpa_evidence.has_signal() {
        found.push(
            Finding::new(
                Level::Review,
                "lpa",
                &["lpa"],
                "Genetic finding associated with higher Lp(a)",
                lpa_evidence.message(),
            )
            .gene(&s("LPA"))
            .evidence_fields(lp, &[("KIV-2 repeats", "kiv2_copies"), ("Class", "class")]),
        );
    }
    for c in rows(val(data(summary, "chip"), "calls")) {
        add_row(found, "chip", Level::Review, || {
            object_row(c)?;
            let gene = val(c, "gene");
            let change = val(c, "protein_change");
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "chip",
                    &["chip", &text_or_null(gene), &text_or_null(change)],
                    format!("Possible CHIP finding in {}", text(gene)),
                    format!(
                        "The {} {} variant was detected in the sampled DNA. An inherited variant and an acquired clone can produce similar read counts. A CHIP diagnosis requires clinical assessment.",
                        text(gene),
                        text_or(change, "")
                    ),
                )
                .gene(gene)
                .evidence("VAF", val(c, "vaf"))
                .evidence("Reads", &s(&format!("{} of {}", text(val(c, "alt_reads")), text(val(c, "depth")))))
                .evidence("Interpretation", val(c, "note")),
            ))
        });
    }
    for c in rows(val(data(summary, "mosaic"), "calls")) {
        add_row(found, "mosaic-mca", Level::Review, || {
            object_row(c)?;
            let kind = text_or(val(c, "type"), "change");
            let chrom = val(c, "chrom");
            let start = val(c, "start");
            let fraction = val(c, "cell_fraction");
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "mosaic-mca",
                    &["mca", &text_or_null(chrom), &text_or_null(start)],
                    format!("A {kind} on {} in some blood cells", text(chrom)),
                    format!(
                        "MoChA sees a {kind} of {} Mb on {} in a share of the blood cells ({}).",
                        text(val(c, "length_mb")),
                        text(chrom),
                        text(fraction)
                    ),
                )
                .evidence(
                    "Where",
                    &s(&format!(
                        "{}:{}-{}",
                        text(chrom),
                        text(start),
                        text(val(c, "end"))
                    )),
                )
                .evidence("Cell fraction", fraction),
            ))
        });
    }
    let listed = if page { 3 } else { usize::MAX };
    for x in rows(val(data(summary, "exomiser"), "genes"))
        .iter()
        .take(listed)
    {
        add_row(found, "exomiser", Level::Review, || {
            object_row(x)?;
            let gene = val(x, "gene");
            let title = if page {
                format!(
                    "Symptom ranking: {} ranks {}",
                    text(gene),
                    text(val(x, "rank"))
                )
            } else {
                format!("Symptom ranking: {}", text(gene))
            };
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "exomiser",
                    &["exomiser", &text_or_null(gene)],
                    title,
                    "A ranking to bring to a clinical geneticist, not a diagnosis.",
                )
                .gene(gene)
                .evidence_fields(x, &[("Score", "exomiser_score"), ("Inheritance", "moi")]),
            ))
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(sections: &str) -> Summary {
        Summary::parse(&format!(r#"{{"sections": {{{sections}}}}}"#)).unwrap()
    }

    fn findings_of(summary: &Summary) -> Vec<Finding> {
        let mut found = Vec::new();
        findings(summary, true, &mut found);
        found
    }

    #[test]
    fn unresolved_mito_observations_get_review_attention_without_attribution() {
        const ANNOTATED: &str = r#"{"pos":"3243","ref":"A","alt":"G",
            "clinvar_significance":"Pathogenic","origin_unresolved":true}"#;
        const UNCERTAIN: &str = r#"{"pos":"9000","ref":"A","alt":"G",
            "clinvar_significance":"Uncertain_significance"}"#;
        let catalog = |filter: &str| {
            format!(
                r#"{{"hgvs":"m.3243A>G","gene":"MT-TL1","disease":"Test condition","clinvar_id":"1",
                    "pmids":"1","note":"Synthetic call","af":"0.6","filter":"{filter}",
                    "origin_unresolved":true}}"#
            )
        };
        for (label, annotated, catalog, review) in [
            ("ClinVar P/LP", ANNOTATED, String::new(), true),
            ("Passing catalog", "", catalog("PASS"), true),
            ("Failed catalog", "", catalog("base_qual"), false),
            (
                "Unresolved allele filter",
                "",
                catalog("unresolved_allele_filter"),
                false,
            ),
            ("Uncertain annotation", UNCERTAIN, String::new(), false),
            ("No retained finding", "", String::new(), false),
        ] {
            let raw = format!(
                r#"{{"state":"ok","data":{{
                    "contamination_note":"The origin of disease-associated variants is unresolved.",
                    "annotation":{{"source":"VEP","clinvar_plp":0,"variants":[{annotated}]}},
                    "confirmed":[{catalog}]
                }}}}"#
            );
            let summary = parse(&format!(r#""mito":{raw}"#));
            let shown = card("mito", &summary).unwrap();
            let section = pycompat::json::loads(&raw).unwrap();
            let (headline, tone) =
                crate::state::headline("mito", Some(&section), &summary).unwrap();
            assert_eq!(
                (shown.attention, tone),
                (review, if review { "attention" } else { "info" }),
                "{label}"
            );
            assert!(
                shown
                    .facts
                    .contains(&strings(["ClinVar pathogenic or likely pathogenic", "0",]))
            );
            assert!(shown.lines.iter().any(|line| {
                line == "Confirmed disease variants (assets/mito_confirmed.tsv): 0"
            }));
            if review {
                assert!(headline.contains("origin is unresolved"), "{headline}");
            }
        }
    }

    fn mito_review_card(fields: &str) -> (Adapter, (String, &'static str)) {
        let raw = format!(r#"{{"state":"ok","data":{{{fields}}}}}"#);
        let summary = parse(&format!(r#""mito":{raw}"#));
        let shown = card("mito", &summary).unwrap();
        let section = pycompat::json::loads(&raw).unwrap();
        let headline = crate::state::headline("mito", Some(&section), &summary).unwrap();
        (shown, headline)
    }

    #[test]
    fn mito_review_includes_catalog_deletions_with_unresolved_origin() {
        let (shown, (headline, tone)) = mito_review_card(
            r#""deletions":{"total":1,"list_floor_pct":1.0,"listed":[{
                "bkp5":8469,"bkp3":13447,"length":4977,"level_pct":0.4,
                "known":{"disease":"Test condition","clinvar_id":"1","hgvs":"m.8470_13446del","pmids":"1"},
                "origin_unresolved":true
            }]}"#,
        );
        assert_eq!((shown.attention, tone), (true, "attention"));
        assert!(headline.contains("origin is unresolved"), "{headline}");

        let (shown, (_, tone)) = mito_review_card(
            r#""deletions":{"total":1,"list_floor_pct":1.0,"listed":[{
                "bkp5":1000,"bkp3":2000,"length":999,"level_pct":1.4
            }]}"#,
        );
        assert_eq!((shown.attention, tone), (false, "info"));
    }

    #[test]
    fn mito_review_includes_clinvar_observations_with_unresolved_filters() {
        let (shown, (headline, tone)) = mito_review_card(
            r#""annotation":{"source":"VEP","clinvar_plp":0,"clinvar_plp_unresolved_filter":1,
                "variants":[{"pos":"3243","ref":"A","alt":"G","clinvar_significance":"Pathogenic",
                             "filter":"unresolved_allele_filter"}]}"#,
        );
        assert_eq!((shown.attention, tone), (true, "attention"));
        assert!(
            headline.contains("allele filters are unresolved"),
            "{headline}"
        );
        assert!(
            shown
                .facts
                .contains(&strings(["ClinVar pathogenic or likely pathogenic", "0",]))
        );
        assert!(shown.facts.contains(&strings([
            "ClinVar P/LP observations with unresolved allele filters",
            "1",
        ])));
    }

    #[test]
    fn possible_chip_keeps_the_inherited_variant_evidence() {
        let summary = parse(
            r#""chip":{"state":"ok","data":{"calls":[
              {"gene":"IDH2","protein_change":"R140Q","vaf":"0.300","alt_reads":"9","depth":"30",
               "note":"possible clonal haematopoiesis (not a diagnosis): hotspot R140; 9 of 30 reads also fit an inherited heterozygous variant"}
            ]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        let row = &found[0];
        assert_eq!(row.title, "Possible CHIP finding in IDH2");
        assert!(row.text.contains("sampled DNA"));
        assert!(!row.text.contains("blood cells"));
        assert!(
            evidence_of(row)
                .iter()
                .any(|line| line
                    .contains("9 of 30 reads also fit an inherited heterozygous variant"))
        );
    }

    #[test]
    fn large_sv_depth_changes_attention_without_changing_the_class() {
        for (fields, level, wording) in [
            ("", Level::Review, "Independent depth not assessed"),
            (
                r#", "independent_depth_status": "missing""#,
                Level::Review,
                "Independent depth missing",
            ),
            (
                r#", "independent_depth_status": "inconclusive""#,
                Level::Review,
                "Independent depth inconclusive",
            ),
            (
                r#", "independent_depth_status": "conflicting", "independent_depth_ratio": 1.01"#,
                Level::Review,
                "Independent depth conflicting",
            ),
            (
                r#", "independent_depth_status": "supported", "independent_depth_ratio": 1.50"#,
                Level::Act,
                "Independent depth supported",
            ),
        ] {
            let summary = parse(&format!(
                r#""annotsv": {{"state": "ok", "data": {{"consensus": null, "rows": [
                {{"type": "DUP", "sv": "chr1:1000-2500000", "gt": "0/1", "length": "2499000",
                  "acmg_class": "5", "genes": ["TEST"], "caller": "delly", "support": 1,
                  "population_af": null {fields}}}]}}}}"#
            ));
            let found = findings_of(&summary);
            assert_eq!(found.len(), 1);
            let row = &found[0];
            assert_eq!(row.level, level, "{wording}");
            assert!(row.text.contains("class 5"), "{}", row.text);
            assert!(evidence_of(row).iter().any(|e| e.contains(wording)));
        }
    }

    /// The live card and finding say "no frequency data", tell the
    /// aggregate AF from the same-size record, and count those records; a
    /// row from before the evidence columns reads as before.
    #[test]
    fn live_sv_shows_unknown_frequency_and_the_per_record_evidence() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 2, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "gt": "0/1", "length": "-4000", "acmg_class": "4",
                 "genes": ["G1"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": null, "population_source": "no frequency data",
                 "common": false, "benign_match": "none", "clinical_common": "no"},
                {"type": "DEL", "sv": "chr3:1000-9000", "gt": "0/1", "length": "-8000", "acmg_class": "5",
                 "genes": ["G3"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": 0.05, "population_source": "gnomAD-SV_v4.1",
                 "common": true, "benign_match": "same", "clinical_common": "yes"}]}}"#,
        );
        let shown = card("structural-variants", &summary).unwrap();
        let table = shown.table.unwrap();
        let rows = val(&table, "rows");
        let checks = |i: usize| match rows {
            Value::Array(r) => text(&list(&r[i]).last().cloned().unwrap_or(Value::Null)),
            _ => String::new(),
        };
        assert_eq!(
            checks(0),
            "benign-set AF: no frequency data (unknown, not the same as rare); benign records: \
             none listed, same-size record at 1% or more: no"
        );
        assert_eq!(
            checks(1),
            "benign-set AF 0.05 (gnomAD-SV_v4.1; the highest AF of the benign records listed, \
             larger SVs around it included), common; benign records: one of about the same size, \
             same-size record at 1% or more: yes"
        );
        assert!(
            shown.facts.contains(&strings([
                "Calls with a confirmed same-size benign record at 1% or more",
                "1"
            ])),
            "{:?}",
            shown.facts
        );
        assert_eq!(shown.lines, [annotsv::BENIGN_EVIDENCE_NOTE]);

        let found = findings_of(&summary);
        let evidence = |i: usize| {
            found[i]
                .evidence
                .iter()
                .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
                .collect::<Vec<_>>()
        };
        assert!(
            evidence(0).contains(
                &"Benign-set AF: no frequency data (unknown, not the same as rare)".into()
            ),
            "{:?}",
            evidence(0)
        );
        assert!(
            evidence(1).contains(&"Same-size benign record at 1% or more: yes".into()),
            "{:?}",
            evidence(1)
        );

        // Control: a row from before step 05 wrote the evidence.
        let old = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "4", "genes": ["G1"],
                 "caller": "manta", "support": 1, "exon_edge": "no", "population_af": null,
                 "population_source": ""}]}}"#,
        );
        let shown = card("structural-variants", &old).unwrap();
        assert!(shown.lines.is_empty(), "{:?}", shown.lines);
        assert_eq!(shown.facts.len(), 5, "{:?}", shown.facts);
        let found = findings_of(&old);
        assert!(
            !found[0]
                .evidence
                .iter()
                .any(|e| text(&list(e)[0]).starts_with("Benign-set")),
            "{:?}",
            found[0].evidence
        );
    }

    /// The evidence of a finding as "label: value" lines.
    fn evidence_of(f: &Finding) -> Vec<String> {
        f.evidence
            .iter()
            .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
            .collect()
    }

    #[test]
    fn cnvpytor_class_five_with_unresolved_genotype_stays_review() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 2, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5",
                 "genes": ["G1"], "caller": "cnvpytor", "support": 1, "gt": "./."},
                {"type": "DEL", "sv": "chr1:6000-10000", "acmg_class": "5",
                 "genes": ["G1"], "caller": "cnvpytor", "support": 1, "gt": "0/1"}]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found[0].level, Level::Review);
        assert!(
            evidence_of(&found[0])
                .iter()
                .any(|e| e.contains("unresolved (read-depth evidence)"))
        );
        assert_eq!(found[1].level, Level::Act);
    }

    /// A legacy row (no per-record evidence, no "no frequency data" marker)
    /// with a numeric AF gains no new evidence line: its finding reads as
    /// before step 05 wrote the columns.
    #[test]
    fn live_sv_legacy_numeric_af_adds_no_evidence_line() {
        let old = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr2:2000-2500", "acmg_class": "4", "genes": ["G1"],
                 "caller": "manta", "support": 1, "exon_edge": "no", "population_af": 0.05,
                 "population_source": "gnomAD-SV_v4.1", "common": true}]}}"#,
        );
        let found = findings_of(&old);
        let evidence = evidence_of(&found[0]);
        assert!(
            !evidence
                .iter()
                .any(|e| e.starts_with("Benign") || e.starts_with("Same-size")),
            "{evidence:?}"
        );
    }

    /// A finding names step 05's Benign_match in words, as the card does:
    /// "only larger SVs around it" is what tells a contained match with no
    /// same-size common record from a same-size one.
    #[test]
    fn live_sv_finding_names_the_benign_match() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr2:2000-2500", "gt": "0/1", "length": "-500", "acmg_class": "4",
                 "genes": ["G1"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": 0.05, "population_source": "gnomAD-SV_v4.1",
                 "common": true, "benign_match": "contained", "clinical_common": "no"}]}}"#,
        );
        let evidence = evidence_of(&findings_of(&summary)[0]);
        assert!(
            evidence.contains(&"Benign records: only larger SVs around it".into()),
            "{evidence:?}"
        );
        assert!(
            evidence.contains(&"Same-size benign record at 1% or more: no".into()),
            "{evidence:?}"
        );
    }

    /// The card counts confirmed same-size matches and says how many the
    /// evidence could not assess, so every row unknown never reads as a bare
    /// 0; its caveat names no count the card does not show.
    #[test]
    fn live_sv_same_size_count_says_confirmed_and_not_assessed() {
        let row = |sv: &str| {
            format!(
                r#"{{"type": "DEL", "sv": "{sv}", "acmg_class": "4", "genes": ["G1"],
                    "caller": "manta", "support": 1, "exon_edge": "no", "population_af": 0.05,
                    "population_source": "gnomAD-SV_v4.1", "common": true,
                    "benign_match": "same", "clinical_common": "unknown"}}"#
            )
        };
        let summary = parse(&format!(
            r#""annotsv": {{"state": "ok", "data": {{"count": 2, "consensus": null, "rows": [{}, {}]}}}}"#,
            row("chr1:1000-5000"),
            row("chr3:1000-9000")
        ));
        let shown = card("structural-variants", &summary).unwrap();
        assert!(
            shown.facts.contains(&strings([
                "Calls with a confirmed same-size benign record at 1% or more",
                "0, not assessed: 2"
            ])),
            "{:?}",
            shown.facts
        );
        assert_eq!(shown.lines.len(), 1, "{:?}", shown.lines);
        assert!(
            !shown.lines[0].contains("common count"),
            "{:?}",
            shown.lines
        );
    }

    /// The MEI table names the call MEGAnE flagged, beside its status, and
    /// shows a site with too few reads as not assessed, including older summaries.
    #[test]
    fn live_mei_names_the_filtered_call_and_the_site_not_assessed() {
        let summary = parse(
            r#""mei": {"state": "ok", "data": {"calls": 1, "by_element": {"SVA": 1}, "sites": [
                {"gene": "FKTN", "element": "SVA", "condition": "FCMD", "inheritance": "AR",
                 "status": "call filtered out (LC)", "mean_depth": "30.0",
                 "call": "chr9:105639660 SVA_F 1 copy LC"},
                {"gene": "TAF1", "element": "SVA", "condition": "XDP", "inheritance": "XL",
                 "status": "not callable", "mean_depth": "4.0", "call": "."}]}}"#,
        );
        let shown = card("mei", &summary).unwrap();
        let table = shown.table.unwrap();
        assert_eq!(text(list(val(&table, "columns")).last().unwrap()), "Call");
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let row = |i: usize| list(&rows[i]).iter().map(text).collect::<Vec<_>>();
        assert_eq!(
            row(0)[4..],
            [
                "call filtered out (LC)",
                "30.0",
                "chr9:105639660 SVA_F 1 copy LC"
            ]
        );
        assert_eq!(row(1)[4], "not assessed");
        assert!(shown.attention);
    }

    /// The range of reduced penetrance `og summary collect` puts on an HTT
    /// locus with a sized count of 36 to 39.
    const PEN: &str = r#", "penetrance": "36-39", "penetrance_label": "reduced penetrance (may or may not cause Huntington disease; full penetrance from 40)", "penetrance_citation": "GeneReviews""#;

    /// The invented counts of a mixed HTT pair: one allele in the range of
    /// reduced penetrance, the other above it, a full mutation.
    const MIXED: &str = "38/42";

    /// Invented controls: one count of reduced penetrance; one full
    /// mutation (of 42, and of 40, the first count of full penetrance).
    const REDUCED: &str = "17/38";
    const FULL: &str = "17/42";
    const FULL_40: &str = "17/40";

    /// A summary whose only expansions locus is HTT with `counts` (sized,
    /// flagged by Stranger as a full mutation) and `extra` keys.
    fn htt(counts: &str, extra: &str) -> Summary {
        let ci = counts
            .split('/')
            .map(|c| format!("{c}-{c}"))
            .collect::<Vec<_>>()
            .join("/");
        parse(&format!(
            r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                "loci": [{{"locus": "HTT", "repeat_count": "{counts}", "status": "full_mutation",
                "normal_max": "26", "pathologic_min": "36", "ci": "{ci}", "sizing": "sized",
                "allele_sizing": "sized/sized", "zone": ""{extra}}}], "unsized": [],
                "intermediate": []}}}}"#
        ))
    }

    /// An HTT count of reduced penetrance says so in the table, the gauge
    /// and the finding; a count of 40 reads as before.
    #[test]
    fn live_htt_of_reduced_penetrance_says_so() {
        let summary = htt(REDUCED, PEN);
        let shown = card("expansions", &summary).unwrap();
        let table = shown.table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        assert_eq!(
            text(&list(&rows[0])[2]),
            "\"full_mutation\"; 38 repeats in 36-39: reduced penetrance (may or may not cause \
             Huntington disease; full penetrance from 40)"
        );
        let widget = shown.extra.get("widget").unwrap();
        assert_eq!(
            text(val(&list(val(widget, "loci"))[0], "penetrance")),
            "36-39"
        );
        let found = findings_of(&summary);
        assert_eq!(found[0].title, "HTT repeat in a reduced-penetrance range");
        assert!(
            found[0]
                .text
                .contains("but 38 repeats in 36-39: reduced penetrance"),
            "{}",
            found[0].text
        );

        let summary = htt(FULL_40, "");
        let shown = card("expansions", &summary).unwrap();
        let widget = shown.extra.get("widget").unwrap();
        assert!(get(&list(val(widget, "loci"))[0], "penetrance").is_none());
        let found = findings_of(&summary);
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
    }

    #[test]
    fn a_shared_repeat_interval_supports_each_sized_allele() {
        let count = 400;
        let summary = parse(&format!(
            r#""expansions":{{"state":"ok","data":{{"loci":[
              {{"locus":"FXN","repeat_count":"{count}/{count}","ci":"{count}-{count}",
               "allele_sizing":"sized/sized","pathologic_min":"66"}}
            ]}}}}"#
        ));
        let loci = array(summary.section("expansions").data, "loci").unwrap();
        assert_eq!(supported_expansions(&loci[0]), 2);
    }

    #[test]
    fn normal_repeat_clinical_status_does_not_raise_attention() {
        let count = 30;
        for (clinical, expected) in [("normal", false), ("review", true)] {
            let summary = parse(&format!(
                r#""expansions": {{"state":"ok","data":{{"records":1,"stranger":true,
                    "loci":[{{"locus":"FMR1","repeat_count":"{count}/{count}","status":"normal",
                    "normal_max":"44","pathologic_min":"201","ci":"30-30/30-30",
                    "sizing":"sized","allele_sizing":"sized/sized","zone":"",
                    "clinical_status":"{clinical}","clinical_note":"Synthetic note"}}],
                    "unsized":[],"intermediate":[]}}}}"#
            ));
            assert_eq!(card("expansions", &summary).unwrap().attention, expected);
        }
    }

    #[test]
    fn live_repeat_results_require_clinical_evidence_before_action() {
        let repeat_in = |locus: &str, extra: &str, section: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "{locus}", "repeat_count": "9/400", "status": "full_mutation",
                    "normal_max": "33", "pathologic_min": "66", "ci": "9-9/400-400",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": ""{extra}}}],
                    "unsized": [], "intermediate": []{section}}}}}"#
            ))
        };
        let repeat = |locus: &str, extra: &str| repeat_in(locus, extra, "");
        let benign = repeat("RFC1", r#", "rfc1_motif": {"verdict": "benign_motif"}"#);
        assert!(findings_of(&benign).is_empty());
        let dmd = repeat(
            "DMD",
            r#", "clinical_status": "not_graded", "clinical_note": "Disease link refuted.""#,
        );
        assert!(findings_of(&dmd).is_empty());
        for locus in ["DMD", "DIP2B", "NIPA1", "GOLGA8A"] {
            let saved = repeat(locus, "");
            assert!(findings_of(&saved).is_empty(), "{locus}");
            assert!(!card("expansions", &saved).unwrap().attention, "{locus}");
            // A current collector withholds by STRchive source ID, so a row
            // it left graded (another catalog) keeps its finding.
            let current = repeat_in(locus, "", r#", "withheld_by_source": true"#);
            assert_eq!(findings_of(&current).len(), 1, "{locus}");
            assert!(card("expansions", &current).unwrap().attention, "{locus}");
            // Only a boolean true marks a current summary.
            for marker in [
                r#", "withheld_by_source": false"#,
                r#", "withheld_by_source": "false""#,
            ] {
                assert!(
                    findings_of(&repeat_in(locus, "", marker)).is_empty(),
                    "{locus} {marker}"
                );
            }
        }
        let current_dmd = repeat_in(
            "DMD",
            r#", "clinical_status": "not_graded", "clinical_note": "Disease link refuted.""#,
            r#", "withheld_by_source": true"#,
        );
        assert!(findings_of(&current_dmd).is_empty());
        let legacy = repeat(
            "DIP2B",
            r#", "clinical_note": "Confirm the saved clinical grade.""#,
        );
        let table = card("expansions", &legacy).unwrap().table.unwrap();
        assert!(!format!("{table:?}").contains("Confirm the saved clinical grade"));
        let table = card("expansions", &current_dmd).unwrap().table.unwrap();
        assert!(format!("{table:?}").contains("Disease link refuted"));
        let fxn = findings_of(&repeat("FXN", ""));
        assert_eq!(fxn.len(), 1);
        assert!(matches!(fxn[0].level, Level::Review));
        assert!(
            fxn[0].text.contains("one expansion-sized allele"),
            "{}",
            fxn[0].text
        );
        let fmr1 = repeat(
            "FMR1",
            r#", "clinical_status": "review", "clinical_note": "Confirm the repeat size.",
                "clinical_citation": "https://example.org/fmr1""#,
        );
        let found = findings_of(&fmr1);
        assert_eq!(found.len(), 1);
        assert_eq!(
            found[0].text, "FMR1 has 9/400 repeats. Confirm the repeat size.",
            "the finding names no source; the expansions card does"
        );
        let numeric = repeat(
            "FMR1",
            r#", "clinical_status": "review", "clinical_note": 42,
                "clinical_citation": "https://example.org/fmr1""#,
        );
        assert_eq!(findings_of(&numeric)[0].text, "FMR1 has 9/400 repeats. 42");
        let table = card("expansions", &fmr1).unwrap().table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let row = text(&list(&rows[0])[2]);
        assert!(
            row.contains("Confirm the repeat size. (https://example.org/fmr1)"),
            "{row}"
        );
    }

    #[test]
    fn old_prnp_and_zfhx3_flags_use_review_and_request_original_evidence() {
        for (gene, counts, grade, note) in [
            ("PRNP", "4/5", "full_mutation", "four octapeptides"),
            ("PRNP", "4/9", "full_mutation", "four octapeptides"),
            (
                "ZFHX3",
                "21/44",
                "pre_mutation",
                "reported in people with SCA4",
            ),
        ] {
            let summary = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"loci": [{{"locus": "{gene}",
                    "repeat_count": "{counts}", "status": "{grade}", "sizing": "sized"}}]}}}}"#
            ));
            let found = findings_of(&summary);
            assert_eq!(found.len(), 1, "{gene}: {counts}");
            assert_eq!(found[0].level, Level::Review);
            assert!(found[0].text.contains(note));
            assert!(found[0].text.contains("Refresh this summary"));
            assert!(!found[0].text.contains("premutation"));
            assert!(!found[0].text.contains("full-mutation"));
        }
    }

    #[test]
    fn taf1_reference_repeat_and_nearby_mobile_element_do_not_form_a_disease_finding() {
        let expansion = r#""expansions": {"state": "ok", "data": {"records": 1, "stranger": true,
            "loci": [{"locus": "TAF1", "repeat_count": "40", "status": "full_mutation", "sizing": "sized"}],
            "flagged": [{"locus": "TAF1", "repeat_count": "40", "status": "full_mutation"}]}}"#;
        let insertion = r#""mei": {"state": "ok", "data": {"sites": [{"gene": "TAF1", "element": "SVA",
            "condition": "XDP", "inheritance": "XL", "status": "seen", "mean_depth": "45", "call": "SVA chrX:71440512"}]}}"#;
        for summary in [parse(expansion), parse(&format!("{expansion},{insertion}"))] {
            assert!(findings_of(&summary).is_empty());
            let table = card("expansions", &summary).unwrap().table.unwrap();
            let first = &list(val(&table, "rows"))[0];
            assert_eq!(text(&list(first)[1]), "40");
            let interpretation = text(&list(first)[2]);
            assert!(interpretation.contains("reference repeat only"));
            assert!(interpretation.contains("outside the disease-associated TAF1 SVA"));
            assert!(!interpretation.contains("full_mutation"));
            let lines = repeats::text(&summary).unwrap().join("\n");
            assert!(lines.contains("reference repeat only"));
            assert!(!lines.contains("Repeat results to review"));
            assert!(!lines.contains("full_mutation"));
        }
        let summary = parse(&format!("{expansion},{insertion}"));
        let table = card("mei", &summary).unwrap().table.unwrap();
        let row = &list(val(&table, "rows"))[0];
        assert_eq!(text(&list(row)[4]), mei::TAF1_CANDIDATE);
        assert!(
            mei::lines(&summary.section("mei"))
                .unwrap()
                .iter()
                .any(|line| line.contains(mei::TAF1_CANDIDATE))
        );
    }

    #[test]
    fn lrp12_saved_repeat_flags_prompt_refresh_without_a_clinical_grade() {
        for (count, raw) in [
            ("20/49", "pre_mutation"),
            ("20/58", "pre_mutation"),
            ("20/85", "full_mutation"),
        ] {
            let summary = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "LRP12", "repeat_count": "{count}", "status": "{raw}",
                    "normal_max": "45", "pathologic_min": "85", "sizing": "sized",
                    "allele_sizing": "sized/sized", "zone": ""}}],
                    "unsized": [], "intermediate": []}}}}"#
            ));
            let found = findings_of(&summary);
            assert_eq!(found[0].level, Level::Review);
            assert!(found[0].text.contains("Refresh this summary"));
            assert!(found[0].text.contains("from 50 repeats"));
            assert!(!found[0].text.contains("premutation"));
            assert!(!found[0].text.contains("passed on"));
            let table = card("expansions", &summary).unwrap().table.unwrap();
            let rows = list(val(&table, "rows"));
            let shown = text(&list(&rows[0])[2]);
            assert!(shown.contains("clinical significance uncertain"));
            assert!(shown.contains("Refresh this summary"));
        }
    }

    #[test]
    fn live_uses_clinical_repeat_notes_and_does_not_reuse_unqualified_flags() {
        for name in ["C9ORF72", "ATXN8OS"] {
            let saved = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"loci": [{{"locus": "{name}",
                    "repeat_count": "12/40", "sizing": "sized", "status": "full_mutation"}}]}}}}"#
            ));
            let findings = findings_of(&saved);
            assert_eq!(findings.len(), 1);
            assert_eq!(findings[0].level, Level::Review);
            assert!(findings[0].text.contains("Refresh the repeat section"));
        }
        let no_call = parse(
            r#""expansions": {"state": "ok", "data": {"loci": [
            {"locus": "C9ORF72", "repeat_count": ".", "sizing": "no_call", "status": "normal"}]}}"#,
        );
        assert!(findings_of(&no_call).is_empty());
        let catalog_only = parse(
            r#""expansions": {"state": "ok", "data": {"loci": [
            {"locus": "TBP", "repeat_count": "20/44", "sizing": "sized", "status": "pre_mutation"}]}}"#,
        );
        let findings = findings_of(&catalog_only);
        assert!(findings[0].text.contains("catalog intermediate size band"));
        assert!(!findings[0].text.contains("passed on"));
    }

    /// Each sized HTT allele is read on its own: in a mixed pair the
    /// finding keeps the full-mutation reading of the allele above the
    /// range and names the other as reduced penetrance. Controls: a pair
    /// with only a count of reduced penetrance, and one with only a full
    /// mutation.
    #[test]
    fn live_htt_mixed_pair_keeps_the_full_mutation_reading() {
        let found = findings_of(&htt(MIXED, PEN));
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
        assert!(
            found[0].text.contains(
                "Stranger reads it as \"full-mutation range\"; 38 repeats in 36-39: reduced \
                 penetrance (may or may not cause Huntington disease; full penetrance from 40). \
                 See a clinical geneticist."
            ),
            "{}",
            found[0].text
        );
        assert!(!found[0].text.contains(", but "), "{}", found[0].text);

        let found = findings_of(&htt(REDUCED, PEN));
        assert_eq!(found[0].title, "HTT repeat in a reduced-penetrance range");
        let found = findings_of(&htt(FULL, ""));
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
        assert!(!found[0].text.contains("reduced"), "{}", found[0].text);
    }

    /// The KIV-2 fact and the whisker say the interval covers read sampling
    /// only; a message from before keeps "95% interval".
    #[test]
    fn live_lpa_labels_the_interval_read_sampling() {
        let at = |message: &str| {
            parse(&format!(
                r#""lpa": {{"state": "ok", "data": {{"status": "estimated", "kiv2_copies": "29.4",
                    "ci95_low": "23.8", "ci95_high": "35.8", "class": "typical", "message": "{message}",
                    "advice": ".", "flag": "", "flag_text": "."}}}}"#
            ))
        };
        let shown = card(
            "lpa",
            &at(
                "about 29 KIV-2 repeats in total over both copies (95% interval for read \
                 sampling, 23.8 to 35.8; aligner or library bias not included): typical",
            ),
        )
        .unwrap();
        assert_eq!(
            shown.facts[0],
            strings([
                "KIV-2 repeats",
                "29.4 (95% interval for read sampling only, 23.8 to 35.8)"
            ])
        );
        let widget = shown.extra.get("widget").unwrap();
        assert_eq!(
            text(val(widget, "interval")),
            "95% interval for read sampling only"
        );

        let shown = card("lpa", &at("ok")).unwrap();
        assert_eq!(
            shown.facts[0],
            strings(["KIV-2 repeats", "29.4 (95% interval 23.8 to 35.8)"])
        );
        assert!(get(shown.extra.get("widget").unwrap(), "interval").is_none());
    }
}
