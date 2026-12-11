//! Group b of `og summary collect`: the clinical sections. ClinVar, the
//! carrier list, PharmCAT, CPIC, pypgx, Cyrius, CPSR, the clinical filter
//! with its ACMG secondary-findings tier, the ACMG card of its own
//! (`acmg_sf`, step 06), slivar, and the `cyp2d6` block.
//!
//! Each input is read once: the ClinVar hits VCF feeds the ClinVar
//! section, the ACMG card, the ACMG tier, the carrier list and CPSR's call
//! floor; the clinical VCF feeds the record count, the ACMG card and the
//! ACMG tier; AnnotSV's table
//! and step 35's copy-number tables feed both two-hit readings. The
//! sections are read one at a time, so the peak memory is the biggest
//! section's, not the sum.

use super::acmg::{self, ClinicalVcf};
use super::acmg_card::{self, AcmgCard};
use super::carrier::Carrier;
use super::clinical::{Clinical, Slivar};
use super::clinvar::{ClinVar, Floor, HitsVcf, has_array_header};
use super::cpsr::{self, Cpsr};
use super::model::{Section, Spec, Summary};
use super::pgx::{Cpic, Cyp2d6, Cyrius, PgxFileStamp, PharmCat, Pypgx, read_pharmcat_report};
use super::phase::{Context, Scope};
use super::scan::FolderIndex;
use super::sections::{Data, SampleQc};
use super::two_hits::{self, DeletionInputs};
use super::{Folder, Input, Read, read_at, with_mtime};
use std::fs;
use std::io::ErrorKind;

/// The sections `og summary collect --only b` reads, in summary.json's order.
pub const GROUP_B: [Spec; 10] = [
    Spec {
        key: "clinvar",
        title: "ClinVar screen",
        step: "06",
    },
    Spec {
        key: "carrier",
        title: "Carrier list",
        step: "06",
    },
    Spec {
        key: "acmg_sf",
        title: "ACMG secondary findings",
        step: "06",
    },
    Spec {
        key: "pharmcat",
        title: "PharmCAT",
        step: "07",
    },
    Spec {
        key: "cpic",
        title: "CPIC drug-gene recommendations",
        step: "27",
    },
    Spec {
        key: "pypgx",
        title: "pypgx",
        step: "32",
    },
    Spec {
        key: "cyrius",
        title: "Cyrius (CYP2D6)",
        step: "21",
    },
    Spec {
        key: "cpsr",
        title: "Cancer predisposition (CPSR)",
        step: "17",
    },
    Spec {
        key: "clinical",
        title: "Clinical variant filter",
        step: "23",
    },
    Spec {
        key: "slivar",
        title: "Variant prioritization (slivar)",
        step: "31",
    },
];

/// Reads the folder into the summary of group b. An error is a run status
/// or a manifest that is there and cannot be read.
pub fn collect(input: &Input) -> Result<Summary, String> {
    let folder = Folder::open(input)?;
    let sections = read(input, &folder);
    let cyp2d6 = cyp2d6(input, &folder.index, &sections);
    let s = pycompat::mtime::escape(&input.sample);
    // The run block is group a's: the declared sex from the command line,
    // the run status, the manifest or step 33's table, the first that has one.
    let qc_declared = folder
        .index
        .first(&[format!("qc/{s}_sample_qc.tsv")])
        .and_then(|rel| {
            let p = crate::join(&input.sample_dir, rel);
            let rows = super::sections::read_tsv(&p).ok()?;
            SampleQc::read(&p, &rows)
                .ok()?
                .declared_sex()
                .map(str::to_owned)
        });
    let declared_sex = super::declared(input, &folder, qc_declared.as_deref());
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64());
    Ok(Summary {
        sample: input.sample.clone(),
        generated_utc: super::time::utc_minute(now).unwrap_or_default(),
        run: folder.run,
        manifest: folder.manifest,
        secondary_findings: folder.secondary_findings,
        declared_sex,
        sections,
        cyp2d6,
    })
}

fn add_overlaps(
    context: &mut Context,
    source: &str,
    file: &str,
    read: impl FnOnce(&mut super::text::EvidenceRows) -> Result<Vec<two_hits::Deletion>, String>,
) {
    if let Some(records) = context.evidence.read_file(Scope::All, source, file, read) {
        context.extra.extend(records);
    }
}

/// Missing producer output cannot establish that an eligible locus has no overlap.
fn read_structural_evidence(
    folder: &Folder,
    sample: &str,
    dir: &str,
    assets: &str,
    tables: &str,
    context: &mut Context,
    deletions: &DeletionInputs,
) {
    let tools: Option<Vec<_>> = folder
        .manifest
        .as_ref()
        .and_then(|m| m.value("run", "tools"))
        .map(|s| {
            s.split(|c: char| c == ',' || c.is_ascii_whitespace())
                .filter(|s| !s.is_empty())
                .collect()
        })
        .filter(|t: &Vec<_>| !t.is_empty());
    let status = |step: &str| {
        folder
            .run
            .as_ref()
            .and_then(|r| r.steps.get(step))
            .map(String::as_str)
    };
    // The shell runner records every core producer, including explicit skips.
    // A hand-run step or an older partial status cannot establish the run plan.
    if tools.is_none()
        && !["04", "05", "15", "18", "19", "22", "35", "35b"]
            .iter()
            .all(|n| status(n).is_some())
    {
        context.evidence.gap(
            Scope::All,
            "SV/CN producer plan",
            "run_manifest.tsv or logs/run_status.tsv",
            "the expected sources are unknown",
        );
    }
    let expected = |tool: &str, step| {
        tools.as_ref().is_some_and(|t| t.contains(&tool))
            || status(step).is_some_and(|s| !s.starts_with("skipped"))
    };
    for step in [
        "04", "04a", "04b", "04c", "05", "15", "18", "19", "22", "35", "35b", "50", "51",
    ] {
        if let Some(state) = status(step).filter(|s| *s != "ok" && !s.starts_with("skipped")) {
            context.evidence.gap(
                Scope::All,
                &format!("SV/CN producer step {step}"),
                "logs/run_status.tsv",
                state,
            );
        }
    }
    let output = |paths: &[String]| folder.index.first(paths).map(|rel| crate::join(dir, rel));
    let mut vcf = |source: &str, paths: &[String], required: bool| {
        let mut found = false;
        // Check all present aliases as an old alias can still describe a veto.
        for rel in paths {
            if let Some(path) = output(std::slice::from_ref(rel)) {
                found = true;
                add_overlaps(context, source, rel, |rows| {
                    two_hits::read_sv_overlaps(&path, false, rows)
                });
            }
        }
        if !found && required {
            context.evidence.gap(
                Scope::All,
                source,
                &paths.join(" or "),
                "expected VCF is missing",
            );
        }
    };
    vcf(
        "Manta",
        &[
            "manta/results/variants/diploidSV.vcf.gz".into(),
            "manta2/results/variants/diploidSV.vcf.gz".into(),
            "manta/diploidSV.vcf.gz".into(),
        ],
        expected("manta", "04"),
    );
    vcf(
        "Manta/Duphold",
        &[
            "manta/results/variants/diploidSV.raw.vcf.gz".into(),
            "manta/results/variants/candidateSV.vcf.gz".into(),
            "manta2/results/variants/diploidSV.raw.vcf.gz".into(),
            "manta2/results/variants/candidateSV.vcf.gz".into(),
            format!("duphold/{sample}_sv_duphold.vcf"),
        ],
        false,
    );
    vcf(
        "Duphold",
        &[
            format!("duphold/{sample}_sv_filtered.vcf.gz"),
            format!("sv_filtered/{sample}_sv_filtered.vcf.gz"),
        ],
        expected("duphold", "15"),
    );
    vcf(
        "AnnotSV",
        &[format!("annotsv/{sample}_annotsv_input.vcf")],
        expected("annotsv", "05"),
    );
    vcf(
        "SURVIVOR",
        &[format!("sv_merged/{sample}_sv_consensus.vcf.gz")],
        expected("survivor_merge", "22"),
    );
    vcf(
        "Delly",
        &[format!("delly/{sample}_sv.vcf.gz")],
        expected("delly", "19"),
    );
    vcf(
        "TIDDIT",
        &[format!("sv_tiddit/{sample}_sv.vcf.gz")],
        expected("tiddit", "04a"),
    );
    vcf(
        "GRIDSS",
        &[format!("sv_gridss/{sample}_gridss.vcf.gz")],
        expected("gridss", "04b"),
    );
    vcf(
        "Sniffles2",
        &[format!("sv_sniffles/{sample}_sv.vcf.gz")],
        expected("sniffles2", "04c"),
    );
    vcf(
        "MEGAnE",
        &[format!("mei/{sample}_megane.vcf")],
        expected("mei", "50"),
    );
    vcf(
        "CNVpytor",
        &[format!("cnvpytor/{sample}_cnvs.vcf.gz")],
        expected("cnvpytor", "18"),
    );
    let cnv_txt = format!("cnvpytor/{sample}_cnvs.txt");
    if let Some(path) = output(std::slice::from_ref(&cnv_txt)) {
        add_overlaps(context, "CNVpytor", &cnv_txt, |rows| {
            two_hits::read_cnv_overlaps(&path, rows)
        });
    } else if expected("cnvpytor", "18") {
        context.evidence.gap(
            Scope::All,
            "CNVpytor",
            &cnv_txt,
            "expected calls are missing",
        );
    }
    let checked = format!("annotsv/{sample}_sv_class4_5_checked.tsv");
    match &deletions.annotsv {
        Ok(None) if expected("annotsv", "05") => {
            context
                .evidence
                .gap(Scope::All, "AnnotSV", &checked, "expected table is missing")
        }
        Err(reason) => context
            .evidence
            .gap(Scope::All, "AnnotSV", &checked, reason),
        Ok(_) => (),
    }

    let cn_file = format!("paralogs/{sample}_cn_intervals.tsv");
    match &deletions.step35 {
        Ok(None) if expected("parascopy", "35") => context.evidence.gap(
            Scope::All,
            "Step 35 copy-number evidence",
            &cn_file,
            "the producer has no usable output",
        ),
        Err(reason) => {
            context
                .evidence
                .gap(Scope::All, "Step 35 copy-number evidence", &cn_file, reason)
        }
        Ok(_) => (),
    }
    if expected("parascopy", "35") {
        two_hits::check_step35_files(output, sample, assets, tables, &mut context.evidence);
    }

    let mosaic_file = format!("mosaic/{sample}_mocha.tsv");
    let stats_file = format!("mosaic/{sample}_mocha_summary.tsv");
    let mosaic = output(std::slice::from_ref(&mosaic_file));
    let stats = output(std::slice::from_ref(&stats_file));
    match (mosaic, stats) {
        (Some(path), Some(stats)) => {
            context
                .evidence
                .read_file(Scope::All, "MoChA", &stats_file, |rows| {
                    two_hits::read_mosaic_status(&stats, rows)
                });
            add_overlaps(context, "MoChA", &mosaic_file, |rows| {
                two_hits::read_mosaic_overlaps(&path, rows)
            });
        }
        (None, None) if !expected("mocha", "51") => (),
        (calls, stats) => context.evidence.gap(
            Scope::All,
            "MoChA",
            if calls.is_none() {
                &mosaic_file
            } else {
                &stats_file
            },
            if stats.is_none() && calls.is_none() {
                "calls and summary are missing"
            } else {
                "expected output is missing"
            },
        ),
    }
    let paraphase = format!("paralogs/{sample}_paraphase_copy_number.tsv");
    if expected("paraphase", "35b") || output(std::slice::from_ref(&paraphase)).is_some() {
        context.evidence.gap(
            Scope::All,
            "Paraphase",
            &paraphase,
            "expected copy-number evidence has no verifiable target spans",
        );
    }
}

/// Reads the sections of group b, in [`GROUP_B`] order.
pub fn read(input: &Input, folder: &Folder) -> Vec<Section> {
    let d = input.sample_dir.as_str();
    let index = &folder.index;
    let s = pycompat::mtime::escape(&input.sample);
    let raw = input.sample.as_str();
    let file = |rel: &str| -> (String, String) { (crate::join(d, rel), rel.to_owned()) };
    let find = |pats: &[String]| index.first(pats).map(file);
    let one = |p: String| find(&[p]);

    // The shared inputs, each read once.
    let mut context = Context::production(&input.assets);
    let indexcov = find(&[
        "indexcov/indexcov-indexcov.ped".into(),
        "indexcov/*-indexcov.ped".into(),
    ]);
    if let Some((path, rel)) = &indexcov
        && let Some(cn) =
            context
                .evidence
                .read_file(Scope::X, "Measured X copy number", rel, |rows| {
                    super::sections::SexCheck::read_sample(path, Some(raw), rows)
                })
    {
        context.copies = (cn.cn_chrx.parse().ok(), cn.cn_chry.parse().ok());
    }
    let mut hits = one(format!("clinvar/{s}_clinvar_hits.vcf")).map(|(p, rel)| {
        context
            .evidence
            .read_rows(Scope::All, "ClinVar hits", &rel, |rows| {
                HitsVcf::read_with_rows(p, rel.clone(), rows)
            })
    });
    let hide = !folder.secondary_findings;
    if hide
        && let Some(HitsVcf {
            read: Ok((_, records)),
            ..
        }) = &mut hits
    {
        records.retain(|row| {
            !row.get(7).is_some_and(|info| {
                super::text::info_map(info)
                    .get("GENEINFO")
                    .is_some_and(|gene| crate::secondary_findings::hides(gene))
            })
        });
    }
    if hits.is_some() {
        let sample_vcf = format!("clinvar/{s}_pass.vcf.gz");
        let indexed = format!("{sample_vcf}.tbi");
        if let Some((path, rel)) = one(sample_vcf.clone()) {
            if let Some(records) = hits.as_ref().and_then(|h| h.read.as_ref().ok()) {
                let result = if index.allows(format!("{path}.tbi")) {
                    context.load_sites(&path, raw, &records.1, &rel)
                } else {
                    Err("no usable .tbi index in the sample folder".into())
                };
                if let Err(reason) = result {
                    let file = if one(indexed.clone()).is_none() {
                        &indexed
                    } else {
                        &sample_vcf
                    };
                    context
                        .evidence
                        .gap(Scope::All, "Normalized sample sites", file, &reason);
                }
            }
            add_overlaps(&mut context, "Normalized sample SV/CN", &rel, |rows| {
                two_hits::read_sv_overlaps(&path, true, rows)
            });
        } else {
            context.evidence.gap(
                Scope::All,
                "Normalized sample sites and SV/CN",
                &sample_vcf,
                "expected VCF is missing",
            );
        }
        if let Some((path, rel)) = one(format!("vcf/{s}.vcf.gz")) {
            add_overlaps(&mut context, "Sample SV/CN", &rel, |rows| {
                two_hits::read_sv_overlaps(&path, true, rows)
            });
        }
        if context.copies.0.is_none_or(|cn| !cn.is_finite()) {
            context.evidence.gap(
                Scope::X,
                "Measured X copy number",
                indexcov
                    .as_ref()
                    .map_or("indexcov/*-indexcov.ped", |(_, rel)| rel),
                "no usable X measurement for the sample",
            );
        }
    }
    let phase_file = format!("slivar/{s}_compound_het_pairs.tsv");
    let phase_result = match one(phase_file.clone()) {
        Some((path, _))
            if folder.run.as_ref().is_none_or(|r| {
                r.steps.get("31").is_none_or(|s| s == "ok")
                    && r.started_epoch
                        .zip(pycompat::mtime::mtime(&path).ok())
                        .is_none_or(|(started, m)| !super::model::is_stale(m, started))
            }) =>
        {
            context.load_phase(&path, raw, &phase_file)
        }
        Some(_) => Err("phase output is stale or step 31 did not complete".into()),
        None => Err("read-backed phase output is missing".into()),
    };
    if let Err(reason) = phase_result {
        context.evidence.gap(
            Scope::Phase,
            "OwnGenome read-backed phase",
            &phase_file,
            &reason,
        );
    }
    let clinical_table = one(format!("clinical/{s}_clinical_summary.tsv"));
    let clinical_vcf_at = one(format!("clinical/{s}_clinical.vcf.gz"));
    let checked_file = format!("annotsv/{s}_sv_class4_5_checked.tsv");
    let annotsv = context
        .evidence
        .read_rows(Scope::All, "AnnotSV", &checked_file, |rows| {
            two_hits::read_annotsv_with_rows(
                one(checked_file.clone()),
                one(format!("sv_merged/{s}_sv_consensus.vcf.gz")).map(|(p, _)| p),
                rows,
            )
        });
    let deletions = DeletionInputs {
        annotsv,
        step35: two_hits::read_step35(
            d,
            raw,
            &input.assets,
            &input.tables,
            index,
            &mut context.evidence,
        ),
    };
    if hits.is_some() {
        read_structural_evidence(
            folder,
            &s,
            d,
            &input.assets,
            &input.tables,
            &mut context,
            &deletions,
        );
    }
    let side = |rel: &str| one(rel.to_owned());

    // One section at a time, so the peak memory is the biggest section's.
    let clinvar: Read = match &hits {
        None => Ok(None),
        Some(h) => ClinVar::read_with_visibility(h, &side, &s, hide, index)
            .and_then(|data| with_mtime(&h.path, h.rel.clone(), Data::ClinVar(data))),
    };
    let clinical_vcf = clinical_vcf_at
        .as_ref()
        .map(|(v, _)| ClinicalVcf::read_with_visibility(v, hide));
    // The card follows step 06: it needs the hits, not step 23.
    let step23 = folder
        .run
        .as_ref()
        .and_then(|r| r.steps.get("23"))
        .map(String::as_str);
    // Match the section's stale rule for evidence reused by another step.
    let earlier_mtime = |step: &str, path: &str| {
        let run = folder.run.as_ref()?;
        let started = run.started_epoch?;
        if run.steps.get(step).is_some_and(|status| status == "ok") {
            return None;
        }
        pycompat::mtime::mtime(path)
            .ok()
            .filter(|&mtime| super::model::is_stale(mtime, started))
    };
    let earlier_clinical = clinical_vcf_at
        .as_ref()
        .and_then(|(path, _)| earlier_mtime("23", path));
    let earlier_vcf = earlier_clinical.and_then(super::time::utc_minute);
    let cpsr_hits = hits
        .as_ref()
        .filter(|hits| earlier_mtime("06", &hits.path).is_none());
    let acmg_sf: Read = match (hide, &hits) {
        (false, Some(h)) => AcmgCard::read_with_context(
            &acmg_card::Inputs {
                assets: &input.assets,
                hits: h,
                clinical: clinical_vcf.as_ref(),
                deletions: &deletions,
                step23,
                earlier_vcf,
            },
            &context,
        )
        .and_then(|c| with_mtime(&h.path, h.rel.clone(), Data::AcmgSf(c))),
        _ => Ok(None),
    };
    let clinical: Read = match clinical_table.clone().or_else(|| clinical_vcf_at.clone()) {
        None => Ok(None),
        Some((p, rel)) => {
            let vcf = clinical_vcf.as_ref();
            let tier = acmg::Inputs {
                assets: &input.assets,
                hits: hits.as_ref().map(|h| &h.read),
                clinical: vcf,
                deletions: &deletions,
            };
            Clinical::read_with_context(
                clinical_table.as_ref().map(|(p, _)| p.as_str()),
                vcf,
                (!hide).then_some(&tier),
                &context,
            )
            .and_then(|data| with_mtime(&p, rel, Data::Clinical(data)))
        }
    };
    let rest = read_rest(
        RestCtx {
            input,
            s: &s,
            index,
            find: &find,
            cpsr_hits,
        },
        &hits,
        clinical_vcf
            .as_ref()
            .filter(|_| earlier_clinical.is_none())
            .and_then(|vcf| vcf.as_ref().ok()),
        &deletions,
        hide,
        &context,
    );
    let [carrier, pharmcat, cpic, pypgx, cyrius, cpsr, slivar] = rest;
    let reads = [
        clinvar, carrier, acmg_sf, pharmcat, cpic, pypgx, cyrius, cpsr, clinical, slivar,
    ];
    GROUP_B
        .iter()
        .zip(reads)
        .map(|(spec, r)| Section::new(*spec, r, folder.run.as_ref()))
        .collect()
}

/// The `cyp2d6` block: CPIC, pypgx and Cyrius side by side, with step 36's
/// row. `None` when `sections` lack one of the three.
pub fn cyp2d6(input: &Input, index: &FolderIndex, sections: &[Section]) -> Option<Cyp2d6> {
    let s = pycompat::mtime::escape(&input.sample);
    let d = input.sample_dir.as_str();
    let sec = |k: &str| sections.iter().find(|x| x.spec.key == k);
    let consensus = index
        .first(&[format!("pgx_consensus/{s}_pgx_consensus.tsv")])
        .map(|rel| (crate::join(d, rel), rel.to_owned()));
    match (sec("cpic"), sec("pypgx"), sec("cyrius")) {
        (Some(c), Some(p), Some(y)) => Some(Cyp2d6::new(c, p, y, consensus, d)),
        _ => None,
    }
}

/// Finds a section's file: the full path and the path in the folder.
type Find<'a> = dyn Fn(&[String]) -> Option<(String, String)> + 'a;

struct RestCtx<'a> {
    input: &'a Input,
    s: &'a str,
    index: &'a FolderIndex,
    find: &'a Find<'a>,
    cpsr_hits: Option<&'a HitsVcf>,
}

/// The seven sections read on the calling thread, in order.
fn read_rest(
    ctx: RestCtx<'_>,
    hits: &Option<HitsVcf>,
    clinical: Option<&ClinicalVcf>,
    deletions: &DeletionInputs,
    hide: bool,
    context: &super::phase::Context,
) -> [Read; 7] {
    let RestCtx {
        input,
        s,
        index,
        find,
        cpsr_hits,
    } = ctx;
    let one = |p: String| find(&[p]);
    let carrier = match hits {
        None => Ok(None),
        Some(h) => Carrier::read_with_context(&input.assets, &h.read, deletions, context)
            .and_then(|c| with_mtime(&h.path, h.rel.clone(), Data::Carrier(c))),
    };
    let [pharmcat, cpic, pypgx] = read_pgx(input, s, index, find);
    let cyrius = read_at(
        find(&[
            format!("cyrius/{s}_cyp2d6.tsv"),
            "cyrius/*_cyp2d6.tsv".to_owned(),
        ]),
        |p| Cyrius::read(p).map(Data::Cyrius),
    );
    let html = find(&[
        format!("cpsr/{s}.cpsr.grch38.html"),
        "cpsr/*.cpsr.*.html".to_owned(),
    ]);
    let tsv = find(&[
        format!("cpsr/{s}.cpsr.grch38.classification.tsv.gz"),
        "cpsr/*.cpsr.*.classification.tsv.gz".to_owned(),
    ]);
    let cpsr = read_at(tsv.clone().or_else(|| html.clone()), |_| {
        let floor = match cpsr_hits {
            None => Ok(Floor::default()),
            Some(h) => h.read.as_ref().map(|(f, _)| *f).map_err(Clone::clone),
        };
        let primary_vcf = find(&[format!("vcf/{s}.vcf.gz"), format!("vcf/{s}.vcf")]);
        let array = match primary_vcf {
            Some((path, _)) => has_array_header(&path),
            None => cpsr_hits.is_some_and(|h| has_array_header(&h.path)),
        };
        Cpsr::read_with_call_evidence(
            &cpsr::Inputs {
                hide_secondary: hide,
                html: html.as_ref().map(|(p, _)| p.clone()),
                tsv: tsv.as_ref().map(|(p, _)| p.clone()),
                floor,
                cdna: one(format!("cpsr/{s}_cpsr_cdna_check.tsv")).map(|(p, _)| p),
            },
            cpsr_hits,
            clinical,
            array,
        )
        .map(Data::Cpsr)
    });
    let slivar_table = one(format!("slivar/{s}_slivar_summary.tsv"));
    let slivar_vcf = if slivar_table.is_none() {
        one(format!("slivar/{s}_prioritized.vcf.gz"))
    } else {
        None
    };
    let slivar = read_at(slivar_table.clone().or(slivar_vcf.clone()), |_| {
        Slivar::read_with_index(
            slivar_table.as_ref().map(|(p, _)| p.as_str()),
            slivar_vcf.as_ref().map(|(p, _)| p.as_str()),
            &input.sample,
            hide,
            index,
        )
        .map(Data::Slivar)
    });
    [carrier, pharmcat, cpic, pypgx, cyrius, cpsr, slivar]
}

fn read_pgx(input: &Input, s: &str, index: &FolderIndex, find: &Find<'_>) -> [Read; 3] {
    let chosen = pharmcat_at(index, input);
    let pharmcat = chosen.as_ref().map_err(Clone::clone).and_then(|file| {
        let Some(file) = file else { return Ok(None) };
        let data = PharmCat::from_bytes(&file.path, file.read_bytes()?)?;
        Ok(Some((
            file.rel.clone(),
            file.stamp.mtime(),
            Data::PharmCat(data),
        )))
    });
    let mut cpic = (|| {
        let Some((path, rel)) = find(&[format!("cpic/{s}_phenotypes.tsv")]) else {
            return Ok(None);
        };
        let file = chosen.as_ref().map_err(Clone::clone)?;
        if file.as_ref().is_some_and(|file| file.mixed_layouts) {
            // A malformed winner in a mixed layout cannot identify the
            // report that produced earlier guidance.
            pharmcat.as_ref().map_err(Clone::clone)?;
        }
        let report_mtime = file.as_ref().map(|file| file.stamp.mtime_ns());
        let (data, stamp) = Cpic::read_with_index(&path, &input.sample, index, report_mtime)?;
        Ok(Some((rel, stamp.mtime(), Data::Cpic(data))))
    })();
    let mut pypgx = (|| {
        let Some((path, rel)) = find(&[format!("pypgx/{s}_pypgx_summary.tsv")]) else {
            return Ok(None);
        };
        let report_mtime = match (&chosen, &pharmcat) {
            (Ok(Some(file)), Ok(Some(_))) => Some(file.stamp.mtime_ns()),
            _ => None,
        };
        let (data, stamp) = Pypgx::read_with_index(&path, &input.sample, index, report_mtime)?;
        Ok(Some((rel, stamp.mtime(), Data::Pypgx(data))))
    })();
    let has_comparison =
        matches!(&pypgx, Ok(Some((_, _, Data::Pypgx(data)))) if data.comparison.is_some());
    if (matches!(&cpic, Ok(Some(_))) || has_comparison)
        && let Ok(file) = &chosen
        && let Err(why) = check_selected_report(index, input, file.as_ref())
    {
        if matches!(&cpic, Ok(Some(_))) {
            cpic = Err(why);
        }
        if let Ok(Some((_, _, Data::Pypgx(data)))) = &mut pypgx {
            data.comparison = None;
        }
    }
    [pharmcat, cpic, pypgx]
}

const CHANGED_PHARMCAT_REPORT: &str =
    "The selected PharmCAT report changed while the summary was being read. Run step 27 again.";

struct PharmcatFile {
    path: String,
    rel: String,
    stamp: PgxFileStamp,
    mixed_layouts: bool,
}

impl PharmcatFile {
    fn read_bytes(&self) -> Result<Vec<u8>, String> {
        let (raw, stamp) = read_pharmcat_report(&self.path)?;
        if stamp != self.stamp {
            return Err(CHANGED_PHARMCAT_REPORT.into());
        }
        Ok(raw)
    }
}

fn check_selected_report(
    index: &FolderIndex,
    input: &Input,
    original: Option<&PharmcatFile>,
) -> Result<(), String> {
    match (original, pharmcat_at(index, input)) {
        (None, Ok(None)) => Ok(()),
        (Some(old), Ok(Some(new))) if old.rel == new.rel && old.stamp == new.stamp => Ok(()),
        (_, Err(why)) => Err(format!("{CHANGED_PHARMCAT_REPORT} {why}")),
        _ => Err(CHANGED_PHARMCAT_REPORT.into()),
    }
}

/// Scan the two report directories again when checking the winner. The
/// collection index predates files another process publishes during the read.
/// Like the Bash CPIC script, select the newest report, considering exact
/// and alternate sample names in both layouts. Equal times require equal bytes.
fn pharmcat_at(index: &FolderIndex, input: &Input) -> Result<Option<PharmcatFile>, String> {
    let preferred = format!("{}.report.json", input.sample);
    let mut reports = Vec::new();
    let mut layouts = 0;
    for dir in ["pharmcat", "vcf"] {
        let folder = crate::join(&input.sample_dir, dir);
        if !index.allows(&folder) {
            continue;
        }
        let entries = match fs::read_dir(&folder) {
            Ok(entries) => entries,
            Err(e) if matches!(e.kind(), ErrorKind::NotFound | ErrorKind::NotADirectory) => {
                continue;
            }
            Err(e) => return Err(format!("{dir}: {e}")),
        };
        let mut names = Vec::new();
        for entry in entries {
            let name = entry.map_err(|e| format!("{dir}: {e}"))?.file_name();
            let Ok(name) = name.into_string() else {
                continue;
            };
            let rank = if name == preferred {
                0
            } else if name.starts_with('.') {
                continue;
            } else if name.ends_with(".report.json") {
                1
            } else if name.ends_with("_pharmcat.json") {
                2
            } else {
                continue;
            };
            names.push((rank, name));
        }
        names.sort_unstable();
        let before = reports.len();
        for (_, name) in names {
            let rel = format!("{dir}/{name}");
            let path = crate::join(&input.sample_dir, &rel);
            if !index.allows(&path) {
                continue;
            }
            let meta = match fs::metadata(&path) {
                Ok(meta) if meta.is_file() => meta,
                Ok(_) => continue,
                Err(e) if e.kind() == ErrorKind::NotFound => continue,
                Err(e) => return Err(format!("{rel}: {e}")),
            };
            reports.push(PharmcatFile {
                stamp: PgxFileStamp::from_metadata(&meta),
                path,
                rel,
                mixed_layouts: false,
            });
        }
        layouts += usize::from(reports.len() != before);
    }
    reports.sort_by_key(|f| std::cmp::Reverse(f.stamp.mtime_ns()));
    let mut reports = reports.into_iter();
    let Some(mut newest) = reports.next() else {
        return Ok(None);
    };
    newest.mixed_layouts = layouts == 2;
    let mut tied = reports
        .take_while(|file| file.stamp.mtime_ns() == newest.stamp.mtime_ns())
        .peekable();
    if tied.peek().is_some() {
        let expected = newest.read_bytes()?;
        for file in tied {
            if file.read_bytes()? != expected {
                return Err(format!(
                    "Conflicting PharmCAT reports have the same newest modification time: {} and {}. Run step 07 again.",
                    newest.rel, file.rel
                ));
            }
        }
    }
    Ok(Some(newest))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;
    use pycompat::json::Value;
    use std::time::{Duration, UNIX_EPOCH};

    fn dated(dir: &Dir, rel: &str, text: &str, seconds: u64) -> String {
        let path = dir.put(rel, text);
        std::fs::OpenOptions::new()
            .write(true)
            .open(&path)
            .unwrap()
            .set_modified(UNIX_EPOCH + Duration::from_secs(seconds))
            .unwrap();
        path
    }

    fn input(dir: &Dir) -> Input {
        Input {
            sample: "S".into(),
            sample_dir: dir.0.display().to_string(),
            declared_sex: None,
            assets: String::new(),
            group: super::super::Group::B,
            tables: String::new(),
        }
    }

    fn cpsr_call_quality(summary: &Summary) -> (Value, Option<Value>) {
        let section = summary
            .sections
            .iter()
            .find(|s| s.spec.key == "cpsr")
            .unwrap();
        let Some(Data::Cpsr(cpsr)) = &section.data else {
            panic!("expected CPSR data")
        };
        let comparison = cpsr.table.as_ref().unwrap().compare.as_ref().unwrap();
        let [Value::Object(row)] = comparison.plp.as_slice() else {
            panic!("expected a CPSR finding")
        };
        (
            row["low_confidence"].clone(),
            row.get("call_evidence").cloned(),
        )
    }

    #[test]
    fn cpsr_uses_current_call_evidence_when_the_clinical_vcf_is_earlier() {
        let dir = Dir::new("cpsr-clinical-freshness");
        let mut input = input(&dir);
        input.assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into();
        let started = 1_762_000_000;
        let clinical = "clinical/S_clinical.vcf.gz";
        let hits = "clinvar/S_clinvar_hits.vcf";
        let run = "logs/run_status.tsv";
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let hit = "chr13\t32340300\t.\tG\tA\t50\tPASS\tGENEINFO=BRCA2:675\tGT:GQ:DP:AD\t0/1:40:30:15,15\n";
        let unverified = format!(
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Feature|CANONICAL|MANE_SELECT\">\n{header}chr13\t32340300\t.\tG\tA\t50\tPASS\tCSQ=A|stop_gained|HIGH|BRCA2|T1|YES|NM_1\tGT\t0/1\n"
        );
        dated(&dir, clinical, &unverified, started - 1);
        dated(&dir, hits, &format!("{header}{hit}"), started + 1);
        dated(
            &dir,
            "cpsr/S.cpsr.grch38.classification.tsv.gz",
            "VAR_ID\tSYMBOL\tCLASSIFICATION\tDP_CONTROL\n13_32340300_G_A\tBRCA2\tPathogenic\t30\n",
            started + 1,
        );
        let quality = || cpsr_call_quality(&collect(&input).unwrap());
        let held = (
            Value::Bool(true),
            Some(Value::Str(og_clinvar::MISSING_READ_QUALITY.to_owned())),
        );
        // Saved folders without run status still use their readable evidence.
        assert_eq!(quality(), held);
        dated(
            &dir,
            run,
            &format!("meta\tstarted_epoch\t{started}\nstep\t06\tok\nstep\t23\tfailed (exit 1)\n"),
            started + 1,
        );
        assert_eq!(quality(), (Value::Bool(false), None));
        dated(&dir, clinical, &unverified, started + 1);
        assert_eq!(quality(), held);
        dated(&dir, clinical, &unverified, started - 1);
        let hit = hit.replace("0/1:40:30:15,15", "0/1:.:.:15,15");
        dated(&dir, hits, &format!("{header}{hit}"), started + 1);
        assert_eq!(quality(), held);
    }

    #[test]
    fn cpsr_uses_current_or_completed_clinvar_hits() {
        use super::super::model::State;

        let dir = Dir::new("cpsr-clinvar-freshness");
        let mut input = input(&dir);
        input.assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into();
        let started = 1_762_000_000;
        let hits = "clinvar/S_clinvar_hits.vcf";
        let hit = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr13\t32340300\t.\tG\tA\t50\tPASS\tGENEINFO=BRCA2:675\tGT:GQ:DP:AD\t0/1:.:.:15,15\n";
        dated(&dir, hits, hit, started - 1);
        dated(
            &dir,
            "cpsr/S.cpsr.grch38.classification.tsv.gz",
            "VAR_ID\tSYMBOL\tCLASSIFICATION\tDP_CONTROL\n13_32340300_G_A\tBRCA2\tPathogenic\t30\n",
            started + 1,
        );
        let record_run = |result: &str| {
            dated(
                &dir,
                "logs/run_status.tsv",
                &format!("meta\tstarted_epoch\t{started}\nstep\t06\t{result}\n"),
                started + 1,
            );
        };
        let status = || {
            let summary = collect(&input).unwrap();
            let clinvar = summary
                .sections
                .iter()
                .find(|s| s.spec.key == "clinvar")
                .unwrap();
            (clinvar.state, cpsr_call_quality(&summary))
        };
        let held = (
            Value::Bool(true),
            Some(Value::Str(og_clinvar::MISSING_READ_QUALITY.to_owned())),
        );
        assert_eq!(status(), (State::Ok, held.clone()));
        record_run("failed (exit 1)");
        assert_eq!(status(), (State::Stale, (Value::Bool(false), None)));
        record_run("ok");
        assert_eq!(status(), (State::Ok, held.clone()));
        record_run("failed (exit 1)");
        dated(&dir, hits, hit, started);
        assert_eq!(status(), (State::Ok, held));
    }

    #[test]
    fn cpic_rejects_a_pharmcat_report_changed_after_selection() {
        let dir = Dir::new("pharmcat-changed-after-selection");
        let input = input(&dir);
        let rel = "vcf/S.report.json";
        let report = r#"{"pharmcatVersion":"3.4.0"}"#;
        let path = dated(&dir, rel, report, 10);
        let index = FolderIndex::walk(&dir.0);
        let selected = pharmcat_at(&index, &input).unwrap().unwrap();
        assert!(check_selected_report(&index, &input, Some(&selected)).is_ok());
        let replacement = dated(&dir, "restored.json", report, 10);
        fs::rename(replacement, path).unwrap();
        assert_eq!(selected.read_bytes().unwrap_err(), CHANGED_PHARMCAT_REPORT);
        assert_eq!(
            check_selected_report(&index, &input, Some(&selected)).unwrap_err(),
            CHANGED_PHARMCAT_REPORT
        );
    }

    #[test]
    fn recheck_sees_a_newer_report_absent_from_the_collection_index() {
        let dir = Dir::new("pharmcat-new-winner");
        let input = input(&dir);
        let old = r#"{"pharmcatVersion":"3.4.0"}"#;
        let new = r#"{"pharmcatVersion":"3.5.0"}"#;
        dated(&dir, "vcf/S.report.json", old, 10);
        let index = FolderIndex::walk(&dir.0);
        let selected = pharmcat_at(&index, &input).unwrap().unwrap();
        dated(&dir, "pharmcat/S.report.json", old, 9);
        assert!(check_selected_report(&index, &input, Some(&selected)).is_ok());
        dated(&dir, "pharmcat/S.report.json", new, 10);
        assert!(
            check_selected_report(&index, &input, Some(&selected))
                .unwrap_err()
                .contains("Conflicting PharmCAT reports")
        );
        dated(&dir, "pharmcat/S.report.json", new, 11);
        assert_eq!(
            check_selected_report(&index, &input, Some(&selected)).unwrap_err(),
            CHANGED_PHARMCAT_REPORT
        );
    }

    fn collect_pgx(dir: &Dir) -> [Read; 3] {
        let input = input(dir);
        let index = FolderIndex::walk(&dir.0);
        let find = |patterns: &[String]| {
            index
                .first(patterns)
                .map(|rel| (dir.path(rel), rel.to_owned()))
        };
        read_pgx(&input, "S", &index, &find)
    }

    const PHARM: &str = "pharmcat/S.report.json";
    const PHEN: &str = "cpic/S_phenotypes.tsv";
    const REC: &str = "cpic/S_cpic_recommendations.txt";
    const PYPGX: &str = "pypgx/S_pypgx_summary.tsv";
    const COMP: &str = "pypgx/S_pharmcat_comparison.tsv";
    const REPORT: &str = r#"{"pharmcatVersion":"synthetic"}"#;
    const ROWS: &str = "Gene\tDiplotype\tPhenotype\tStatus\nCYP2D6\t*1/*1\tNormal\tnormal\n";

    #[test]
    fn cpic_checks_the_age_of_each_output_with_even_one_report_layout() {
        let dir = Dir::new("cpic-output-freshness");
        dated(&dir, PHARM, REPORT, 11);
        dated(&dir, PHEN, ROWS, 10);
        dated(&dir, REC, "WARNING: valid example\n", 11);
        let [_, pheno_stale, _] = collect_pgx(&dir);
        assert!(pheno_stale.unwrap_err().contains("CPIC output predates"));

        dated(&dir, PHEN, ROWS, 11);
        dated(&dir, REC, "WARNING: earlier example\n", 10);
        let [_, rec_stale, _] = collect_pgx(&dir);
        assert!(rec_stale.unwrap_err().contains("CPIC output predates"));

        dated(&dir, REC, "WARNING: valid example\n", 11);
        let [_, good, _] = collect_pgx(&dir);
        let Some((_, mtime, Data::Cpic(good))) = good.unwrap() else {
            panic!("expected fresh CPIC data");
        };
        assert_eq!(mtime, 11.0);
        assert_eq!(good.warnings, ["valid example"]);
    }

    fn pypgx_comparison(dir: &Dir) -> Pypgx {
        let [_, _, pypgx] = collect_pgx(dir);
        let Some((_, _, Data::Pypgx(data))) = pypgx.unwrap() else {
            panic!("expected PyPGx data");
        };
        assert_eq!(data.genes_called, 1);
        data
    }

    #[test]
    fn comparison_uses_both_baselines_and_counts_exact_unresolved_rows() {
        let dir = Dir::new("pharmcat-pypgx-comparison");
        dated(&dir, PHARM, REPORT, 10);
        dated(&dir, PYPGX, ROWS, 11);
        let match_rows = "Match\nNo\nYes\npypgx only\nPharmCAT only\nunresolved\nunresolved\nUnresolved\nunresolved \n";
        dated(&dir, COMP, match_rows, 11);
        let pypgx = pypgx_comparison(&dir);
        assert_eq!(pypgx.comparison, Some([1, 2, 1]));
        let pycompat::json::Value::Object(data) = pypgx.to_json() else {
            unreachable!()
        };
        let pycompat::json::Value::Object(comparison) = &data["comparison"] else {
            unreachable!()
        };
        assert_eq!(comparison["unresolved"], pycompat::json::Value::Int(2));

        // The report can be older than the sidecar while PyPGx has moved on.
        dated(&dir, PYPGX, ROWS, 12);
        assert_eq!(pypgx_comparison(&dir).comparison, None);
        dated(&dir, PYPGX, ROWS, 11);
        dated(&dir, "vcf/S_pharmcat.json", REPORT, 12);
        assert_eq!(pypgx_comparison(&dir).comparison, None);

        // A PyPGx-only folder still imports step 32; public readers without
        // a report-selection context retain the legacy sidecar behavior.
        fs::remove_file(dir.path(PHARM)).unwrap();
        fs::remove_file(dir.path("vcf/S_pharmcat.json")).unwrap();
        assert_eq!(pypgx_comparison(&dir).comparison, None);
        assert_eq!(
            Pypgx::read(&dir.path(PYPGX), "S").unwrap().comparison,
            Some([1, 2, 1])
        );
        fs::remove_file(dir.path(PYPGX)).unwrap();
        dated(&dir, PHARM, REPORT, 10);
        assert!(matches!(collect_pgx(&dir)[2], Ok(None)));
    }
}
