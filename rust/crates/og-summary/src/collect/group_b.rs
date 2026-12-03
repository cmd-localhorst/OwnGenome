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
use super::clinvar::{ClinVar, Floor, HitsVcf};
use super::cpsr::{self, Cpsr};
use super::model::{Section, Spec, Summary};
use super::pgx::{Cpic, Cyp2d6, Cyrius, PharmCat, Pypgx};
use super::phase::{Context, Scope};
use super::scan::FolderIndex;
use super::sections::{Data, SampleQc};
use super::two_hits::{self, DeletionInputs};
use super::{Folder, Input, Read, read_at, with_mtime};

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
            if let Some(records) = hits.as_ref().and_then(|h| h.read.as_ref().ok())
                && let Err(reason) = context.load_sites(&path, raw, &records.1, &rel)
            {
                let file = if one(indexed.clone()).is_none() {
                    &indexed
                } else {
                    &sample_vcf
                };
                context
                    .evidence
                    .gap(Scope::All, "Normalized sample sites", file, &reason);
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
        step35: two_hits::read_step35(d, raw, &input.assets, &input.tables, &mut context.evidence),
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
        Some(h) => ClinVar::read_with_visibility(h, d, &side, &s, hide)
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
    // A clinical VCF older than this run, with step 23 not ok in it, is an
    // earlier run's: the card says so, as the clinical section goes stale.
    let earlier_vcf = match (&folder.run, &clinical_vcf_at) {
        (Some(run), Some((p, _))) if step23 != Some("ok") => run
            .started_epoch
            .zip(pycompat::mtime::mtime(p).ok())
            .filter(|&(started, m)| super::model::is_stale(m, started))
            .and_then(|(_, m)| super::time::utc_minute(m)),
        _ => None,
    };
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
            let vcf = clinical_vcf;
            let tier = acmg::Inputs {
                assets: &input.assets,
                hits: hits.as_ref().map(|h| &h.read),
                clinical: vcf.as_ref(),
                deletions: &deletions,
            };
            Clinical::read_with_context(
                clinical_table.as_ref().map(|(p, _)| p.as_str()),
                vcf.as_ref(),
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
        },
        &hits,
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
}

/// The seven sections read on the calling thread, in order.
fn read_rest(
    ctx: RestCtx<'_>,
    hits: &Option<HitsVcf>,
    deletions: &DeletionInputs,
    hide: bool,
    context: &super::phase::Context,
) -> [Read; 7] {
    let RestCtx {
        input,
        s,
        index,
        find,
    } = ctx;
    let one = |p: String| find(&[p]);
    let carrier = match hits {
        None => Ok(None),
        Some(h) => Carrier::read_with_context(&input.assets, &h.read, deletions, context)
            .and_then(|c| with_mtime(&h.path, h.rel.clone(), Data::Carrier(c))),
    };
    let pharmcat = pharmcat_at(index, input, s)
        .and_then(|at| read_at(at, |p| PharmCat::read(p).map(Data::PharmCat)));
    let cpic = read_at(one(format!("cpic/{s}_phenotypes.tsv")), |p| {
        Cpic::read(p, &input.sample).map(Data::Cpic)
    });
    let pypgx = read_at(one(format!("pypgx/{s}_pypgx_summary.tsv")), |p| {
        Pypgx::read(p, &input.sample).map(Data::Pypgx)
    });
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
        let floor = match hits {
            None => Ok(Floor::default()),
            Some(h) => h.read.as_ref().map(|(f, _)| *f).map_err(Clone::clone),
        };
        Cpsr::read(&cpsr::Inputs {
            hide_secondary: hide,
            html: html.as_ref().map(|(p, _)| p.clone()),
            tsv: tsv.as_ref().map(|(p, _)| p.clone()),
            floor,
            cdna: one(format!("cpsr/{s}_cpsr_cdna_check.tsv")).map(|(p, _)| p),
        })
        .map(Data::Cpsr)
    });
    let slivar_table = one(format!("slivar/{s}_slivar_summary.tsv"));
    let slivar_vcf = if slivar_table.is_none() {
        one(format!("slivar/{s}_prioritized.vcf.gz"))
    } else {
        None
    };
    let slivar = read_at(slivar_table.clone().or(slivar_vcf.clone()), |_| {
        Slivar::read(
            slivar_table.as_ref().map(|(p, _)| p.as_str()),
            slivar_vcf.as_ref().map(|(p, _)| p.as_str()),
            &input.sample,
            hide,
        )
        .map(Data::Slivar)
    });
    [carrier, pharmcat, cpic, pypgx, cyrius, cpsr, slivar]
}

/// PharmCAT's report: the newest of the files its four names match.
fn pharmcat_at(
    index: &FolderIndex,
    input: &Input,
    s: &str,
) -> Result<Option<(String, String)>, String> {
    let d = input.sample_dir.as_str();
    let found: Vec<&str> = [
        format!("pharmcat/{s}.report.json"),
        "pharmcat/*.report.json".to_owned(),
        format!("vcf/{s}.report.json"),
        "vcf/*.report.json".to_owned(),
    ]
    .iter()
    .flat_map(|p| index.all(p))
    .collect();
    let paths: Vec<(String, &str)> = found
        .iter()
        .map(|rel| (crate::join(d, rel), *rel))
        .collect();
    let newest = pycompat::mtime::newest(paths.iter().map(|(p, _)| p.as_str()))
        .map_err(|e| e.to_string())?;
    Ok(newest.map(|p| {
        let rel = paths.iter().find(|(q, _)| q == p).map_or("", |(_, r)| r);
        (p.to_owned(), rel.to_owned())
    }))
}
