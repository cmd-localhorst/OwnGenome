use super::{basename, container, container_path, gunzip, keep, panels, small};
use crate::install::annotation::Stage;
use crate::install::{Missing, Run, Vars, command_v, nonempty, sha256, shell_quote};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

pub(super) fn reference_data(
    r: &Run,
    fasta: &str,
    refdir: &str,
    missing: &mut Missing,
    out: &mut dyn Write,
    err: &mut dyn Write,
) {
    let retry = format!("{} \"{}\"", shell_quote(&r.script), r.genome);
    let stem = fasta.strip_suffix(".gz").unwrap_or(fasta);
    let stem = stem.rsplit_once('.').map_or(stem, |(s, _)| s);
    let dict = format!("{stem}.dict");
    if !dictionary(r, fasta, refdir, &dict, out, err) {
        missing.note(
            &format!(
                "the sequence dictionary {} (steps 03a, 20, 29 and chip-to-vcf)",
                basename(&dict)
            ),
            &retry,
        );
    }
    for item in DATA_FILES {
        let dest = item.path(r);
        let what = item.description(r);
        if nonempty(&dest) {
            let _ = writeln!(out, "[OK] {what} already present.");
        } else if item.install(r, &dest, err) {
            let _ = writeln!(out, "[OK] {what}: {}", dest.display());
        } else {
            let _ = writeln!(
                out,
                "[WARN] Could not install the {what}. Re-run setup.sh to try again."
            );
            missing.note(&format!("the {what}"), &retry);
        }
    }
    if !gnomad_mito(r, out, err) {
        missing.note("gnomAD v3.1 mitochondrial sites (step 20)", &retry);
    }
    if !roh_panel(r, out, err) {
        missing.note("step 11's allele-frequency panel (ROH)", &retry);
    }
}

fn dictionary(
    r: &Run,
    fasta: &str,
    refdir: &str,
    dict: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    if keep::is_file(dict) {
        let _ = writeln!(out, "[OK] Sequence dictionary already present.");
        return true;
    }
    let _ = writeln!(out, "Creating the sequence dictionary {dict}...");
    let part = format!("{}.part.dict", dict.strip_suffix(".dict").unwrap_or(dict));
    keep::rm_rf(&[&part], err);
    if let (Some(reference), Some(dest)) =
        (container_path(r, fasta, err), container_path(r, &part, err))
        && container(
            r,
            refdir,
            &[
                "--cpus",
                "2",
                "--memory",
                "4g",
                "-e",
                "JAVA_TOOL_OPTIONS=-Xmx2816m -XX:+ExitOnOutOfMemoryError",
                &r.version("GATK_IMAGE"),
                "gatk",
                "CreateSequenceDictionary",
                "-R",
                &reference,
                "-O",
                &dest,
            ],
            out,
            err,
        )
        && nonempty(Path::new(&part))
        && keep::mv(&part, dict, err)
    {
        let _ = writeln!(out, "[OK] Sequence dictionary created.");
        return true;
    }
    keep::rm_rf(&[&part], err);
    let _ = writeln!(
        out,
        "[WARN] Could not create {dict}. Steps 03a, 20, 29 and chip-to-vcf need it; re-run setup.sh."
    );
    false
}

#[derive(Clone, Copy)]
enum DataFile {
    Delly,
    Cytoband,
    Hla,
    Genes,
    Exons,
}

const DATA_FILES: [DataFile; 5] = [
    DataFile::Delly,
    DataFile::Cytoband,
    DataFile::Hla,
    DataFile::Genes,
    DataFile::Exons,
];

/// Older installations have the same BED path with three columns.
fn named_exon_bed(path: &Path) -> bool {
    File::open(path)
        .ok()
        .and_then(|file| BufReader::new(file).lines().next()?.ok())
        .is_some_and(|line| line.split('\t').count() == 4)
}

fn gtf_attribute<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    attrs.split(';').find_map(|attr| {
        let (name, value) = attr.trim().split_once(' ')?;
        if name == key {
            value.strip_prefix('"')?.strip_suffix('"')
        } else {
            None
        }
    })
}

impl DataFile {
    fn name(self) -> &'static str {
        match self {
            Self::Delly => "delly_exclude",
            Self::Cytoband => "cytoband",
            Self::Hla => "hla_dat",
            Self::Genes => "gencode_genes",
            Self::Exons => "gencode_exons",
        }
    }

    fn description(self, r: &Run) -> String {
        match self {
            Self::Delly => "Delly exclude map (step 19)".into(),
            Self::Cytoband => "GRCh38 chromosome bands (step 10)".into(),
            Self::Hla => format!("IPD-IMGT/HLA {} (step 08)", hla_release(r)),
            Self::Genes => format!(
                "GENCODE {} gene coordinates (step 08)",
                r.version("GENCODE_RELEASE")
            ),
            Self::Exons => format!(
                "GENCODE {} exons (steps 06 and 17)",
                r.version("GENCODE_RELEASE")
            ),
        }
    }

    fn path(self, r: &Run) -> PathBuf {
        let genome = Path::new(&r.genome);
        match self {
            Self::Delly => genome.join("reference/delly_human.hg38.excl.tsv"),
            Self::Cytoband => genome.join("reference/cytoBand.hg38.txt"),
            Self::Hla => genome.join(format!("hla/IPD-IMGT-HLA_{}/hla.dat", hla_release(r))),
            Self::Genes => genome.join(format!(
                "reference/gencode.v{}.basic.genes.gtf",
                r.version("GENCODE_RELEASE")
            )),
            Self::Exons => genome.join(format!(
                "reference/gencode.v{}.basic.exons.bed",
                r.version("GENCODE_RELEASE")
            )),
        }
    }

    fn install(self, r: &Run, dest: &Path, err: &mut dyn Write) -> bool {
        let installed = || match self {
            Self::Exons => named_exon_bed(dest),
            _ => nonempty(dest),
        };
        if installed() {
            return true;
        }
        let Some(parent) = dest.parent() else {
            return false;
        };
        if !keep::mkdir_p(&parent.to_string_lossy(), err) {
            return false;
        }
        let _guard = match crate::lock::directory_guard(parent, parent, err) {
            Ok(guard) => guard,
            Err(e) => {
                let _ = writeln!(err, "ERROR: cannot lock {}: {e}", parent.display());
                return false;
            }
        };
        if installed() {
            return true;
        }
        let ok = match self {
            Self::Delly => r.fetch(
                "https://raw.githubusercontent.com/dellytools/delly/72a05f3cd23bf55f1edd723b9504a0faf1fba230/excludeTemplates/human.hg38.excl.tsv",
                dest, "sha256", "caef8593f82f513694ae41b429680eab8abe39c057a119dae7760715aef006ee", err,
            ),
            Self::Cytoband => copy_cytoband(r, dest, err),
            Self::Hla => install_hla(r, dest, err),
            Self::Genes | Self::Exons => install_gencode(r, err),
        };
        ok && installed()
    }
}

pub(in crate::install) fn part_cli(
    args: &[String],
    _: &mut dyn Write,
    err: &mut dyn Write,
) -> Option<u8> {
    if !matches!(args, [part, name, ..] if part == "--part" && name == "data-file") {
        return None;
    }
    let [_, _, name] = args else {
        let _ = writeln!(err, "Usage: og setup install --part data-file NAME");
        return Some(2);
    };
    let Some(item) = DATA_FILES.into_iter().find(|f| f.name() == name) else {
        let _ = writeln!(err, "ERROR: unknown data file '{name}'");
        return Some(2);
    };
    let vars = match Vars::checked_from_process() {
        Ok(vars) => vars,
        Err(e) => {
            let _ = writeln!(err, "{e}");
            return Some(2);
        }
    };
    let Some(genome) = vars.nonempty("GENOME_DIR").map(str::to_owned) else {
        let _ = writeln!(err, "ERROR: GENOME_DIR is required to install {name}");
        return Some(2);
    };
    let keep = vars.get("SETUP_KEEP_DOWNLOADS") != Some("false");
    let run = match Run::new(
        &crate::fetch::root_of(None),
        vars,
        "./scripts/setup.sh",
        &genome,
        keep,
        err,
    ) {
        Ok(r) => r,
        Err(code) => return Some(code),
    };
    Some(u8::from(!item.install(&run, &item.path(&run), err)))
}

fn hla_release(r: &Run) -> &str {
    r.vars
        .nonempty("HLA_DB_RELEASE")
        .or_else(|| r.pins.get("HLA_DB_RELEASE").map(String::as_str))
        .unwrap_or_default()
}

fn copy_cytoband(r: &Run, dest: &Path, err: &mut dyn Write) -> bool {
    let asset = r.root.join("assets/reference/cytoBand.hg38.txt");
    let tmp = dest.with_extension("txt.tmp");
    let result = (|| {
        fs::create_dir_all(dest.parent().unwrap_or(Path::new(".")))?;
        // Open the destination with the setup umask, as cp does for this asset.
        io::copy(&mut File::open(&asset)?, &mut File::create(&tmp)?)?;
        fs::rename(&tmp, dest)
    })();
    if let Err(e) = result {
        let _ = fs::remove_file(tmp);
        let _ = writeln!(
            err,
            "ERROR: could not copy {} to {}: {e}",
            asset.display(),
            dest.display()
        );
        return false;
    }
    true
}

fn install_hla(r: &Run, dest: &Path, err: &mut dyn Write) -> bool {
    let release = hla_release(r);
    let base = format!("https://raw.githubusercontent.com/ANHIG/IMGTHLA/v{release}-alpha");
    let url = format!("{base}/hla.dat.zip");
    let Some(zip) = r.source_of("hla_dat", "path", err) else {
        return false;
    };
    let Some(dest) = dest.to_str() else {
        return false;
    };
    keep::adopt(r, &format!("{dest}.zip"), &zip, None, err, &mut io::sink());
    let md5 = r
        .get_quiet(&format!("{base}/md5checksum.txt"))
        .and_then(|bytes| {
            String::from_utf8_lossy(&bytes).lines().find_map(|line| {
                let cols: Vec<_> = line.split_whitespace().collect();
                (cols.get(1) == Some(&"(hla.dat.zip)")).then(|| cols.last().unwrap().to_string())
            })
        });
    let Some(md5) = md5 else {
        let _ = writeln!(
            err,
            "ERROR: no md5 for hla.dat.zip in {base}/md5checksum.txt (is {release} an IPD-IMGT/HLA release?)"
        );
        return false;
    };
    if !r.fetch(&url, Path::new(&zip), "md5", &md5, err) {
        return false;
    }
    let tmp = format!("{dest}.tmp");
    let (Some(input), Some(output)) = (container_path(r, &zip, err), container_path(r, &tmp, err))
    else {
        return false;
    };
    let args = [
        &r.version("T1K_IMAGE"),
        "perl",
        "-e",
        "use IO::Uncompress::Unzip qw(unzip $UnzipError); unzip($ARGV[0] => $ARGV[1]) or die \"unzip failed: $UnzipError\\n\";",
        &input,
        &output,
    ];
    if !container(r, &keep::dirname(dest), &args, &mut io::stderr(), err) {
        keep::rm_rf(&[&tmp], err);
        return false;
    }
    let valid = File::open(&tmp).is_ok_and(|file| {
        BufReader::new(file)
            .split(b'\n')
            .map_while(Result::ok)
            .any(|line| {
                line.windows(b"IPD-IMGT/HLA".len())
                    .any(|x| x == b"IPD-IMGT/HLA")
            })
    });
    if !valid {
        keep::rm_rf(&[&tmp], err);
        let _ = writeln!(err, "ERROR: {zip} held no IPD-IMGT/HLA hla.dat");
        return false;
    }
    keep::mv(&tmp, dest, err) && keep::done_with(r, &[&zip], err, &mut io::sink())
}

fn install_gencode(r: &Run, err: &mut dyn Write) -> bool {
    let (Some(url), Some(gz), Some(md5)) = (
        r.source_of("gencode", "url", err),
        r.source_of("gencode", "path", err),
        r.source_of("gencode", "value", err),
    ) else {
        return false;
    };
    let genes = DataFile::Genes.path(r);
    let exons = DataFile::Exons.path(r);
    keep::adopt(
        r,
        &format!("{}.download.gz", genes.display()),
        &gz,
        Some(&keep::Check {
            url: &url,
            sum: Some(("md5", &md5)),
        }),
        &mut io::stderr(),
        err,
    );
    if !r.fetch(&url, Path::new(&gz), "md5", &md5, err) {
        return false;
    }
    let mut ok = true;
    if !nonempty(&genes) {
        ok &= gencode_table(&gz, &genes, "gene", err);
    }
    if !named_exon_bed(&exons) {
        ok &= gencode_table(&gz, &exons, "exon", err);
    }
    ok && keep::done_with(r, &[&gz], &mut io::stderr(), err)
}

fn gencode_table(gz: &str, dest: &Path, feature: &str, err: &mut dyn Write) -> bool {
    let tmp = PathBuf::from(format!("{}.tmp", dest.display()));
    let result = (|| {
        let input = BufReader::new(flate2::read::MultiGzDecoder::new(File::open(gz)?));
        let mut out = BufWriter::new(File::create(&tmp)?);
        // A BED is sorted by chromosome in the C locale, then by numeric
        // start and end. The tuple also collapses identical exon rows.
        let mut exons = std::collections::BTreeSet::new();
        for line in input.split(b'\n') {
            let line = line?;
            let mut cols = line.split(|c| *c == b'\t');
            let chrom = cols.next().unwrap_or_default();
            if cols.nth(1) != Some(feature.as_bytes()) {
                continue;
            }
            if feature == "gene" {
                out.write_all(&line)?;
                out.write_all(b"\n")?;
            } else if let (Some(start), Some(end)) = (cols.next(), cols.next()) {
                let number = |c| {
                    std::str::from_utf8(c)
                        .ok()
                        .and_then(|s| s.parse::<i64>().ok())
                        .unwrap_or_default()
                };
                // Keep every exon coordinate for the cDNA reader. Only
                // basic protein-coding transcripts supply a gene for step 39.
                let attrs = std::str::from_utf8(cols.nth(3).unwrap_or_default())
                    .map_err(io::Error::other)?;
                let gene = if gtf_attribute(attrs, "transcript_type") == Some("protein_coding") {
                    gtf_attribute(attrs, "gene_name").unwrap_or(".")
                } else {
                    "noncoding"
                };
                exons.insert((
                    chrom.to_vec(),
                    number(start) - 1,
                    number(end),
                    gene.to_owned(),
                ));
            }
        }
        for (chrom, start, end, gene) in exons {
            out.write_all(&chrom)?;
            writeln!(out, "\t{start}\t{end}\t{gene}")?;
        }
        out.flush()?;
        if !nonempty(&tmp) {
            return Err(io::Error::other("empty table"));
        }
        fs::rename(&tmp, dest)
    })();
    if result.is_err() {
        let _ = fs::remove_file(tmp);
        let _ = writeln!(
            err,
            "ERROR: no usable lines for {} in {}",
            dest.file_name().unwrap_or_default().to_string_lossy(),
            basename(gz)
        );
    }
    result.is_ok()
}

fn gnomad_mito(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let url = r.version("GNOMAD_MITO_URL");
    let digest = r.version("GNOMAD_MITO_SHA256");
    let dest = Path::new(&r.genome)
        .join("gnomad_mito")
        .join(basename(&url));
    if nonempty(&dest) {
        if sha256(&dest) == digest {
            let _ = writeln!(
                out,
                "[OK] gnomAD v3.1 mitochondrial sites (step 20) already present (sha256 matches GNOMAD_MITO_SHA256)."
            );
            return true;
        }
        let _ = writeln!(
            out,
            "[WARN] {} is not the pinned file (sha256 differs from GNOMAD_MITO_SHA256): downloading it again.",
            dest.display()
        );
    }
    if r.fetch(&url, &dest, "sha256", &digest, err) {
        let _ = writeln!(
            out,
            "[OK] gnomAD v3.1 mitochondrial sites (step 20): {}",
            dest.display()
        );
        true
    } else {
        let _ = writeln!(
            out,
            "[WARN] Could not install gnomAD's mitochondrial sites. Step 20 runs without its gnomAD columns; re-run setup.sh to try again."
        );
        false
    }
}

fn roh_panel(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let url = r.version("ROH_AF_PANEL_URL");
    let digest = r.version("ROH_AF_PANEL_SHA256");
    let dir = format!("{}/roh_af", r.genome);
    let path = format!("{dir}/{}", basename(&url));
    let dest = Path::new(&path);
    let index = format!("{path}.tbi");
    // Setup runs that share GENOME_DIR take turns here, so the temporary
    // index of one run is never moved or removed by another.
    let guard = keep::mkdir_p(&dir, err)
        .then(|| {
            crate::lock::directory_guard(Path::new(&dir), Path::new(&dir), err)
                .inspect_err(|e| {
                    let _ = writeln!(err, "ERROR: cannot lock {dir}: {e}");
                })
                .ok()
        })
        .flatten();
    // Reclaim first because the public panel may link into a stage
    // left by a run that stopped early.
    if guard.is_some() {
        reclaim_roh_stages(Path::new(&dir));
    }
    let stale = guard.is_some() && !(nonempty(dest) && sha256(dest) == digest);
    // The index of a panel about to be replaced goes first. When it cannot,
    // setup says that step 11 still reads it, not that step 11 uses AF 0.4.
    if stale && !roh_retire(&path, &index, out, err) {
        return false;
    }
    if guard.is_none() || stale && !r.fetch(&url, dest, "sha256", &digest, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not install step 11's allele-frequency panel: step 11 gives every site AF 0.4 without it. Re-run setup.sh to try again."
        );
        return false;
    }
    // htslib looks for PANEL.csi, then for PANEL with .csi in place of its
    // last extension, before PANEL.tbi, and setup makes only the .tbi. When
    // a .csi stays, the .tbi goes: without it step 11 reads no index at all.
    for csi in [
        format!("{path}.csi"),
        dest.with_extension("csi").display().to_string(),
    ] {
        if !roh_unlink(&csi, err) {
            if roh_retire(&path, &index, out, err) {
                let _ = writeln!(
                    out,
                    "[WARN] Could not remove {csi}, which step 11 reads before the panel's .tbi: setup removed the .tbi, so step 11 gives every site AF 0.4. Remove {csi} and re-run setup.sh."
                );
            }
            return false;
        }
    }
    let stamp = format!("{index}.checked");
    if roh_index_checked(&index, &stamp, &digest) {
        let _ = writeln!(
            out,
            "[OK] ROH allele-frequency panel (step 11) already present (sha256 matches ROH_AF_PANEL_SHA256)."
        );
        return true;
    }
    // An index setup did not record goes before tabix runs, so step 11 never
    // reads it, also when this run stops early.
    if keep::exists(&index) {
        let _ = writeln!(
            out,
            "[WARN] {index} was not made and checked by setup, or changed since: indexing the panel again."
        );
    }
    if !roh_retire(&path, &index, out, err) {
        return false;
    }
    if !roh_unlink(&stamp, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not remove {stamp}, setup's record of the panel's index. Remove it and re-run setup.sh."
        );
        return false;
    }
    if roh_index(r, &dir, &path, &index, &stamp, &digest, out, err) {
        let _ = writeln!(out, "[OK] ROH allele-frequency panel (step 11): {path}");
        return true;
    }
    // The index may be in place when only its record failed.
    if roh_retire(&path, &index, out, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not index step 11's allele-frequency panel ({path}): step 11 gives every site AF 0.4 until it is. Re-run setup.sh to try again."
        );
    }
    false
}

/// Removes INDEX. When it cannot, says that step 11 still reads it: with a
/// broken index bcftools roh finds no sites and still exits 0.
fn roh_retire(path: &str, index: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let gone = roh_unlink(index, err);
    if !gone {
        let _ = writeln!(
            out,
            "[WARN] Could not remove {index}, an index of step 11's allele-frequency panel ({path}): step 11 reads it and may find no sites. Remove it and re-run setup.sh."
        );
    }
    gone
}

/// Removes the file or symlink P. A folder at P is not one of setup's
/// files: it stays, with what is in it, and P counts as not removed.
fn roh_unlink(p: &str, err: &mut dyn Write) -> bool {
    let removed = match fs::symlink_metadata(p) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Ok(m) if m.is_dir() => Err(io::Error::other("it is a folder, not a file")),
        _ => fs::remove_file(p).or_else(|e| {
            if e.kind() == io::ErrorKind::NotFound {
                Ok(())
            } else {
                Err(e)
            }
        }),
    };
    removed
        .inspect_err(|e| {
            let _ = writeln!(err, "ERROR: cannot remove {p}: {e}");
        })
        .is_ok()
}

/// The line `{index}.checked` holds for an index of the panel with sha256
/// DIGEST whose own sha256 is TBI.
fn roh_stamp(digest: &str, tbi: &str) -> String {
    format!("panel={digest} tbi={tbi}\n")
}

/// Whether INDEX is the index setup made and checked for the panel with
/// sha256 DIGEST. Only such an index covers the whole panel: one cut short,
/// made for another file, or made from part of the panel has another sha256.
/// Both must be plain files: reading a FIFO would wait for a writer, with
/// the roh_af/ lock held.
fn roh_index_checked(index: &str, stamp: &str, digest: &str) -> bool {
    if ![index, stamp]
        .iter()
        .all(|p| fs::symlink_metadata(p).is_ok_and(|m| m.is_file()))
    {
        return false;
    }
    let tbi = sha256(Path::new(index));
    let mut line = String::new();
    !tbi.is_empty()
        && File::open(stamp)
            .and_then(|f| f.take(256).read_to_string(&mut line))
            .is_ok()
        && line == roh_stamp(digest, &tbi)
}

/// Indexes the panel at PATH into INDEX, and records the index in STAMP.
/// GATK_IMAGE's tabix (htslib 1.13) has no -o and writes its index beside
/// its input, so it indexes a hard link to the panel's file (or a copy),
/// whose sha256 must be DIGEST. The link is in a stage folder of its own,
/// the only folder the container can write, so a container of an earlier
/// run that is still going cannot write into it. The index is checked, then
/// renamed to INDEX, then recorded.
#[allow(clippy::too_many_arguments)]
fn roh_index(
    r: &Run,
    dir: &str,
    path: &str,
    index: &str,
    stamp: &str,
    digest: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let Some(stage) = Stage::new(Path::new(dir), ROH_STAGE, err) else {
        return false;
    };
    // Fixed names: the panel's own name could be one of the others.
    let link = stage.dir.join("panel");
    let built = stage.dir.join("panel.tbi");
    let record = stage.dir.join("record");
    let show = |p: &Path| p.display().to_string();
    // A symlink is linked as itself, and a relative one would then name
    // another file from the stage: link the file it names.
    let linked = fs::canonicalize(path)
        .and_then(|file| {
            crate::lock::with_stage_write(|| {
                fs::hard_link(&file, &link).or_else(|_| fs::copy(&file, &link).map(drop))
            })
        })
        .inspect_err(|e| {
            let _ = writeln!(
                err,
                "ERROR: cannot link or copy {path} to {}: {e}",
                show(&link)
            );
        })
        .is_ok();
    if linked && sha256(&link) != digest {
        let _ = writeln!(
            err,
            "ERROR: {} is not the pinned panel (sha256 differs from ROH_AF_PANEL_SHA256)",
            show(&link)
        );
        return false;
    }
    linked
        && container_path(r, &show(&link), err).is_some_and(|cpath| {
            container(
                r,
                &show(&stage.dir),
                &[
                    &r.version("GATK_IMAGE"),
                    "tabix",
                    "-f",
                    "-s1",
                    "-b2",
                    "-e2",
                    &cpath,
                ],
                out,
                err,
            )
        })
        && nonempty(&built)
        && roh_index_ok(r, &show(&stage.dir), &show(&link), path, out, err)
        && {
            let tbi = sha256(&built);
            !tbi.is_empty()
                && File::options()
                    .write(true)
                    .create_new(true)
                    .open(&record)
                    .and_then(|mut f| f.write_all(roh_stamp(digest, &tbi).as_bytes()))
                    .inspect_err(|e| {
                        let _ = writeln!(err, "ERROR: cannot write {}: {e}", show(&record));
                    })
                    .is_ok()
                && keep::rename_atomic(&show(&built), index, err)
                && keep::rename_atomic(&show(&record), stamp, err)
        }
}

const ROH_STAGE: &str = "roh-index";

/// Removes the stage folders of runs that stopped early (their owner lock
/// is free), named as [`Stage`] names them. The caller holds the roh_af/
/// lock.
fn reclaim_roh_stages(dir: &Path) {
    let prefix = format!(".{ROH_STAGE}.og-");
    for entry in fs::read_dir(dir).into_iter().flatten().flatten() {
        let path = entry.path();
        let name = entry.file_name().to_string_lossy().into_owned();
        if entry.file_type().is_ok_and(|t| t.is_dir())
            && name
                .strip_prefix(&prefix)
                .is_some_and(|s| s.len() == 6 && s.bytes().all(|b| b.is_ascii_alphanumeric()))
            && let Ok(_owner) = crate::lock::try_lock_directory(&path)
        {
            let _ = fs::remove_dir_all(&path);
        }
    }
}

/// Whether PANEL.tbi, just made, indexes PANEL. GATK_IMAGE's tabix loads
/// the whole index (one cut short fails with "Failed to read BGZF block"),
/// and the panel's records of the first chromosome it lists come back
/// through it. PUBLIC, the panel's own path, must be the same file inside
/// the container, where step 11 opens it: a symlink to a folder outside
/// GENOME_DIR names nothing there. It must be a plain file there before
/// cmp opens it: a FIFO would wait for a writer, with the roh_af/ lock held.
fn roh_index_ok(
    r: &Run,
    dir: &str,
    panel: &str,
    public: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    const CHECK: &str = r#"set -o pipefail
[ -f "$2" ] || exit 1
cmp -s "$2" "$1" || exit 1
seqs=$(tabix -l "$1") || exit 1
seq=${seqs%%$'\n'*}
[ -n "$seq" ] || exit 1
tabix "$1" "$seq" | awk -F '\t' -v s="$seq" '$1 != s { bad = 1; exit } { n++ } END { exit bad || n == 0 }'"#;
    container_path(r, panel, err)
        .zip(container_path(r, public, err))
        .is_some_and(|(cpath, cpublic)| {
            container(
                r,
                dir,
                &[
                    &r.version("GATK_IMAGE"),
                    "bash",
                    "-c",
                    CHECK,
                    "_",
                    &cpath,
                    &cpublic,
                ],
                out,
                err,
            )
        })
}

pub(super) fn strchive(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let release = r.version("STRCHIVE_VERSION");
    let dir = format!("{}/reference/strchive-{release}", r.genome);
    let catalog = format!("{dir}/catalog.json");
    let ranges = format!("{dir}/str_ranges.tsv");
    let stamp_path = format!("{dir}/catalog.stamp");
    let extra = match r.vars.nonempty("STR_EXTRA_LOCI").unwrap_or("no") {
        "yes" => true,
        "no" => false,
        v => {
            let _ = writeln!(
                out,
                "[WARN] STR_EXTRA_LOCI is '{v}', not yes or no: the extra repeats are left out."
            );
            false
        }
    };
    let extra_sha = if extra {
        sha256(&r.root.join("assets/str_extra_loci.json"))
    } else {
        "off".to_owned()
    };
    let (Some(eh_url), Some(loci_url)) = (
        r.source_of("strchive_eh", "url", err),
        r.source_of("strchive_loci", "url", err),
    ) else {
        return false;
    };
    let eh = basename(&eh_url);
    let loci = basename(&loci_url);
    let eh_sha = r.version("STRCHIVE_EH_SHA256");
    let loci_sha = r.version("STRCHIVE_LOCI_SHA256");
    let stamp = format!(
        "release={release} eh={eh_sha} loci={loci_sha} converter=og-str-catalog-3 extra={extra_sha}"
    );
    if nonempty(Path::new(&catalog))
        && nonempty(Path::new(&ranges))
        && fs::read_to_string(&stamp_path).is_ok_and(|s| s.trim_end_matches('\n') == stamp)
    {
        let _ = writeln!(
            out,
            "[OK] STRchive {release} catalog (steps 09 and 9b) already present."
        );
        return true;
    }
    if !panels::need_og(r, "converts the STRchive catalog", out)
        || !keep::rm_rf(&[&catalog, &ranges, &stamp_path], err)
    {
        return false;
    }
    for (url, name, sha) in [(&eh_url, eh, &eh_sha), (&loci_url, loci, &loci_sha)] {
        let path = format!("{dir}/{name}");
        let dest = Path::new(&path);
        if nonempty(dest) && sha256(dest) == *sha {
            continue;
        }
        if !keep::rm_rf(&[&path], err) || !r.fetch(url, dest, "sha256", sha, err) {
            let _ = writeln!(
                out,
                "[WARN] Could not install STRchive's {name}. Steps 09 and 9b use the catalogs inside their images; re-run setup.sh to try again."
            );
            return false;
        }
    }
    let bin = format!("{}/bin:/pgp-bin:ro", r.root.display());
    let assets = format!("{}/assets:/pgp-extra:ro", r.root.display());
    let Some(container_dir) = container_path(r, &dir, err) else {
        return false;
    };
    let image = r.version("OG_IMAGE");
    let mut args = vec![
        "-v",
        &bin,
        "-v",
        &assets,
        "-w",
        &container_dir,
        &image,
        "/pgp-bin/og",
        "str",
        "catalog",
        "--eh",
        eh,
        "--loci",
        loci,
        "--release",
        &release,
        "--out",
        "catalog.json",
        "--ranges",
        "str_ranges.tsv",
    ];
    if extra {
        args.extend(["--extra", "/pgp-extra/str_extra_loci.json"]);
    }
    if !container(r, &dir, &args, out, err)
        || !nonempty(Path::new(&catalog))
        || !nonempty(Path::new(&ranges))
    {
        keep::rm_rf(&[&catalog, &ranges], err);
        let _ = writeln!(
            out,
            "[WARN] Could not convert the STRchive {release} catalog (og str catalog). Steps 09 and 9b use the catalogs inside their images."
        );
        return false;
    }
    if let Err(e) = fs::write(&stamp_path, format!("{stamp}\n")) {
        let _ = writeln!(err, "ERROR: cannot write {stamp_path}: {e}");
        return false;
    }
    let _ = writeln!(
        out,
        "[OK] STRchive {release} catalog (steps 09 and 9b): {catalog}"
    );
    true
}

pub(super) fn tandem_repeats(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let url = r.version("TANDEM_REPEATS_URL");
    let digest = r.version("TANDEM_REPEATS_SHA256");
    let gz = format!("{}/reference/{}", r.genome, basename(&url));
    let bed = gz.strip_suffix(".gz").unwrap_or(&gz);
    if nonempty(Path::new(bed)) && nonempty(Path::new(&gz)) && sha256(Path::new(&gz)) == digest {
        let _ = writeln!(
            out,
            "[OK] GIAB tandem-repeat map (step 04c) already present."
        );
        return true;
    }
    if !keep::rm_rf(&[bed], err) || !r.fetch(&url, Path::new(&gz), "sha256", &digest, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not install GIAB's tandem-repeat map ({url}). Step 04c runs Sniffles2 without it; re-run setup.sh to try again."
        );
        return false;
    }
    let part = format!("{bed}.part");
    if !gunzip(&gz, &part, err) || !nonempty(Path::new(&part)) || !keep::mv(&part, bed, err) {
        keep::rm_rf(&[&part], err);
        let _ = writeln!(
            out,
            "[WARN] Could not unpack {gz}. Step 04c runs Sniffles2 without the tandem-repeat map; re-run setup.sh to try again."
        );
        return false;
    }
    let _ = writeln!(out, "[OK] GIAB tandem-repeat map (step 04c): {bed}");
    true
}

pub(super) fn prs(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let mut ok = small::prs_scores(r, "author", out, err) == 0;
    if ok {
        let _ = writeln!(
            out,
            "[OK] PGS Catalog scores (step 25): {}/prs_scores/",
            r.genome
        );
    }
    let calc_version = r.version("PGSC_CALC_VERSION");
    let calc = format!("{}/tools/pgsc_calc-{calc_version}", r.genome);
    if keep::is_file(&format!("{calc}/main.nf")) {
        let _ = writeln!(
            out,
            "[OK] pgsc_calc {calc_version} (step 25) already present."
        );
    } else if pgsc_calc(r, &calc, out, err) {
        let _ = writeln!(out, "[OK] pgsc_calc {calc_version} (step 25): {calc}");
    } else {
        let _ = writeln!(
            out,
            "[WARN] Could not fetch pgsc_calc {calc_version}; step 25 tries again when it runs."
        );
        ok = false;
    }
    if !command_v("nextflow") {
        let _ = writeln!(
            out,
            "[WARN] Nextflow is not installed: run-all.sh and step 25 need it (docs/nextflow.md)."
        );
        return false;
    }
    let version = r.version("PGSC_CALC_NF_SCHEMA");
    let home = r
        .vars
        .nonempty("NXF_HOME")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(r.vars.get("HOME").unwrap_or_default()).join(".nextflow"));
    if home
        .join("plugins")
        .join(format!("nf-schema-{version}"))
        .is_dir()
    {
        let _ = writeln!(
            out,
            "[OK] Nextflow plugin nf-schema {version} (pgsc_calc) already present."
        );
    } else {
        let _ = out.flush();
        let _ = err.flush();
        if crate::child::status(
            Command::new("nextflow")
                .args(["plugin", "install", &format!("nf-schema@{version}")])
                .stdin(Stdio::null())
                .stdout(Stdio::null()),
        )
        .is_ok_and(|s| s.success())
        {
            let _ = writeln!(out, "[OK] Nextflow plugin nf-schema {version} (pgsc_calc).");
        } else {
            let _ = writeln!(
                out,
                "[WARN] Could not install the nf-schema {version} plugin; step 25 tries again when it runs."
            );
            return false;
        }
    }
    ok
}

fn pgsc_calc(r: &Run, dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let (Some(url), Some(tgz)) = (
        r.source_of("pgsc_calc", "url", err),
        r.source_of("pgsc_calc", "path", err),
    ) else {
        return false;
    };
    let sha = r.version("PGSC_CALC_SHA256");
    keep::adopt(
        r,
        &format!("{dir}.tar.gz"),
        &tgz,
        Some(&keep::Check {
            url: &url,
            sum: Some(("sha256", &sha)),
        }),
        out,
        err,
    );
    if !r.fetch(&url, Path::new(&tgz), "sha256", &sha, err) {
        return false;
    }
    let part = format!("{dir}.part");
    if !keep::rm_rf(&[&part], err) || !keep::mkdir_p(&part, err) {
        return false;
    }
    let _ = out.flush();
    let _ = err.flush();
    if !crate::child::status(
        Command::new("tar")
            .args(["-xzf", &tgz, "-C", &part, "--strip-components", "1"])
            .stdin(Stdio::null()),
    )
    .is_ok_and(|s| s.success())
    {
        keep::rm_rf(&[&part], err);
        return false;
    }
    keep::done_with(r, &[&tgz], out, err);
    keep::rm_rf(&[dir], err) && keep::mv(&part, dir, err)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;
    use std::os::unix::fs::PermissionsExt;

    struct Scratch(PathBuf);

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    /// A container engine that runs the installer's command with a fake
    /// tabix on PATH. The fake index of a panel is "TBI <cksum of the panel>",
    /// and "OTHER <name>" plays an index made for another file: it loads,
    /// lists NAME, and returns records that are not on NAME. MODE "fail"
    /// makes the build write PARTIAL and exit 1, "bad" writes PARTIAL and
    /// exits 0, and "empty" builds an index that lists the panel's names
    /// but returns no records. MODE "wrong-sequence" lists chr9 and returns
    /// a chr1 record from the staged index.
    fn engine(d: &Path, genome: &Path) -> PathBuf {
        let bin = d.join("bin");
        fs::create_dir_all(&bin).unwrap();
        let tabix = bin.join("tabix");
        fs::write(
            &tabix,
            format!(
                r#"#!/bin/bash
set -u
printf 'tabix %s\n' "$*" >> "{calls}"
index() {{ cat "$1.tbi" 2>/dev/null; }}
valid() {{ [ "$(index "$1")" = "TBI $(cksum < "$1")" ]; }}
case "$1" in
  -f)
    p=${{@: -1}}
    for f in "$(dirname "$(dirname "$p")")"/*.tbi; do
      [ ! -e "$f" ] || echo "public index present at build" >> "{calls}"
    done
    case "$(cat "{mode}" 2>/dev/null)" in
      fail) printf PARTIAL > "$p.tbi"; exit 1 ;;
      bad) printf PARTIAL > "$p.tbi"; exit 0 ;;
      wrong-sequence) printf 'OTHER chr9' > "$p.tbi"; exit 0 ;;
    esac
    printf 'TBI %s' "$(cksum < "$p")" > "$p.tbi" ;;
  -l)
    if valid "$2"; then cut -f1 "$2" | uniq
    elif [[ "$(index "$2")" == OTHER\ * ]]; then i=$(index "$2"); echo "${{i#OTHER }}"
    else echo "[E::bgzf_read_block] Failed to read BGZF block" >&2; exit 1
    fi ;;
  *)
    if [ "$(cat "{mode}" 2>/dev/null)" = empty ]; then exit 0
    elif valid "$1"; then awk -F '\t' -v s="$2" '$1 == s' "$1"
    elif [[ "$(index "$1")" == OTHER\ * ]]; then head -n 1 "$1"
    else exit 1
    fi ;;
esac
"#,
                calls = d.join("calls").display(),
                mode = d.join("mode").display(),
            ),
        )
        .unwrap();
        let engine = d.join("docker");
        fs::write(
            &engine,
            format!(
                r#"#!/bin/bash
set -eu
[ "${{1:-}}" = run ] || exit 0
shift
while [ $# -gt 0 ]; do
  case "$1" in
    --rm) shift ;;
    --network|--hostname|--user|--name|-e|-v|--cpus|--memory|-w) shift 2 ;;
    -*) shift ;;
    *) break ;;
  esac
done
shift
genome=$(cd "{g}" && pwd -P)
args=()
for a in "$@"; do
  case "$a" in
    /genome|/genome/*)
      p="$genome${{a#/genome}}"
      if [ -L "$p" ]; then
        case "$(realpath "$p" 2>/dev/null)" in
          "$genome"/*) ;;
          *) p="$genome/.unmounted" ;;
        esac
      fi
      args+=("$p") ;;
    *) args+=("$a") ;;
  esac
done
cmp() {{
  echo 'cmp public panel' >> "{calls}"
  command cmp "$@"
}}
export -f cmp
export PATH="{bin}:$PATH"
exec "${{args[@]}}"
"#,
                g = genome.display(),
                bin = bin.display(),
                calls = d.join("calls").display(),
            ),
        )
        .unwrap();
        for f in [&tabix, &engine] {
            fs::set_permissions(f, fs::Permissions::from_mode(0o755)).unwrap();
        }
        engine
    }

    #[test]
    fn an_roh_index_setup_did_not_check_is_built_again_in_a_stage_of_its_own() {
        let d = Scratch(std::env::temp_dir().join(format!("og-roh-index-{}", std::process::id())));
        let _ = fs::remove_dir_all(&d.0);
        let genome = d.0.join("genome");
        let roh = genome.join("roh_af");
        fs::create_dir_all(&roh).unwrap();
        let panel = roh.join("roh_af_test.tsv.gz");
        fs::write(
            &panel,
            "chr1\t100\tA,G\t0.3\nchr1\t200\tA,G\t0.3\nchr2\t100\tA,G\t0.3\n",
        )
        .unwrap();
        let index = roh.join("roh_af_test.tsv.gz.tbi");
        let stamp = roh.join("roh_af_test.tsv.gz.tbi.checked");
        let csi = roh.join("roh_af_test.tsv.gz.csi");
        let engine = engine(&d.0, &genome);
        let source = d.0.join("roh_af_test.tsv.gz");
        fs::copy(&panel, &source).unwrap();
        let vars = Vars::from_map(BTreeMap::from([
            ("CONTAINER_ENGINE".into(), engine.display().to_string()),
            ("GATK_IMAGE".into(), "example/gatk:test".into()),
            (
                "ROH_AF_PANEL_URL".into(),
                format!("file://{}", source.display()),
            ),
            ("ROH_AF_PANEL_SHA256".into(), sha256(&panel)),
        ]));
        let r = Run::new(
            &d.0,
            vars,
            "./scripts/setup.sh",
            &genome.display().to_string(),
            false,
            &mut io::sink(),
        )
        .unwrap();
        let good = || {
            let o = Command::new("cksum")
                .stdin(File::open(&panel).unwrap())
                .output()
                .unwrap();
            format!("TBI {}", String::from_utf8(o.stdout).unwrap().trim_end())
        };
        let calls = || fs::read_to_string(d.0.join("calls")).unwrap_or_default();
        let stages = || {
            fs::read_dir(&roh)
                .unwrap()
                .filter_map(|e| {
                    let n = e.unwrap().file_name().to_string_lossy().into_owned();
                    n.starts_with(".roh-index.og-").then_some(n)
                })
                .collect::<Vec<_>>()
        };
        let run = |planted: Option<&str>, mode: &str| {
            if let Some(p) = planted {
                fs::write(&index, p).unwrap();
            }
            fs::write(d.0.join("mode"), mode).unwrap();
            fs::write(d.0.join("calls"), "").unwrap();
            let mut out = Vec::new();
            let ok = roh_panel(&r, &mut out, &mut io::sink());
            (ok, String::from_utf8(out).unwrap())
        };
        let rebuilt = |ok: bool, out: &str| {
            assert!(ok, "{out}");
            assert_eq!(fs::read_to_string(&index).unwrap(), good(), "{out}");
            assert!(calls().contains("tabix -f -s1 -b2 -e2 "), "{}", calls());
            assert!(stamp.exists(), "{out}");
            assert_eq!(stages(), Vec::<String>::new());
        };

        // A nonempty .tbi cut short is no index. A stage folder left by a
        // run that stopped early is removed, and the new index is built,
        // checked and renamed from a stage of its own.
        fs::create_dir_all(roh.join(".roh-index.og-ABCDEF")).unwrap();
        fs::write(roh.join(".roh-index.og-ABCDEF/roh_af_test.tsv.gz.tbi"), "x").unwrap();
        let (ok, out) = run(Some("PARTIAL"), "");
        assert!(out.contains("was not made and checked by setup"), "{out}");
        rebuilt(ok, &out);
        assert!(calls().contains("/.roh-index.og-"), "{}", calls());
        assert!(!calls().contains("public index present"), "{}", calls());

        // The index setup made and recorded is kept, and no container runs.
        // A stage left by a run that stopped early still goes; a folder
        // that is not named as a stage (six letters or digits) stays.
        fs::create_dir_all(roh.join(".roh-index.og-GHIJKL")).unwrap();
        fs::create_dir_all(roh.join(".roh-index.og-old-backup")).unwrap();
        let (ok, out) = run(None, "");
        assert!(ok, "{out}");
        assert!(out.contains("already present"), "{out}");
        assert_eq!(calls(), "");
        assert_eq!(stages(), [".roh-index.og-old-backup"]);
        fs::remove_dir(roh.join(".roh-index.og-old-backup")).unwrap();

        // A matching panel symlink may name a target in an abandoned
        // stage. Reclaiming that stage must send setup through fetch again.
        let abandoned = roh.join(".roh-index.og-ORPHAN");
        fs::create_dir(&abandoned).unwrap();
        fs::rename(&panel, abandoned.join("panel")).unwrap();
        std::os::unix::fs::symlink(".roh-index.og-ORPHAN/panel", &panel).unwrap();
        let (ok, out) = run(None, "");
        assert!(
            fs::symlink_metadata(&panel).is_ok_and(|m| m.is_file()),
            "reclaim must refetch the panel it removed: {out}"
        );
        rebuilt(ok, &out);

        // Matching bytes behind a symlink are not a reusable public index
        // or record. Replace the link and leave its target alone.
        for sidecar in [&index, &stamp] {
            let outside = d.0.join(sidecar.file_name().unwrap());
            let bytes = fs::read(sidecar).unwrap();
            fs::write(&outside, &bytes).unwrap();
            fs::remove_file(sidecar).unwrap();
            std::os::unix::fs::symlink(&outside, sidecar).unwrap();
            let (ok, out) = run(None, "");
            assert!(
                fs::symlink_metadata(sidecar).is_ok_and(|m| m.is_file()),
                "symlink remained at {}: {out}",
                sidecar.display(),
            );
            assert_eq!(fs::read(&outside).unwrap(), bytes, "{out}");
            rebuilt(ok, &out);
        }

        // An index changed after setup recorded it is built again, also one
        // that loads and lists a name: only the recorded index is trusted.
        let (ok, out) = run(Some("OTHER chr9"), "");
        rebuilt(ok, &out);
        // An index setup did not record (an older setup made it) is built
        // again, even when it is good.
        fs::remove_file(&stamp).unwrap();
        let (ok, out) = run(None, "");
        rebuilt(ok, &out);

        // A .csi beside the panel would be read before the .tbi, under
        // either of the two names htslib tries.
        let csi2 = roh.join("roh_af_test.tsv.csi");
        fs::write(&csi, "CSI").unwrap();
        fs::write(&csi2, "CSI").unwrap();
        let (ok, out) = run(None, "");
        assert!(ok && !csi.exists() && !csi2.exists(), "{out}");
        // A folder of that name is not setup's: it stays with what is in
        // it, and the .tbi goes, so step 11 reads no index.
        fs::create_dir_all(&csi2).unwrap();
        fs::write(csi2.join("keep"), "x").unwrap();
        let (ok, out) = run(None, "");
        assert!(!ok, "{out}");
        assert!(out.contains("setup removed the .tbi"), "{out}");
        assert!(csi2.join("keep").exists() && !index.exists(), "{out}");
        fs::remove_dir_all(&csi2).unwrap();
        let (ok, out) = run(None, "");
        rebuilt(ok, &out);

        // A folder at the .tbi of a panel to be fetched again stays, and
        // setup says that step 11 still reads it, not that step 11 has no
        // panel. No download is tried.
        let bytes = fs::read(&panel).unwrap();
        fs::write(&panel, "changed").unwrap();
        fs::remove_file(&index).unwrap();
        fs::create_dir_all(index.join("keep")).unwrap();
        let (ok, out) = run(None, "");
        assert!(!ok, "{out}");
        assert!(
            out.contains("step 11 reads it and may find no sites"),
            "{out}"
        );
        assert!(!out.contains("without it"), "{out}");
        assert!(index.join("keep").exists(), "{out}");
        fs::remove_dir_all(&index).unwrap();
        fs::write(&panel, &bytes).unwrap();
        let (ok, out) = run(None, "");
        rebuilt(ok, &out);

        // A FIFO for the record, or for the index, is read as no record: it
        // does not block setup.
        for fifo in [&stamp, &index] {
            fs::remove_file(fifo).unwrap();
            assert!(Command::new("mkfifo").arg(fifo).status().unwrap().success());
            let (ok, out) = run(None, "");
            rebuilt(ok, &out);
        }

        // A panel that is a relative symlink is indexed from the file it
        // names, not from a file of that name beside the stage.
        let bytes = fs::read(&panel).unwrap();
        fs::write(genome.join("source.tsv.gz"), &bytes).unwrap();
        fs::write(roh.join("source.tsv.gz"), "chr9\t1\tA,G\t0.3\n").unwrap();
        fs::remove_file(&panel).unwrap();
        std::os::unix::fs::symlink("../source.tsv.gz", &panel).unwrap();
        fs::remove_file(&stamp).unwrap();
        let (ok, out) = run(None, "");
        rebuilt(ok, &out);
        assert!(
            calls().contains("cmp public panel"),
            "the mounted panel was accepted without comparing bytes: {}",
            calls()
        );

        // The host can read this target, but it is outside the engine's
        // mounted genome tree. Staging succeeds and public validation fails.
        fs::remove_file(&panel).unwrap();
        std::os::unix::fs::symlink("../../roh_af_test.tsv.gz", &panel).unwrap();
        assert_eq!(fs::read(&panel).unwrap(), bytes);
        fs::remove_file(&stamp).unwrap();
        let (ok, out) = run(None, "");
        assert!(!ok, "an unmounted public panel was accepted: {out}");
        assert!(calls().contains("tabix -f -s1 -b2 -e2 "), "{}", calls());
        assert!(
            !calls().contains("cmp public panel"),
            "the engine compared an unmounted panel: {}",
            calls()
        );
        assert!(!index.exists() && !stamp.exists(), "{out}");
        assert!(stages().is_empty(), "{out}");

        fs::remove_file(&panel).unwrap();
        fs::write(&panel, &bytes).unwrap();

        // A build that fails, that exits 0 with a bad index, or whose index
        // lists names but finds no records or records on another sequence,
        // leaves no index, record or stage. Step 11 then has no panel.
        for mode in ["fail", "bad", "empty", "wrong-sequence"] {
            let _ = fs::remove_file(&stamp);
            let (ok, out) = run(Some("PARTIAL"), mode);
            assert!(!ok, "{mode}: {out}");
            assert!(
                out.contains("step 11 gives every site AF 0.4 until it is"),
                "{mode}: {out}"
            );
            assert!(!index.exists() && !stamp.exists(), "{mode}: {out}");
            assert_eq!(stages(), Vec::<String>::new(), "{mode}");
        }

        // When the broken index cannot be removed, setup says so.
        if !rustix::process::getuid().is_root() {
            fs::write(&index, "PARTIAL").unwrap();
            fs::set_permissions(&roh, fs::Permissions::from_mode(0o555)).unwrap();
            let (ok, out) = run(None, "");
            fs::set_permissions(&roh, fs::Permissions::from_mode(0o755)).unwrap();
            assert!(!ok, "{out}");
            assert!(
                out.contains("step 11 reads it and may find no sites"),
                "{out}"
            );
        }
    }
}
