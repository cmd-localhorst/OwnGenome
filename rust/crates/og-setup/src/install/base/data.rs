use super::{basename, container, container_path, gunzip, keep, panels, small};
use crate::install::{Missing, Run, Vars, command_v, nonempty, sha256, shell_quote};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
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
        if nonempty(dest) {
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
        if nonempty(dest) {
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
        ok && nonempty(dest)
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
    for (path, feature) in [(&genes, "gene"), (&exons, "exon")] {
        if !nonempty(path) {
            ok &= gencode_table(&gz, path, feature, err);
        }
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
                exons.insert((chrom.to_vec(), number(start) - 1, number(end)));
            }
        }
        for (chrom, start, end) in exons {
            out.write_all(&chrom)?;
            writeln!(out, "\t{start}\t{end}")?;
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
    if (!nonempty(dest) || sha256(dest) != digest)
        && (!keep::rm_rf(&[&index], err) || !r.fetch(&url, dest, "sha256", &digest, err))
    {
        let _ = writeln!(
            out,
            "[WARN] Could not install step 11's allele-frequency panel: step 11 gives every site AF 0.4 without it. Re-run setup.sh to try again."
        );
        return false;
    }
    if nonempty(Path::new(&index)) {
        let _ = writeln!(
            out,
            "[OK] ROH allele-frequency panel (step 11) already present (sha256 matches ROH_AF_PANEL_SHA256)."
        );
        return true;
    }
    if let Some(cpath) = container_path(r, &path, err)
        && container(
            r,
            &dir,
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
    {
        let _ = writeln!(out, "[OK] ROH allele-frequency panel (step 11): {path}");
        return true;
    }
    keep::rm_rf(&[&index], err);
    let _ = writeln!(
        out,
        "[WARN] Could not index step 11's allele-frequency panel ({path}): step 11 gives every site AF 0.4 until it is. Re-run setup.sh to try again."
    );
    false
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
        "release={release} eh={eh_sha} loci={loci_sha} converter=og-str-catalog-1 extra={extra_sha}"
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
