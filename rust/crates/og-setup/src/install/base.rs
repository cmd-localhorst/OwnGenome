//! Full setup, the ClinVar refresh, and the installers shared by those modes.

mod clinvar;
mod data;

use super::clinical::{self, ClinicalStatus};
use super::{
    DEFAULT_RUN, Missing, Ported, Run, SETUP_PARTIAL_EXIT, annotation, command_v, keep, panels,
    run_module, shell_quote, small,
};
use crate::components::{ANNOTATION_SCORE_TERMS, CYRIUS_TERMS, PRS_ACADEMIC_TERMS};
use crate::disk::{Probe, Shell};
use crate::engine::{Place, RunIn, cpath};
use crate::images::{Engine, PullCounts, pipeline_images, pull_images_counts};
use std::fs::{self, File, Permissions};
use std::io::{self, BufRead, Write};
use std::os::unix::fs::PermissionsExt;
use std::path::Path;

pub const PORTED: &[Ported] = &[
    Ported::mode(DEFAULT_RUN),
    Ported::mode("no-clinical-data"),
    Ported::mode("everything"),
    Ported::mode("refresh"),
    Ported::made(
        "strchive-data",
        "../../../tests/fake-docker/rv-setup-partial-status.sh",
    ),
];

pub fn run(key: &str, r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    Some(match key {
        DEFAULT_RUN => full(r, true, out, err),
        "no-clinical-data" => full(r, false, out, err),
        "everything" => everything(r, out, err),
        "refresh" => refresh(r, out, err),
        "strchive-data" => u8::from(!data::strchive(r, out, err)),
        _ => return None,
    })
}

pub(super) use data::part_cli;

const RULE: &str = "============================================";

fn banner(r: &Run, out: &mut dyn Write) -> bool {
    let _ = writeln!(
        out,
        "{RULE}\n  OwnGenome — Setup\n  Data directory: {}\n{RULE}\n",
        r.genome
    );
    let engine = Engine::from_vars(&r.vars);
    if !command_v(&engine.cmd) {
        let _ = writeln!(
            out,
            "ERROR: Docker is not installed.\n  Install Docker: https://docs.docker.com/get-docker/"
        );
        return false;
    }
    if !engine.quiet(&["info"]) {
        let _ = writeln!(
            out,
            "ERROR: Docker daemon is not running.\n  Start Docker Desktop or run: sudo systemctl start docker"
        );
        return false;
    }
    let _ = writeln!(out, "[OK] Docker is running.");
    true
}

fn phase(out: &mut dyn Write, name: &str) {
    let _ = writeln!(out, "\n=== {name} ===");
}

fn full(r: &Run, clinical: bool, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if !banner(r, out) {
        return 1;
    }
    let g = &r.genome;
    if !keep::mkdir_p(g, err) {
        return 1;
    }
    if let Err(e) = fs::set_permissions(g, Permissions::from_mode(0o700)) {
        let _ = writeln!(err, "ERROR: cannot set permissions on {g}: {e}");
        return 1;
    }
    let Some(free) = Shell
        .free_kib(Path::new(g))
        .and_then(|v| v.parse::<u64>().ok())
    else {
        let _ = writeln!(err, "ERROR: cannot check free space in {g}");
        return 1;
    };
    let gib = free / 1_048_576;
    if gib < 50 {
        let _ = writeln!(
            out,
            "WARNING: Only {gib} GB free in {g}. Need at least 50 GB for references."
        );
    }
    let _ = writeln!(out, "[OK] {gib} GB free in {g}.");

    let fasta = r.vars.get("REF_FASTA").unwrap_or_default();
    let refdir = keep::dirname(fasta);
    let cv = format!("{g}/clinvar");
    phase(
        out,
        "Phase 1: Reference Genome (~0.9 GB download, ~3.2 GB unpacked)",
    );
    if !reference(r, fasta, &refdir, out, err) {
        return 1;
    }
    phase(out, "Phase 2: ClinVar Database (~200 MB)");
    let Some(guard) = clinvar::guard(&cv, out, err) else {
        return 1;
    };
    if !clinvar::install(r, &cv, out, err) {
        return 1;
    }
    phase(out, "Phase 3: Docker Images (~10-15 GB total)");
    let images = match pipeline_images(&r.root) {
        Ok(images) => images,
        Err(e) => {
            let _ = writeln!(err, "{e}");
            return 1;
        }
    };
    let counts = pull_images_counts(&Engine::from_vars(&r.vars), &images, &r.vars, out, err);
    if counts.failed != 0 {
        return 1;
    }
    let mut missing = Missing::default();
    let retry = shell_quote(&r.script);
    match panels::prepare_og(r, out) {
        Some(false) => {
            let _ = writeln!(
                out,
                "[OK] og (bin/.og) already built from this checkout's rust/."
            );
        }
        Some(true) => {
            let _ = writeln!(out, "[OK] og (bin/.og) built.");
        }
        None => {
            let _ = writeln!(
                out,
                "[WARN] Could not build og. Steps 04, 05, 07, 25 and 33 stop without it; run: {} --og",
                r.script
            );
            missing.note(
                "og, OwnGenome's own binary (steps 04, 05, 07, 25 and 33)",
                &format!("{retry} --og"),
            );
        }
    }
    clinvar::conflicting(r, &cv, &mut missing, out, err);
    drop(guard);

    phase(
        out,
        "Phase 4: Sequence dictionary and pinned data files (~350 MB)",
    );
    data::reference_data(r, fasta, &refdir, &mut missing, out, err);
    let base = r.vars.get("SETUP_EVERYTHING_SCOPE") == Some("base");
    if !base {
        if small::sample_qc_data(r, out, err) != 0 {
            missing.note(
                "somalier's sites and VerifyBamID2's panel (step 33)",
                &format!("{retry} --sample-qc-data \"{g}\""),
            );
        }
        if !data::strchive(r, out, err) {
            let version = r.version("STRCHIVE_VERSION");
            missing.note(
                &format!("STRchive {version} catalog (steps 09 and 9b)"),
                &format!("{retry} --strchive-data \"{g}\""),
            );
        }
    }
    if !data::tandem_repeats(r, out, err) {
        missing.note(
            "GIAB tandem-repeat map (step 04c)",
            &format!("{retry} \"{g}\""),
        );
    }
    if !data::prs(r, out, err) && base {
        missing.note(
            "PGS Catalog scores or pgsc_calc (step 25)",
            &format!("{retry} --everything \"{g}\""),
        );
    }
    let mut clinical_status = ClinicalStatus::Ready;
    if !base {
        phase(
            out,
            "Phase 5: AnnotSV annotation data (~5.3 GB + ~1.7 GB download, ~20 GB unpacked)",
        );
        if annotation::annotsv_data(r, out, err) != 0 {
            let sv = r.version("GNOMAD_SV_VERSION");
            let mane = r.version("MANE_RELEASE");
            missing.note(
                &format!("AnnotSV data: the bundle, gnomAD-SV {sv} and MANE {mane} (step 05)"),
                &format!("{retry} --annotsv-data \"{g}\""),
            );
        }
        phase(out, "Phase 6: Clinical reference data");
        if clinical {
            clinical_status = clinical::clinical_status(r, &mut missing, out, err);
        } else {
            let _ = writeln!(
                out,
                "[SKIP] Clinical data (--no-clinical-data): steps 13, 30, 23, 31 and 17 need the caches or bundle.\n  Install later: ./scripts/setup.sh --clinical-data \"{g}\""
            );
        }
    }
    let mode = if base {
        SummaryMode::Base
    } else {
        SummaryMode::Full(clinical_status)
    };
    summary(g, &refdir, &cv, counts, &missing, mode, out)
}

enum SummaryMode {
    Base,
    Full(ClinicalStatus),
}

fn summary(
    genome: &str,
    reference: &str,
    clinvar: &str,
    counts: PullCounts,
    missing: &Missing,
    mode: SummaryMode,
    out: &mut dyn Write,
) -> u8 {
    let _ = writeln!(out, "\n{RULE}");
    let n = missing.len();
    let (base, clinical) = match mode {
        SummaryMode::Base => (true, ClinicalStatus::Ready),
        SummaryMode::Full(status) => (false, status),
    };
    let partial = n != 0 || clinical != ClinicalStatus::Ready;
    if !partial {
        let title = if base {
            "Base setup complete!"
        } else {
            "Setup complete!"
        };
        let _ = writeln!(out, "  {title}");
    } else if n == 0 {
        let clinical_title = if clinical == ClinicalStatus::CleanupPending {
            "clinical download cleanup pending"
        } else {
            "clinical data setup incomplete"
        };
        let _ = writeln!(out, "  Setup finished: core ready, {clinical_title}");
    } else {
        let plural = if n == 1 { "" } else { "s" };
        let _ = writeln!(
            out,
            "  Setup finished: core ready, {n} item{plural} missing"
        );
    }
    let _ = writeln!(
        out,
        "\n  Reference genome:  {reference}/\n  ClinVar database:  {clinvar}/\n  Docker images:     {} pulled, {} cached\n{RULE}",
        counts.pulled, counts.skipped
    );
    if n != 0 {
        let _ = write!(out, "{}", missing.text());
    }
    if !base {
        let _ = writeln!(
            out,
            "\nNext steps:\n  1. Place your FASTQ/BAM/VCF in: {genome}/<sample_name>/\n  2. Run: export GENOME_DIR={genome}\n  3. Run: ./scripts/validate-setup.sh <sample_name>\n  4. Run: ./scripts/run-all.sh <sample_name> <male|female>"
        );
        if partial {
            let retry = if n != 0 {
                "Run the retry commands above, or this setup again."
            } else if clinical == ClinicalStatus::CleanupPending {
                "Fix the download cleanup problem and run setup again."
            } else {
                "Check the clinical data warnings above and run setup again."
            };
            let _ = writeln!(
                out,
                "\nSetup exits with status {SETUP_PARTIAL_EXIT}: a partial setup. {retry}"
            );
        }
    }
    if partial { SETUP_PARTIAL_EXIT } else { 0 }
}

fn everything(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let manifest = r.root.join("assets/everything.tsv");
    let rows = match fs::read_to_string(&manifest) {
        Ok(rows) if !rows.is_empty() => rows,
        _ => {
            let _ = writeln!(
                err,
                "ERROR: missing installer manifest: {}",
                manifest.display()
            );
            return 1;
        }
    };
    let cmd = shell_quote(&r.script);
    let dir = shell_quote(&r.genome);
    let base_retry = format!("{cmd} --everything {dir}");
    let _ = writeln!(
        out,
        "=== Download and use terms (docs/00-reference-setup.md) ==="
    );
    for term in ANNOTATION_SCORE_TERMS
        .into_iter()
        .chain([CYRIUS_TERMS])
        .chain(PRS_ACADEMIC_TERMS)
        .chain(["PyPGx bundle: upstream publishes no licence terms for the data bundle."])
    {
        let _ = writeln!(out, "  {term}");
    }
    let mut scope = r.clone();
    scope.vars.set("SETUP_EVERYTHING_SCOPE", "base");
    let _ = writeln!(out, "=== Everything base setup ===");
    let mut missing = Missing::default();
    if full(&scope, true, out, err) != 0 {
        missing.note(
            "base setup (see the base setup messages above)",
            &base_retry,
        );
    }
    scope.vars.set("SETUP_EVERYTHING_SCOPE", "row");
    scope.vars.set("STR_EXTRA_LOCI", "yes");
    let mut count = 0;
    for line in rows.lines() {
        let mut fields = line.splitn(5, '\t');
        if fields.next() != Some("setup") {
            continue;
        }
        count += 1;
        let flag = fields.next().unwrap_or_default();
        let reason = fields.nth(2).unwrap_or_default();
        let _ = writeln!(out, "=== Everything installer: {flag} ===");
        let Some(key) = flag.strip_prefix("--").filter(|k| *k != "everything") else {
            missing.note(&format!("invalid setup row: {flag}"), &base_retry);
            continue;
        };
        let result = run_module(key, &scope, out, err).unwrap_or_else(|| {
            let _ = writeln!(err, "ERROR: unknown setup flag: {flag}");
            2
        });
        if result != 0 {
            missing.note(
                &format!("{flag} ({reason})"),
                &format!("STR_EXTRA_LOCI=yes {cmd} {flag} {dir}"),
            );
        }
    }
    if count == 0 {
        let _ = writeln!(err, "ERROR: no installer rows in {}", manifest.display());
        return 1;
    }
    if missing.is_empty() {
        let _ = writeln!(out, "Everything setup complete!");
        0
    } else {
        let _ = write!(out, "{}", missing.text());
        let _ = writeln!(
            out,
            "Everything setup exits with status {SETUP_PARTIAL_EXIT}."
        );
        SETUP_PARTIAL_EXIT
    }
}

fn refresh(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if !banner(r, out) {
        return 1;
    }
    let dir = format!("{}/clinvar", r.genome);
    let Some(_guard) = clinvar::guard(&dir, out, err) else {
        return 1;
    };
    phase(out, "Refreshing ClinVar");
    if let Ok(release) = fs::read_to_string(format!("{dir}/RELEASE")) {
        let _ = writeln!(out, "  Current release: {}", release.trim_end_matches('\n'));
    }
    if !clinvar::refresh(r, &dir, out, err) {
        return 1;
    }
    if keep::is_file(&format!("{dir}/clinvar_conflicting_plp_chr.vcf.gz.tbi")) {
        let _ = writeln!(
            out,
            "[OK] ClinVar refreshed: raw file, chr-prefixed file, pathogenic and conflicting subsets replaced."
        );
    } else {
        let _ = writeln!(
            out,
            "[OK] ClinVar refreshed: raw file, chr-prefixed file and pathogenic subset replaced; the conflicting subset was not built (see the warning above)."
        );
    }
    0
}

const REF_FASTA_URL: &str = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz";

fn reference(r: &Run, fasta: &str, refdir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    if !keep::mkdir_p(refdir, err) {
        return false;
    }
    let fai = format!("{fasta}.fai");
    if keep::is_file(fasta) && keep::is_file(&fai) {
        let _ = writeln!(out, "[OK] Reference genome already downloaded.");
    } else {
        let url = r.vars.nonempty("REF_FASTA_URL").unwrap_or(REF_FASTA_URL);
        let sums = format!("{}/md5checksums.txt", keep::dirname(url));
        let md5 = r.vars.get("REF_FASTA_MD5").unwrap_or(&sums);
        let fai_md5 = r.vars.get("REF_FAI_MD5").unwrap_or(&sums);
        let _ = writeln!(
            out,
            "Downloading GRCh38 reference genome...\n  Source: {url}"
        );
        if !keep::is_file(fasta) && !download_reference(r, fasta, url, md5, out, err) {
            return false;
        }
        if !keep::is_file(&fai) {
            let fai_url = format!("{}.fai", url.strip_suffix(".gz").unwrap_or(url));
            if fai_md5.is_empty() || !r.fetch(&fai_url, Path::new(&fai), "md5", fai_md5, err) {
                let _ = writeln!(out, "  Generating index with samtools...");
                let Some(reference) = container_path(r, fasta, err) else {
                    return false;
                };
                if !container(
                    r,
                    refdir,
                    &[
                        &r.version("SAMTOOLS_IMAGE"),
                        "samtools",
                        "faidx",
                        &reference,
                    ],
                    out,
                    err,
                ) {
                    return false;
                }
            }
        }
        let _ = writeln!(out, "[OK] Reference genome downloaded.");
    }
    if let Ok(file) = File::open(&fai) {
        let n = io::BufReader::new(file)
            .split(b'\n')
            .map_while(Result::ok)
            .filter(|l| !l.is_empty())
            .count();
        let _ = writeln!(out, "[OK] Reference: {fasta} ({n} sequences)");
    }
    true
}

fn download_reference(
    r: &Run,
    fasta: &str,
    url: &str,
    md5: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let kind = if md5.is_empty() { "" } else { "md5" };
    let name = basename(url);
    let unpack = url.ends_with(".gz");
    let download = if unpack {
        format!("{}/{name}", r.vars.get("OG_DOWNLOADS").unwrap_or_default())
    } else {
        fasta.to_owned()
    };
    if unpack {
        keep::adopt(
            r,
            &format!("{fasta}.download.gz"),
            &download,
            Some(&keep::Check {
                url,
                sum: (!md5.is_empty()).then_some((kind, md5)),
            }),
            out,
            err,
        );
    }
    if !r.fetch(url, Path::new(&download), kind, md5, err) {
        let _ = writeln!(out, "  The download is resumed when setup.sh runs again.");
        return false;
    }
    if !unpack {
        return true;
    }
    let _ = writeln!(out, "  Unpacking {name}...");
    let tmp = format!("{fasta}.tmp");
    if gunzip(&download, &tmp, err) {
        return keep::mv(&tmp, fasta, err) && keep::done_with(r, &[&download], out, err);
    }
    keep::rm_rf(&[&tmp], err);
    if md5.is_empty() {
        keep::rm_rf(&[&download], err);
        let _ = writeln!(
            err,
            "ERROR: could not unpack {name}; removed it, run setup.sh again."
        );
    } else {
        let _ = writeln!(
            err,
            "ERROR: could not unpack {name}, though it matches its md5; it is kept in {download}. Free some disk if it is full, and run setup.sh again."
        );
    }
    false
}

fn basename(path: &str) -> &str {
    path.rsplit('/').next().unwrap_or(path)
}

fn gunzip(from: &str, to: &str, err: &mut dyn Write) -> bool {
    let result = (|| {
        let mut gzip = flate2::read::MultiGzDecoder::new(File::open(from)?);
        io::copy(&mut gzip, &mut File::create(to)?)?;
        Ok::<_, io::Error>(())
    })();
    if let Err(e) = result {
        let _ = writeln!(err, "gzip: {from}: {e}");
        return false;
    }
    true
}

fn container_path(r: &Run, path: &str, err: &mut dyn Write) -> Option<String> {
    cpath(&r.genome, r.vars.nonempty("OG_DOWNLOADS"), path)
        .inspect_err(|e| {
            let _ = writeln!(err, "{e}");
        })
        .ok()
}

fn container(r: &Run, rw: &str, args: &[&str], out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let spec = RunIn {
        rw: vec![rw.to_owned()],
        ..RunIn::default()
    };
    let args: Vec<_> = args.iter().map(|s| (*s).to_owned()).collect();
    let _ = out.flush();
    let _ = err.flush();
    match spec.run(
        &Engine::from_vars(&r.vars).cmd,
        &Place::from_vars(&r.vars),
        &args,
    ) {
        Ok(status) => status == 0,
        Err(e) => {
            let _ = writeln!(err, "{e}");
            false
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn full_setup_reports_cleanup_failure_without_missing_data() {
        let mut output = Vec::new();
        let status = summary(
            "genome",
            "genome/reference",
            "genome/clinvar",
            PullCounts::default(),
            &Missing::default(),
            SummaryMode::Full(ClinicalStatus::CleanupPending),
            &mut output,
        );
        let output = String::from_utf8(output).unwrap();
        assert_eq!(status, SETUP_PARTIAL_EXIT, "{output}");
        assert!(
            output.contains("clinical download cleanup pending"),
            "{output}"
        );
        assert!(!output.contains("missing"), "{output}");
        assert!(!output.contains("Setup complete!"), "{output}");
    }
}
