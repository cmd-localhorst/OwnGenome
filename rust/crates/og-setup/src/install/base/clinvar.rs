use super::{container, container_path, keep, panels};
use crate::install::{Missing, Run, shell_quote};
use crate::lock;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

const RAW: &str = "clinvar.vcf.gz";
const CHR: &str = "clinvar_chr.vcf.gz";
const PATHOGENIC: &str = "clinvar_pathogenic_chr.vcf.gz";
const CONFLICTING: &str = "clinvar_conflicting_plp_chr.vcf.gz";
const SUBSET_PURPOSE: &str = "builds the conflicting ClinVar subset of step 06";

pub(super) fn guard(dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> Option<File> {
    if !keep::mkdir_p(dir, err) {
        return None;
    }
    let path = Path::new(dir);
    lock::directory_guard(path, path, out)
        .inspect_err(|e| {
            let _ = writeln!(err, "ERROR: cannot lock ClinVar in {dir}: {e}");
        })
        .ok()
}

fn download(r: &Run, dir: &str, err: &mut dyn Write) -> bool {
    let raw = format!("{dir}/{RAW}");
    let index = format!("{raw}.tbi");
    let Some(url) = r.source_of("clinvar", "url", err) else {
        return false;
    };
    let Some(checksum) = r.source_of("clinvar", "value", err) else {
        return false;
    };
    let Some(index_url) = r.source_of("clinvar_index", "url", err) else {
        return false;
    };
    (keep::is_file(&raw) || r.fetch(&url, Path::new(&raw), "md5", &checksum, err))
        && (keep::is_file(&index) || r.fetch(&index_url, Path::new(&index), "", "", err))
}

pub(super) fn install(r: &Run, dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    if keep::is_file(&format!("{dir}/{RAW}")) && keep::is_file(&format!("{dir}/{RAW}.tbi")) {
        let _ = writeln!(
            out,
            "[OK] ClinVar database already downloaded. To replace it with the current release:\n  ./scripts/setup.sh --refresh clinvar {}",
            r.genome
        );
    } else {
        let _ = writeln!(out, "Downloading ClinVar database...");
        if !download(r, dir, err) {
            return false;
        }
    }
    if !keep::is_file(&format!("{dir}/{CHR}.tbi"))
        || !keep::is_file(&format!("{dir}/{PATHOGENIC}.tbi"))
    {
        let stage = format!("{dir}/.build");
        if !keep::rm_rf(&[&stage], err)
            || !keep::mkdir_p(&stage, err)
            || !build_derived(r, dir, &stage, out, err)
            || !publish(&stage, dir, err)
        {
            return false;
        }
    }
    if !keep::is_file(&format!("{dir}/RELEASE")) && !record_release(dir, out, err) {
        return false;
    }
    let _ = writeln!(
        out,
        "[OK] ClinVar database and its chr-prefixed and pathogenic subsets are ready."
    );
    true
}

fn build_derived(
    r: &Run,
    raw: &str,
    stage: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let Some(raw) = container_path(r, raw, err) else {
        return false;
    };
    let Some(dest) = container_path(r, stage, err) else {
        return false;
    };
    let rename = format!("{stage}/chr_rename.txt");
    let map = (1..=22)
        .map(|n| format!("{n} chr{n}\n"))
        .collect::<String>()
        + "X chrX\nY chrY\nMT chrM\n";
    if let Err(e) = fs::write(&rename, map) {
        let _ = writeln!(err, "ERROR: cannot write {rename}: {e}");
        return false;
    }
    let image = r.version("BCFTOOLS_IMAGE");
    let chr = format!("{dest}/{CHR}");
    let pathogenic = format!("{dest}/{PATHOGENIC}");
    let _ = writeln!(out, "  Creating chr-prefixed ClinVar...");
    if !container(
        r,
        stage,
        &[
            &image,
            "bcftools",
            "annotate",
            "--rename-chrs",
            &format!("{dest}/chr_rename.txt"),
            &format!("{raw}/{RAW}"),
            "-Oz",
            "-o",
            &chr,
        ],
        out,
        err,
    ) || !container(
        r,
        stage,
        &[&image, "bcftools", "index", "-f", "-t", &chr],
        out,
        err,
    ) {
        return false;
    }
    let _ = writeln!(out, "  Creating pathogenic/likely pathogenic subset...");
    container(
        r,
        stage,
        &[
            &image,
            "bcftools",
            "view",
            "-i",
            "CLNSIG~\"Pathogenic\" || CLNSIG~\"Likely_pathogenic\"",
            &chr,
            "-Oz",
            "-o",
            &pathogenic,
        ],
        out,
        err,
    ) && container(
        r,
        stage,
        &[&image, "bcftools", "index", "-f", "-t", &pathogenic],
        out,
        err,
    ) && keep::rm_rf(&[&rename], err)
}

fn build_conflicting(
    r: &Run,
    source: &str,
    stage: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let Some(source) = container_path(r, source, err) else {
        return false;
    };
    let Some(dest) = container_path(r, stage, err) else {
        return false;
    };
    let _ = writeln!(
        out,
        "  Creating the conflicting subset (records some labs call pathogenic)..."
    );
    // These arguments are interpreted by Bash inside the bcftools container.
    let input = format!("{source}/{CHR}").replace('\'', "'\\''");
    let output = format!("{dest}/{CONFLICTING}").replace('\'', "'\\''");
    let script = format!(
        "set -e\n    /pgp-bin/og clinvar conflicting-subset '{input}' \\\n      | bcftools view --no-version -Oz -o '{output}' -\n    bcftools index -f -t '{output}'"
    );
    container(
        r,
        stage,
        &[
            "-v",
            &format!("{}/bin:/pgp-bin:ro", r.root.display()),
            &r.version("BCFTOOLS_IMAGE"),
            "bash",
            "-o",
            "pipefail",
            "-c",
            &script,
        ],
        out,
        err,
    )
}

fn publish(stage: &str, dir: &str, err: &mut dyn Write) -> bool {
    // The data files are moved before their indexes, as in setup.sh.
    for suffix in ["", ".tbi"] {
        for name in [RAW, CHR, PATHOGENIC, CONFLICTING] {
            let file = format!("{name}{suffix}");
            let from = format!("{stage}/{file}");
            if keep::is_file(&from) && !keep::rename_atomic(&from, &format!("{dir}/{file}"), err) {
                return false;
            }
        }
    }
    keep::rm_rf(&[stage], err)
}

fn record_release(dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let raw = format!("{dir}/{RAW}");
    let date = File::open(&raw).ok().and_then(|file| {
        BufReader::new(flate2::read::MultiGzDecoder::new(file))
            .split(b'\n')
            .take(100)
            .map_while(Result::ok)
            .find_map(|line| {
                line.strip_prefix(b"##fileDate=")
                    .map(|v| String::from_utf8_lossy(v).into_owned())
            })
    });
    let date = date.unwrap_or_default();
    let date = if date.len() == 8 && date.bytes().all(|c| c.is_ascii_digit()) {
        format!("{}-{}-{}", &date[..4], &date[4..6], &date[6..])
    } else {
        date
    };
    if date.len() != 10
        || !date.bytes().enumerate().all(|(i, b)| {
            if i == 4 || i == 7 {
                b == b'-'
            } else {
                b.is_ascii_digit()
            }
        })
    {
        let _ = writeln!(
            out,
            "[WARN] {raw} has no ##fileDate line; its release date is unknown."
        );
        return true;
    }
    let path = format!("{dir}/RELEASE");
    let tmp = format!("{path}.tmp");
    if let Err(e) = fs::write(&tmp, format!("{date}\n")) {
        let _ = writeln!(err, "ERROR: cannot write {tmp}: {e}");
        return false;
    }
    if !keep::mv(&tmp, &path, err) {
        return false;
    }
    let _ = writeln!(out, "[OK] ClinVar release {date} (recorded in {path}).");
    true
}

pub(super) fn conflicting(
    r: &Run,
    dir: &str,
    missing: &mut Missing,
    out: &mut dyn Write,
    err: &mut dyn Write,
) {
    let chr = format!("{dir}/{CHR}");
    let subset = format!("{dir}/{CONFLICTING}");
    let mtime = |path| fs::metadata(path).and_then(|m| m.modified()).ok();
    let stale = !keep::is_file(&format!("{subset}.tbi")) || mtime(&chr) > mtime(&subset);
    if !keep::is_file(&chr) || !stale {
        return;
    }
    let stage = format!("{dir}/.build-conflicting");
    if keep::rm_rf(&[&stage], err)
        && keep::mkdir_p(&stage, err)
        && panels::need_og(r, SUBSET_PURPOSE, out)
        && build_conflicting(r, dir, &stage, out, err)
        && publish(&stage, dir, err)
    {
        let _ = writeln!(
            out,
            "[OK] ClinVar conflicting subset (records some labs call pathogenic, step 06) built."
        );
    } else {
        keep::rm_rf(&[&stage], err);
        let _ = writeln!(
            out,
            "[WARN] Could not build the conflicting ClinVar subset; step 06 says the records were not checked."
        );
        missing.note(
            "the conflicting ClinVar subset (step 06)",
            &format!(
                "{} --refresh clinvar \"{}\"",
                shell_quote(&r.script),
                r.genome
            ),
        );
    }
}

pub(super) fn refresh(r: &Run, dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let stage = format!("{dir}/.refresh");
    if !keep::mkdir_p(&stage, err) {
        return false;
    }
    let reset = (|| {
        for entry in fs::read_dir(&stage)? {
            let entry = entry?;
            if !entry.file_name().to_string_lossy().ends_with(".part") {
                let path = entry.path();
                if !keep::rm_rf(&[&path.to_string_lossy()], err) {
                    return Err(std::io::Error::other(format!(
                        "could not remove {}",
                        path.display()
                    )));
                }
            }
        }
        Ok::<_, std::io::Error>(())
    })();
    if let Err(e) = reset {
        let _ = writeln!(err, "ERROR: cannot reset {stage}: {e}");
        return false;
    }
    let _ = writeln!(out, "Downloading the current ClinVar release...");
    if !download(r, &stage, err) {
        return false;
    }
    if !build_derived(r, &stage, &stage, out, err) {
        let _ = writeln!(
            err,
            "ERROR: could not build the ClinVar files from the new release; the old ones are kept."
        );
        return false;
    }
    if !panels::need_og(r, SUBSET_PURPOSE, out) || !build_conflicting(r, &stage, &stage, out, err) {
        if !keep::rm_rf(
            &[
                &format!("{stage}/{CONFLICTING}.tbi"),
                &format!("{stage}/{CONFLICTING}"),
                &format!("{dir}/{CONFLICTING}.tbi"),
                &format!("{dir}/{CONFLICTING}"),
            ],
            err,
        ) {
            return false;
        }
        let _ = writeln!(
            err,
            "[WARN] Could not build the conflicting ClinVar subset of the new release; step 06 says those records were not checked until setup.sh builds it."
        );
    }
    if !keep::rm_rf(
        &[
            &format!("{dir}/RELEASE"),
            &format!("{dir}/clinvar_pathogenic_chr.norm.vcf.gz"),
            &format!("{dir}/clinvar_pathogenic_chr.norm.vcf.gz.tbi"),
        ],
        err,
    ) || !publish(&stage, dir, err)
    {
        let _ = writeln!(
            err,
            "ERROR: could not move the new ClinVar files into {dir}; they may mix two releases. Run setup.sh --refresh clinvar again."
        );
        return false;
    }
    record_release(dir, out, err)
}
