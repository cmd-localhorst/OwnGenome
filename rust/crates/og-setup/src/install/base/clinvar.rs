use super::{container, container_path, keep, panels};
use crate::install::{Missing, Run, shell_quote};
use crate::lock;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

const RAW: &str = "clinvar.vcf.gz";
const CHR: &str = "clinvar_chr.vcf.gz";
const PATHOGENIC: &str = "clinvar_pathogenic_chr.vcf.gz";
const CONFLICTING: &str = "clinvar_conflicting_plp_chr.vcf.gz";
const REFRESH_INCOMPLETE: &str = ".refresh-incomplete";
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
    let marker = Path::new(dir).join(REFRESH_INCOMPLETE);
    match fs::symlink_metadata(&marker) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot check {}: {e}", marker.display());
            return false;
        }
        Ok(_) => {
            let _ = writeln!(
                err,
                "ERROR: ClinVar refresh is incomplete. Run ./scripts/setup.sh --refresh clinvar {}",
                shell_quote(&r.genome),
            );
            return false;
        }
    }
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
            || !publish(&stage, dir, &[CHR, PATHOGENIC], out, err)
        {
            return false;
        }
    } else if !keep::is_file(&format!("{dir}/RELEASE")) && !record_release(dir, out, err) {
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
    let built = container(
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
    );
    if !built {
        return false;
    }
    // Treat the optional subset as a pair. A missing half cannot be
    // published, and a refresh can still publish the required core files.
    let vcf = Path::new(stage).join(CONFLICTING);
    let index = Path::new(stage).join(format!("{CONFLICTING}.tbi"));
    if let Some(path) = [vcf, index].into_iter().find(|path| !path.is_file()) {
        let _ = writeln!(
            err,
            "[WARN] The conflicting ClinVar build did not produce {}.",
            path.display()
        );
        return false;
    }
    true
}

fn publish(
    stage: &str,
    dir: &str,
    files: &[&str],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let dir_path = Path::new(dir);
    let marker = dir_path.join(REFRESH_INCOMPLETE);
    // Normal setup can also replace an existing VCF/index pair. Persist the
    // marker before any live changes, and let an explicit refresh recover it.
    let begin = (|| -> io::Result<()> {
        for &name in files {
            let vcf_step = match name {
                RAW => "the ClinVar download",
                CHR => "bcftools annotate for the chr-prefixed ClinVar file",
                PATHOGENIC => "bcftools view for the pathogenic ClinVar subset",
                CONFLICTING => "bcftools view for the conflicting ClinVar subset",
                _ => "the ClinVar build",
            };
            let index_step = if name == RAW {
                "the ClinVar index download"
            } else {
                "bcftools index"
            };
            for (file, step) in [
                (name.to_owned(), vcf_step),
                (format!("{name}.tbi"), index_step),
            ] {
                let path = Path::new(stage).join(file);
                File::open(&path)
                    .and_then(|file| file.sync_all())
                    .map_err(|e| {
                        io::Error::new(
                            e.kind(),
                            format!("{} (expected from {step}): {e}", path.display()),
                        )
                    })?;
            }
        }
        match File::options().write(true).create_new(true).open(&marker) {
            Ok(file) => file.sync_all()?,
            Err(e)
                if e.kind() == io::ErrorKind::AlreadyExists
                    && fs::symlink_metadata(&marker)?.is_file() => {}
            Err(e) => return Err(e),
        }
        rustix::fs::fsync(File::open(dir_path)?)?;
        Ok(())
    })();
    if let Err(e) = begin {
        let _ = writeln!(
            err,
            "ERROR: cannot prepare ClinVar publication in {dir}: {e}"
        );
        return false;
    }
    if files.contains(&RAW)
        && !files.contains(&CONFLICTING)
        && !keep::rm_rf(
            &[
                &format!("{dir}/{CONFLICTING}.tbi"),
                &format!("{dir}/{CONFLICTING}"),
            ],
            err,
        )
    {
        return false;
    }
    let replaces_pathogenic = files.contains(&PATHOGENIC);
    if replaces_pathogenic
        && !keep::rm_rf(
            &[
                &format!("{dir}/RELEASE"),
                &format!("{dir}/clinvar_pathogenic_chr.norm.vcf.gz"),
                &format!("{dir}/clinvar_pathogenic_chr.norm.vcf.gz.tbi"),
            ],
            err,
        )
    {
        return false;
    }
    // The data files are moved before their indexes, as in setup.sh.
    for suffix in ["", ".tbi"] {
        for name in files {
            let file = format!("{name}{suffix}");
            if !keep::rename_atomic(&format!("{stage}/{file}"), &format!("{dir}/{file}"), err) {
                return false;
            }
        }
    }
    if !keep::rm_rf(&[stage], err) || (replaces_pathogenic && !record_release(dir, out, err)) {
        return false;
    }
    let finish = (|| -> io::Result<()> {
        let release = dir_path.join("RELEASE");
        if release.try_exists()? {
            File::open(release)?.sync_all()?;
        }
        let directory = File::open(dir_path)?;
        rustix::fs::fsync(&directory)?;
        fs::remove_file(&marker)?;
        rustix::fs::fsync(&directory)?;
        Ok(())
    })();
    if let Err(e) = finish {
        let _ = writeln!(
            err,
            "ERROR: cannot finish ClinVar publication in {dir}: {e}"
        );
        return false;
    }
    true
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
        && publish(&stage, dir, &[CONFLICTING], out, err)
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
    let has_conflicting =
        panels::need_og(r, SUBSET_PURPOSE, out) && build_conflicting(r, &stage, &stage, out, err);
    let files: &[&str] = if has_conflicting {
        &[RAW, CHR, PATHOGENIC, CONFLICTING]
    } else {
        let _ = writeln!(
            err,
            "[WARN] Could not build the conflicting ClinVar subset of the new release; step 06 says those records were not checked until setup.sh builds it."
        );
        &[RAW, CHR, PATHOGENIC]
    };
    publish(&stage, dir, files, out, err)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    struct Scratch(PathBuf);

    impl Scratch {
        fn new(name: &str) -> Self {
            let root = std::env::temp_dir()
                .join(format!("og-clinvar-publish-{}-{name}", std::process::id()));
            fs::create_dir(&root).unwrap();
            Self(root)
        }

        fn stage(&self) -> PathBuf {
            let stage = self.0.join(".build");
            fs::create_dir(&stage).unwrap();
            stage
        }
    }

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn missing_required_index_names_the_file_and_producer_before_publication() {
        let scratch = Scratch::new("missing-index");
        let stage = scratch.stage();
        fs::write(stage.join(CHR), b"new VCF").unwrap();
        fs::write(scratch.0.join(CHR), b"old VCF").unwrap();
        let index = format!("{CHR}.tbi");
        fs::write(scratch.0.join(&index), b"old index").unwrap();
        let mut err = Vec::new();
        assert!(!publish(
            stage.to_str().unwrap(),
            scratch.0.to_str().unwrap(),
            &[CHR],
            &mut Vec::new(),
            &mut err,
        ));
        assert_eq!(fs::read(scratch.0.join(CHR)).unwrap(), b"old VCF");
        assert_eq!(fs::read(scratch.0.join(&index)).unwrap(), b"old index");
        assert!(!scratch.0.join(REFRESH_INCOMPLETE).exists());
        let err = String::from_utf8(err).unwrap();
        assert!(err.contains(".build/clinvar_chr.vcf.gz.tbi"), "{err}");
        assert!(err.contains("bcftools index"), "{err}");
    }

    #[test]
    fn refresh_can_publish_the_required_pairs_without_the_optional_subset() {
        let scratch = Scratch::new("optional-subset");
        let stage = scratch.stage();
        let required = [RAW, CHR, PATHOGENIC];
        for name in required {
            fs::write(stage.join(name), b"new VCF").unwrap();
            fs::write(stage.join(format!("{name}.tbi")), b"new index").unwrap();
        }
        fs::write(scratch.0.join(CONFLICTING), b"older subset").unwrap();
        fs::write(scratch.0.join(format!("{CONFLICTING}.tbi")), b"older index").unwrap();
        let mut err = Vec::new();
        assert!(
            publish(
                stage.to_str().unwrap(),
                scratch.0.to_str().unwrap(),
                &required,
                &mut Vec::new(),
                &mut err,
            ),
            "{}",
            String::from_utf8_lossy(&err)
        );
        for name in required {
            assert_eq!(fs::read(scratch.0.join(name)).unwrap(), b"new VCF");
            assert_eq!(
                fs::read(scratch.0.join(format!("{name}.tbi"))).unwrap(),
                b"new index"
            );
        }
        assert!(!scratch.0.join(CONFLICTING).exists());
        assert!(!scratch.0.join(format!("{CONFLICTING}.tbi")).exists());
        assert!(!scratch.0.join(REFRESH_INCOMPLETE).exists());
    }
}
