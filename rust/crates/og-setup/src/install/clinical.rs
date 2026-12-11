//! The clinical data og installs: `--vep-cache` (the VEP cache of
//! VEP_CACHE_RELEASE, for step 13 and the Nextflow VEP) and
//! `--clinical-data` (that cache, the PCGR/CPSR bundle and the VEP cache of
//! PCGR_VEP_CACHE_RELEASE for step 17). Each does what its bash does
//! (setup.sh's install_vep_cache_opt_in and install_clinical_data,
//! common.sh's install_vep_cache, clinical_disk_ok and
//! install_pcgr_bundle): the same disk check before each item (56, 15 and
//! 52 GB peak plus a 5 GB margin), the same staging folder (`.extract.*`,
//! moved into place only when complete), the same downloads (kept in the
//! downloads folder, through [`Run::fetch`]), the same messages, retry
//! commands and exit status. Unpacking is the host's `tar xzf`, as in bash,
//! so the tree it leaves is the one bash leaves on the same host.
//!
//! [`part_cli`] answers `og setup install --part`, the three common.sh
//! helpers above as og runs them: step 13 installs its cache at run time
//! through install_vep_cache, and a full setup's bash calls all three.

use super::keep::{self, exists, is_file};
use super::{Missing, Ported, Run, Vars, shell_quote};
use crate::disk;
use crate::fetch::{self, Sources};
use crate::lock;
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

/// The keys this module runs.
pub const PORTED: &[Ported] = &[
    Ported::downloaded("vep-cache"),
    Ported::downloaded("clinical-data"),
];

/// Runs KEY when it is one of [`PORTED`]; its exit status.
pub fn run(key: &str, r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    Some(match key {
        "vep-cache" => vep_cache_opt_in(r, out, err),
        // Only a full setup lists what is missing; one flag exits with 1.
        "clinical-data" => clinical_data(r, &mut Missing::default(), out, err),
        _ => return None,
    })
}

/// Installation failures take precedence over cleanup failures in the
/// aggregate status. The cleanup operation still reports its own warning.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum ClinicalStatus {
    Ready,
    CleanupPending,
    InstallFailed,
}

fn is_dir(p: &str) -> bool {
    Path::new(p).is_dir()
}

/// One completion check for both an existing and a staged PCGR/CPSR bundle.
fn pcgr_bundle_ready(root: &str) -> bool {
    is_dir(&format!("{root}/data/grch38"))
}

/// Acquire the setup lock for staging cleanup and publication.
fn hold(lock_path: &Path, out: &mut dyn Write, err: &mut dyn Write) -> Option<lock::Lock> {
    match lock::acquire(lock_path, out) {
        Ok(l) => Some(l),
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            None
        }
    }
}

/// One field of a row of assets/data-sources.tsv (`source_of ID FIELD`:
/// path, url or value); its error goes to ERR.
pub fn source_field(r: &Run, id: &str, field: &str, err: &mut dyn Write) -> Option<String> {
    if field != "value" {
        return r.source_of(id, field, err);
    }
    let v = (|| -> Result<String, String> {
        let ctx = r.ctx()?;
        let s = Sources::read(&ctx.root)?;
        ctx.value(&s, s.get(id)?, None)
    })();
    v.map_err(|m| {
        let _ = writeln!(err, "{m}");
    })
    .ok()
}

/// vep_cache_row RELEASE: the table row of the VEP cache of RELEASE.
pub fn vep_cache_row(r: &Run, rel: &str, err: &mut dyn Write) -> Option<&'static str> {
    if rel == r.version("VEP_CACHE_RELEASE") {
        Some("vep_cache")
    } else if rel == r.version("PCGR_VEP_CACHE_RELEASE") {
        Some("pcgr_vep_cache")
    } else {
        let _ = writeln!(
            err,
            "ERROR: VEP cache {rel} is neither VEP_CACHE_RELEASE nor PCGR_VEP_CACHE_RELEASE"
        );
        None
    }
}

/// The checksum of the PCGR bundle: PCGR_DATA_SHA256 from the environment
/// when set (setup.sh's override, for fixtures and verified mirrors), else
/// versions.env's pin.
pub fn pcgr_sha256(r: &Run) -> String {
    r.vars
        .nonempty("PCGR_DATA_SHA256")
        .map(str::to_owned)
        .unwrap_or_else(|| r.version("PCGR_DATA_SHA256"))
}

/// clinical_disk_ok DIR PEAK LABEL [ARCHIVE] with the shell's df and du.
pub fn disk_ok(
    r: &Run,
    dir: &str,
    peak: u64,
    label: &str,
    archive: &str,
    out: &mut dyn Write,
) -> bool {
    let a = (!archive.is_empty()).then(|| {
        let path = Path::new(archive);
        let bytes = (|| {
            let ctx = r.ctx().ok()?;
            let sources = Sources::read(&ctx.root).ok()?;
            ["vep_cache", "pcgr_vep_cache", "pcgr_bundle"]
                .iter()
                .filter_map(|id| sources.get(id).ok())
                .find(|row| ctx.path(row, None).is_ok_and(|p| p == path))
                .and_then(|row| row.bytes)
        })();
        disk::ClinicalArchive { path, bytes }
    });
    disk::clinical_disk_ok(&disk::Shell, Path::new(dir), peak, label, a, &r.genome, out)
}

/// `rm -rf DIR/.extract.*`: the staging trees of stopped extractions.
fn clear_staging(dir: &str, err: &mut dyn Write) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        if e.file_name().to_string_lossy().starts_with(".extract.") {
            keep::rm_rf(
                &[&format!("{dir}/{}", e.file_name().to_string_lossy())],
                err,
            );
        }
    }
}

/// `mktemp -d DIR/.extract.XXXXXX`: a new folder only its owner can enter.
pub fn staging(dir: &str, err: &mut dyn Write) -> Option<String> {
    use std::hash::{BuildHasher, Hasher};
    use std::os::unix::fs::DirBuilderExt;
    const ABC: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    let mut last = None;
    for _ in 0..100 {
        let mut h = std::collections::hash_map::RandomState::new().build_hasher();
        h.write_u32(std::process::id());
        let mut n = h.finish();
        let suffix: String = (0..6)
            .map(|_| {
                let c = ABC[(n % ABC.len() as u64) as usize] as char;
                n /= ABC.len() as u64;
                c
            })
            .collect();
        let p = format!("{dir}/.extract.{suffix}");
        match std::fs::DirBuilder::new().mode(0o700).create(&p) {
            Ok(()) => return Some(p),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(e) => {
                last = Some(e);
                break;
            }
        }
    }
    let _ = writeln!(
        err,
        "mktemp: failed to create directory via template '{dir}/.extract.XXXXXX': {}",
        last.map_or_else(|| "File exists".to_owned(), |e| e.to_string())
    );
    None
}

/// `tar xzf ARCHIVE -C DIR`, the host's tar with its own messages.
fn untar(
    archive: &str,
    dir: &str,
    held: &lock::Lock,
    archive_lock: Option<&File>,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let _ = out.flush();
    let status = (|| {
        let mut command = Command::new("sh");
        // Give tar the setup lock on fd 3 and inherit the archive lock on
        // its own fd. Both locks survive a killed installer until tar exits.
        command.args([
            "-c",
            "exec 3<&0; exec tar \"$@\" </dev/null",
            "tar",
            "xzf",
            archive,
            "-C",
            dir,
        ]);
        let child_lock = archive_lock
            .map(|lock| rustix::io::fcntl_dupfd_cloexec(lock, 4))
            .transpose()?;
        crate::child::status_with_fd(&mut command, Stdio::from(held.duplicate()?), child_lock)
    })();
    match status {
        Ok(s) => s.success(),
        Err(e) => {
            let _ = writeln!(err, "ERROR: cannot run tar: {e}");
            false
        }
    }
}

/// install_vep_cache DIR RELEASE: the cache of RELEASE, from its table row.
pub fn install_vep_cache(
    r: &Run,
    dir: &str,
    rel: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    install_vep_status(r, dir, rel, out, err) == ClinicalStatus::Ready
}

fn install_vep_status(
    r: &Run,
    dir: &str,
    rel: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    let Some(row) = vep_cache_row(r, rel, err) else {
        return ClinicalStatus::InstallFailed;
    };
    let (Some(url), Some(tarball), Some(sums)) = (
        source_field(r, row, "url", err),
        source_field(r, row, "path", err),
        source_field(r, row, "value", err),
    ) else {
        return ClinicalStatus::InstallFailed;
    };
    install_cache_status(r, dir, rel, &url, &tarball, &sums, out, err)
}

fn base(p: &str) -> &str {
    p.rsplit('/').next().unwrap_or(p)
}

/// Take the archive lock before adoption or verification. Keep it until
/// extraction and any cleanup by the installer that publishes the result.
#[allow(clippy::too_many_arguments)]
fn fetch_archive(
    r: &Run,
    dir: &str,
    archive: &str,
    url: &str,
    kind: &str,
    value: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> Result<Option<File>, ()> {
    let path = Path::new(archive);
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty())
        && !keep::mkdir_p(&parent.to_string_lossy(), err)
    {
        return Err(());
    }
    let held = fetch::lock(path, base(archive), err)?;
    let legacy = format!("{dir}/{}", base(archive));
    if held.is_some() && fetch::resolved(Path::new(&legacy)) != fetch::resolved(path) {
        keep::adopt_with(
            &legacy,
            archive,
            true,
            true,
            &|file| {
                r.fetch_using(
                    url,
                    Path::new(file),
                    kind,
                    value,
                    &mut std::io::sink(),
                    fetch::fetch_under_lock,
                )
            },
            out,
            err,
        );
    }
    r.fetch_using(url, path, kind, value, err, fetch::fetch_under_lock)
        .then_some(held)
        .ok_or(())
}

fn clean_archive(
    r: &Run,
    archive: &str,
    held: Option<&File>,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    if r.vars.nonempty("SETUP_KEEP_DOWNLOADS") != Some("false") {
        return ClinicalStatus::Ready;
    }
    let cleaned = if held.is_some() {
        keep::done_with_under_lock(archive, out, err)
    } else {
        keep::download_is_absent(archive)
    };
    if !cleaned {
        let _ = writeln!(
            err,
            "WARN: clinical data is installed, but cleanup of {archive} is pending. Once installs using this downloads folder finish, remove {archive} and its .part and .checksum files if present."
        );
        return ClinicalStatus::CleanupPending;
    }
    ClinicalStatus::Ready
}

/// install_vep_cache with its download given: URL to TARBALL, checked
/// against the checksum list SUMS, unpacked into a staging folder and moved
/// to DIR/homo_sapiens/RELEASE_GRCh38 only when it holds that cache.
#[allow(clippy::too_many_arguments)]
pub fn install_cache_from(
    r: &Run,
    dir: &str,
    rel: &str,
    url: &str,
    tarball: &str,
    sums: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    install_cache_status(r, dir, rel, url, tarball, sums, out, err) == ClinicalStatus::Ready
}

#[allow(clippy::too_many_arguments)]
fn install_cache_status(
    r: &Run,
    dir: &str,
    rel: &str,
    url: &str,
    tarball: &str,
    sums: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    let fin = format!("{dir}/homo_sapiens/{rel}_GRCh38");
    if is_file(&format!("{fin}/info.txt")) {
        let _ = writeln!(out, "[OK] VEP {rel} cache already present.");
        return ClinicalStatus::Ready;
    }
    if exists(&fin) {
        let _ = writeln!(
            err,
            "ERROR: {fin} exists but has no info.txt (an interrupted extraction?)."
        );
        let _ = writeln!(err, "  Remove it and run again.");
        return ClinicalStatus::InstallFailed;
    }
    let stage_parent = format!("{dir}/homo_sapiens");
    if !keep::mkdir_p(&stage_parent, err) {
        return ClinicalStatus::InstallFailed;
    }
    // Serialize staging cleanup and atomic publication so a concurrent setup
    // or step 13 cannot delete a live stage or race on the final directory.
    let Some(held) = hold(&Path::new(dir).join(".setup.lock"), out, err) else {
        return ClinicalStatus::InstallFailed;
    };
    if is_file(&format!("{fin}/info.txt")) {
        let _ = writeln!(out, "[OK] VEP {rel} cache already present.");
        return ClinicalStatus::Ready;
    }
    if exists(&fin) {
        let _ = writeln!(
            err,
            "ERROR: {fin} exists but has no info.txt (an interrupted extraction?)."
        );
        let _ = writeln!(err, "  Remove it and run again.");
        return ClinicalStatus::InstallFailed;
    }
    // Verify a kept tarball against its CHECKSUMS line without
    // downloading it again after a stopped extraction.
    let Ok(archive_lock) = fetch_archive(r, dir, tarball, url, "sum", sums, out, err) else {
        return ClinicalStatus::InstallFailed;
    };
    let _ = writeln!(out, "  Extracting {}...", base(tarball));
    clear_staging(dir, err);
    clear_staging(&stage_parent, err);
    let Some(tmp) = staging(&stage_parent, err) else {
        return ClinicalStatus::InstallFailed;
    };
    let unpacked = format!("{tmp}/homo_sapiens/{rel}_GRCh38");
    if !untar(tarball, &tmp, &held, archive_lock.as_ref(), out, err)
        || !is_file(&format!("{unpacked}/info.txt"))
    {
        keep::rm_rf(&[&tmp], err);
        let _ = writeln!(
            err,
            "ERROR: could not unpack {tarball} into a {rel}_GRCh38 cache."
        );
        return ClinicalStatus::InstallFailed;
    }
    if !keep::rename_atomic(&unpacked, &fin, err) {
        keep::rm_rf(&[&tmp], err);
        return ClinicalStatus::InstallFailed;
    }
    keep::rm_rf(&[&tmp], err);
    clean_archive(r, tarball, archive_lock.as_ref(), out, err)
}

/// install_pcgr_bundle DIR: the PCGR/CPSR bundle PCGR_DATA_BUNDLE, checked
/// against its sha256 before it is unpacked into a staging folder, which
/// becomes DIR/BUNDLE (upstream ships data/ at the root; CPSR reads
/// BUNDLE/data/).
pub fn install_pcgr_bundle(r: &Run, dir: &str, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    install_pcgr_status(r, dir, out, err) == ClinicalStatus::Ready
}

fn install_pcgr_status(
    r: &Run,
    dir: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    let bundle = r.version("PCGR_DATA_BUNDLE");
    let dest = format!("{dir}/{bundle}");
    if pcgr_bundle_ready(&dest) {
        let _ = writeln!(out, "[OK] PCGR/CPSR {bundle} bundle already present.");
        return ClinicalStatus::Ready;
    }
    if exists(&dest) {
        let _ = writeln!(
            err,
            "ERROR: {dest} exists without data/grch38; remove it and retry."
        );
        return ClinicalStatus::InstallFailed;
    }
    let _ = writeln!(
        out,
        "PCGR/CPSR reference data includes third-party databases with their own terms:"
    );
    let _ = writeln!(
        out,
        "  https://sigven.github.io/pcgr/articles/annotation_resources.html"
    );
    let _ = writeln!(
        out,
        "  Review those terms before use; --no-clinical-data skips this download."
    );
    let (Some(url), Some(tarball)) = (
        source_field(r, "pcgr_bundle", "url", err),
        source_field(r, "pcgr_bundle", "path", err),
    ) else {
        return ClinicalStatus::InstallFailed;
    };
    install_bundle_status(r, dir, &bundle, &url, &tarball, &pcgr_sha256(r), out, err)
}

/// install_pcgr_bundle with its download given (URL to TARBALL, SHA256).
#[allow(clippy::too_many_arguments)]
pub fn install_bundle_from(
    r: &Run,
    dir: &str,
    bundle: &str,
    url: &str,
    tarball: &str,
    sha256: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    install_bundle_status(r, dir, bundle, url, tarball, sha256, out, err) == ClinicalStatus::Ready
}

#[allow(clippy::too_many_arguments)]
fn install_bundle_status(
    r: &Run,
    dir: &str,
    bundle: &str,
    url: &str,
    tarball: &str,
    sha256: &str,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    let dest = format!("{dir}/{bundle}");
    if pcgr_bundle_ready(&dest) {
        let _ = writeln!(out, "[OK] PCGR/CPSR {bundle} bundle already present.");
        return ClinicalStatus::Ready;
    }
    if exists(&dest) {
        let _ = writeln!(
            err,
            "ERROR: {dest} exists without data/grch38; remove it and retry."
        );
        return ClinicalStatus::InstallFailed;
    }
    if !keep::mkdir_p(dir, err) {
        return ClinicalStatus::InstallFailed;
    }
    let Some(held) = hold(&Path::new(dir).join(".setup.lock"), out, err) else {
        return ClinicalStatus::InstallFailed;
    };
    if pcgr_bundle_ready(&dest) {
        let _ = writeln!(out, "[OK] PCGR/CPSR {bundle} bundle already present.");
        return ClinicalStatus::Ready;
    }
    if exists(&dest) {
        let _ = writeln!(
            err,
            "ERROR: {dest} exists without data/grch38; remove it and retry."
        );
        return ClinicalStatus::InstallFailed;
    }
    let Ok(archive_lock) = fetch_archive(r, dir, tarball, url, "sha256", sha256, out, err) else {
        return ClinicalStatus::InstallFailed;
    };
    clear_staging(dir, err);
    let Some(tmp) = staging(dir, err) else {
        return ClinicalStatus::InstallFailed;
    };
    if !untar(tarball, &tmp, &held, archive_lock.as_ref(), out, err) || !pcgr_bundle_ready(&tmp) {
        keep::rm_rf(&[&tmp], err);
        let _ = writeln!(
            err,
            "ERROR: could not unpack {tarball} into PCGR data/grch38."
        );
        return ClinicalStatus::InstallFailed;
    }
    if !keep::rename_atomic(&tmp, &dest, err) {
        keep::rm_rf(&[&tmp], err);
        return ClinicalStatus::InstallFailed;
    }
    let _ = writeln!(out, "[OK] PCGR/CPSR {bundle} bundle installed.");
    clean_archive(r, tarball, archive_lock.as_ref(), out, err)
}

/// install_vep_cache_opt_in: `setup.sh --vep-cache`, the cache of
/// VEP_CACHE_RELEASE after its disk check (56 GB peak).
pub fn vep_cache_opt_in(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let rel = r.version("VEP_CACHE_RELEASE");
    let dir = format!("{}/vep_cache", r.genome);
    let fin = format!("{dir}/homo_sapiens/{rel}_GRCh38");
    if is_file(&format!("{fin}/info.txt")) {
        let _ = writeln!(out, "[OK] VEP {rel} cache already present: {fin}");
        return 0;
    }
    let archive = source_field(r, "vep_cache", "path", err).unwrap_or_default();
    if !disk_ok(r, &dir, 56, &format!("VEP {rel} cache"), &archive, out) {
        return 1;
    }
    let _ = writeln!(
        out,
        "Installing the VEP {rel} cache: ~26 GB download, ~30 GB unpacked, both on disk until it ends."
    );
    if !install_vep_cache(r, &dir, &rel, out, err) {
        if !is_file(&format!("{fin}/info.txt")) {
            let _ = writeln!(
                out,
                "[WARN] Could not install the VEP {rel} cache. Run this command again: the download resumes."
            );
        }
        return 1;
    }
    let _ = writeln!(out, "[OK] VEP {rel} cache: {fin}");
    0
}

/// `setup.sh --clinical-data` exits 1 for an installation or cleanup failure.
pub fn clinical_data(
    r: &Run,
    missing: &mut Missing,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    u8::from(clinical_status(r, missing, out, err) != ClinicalStatus::Ready)
}

/// Install each clinical item independently and record absent data with
/// its retry command. Keep the result of preflight, installation and cleanup
/// even if another process publishes the missing item during this run.
pub(super) fn clinical_status(
    r: &Run,
    missing: &mut Missing,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> ClinicalStatus {
    let g = &r.genome;
    let dir = format!("{g}/vep_cache");
    let vep = r.version("VEP_CACHE_RELEASE");
    let pcgr_vep = r.version("PCGR_VEP_CACHE_RELEASE");
    let bundle = r.version("PCGR_DATA_BUNDLE");
    let setup_cmd = shell_quote(&r.script);
    let mut status = ClinicalStatus::Ready;
    let _ = writeln!(
        out,
        "Clinical data: about 57 GB to download, 65 GB unpacked; allow 1 to 3 hours."
    );
    for rel in [vep.as_str(), "bundle", pcgr_vep.as_str()] {
        if r.vars.get("SETUP_EVERYTHING_SCOPE") == Some("row") && rel == vep {
            continue;
        }
        if rel == "bundle" {
            let dest = format!("{g}/pcgr_data/{bundle}");
            if pcgr_bundle_ready(&dest) {
                let _ = writeln!(out, "[OK] PCGR/CPSR bundle already present.");
                continue;
            }
            let archive = source_field(r, "pcgr_bundle", "path", err).unwrap_or_default();
            let pdir = format!("{g}/pcgr_data");
            let result = if exists(&dest)
                || disk_ok(r, &pdir, 15, "PCGR/CPSR bundle", &archive, out)
            {
                let result = install_pcgr_status(r, &pdir, out, err);
                if result == ClinicalStatus::InstallFailed && !pcgr_bundle_ready(&dest) {
                    let _ = writeln!(
                        out,
                        "[WARN] Could not install PCGR/CPSR. Step 17 needs it; run: ./scripts/setup.sh --clinical-data \"{g}\""
                    );
                }
                result
            } else {
                ClinicalStatus::InstallFailed
            };
            status = status.max(result);
            if !pcgr_bundle_ready(&dest) {
                missing.note(
                    &format!("PCGR/CPSR bundle {bundle} (step 17)"),
                    &format!("{setup_cmd} --clinical-data \"{g}\""),
                );
            }
            continue;
        }
        let info = format!("{dir}/homo_sapiens/{rel}_GRCh38/info.txt");
        if is_file(&info) {
            let _ = writeln!(out, "[OK] VEP {rel} cache already present.");
            continue;
        }
        let peak = if rel == pcgr_vep { 52 } else { 56 };
        let row = vep_cache_row(r, rel, err).unwrap_or("");
        let archive = source_field(r, row, "path", err).unwrap_or_default();
        let result = if disk_ok(r, &dir, peak, &format!("VEP {rel} cache"), &archive, out) {
            let result = install_vep_status(r, &dir, rel, out, err);
            if result == ClinicalStatus::InstallFailed && !is_file(&info) {
                let _ = writeln!(
                    out,
                    "[WARN] Could not install VEP {rel}. Run: ./scripts/setup.sh --clinical-data \"{g}\" (interrupted downloads resume)."
                );
                if rel == vep {
                    let _ = writeln!(
                        out,
                        "  To retry only this cache: ./scripts/setup.sh --vep-cache \"{g}\""
                    );
                }
            }
            result
        } else {
            ClinicalStatus::InstallFailed
        };
        status = status.max(result);
        if !is_file(&info) {
            if rel == vep {
                missing.note(
                    &format!("VEP {rel} cache (steps 13, 30, 23 and 31)"),
                    &format!("{setup_cmd} --vep-cache \"{g}\""),
                );
            } else {
                missing.note(
                    &format!("VEP {rel} cache (step 17, CPSR)"),
                    &format!("{setup_cmd} --clinical-data \"{g}\""),
                );
            }
        }
    }
    status
}

const PART_USAGE: &str = "usage: og setup install --part vep-cache DIR RELEASE
       og setup install --part disk-ok DIR PEAK_GB LABEL [ARCHIVE]
       og setup install --part pcgr-bundle DIR";

/// `og setup install --part NAME ARGS`: common.sh's install_vep_cache
/// (`vep-cache`), clinical_disk_ok (`disk-ok`) and install_pcgr_bundle
/// (`pcgr-bundle`), run by og for the bash that calls them (step 13, and a
/// full setup's clinical part). GENOME_DIR, OG_DOWNLOADS and
/// SETUP_KEEP_DOWNLOADS come from the environment, as common.sh's do.
/// `None` when ARGS is not a `--part` call.
pub fn part_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    if args.first().map(String::as_str) != Some("--part") {
        return None;
    }
    let a: Vec<&str> = args[1..].iter().map(String::as_str).collect();
    let shape_ok = matches!(
        a.as_slice(),
        ["vep-cache", _, _] | ["disk-ok", _, _, _] | ["disk-ok", _, _, _, _] | ["pcgr-bundle", _]
    );
    if !shape_ok {
        let _ = writeln!(err, "{PART_USAGE}");
        return Some(2);
    }
    let root = fetch::root_of(None);
    let vars = Vars::from_process();
    let genome = vars.nonempty("GENOME_DIR").unwrap_or("").to_owned();
    let keep = vars.get("SETUP_KEEP_DOWNLOADS") != Some("false");
    let r = match Run::new(&root, vars, "./scripts/setup.sh", &genome, keep, err) {
        Ok(r) => r,
        Err(code) => return Some(code),
    };
    let ok = match a.as_slice() {
        ["vep-cache", dir, rel] => install_vep_cache(&r, dir, rel, out, err),
        ["disk-ok", dir, peak, label, rest @ ..] => {
            let Some(peak) = peak
                .bytes()
                .all(|b| b.is_ascii_digit())
                .then(|| peak.parse::<u64>().ok())
                .flatten()
            else {
                let _ = writeln!(err, "ERROR: PEAK_GB must be a whole number, got '{peak}'");
                return Some(2);
            };
            disk_ok(
                &r,
                dir,
                peak,
                label,
                rest.first().copied().unwrap_or(""),
                out,
            )
        }
        ["pcgr-bundle", dir] => install_pcgr_bundle(&r, dir, out, err),
        _ => unreachable!("the shape was checked above"),
    };
    Some(u8::from(!ok))
}
