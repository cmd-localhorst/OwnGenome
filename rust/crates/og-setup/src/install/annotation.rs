//! The three annotation installers og runs: `--annotsv-data`,
//! `--exomiser-data` and `--annotation-scores`. Each does what its bash
//! function in scripts/setup.sh does (install_annotsv_data,
//! install_exomiser_data, install_annotation_scores), with the same
//! downloads (through [`Run::fetch`]), the same files, the same messages
//! and the same exit status; tests/setup/ab.sh compares the trees they
//! leave with bash's.
//!
//! What moved into og's process, and what stays a container:
//!
//! - gnomAD-SV's sites are reduced to the records AnnotSV keeps by
//!   [`gnomad_sv_filter`] (setup.sh's awk program, with the same rows), and
//!   AnnotSV merges them in its own container, as before;
//! - the MANE Select list is read by [`mane_select`] (setup.sh's awk);
//! - Exomiser's zips are unpacked by og's unzip in process (they were
//!   unpacked by the same code inside OG_IMAGE), so its folders are owner
//!   only, as everything og writes (umask 077);
//! - REVEL's table is written by og setup revel in process; bgzip and tabix
//!   stay in GATK_IMAGE, so the files a user keeps are written as before.
//!
//! The AnnotSV bundle is unpacked by the host's `tar`, as setup.sh does.
//!
//! The kept downloads, `mv`, `rm -rf` and `mkdir -p` go through
//! [`super::keep`], as in every other installer og runs.

use super::keep::{self, Check};
use super::{Ported, Run, nonempty, sha256, shell_quote, small};
use crate::components::{ANNOTATION_SCORE_TERMS, ANNOTSV_TERMS, EXOMISER_TERMS};
use crate::disk::{self, Probe};
use crate::engine::{Place, RunIn, cpath};
use crate::fetch::{self, Fetch, Kind, Knobs, OnWrong, Sources};
use crate::images::{self, Engine};
use crate::lock;
use std::fs;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// The flags this module runs. Each makes what it installs (an unpacked
/// bundle with its benign and MANE files, unpacked zips, converted and
/// indexed scores); tests/annotation.rs ties the installed paths to what
/// the installers write.
pub const PORTED: &[Ported] = &[
    Ported::made("annotsv-data", "tests/annotation.rs"),
    Ported::made("exomiser-data", "tests/annotation.rs"),
    Ported::made("annotation-scores", "tests/annotation.rs"),
];

/// AnnotSV's bundle and the two files setup adds to it. setup.sh holds the
/// same URLs while it has its bash installer (tests/annotation.rs compares
/// them), spelled out there for scripts/ci/check-links.sh.
pub const ANNOTSV_URL_BASE: &str = "https://www.lbgi.fr/~geoffroy/Annotations";
pub const GNOMAD_SV_URL_BASE: &str =
    "https://storage.googleapis.com/gcp-public-data--gnomad/release";
pub const MANE_URL_BASE: &str = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human";

/// Runs KEY when it is one of [`PORTED`]; its exit status.
pub fn run(key: &str, r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    Some(match key {
        "annotsv-data" => annotsv_data(r, out, err),
        "exomiser-data" => exomiser_opt_in(r, out, err),
        "annotation-scores" => annotation_scores_opt_in(r, out, err),
        _ => return None,
    })
}

fn show(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

fn p(s: &str) -> PathBuf {
    PathBuf::from(s)
}

fn flush(out: &mut dyn Write, err: &mut dyn Write) {
    let _ = out.flush();
    let _ = err.flush();
}

/// `$(cat FILE 2>/dev/null)`: the file without its trailing newlines, ""
/// when it cannot be read.
fn cat(p: &Path) -> String {
    let t = fs::read(p).unwrap_or_default();
    let mut t = String::from_utf8_lossy(&t).into_owned();
    while t.ends_with('\n') {
        t.pop();
    }
    t
}

fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// The lock of an installer, or `None` after `ERROR: ...` on ERR.
fn hold(lock_path: &Path, out: &mut dyn Write, err: &mut dyn Write) -> Option<lock::Lock> {
    match lock::acquire(lock_path, out) {
        Ok(l) => Some(l),
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            None
        }
    }
}

/// `source_of ID [--part P] FIELD` (path, url or value).
fn source_field(
    r: &Run,
    id: &str,
    part: Option<&str>,
    field: &str,
    err: &mut dyn Write,
) -> Option<String> {
    let res = (|| -> Result<String, String> {
        let ctx = r.ctx()?;
        let s = Sources::read(&ctx.root)?;
        let row = s.get(id)?;
        match field {
            "path" => Ok(show(&ctx.path(row, part)?)),
            "url" => ctx.url(row, part),
            "value" => ctx.value(&s, row, part),
            f => Err(format!("ERROR: unknown field {f}")),
        }
    })();
    match res {
        Ok(v) => Some(v),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// `og setup fetch --source ID > /dev/null`: the row's file, downloaded and
/// checked as the table says; errors on ERR.
fn fetch_source(r: &Run, id: &str, err: &mut dyn Write) -> bool {
    let res = (|| -> Result<(PathBuf, String, Kind, String), String> {
        let ctx = r.ctx()?;
        let s = Sources::read(&ctx.root)?;
        let row = s.get(id)?;
        Ok((
            ctx.path(row, None)?,
            ctx.url(row, None)?,
            Kind::parse(&row.check)?,
            ctx.value(&s, row, None)?,
        ))
    })();
    let (dest, url, kind, value) = match res {
        Ok(x) => x,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return false;
        }
    };
    if url.is_empty() || url == "-" {
        let _ = writeln!(
            err,
            "ERROR: {id} has no URL of its own: its installer builds it"
        );
        return false;
    }
    let knobs = match Knobs::from(&r.vars.lookup()) {
        Ok(k) => k,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return false;
        }
    };
    let f = Fetch {
        url: &url,
        dest: &dest,
        kind,
        want: &value,
        on_wrong: OnWrong::Refuse,
        source: Some(id),
        prune: Some(id),
    };
    fetch::fetch(&f, &knobs, err).is_ok()
}

fn engine(r: &Run) -> Engine {
    Engine::from_vars(&r.vars)
}

/// `run_in [--rw DIR]... ARGS` with the engine's output on the terminal;
/// the engine's exit status (1 when it could not start, 2 for a folder
/// outside the install folder, as run_in exits).
fn run_in(r: &Run, rw: &[&Path], rest: &[String], err: &mut dyn Write) -> i32 {
    let ri = RunIn {
        rw: rw.iter().map(|d| show(d)).collect(),
        ..RunIn::default()
    };
    let _ = err.flush();
    match ri.run(&engine(r).cmd, &Place::from_vars(&r.vars), rest) {
        Ok(c) => c,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            2
        }
    }
}

/// cpath of a host path, or its message on ERR.
fn c(r: &Run, host: &Path, err: &mut dyn Write) -> Option<String> {
    match cpath(&r.genome, r.vars.nonempty("OG_DOWNLOADS"), &show(host)) {
        Ok(v) => Some(v),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// A staging directory with a kernel-held ownership lock.
pub(super) struct Stage {
    pub(super) dir: PathBuf,
    _owner: fs::File,
}

impl Stage {
    pub(super) fn new(dir: &Path, name: &str, err: &mut dyn Write) -> Option<Stage> {
        const ABC: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
        let mut seed = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos() as u64)
            ^ (u64::from(std::process::id()) << 32);
        for _ in 0..100 {
            let mut s = String::new();
            for _ in 0..6 {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                s.push(ABC[(seed >> 33) as usize % ABC.len()] as char);
            }
            let d = dir.join(format!(".{name}.og-{s}"));
            match lock::create_cleanup_dir(&d) {
                Ok(owner) => {
                    return Some(Stage {
                        dir: d,
                        _owner: owner,
                    });
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "mktemp: failed to create directory via template '{}/.{name}.og-XXXXXX': {e}",
                        show(dir)
                    );
                    return None;
                }
            }
        }
        None
    }
}

impl Drop for Stage {
    fn drop(&mut self) {
        keep::rm_rf(&[&show(&self.dir)], &mut io::stderr());
        lock::unregister_cleanup(&self.dir);
    }
}

fn is_stage_dir_name(name: &str) -> bool {
    let suffix = name
        .strip_prefix(".revel.og-")
        .or_else(|| name.strip_prefix(".alphamissense.og-"));
    suffix.is_some_and(|s| s.len() == 6 && s.bytes().all(|b| b.is_ascii_alphanumeric()))
}

/// Reclaims only og stages whose owner lock can be acquired. The caller holds
/// the scores guard, which also covers the gap between mkdir and locking a new
/// stage. Older og and Bash used unmarked names with no ownership proof.
fn reclaim_abandoned_stages(dir: &Path) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        if !entry.file_type().is_ok_and(|t| t.is_dir()) {
            continue;
        }
        let name = entry.file_name();
        let path = entry.path();
        if name.to_str().is_some_and(is_stage_dir_name)
            && let Ok(_owner) = lock::try_lock_directory(&path)
        {
            let _ = fs::remove_dir_all(&path);
        }
    }
}

// --- --annotsv-data -------------------------------------------------------------

/// AnnotSV's folder: GENOME/annotsv_annotations.
fn annotsv_dir(r: &Run) -> PathBuf {
    p(&format!("{}/annotsv_annotations", r.genome))
}

/// A sha256 pin that the environment may override (setup.sh's
/// GNOMAD_SV_SHA_OVERRIDE and MANE_SHA_OVERRIDE): the environment's value
/// when it is set and not empty, else versions.env's.
fn pin_with_override(r: &Run, name: &str) -> String {
    match r.vars.nonempty(name) {
        Some(v) => v.to_owned(),
        None => r.version(name),
    }
}

/// install_annotsv_data: the bundle, then gnomAD-SV and the MANE list.
pub fn annotsv_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if annotsv_bundle(r, out, err) != 0 {
        return 1;
    }
    let mut rc = 0;
    if annotsv_gnomad_sv(r, out, err) != 0 {
        rc = 1;
    }
    if annotsv_mane(r, out, err) != 0 {
        rc = 1;
    }
    rc
}

/// install_annotsv_bundle: AnnotSV's annotation bundle, unpacked into a
/// .part folder by the host's tar and moved into place only when it holds
/// Annotations_Human/Genes/GRCh38.
pub fn annotsv_bundle(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let v = r.version("ANNOTSV_ANNOTATIONS_VERSION");
    let name = format!("Annotations_Human_{v}.tar.gz");
    let url = format!("{ANNOTSV_URL_BASE}/{name}");
    let tarball = p(&format!(
        "{}/{name}",
        r.vars.nonempty("OG_DOWNLOADS").unwrap_or("")
    ));
    if dir.join("Annotations_Human/Genes/GRCh38").is_dir() {
        let _ = writeln!(out, "[OK] AnnotSV annotation data already present.");
        return 0;
    }
    let _ = writeln!(out, "  {ANNOTSV_TERMS} See docs/05-annotsv.md.");
    let _ = writeln!(out, "Downloading AnnotSV {v} annotation data (~5.3 GB)...");
    let _ = writeln!(
        out,
        "  The AnnotSV server is slow (about 0.8 MB/s measured from a GitHub runner), so this can take"
    );
    let _ = writeln!(
        out,
        "  1-2 hours. An interrupted download resumes when setup.sh runs again."
    );
    keep::adopt(
        r,
        &show(&p(&format!("{}/{name}", r.genome))),
        &show(&tarball),
        Some(&Check {
            url: &url,
            sum: None,
        }),
        out,
        err,
    );
    flush(out, err);
    if !r.fetch(&url, &tarball, "", "", err) {
        let _ = writeln!(
            out,
            "[WARN] AnnotSV annotation download failed. Step 5 (AnnotSV) will be skipped until it is in place."
        );
        let _ = writeln!(out, "  Re-run setup.sh, or download it by hand:");
        let _ = writeln!(out, "    curl -fL -C - -o {} {url}", show(&tarball));
        let _ = writeln!(
            out,
            "    mkdir -p {} && tar -xzf {} -C {}",
            show(&dir),
            show(&tarball),
            show(&dir)
        );
        return 1;
    }
    let _ = writeln!(out, "  Extracting...");
    let part = p(&format!("{}.part", show(&dir)));
    keep::rm_rf(&[&show(&part)], err);
    if !keep::mkdir_p(&show(&part), err) {
        return 1;
    }
    flush(out, err);
    let untarred = crate::child::status(
        Command::new("tar")
            .arg("-xzf")
            .arg(&tarball)
            .arg("-C")
            .arg(&part)
            .stdin(Stdio::null()),
    )
    .is_ok_and(|s| s.success());
    if !untarred {
        keep::rm_rf(&[&show(&part)], err);
        let _ = writeln!(
            out,
            "[WARN] Could not extract {}. Step 5 (AnnotSV) will be skipped until it is in place.",
            show(&tarball)
        );
        return 1;
    }
    if !part.join("Annotations_Human/Genes/GRCh38").is_dir() {
        keep::rm_rf(&[&show(&part)], err);
        // Not kept: it holds no AnnotSV bundle, so the next run downloads it again.
        keep::rm_rf(&[&show(&tarball)], err);
        let _ = writeln!(
            out,
            "[WARN] {} holds no Annotations_Human/Genes/GRCh38; removed it. Step 5 (AnnotSV) will be skipped until it is in place.",
            show(&tarball)
        );
        return 1;
    }
    // Not kept: the older bundle, replaced.
    keep::rm_rf(&[&show(&dir)], err);
    if !keep::mv(&show(&part), &show(&dir), err) {
        return 1;
    }
    keep::done_with(r, &[&show(&tarball)], out, err);
    let size = du_sh(&dir);
    let _ = writeln!(
        out,
        "[OK] AnnotSV annotation data: {}/ ({size})",
        show(&dir)
    );
    0
}

/// `du -sh DIR | cut -f1`.
fn du_sh(dir: &Path) -> String {
    crate::child::output(
        Command::new("du")
            .arg("-sh")
            .arg(dir)
            .stdin(Stdio::null())
            .stderr(Stdio::null()),
    )
    .ok()
    .map(|o| {
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .next()
            .unwrap_or("")
            .split('\t')
            .next()
            .unwrap_or("")
            .to_owned()
    })
    .unwrap_or_default()
}

/// The records of gnomAD-SV's sites that AnnotSV keeps for its benign set:
/// FILTER PASS, SVTYPE DEL, DUP, INS or INV, END, AN, AF and N_HOMALT all
/// given, AN >= `an`, AF >= `af` and N_HOMALT >= `homalt`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Benign {
    pub an: f64,
    pub af: f64,
    pub homalt: f64,
}

/// setup.sh's thresholds (AnnotSV then applies its -benignAF, 1%).
pub const BENIGN: Benign = Benign {
    an: 1000.0,
    af: 0.001,
    homalt: 5.0,
};

/// A field as awk reads it as a number (`$x + 0`): the longest leading
/// decimal number after blanks (sign, digits, a point, an exponent), 0
/// when there is none. Like gawk, no hexadecimal and no bare inf or nan.
pub fn awk_number(s: &[u8]) -> f64 {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
        i += 1;
    }
    let start = i;
    if i < s.len() && matches!(s[i], b'+' | b'-') {
        i += 1;
    }
    let int_start = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - int_start;
    if i < s.len() && s[i] == b'.' {
        let f = i + 1;
        let mut j = f;
        while j < s.len() && s[j].is_ascii_digit() {
            j += 1;
        }
        digits += j - f;
        if digits > 0 {
            i = j;
        }
    }
    if digits == 0 {
        return 0.0;
    }
    if i < s.len() && matches!(s[i], b'e' | b'E') {
        let mut j = i + 1;
        if j < s.len() && matches!(s[j], b'+' | b'-') {
            j += 1;
        }
        let e = j;
        while j < s.len() && s[j].is_ascii_digit() {
            j += 1;
        }
        if j > e {
            i = j;
        }
    }
    std::str::from_utf8(&s[start..i])
        .ok()
        .and_then(|t| t.parse().ok())
        .unwrap_or(0.0)
}

/// One line of the sites file, split on tabs as awk -F'\t' splits it.
fn fields(line: &[u8]) -> Vec<&[u8]> {
    line.split(|&b| b == b'\t').collect()
}

/// setup.sh's gnomAD-SV adapter: the records of IN AnnotSV keeps
/// (`th`), written to OUT as the VCF AnnotSV 3.5 reads for a gnomAD-SV v4
/// source, the AN, AF and N_HOMALT of all genomes under the
/// controls_and_biobanks_* keys. VER is the gnomAD-SV release. The number
/// of records written.
pub fn gnomad_sv_filter(
    input: impl BufRead,
    out: &mut dyn Write,
    ver: &str,
    th: &Benign,
) -> io::Result<u64> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    writeln!(
        out,
        "##source=gnomAD-SV v{ver} sites, all genomes: AN, AF and N_HOMALT under the controls_and_biobanks_* keys AnnotSV 3.5 reads"
    )?;
    writeln!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    let mut n = 0;
    for line in input.split(b'\n') {
        let line = line?;
        if line.first() == Some(&b'#') {
            continue;
        }
        let f = fields(&line);
        let get = |i: usize| f.get(i).copied().unwrap_or(b"");
        if get(6) != b"PASS" {
            continue;
        }
        let empty: &[u8] = b"";
        let (mut end, mut t, mut an, mut af, mut hom) = (empty, empty, empty, empty, empty);
        let info = get(7);
        if !info.is_empty() {
            for kv in info.split(|&b| b == b';') {
                let Some(eq) = kv.iter().position(|&b| b == b'=') else {
                    continue;
                };
                let (k, v) = (&kv[..eq], &kv[eq + 1..]);
                match k {
                    b"END" => end = v,
                    b"SVTYPE" => t = v,
                    b"AN" => an = v,
                    b"AF" => af = v,
                    b"N_HOMALT" => hom = v,
                    _ => {}
                }
            }
        }
        if !matches!(t, b"DEL" | b"DUP" | b"INS" | b"INV") {
            continue;
        }
        if end.is_empty() || an.is_empty() || af.is_empty() || hom.is_empty() {
            continue;
        }
        if awk_number(an) < th.an || awk_number(af) < th.af || awk_number(hom) < th.homalt {
            continue;
        }
        let mut row = Vec::with_capacity(line.len() / 4);
        for (i, part) in [get(0), get(1), get(2)].iter().enumerate() {
            if i > 0 {
                row.push(b'\t');
            }
            row.extend_from_slice(part);
        }
        row.extend_from_slice(b"\tN\t<");
        row.extend_from_slice(t);
        row.extend_from_slice(b">\t.\tPASS\tEND=");
        row.extend_from_slice(end);
        row.extend_from_slice(b";SVTYPE=");
        row.extend_from_slice(t);
        row.extend_from_slice(b";controls_and_biobanks_AN=");
        row.extend_from_slice(an);
        row.extend_from_slice(b";controls_and_biobanks_AF=");
        row.extend_from_slice(af);
        row.extend_from_slice(b";controls_and_biobanks_N_HOMALT=");
        row.extend_from_slice(hom);
        row.push(b'\n');
        out.write_all(&row)?;
        n += 1;
    }
    Ok(n)
}

/// setup.sh's MANE reader: the RefSeq_nuc of every row of IN whose
/// MANE_status is "MANE Select" and whose RefSeq_nuc starts with NM_, one
/// per line, columns found by name in the first line. The number written.
pub fn mane_select(input: impl BufRead, out: &mut dyn Write) -> io::Result<u64> {
    let mut col: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    let mut n = 0;
    let mut first = true;
    for line in input.split(b'\n') {
        let line = line?;
        if first {
            first = false;
            if !line.is_empty() {
                for (i, name) in fields(&line).iter().enumerate() {
                    col.insert(name.to_vec(), i + 1);
                }
            }
            continue;
        }
        let f = fields(&line);
        // awk's $col["X"] of a column that is not there is $0.
        let at = |name: &[u8]| -> &[u8] {
            match col.get(name) {
                None => &line,
                Some(&i) => f.get(i - 1).copied().unwrap_or(b""),
            }
        };
        let nuc = at(b"RefSeq_nuc");
        if at(b"MANE_status") == b"MANE Select" && nuc.starts_with(b"NM_") {
            out.write_all(nuc)?;
            out.write_all(b"\n")?;
            n += 1;
        }
    }
    Ok(n)
}

/// `gzip -dc SRC | PROGRAM > DEST.part`: Err when SRC cannot be read whole
/// or DEST written.
fn through_gzip(
    src: &Path,
    dest: &Path,
    gz_out: bool,
    program: &dyn Fn(&mut dyn BufRead, &mut dyn Write) -> io::Result<u64>,
) -> io::Result<u64> {
    let f = fs::File::open(src)?;
    let mut input = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f));
    let o = fs::File::create(dest)?;
    if gz_out {
        let mut gz = flate2::write::GzEncoder::new(
            io::BufWriter::with_capacity(1 << 20, o),
            flate2::Compression::default(),
        );
        let n = program(&mut input, &mut gz)?;
        let mut w = gz.finish()?;
        w.flush()?;
        Ok(n)
    } else {
        let mut w = io::BufWriter::with_capacity(1 << 20, o);
        let n = program(&mut input, &mut w)?;
        w.flush()?;
        Ok(n)
    }
}

/// install_annotsv_gnomad_sv: gnomAD-SV's sites, reduced to the records
/// AnnotSV keeps for its benign set ([`gnomad_sv_filter`]), merged into its
/// benign files by one AnnotSV run ([`annotsv_merge_benign`]); only then
/// does gnomad-sv.installed record what was added.
pub fn annotsv_gnomad_sv(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let benign = dir.join("Annotations_Human/SVincludedInFt/BenignSV/GRCh38");
    let stamp = benign.join("gnomad-sv.installed");
    let ver = r.version("GNOMAD_SV_VERSION");
    let sha = pin_with_override(r, "GNOMAD_SV_SHA256");
    let want = format!("gnomAD-SV {ver} sha256 {sha}");
    let url = format!("{GNOMAD_SV_URL_BASE}/{ver}/genome_sv/gnomad.v{ver}.sv.sites.vcf.gz");
    let dl = r.vars.nonempty("OG_DOWNLOADS").unwrap_or("").to_owned();
    let src = p(&format!("{dl}/gnomad.v{ver}.sv.sites.vcf.gz"));
    let adapter = benign.join(format!("gnomad.v4.0.sv.chrAll.from-v{ver}-sites.vcf.gz"));
    if cat(&stamp) == want {
        let _ = writeln!(
            out,
            "[OK] gnomAD-SV {ver} frequencies for AnnotSV already present."
        );
        return 0;
    }
    if nonempty(&stamp) {
        let _ = writeln!(
            out,
            "  {} records '{}'; adding {want}.",
            show(&stamp),
            cat(&stamp)
        );
        let _ = writeln!(
            out,
            "  The rows of the earlier release stay in AnnotSV's benign files; reinstall the bundle to drop them."
        );
    }
    if !keep::mkdir_p(&show(&benign), err) {
        return 1;
    }
    keep::adopt(
        r,
        &show(&dir.join(file_name(&src))),
        &show(&src),
        Some(&Check {
            url: &url,
            sum: Some(("sha256", &sha)),
        }),
        out,
        err,
    );
    if !nonempty(&src) {
        let _ = writeln!(out, "Downloading gnomAD-SV {ver} sites (~1.7 GB)...");
    }
    flush(out, err);
    if !r.fetch(&url, &src, "sha256", &sha, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not download gnomAD-SV {ver}. Step 5 stops until it is in place; run setup.sh again."
        );
        return 1;
    }
    let _ = writeln!(
        out,
        "  Keeping the records AnnotSV uses for its benign set..."
    );
    let part = p(&format!("{}.part", show(&adapter)));
    let filtered = through_gzip(&src, &part, true, &|i, o| {
        gnomad_sv_filter(i, o, &ver, &BENIGN)
    });
    let n = match filtered {
        Ok(n) => n,
        Err(e) => {
            keep::rm_rf(&[&show(&part)], err);
            let _ = writeln!(err, "og setup install: {}: {e}", show(&src));
            let _ = writeln!(
                out,
                "[WARN] Could not read {}; removed nothing. Run setup.sh again.",
                show(&src)
            );
            return 1;
        }
    };
    if n == 0 {
        keep::rm_rf(&[&show(&part)], err);
        // The file matched its pinned sha256, so the conversion failed, not
        // the download: it stays for the next run.
        let _ = writeln!(
            out,
            "[WARN] Converting {} gave no record AnnotSV can use, though it matches its pinned sha256; it is kept. Free some disk if it is full, and run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if !keep::mv(&show(&part), &show(&adapter), err) {
        return 1;
    }
    if !annotsv_merge_benign(r, &adapter, out, err) {
        keep::rm_rf(&[&show(&adapter)], err);
        let _ = writeln!(
            out,
            "[WARN] AnnotSV did not merge gnomAD-SV {ver} into its benign set; kept {}. Run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if let Err(e) = fs::write(&stamp, format!("{want}\n")) {
        let _ = writeln!(err, "og setup install: cannot write {}: {e}", show(&stamp));
        return 1;
    }
    keep::done_with(r, &[&show(&src)], out, err);
    let _ = writeln!(
        out,
        "[OK] gnomAD-SV {ver}: {n} common SVs merged into AnnotSV's benign set ({})",
        show(&benign)
    );
    0
}

/// The one-deletion VCF AnnotSV's merge run annotates.
pub const PROBE_VCF: &str = concat!(
    "##fileformat=VCFv4.2\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n",
    "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprobe\n",
    "chr20\t1000001\tsetup_probe\tN\t<DEL>\t100\tPASS\tEND=1001000;SVTYPE=DEL;SVLEN=-1000\tGT\t0/1\n",
);

/// `tail -n N FILE`.
fn tail(file: &Path, n: usize) -> Vec<u8> {
    let Ok(b) = fs::read(file) else {
        return Vec::new();
    };
    let body = b.strip_suffix(b"\n").unwrap_or(&b);
    let mut seen = 0;
    let mut start = 0;
    for (i, &ch) in body.iter().enumerate().rev() {
        if ch == b'\n' {
            seen += 1;
            if seen == n {
                start = i + 1;
                break;
            }
        }
    }
    b[start..].to_vec()
}

/// annotsv_merge_benign ADAPTER: AnnotSV merges a gnomad.v4.0.sv.chr*.vcf.gz
/// it finds in BenignSV/GRCh38 into its shared benign files at the start of
/// a run, then deletes it. One AnnotSV run on a one-deletion VCF does that
/// merge at setup, so sample runs find nothing to merge. True when AnnotSV
/// exits 0, ADAPTER is gone and the benign loss file is there.
pub fn annotsv_merge_benign(
    r: &Run,
    adapter: &Path,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let dir = annotsv_dir(r);
    let probe = dir.join(".setup-merge");
    let log = p(&format!("{}.log", show(&probe)));
    let loss = dir
        .join("Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed");
    let image = r.version("ANNOTSV_IMAGE");
    keep::rm_rf(&[&show(&probe)], err);
    if !keep::mkdir_p(&show(&probe.join("out")), err) {
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    if fs::write(probe.join("probe.vcf"), PROBE_VCF).is_err() {
        let _ = writeln!(err, "og setup install: cannot write {}", show(&probe));
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    let e = engine(r);
    flush(out, err);
    // The image first, with pull_image's retries: left to `docker run`, one
    // broken pull failed the merge in two seconds with exit 125.
    if !e.has(&image) && !images::pull_image(&e, &image, &r.vars, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not pull {image} for AnnotSV's merge run; Docker's message is above."
        );
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    let _ = writeln!(
        out,
        "  AnnotSV merges the records into its benign set (one run, a few minutes)..."
    );
    let (Some(vcf), Some(tsv), Some(od), Some(ad)) = (
        c(r, &probe.join("probe.vcf"), err),
        c(r, &probe.join("out/probe.tsv"), err),
        c(r, &probe.join("out"), err),
        c(r, &dir, err),
    ) else {
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    };
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let name = format!("og-annotsv-merge-{}-{nonce}", std::process::id());
    let rest: Vec<String> = [
        "--name",
        &name,
        "--cpus",
        "2",
        "--memory",
        "8g",
        &image,
        "AnnotSV",
        "-SVinputFile",
        &vcf,
        "-outputFile",
        &tsv,
        "-outputDir",
        &od,
        "-genomeBuild",
        "GRCh38",
        "-annotationsDir",
        &ad,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    // The annotations folder is writable: AnnotSV rewrites its benign files there.
    let ri = RunIn {
        rw: vec![show(&dir)],
        ..RunIn::default()
    };
    let rc = match (
        ri.argv(&Place::from_vars(&r.vars), &rest),
        fs::File::create(&log),
    ) {
        (Ok(argv), Ok(f)) => {
            flush(out, err);
            let f2 = f.try_clone();
            let mut cmd = Command::new(&e.cmd);
            cmd.args(&argv).stdin(Stdio::null()).stdout(f);
            if let Ok(f2) = f2 {
                cmd.stderr(f2);
            }
            match crate::child::container_status(&mut cmd, name) {
                Ok(s) => exit_code(s),
                Err(_) => 127,
            }
        }
        (Err(m), _) => {
            let _ = writeln!(err, "{m}");
            2
        }
        (_, Err(x)) => {
            let _ = writeln!(err, "og setup install: cannot write {}: {x}", show(&log));
            1
        }
    };
    let left = adapter.exists();
    if rc != 0 || left || !nonempty(&loss) {
        let _ = writeln!(
            out,
            "[WARN] AnnotSV's merge run: exit {rc}, {} {}. Its log: {}",
            file_name(adapter),
            if left { "still there" } else { "consumed" },
            show(&log)
        );
        flush(out, err);
        let _ = err.write_all(&tail(&log, 20));
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    keep::rm_rf(&[&show(&probe)], err);
    keep::rm_rf(&[&show(&log)], err);
    true
}

/// The shell's `$?` of a finished command.
fn exit_code(s: std::process::ExitStatus) -> i32 {
    use std::os::unix::process::ExitStatusExt;
    s.code()
        .or_else(|| s.signal().map(|n| 128 + n))
        .unwrap_or(1)
}

/// install_annotsv_mane: the MANE Select RefSeq transcripts of MANE
/// MANE_RELEASE, one per line ([`mane_select`]), which step 05 passes as
/// -txFile; mane_select_refseq.release records the release and checksum.
pub fn annotsv_mane(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let list = dir.join("mane_select_refseq.txt");
    let stamp = dir.join("mane_select_refseq.release");
    let rel = r.version("MANE_RELEASE");
    let sha = pin_with_override(r, "MANE_SUMMARY_SHA256");
    let want = format!("MANE {rel} sha256 {sha}");
    let url = format!("{MANE_URL_BASE}/release_{rel}/MANE.GRCh38.v{rel}.summary.txt.gz");
    let dl = r.vars.nonempty("OG_DOWNLOADS").unwrap_or("").to_owned();
    let src = p(&format!("{dl}/MANE.GRCh38.v{rel}.summary.txt.gz"));
    if nonempty(&list) && cat(&stamp) == want {
        let _ = writeln!(
            out,
            "[OK] MANE {rel} Select transcripts for AnnotSV already present."
        );
        return 0;
    }
    keep::adopt(
        r,
        &show(&dir.join(file_name(&src))),
        &show(&src),
        Some(&Check {
            url: &url,
            sum: Some(("sha256", &sha)),
        }),
        out,
        err,
    );
    flush(out, err);
    if !r.fetch(&url, &src, "sha256", &sha, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not download the MANE {rel} summary. Step 5 stops until it is in place; run setup.sh again."
        );
        return 1;
    }
    let part = p(&format!("{}.part", show(&list)));
    let n = match through_gzip(&src, &part, false, &|i, o| mane_select(i, o)) {
        Ok(n) => n,
        Err(e) => {
            keep::rm_rf(&[&show(&part)], err);
            let _ = writeln!(err, "og setup install: {}: {e}", show(&src));
            let _ = writeln!(
                out,
                "[WARN] Could not read {}. Run setup.sh again.",
                show(&src)
            );
            return 1;
        }
    };
    if n == 0 {
        keep::rm_rf(&[&show(&part)], err);
        let _ = writeln!(
            out,
            "[WARN] Reading {} gave no MANE Select RefSeq transcript, though it matches its pinned sha256; it is kept. Free some disk if it is full, and run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if !keep::mv(&show(&part), &show(&list), err) {
        return 1;
    }
    if let Err(e) = fs::write(&stamp, format!("{want}\n")) {
        let _ = writeln!(err, "og setup install: cannot write {}: {e}", show(&stamp));
        return 1;
    }
    keep::done_with(r, &[&show(&src)], out, err);
    let _ = writeln!(
        out,
        "[OK] MANE {rel}: {n} MANE Select transcripts for AnnotSV ({})",
        show(&list)
    );
    0
}

// --- --exomiser-data ------------------------------------------------------------

/// `--exomiser-data`: the data, then Exomiser's image.
pub fn exomiser_opt_in(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if exomiser_data(r, out, err) != 0 {
        return 1;
    }
    let img = r.version("EXOMISER_IMAGE");
    u8::from(!images::ensure_image(
        &engine(r),
        &img,
        "48",
        &r.vars,
        out,
        err,
    ))
}

/// install_exomiser_data: Exomiser's hg38 and phenotype data of release
/// EXOMISER_DATA_VERSION (step 48) into reference/exomiser-<release>/. Each
/// zip is checked against its sha256, unpacked by og into unpack.part, and
/// kept in the downloads folder; a folder is moved into place only whole.
pub fn exomiser_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let v = r.version("EXOMISER_DATA_VERSION");
    let dest = p(&format!("{}/reference/exomiser-{v}", r.genome));
    let has = |part: &str| dest.join(format!("{v}_{part}")).is_dir();
    if has("hg38") && has("phenotype") {
        let _ = writeln!(
            out,
            "[OK] Exomiser {v} data (step 48) already present: {}",
            show(&dest)
        );
        return 0;
    }
    let _ = writeln!(out, "  {EXOMISER_TERMS} See docs/48-exomiser.md.");
    if !keep::mkdir_p(&show(&dest), err) {
        return 1;
    }
    for (part, pin) in [
        ("hg38", r.version("EXOMISER_HG38_SHA256")),
        ("phenotype", r.version("EXOMISER_PHENOTYPE_SHA256")),
    ] {
        if has(part) {
            continue;
        }
        let Some(url) = source_field(r, "exomiser_data", Some(part), "url", err) else {
            return 1;
        };
        let Some(zip) = source_field(r, "exomiser_data", Some(part), "path", err) else {
            return 1;
        };
        let zip = p(&zip);
        keep::adopt(
            r,
            &show(&dest.join(file_name(&zip))),
            &show(&zip),
            Some(&Check {
                url: &url,
                sum: Some(("sha256", &pin)),
            }),
            out,
            err,
        );
        // A zip kept by an unpack that failed is used again once its sha256
        // still matches.
        if zip.is_file() && sha256(&zip) == pin {
            let _ = writeln!(
                out,
                "Using the checked {} kept from the last run.",
                file_name(&zip)
            );
        } else {
            let _ = writeln!(
                out,
                "Downloading Exomiser's {v}_{part}.zip (resumes when run again)..."
            );
            flush(out, err);
            if !r.fetch(&url, &zip, "sha256", &pin, err) {
                let _ = writeln!(
                    out,
                    "[WARN] Could not download Exomiser's {part} data. Step 48 needs it; run: {} --exomiser-data {}",
                    r.script, r.genome
                );
                return 1;
            }
        }
        let unpack = dest.join("unpack.part");
        keep::rm_rf(&[&show(&unpack)], err);
        flush(out, err);
        let unzipped = crate::unzip::cli(&[show(&zip), show(&unpack)]) == 0;
        let got = unpack.join(format!("{v}_{part}"));
        if !unzipped || !got.is_dir() {
            keep::rm_rf(&[&show(&unpack)], err);
            let _ = writeln!(
                out,
                "[WARN] Could not unpack {}; it is kept: run this command again.",
                show(&zip)
            );
            return 1;
        }
        if !keep::mv(&show(&got), &show(&dest.join(format!("{v}_{part}"))), err) {
            return 1;
        }
        keep::rm_rf(&[&show(&unpack)], err);
        keep::done_with(r, &[&show(&zip)], out, err);
    }
    let _ = writeln!(
        out,
        "[OK] Exomiser {v} hg38 and phenotype data (step 48): {}",
        show(&dest)
    );
    0
}

// --- --annotation-scores --------------------------------------------------------

/// `--annotation-scores`: the licence notices (not in an --everything
/// row), then the scores.
pub fn annotation_scores_opt_in(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if r.vars.get("SETUP_EVERYTHING_SCOPE") != Some("row") {
        for t in ANNOTATION_SCORE_TERMS {
            let _ = writeln!(out, "  {t}");
        }
    }
    annotation_scores(r, out, err)
}

/// `${file/.masked./.raw.}`: the first `.masked.` of FILE made `.raw.`.
pub fn raw_name(file: &str) -> String {
    file.replacen(".masked.", ".raw.", 1)
}

/// install_annotation_scores: CADD, SpliceAI (the masked scores, or the
/// raw ones when both of a kind are there), REVEL and AlphaMissense under
/// annotations/, under its lock, after the byte-exact disk check of what
/// CADD and SpliceAI still need.
pub fn annotation_scores(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    annotation_scores_with(r, &disk::Shell, out, err)
}

/// [`annotation_scores`], with PROBE reading the disk.
pub fn annotation_scores_with(
    r: &Run,
    probe: &dyn Probe,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let dir = p(&format!("{}/annotations", r.genome));
    if !keep::mkdir_p(&show(&dir), err) {
        return 1;
    }
    let _guard = match lock::scores_guard(&dir, out) {
        Ok(guard) => guard,
        Err(e) => {
            let _ = writeln!(
                err,
                "ERROR: cannot lock annotation scores in {}: {e}",
                dir.display()
            );
            return 1;
        }
    };
    let Some(_held) = hold(&dir.join(".setup-scores.lock"), out, err) else {
        return 1;
    };
    reclaim_abandoned_stages(&dir);
    let keys: Vec<String> = r
        .version("SPLICEAI_MASKED_FILES")
        .split_whitespace()
        .map(str::to_owned)
        .collect();
    let mut masked = String::new();
    for pair in keys.chunks(2) {
        let key = &pair[0];
        let file = r
            .version(key)
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_owned();
        let raw = p(&format!("{}/{}", show(&dir), raw_name(&file)));
        let raw_tbi = p(&format!("{}.tbi", show(&raw)));
        if nonempty(&raw) && nonempty(&raw_tbi) {
            let _ = writeln!(
                out,
                "[OK] SpliceAI raw scores already present: {} and {}",
                show(&raw),
                show(&raw_tbi)
            );
        } else {
            masked.push_str(&format!(
                " {key} {}",
                pair.get(1).map(String::as_str).unwrap_or("")
            ));
        }
    }
    let cadd = r.version("CADD_FILES");
    if !annotation_score_disk_ok(r, probe, &dir, &format!("{cadd} {masked}"), err) {
        return 1;
    }
    let mut rc = 0;
    if small::indexed_downloads(r, &dir, &r.version("CADD_BASE_URL"), &cadd, out, err) != 0 {
        rc = 1;
    }
    if !masked.is_empty()
        && small::indexed_downloads(
            r,
            &dir,
            &r.version("SPLICEAI_MASKED_BASE_URL"),
            &masked,
            out,
            err,
        ) != 0
    {
        rc = 1;
    }
    if !revel(r, &dir, out, err) {
        let _ = writeln!(err, "[WARN] Could not install REVEL.");
        rc = 1;
    }
    if !alphamissense(r, &dir, out, err) {
        let _ = writeln!(err, "[WARN] Could not install AlphaMissense.");
        rc = 1;
    }
    rc
}

/// annotation_score_disk_ok DIR KEYS: the data files of KEYS (data and
/// index pins, two by two) that are not there whole still need their full
/// size, less what an interrupted .part holds; that sum plus 5 GiB must be
/// free on DIR's filesystem. CADD's sizes are CADD_SNV_BYTES and
/// CADD_INDEL_BYTES; a SpliceAI pin starts with its size. A size that is
/// not a whole number fails the check with an error (bash's arithmetic
/// stopped there too, less plainly).
pub fn annotation_score_disk_ok(
    r: &Run,
    probe: &dyn Probe,
    dir: &Path,
    keys: &str,
    err: &mut dyn Write,
) -> bool {
    let rows = small::pin_rows(r, keys);
    let mut wants = Vec::new();
    for pair in rows.chunks_exact(2) {
        let (file, _, pin) = small::three(&pair[0]);
        let (index, _, _) = small::three(&pair[1]);
        let dest = p(&format!("{}/{file}", show(dir)));
        if nonempty(&dest) && nonempty(&p(&format!("{}/{index}", show(dir)))) {
            continue;
        }
        let bytes = match file.as_str() {
            "whole_genome_SNVs.tsv.gz" => r.version("CADD_SNV_BYTES"),
            "gnomad.genomes.r4.0.indel.tsv.gz" => r.version("CADD_INDEL_BYTES"),
            _ => pin.split(':').next().unwrap_or("").to_owned(),
        };
        // Credit a size-matching file on an index retry; the installer
        // checks its content before it uses it.
        if nonempty(&dest) && fs::metadata(&dest).is_ok_and(|m| m.len().to_string() == bytes) {
            continue;
        }
        let Ok(n) = bytes.parse::<u64>() else {
            let _ = writeln!(
                err,
                "ERROR: the size of {file} for the disk check is not a whole number of bytes: '{bytes}'"
            );
            return false;
        };
        let part = p(&format!("{}.part", show(&dest)));
        let have = if nonempty(&part) {
            fs::metadata(&part).map_or(0, |m| m.len())
        } else {
            0
        };
        wants.push(disk::Want {
            bytes: n,
            have_whole: false,
            part: have,
        });
    }
    let remaining = disk::remaining(&wants);
    let retry = format!(
        "{} --annotation-scores {}",
        shell_quote(&r.script),
        shell_quote(&r.genome)
    );
    let free = if remaining > 0 {
        probe.free_kib(dir)
    } else {
        None
    };
    disk::annotation_scores_fit(remaining, free, &retry, err)
}

/// install_revel: REVEL's zip (row revel of assets/data-sources.tsv)
/// projected onto GRCh38 by og setup revel, compressed and indexed by bgzip
/// and tabix in GATK_IMAGE, and moved into place as a pair.
pub fn revel(r: &Run, dir: &Path, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let dest = dir.join("revel_grch38.tsv.gz");
    let tbi = dir.join("revel_grch38.tsv.gz.tbi");
    if nonempty(&dest) && nonempty(&tbi) {
        return true;
    }
    let gatk = r.version("GATK_IMAGE");
    if !images::ensure_image(&engine(r), &gatk, "30", &r.vars, out, err) {
        return false;
    }
    let Some(zip) = source_field(r, "revel", None, "path", err) else {
        return false;
    };
    flush(out, err);
    if !fetch_source(r, "revel", err) {
        return false;
    }
    let Some(stage) = Stage::new(dir, "revel", err) else {
        return false;
    };
    let tsv_host = stage.dir.join("revel_grch38.tsv");
    let Some(tsv) = c(r, &tsv_host, err) else {
        return false;
    };
    let bgz = format!("{tsv}.gz");
    flush(out, err);
    if crate::revel::cli(&[zip.clone(), show(&tsv_host)], &mut io::sink(), err) != 0 {
        return false;
    }
    let st: &[&Path] = &[&stage.dir];
    if run_in(
        r,
        st,
        &[gatk.clone(), "bgzip".into(), "-f".into(), tsv],
        err,
    ) != 0
    {
        return false;
    }
    let tabix = [
        gatk,
        "tabix".into(),
        "-s".into(),
        "1".into(),
        "-b".into(),
        "2".into(),
        "-e".into(),
        "2".into(),
        bgz,
    ];
    if run_in(r, st, &tabix, err) != 0 {
        return false;
    }
    let s_gz = stage.dir.join("revel_grch38.tsv.gz");
    let s_tbi = stage.dir.join("revel_grch38.tsv.gz.tbi");
    if !(nonempty(&s_gz) && nonempty(&s_tbi)) {
        return false;
    }
    if !keep::rm_rf(&[&show(&tbi)], err) {
        return false;
    }
    if !(keep::mv(&show(&s_gz), &show(&dest), err) && keep::mv(&show(&s_tbi), &show(&tbi), err)) {
        return false;
    }
    keep::done_with(r, &[&zip], out, err);
    true
}

/// install_alphamissense: AlphaMissense's scores (row alphamissense), kept
/// as published (BGZF) and indexed by tabix in GATK_IMAGE through a hard
/// link in a staging folder, so no second copy is written.
pub fn alphamissense(r: &Run, dir: &Path, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let name = "AlphaMissense_hg38.tsv.gz";
    let dest = dir.join(name);
    let tbi = dir.join(format!("{name}.tbi"));
    if nonempty(&dest) && nonempty(&tbi) {
        return true;
    }
    let gatk = r.version("GATK_IMAGE");
    if !images::ensure_image(&engine(r), &gatk, "30", &r.vars, out, err) {
        return false;
    }
    let (Some(url), Some(sha)) = (
        source_field(r, "alphamissense", None, "url", err),
        source_field(r, "alphamissense", None, "value", err),
    ) else {
        return false;
    };
    if !nonempty(&dest) || sha256(&dest) != sha {
        if !keep::rm_rf(&[&show(&tbi)], err) {
            return false;
        }
        flush(out, err);
        if !r.fetch(&url, &dest, "sha256", &sha, err) {
            return false;
        }
    }
    let Some(stage) = Stage::new(dir, "alphamissense", err) else {
        return false;
    };
    let linked = stage.dir.join(name);
    if let Err(e) = lock::with_stage_write(|| fs::hard_link(&dest, &linked)) {
        let _ = writeln!(
            err,
            "ln: failed to create hard link '{}' => '{}': {e}",
            show(&linked),
            show(&dest)
        );
        if lock::with_stage_write(|| fs::copy(&dest, &linked)).is_err() {
            return false;
        }
    }
    let Some(cl) = c(r, &linked, err) else {
        return false;
    };
    let tabix = [
        gatk,
        "tabix".into(),
        "-s".into(),
        "1".into(),
        "-b".into(),
        "2".into(),
        "-e".into(),
        "2".into(),
        cl,
    ];
    if run_in(r, &[&stage.dir], &tabix, err) != 0 {
        return false;
    }
    let s_tbi = stage.dir.join(format!("{name}.tbi"));
    nonempty(&s_tbi) && keep::mv(&show(&s_tbi), &show(&tbi), err)
}
