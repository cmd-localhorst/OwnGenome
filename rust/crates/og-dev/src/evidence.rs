//! `og dev evidence`: the measurements of `.github/workflows/public-evidence.yml`
//! on public data (GIAB's HG002), which were Python inside the workflow.
//!
//! - `og dev evidence clashes RAW.vcf.gz SPLIT.vcf.gz DATA_DIR OUT.tsv`: the
//!   positions with two records or more, one of them an SNV, in the VCF as
//!   GIAB writes it and split with `bcftools norm -m-`, on the chromosomes
//!   of the archaic tables in DATA_DIR (`chr*.tsv.gz`), and how many rows of
//!   those tables sit at such a position. OUT holds `raw_positions`,
//!   `raw_on_table`, `split_positions` and `split_on_table`.
//! - `og dev evidence hg002-gvcf TRUTH.vcf.gz TRUTH.bed REF.fasta SITES.tsv OUT.vcf`:
//!   a gVCF of GIAB's genotypes plus a one-base reference block at every
//!   panel site inside the benchmark regions that no GIAB record covers,
//!   with the reference base from the FASTA (through its `.fai`). The
//!   output is unsorted: the workflow sorts it with bcftools.
//! - `og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN`: the Y
//!   benchmark. CALLS has the columns `sample`, `published`, `tool` and
//!   `call`: a man's published haplogroup, written `<clade>-<SNP>` as
//!   Poznik et al. 2016 give it, and the branch a tool placed him on. Both
//!   are placed on the current YFull tree (TREE, `current_tree.json`): the
//!   published call by its SNP (a SNP on two branches by the clade letter
//!   too), the tool's by its branch id, else by the SNP after the dash.
//!   Each call is `exact`, `below` (deeper on the same
//!   line), `ancestor` (above it only), `sibling` (splits off at the
//!   published branch's parent), `wrong` (splits off higher), `no_call` or
//!   `unknown_name`. OUT has one row per call; one table row per tool goes
//!   to stdout. It exits 1 when a tool puts fewer than MIN of its men on
//!   the published branch or below it (MIN is a share from 0 to 1): the
//!   gate of the workflow's y-benchmark job.
//! - `og dev evidence lpa-truth`: the KIV-2 repeats of each haplotype of
//!   the public assemblies the LPA benchmark compares with ([`LPA_TRUTH`]),
//!   one row per genome: `sample`, `hap1`, `hap2`, `total`.
//! - `og dev evidence lpa-bench CALLS.tsv OUT.tsv MIN`: the LPA benchmark.
//!   CALLS has the columns `sample`, `kiv2_copies`, `ci95_low` and
//!   `ci95_high`, from step 46's table of each genome's short reads. OUT has
//!   one row per genome: the assembled count, the estimate, its interval,
//!   whether the interval holds the count and ln((estimate + 2) / (count +
//!   2)). The table and the summary (bias, spread, share held) go to stdout.
//!   It exits 1 when the interval holds the count in fewer than MIN of the
//!   genomes: the gate of the workflow's lpa-benchmark job.
//!
//! - `og dev evidence accuracy Q100.csv V421.csv SV.json GATE.tsv VERSIONS.env` prints a
//!   Markdown table from hap.py extended CSVs and a Truvari variant summary.
//!   A missing row, missing threshold or score below a threshold fails.
//! - `og dev evidence accuracy-measure Q100.csv V421.csv SV.json VERSIONS.env` prints
//!   the same table when establishing a gate from a baseline run.
//!
//! - `og dev evidence accuracy-controls QUERY.vcf.gz ANNOTATED.vcf.gz TRUTH.vcf.gz REGIONS.bed REF.fa REMOVE.vcf ADD.vcf`
//!   writes two red controls for the v4.2.1 score. Remove confirmed true SNVs
//!   for 1% of annotated true calls or add reference-discordant SNVs for 1%
//!   of assessed calls. Sort and index ADD.vcf before scoring it.
//!
//! The first two stream their VCFs. hg002-gvcf keeps, per chromosome, the merged
//! spans the GIAB records cover instead of every covered position, and
//! reads one reference base per site with a positioned read.
//!
//! Exit 0 when written, 1 when an input cannot be read or parsed (or the
//! y-bench gate fails, after OUT is written), 2 on a usage error.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::os::unix::fs::{FileExt, PermissionsExt};
use std::path::Path;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

const USAGE: &str = "usage: og dev evidence clashes RAW.vcf.gz SPLIT.vcf.gz DATA_DIR OUT.tsv\n       og dev evidence hg002-gvcf TRUTH.vcf.gz TRUTH.bed REF.fasta SITES.tsv OUT.vcf\n       og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN\n       og dev evidence lpa-truth\n       og dev evidence lpa-bench CALLS.tsv OUT.tsv MIN\n       og dev evidence accuracy Q100.csv V421.csv SV.json GATE.tsv VERSIONS.env\n       og dev evidence accuracy-measure Q100.csv V421.csv SV.json VERSIONS.env\n       og dev evidence accuracy-controls QUERY.vcf.gz ANNOTATED.vcf.gz TRUTH.vcf.gz REGIONS.bed REF.fa REMOVE.vcf ADD.vcf\n";

/// Runs `og dev evidence ARGS`; returns the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let usage = |err: &mut dyn Write, msg: &str| {
        let _ = writeln!(err, "{USAGE}og dev evidence: error: {msg}");
        2
    };
    let rest = args.get(1..).unwrap_or(&[]);
    let result = match args.first().map(String::as_str) {
        Some("clashes") if rest.len() == 4 => clashes(&rest[0], &rest[1], &rest[2], &rest[3]),
        Some("hg002-gvcf") if rest.len() == 5 => {
            hg002_gvcf(&rest[0], &rest[1], &rest[2], &rest[3], &rest[4]).map(|(records, blocks)| {
                let _ = writeln!(
                    out,
                    "gVCF: {records} GIAB records, {blocks} reference blocks at panel sites"
                );
            })
        }
        Some("y-bench") if rest.len() == 4 => y_bench(&rest[0], &rest[1], &rest[2], &rest[3], out),
        Some("lpa-truth") if rest.is_empty() => {
            lpa_truth(out);
            Ok(())
        }
        Some("lpa-bench") if rest.len() == 3 => lpa_bench(&rest[0], &rest[1], &rest[2], out),
        Some("accuracy") if rest.len() == 5 => accuracy_report(rest, Some(&rest[3]), &rest[4], out),
        Some("accuracy-measure") if rest.len() == 4 => accuracy_report(rest, None, &rest[3], out),
        Some("accuracy-controls") if rest.len() == 7 => accuracy_controls(rest, out),
        Some(
            "accuracy" | "accuracy-measure" | "accuracy-controls" | "clashes" | "hg002-gvcf"
            | "y-bench" | "lpa-truth" | "lpa-bench",
        ) => {
            return usage(err, "wrong number of arguments");
        }
        Some("-h" | "--help") => {
            let _ = out.write_all(USAGE.as_bytes());
            return 0;
        }
        Some(other) => return usage(err, &format!("unknown evidence '{other}'")),
        None => return usage(err, "the following arguments are required: evidence"),
    };
    match result {
        Ok(()) => 0,
        Err(e) => {
            let _ = writeln!(err, "og dev evidence: {e}");
            1
        }
    }
}

const ACCURACY_REGIONS: [(&str, &str); 4] = [
    ("*", "All"),
    ("Difficult", "Difficult"),
    ("OutsideDifficult", "Outside difficult"),
    ("TandemRepeats", "Tandem repeats"),
];
const ACCURACY_THRESHOLDS: &str = "benchmark\tregion\tclass\tprecision\trecall\tf1";

#[derive(Clone, Copy)]
struct AccuracyScore {
    precision: f64,
    recall: f64,
    f1: f64,
}

impl AccuracyScore {
    fn from_counts(
        truth_tp: u64,
        query_tp: u64,
        false_negative: u64,
        false_positive: u64,
    ) -> Result<Self, String> {
        let truth_total = truth_tp
            .checked_add(false_negative)
            .ok_or("truth count overflow")?;
        let query_total = query_tp
            .checked_add(false_positive)
            .ok_or("query count overflow")?;
        if truth_total == 0 || query_total == 0 {
            return Err("empty truth or assessed query counts".into());
        }
        let recall = truth_tp as f64 / truth_total as f64;
        let precision = query_tp as f64 / query_total as f64;
        let sum = precision + recall;
        let f1 = if sum > 0.0 {
            2.0 * precision * recall / sum
        } else {
            0.0
        };
        Ok(Self {
            precision,
            recall,
            f1,
        })
    }

    fn metrics(self) -> [(&'static str, f64); 3] {
        [
            ("precision", self.precision),
            ("recall", self.recall),
            ("F1", self.f1),
        ]
    }
}

struct AccuracyRow {
    benchmark: &'static str,
    region: &'static str,
    class: &'static str,
    score: AccuracyScore,
}

fn accuracy_small(path: &str, benchmark: &'static str) -> Result<Vec<AccuracyRow>, String> {
    use pycompat::csv::{DictReader, Quoting};

    let mut scores = BTreeMap::new();
    for row in DictReader::new(crate::smoke::csv_lines(path)?, ',', Quoting::Minimal) {
        let row = row.map_err(|e| format!("{path}: {e}"))?;
        let field = |name| row.get(name).flatten();
        if field("Filter") != Some("PASS")
            || field("Subtype") != Some("*")
            || field("Genotype") != Some("*")
            || field("QQ") != Some("*")
        {
            continue;
        }
        let region = ACCURACY_REGIONS
            .iter()
            .find(|(name, _)| field("Subset") == Some(*name));
        let Some(&(region, _)) = region else { continue };
        let class = match field("Type") {
            Some("SNP") => "SNV",
            Some("INDEL") => "Indel",
            _ => continue,
        };
        let count = |name| {
            field(name)
                .and_then(|value| value.parse::<u64>().ok())
                .ok_or_else(|| format!("{path}: invalid {name} for {region} {class}"))
        };
        let score = AccuracyScore::from_counts(
            count("TRUTH.TP")?,
            count("QUERY.TP")?,
            count("TRUTH.FN")?,
            count("QUERY.FP")?,
        )
        .map_err(|e| format!("{path}: {region} {class}: {e}"))?;
        if scores.insert((region, class), score).is_some() {
            return Err(format!("{path}: duplicate PASS row for {region} {class}"));
        }
    }

    let mut rows = Vec::new();
    for (region, label) in ACCURACY_REGIONS {
        for class in ["SNV", "Indel"] {
            let score = scores
                .remove(&(region, class))
                .ok_or_else(|| format!("{path}: missing PASS row for {region} {class}"))?;
            rows.push(AccuracyRow {
                benchmark,
                region: label,
                class,
                score,
            });
        }
    }
    Ok(rows)
}

fn accuracy_sv(path: &str) -> Result<AccuracyRow, String> {
    use pycompat::json::{Value, loads};

    let Value::Object(summary) =
        loads(&read_text(Path::new(path))?).map_err(|e| format!("{path}: {e}"))?
    else {
        return Err(format!("{path}: expected a Truvari variant summary object"));
    };
    let count = |key| match summary.get(key) {
        Some(Value::Int(n)) => u64::try_from(*n).map_err(|_| format!("{path}: invalid {key}")),
        _ => Err(format!("{path}: missing or invalid {key}")),
    };
    let score = AccuracyScore::from_counts(
        count("TP-base")?,
        count("TP-comp")?,
        count("FN")?,
        count("FP")?,
    )
    .map_err(|e| format!("{path}: {e}"))?;
    Ok(AccuracyRow {
        benchmark: "Q100 v5.0q",
        region: "All",
        class: "SV",
        score,
    })
}

fn accuracy_floors(
    path: &str,
) -> Result<BTreeMap<(String, String, String), AccuracyScore>, String> {
    let data = read_text(Path::new(path))?;
    let mut lines = data.lines();
    if lines.next() != Some(ACCURACY_THRESHOLDS) {
        return Err(format!("{path}: expected the accuracy gate TSV header"));
    }
    let mut floors = BTreeMap::new();
    for (idx, line) in lines.enumerate() {
        let fields: Vec<_> = line.split('\t').collect();
        let [benchmark, region, class, precision, recall, f1] = fields.as_slice() else {
            return Err(format!("{path}: line {} must have six columns", idx + 2));
        };
        let floor = |value: &str| {
            value
                .parse::<f64>()
                .ok()
                .filter(|v| *v > 0.0 && *v <= 1.0)
                .ok_or_else(|| format!("{path}: invalid threshold {value:?} at line {}", idx + 2))
        };
        let score = AccuracyScore {
            precision: floor(precision)?,
            recall: floor(recall)?,
            f1: floor(f1)?,
        };
        let key = (benchmark.to_string(), region.to_string(), class.to_string());
        if floors.insert(key, score).is_some() {
            return Err(format!(
                "{path}: duplicate floor for {benchmark} {region} {class}"
            ));
        }
    }
    Ok(floors)
}

fn accuracy_provenance(
    summary: &str,
    benchmark: &str,
    prefix: &str,
    stratified: bool,
    pins: &str,
) -> Result<(), String> {
    use pycompat::json::{Value, loads};

    let path = format!("{summary}.provenance.json");
    let error = |message: &str| format!("{path}: {message}");
    let Value::Object(record) =
        loads(&read_text(Path::new(&path))?).map_err(|e| error(&e.to_string()))?
    else {
        return Err(error("expected a scoring provenance object"));
    };
    let field = |name| match record.get(name) {
        Some(Value::Str(value)) => Ok(value.as_str()),
        _ => Err(error(&format!("missing or invalid {name}"))),
    };
    if field("benchmark")? != benchmark {
        return Err(error(&format!("expected benchmark {benchmark}")));
    }
    let verify_pin = |name, key: &str| {
        let assignment = format!("{key}=\"");
        let pin = pins
            .lines()
            .filter_map(|line| line.strip_prefix(&assignment)?.split_once('"'))
            .map(|(value, _)| value)
            .collect::<Vec<_>>();
        let [expected] = pin.as_slice() else {
            return Err(error(&format!(
                "expected one pin for {key} in versions.env"
            )));
        };
        if expected.len() != 64
            || !expected.bytes().all(|b| b.is_ascii_hexdigit())
            || field(name)? != *expected
        {
            return Err(error(&format!("{name} does not match the {key} pin")));
        }
        Ok(())
    };
    verify_pin("truth_vcf_sha256", &format!("{prefix}_VCF_SHA256"))?;
    verify_pin("confident_bed_sha256", &format!("{prefix}_BED_SHA256"))?;
    verify_pin("reference_sha256", "HG002_REFERENCE_SHA256")?;
    if stratified {
        verify_pin("difficult_sha256", "HG002_DIFFICULT_SHA256")?;
        verify_pin("outside_difficult_sha256", "HG002_OUTSIDE_DIFFICULT_SHA256")?;
        verify_pin("tandem_repeats_sha256", "TANDEM_REPEATS_SHA256")?;
    }
    let bytes = fs::read(summary).map_err(|e| format!("{summary}: {e}"))?;
    let digest = crate::install_manifest::sha_of(&bytes);
    if field("summary_sha256")? != digest {
        return Err(error("summary_sha256 does not match the scored output"));
    }
    Ok(())
}

fn accuracy_report(
    paths: &[String],
    gate: Option<&str>,
    versions: &str,
    out: &mut dyn Write,
) -> Result<(), String> {
    let pins = read_text(Path::new(versions))?;
    for (path, benchmark, prefix, stratified) in [
        (&paths[0], "Q100 v5.0q small", "HG002_Q100_SMALL", true),
        (&paths[1], "GIAB v4.2.1 small", "HG002_V421", true),
        (&paths[2], "Q100 v5.0q SV", "HG002_Q100_SV", false),
    ] {
        accuracy_provenance(path, benchmark, prefix, stratified, &pins)?;
    }
    let mut rows = accuracy_small(&paths[0], "Q100 v5.0q")?;
    rows.extend(accuracy_small(&paths[1], "GIAB v4.2.1")?);
    rows.push(accuracy_sv(&paths[2])?);
    let mut failures = Vec::new();
    if let Some(path) = gate {
        let mut floors = accuracy_floors(path)?;
        for row in &rows {
            let key = (row.benchmark.into(), row.region.into(), row.class.into());
            let floor = floors.remove(&key).ok_or_else(|| {
                format!(
                    "{path}: missing floor for {} {} {}",
                    row.benchmark, row.region, row.class
                )
            })?;
            for ((metric, value), (_, min)) in row.score.metrics().into_iter().zip(floor.metrics())
            {
                if value < min {
                    failures.push(format!(
                        "{} {} {} {metric} {value:.6} < {min:.6}",
                        row.benchmark, row.region, row.class,
                    ));
                }
            }
        }
        if let Some(((benchmark, region, class), _)) = floors.first_key_value() {
            return Err(format!(
                "{path}: unexpected floor for {benchmark} {region} {class}"
            ));
        }
    }

    writeln!(
        out,
        "| Benchmark | Region | Class | Precision | Recall | F1 |"
    )
    .and_then(|()| writeln!(out, "|---|---|---|---:|---:|---:|"))
    .map_err(|e| e.to_string())?;
    for row in rows {
        let AccuracyScore {
            precision,
            recall,
            f1,
        } = row.score;
        writeln!(
            out,
            "| {} | {} | {} | {precision:.6} | {recall:.6} | {f1:.6} |",
            row.benchmark, row.region, row.class,
        )
        .map_err(|e| e.to_string())?;
    }
    if failures.is_empty() {
        Ok(())
    } else {
        Err(format!("accuracy gate failed:\n{}", failures.join("\n")))
    }
}

fn open(path: &str, gzip: bool) -> Result<Box<dyn BufRead>, String> {
    let mut file = BufReader::new(File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let head = file.fill_buf().map_err(|e| format!("{path}: {e}"))?;
    if head.starts_with(&[0x1f, 0x8b]) != gzip {
        return Err(format!(
            "{path}: wrong compression (expected {})",
            if gzip { "gzip" } else { "plain" }
        ));
    }
    if gzip {
        og_io::reader(file).map_err(|e| format!("{path}: {e}"))
    } else {
        Ok(Box::new(file))
    }
}

/// Plain repository text with Python's universal-newline normalization.
pub(crate) fn read_text(path: &Path) -> Result<String, String> {
    use std::io::Read;
    let mut text = String::new();
    open(&path.to_string_lossy(), false)?
        .read_to_string(&mut text)
        .map_err(|e| format!("{}: invalid text: {e}", path.display()))?;
    Ok(text.replace("\r\n", "\n").replace('\r', "\n"))
}

/// Strict UTF-8 and universal newlines, with a 16 MiB record limit. This
/// local reader can use og-io's bounded reader once that API is available.
pub(crate) fn lines(path: &str, f: impl FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
    input_lines(path, false, f)
}

fn input_lines(
    path: &str,
    gzip: bool,
    mut f: impl FnMut(&[u8]) -> Result<(), String>,
) -> Result<(), String> {
    const MAX_LINE: usize = 16 << 20;
    let mut r = open(path, gzip)?;
    let mut line = Vec::new();
    let mut after_cr = false;
    loop {
        let chunk = r.fill_buf().map_err(|e| format!("{path}: {e}"))?;
        if chunk.is_empty() {
            if !line.is_empty() {
                std::str::from_utf8(&line).map_err(|e| format!("{path}: invalid UTF-8: {e}"))?;
                f(&line)?;
            }
            return Ok(());
        }
        if after_cr {
            after_cr = false;
            if chunk[0] == b'\n' {
                r.consume(1);
                continue;
            }
        }
        let end = chunk.iter().position(|b| matches!(b, b'\r' | b'\n'));
        let n = end.unwrap_or(chunk.len());
        if line.len().checked_add(n).is_none_or(|len| len > MAX_LINE) {
            return Err(format!("{path}: record exceeds {MAX_LINE} bytes"));
        }
        line.extend_from_slice(&chunk[..n]);
        if end.is_some() {
            after_cr = chunk[n] == b'\r';
            r.consume(
                n.checked_add(1)
                    .ok_or_else(|| format!("{path}: record size overflows"))?,
            );
            std::str::from_utf8(&line).map_err(|e| format!("{path}: invalid UTF-8: {e}"))?;
            f(&line)?;
            line.clear();
        } else {
            r.consume(n);
        }
    }
}

/// Follow the final symlink, including relative and dangling link targets.
fn resolve_destination(destination: &Path) -> Result<PathBuf, String> {
    let mut path = destination.to_owned();
    for _ in 0..40 {
        match fs::read_link(&path) {
            Ok(target) => {
                path = if target.is_absolute() {
                    target
                } else {
                    path.parent().unwrap_or(Path::new(".")).join(target)
                }
            }
            Err(e)
                if matches!(
                    e.kind(),
                    std::io::ErrorKind::InvalidInput | std::io::ErrorKind::NotFound
                ) =>
            {
                return Ok(path);
            }
            Err(e) => return Err(format!("{}: {e}", path.display())),
        }
    }
    Err(format!(
        "{}: too many destination symlinks",
        destination.display()
    ))
}

fn validate_destination(path: &Path) -> Result<Option<fs::Permissions>, String> {
    match fs::metadata(path) {
        Ok(meta) => {
            if !meta.is_file() {
                return Err(format!(
                    "{}: destination is not a regular file",
                    path.display()
                ));
            }
            let permissions = meta.permissions();
            if permissions.mode() & 0o222 == 0 {
                return Err(format!("{}: read-only destination", path.display()));
            }
            // Check ACLs and effective-user access without truncating the old file.
            File::options()
                .write(true)
                .open(path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            Ok(Some(permissions))
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

/// A unique, exclusively created sibling. Dropping it on any read, write
/// or rename error removes this temporary file. A multi-file set is staged
/// together, but its renames are separate transactions.
pub(crate) struct PendingOutput {
    path: PathBuf,
    destination: PathBuf,
}

impl PendingOutput {
    pub(crate) fn new(destination: &Path) -> Result<(Self, File), String> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let destination = resolve_destination(destination)?;
        let permissions = validate_destination(&destination)?;
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let meta = fs::metadata(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
        if meta.permissions().mode() & 0o222 == 0 {
            return Err(format!(
                "{}: parent directory is not writable",
                destination.display()
            ));
        }
        let name = destination.file_name().ok_or("output has no file name")?;
        loop {
            let mut tmp = std::ffi::OsString::from(".");
            tmp.push(name);
            tmp.push(format!(
                ".tmp-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            let path = destination.with_file_name(tmp);
            match File::options().write(true).create_new(true).open(&path) {
                Ok(file) => {
                    let pending = Self {
                        path,
                        destination: destination.to_owned(),
                    };
                    if let Some(permissions) = permissions {
                        file.set_permissions(permissions)
                            .map_err(|e| format!("{}: {e}", destination.display()))?;
                    }
                    return Ok((pending, file));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("{}: {e}", destination.display())),
            }
        }
    }

    pub(crate) fn commit(self) -> Result<(), String> {
        if let Some(permissions) = validate_destination(&self.destination)? {
            // A write can clear set-user-ID or set-group-ID bits. Apply the
            // final mode after every byte is staged, immediately before rename.
            fs::set_permissions(&self.path, permissions)
                .map_err(|e| format!("{}: {e}", self.destination.display()))?;
        }
        fs::rename(&self.path, &self.destination)
            .map_err(|e| format!("{}: {e}", self.destination.display()))
    }
}

impl Drop for PendingOutput {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

pub(crate) fn publish(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let (pending, mut file) = PendingOutput::new(path)?;
    file.write_all(bytes)
        .and_then(|()| file.flush())
        .map_err(|e| format!("{}: {e}", path.display()))?;
    drop(file);
    pending.commit()
}

fn pos(field: &[u8], path: &str) -> Result<u64, String> {
    std::str::from_utf8(field)
        .ok()
        .and_then(|s| s.trim().parse().ok())
        .ok_or_else(|| {
            format!(
                "{path}: position '{}' is not a number",
                String::from_utf8_lossy(field)
            )
        })
}

/// The positions of `path` on `chroms` with two records or more, one of
/// them an SNV. The VCF is sorted, so a position's records are adjacent.
fn clash_positions(
    path: &str,
    chroms: &BTreeSet<Vec<u8>>,
) -> Result<BTreeSet<(Vec<u8>, u64)>, String> {
    let mut hit = BTreeSet::new();
    let (mut key, mut seen, mut multiple, mut snv): (Option<(Vec<u8>, u64)>, bool, bool, bool) =
        (None, false, false, false);
    input_lines(path, true, |line| {
        if line.first() == Some(&b'#') {
            return Ok(());
        }
        let c: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
        if !chroms.contains(c[0]) {
            return Ok(());
        }
        if c.len() < 6 {
            return Err(format!(
                "{path}: a selected record has fewer than 5 columns or missing trailing VCF columns"
            ));
        }
        let k = (c[0].to_vec(), pos(c[1], path)?);
        if key.as_ref() != Some(&k) {
            key = Some(k.clone());
            (seen, multiple, snv) = (false, false, false);
        }
        multiple |= seen;
        seen = true;
        let one = |a: &[u8]| std::str::from_utf8(a).map_or(a.len(), |s| s.chars().count()) == 1;
        snv |= one(c[3]) && one(c[4]);
        if multiple && snv {
            hit.insert(k);
        }
        Ok(())
    })?;
    Ok(hit)
}

fn clashes(raw: &str, split: &str, data: &str, out: &str) -> Result<(), String> {
    let mut tables = BTreeMap::new();
    for e in fs::read_dir(data).map_err(|e| format!("{data}: {e}"))? {
        let name = e
            .map_err(|e| format!("{data}: {e}"))?
            .file_name()
            .into_string()
            .unwrap_or_default();
        if let Some(chrom) = name
            .strip_suffix(".tsv.gz")
            .filter(|c| c.starts_with("chr"))
        {
            tables.insert(chrom.as_bytes().to_vec(), Path::new(data).join(&name));
        }
    }
    let chroms: BTreeSet<Vec<u8>> = tables.keys().cloned().collect();
    let sets = [
        ("raw", clash_positions(raw, &chroms)?),
        ("split", clash_positions(split, &chroms)?),
    ];
    let mut on_table = [0u64; 2];
    for (chrom, table) in &tables {
        let want: Vec<BTreeSet<u64>> = sets
            .iter()
            .map(|(_, s)| {
                s.iter()
                    .filter(|(c, _)| c == chrom)
                    .map(|(_, p)| *p)
                    .collect()
            })
            .collect();
        if want.iter().all(BTreeSet::is_empty) {
            continue;
        }
        let path = table.to_string_lossy().into_owned();
        input_lines(&path, true, |line| {
            let c: Vec<&[u8]> = line.splitn(3, |&b| b == b'\t').collect();
            if c[0] != chrom.as_slice() {
                return Ok(());
            }
            if c.len() < 2 {
                return Err(format!("{path}: a selected row has fewer than 2 columns"));
            }
            let p = pos(c[1], &path)?;
            for (k, w) in want.iter().enumerate() {
                let count = on_table
                    .get_mut(k)
                    .ok_or("table counter index out of range")?;
                *count = count
                    .checked_add(u64::from(w.contains(&p)))
                    .ok_or_else(|| format!("{path}: table count overflows"))?;
            }
            Ok(())
        })?;
    }
    let mut text = String::new();
    for (k, (name, s)) in sets.iter().enumerate() {
        text += &format!(
            "{name}_positions\t{}\n{name}_on_table\t{}\n",
            s.len(),
            on_table.get(k).ok_or("table counter index out of range")?
        );
    }
    publish(Path::new(out), text.as_bytes())
}

/// One `.fai` row: length, byte offset, bases per line, bytes per line.
struct Fai {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

fn read_fai(path: &str) -> Result<HashMap<Vec<u8>, Fai>, String> {
    let mut fai = HashMap::new();
    lines(path, |line| {
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        let n = |i: usize| {
            f.get(i)
                .ok_or_else(|| format!("{path}: a row has fewer than 5 columns"))
                .and_then(|x| pos(x, path))
        };
        let row = Fai {
            len: n(1)?,
            offset: n(2)?,
            line_bases: n(3)?,
            line_bytes: n(4)?,
        };
        if row.line_bases == 0 {
            return Err(format!("{path}: a row has 0 bases per line"));
        }
        fai.insert(f[0].to_vec(), row);
        Ok(())
    })?;
    Ok(fai)
}

/// Sorted, merged half-open spans `[start, end)` of 1-based positions.
fn merge(mut spans: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    spans.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (s, e) in spans {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// Is `p` inside one of the sorted, disjoint spans?
fn inside(spans: &[(u64, u64)], p: u64) -> bool {
    let i = spans.partition_point(|&(s, _)| s <= p);
    i.checked_sub(1)
        .and_then(|j| spans.get(j))
        .is_some_and(|&(_, end)| p < end)
}

type AccuracySpans = BTreeMap<Vec<u8>, Vec<(u64, u64)>>;
type AccuracySnps = HashMap<Vec<u8>, std::collections::HashSet<(u64, u8, u8, u8)>>;

fn accuracy_vcf(path: &str, f: impl FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
    let mut input = BufReader::new(File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let gzip = input
        .fill_buf()
        .map_err(|e| format!("{path}: {e}"))?
        .starts_with(&[0x1f, 0x8b]);
    input_lines(path, gzip, f)
}

fn accuracy_vcf_fields<'a>(line: &'a [u8], path: &str) -> Result<Vec<&'a [u8]>, String> {
    let fields: Vec<_> = line.split(|&b| b == b'\t').collect();
    if fields.len() < 8 {
        return Err(format!("{path}: expected at least eight VCF columns"));
    }
    Ok(fields)
}

fn accuracy_format<'a>(keys: &[u8], values: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    keys.split(|&b| b == b':')
        .zip(values.split(|&b| b == b':'))
        .find_map(|(name, value)| (name == key).then_some(value))
}

fn accuracy_snp(fields: &[&[u8]], sample: usize, position: u64) -> Option<(u64, u8, u8, u8)> {
    let ([reference], [alternate]) = (fields[3], fields[4]) else {
        return None;
    };
    if !b"ACGT".contains(reference) || !b"ACGT".contains(alternate) || reference == alternate {
        return None;
    }
    let genotype = accuracy_format(fields.get(8)?, fields.get(sample)?, b"GT")?;
    let copies = match genotype {
        b"0/1" | b"1/0" | b"0|1" | b"1|0" => 1,
        b"1/1" | b"1|1" => 2,
        _ => return None,
    };
    Some((position, *reference, *alternate, copies))
}

/// Read decisions for the query sample of hap.py's annotated VCF. Restrict
/// removal candidates to exact diploid SNVs so one removed record represents
/// one true call even when nearby indels use different representations.
fn accuracy_decisions(path: &str) -> Result<(AccuracySnps, u64, u64), String> {
    let mut eligible = AccuracySnps::new();
    let mut sample = None;
    let mut tp = 0u64;
    let mut assessed = 0u64;
    accuracy_vcf(path, |line| {
        if line.starts_with(b"#CHROM\t") {
            let fields = accuracy_vcf_fields(line, path)?;
            sample = fields
                .iter()
                .enumerate()
                .skip(9)
                .find_map(|(idx, &name)| (name == b"QUERY").then_some(idx));
        }
        if line.starts_with(b"#") {
            return Ok(());
        }
        let fields = accuracy_vcf_fields(line, path)?;
        let query = sample.ok_or_else(|| format!("{path}: missing QUERY sample"))?;
        let format = fields
            .get(8)
            .ok_or_else(|| format!("{path}: missing FORMAT"))?;
        let values = fields
            .get(query)
            .ok_or_else(|| format!("{path}: missing QUERY column"))?;
        match accuracy_format(format, values, b"BD") {
            Some(b"TP") => {
                tp += 1;
                assessed += 1;
                let position = pos(fields[1], path)?;
                if let Some(snp) = accuracy_snp(&fields, query, position) {
                    eligible.entry(fields[0].to_vec()).or_default().insert(snp);
                }
            }
            Some(b"FP") => assessed += 1,
            Some(b"UNK" | b"N" | b".") => (),
            decision => return Err(format!("{path}: unexpected QUERY decision {decision:?}")),
        }
        Ok(())
    })?;
    Ok((eligible, tp, assessed))
}

/// Add VCF reference spans to the sites excluded from the false calls.
/// Padding keeps a planted SNV away from the comparison engine's ambiguous
/// alignment around a nearby indel.
fn accuracy_exclude(used: &mut AccuracySpans, fields: &[&[u8]], position: u64) {
    let padding = 20;
    used.entry(fields[0].to_vec()).or_default().push((
        position.saturating_sub(padding),
        position.saturating_add(fields[3].len() as u64 + padding),
    ));
}

struct AccuracyFalseSnv {
    chrom: Vec<u8>,
    position: u64,
    reference: u8,
    alternate: u8,
}

fn accuracy_false_sites(
    bed: &str,
    reference: &str,
    used: AccuracySpans,
    wanted: usize,
) -> Result<Vec<AccuracyFalseSnv>, String> {
    let index = read_fai(&format!("{reference}.fai"))?;
    let fasta = File::open(reference).map_err(|e| format!("{reference}: {e}"))?;
    let mut regions = AccuracySpans::new();
    lines(bed, |line| {
        if line.is_empty() || line.starts_with(b"#") {
            return Ok(());
        }
        let fields: Vec<_> = line.split(|&b| b == b'\t').take(3).collect();
        let [chrom, start, end] = fields.as_slice() else {
            return Err(format!("{bed}: a BED interval needs three columns"));
        };
        let chromosome = index.get(*chrom).ok_or_else(|| {
            format!(
                "{bed}: contig {} absent from {reference}",
                String::from_utf8_lossy(chrom)
            )
        })?;
        let (start, end) = (pos(start, bed)?, pos(end, bed)?);
        if start >= end || end > chromosome.len {
            return Err(format!("{bed}: invalid interval {start}-{end}"));
        }
        regions
            .entry(chrom.to_vec())
            .or_default()
            .push((start + 1, end + 1));
        Ok(())
    })?;
    let regions: AccuracySpans = regions.into_iter().map(|(c, v)| (c, merge(v))).collect();
    let used: AccuracySpans = used.into_iter().map(|(c, v)| (c, merge(v))).collect();
    let bases: u64 = regions
        .values()
        .flatten()
        .map(|&(start, end)| end - start)
        .sum();
    // Oversample the entire confident genome to leave room for rejected sites.
    let mut stride = (bases / (wanted as u64).saturating_mul(4)).max(1);
    let candidates = loop {
        let mut remainder = 0;
        let mut candidates = Vec::new();
        for (chrom, intervals) in &regions {
            let row = &index[chrom];
            for &(start, end) in intervals {
                let len = end - start;
                let first = (stride - remainder) % stride;
                remainder = (remainder + len) % stride;
                for offset in (first..len).step_by(stride as usize) {
                    let p = start + offset;
                    if p - start < 20
                        || end - p <= 20
                        || used.get(chrom).is_some_and(|v| inside(v, p))
                    {
                        continue;
                    }
                    let zero = p - 1;
                    let at = (zero / row.line_bases)
                        .checked_mul(row.line_bytes)
                        .and_then(|i| row.offset.checked_add(i))
                        .and_then(|i| i.checked_add(zero % row.line_bases))
                        .ok_or_else(|| format!("{reference}: invalid FASTA offset"))?;
                    let mut base = [0];
                    fasta
                        .read_exact_at(&mut base, at)
                        .map_err(|e| format!("{reference}: {e}"))?;
                    let reference = base[0].to_ascii_uppercase();
                    let alternate = match reference {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        b'T' => b'A',
                        _ => continue,
                    };
                    candidates.push(AccuracyFalseSnv {
                        chrom: chrom.clone(),
                        position: p,
                        reference,
                        alternate,
                    });
                }
            }
        }
        if candidates.len() >= wanted {
            break candidates;
        }
        if stride == 1 {
            return Err(format!(
                "{bed}: found {} unused sites for {wanted} false calls",
                candidates.len()
            ));
        }
        stride /= 2;
    };
    let available = candidates.len();
    Ok(candidates
        .into_iter()
        .enumerate()
        .filter_map(|(index, record)| {
            ((index + 1) * wanted / available > index * wanted / available).then_some(record)
        })
        .collect())
}

fn accuracy_controls(args: &[String], out: &mut dyn Write) -> Result<(), String> {
    let [query, annotation, truth, bed, reference, removed, added] = args else {
        return Err("expected seven accuracy control paths".into());
    };
    // Require different files for the two outputs and all their inputs.
    let output_path = |name: &str| -> Result<PathBuf, String> {
        let p = resolve_destination(Path::new(name))?;
        let parent = p
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let parent = parent.canonicalize().map_err(|e| format!("{name}: {e}"))?;
        Ok(parent.join(p.file_name().ok_or("missing output file name")?))
    };
    let (removed, added) = (output_path(removed)?, output_path(added)?);
    let fai = format!("{reference}.fai");
    for input in [query.as_str(), annotation, truth, bed, reference, &fai] {
        let path = Path::new(input)
            .canonicalize()
            .map_err(|e| format!("{input}: {e}"))?;
        if path == removed || path == added || removed == added {
            return Err("control output paths must differ from each other and all inputs".into());
        }
    }

    let (tp_snps, tp, assessed) = accuracy_decisions(annotation)?;
    let to_remove = tp / 100;
    let to_add = usize::try_from(assessed / 100).map_err(|e| e.to_string())?;
    if to_remove == 0 || to_add == 0 {
        return Err("accuracy controls require at least 100 assessed true calls".into());
    }
    let mut used = AccuracySpans::new();
    let mut eligible = 0u64;
    let mut header = false;
    let matches = |fields: &[&[u8]], position| {
        fields[6] == b"PASS"
            && accuracy_snp(fields, 9, position).is_some_and(|snp| {
                tp_snps
                    .get(fields[0])
                    .is_some_and(|snps| snps.contains(&snp))
            })
    };
    accuracy_vcf(query, |line| {
        if line.starts_with(b"#CHROM\t") {
            header = accuracy_vcf_fields(line, query)?.len() == 10;
        }
        if line.starts_with(b"#") {
            return Ok(());
        }
        let fields = accuracy_vcf_fields(line, query)?;
        if !header || fields.len() != 10 {
            return Err(format!("{query}: expected a VCF with exactly one sample"));
        }
        let position = pos(fields[1], query)?;
        eligible += u64::from(matches(&fields, position));
        accuracy_exclude(&mut used, &fields, position);
        Ok(())
    })?;
    if eligible < to_remove {
        return Err(format!(
            "{query}: {eligible} confirmed SNVs for {to_remove} removals"
        ));
    }
    accuracy_vcf(truth, |line| {
        if !line.starts_with(b"#") {
            let fields = accuracy_vcf_fields(line, truth)?;
            accuracy_exclude(&mut used, &fields, pos(fields[1], truth)?);
        }
        Ok(())
    })?;
    let novel = accuracy_false_sites(bed, reference, used, to_add)?;

    let (drop_output, drop_file) = PendingOutput::new(&removed)?;
    let (add_output, add_file) = PendingOutput::new(&added)?;
    let (mut drop_writer, mut add_writer) = (BufWriter::new(drop_file), BufWriter::new(add_file));
    let mut seen = 0u64;
    let mut dropped = 0u64;
    let werr = |e: std::io::Error| e.to_string();
    accuracy_vcf(query, |line| {
        let mut remove = false;
        if !line.starts_with(b"#") {
            let fields = accuracy_vcf_fields(line, query)?;
            if matches(&fields, pos(fields[1], query)?) {
                seen += 1;
                remove = seen * to_remove / eligible > dropped;
                dropped += u64::from(remove);
            }
        }
        if !remove {
            drop_writer
                .write_all(line)
                .and_then(|()| drop_writer.write_all(b"\n"))
                .map_err(werr)?;
        }
        add_writer
            .write_all(line)
            .and_then(|()| add_writer.write_all(b"\n"))
            .map_err(werr)
    })?;
    if dropped != to_remove || seen != eligible {
        return Err(format!(
            "{query}: number of matching records changed while writing controls"
        ));
    }
    for AccuracyFalseSnv {
        chrom,
        position,
        reference,
        alternate,
    } in novel
    {
        let chrom = std::str::from_utf8(&chrom).expect("strict BED reader");
        writeln!(
            add_writer,
            "{chrom}\t{position}\t.\t{}\t{}\t99\tPASS\t.\tGT\t0/1",
            char::from(reference),
            char::from(alternate)
        )
        .map_err(werr)?;
    }
    drop_writer.flush().map_err(werr)?;
    add_writer.flush().map_err(werr)?;
    drop_output.commit()?;
    add_output.commit()?;
    writeln!(out, "Removed {dropped} of {tp} true calls. Added {to_add} false calls to {assessed} assessed calls.").map_err(werr)
}

fn hg002_gvcf(
    truth: &str,
    bed: &str,
    reference: &str,
    sites: &str,
    out: &str,
) -> Result<(u64, u64), String> {
    let fai = read_fai(&format!("{reference}.fai"))?;
    let fasta = File::open(reference).map_err(|e| format!("{reference}: {e}"))?;
    let fasta_len = fasta
        .metadata()
        .map_err(|e| format!("{reference}: {e}"))?
        .len();
    let mut magic = [0; 2];
    if fasta
        .read_at(&mut magic, 0)
        .map_err(|e| format!("{reference}: {e}"))?
        == 2
        && magic == [0x1f, 0x8b]
    {
        return Err(format!("{reference}: wrong compression (expected plain)"));
    }
    // The benchmark regions, BED 0-based: (start, end) per chromosome,
    // sorted. A site p (1-based) is confident when the region with the
    // largest start below p ends at p or later, as the Python's bisect did.
    let mut conf: HashMap<Vec<u8>, Vec<(u64, u64)>> = HashMap::new();
    lines(bed, |line| {
        let f: Vec<&[u8]> = line
            .split(|b| matches!(b, b' ' | b'\t'))
            .filter(|x| !x.is_empty())
            .collect();
        if f.iter().any(|field| {
            std::str::from_utf8(field)
                .expect("strict reader")
                .chars()
                .any(|ch| ch.is_whitespace() || matches!(ch, '\u{1c}'..='\u{1f}'))
        }) {
            return Err(format!("{bed}: unsupported whitespace in a field"));
        }
        if f.len() < 3 {
            return Err(format!("{bed}: a row has fewer than 3 columns"));
        }
        conf.entry(f[0].to_vec())
            .or_default()
            .push((pos(f[1], bed)?, pos(f[2], bed)?));
        Ok(())
    })?;
    for v in conf.values_mut() {
        v.sort_unstable();
    }
    let confident = |c: &[u8], p: u64| {
        conf.get(c).is_some_and(|v| {
            let i = v.partition_point(|&(s, _)| s < p);
            i.checked_sub(1)
                .and_then(|j| v.get(j))
                .is_some_and(|&(_, end)| end >= p)
        })
    };

    let (pending, file) = PendingOutput::new(Path::new(out))?;
    let mut w = BufWriter::with_capacity(1 << 20, file);
    let werr = |e: std::io::Error| format!("{out}: {e}");
    let mut covered: HashMap<Vec<u8>, Vec<(u64, u64)>> = HashMap::new();
    let mut records = 0u64;
    input_lines(truth, true, |line| {
        if line.first() == Some(&b'#') && records != 0 {
            return Err(format!("{truth}: VCF header after first data record"));
        }
        if line.starts_with(b"##") {
        } else if line.first() == Some(&b'#') {
            w.write_all(b"##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the reference block\">\n##ALT=<ID=*,Description=\"Any other allele\">\n")
                .map_err(werr)?;
        } else {
            let f: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
            if f.len() < 5 {
                return Err(format!("{truth}: a record has fewer than 5 columns"));
            }
            let p = pos(f[1], truth)?;
            covered.entry(f[0].to_vec()).or_default().push((
                p,
                p.checked_add(
                    std::str::from_utf8(f[3])
                        .expect("strict reader")
                        .chars()
                        .count()
                        .try_into()
                        .map_err(|_| format!("{truth}: allele length overflows"))?,
                )
                .ok_or_else(|| format!("{truth}: position span overflows"))?,
            ));
            records = records
                .checked_add(1)
                .ok_or_else(|| format!("{truth}: record count overflows"))?;
        }
        w.write_all(line)
            .and_then(|()| w.write_all(b"\n"))
            .map_err(werr)
    })?;
    let covered: HashMap<Vec<u8>, Vec<(u64, u64)>> =
        covered.into_iter().map(|(c, v)| (c, merge(v))).collect();

    let mut blocks = 0u64;
    let mut first = true;
    let mut base = [0u8; 1];
    lines(sites, |line| {
        if std::mem::take(&mut first) {
            return Ok(());
        }
        let f: Vec<&[u8]> = line.splitn(4, |&b| b == b'\t').collect();
        if f.len() < 3 {
            return Err(format!("{sites}: a row has fewer than 3 columns"));
        }
        let (c, p) = (f[1], pos(f[2], sites)?);
        let Some(row) = fai.get(c) else { return Ok(()) };
        if p == 0 || p > row.len || covered.get(c).is_some_and(|v| inside(v, p)) || !confident(c, p)
        {
            return Ok(());
        }
        let invalid = || format!("{reference}: invalid FASTA offset: overflow or outside file");
        let zero = p.checked_sub(1).ok_or_else(invalid)?;
        let at = zero
            .checked_div(row.line_bases)
            .and_then(|line| line.checked_mul(row.line_bytes))
            .and_then(|relative| row.offset.checked_add(relative))
            .and_then(|start| {
                zero.checked_rem(row.line_bases)
                    .and_then(|col| start.checked_add(col))
            })
            .ok_or_else(invalid)?;
        if at > i64::MAX as u64 || at.checked_add(1).is_none_or(|end| end > fasta_len) {
            return Err(invalid());
        }
        fasta
            .read_exact_at(&mut base, at)
            .map_err(|e| format!("{reference}: {e}"))?;
        std::str::from_utf8(&base).map_err(|e| format!("{reference}: invalid UTF-8: {e}"))?;
        let b = base[0].to_ascii_uppercase();
        if !b"ACGT".contains(&b) {
            return Ok(());
        }
        blocks = blocks
            .checked_add(1)
            .ok_or_else(|| format!("{sites}: block count overflows"))?;
        w.write_all(c)
            .and_then(|()| {
                writeln!(
                    w,
                    "\t{p}\t.\t{}\t<*>\t.\t.\tEND={p}\tGT\t0/0",
                    char::from(b)
                )
            })
            .map_err(werr)
    })?;
    if first {
        return Err(format!("{sites}: missing header"));
    }
    let file = w.into_inner().map_err(|e| werr(e.into_error()))?;
    drop(file);
    pending.commit()?;
    Ok((records, blocks))
}

/// The current YFull tree as `y-bench` reads it: each branch's parent and
/// depth, its id, and the branches every id and every SNP name sits on.
struct YTree {
    /// The parent's index; the root's is `usize::MAX`.
    parent: Vec<usize>,
    depth: Vec<u32>,
    ids: Vec<String>,
    by_id: HashMap<String, Vec<usize>>,
    by_snp: HashMap<String, Vec<usize>>,
}

fn read_ytree(path: &str) -> Result<YTree, String> {
    use pycompat::json::{self, Value};
    let text = read_text(Path::new(path))?;
    let root = json::loads(&text).map_err(|e| format!("{path}: {e}"))?;
    let mut t = YTree {
        parent: Vec::new(),
        depth: Vec::new(),
        ids: Vec::new(),
        by_id: HashMap::new(),
        by_snp: HashMap::new(),
    };
    let mut stack: Vec<(&Value, usize, u32)> = vec![(&root, usize::MAX, 0)];
    while let Some((v, parent, depth)) = stack.pop() {
        let Value::Object(m) = v else {
            return Err(format!("{path}: a branch is not a JSON object"));
        };
        let text_of = |key: &str| match m.get(key) {
            Some(Value::Str(s)) => Ok(s.trim()),
            None | Some(Value::Null) => Ok(""),
            Some(_) => Err(format!("{path}: a branch's '{key}' is not text")),
        };
        let i = t.parent.len();
        let id = text_of("id")?.to_owned();
        for name in text_of("snps")?.split([',', '/']).map(str::trim) {
            if !name.is_empty() {
                let at = t.by_snp.entry(name.to_owned()).or_default();
                if at.last() != Some(&i) {
                    at.push(i);
                }
            }
        }
        if !id.is_empty() {
            t.by_id.entry(id.clone()).or_default().push(i);
        }
        t.parent.push(parent);
        t.depth.push(depth);
        t.ids.push(id);
        match m.get("children") {
            Some(Value::Array(kids)) => {
                for k in kids.iter().rev() {
                    stack.push((k, i, depth + 1));
                }
            }
            None | Some(Value::Null) => {}
            Some(_) => return Err(format!("{path}: a branch's 'children' is not a list")),
        }
    }
    if t.parent.len() < 2 {
        return Err(format!("{path}: the tree has no branch below its root"));
    }
    Ok(t)
}

/// A branch name without Yleaf's marks: `R-M269*(xR-L23)` is `R-M269`.
fn bare(name: &str) -> &str {
    name.split(['*', '(']).next().unwrap_or("").trim()
}

/// The SNP of a name written `<clade>-<SNP>` (`R1b-DF27` is `DF27`), or the
/// whole name when it has no dash.
fn snp_of(name: &str) -> &str {
    name.split_once('-').map_or(name, |(_, snp)| snp)
}

impl YTree {
    fn one(v: Option<&Vec<usize>>) -> Option<usize> {
        v.filter(|v| v.len() == 1).map(|v| v[0])
    }

    /// The branch a published call names: the one branch that carries its
    /// SNP. A SNP name YFull gives to two branches (a recurrent mutation,
    /// `M356` on `C-K98` and `T-Y31540`) is settled by the clade letter of
    /// the published name (`C5-M356` is in C), never by anything else. A
    /// published call is the truth, so a SNP the tree does not have, or one
    /// the letter does not settle, is an error, never a guess.
    fn published(&self, name: &str) -> Result<usize, String> {
        let n = bare(name);
        let snp = snp_of(n);
        let Some(at) = self.by_snp.get(snp) else {
            return Err(format!(
                "published call '{name}': SNP {snp} is on no branch of the tree"
            ));
        };
        if let [one] = at[..] {
            return Ok(one);
        }
        let letter = n.chars().next();
        let same: Vec<usize> = at
            .iter()
            .copied()
            .filter(|&i| self.ids[i].chars().next() == letter)
            .collect();
        match same[..] {
            [one] => Ok(one),
            _ => Err(format!(
                "published call '{name}': SNP {snp} is on {} branches of the tree, {} of them in clade {}",
                at.len(),
                same.len(),
                letter.unwrap_or('?')
            )),
        }
    }

    /// The branch a tool's call names: its id on the tree, else the one
    /// branch carrying the SNP after the dash (a branch renamed since the
    /// tool's tree). `Ok(None)` is no call; `Err` a name the tree cannot place.
    fn call(&self, name: &str) -> Result<Option<usize>, ()> {
        let n = bare(name);
        if n.is_empty() || n == "NA" || n == "." {
            return Ok(None);
        }
        Self::one(self.by_id.get(n))
            .or_else(|| Self::one(self.by_snp.get(snp_of(n))))
            .map(Some)
            .ok_or(())
    }

    fn is_ancestor(&self, a: usize, mut b: usize) -> bool {
        while b != usize::MAX && self.depth[b] > self.depth[a] {
            b = self.parent[b];
        }
        b == a
    }

    fn common(&self, mut a: usize, mut b: usize) -> usize {
        while a != b {
            if self.depth[a] >= self.depth[b] {
                a = self.parent[a];
            } else {
                b = self.parent[b];
            }
        }
        a
    }
}

/// What a tool's call is, against the published branch.
const RESULTS: [&str; 7] = [
    "exact",
    "below",
    "ancestor",
    "sibling",
    "wrong",
    "no_call",
    "unknown_name",
];

/// One of [`RESULTS`]: the published branch itself, a branch below it
/// (the same line, placed deeper than the published call went), one above
/// it only, a branch that splits off at the published branch's parent, one
/// that splits off higher, no call, or a name the tree cannot place.
fn classify(t: &YTree, truth: usize, call: Result<Option<usize>, ()>) -> (usize, Option<usize>) {
    let c = match call {
        Err(()) => return (6, None),
        Ok(None) => return (5, None),
        Ok(Some(c)) => c,
    };
    let r = if c == truth {
        0
    } else if t.is_ancestor(truth, c) {
        1
    } else if t.is_ancestor(c, truth) {
        2
    } else if t.common(truth, c) == t.parent[truth] {
        3
    } else {
        4
    };
    (r, Some(c))
}

/// `og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN`: places every
/// published and every tool call of CALLS on the tree, writes one row per
/// call to OUT and one line per tool to `out`, and fails when a tool puts
/// fewer than MIN of its men on the published branch or below it.
fn y_bench(tree: &str, calls: &str, out: &str, min: &str, w: &mut dyn Write) -> Result<(), String> {
    let min: f64 = min
        .parse()
        .ok()
        .filter(|m: &f64| (0.0..=1.0).contains(m))
        .ok_or_else(|| format!("MIN '{min}' is not a share from 0 to 1"))?;
    let t = read_ytree(tree)?;
    let mut rows: Vec<[String; 4]> = Vec::new();
    let mut first = true;
    lines(calls, |line| {
        let line = std::str::from_utf8(line).map_err(|e| format!("{calls}: {e}"))?;
        let f: Vec<&str> = line.split('\t').collect();
        if std::mem::take(&mut first) {
            return if f == ["sample", "published", "tool", "call"] {
                Ok(())
            } else {
                Err(format!(
                    "{calls}: the header is not sample, published, tool, call"
                ))
            };
        }
        let [s, p, tool, c] = f[..] else {
            return Err(format!("{calls}: a row has {} columns, not 4", f.len()));
        };
        if s.is_empty() || p.is_empty() || tool.is_empty() {
            return Err(format!(
                "{calls}: a row has no sample, published call or tool"
            ));
        }
        rows.push([s, p, tool, c].map(str::to_owned));
        Ok(())
    })?;
    if rows.is_empty() {
        return Err(format!("{calls}: no calls"));
    }
    let mut seen = BTreeSet::new();
    let mut tools: Vec<String> = Vec::new();
    let mut counts: HashMap<String, [u64; 7]> = HashMap::new();
    let mut text = String::from(
        "sample\tpublished\ttool\tcall\tpublished_branch\tcall_branch\tresult\tlevels\n",
    );
    for [s, p, tool, c] in &rows {
        if !seen.insert((s.clone(), tool.clone())) {
            return Err(format!("{calls}: two calls of {tool} for {s}"));
        }
        let truth = t.published(p)?;
        let (r, at) = classify(&t, truth, t.call(c));
        if !counts.contains_key(tool) {
            tools.push(tool.clone());
        }
        counts.entry(tool.clone()).or_default()[r] += 1;
        let (branch, levels) = at.map_or((".".to_owned(), ".".to_owned()), |a| {
            let d = i64::from(t.depth[a]) - i64::from(t.depth[truth]);
            (t.ids[a].clone(), format!("{d:+}"))
        });
        text += &format!(
            "{s}\t{p}\t{tool}\t{c}\t{}\t{branch}\t{}\t{levels}\n",
            t.ids[truth], RESULTS[r]
        );
    }
    publish(Path::new(out), text.as_bytes())?;
    let _ = writeln!(
        w,
        "| Tool | Men | Exact | Below | Ancestor only | Sibling | Wrong | No call | Unknown name | Published branch or below |\n|---|---|---|---|---|---|---|---|---|---|"
    );
    let mut short = Vec::new();
    for tool in &tools {
        let n = counts[tool];
        let men: u64 = n.iter().sum();
        let share = (n[0] + n[1]) as f64 / men as f64;
        let cells: Vec<String> = n.iter().map(u64::to_string).collect();
        let _ = writeln!(
            w,
            "| {tool} | {men} | {} | {} of {men} ({:.1}%) |",
            cells.join(" | "),
            n[0] + n[1],
            share * 100.0
        );
        if share < min {
            short.push(format!("{tool} {:.3}", share));
        }
    }
    if short.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "y-bench gate: under {min} on the published branch or below: {}",
            short.join(", ")
        ))
    }
}

/// The KIV-2 repeats of each haplotype, counted on public assemblies:
/// `(sample, first haplotype, second haplotype)`. HG002 is the GIAB Q100
/// assembly hg002v1.1 (paternal, maternal); every other genome is a 1000
/// Genomes sample of the HPRC release 2 (`<sample>_hap1` or `_pat`, then
/// `_hap2` or `_mat`, `_hprc_r2_v1.0.1`). On each haplotype the window
/// around LPA was taken from the assembly, and the copies of a 182 bp and
/// of a 160 bp KIV-2 exon (exons 5 and 6 of ENST00000316300.10) at 97%
/// identity or more were counted between two single-copy anchors (GRCh38
/// chr6:160,555,001-160,565,000 and 160,660,001-160,670,000). Both counts
/// agree on every haplotype kept, and so does the anchor-to-anchor length
/// at 5.5 kb a unit. GRCh38 gives 7 of each, its six KIV-2 units plus the
/// last exon of KIV-1 (182 bp) and the first exon of KIV-3 (160 bp), so a
/// haplotype's KIV-2 repeats are its count less one: the N of step 46's
/// `N = 14 x M / D - 2`. docs/46-lpa.md has the method and the sources.
pub const LPA_TRUTH: &[(&str, u32, u32)] = &[
    ("HG00097", 10, 18),
    ("HG00099", 10, 10),
    ("HG00126", 14, 11),
    ("HG00128", 23, 23),
    ("HG00133", 27, 30),
    ("HG00140", 20, 16),
    ("HG00146", 21, 20),
    ("HG002", 24, 14),
    ("HG00232", 18, 22),
    ("HG00235", 18, 12),
    ("HG00253", 19, 22),
    ("HG00290", 11, 18),
    ("HG00320", 18, 21),
    ("HG00321", 15, 13),
    ("HG00323", 8, 19),
    ("HG00329", 15, 22),
    ("HG00344", 22, 14),
    ("HG00350", 23, 19),
    ("HG01167", 29, 24),
    ("HG01530", 19, 12),
    ("HG01784", 20, 18),
    ("HG02040", 15, 9),
    ("HG02155", 22, 27),
    ("HG02165", 11, 20),
    ("HG02178", 19, 23),
    ("HG02391", 28, 23),
    ("HG02392", 21, 25),
    ("HG02583", 17, 13),
    ("HG02976", 14, 18),
    ("HG03130", 16, 21),
    ("HG03139", 18, 15),
    ("HG03195", 17, 20),
    ("HG03209", 19, 17),
    ("HG03225", 15, 21),
    ("HG03270", 19, 15),
    ("HG03369", 20, 22),
    ("HG03470", 20, 18),
    ("HG03521", 20, 18),
    ("HG03583", 9, 19),
    ("HG03742", 20, 19),
    ("HG03784", 22, 12),
    ("HG03874", 21, 22),
    ("NA18505", 27, 18),
    ("NA18508", 20, 32),
    ("NA18522", 26, 10),
    ("NA18565", 24, 16),
    ("NA18570", 22, 13),
    ("NA18608", 19, 12),
    ("NA18620", 15, 15),
    ("NA18747", 21, 23),
    ("NA18879", 22, 15),
    ("NA18940", 20, 19),
    ("NA18943", 20, 27),
    ("NA18944", 22, 26),
    ("NA18945", 18, 24),
    ("NA18948", 9, 19),
    ("NA18952", 25, 30),
    ("NA18959", 25, 24),
    ("NA18960", 19, 22),
    ("NA18967", 26, 25),
    ("NA18970", 14, 23),
    ("NA18971", 25, 23),
    ("NA18974", 17, 14),
    ("NA18976", 14, 21),
    ("NA18982", 22, 13),
    ("NA18983", 23, 24),
    ("NA19036", 14, 22),
    ("NA19043", 1, 15),
    ("NA19087", 20, 25),
    ("NA19159", 22, 13),
    ("NA19185", 22, 14),
    ("NA19338", 20, 19),
    ("NA19391", 9, 15),
    ("NA19443", 20, 7),
    ("NA19468", 22, 10),
    ("NA19700", 17, 27),
    ("NA19776", 7, 25),
    ("NA19835", 19, 24),
    ("NA19909", 20, 13),
    ("NA20282", 21, 20),
    ("NA20346", 22, 22),
    ("NA20503", 22, 19),
    ("NA20752", 14, 19),
    ("NA20762", 32, 21),
    ("NA20799", 20, 11),
    ("NA20805", 14, 20),
    ("NA20806", 23, 27),
    ("NA20809", 16, 19),
    ("NA20827", 22, 19),
    ("NA20870", 28, 11),
    ("NA20905", 16, 23),
    ("NA21093", 17, 14),
    ("NA21102", 24, 19),
    ("NA21106", 11, 16),
    ("NA21110", 19, 24),
    ("NA21144", 17, 20),
];

/// `og dev evidence lpa-truth`: [`LPA_TRUTH`] as a table.
fn lpa_truth(w: &mut dyn Write) {
    let _ = writeln!(w, "sample\thap1\thap2\ttotal");
    for (s, a, b) in LPA_TRUTH {
        let _ = writeln!(w, "{s}\t{a}\t{b}\t{}", a + b);
    }
}

/// A number of a step 46 table: `.` (no count) gives `None`.
fn lpa_num(v: &str, what: &str, sample: &str, calls: &str) -> Result<Option<f64>, String> {
    if v == "." {
        return Ok(None);
    }
    v.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .map(Some)
        .ok_or_else(|| format!("{calls}: {sample}: {what} '{v}' is not a number or '.'"))
}

/// `og dev evidence lpa-bench CALLS.tsv OUT.tsv MIN`: each genome's
/// estimate and interval against its assembled count ([`LPA_TRUTH`]); one
/// row per genome to OUT, the table and the summary to `w`, and the gate:
/// the interval must hold the count in at least MIN of the genomes (a
/// genome with no count is not held).
fn lpa_bench(calls: &str, out: &str, min: &str, w: &mut dyn Write) -> Result<(), String> {
    let min: f64 = min
        .parse()
        .ok()
        .filter(|m: &f64| (0.0..=1.0).contains(m))
        .ok_or_else(|| format!("MIN '{min}' is not a share from 0 to 1"))?;
    let mut rows: Vec<[String; 4]> = Vec::new();
    let mut first = true;
    lines(calls, |line| {
        let line = std::str::from_utf8(line).map_err(|e| format!("{calls}: {e}"))?;
        let f: Vec<&str> = line.split('\t').collect();
        if std::mem::take(&mut first) {
            return if f == ["sample", "kiv2_copies", "ci95_low", "ci95_high"] {
                Ok(())
            } else {
                Err(format!(
                    "{calls}: the header is not sample, kiv2_copies, ci95_low, ci95_high"
                ))
            };
        }
        let [s, e, lo, hi] = f[..] else {
            return Err(format!("{calls}: a row has {} columns, not 4", f.len()));
        };
        rows.push([s, e, lo, hi].map(str::to_owned));
        Ok(())
    })?;
    if rows.is_empty() {
        return Err(format!("{calls}: no calls"));
    }
    let mut seen = BTreeSet::new();
    let mut text = String::from(
        "sample\thap1\thap2\tassembled\tkiv2_copies\tci95_low\tci95_high\tholds\tlog_ratio\n",
    );
    let _ = writeln!(
        w,
        "| Genome | Assembled (haplotypes) | Estimate | Interval | Holds |\n|---|---|---|---|---|"
    );
    let (mut held, mut ratios) = (0usize, Vec::new());
    for [s, e, lo, hi] in &rows {
        if !seen.insert(s.clone()) {
            return Err(format!("{calls}: {s} is there twice"));
        }
        let &(_, a, b) = LPA_TRUTH.iter().find(|t| t.0 == s).ok_or_else(|| {
            format!("{calls}: {s} has no assembled count (og dev evidence lpa-truth)")
        })?;
        let t = f64::from(a + b);
        let (est, l, h) = (
            lpa_num(e, "kiv2_copies", s, calls)?,
            lpa_num(lo, "ci95_low", s, calls)?,
            lpa_num(hi, "ci95_high", s, calls)?,
        );
        let (holds, ratio) = match (est, l, h) {
            (Some(est), Some(l), Some(h)) => {
                let r = ((est + 2.0) / (t + 2.0)).ln();
                ratios.push(r);
                (
                    if l <= t && t <= h { "yes" } else { "no" },
                    format!("{r:.4}"),
                )
            }
            _ => ("no_count", ".".to_owned()),
        };
        held += usize::from(holds == "yes");
        text += &format!(
            "{s}\t{a}\t{b}\t{}\t{e}\t{lo}\t{hi}\t{holds}\t{ratio}\n",
            a + b
        );
        let _ = writeln!(
            w,
            "| {s} | {} ({a} + {b}) | {e} | {lo} to {hi} | {holds} |",
            a + b
        );
    }
    publish(Path::new(out), text.as_bytes())?;
    let n = rows.len();
    let share = held as f64 / n as f64;
    let _ = writeln!(
        w,
        "\nThe interval holds the assembled count in {held} of {n} genomes ({:.1}%).",
        share * 100.0
    );
    if ratios.len() > 1 {
        let k = ratios.len() as f64;
        let mean = ratios.iter().sum::<f64>() / k;
        let sd = (ratios.iter().map(|r| (r - mean).powi(2)).sum::<f64>() / (k - 1.0)).sqrt();
        let _ = writeln!(
            w,
            "N + 2 against the assembled count: mean log ratio {mean:.4} (x{:.3}), standard deviation {sd:.4}, over {} genomes with a count.",
            mean.exp(),
            ratios.len()
        );
    }
    if share < min {
        return Err(format!(
            "lpa-bench gate: the interval holds the assembled count in {held} of {n} genomes ({share:.3}), under {min}"
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hg002_gvcf_keeps_truth_and_adds_only_valid_reference_blocks() {
        let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let inputs = repo.join("tests/parity/inputs/dev-evidence-hg002-gvcf");
        let temp = std::env::temp_dir().join(format!(
            "og-evidence-gvcf-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&temp).unwrap();
        let output = temp.join("out.vcf");
        let args = [
            "hg002-gvcf".to_owned(),
            inputs.join("truth.vcf.gz").to_str().unwrap().to_owned(),
            inputs
                .join("truth-past-end.bed")
                .to_str()
                .unwrap()
                .to_owned(),
            inputs.join("ref.fasta").to_str().unwrap().to_owned(),
            inputs
                .join("sites-past-end.tsv")
                .to_str()
                .unwrap()
                .to_owned(),
            output.to_str().unwrap().to_owned(),
        ];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&args, &mut out, &mut err), 0, "{err:?}");
        assert_eq!(
            out,
            b"gVCF: 4 GIAB records, 1 reference blocks at panel sites\n"
        );
        assert!(err.is_empty());
        let actual = fs::read(&output).unwrap();
        fs::remove_dir_all(&temp).unwrap();
        assert_eq!(
            actual,
            include_bytes!(
                "../../../../tests/parity/golden/dev-evidence-hg002-gvcf/past-the-end/out.vcf"
            )
        );
    }

    struct Case {
        dir: std::path::PathBuf,
        kind: &'static str,
    }

    impl Case {
        fn new(kind: &'static str, label: &str) -> Self {
            let dir = std::env::temp_dir().join(format!(
                "og-evidence-{kind}-{label}-{}-{:?}",
                std::process::id(),
                std::thread::current().id()
            ));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).unwrap();
            let src = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../tests/parity/inputs")
                .join(format!("dev-evidence-{kind}"));
            for e in fs::read_dir(src).unwrap() {
                let e = e.unwrap();
                fs::copy(e.path(), dir.join(e.file_name())).unwrap();
            }
            Self { dir, kind }
        }
        fn text(&self, name: &str) -> Vec<u8> {
            use std::io::Read;
            let mut bytes = Vec::new();
            open(self.dir.join(name).to_str().unwrap(), name.ends_with(".gz"))
                .unwrap()
                .read_to_end(&mut bytes)
                .unwrap();
            bytes
        }
        fn put(&self, name: &str, bytes: &[u8]) {
            if name.ends_with(".gz") {
                let mut gz =
                    flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                gz.write_all(bytes).unwrap();
                fs::write(self.dir.join(name), gz.finish().unwrap()).unwrap();
            } else {
                fs::write(self.dir.join(name), bytes).unwrap();
            }
        }
        fn args(&self) -> Vec<String> {
            let p = |n: &str| self.dir.join(n).to_str().unwrap().to_owned();
            if self.kind == "clashes" {
                vec![
                    "clashes".to_owned(),
                    p("raw.vcf.gz"),
                    p("split.vcf.gz"),
                    self.dir.to_str().unwrap().to_owned(),
                    p("out"),
                ]
            } else {
                vec![
                    "hg002-gvcf".to_owned(),
                    p("truth.vcf.gz"),
                    p("truth.bed"),
                    p("ref.fasta"),
                    p("sites.tsv"),
                    p("out"),
                ]
            }
        }
        fn run(&self) -> Result<(), String> {
            let (mut out, mut err) = (Vec::new(), Vec::new());
            match cli(&self.args(), &mut out, &mut err) {
                0 => Ok(()),
                1 => Err(String::from_utf8(err).unwrap()),
                code => panic!("unexpected CLI exit {code}: {err:?}"),
            }
        }
        fn fails_without_publication(&self) {
            fs::write(self.dir.join("out"), b"PREVIOUS OUTPUT\n").unwrap();
            assert!(self.run().is_err(), "{} must fail", self.dir.display());
            assert_eq!(
                fs::read(self.dir.join("out")).unwrap(),
                b"PREVIOUS OUTPUT\n"
            );
            let leftovers: Vec<_> = fs::read_dir(&self.dir)
                .unwrap()
                .filter_map(|e| {
                    let name = e.unwrap().file_name();
                    name.to_str()
                        .filter(|n| n.starts_with(".out."))
                        .map(str::to_owned)
                })
                .collect();
            assert!(leftovers.is_empty(), "{leftovers:?}");
        }
    }
    impl Drop for Case {
        fn drop(&mut self) {
            fs::remove_dir_all(&self.dir).unwrap();
        }
    }

    #[test]
    fn evidence_status_uses_checked_runner() {
        for kind in ["clashes", "hg002-gvcf"] {
            let c = Case::new(kind, "streams");
            crate::stream_tests::assert_status_errors(cli, &c.args(), kind == "hg002-gvcf");
        }
    }

    #[test]
    fn fai_offsets_reject_overflow_and_out_of_file_before_publication() {
        for (offset, bases, bytes, position) in [
            (18446744073709551598u64, 1, 2, 13),
            (1, 1, u64::MAX, 3),
            (u64::MAX, 1, 1, 1),
            (u64::MAX - 1, 50, 51, 3),
            (1000, 50, 51, 1),
        ] {
            let c = Case::new("hg002-gvcf", &format!("offset-{offset}-{position}"));
            c.put(
                "ref.fasta.fai",
                format!("chrA\t50\t{offset}\t{bases}\t{bytes}\n").as_bytes(),
            );
            c.put(
                "sites.tsv",
                format!("id\tchr\tpos\nx\tchrA\t{position}\n").as_bytes(),
            );
            c.put("truth.bed", b"chrA\t0\t50\n");
            c.put(
                "truth.vcf.gz",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n",
            );
            c.fails_without_publication();
            assert!(c.run().unwrap_err().contains(": invalid FASTA offset:"));
        }
    }

    #[test]
    fn late_vcf_headers_fail_before_publication() {
        for header in [b"##late=yes\n".as_slice(), b"#CHROM\tPOS\n"] {
            let c = Case::new("hg002-gvcf", &format!("late-{}", header.len()));
            c.put(
                "truth.vcf.gz",
                &[c.text("truth.vcf.gz"), header.to_vec()].concat(),
            );
            c.fails_without_publication();
            assert!(
                c.run()
                    .unwrap_err()
                    .contains(": VCF header after first data record")
            );
        }
    }

    #[test]
    fn empty_gzip_inputs_and_unused_zero_width_fai_rows_fail() {
        for (kind, name) in [
            ("clashes", "raw.vcf.gz"),
            ("clashes", "split.vcf.gz"),
            ("clashes", "chrA.tsv.gz"),
            ("hg002-gvcf", "truth.vcf.gz"),
        ] {
            let c = Case::new(kind, name);
            fs::write(c.dir.join(name), b"").unwrap();
            c.fails_without_publication();
            assert!(
                c.run()
                    .unwrap_err()
                    .contains(": wrong compression (expected gzip)")
            );
        }
        let c = Case::new("hg002-gvcf", "unused-row");
        c.put(
            "ref.fasta.fai",
            &[c.text("ref.fasta.fai"), b"chrUnused\t0\t0\t0\t0\n".to_vec()].concat(),
        );
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains(": a row has 0 bases per line")
        );
    }

    #[test]
    fn gzip_fasta_with_ascii_fname_is_refused_by_format_guard() {
        let c = Case::new("hg002-gvcf", "fname");
        let mut gz = flate2::GzBuilder::new()
            .filename(vec![b'A'; 200])
            .write(Vec::new(), flate2::Compression::default());
        gz.write_all(&c.text("ref.fasta")).unwrap();
        fs::write(c.dir.join("ref.fasta"), gz.finish().unwrap()).unwrap();
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains(": wrong compression (expected plain)")
        );
    }

    #[test]
    fn non_writable_parents_preserve_evidence_destinations() {
        for kind in ["clashes", "hg002-gvcf"] {
            let c = Case::new(kind, "parent-mode");
            fs::write(c.dir.join("out"), b"PREVIOUS OUTPUT\n").unwrap();
            fs::set_permissions(&c.dir, fs::Permissions::from_mode(0o555)).unwrap();
            let result = c.run();
            fs::set_permissions(&c.dir, fs::Permissions::from_mode(0o755)).unwrap();
            assert!(
                result
                    .unwrap_err()
                    .contains(": parent directory is not writable")
            );
            assert_eq!(fs::read(c.dir.join("out")).unwrap(), b"PREVIOUS OUTPUT\n");
        }
    }

    #[test]
    fn selected_truncated_clash_records_fail() {
        for name in ["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"] {
            let c = Case::new("clashes", name);
            c.put(
                name,
                if name == "chrA.tsv.gz" {
                    b"chrA"
                } else {
                    b"chrA\t3\n"
                },
            );
            c.fails_without_publication();
        }
    }

    #[test]
    fn missing_panel_header_and_blank_bed_fail() {
        for name in ["sites.tsv", "truth.bed"] {
            let c = Case::new("hg002-gvcf", name);
            let bytes = if name == "sites.tsv" {
                vec![]
            } else {
                [c.text(name), b"\n".to_vec()].concat()
            };
            c.put(name, &bytes);
            c.fails_without_publication();
        }
    }

    #[test]
    fn every_evidence_text_input_rejects_invalid_utf8() {
        for (kind, names) in [
            ("clashes", vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"]),
            (
                "hg002-gvcf",
                vec!["truth.vcf.gz", "truth.bed", "ref.fasta.fai", "sites.tsv"],
            ),
        ] {
            for name in names {
                let c = Case::new(kind, name);
                // Invalid bytes in a header or filtered-out record must still fail.
                let mut bytes = c.text(name);
                bytes.extend_from_slice(b"#ignored\xff\n");
                c.put(name, &bytes);
                c.fails_without_publication();
            }
        }
    }

    #[test]
    fn every_evidence_text_input_has_universal_newlines() {
        for (kind, names) in [
            (
                "clashes",
                vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz", "chrB.tsv.gz"],
            ),
            (
                "hg002-gvcf",
                vec!["truth.vcf.gz", "truth.bed", "ref.fasta.fai", "sites.tsv"],
            ),
        ] {
            for name in names {
                for ending in [b"\r".as_slice(), b"\r\n".as_slice()] {
                    let c = Case::new(kind, &format!("{name}-{}", ending.len()));
                    c.run().unwrap();
                    let expected = fs::read(c.dir.join("out")).unwrap();
                    let bytes = c
                        .text(name)
                        .split(|b| *b == b'\n')
                        .collect::<Vec<_>>()
                        .join(ending);
                    c.put(name, &bytes);
                    c.run().unwrap();
                    assert_eq!(
                        fs::read(c.dir.join("out")).unwrap(),
                        expected,
                        "{kind}/{name}/{ending:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn failed_gvcf_inputs_preserve_existing_output() {
        for name in ["truth.vcf.gz", "sites.tsv"] {
            for fault in ["missing", "directory", "malformed", "truncated"] {
                let c = Case::new("hg002-gvcf", &format!("{name}-{fault}"));
                let path = c.dir.join(name);
                match fault {
                    "missing" => fs::remove_file(path).unwrap(),
                    "directory" => {
                        fs::remove_file(&path).unwrap();
                        fs::create_dir(path).unwrap();
                    }
                    "malformed" => {
                        let mut bytes = c.text(name);
                        bytes.extend_from_slice(b"bad\n");
                        c.put(name, &bytes);
                    }
                    _ if name.ends_with(".gz") => {
                        let mut bytes = fs::read(&path).unwrap();
                        bytes.truncate(bytes.len() - 5);
                        fs::write(path, bytes).unwrap();
                    }
                    _ => c.put(name, b"header\nbad\n"),
                }
                c.fails_without_publication();
            }
        }
    }

    #[test]
    fn explicit_compression_is_required_at_every_input() {
        for (kind, names) in [
            ("clashes", vec!["raw.vcf.gz", "split.vcf.gz", "chrA.tsv.gz"]),
            (
                "hg002-gvcf",
                vec![
                    "truth.vcf.gz",
                    "truth.bed",
                    "ref.fasta.fai",
                    "ref.fasta",
                    "sites.tsv",
                ],
            ),
        ] {
            for name in names {
                let c = Case::new(kind, &format!("compression-{name}"));
                let bytes = c.text(name);
                let wrong = if name.ends_with(".gz") {
                    bytes
                } else {
                    let mut gz =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                    gz.write_all(&bytes).unwrap();
                    gz.finish().unwrap()
                };
                fs::write(c.dir.join(name), wrong).unwrap();
                c.fails_without_publication();
                assert!(
                    c.run()
                        .unwrap_err()
                        .contains(": wrong compression (expected "),
                    "{name}"
                );
            }
        }
    }

    #[test]
    fn bed_rejects_python_whitespace_inside_fields_and_as_separators() {
        for ch in [
            '\u{2028}', '\u{85}', '\u{b}', '\u{a0}', '\u{1c}', '\u{1d}', '\u{1e}', '\u{1f}',
        ] {
            for embedded in [true, false] {
                let c = Case::new("hg002-gvcf", &format!("space-{}-{embedded}", ch as u32));
                let text = String::from_utf8(c.text("truth.bed")).unwrap();
                let text = if embedded {
                    text.replacen("chrA", &format!("chr{ch}A"), 1)
                } else {
                    text.replace('\t', &ch.to_string())
                };
                c.put("truth.bed", text.as_bytes());
                c.fails_without_publication();
                assert!(c.run().unwrap_err().contains("unsupported whitespace"));
            }
        }
    }

    #[test]
    fn publication_preserves_permissions_and_follows_symlinks() {
        use std::os::unix::fs::{PermissionsExt, symlink};
        let c = Case::new("clashes", "publication");
        let target = c.dir.join("target");
        let link = c.dir.join("link");
        fs::write(&target, b"old").unwrap();
        fs::set_permissions(&target, fs::Permissions::from_mode(0o600)).unwrap();
        symlink("target", &link).unwrap();
        publish(&link, b"new").unwrap();
        assert!(
            fs::symlink_metadata(&link)
                .unwrap()
                .file_type()
                .is_symlink()
        );
        assert_eq!(fs::read(&target).unwrap(), b"new");
        assert_eq!(
            fs::metadata(&target).unwrap().permissions().mode() & 0o777,
            0o600
        );
        fs::set_permissions(&target, fs::Permissions::from_mode(0o4600)).unwrap();
        publish(&link, b"new").unwrap();
        assert_eq!(
            fs::metadata(&target).unwrap().permissions().mode() & 0o7777,
            0o4600
        );
        fs::set_permissions(&target, fs::Permissions::from_mode(0o444)).unwrap();
        assert!(publish(&link, b"bad").unwrap_err().contains("read-only"));
        assert_eq!(fs::read(&target).unwrap(), b"new");
        let dir_link = c.dir.join("dir-link");
        symlink(&c.dir, &dir_link).unwrap();
        for path in [&c.dir, &dir_link] {
            assert!(
                publish(path, b"bad")
                    .unwrap_err()
                    .contains("not a regular file")
            );
        }
    }

    #[test]
    fn approved_strict_evidence_shapes_fail_with_stable_errors() {
        for value in ["3_0", "٣", "-3", "18446744073709551616"] {
            let c = Case::new("hg002-gvcf", value);
            c.put(
                "truth.vcf.gz",
                format!("chrA\t{value}\t.\tA\tC\n").as_bytes(),
            );
            c.fails_without_publication();
            assert!(c.run().unwrap_err().contains("not a number"));
        }
        let c = Case::new("hg002-gvcf", "short-vcf");
        c.put("truth.vcf.gz", b"chrA\t3\t.\tA\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("fewer than 5 columns"));
        let c = Case::new("hg002-gvcf", "blank-fai");
        c.put("ref.fasta.fai", b"\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("fewer than 5 columns"));
        let c = Case::new("clashes", "newline-alt");
        c.put("raw.vcf.gz", b"chrA\t3\t.\tA\tC\nchrA\t3\t.\tAA\tA\n");
        c.fails_without_publication();
        assert!(c.run().unwrap_err().contains("VCF columns"));
    }

    #[test]
    fn approved_record_limit_and_final_lf_are_pinned() {
        let c = Case::new("clashes", "record-limit");
        c.put("raw.vcf.gz", &vec![b'#'; (16 << 20) + 1]);
        c.fails_without_publication();
        assert!(
            c.run()
                .unwrap_err()
                .contains("record exceeds 16777216 bytes")
        );
        let c = Case::new("hg002-gvcf", "final-lf");
        c.run().unwrap();
        let expected = fs::read(c.dir.join("out")).unwrap();
        let mut truth = c.text("truth.vcf.gz");
        assert_eq!(truth.pop(), Some(b'\n'));
        c.put("truth.vcf.gz", &truth);
        c.run().unwrap();
        let result = fs::read(c.dir.join("out")).unwrap();
        assert_eq!(result, expected);
        assert_eq!(result.last(), Some(&b'\n'));
    }

    #[test]
    fn spans_merge_and_answer_inside() {
        let m = merge(vec![(10, 12), (5, 6), (11, 15), (15, 16)]);
        assert_eq!(m, [(5, 6), (10, 16)]);
        assert!(
            inside(&m, 5) && !inside(&m, 6) && inside(&m, 15) && !inside(&m, 16) && !inside(&m, 4)
        );
    }

    const YTREE: &str = r#"{"id": "", "snps": "", "children": [
        {"id": "A-a1", "snps": "a1, a2/a2b", "children": [
            {"id": "A-a11", "snps": "a11, dup2"},
            {"id": "A-a21", "snps": "a21", "children": [{"id": "A-a2x", "snps": "a2x, dup2"}]}]},
        {"id": "B-b1", "snps": "b1", "children": [
            {"id": "B-b11", "snps": "b11"},
            {"id": "B-b21", "snps": "b21, dup"}]},
        {"id": "C-c1", "snps": "dup"}]}"#;

    struct YCase(PathBuf);
    impl YCase {
        fn new(name: &str, calls: &str) -> Self {
            let d = std::env::temp_dir().join(format!("og-ybench-{}-{name}", std::process::id()));
            let _ = fs::remove_dir_all(&d);
            fs::create_dir_all(&d).unwrap();
            fs::write(d.join("tree.json"), YTREE).unwrap();
            fs::write(d.join("calls.tsv"), calls).unwrap();
            YCase(d)
        }
        fn run(&self, min: &str) -> (u8, String, String) {
            let p = |n: &str| self.0.join(n).to_str().unwrap().to_owned();
            let args: Vec<String> = vec![
                "y-bench".into(),
                p("tree.json"),
                p("calls.tsv"),
                p("out.tsv"),
                min.into(),
            ];
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let code = cli(&args, &mut out, &mut err);
            (
                code,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        }
        fn out(&self) -> String {
            fs::read_to_string(self.0.join("out.tsv")).unwrap_or_default()
        }
    }
    impl Drop for YCase {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    const YHEAD: &str = "sample\tpublished\ttool\tcall\n";

    #[test]
    fn y_bench_classifies_every_result() {
        let calls = format!(
            "{YHEAD}m1\tA2-a21\tt\tA-a21\nm2\tA2-a21\tt\tA-a2x\nm3\tA2-a21\tt\tA-a1\nm4\tA2-a21\tt\tA-a11\n\
             m5\tA2-a21\tt\tB-b11\nm6\tA2-a21\tt\tNA\nm7\tA2-a21\tt\tZ-zz\nm8\tA2-a21\tt\tB-dup\n"
        );
        let c = YCase::new("classes", &calls);
        let (code, table, err) = c.run("0");
        assert_eq!(code, 0, "{err}");
        let got: Vec<String> = c
            .out()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                format!("{}:{}:{}:{}", f[0], f[5], f[6], f[7])
            })
            .collect();
        assert_eq!(
            got,
            [
                "m1:A-a21:exact:+0",
                "m2:A-a2x:below:+1",
                "m3:A-a1:ancestor:-1",
                "m4:A-a11:sibling:+0",
                "m5:B-b11:wrong:+0",
                "m6:.:no_call:.",
                "m7:.:unknown_name:.",
                "m8:.:unknown_name:.",
            ]
        );
        assert!(
            table.contains("| t | 8 | 1 | 1 | 1 | 1 | 1 | 1 | 2 | 2 of 8 (25.0%) |"),
            "{table}"
        );
    }

    #[test]
    fn y_bench_reads_names_as_the_tools_and_the_paper_write_them() {
        // Yleaf's marks, a published clade name that is not the tree's id
        // (found by its SNP), an alias after a slash, and a branch renamed
        // since the tool's tree (found by the SNP after the dash).
        let calls = format!(
            "{YHEAD}m1\tA1-a2b\tyleaf\tA-a1*(xA-a11)\nm2\tA2b-a21\tog\tA-a21\nm3\tB2-b21\tog\tOld-b21\n"
        );
        let c = YCase::new("names", &calls);
        let (code, table, err) = c.run("1");
        assert_eq!(code, 0, "{err}{table}");
        assert!(
            c.out()
                .contains("m1\tA1-a2b\tyleaf\tA-a1*(xA-a11)\tA-a1\tA-a1\texact\t+0\n")
        );
        assert!(
            c.out()
                .contains("m3\tB2-b21\tog\tOld-b21\tB-b21\tB-b21\texact\t+0\n")
        );
        // A SNP on two branches is settled by the clade letter alone.
        let c = YCase::new("letter", &format!("{YHEAD}m1\tC1-dup\tog\tC-c1\n"));
        assert_eq!(c.run("1").0, 0);
        assert!(c.out().contains("\tC-c1\tC-c1\texact\t"));
        // A published SNP on no branch, or on two the letter does not
        // settle, is refused: it is the truth.
        for bad in ["X-nope", "D-dup", "A2-dup2"] {
            let c = YCase::new("truth", &format!("{YHEAD}m1\t{bad}\tog\tA-a1\n"));
            let (code, _, err) = c.run("0");
            assert_eq!(code, 1);
            assert!(err.contains("published call"), "{err}");
            assert!(c.out().is_empty());
        }
    }

    #[test]
    fn y_bench_gate_and_its_red_control() {
        let men = [
            ("m1", "A2-a21"),
            ("m2", "A1-a11"),
            ("m3", "B1-b11"),
            ("m4", "B2-b21"),
        ];
        let calls = ["A-a21", "A-a11", "B-b11", "B-b21"];
        let table = |rotate: usize| {
            let mut t = YHEAD.to_owned();
            for (i, (m, p)) in men.iter().enumerate() {
                t += &format!("{m}\t{p}\tog\t{}\n", calls[(i + rotate) % calls.len()]);
            }
            t
        };
        let c = YCase::new("gate", &table(0));
        let (code, out, err) = c.run("1");
        assert_eq!(code, 0, "{err}{out}");
        assert!(out.contains("4 of 4 (100.0%)"), "{out}");
        // Red control: the same calls given to the wrong men.
        let c = YCase::new("rotated", &table(2));
        let (code, out, err) = c.run("0.5");
        assert_eq!(code, 1, "{out}");
        assert!(
            err.contains("y-bench gate: under 0.5") && err.contains("og 0.000"),
            "{err}"
        );
        assert_eq!(
            c.out().matches("\twrong\t").count(),
            4,
            "the rows are written before the gate fails"
        );
    }

    #[test]
    fn y_bench_refuses_bad_input() {
        for (name, calls, min, want) in [
            ("header", "sample\tpublished\ttool\n", "0", "the header"),
            (
                "columns",
                &*format!("{YHEAD}m1\tA-a1\tog\n"),
                "0",
                "columns, not 4",
            ),
            (
                "twice",
                &*format!("{YHEAD}m1\tA-a1\tog\tA-a1\nm1\tA-a1\tog\tA-a1\n"),
                "0",
                "two calls",
            ),
            ("empty", YHEAD, "0", "no calls"),
            (
                "min",
                &*format!("{YHEAD}m1\tA-a1\tog\tA-a1\n"),
                "1.5",
                "not a share",
            ),
        ] {
            let c = YCase::new(name, calls);
            let (code, _, err) = c.run(min);
            assert_eq!(code, 1, "{name}");
            assert!(err.contains(want), "{name}: {err}");
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&["y-bench".into(), "x".into()], &mut out, &mut err), 2);
    }

    /// A scratch folder with CALLS for `lpa-bench`.
    struct LpaCase(PathBuf);
    impl LpaCase {
        fn new(name: &str, calls: &str) -> Self {
            let d = std::env::temp_dir().join(format!("og-lpabench-{}-{name}", std::process::id()));
            let _ = fs::remove_dir_all(&d);
            fs::create_dir_all(&d).unwrap();
            fs::write(d.join("calls.tsv"), calls).unwrap();
            LpaCase(d)
        }
        fn run(&self, min: &str) -> (u8, String, String) {
            let p = |n: &str| self.0.join(n).to_str().unwrap().to_owned();
            let args: Vec<String> =
                vec!["lpa-bench".into(), p("calls.tsv"), p("out.tsv"), min.into()];
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let code = cli(&args, &mut out, &mut err);
            (
                code,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        }
        fn out(&self) -> String {
            fs::read_to_string(self.0.join("out.tsv")).unwrap_or_default()
        }
    }
    impl Drop for LpaCase {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    const LHEAD: &str = "sample\tkiv2_copies\tci95_low\tci95_high\n";

    #[test]
    fn lpa_truth_lists_each_genome_once_with_hg002_from_its_q100_assembly() {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&["lpa-truth".into()], &mut out, &mut err), 0);
        let out = String::from_utf8(out).unwrap();
        let mut rows = out.lines();
        assert_eq!(rows.next(), Some("sample\thap1\thap2\ttotal"));
        assert_eq!(rows.count(), LPA_TRUTH.len());
        assert!(
            LPA_TRUTH.len() >= 20,
            "the benchmark needs 20 genomes or more"
        );
        assert!(out.contains("\nHG002\t24\t14\t38\n"), "{out}");
        let names: BTreeSet<&str> = LPA_TRUTH.iter().map(|t| t.0).collect();
        assert_eq!(names.len(), LPA_TRUTH.len(), "a genome is listed twice");
        assert!(
            LPA_TRUTH
                .iter()
                .all(|t| t.1 >= 1 && t.2 >= 1 && t.1 <= 60 && t.2 <= 60)
        );
        assert_eq!(
            cli(
                &["lpa-truth".into(), "x".into()],
                &mut Vec::new(),
                &mut Vec::new()
            ),
            2
        );
    }

    #[test]
    fn lpa_bench_gate_and_its_red_control() {
        // HG002 38, HG00097 28 (10 + 18), HG00099 20 (10 + 10).
        let calls = [("HG002", 40.1), ("HG00097", 30.4), ("HG00099", 21.9)];
        let table = |rotate: usize| {
            let mut t = LHEAD.to_owned();
            for (i, (s, _)) in calls.iter().enumerate() {
                let e = calls[(i + rotate) % calls.len()].1;
                t += &format!("{s}\t{e:.1}\t{:.1}\t{:.1}\n", e * 0.9, e * 1.1);
            }
            t
        };
        let c = LpaCase::new("gate", &table(0));
        let (code, out, err) = c.run("1");
        assert_eq!(code, 0, "{err}{out}");
        assert!(
            out.contains("| HG002 | 38 (24 + 14) | 40.1 | 36.1 to 44.1 | yes |"),
            "{out}"
        );
        assert!(
            out.contains("holds the assembled count in 3 of 3 genomes (100.0%)"),
            "{out}"
        );
        assert!(out.contains("over 3 genomes with a count"), "{out}");
        assert!(c.out().starts_with(
            "sample\thap1\thap2\tassembled\tkiv2_copies\tci95_low\tci95_high\tholds\tlog_ratio\nHG002\t24\t14\t38\t40.1\t36.1\t44.1\tyes\t0.0512\n"
        ), "{}", c.out());
        // Red control: each genome gets another genome's estimate.
        let c = LpaCase::new("rotated", &table(1));
        let (code, _, err) = c.run("0.5");
        assert_eq!(code, 1);
        assert!(
            err.contains("lpa-bench gate: the interval holds the assembled count in 0 of 3 genomes (0.000), under 0.5"),
            "{err}"
        );
        assert_eq!(
            c.out().matches("\tno\t").count(),
            3,
            "the rows are written before the gate fails"
        );
        // A genome with no count is not held.
        let c = LpaCase::new(
            "nocount",
            &format!("{LHEAD}HG002\t.\t.\t.\nHG00097\t30.4\t27.4\t33.4\n"),
        );
        let (code, out, err) = c.run("0.6");
        assert_eq!(code, 1, "{out}");
        assert!(err.contains("in 1 of 2 genomes"), "{err}");
        assert!(
            c.out()
                .contains("HG002\t24\t14\t38\t.\t.\t.\tno_count\t.\n"),
            "{}",
            c.out()
        );
    }

    #[test]
    fn lpa_bench_refuses_bad_input() {
        for (name, calls, min, want) in [
            ("header", "sample\tkiv2_copies\n", "0", "the header"),
            (
                "columns",
                &*format!("{LHEAD}HG002\t40\t36\n"),
                "0",
                "columns, not 4",
            ),
            (
                "twice",
                &*format!("{LHEAD}HG002\t40\t36\t44\nHG002\t40\t36\t44\n"),
                "0",
                "HG002 is there twice",
            ),
            (
                "unknown",
                &*format!("{LHEAD}NA00000\t40\t36\t44\n"),
                "0",
                "no assembled count",
            ),
            (
                "number",
                &*format!("{LHEAD}HG002\tforty\t36\t44\n"),
                "0",
                "kiv2_copies 'forty'",
            ),
            ("empty", LHEAD, "0", "no calls"),
            (
                "min",
                &*format!("{LHEAD}HG002\t40\t36\t44\n"),
                "1.5",
                "not a share",
            ),
        ] {
            let c = LpaCase::new(name, calls);
            let (code, _, err) = c.run(min);
            assert_eq!(code, 1, "{name}");
            assert!(err.contains(want), "{name}: {err}");
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(
            cli(&["lpa-bench".into(), "x".into()], &mut out, &mut err),
            2
        );
    }
}
