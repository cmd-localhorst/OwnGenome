//! `og setup check [SAMPLE]`: scripts/validate-setup.sh, run by og.
//!
//! It checks what a run needs before it starts, in validate-setup.sh's five
//! sections and with its words: the system (bash, the container engine and
//! its memory, wget or curl, CPUs, RAM, free disk, the architecture), the
//! environment (GENOME_DIR), the reference data, the images of versions.env
//! with their pinned tags, og's own binaries, and with SAMPLE the sample's
//! reads, BAM or VCF. Every line keeps validate-setup.sh's text and its
//! `[OK]`/`[WARN]`/`[FAIL]`/`[INFO]` form, and the exit status is its:
//! 0 with no `[FAIL]`, 1 for a failure or invalid configuration, 2 for a sample
//! name or reference the scripts refuse, or for `OG_SETUP=bash`.
//! run-all.sh, CI and the tests read them.
//!
//! The paths an installer writes come from the component table
//! ([`crate::components`]) that `og setup install` installs from: each
//! check of an installed file asks for it by its row and template
//! ([`Check::table`]), so a row that moves a file moves its check. A path of
//! the table no check reads is listed with the reason, in [`NOT_CHECKED`]
//! or, for a flag og runs, in the `unchecked` of its module's
//! [`crate::install::Ported`] row; a test fails on a path that is in none.
//!
//! The sample checks run samtools and bcftools in their images, as
//! validate-setup.sh does (scripts/lib/common.sh `run_in`). Every engine
//! call is the shell's, with the same arguments and in the same order, so a
//! fake engine logs the same lines for both. The memory probe calls `docker`
//! by name, as validate-setup.sh does.

use crate::child;
use crate::components;
use crate::engine::{Place, RunIn};
use crate::fetch::{self, Ctx};
use crate::images::{self, Engine};
use crate::install::keep::{dirname, exists, is_file};
use crate::install::{Vars, command_v, is_executable, nonempty, sha256};
use std::cell::RefCell;
use std::collections::BTreeSet;
use std::ffi::OsStr;
use std::io::{self, IsTerminal, Read, Write};
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::MetadataExt;
use std::os::unix::process::ExitStatusExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{SystemTime, UNIX_EPOCH};

/// The paths of the component table no check reads, each with the reason:
/// (component key, installed template, why). Every other installed path of
/// [`components::TABLE`] is read by a check through [`Check::table`]; a test
/// fails on a path that is in neither, so a new row needs a check or a line
/// here. These are rows bash still installs: a flag og runs lists its own
/// in its module's [`Ported`] `unchecked`, so porting it edits no line of
/// this file.
///
/// [`Ported`]: crate::install::Ported
pub const NOT_CHECKED: &[(&str, &str, &str)] = &[
    (
        "parascopy-data",
        "reference/parascopy-${PARASCOPY_DATA_VERSION}/models_GRCh38_1KGP/EUR/SMN1.gz",
        "validate-setup.sh checks the homology table only; the models come with it",
    ),
    (
        "ancestry-fine-panel",
        "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/panel/DONE",
        "model/DONE, which is checked, is written after it: a finished model means a finished panel",
    ),
    (
        "yleaf-data",
        "reference/yleaf-${YLEAF_DATA_VERSION}/data/hg_prediction_tables/tree.json",
        "validate-setup.sh reads Yleaf's data only through new_positions.txt, to check its image",
    ),
    (
        "ancient-panel",
        "reference/ancient/aadr_${AADR_VERSION}/DONE",
        "opt-in data validate-setup.sh has no line for; main.nf checks this DONE before step 44",
    ),
    (
        "masked-reference",
        "{ref_stem}_maskedGRC.fasta",
        "a run reads it only as REF_FASTA, which the reference checks read by that name",
    ),
    (
        "masked-reference",
        "{ref_stem}_maskedGRC.fasta.fai",
        "read as REF_FASTA's .fai when REF_FASTA names the masked reference",
    ),
    (
        "masked-reference",
        "{ref_stem}_maskedGRC.dict",
        "read as REF_FASTA's .dict when REF_FASTA names the masked reference",
    ),
    (
        "exomiser-data",
        "reference/exomiser-${EXOMISER_DATA_VERSION}/${EXOMISER_DATA_VERSION}_hg38",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "exomiser-data",
        "reference/exomiser-${EXOMISER_DATA_VERSION}/${EXOMISER_DATA_VERSION}_phenotype",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "strchive-data",
        "reference/strchive-${STRCHIVE_VERSION}/catalog.json",
        "validate-setup.sh has no line for the repeat catalog; a full setup builds it and notes it when missing",
    ),
    (
        "strchive-data",
        "reference/strchive-${STRCHIVE_VERSION}/str_ranges.tsv",
        "as catalog.json",
    ),
    (
        "strchive-data",
        "reference/strchive-${STRCHIVE_VERSION}/catalog.stamp",
        "as catalog.json",
    ),
    (
        "megane-kmers",
        "reference/megane/{ref_name}.mk",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "megane-kmers",
        "reference/megane/{ref_name}.mi",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "mocha-data",
        "reference/mocha-${MOCHA_PANEL_VERSION}/DONE",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "locityper-data",
        "reference/locityper-${LOCITYPER_PANEL_VERSION}/DONE",
        "opt-in data validate-setup.sh has no line for; main.nf checks this DONE before step 53",
    ),
    (
        "locityper-data",
        "reference/locityper-${LOCITYPER_PANEL_VERSION}/counts.jf",
        "as DONE",
    ),
    (
        "locityper-data",
        "reference/locityper-${LOCITYPER_PANEL_VERSION}/loci.bed",
        "as DONE",
    ),
    (
        "locityper-data",
        "reference/locityper-${LOCITYPER_PANEL_VERSION}/db",
        "as DONE",
    ),
    (
        "bwa-index",
        "{ref}.amb",
        "opt-in index validate-setup.sh has no line for",
    ),
    ("bwa-index", "{ref}.ann", "as {ref}.amb"),
    ("bwa-index", "{ref}.bwt", "as {ref}.amb"),
    ("bwa-index", "{ref}.pac", "as {ref}.amb"),
    ("bwa-index", "{ref}.sa", "as {ref}.amb"),
    (
        "pypgx-data",
        "reference/pypgx-bundle",
        "opt-in data validate-setup.sh has no line for",
    ),
    (
        "archaic",
        "reference/archaic/${ARCHAIC_DATA_VERSION}/DONE",
        "opt-in data validate-setup.sh has no line for; main.nf checks this DONE before step 43",
    ),
];

/// common.sh's DATA_FILES, in its order (a test ties the two).
pub const DATA_FILES: [&str; 5] = [
    "delly_exclude",
    "cytoband",
    "hla_dat",
    "gencode_genes",
    "gencode_exons",
];

/// The colour codes of validate-setup.sh: tput's, only when stdout is a
/// terminal with 8 colours or more.
#[derive(Debug, Clone, Default)]
pub struct Colors {
    pub green: String,
    pub yellow: String,
    pub red: String,
    pub bold: String,
    pub reset: String,
}

impl Colors {
    /// `[ -t 1 ] && command -v tput && [ "$(tput colors)" -ge 8 ]`.
    pub fn for_stdout() -> Colors {
        if !std::io::stdout().is_terminal() || !command_v("tput") {
            return Colors::default();
        }
        let tput = |a: &[&str]| -> (bool, String) { capture("tput", a) };
        let (ok, n) = tput(&["colors"]);
        let n = if ok { n } else { or_zero(n) };
        if test_int(&n).is_none_or(|n| n < 8) {
            return Colors::default();
        }
        Colors {
            green: tput(&["setaf", "2"]).1,
            yellow: tput(&["setaf", "3"]).1,
            red: tput(&["setaf", "1"]).1,
            bold: tput(&["bold"]).1,
            reset: tput(&["sgr0"]).1,
        }
    }
}

/// The report: validate-setup.sh's pass, warn, fail, info and header lines,
/// and its two counters.
pub struct Report<'a> {
    out: &'a mut dyn Write,
    pub c: Colors,
    pub failures: u32,
    pub warnings: u32,
}

impl<'a> Report<'a> {
    pub fn new(out: &'a mut dyn Write, c: Colors) -> Report<'a> {
        Report {
            out,
            c,
            failures: 0,
            warnings: 0,
        }
    }

    /// `echo "LINE"`.
    pub fn say(&mut self, line: &str) {
        let _ = writeln!(self.out, "{line}");
    }

    pub fn pass(&mut self, m: &str) {
        let l = format!("  {}[OK]{}    {m}", self.c.green, self.c.reset);
        self.say(&l);
    }

    pub fn pass_bytes(&mut self, prefix: &str, tail: &[u8]) {
        let _ = write!(
            self.out,
            "  {}[OK]{}    {prefix}",
            self.c.green, self.c.reset
        );
        let _ = self.out.write_all(tail);
        let _ = self.out.write_all(b"\n");
    }

    pub fn warn(&mut self, m: &str) {
        let l = format!("  {}[WARN]{}  {m}", self.c.yellow, self.c.reset);
        self.say(&l);
        self.warnings += 1;
    }

    pub fn warn_bytes(&mut self, prefix: &str, tail: &[u8]) {
        let _ = write!(
            self.out,
            "  {}[WARN]{}  {prefix}",
            self.c.yellow, self.c.reset
        );
        let _ = self.out.write_all(tail);
        let _ = self.out.write_all(b"\n");
        self.warnings += 1;
    }

    pub fn fail(&mut self, m: &str) {
        let l = format!("  {}[FAIL]{}  {m}", self.c.red, self.c.reset);
        self.say(&l);
        self.failures += 1;
    }

    pub fn info(&mut self, m: &str) {
        let l = format!("  {}[INFO]{}  {m}", self.c.bold, self.c.reset);
        self.say(&l);
    }

    pub fn header(&mut self, t: &str) {
        self.say("");
        let l = format!("{}=== {t} ==={}", self.c.bold, self.c.reset);
        self.say(&l);
    }

    pub fn flush(&mut self) {
        let _ = self.out.flush();
    }
}

/// What check_bam_reference found of the BAM's @SQ M5s (BAM_M5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum M5 {
    /// Every @SQ line has an M5 and each is REF_DICT's.
    Match,
    /// One differs.
    Differ,
    /// Anything else.
    Unknown,
}

struct ReferenceIndex {
    fai: Vec<u8>,
    dictionary: Option<Vec<u8>>,
}

enum CheckError {
    Configuration(String),
    Stop(u8),
}

impl From<String> for CheckError {
    fn from(message: String) -> Self {
        Self::Configuration(message)
    }
}

/// Everything one check reads: the checkout, the environment as common.sh
/// leaves it, and versions.env.
pub struct Check {
    pub root: PathBuf,
    pub vars: Vars,
    pub ctx: Ctx,
    pub engine: Engine,
    /// GENOME_DIR without its trailing slash; "" when unset.
    pub genome: String,
    pub sample: String,
    pub ref_fasta: String,
    pub ref_dict: String,
    pub ref_fasta_c: String,
    cwd: String,
    pipeline_images: Vec<String>,
    /// The (component, template) pairs a check asked the table for.
    pub seen: RefCell<BTreeSet<(String, String)>>,
}

/// `[ -d P ]`.
fn is_dir(p: &str) -> bool {
    std::fs::metadata(p).is_ok_and(|m| m.is_dir())
}

/// `[ -s P ]`.
fn s(p: &str) -> bool {
    nonempty(Path::new(p))
}

fn mtime_path(p: &Path) -> Option<SystemTime> {
    std::fs::metadata(p).ok().and_then(|m| m.modified().ok())
}

fn mtime(p: &str) -> Option<SystemTime> {
    mtime_path(Path::new(p))
}

fn older_path(a: &Path, b: &Path) -> bool {
    match (mtime_path(a), mtime_path(b)) {
        (Some(x), Some(y)) => x < y,
        (None, Some(_)) => true,
        _ => false,
    }
}

/// `[ A -ot B ]`: A is older than B, or B exists and A does not.
pub fn older(a: &str, b: &str) -> bool {
    older_path(Path::new(a), Path::new(b))
}

/// `[ A -nt B ]`: A is newer than B, or A exists and B does not.
pub fn newer(a: &str, b: &str) -> bool {
    match (mtime(a), mtime(b)) {
        (Some(x), Some(y)) => x > y,
        (Some(_), None) => true,
        _ => false,
    }
}

/// The lines of TEXT as awk and grep read them: a last line without its
/// newline counts, the empty string after a final newline does not.
pub fn lines(text: &str) -> Vec<&str> {
    if text.is_empty() {
        return vec![];
    }
    let t = text.strip_suffix('\n').unwrap_or(text);
    t.split('\n').collect()
}

/// `$(cat FILE 2>/dev/null)`: the content without its trailing newlines,
/// "" when it cannot be read.
fn cat(p: &str) -> String {
    std::fs::read(p)
        .map(|b| {
            String::from_utf8_lossy(&b)
                .trim_end_matches('\n')
                .to_owned()
        })
        .unwrap_or_default()
}

fn read_text(p: &str) -> String {
    std::fs::read(p)
        .map(|b| String::from_utf8_lossy(&b).into_owned())
        .unwrap_or_default()
}

/// `[ "$X" -gt 0 ]` and friends read X as bash's test does: blanks around
/// an optional sign and decimal digits.
pub fn test_int(x: &str) -> Option<i64> {
    let t = x.trim_matches(|c: char| c == ' ' || c == '\t' || c == '\n');
    let (neg, d) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let n: i64 = d.parse().ok()?;
    Some(if neg { -n } else { n })
}

/// `[[ X =~ ^[0-9]+$ ]]`.
fn digits(x: &str) -> bool {
    !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())
}

/// What `$(CMD || echo 0)` gives when CMD failed: its output, then 0.
fn or_zero(out: String) -> String {
    if out.is_empty() {
        "0".to_owned()
    } else {
        format!("{out}\n0")
    }
}

/// `$(NAME ARGS 2>/dev/null)`: stdout without its trailing newlines, and
/// whether the command ran and succeeded.
pub fn capture(name: &str, args: &[&str]) -> (bool, String) {
    match child::output(
        Command::new(name)
            .args(args)
            .stdin(Stdio::null())
            .stderr(Stdio::null()),
    ) {
        Ok(o) => (
            o.status.success(),
            String::from_utf8_lossy(&o.stdout)
                .trim_end_matches('\n')
                .to_owned(),
        ),
        Err(_) => (false, String::new()),
    }
}

/// awk's `printf "%.Nf"`.
pub fn fixed(x: f64, n: usize) -> String {
    format!("{x:.n$}")
}

/// `basename P`.
fn basename(p: &str) -> &str {
    let t = p.trim_end_matches('/');
    t.rsplit('/').next().unwrap_or(t)
}

/// `[ A -ef B ]` for two directories: compare `(st_dev, st_ino)` file identity.
fn same_dir(a: &Path, b: &Path) -> bool {
    match (std::fs::metadata(a), std::fs::metadata(b)) {
        (Ok(ma), Ok(mb)) => {
            ma.is_dir() && mb.is_dir() && ma.dev() == mb.dev() && ma.ino() == mb.ino()
        }
        _ => false,
    }
}

/// `st_dev` of DIR or its nearest existing parent.
fn path_dev(dir: &str) -> Option<u64> {
    let mut d = dir.to_owned();
    while !exists(&d) && d != "/" && d != "." {
        d = dirname(&d);
    }
    std::fs::metadata(&d).ok().map(|m| m.dev())
}

/// fastp_total_reads JSON of common.sh: summary.after_filtering.total_reads,
/// the first "after_filtering" object of the report with every blank
/// removed; `None` when the report has none.
pub fn fastp_total_reads(json: &str) -> Option<String> {
    let b = std::fs::read(json).ok()?;
    let t: String = String::from_utf8_lossy(&b)
        .chars()
        .filter(|c| !matches!(c, ' ' | '\t' | '\r' | '\n'))
        .collect();
    let k = "\"after_filtering\":{\"total_reads\":";
    let i = t.find(k)?;
    let v: String = t[i + k.len()..]
        .chars()
        .take_while(char::is_ascii_digit)
        .collect();
    (!v.is_empty()).then_some(v)
}

/// read_count_check PRIMARY SOURCE "" COUNT of common.sh, its standard
/// output and error in one text without the trailing newline, and its exit
/// status: 0 equal, 1 different, 3 different under READ_COUNT_CHECK=warn, 2
/// for a count that is not a whole number or a bad READ_COUNT_CHECK.
pub fn read_count_check(
    primary: &str,
    src: &str,
    counts: &[&str],
    read_count_check: Option<&str>,
) -> (u8, String) {
    let mut msg: Vec<String> = Vec::new();
    let mode = match read_count_check.filter(|v| !v.is_empty()).unwrap_or("fail") {
        m @ ("fail" | "warn") => m.to_owned(),
        _ => {
            msg.push(format!(
                "ERROR: READ_COUNT_CHECK must be 'fail' or 'warn', got '{}'",
                read_count_check.unwrap_or("")
            ));
            return (2, msg.join("\n"));
        }
    };
    let whole =
        |c: &str| c == "0" || (c.starts_with(|x: char| ('1'..='9').contains(&x)) && digits(c));
    if !std::iter::once(primary)
        .chain(counts.iter().copied())
        .all(whole)
    {
        msg.push(format!(
            "ERROR: could not count the reads: '{primary}' primary records in the BAM, '{}' reads in ({src})",
            counts.join(" ")
        ));
        return (2, msg.join("\n"));
    }
    if counts.is_empty() {
        return (2, "ERROR: read_count_check got no input count".to_owned());
    }
    let wrap = |s: &str| s.parse::<i64>().unwrap_or(0);
    let total: i64 = counts.iter().map(|c| wrap(c)).fold(0i64, i64::wrapping_add);
    let p = wrap(primary);
    let missing = total.wrapping_sub(p);
    if missing == 0 {
        return (
            0,
            format!(
                "Read count: the BAM holds {p} primary records, the {total} reads that went in ({src})."
            ),
        );
    }
    let level = if mode == "fail" { "ERROR" } else { "WARNING" };
    if missing > 0 {
        let pct = fixed(100.0 * missing as f64 / total as f64, 1);
        msg.push(format!(
            "{level}: the BAM holds {p} primary records, but {total} reads went in ({src}): {missing} reads ({pct}%) are missing."
        ));
    } else {
        msg.push(format!(
            "{level}: the BAM holds {p} primary records, more than the {total} reads that went in ({src}): it was not made from these reads."
        ));
    }
    msg.push("  The aligner writes every read it is given, mapped or not, once, so the two counts must be equal.".to_owned());
    msg.push("  Depth, copy number (CYP2D6), CNV, telomere content and every call that depends on coverage would be off.".to_owned());
    msg.push("  An R1 and R2 with different numbers of records is one cause: minimap2 and bwa-mem2 stop at the end".to_owned());
    msg.push("  of the shorter file with only a warning. See docs/troubleshooting.md, \"The BAM lost reads\".".to_owned());
    if mode == "warn" {
        msg.push("  READ_COUNT_CHECK=warn: going on.".to_owned());
        return (3, msg.join("\n"));
    }
    msg.push("  For an input you know is odd, READ_COUNT_CHECK=warn goes on anyway.".to_owned());
    (1, msg.join("\n"))
}

/// vcf_header_samples of common.sh: the columns after FORMAT of every
/// #CHROM line, one per line, as `$(...)` keeps them (trailing newlines
/// dropped).
pub fn vcf_header_samples(header: &str) -> String {
    let mut v: Vec<&str> = Vec::new();
    for l in lines(header) {
        if l.starts_with("#CHROM") {
            v.extend(l.split('\t').skip(9));
        }
    }
    v.join("\n").trim_end_matches('\n').to_owned()
}

/// validate_sample of common.sh: the message, `Err` when SAMPLE is refused.
pub fn validate_sample(s: &str) -> Result<(), String> {
    let plain = !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'));
    if !plain || s == "." || s == ".." {
        return Err(format!(
            "ERROR: invalid sample name '{s}'. Use only letters, digits, '.', '_' and '-' (and not '.' or '..')."
        ));
    }
    if s.starts_with('-') {
        return Err(format!(
            "ERROR: invalid sample name '{s}': it starts with '-', which tools read as an option. Start it with a letter or digit."
        ));
    }
    Ok(())
}

fn sequence_lines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    bytes
        .split(|b| *b == b'\n')
        .filter(|line| line.starts_with(b"@SQ"))
}

fn first_byte_tag<'a>(line: &'a [u8], tag: &[u8]) -> &'a [u8] {
    line.split(|b| *b == b'\t')
        .skip(1)
        .find_map(|field| field.strip_prefix(tag))
        .unwrap_or_default()
}

/// awk's `for (i = 2; i <= NF; i++) if ($i ~ /^T:/) v = substr($i, 4)`: the
/// last field with the two-letter tag T.
fn last_tag<'a>(fields: &[&'a str], t: &str) -> &'a str {
    let k = format!("{t}:");
    fields
        .iter()
        .skip(1)
        .filter_map(|f| f.strip_prefix(k.as_str()))
        .next_back()
        .unwrap_or("")
}

fn last_byte_tag<'a>(line: &'a [u8], tag: &[u8]) -> &'a [u8] {
    line.rsplit(|b| *b == b'\t')
        .find_map(|field| field.strip_prefix(tag))
        .unwrap_or_default()
}

fn trim_newlines(bytes: &[u8]) -> &[u8] {
    bytes
        .iter()
        .rposition(|&byte| byte != b'\n')
        .map_or(&[], |last| &bytes[..=last])
}

fn count_index_lines(bytes: &[u8]) -> usize {
    bytes
        .split(|b| *b == b'\n')
        .filter(|line| !line.is_empty())
        .count()
}

impl Check {
    /// What common.sh sets up once sourced, from VARS (the process
    /// environment): GENOME_DIR without its trailing slash, the downloads
    /// folder, REF_FASTA (absolute, inside GENOME_DIR), REF_DICT and
    /// REF_FASTA_C, CONTAINER_ENGINE and THREADS; SAMPLE is the argument.
    /// `Err` carries the exit code and a configuration or reference error.
    pub fn new(root: &Path, vars: Vars, sample: &str) -> Result<Check, (u8, String)> {
        if root.to_str().is_none() {
            return Err((
                1,
                format!(
                    "ERROR: setup check configuration: checkout path {root:?} is not valid UTF-8\n"
                ),
            ));
        }
        let snapshot = fetch::ConfigSnapshot::load(root).map_err(|message| {
            let message = message.strip_prefix("ERROR: ").unwrap_or(&message);
            (1, format!("ERROR: setup check configuration: {message}\n"))
        })?;
        Self::new_with_snapshot(root, snapshot, vars, sample)
    }

    fn new_with_snapshot(
        root: &Path,
        snapshot: fetch::ConfigSnapshot,
        mut vars: Vars,
        sample: &str,
    ) -> Result<Check, (u8, String)> {
        let root_str = root.to_str().ok_or_else(|| {
            (
                1,
                format!(
                    "ERROR: setup check configuration: checkout path {root:?} is not valid UTF-8\n"
                ),
            )
        })?;
        let cwd = std::env::current_dir()
            .map_err(|error| {
                (
                    1,
                    format!("ERROR: setup check configuration: cannot read the working directory path: {error}\n"),
                )
            })?
            .into_os_string()
            .into_string()
            .map_err(|cwd| {
                (
                    1,
                    format!("ERROR: setup check configuration: working directory path {cwd:?} is not valid UTF-8\n"),
                )
            })?;
        let pipeline_images = images::pipeline_images_from_str(snapshot.versions_text());

        let genome_dir = vars.get("GENOME_DIR").unwrap_or("").to_owned();
        let genome = genome_dir
            .strip_suffix('/')
            .unwrap_or(&genome_dir)
            .to_owned();
        let work_check = match vars.nonempty("NXF_WORK") {
            Some(w) if w.starts_with('/') => w.to_owned(),
            Some(w) if !sample.is_empty() && !genome.is_empty() => {
                format!("{genome}/{sample}/nextflow/{w}")
            }
            Some(w) => w.to_owned(),
            None if !sample.is_empty() && !genome.is_empty() => {
                format!("{genome}/{sample}/nextflow/work")
            }
            None => String::new(),
        };
        if !work_check.is_empty()
            && let Ok(resolved) = std::fs::canonicalize(&work_check)
            && resolved.to_str().is_none()
        {
            return Err((
                1,
                "ERROR: setup check configuration: work directory is not valid UTF-8\n".to_owned(),
            ));
        }

        rustix::process::umask(rustix::fs::Mode::from_raw_mode(0o077));
        vars.set("SETUP_KEEP_DOWNLOADS", "true");
        vars.set("PGP_ROOT", root_str);
        vars.set("SAMPLE", sample);

        let (ref_fasta, ref_dict, ref_fasta_c) = if genome.is_empty() {
            (String::new(), String::new(), String::new())
        } else {
            vars.set("GENOME_DIR", &genome);
            let pwd = vars
                .nonempty("PWD")
                .map(str::to_owned)
                .unwrap_or_else(|| cwd.clone());
            let dl = match vars.nonempty("OG_DOWNLOADS") {
                Some(d) if d.starts_with('/') => d.to_owned(),
                Some(d) => format!("{pwd}/{d}"),
                None => format!("{genome}/downloads"),
            };
            let dl = dl.strip_suffix('/').unwrap_or(&dl).to_owned();
            vars.set("OG_DOWNLOADS", &dl);
            let r = match vars.nonempty("REF_FASTA") {
                Some(r) if r.starts_with('/') => r.to_owned(),
                Some(r) => format!("{genome}/{r}"),
                None => format!("{genome}/reference/GRCh38_no_alt_analysis_set.fasta"),
            };
            vars.set("REF_FASTA", &r);
            let d = r.strip_suffix(".gz").unwrap_or(&r);
            let d = match d.rfind('.') {
                Some(i) => format!("{}.dict", &d[..i]),
                None => format!("{d}.dict"),
            };
            let c = crate::engine::cpath(&genome, Some(&dl), &r)
                .map_err(|m| (2u8, format!("{m}\n")))?;
            (r, d, c)
        };
        let ctx = snapshot.into_ctx(vars.boxed());
        let engine = Engine::from_vars(&vars);
        Ok(Check {
            root: root.to_path_buf(),
            vars,
            ctx,
            engine,
            genome,
            sample: sample.to_owned(),
            ref_fasta,
            ref_dict,
            ref_fasta_c,
            cwd,
            pipeline_images,
            seen: RefCell::new(BTreeSet::new()),
        })
    }

    /// A required versions.env value or setting of common.sh.
    fn v(&self, name: &str) -> Result<String, String> {
        let value = self.ctx.expand(&format!("${{{name}}}"), None)?;
        if value.is_empty() {
            return Err(format!("{name} is empty"));
        }
        Ok(value)
    }

    /// An environment variable, "" when unset.
    fn env(&self, name: &str) -> &str {
        self.vars.get(name).unwrap_or("")
    }

    /// [`Check::table`] when the row of KEY lists TEMPLATE, else None and
    /// nothing is seen. For a file a check reads whether or not its row
    /// lists it yet: the caller names it by its own path when it is None.
    pub fn table_if_listed(&self, key: &str, template: &str) -> Result<Option<String>, String> {
        components::by_key(key)
            .is_some_and(|row| row.installed.contains(&template))
            .then(|| self.table(key, template))
            .transpose()
    }

    /// The installed path TEMPLATE of the component KEY, expanded: the one
    /// way a check names a file an installer writes. Panics when the row
    /// has no such template (a check that drifted from the table, caught by
    /// the tests).
    pub fn table(&self, key: &str, template: &str) -> Result<String, String> {
        let row = components::by_key(key)
            .unwrap_or_else(|| panic!("og setup check: no component {key} in the table"));
        let i = row
            .installed
            .iter()
            .position(|t| *t == template)
            .unwrap_or_else(|| {
                panic!("og setup check: the {key} row has no installed path {template}")
            });
        self.seen
            .borrow_mut()
            .insert((key.to_owned(), template.to_owned()));
        let paths = row.installed_paths(
            &self.ctx,
            Path::new(&self.genome),
            Path::new(&self.ref_fasta),
        )?;
        paths
            .get(i)
            .and_then(|p| p.to_str().map(str::to_owned))
            .ok_or_else(|| format!("{key}: could not expand installed path {template}"))
    }

    /// The steps of KEY's row.
    fn steps(key: &str) -> &'static str {
        components::by_key(key).map_or("", |c| c.steps)
    }

    /// The flag of KEY's row.
    fn flag(key: &str) -> &'static str {
        components::by_key(key).map_or("", |c| c.flag)
    }

    /// The image variable VAR of KEY's row (a check that drifted from the
    /// table panics, as in [`Check::table`]).
    fn image_var(key: &str, var: &'static str) -> &'static str {
        let row = components::by_key(key)
            .unwrap_or_else(|| panic!("og setup check: no component {key} in the table"));
        assert!(
            row.images.contains(&var),
            "og setup check: the {key} row pulls no {var}"
        );
        var
    }

    /// run_in IMAGE COMMAND... with its output kept and its errors dropped:
    /// the exit status (1 when it could not start) and stdout without its
    /// trailing newlines.
    fn run_in(&self, rest: &[&str]) -> (i32, String) {
        let (code, bytes) = self.run_in_bytes(rest);
        let text = String::from_utf8(bytes)
            .unwrap_or_else(|error| String::from_utf8_lossy(error.as_bytes()).into_owned());
        (code, text)
    }

    fn run_in_bytes(&self, rest: &[&str]) -> (i32, Vec<u8>) {
        let place = Place::from_vars(&self.vars);
        let rest: Vec<String> = rest.iter().map(|s| (*s).to_owned()).collect();
        let Ok(a) = RunIn::default().argv(&place, &rest) else {
            return (1, Vec::new());
        };
        match child::output(
            Command::new(&self.engine.cmd)
                .args(&a)
                .stdin(Stdio::null())
                .stderr(Stdio::null()),
        ) {
            Ok(mut output) => {
                let length = trim_newlines(&output.stdout).len();
                output.stdout.truncate(length);
                (output.status.code().unwrap_or(1), output.stdout)
            }
            Err(_) => (1, Vec::new()),
        }
    }

    fn bam_c(&self) -> String {
        format!("/genome/{0}/aligned/{0}_sorted.bam", self.sample)
    }

    /// check_bam_reference HEADER: the BAM's @SQ names and lengths are the
    /// .fai's in the same order, its M5s REF_DICT's, and it is
    /// coordinate-sorted.
    fn check_bam_reference(
        &self,
        r: &mut Report,
        header: &[u8],
        reference: Option<&ReferenceIndex>,
    ) -> M5 {
        let mut bam_m5 = M5::Unknown;
        let header_text = String::from_utf8_lossy(header);
        let hl = lines(&header_text);
        if let Some(ReferenceIndex { fai, dictionary }) = reference
            && hl.iter().any(|line| line.starts_with("@SQ"))
        {
            let bam: Vec<_> = sequence_lines(header)
                .map(|line| (last_byte_tag(line, b"SN:"), last_byte_tag(line, b"LN:")))
                .collect();
            let reference: Vec<_> = fai
                .split(|b| *b == b'\n')
                .filter_map(|line| {
                    let mut fields = line.split(|b| *b == b'\t');
                    Some((fields.next()?, fields.next()?))
                })
                .collect();
            let describe = |entry: Option<&(&[u8], &[u8])>| {
                entry.map_or_else(
                    || "missing".to_owned(),
                    |(name, len)| {
                        format!(
                            "{} ({} bp)",
                            String::from_utf8_lossy(name),
                            String::from_utf8_lossy(len)
                        )
                    },
                )
            };
            let n = bam.len().max(reference.len());
            let mut diff = String::new();
            for i in 0..n {
                if bam.get(i) != reference.get(i) {
                    diff = format!(
                        "sequence {} is {} in the BAM and {} in the reference",
                        i + 1,
                        describe(bam.get(i)),
                        describe(reference.get(i))
                    );
                    break;
                }
            }
            if diff.is_empty() {
                r.pass(&format!(
                    "BAM header matches the reference: the same {} sequences in the same order",
                    count_index_lines(fai)
                ));
                if let Some(dictionary) = dictionary {
                    match Self::m5_compare(dictionary, header) {
                        Some(Ok(())) => {
                            bam_m5 = M5::Match;
                            r.pass("BAM's @SQ MD5s (M5) match the reference dictionary: it was aligned to these bases");
                        }
                        Some(Err(d)) => {
                            bam_m5 = M5::Differ;
                            r.fail("this BAM was aligned to a FASTA with other bases than REF_FASTA, though with the same names and lengths (the masked reference, or another copy of GRCh38): realign (docs/realignment.md)");
                            r.say(&format!("       First difference: {d}."));
                            r.say(&format!("       Reference: {}", self.ref_fasta));
                        }
                        None => {}
                    }
                }
            } else {
                r.fail(
                    "this BAM was aligned to a different reference: realign (docs/realignment.md)",
                );
                r.say(&format!("       First difference: {diff}."));
                r.say(&format!("       Reference: {}", self.ref_fasta));
            }
        }
        let so: Vec<&str> = hl
            .iter()
            .filter(|l| l.starts_with("@HD"))
            .flat_map(|l| l.split('\t').skip(1).filter_map(|f| f.strip_prefix("SO:")))
            .collect();
        let so = so.join("\n");
        match so.as_str() {
            "coordinate" => r.pass("BAM is coordinate-sorted (@HD SO:coordinate)"),
            "" => {
                let bam = format!(
                    "{}/{}/aligned/{}_sorted.bam",
                    self.genome, self.sample, self.sample
                );
                let bai = format!("{bam}.bai");
                if is_file(&bai) && !older(&bai, &bam) {
                    r.pass("BAM is coordinate-sorted (no @HD SO: tag, but samtools only indexes a sorted BAM and its .bai is not older than it)");
                } else if is_file(&bai) {
                    r.fail("BAM header does not say how it is sorted (no @HD SO: tag) and its .bai is older than the BAM: index it again (samtools index fails on an unsorted BAM) or realign with step 02");
                } else {
                    r.fail("BAM header does not say how it is sorted (no @HD SO: tag) and it has no .bai: sort and index it (samtools sort, samtools index) or realign with step 02");
                }
            }
            other => r.fail(&format!(
                "BAM is sorted by {other}, not by coordinate: sort it (samtools sort) or realign with step 02"
            )),
        }
        bam_m5
    }

    /// The M5 half of check_bam_reference: `Some(Ok)` when every @SQ line
    /// of the BAM has an M5 and each is REF_DICT's, `Some(Err(first
    /// difference))` on a difference, `None` otherwise.
    fn m5_compare(dict: &[u8], header: &[u8]) -> Option<Result<(), String>> {
        let mut reference = std::collections::HashMap::new();
        for line in sequence_lines(dict) {
            let name = first_byte_tag(line, b"SN:");
            let hash = first_byte_tag(line, b"M5:").to_ascii_lowercase();
            if !name.is_empty() && !hash.is_empty() {
                reference.insert(name, hash);
            }
        }
        let (mut hit, mut partial) = (0, false);
        for (index, line) in sequence_lines(header).enumerate() {
            let name = first_byte_tag(line, b"SN:");
            let hash = first_byte_tag(line, b"M5:").to_ascii_lowercase();
            match reference.get(name) {
                Some(want) if !hash.is_empty() => {
                    if &hash != want {
                        return Some(Err(format!(
                            "sequence {} ({}) has MD5 {} in the BAM and {} in the reference dictionary",
                            index + 1,
                            String::from_utf8_lossy(name),
                            String::from_utf8_lossy(&hash),
                            String::from_utf8_lossy(want)
                        )));
                    }
                    hit += 1;
                }
                _ => partial = true,
            }
        }
        (hit > 0 && !partial).then_some(Ok(()))
    }

    /// check_bam_masked_reference HEADER: the BAM was aligned to the masked
    /// reference exactly when REF_FASTA is that reference, as its aligner's
    /// @PG lines name it.
    pub fn check_bam_masked_reference(&self, r: &mut Report, header: &str, bam_m5: M5) {
        let want = basename(&self.ref_fasta).contains("_maskedGRC.");
        let (mut default, mut masked) = (false, false);
        for l in lines(header) {
            if !l.starts_with("@PG") {
                continue;
            }
            let f: Vec<&str> = l.split('\t').collect();
            let mut id = last_tag(&f, "ID").to_owned();
            let pn = last_tag(&f, "PN");
            let cl = last_tag(&f, "CL");
            // samtools merge writes ID:minimap2.1, a second merge minimap2.1.1.
            while let Some(i) = id.rfind('.')
                && digits(&id[i + 1..])
            {
                id.truncate(i);
            }
            let aligner = |x: &str| matches!(x, "minimap2" | "bwa-mem2" | "bwa");
            if !aligner(&id) && !aligner(pn) {
                continue;
            }
            if cl.is_empty() {
                continue;
            }
            let mut kind_masked = false;
            for w in cl.split(' ') {
                let x = w.trim_matches(|c| c == '"' || c == '\'');
                if x.starts_with(['-', '@']) || read_file_word(x) {
                    continue;
                }
                if basename_any(x).contains("_maskedGRC") {
                    kind_masked = true;
                }
            }
            if kind_masked {
                masked = true;
            } else {
                default = true;
            }
        }
        let both = default && masked;
        if !both && bam_m5 == M5::Match && !older(&self.ref_dict, &self.ref_fasta) {
            return;
        }
        match (want, default, masked) {
            (_, true, true) => r.fail("this BAM's aligner @PG lines name both the masked and the default reference (reads merged from the two): realign it to one (docs/realignment.md#the-masked-reference)"),
            (true, false, false) => {
                r.warn("BAM header has no minimap2 or BWA @PG line with a command line, so it cannot show it was aligned to the masked reference REF_FASTA names");
                r.say("       If it was aligned to the default reference, realign it (docs/realignment.md#the-masked-reference).");
            }
            (true, true, false) => r.fail("REF_FASTA is the masked reference, but this BAM was aligned to the default one (its aligner @PG line names no _maskedGRC file): realign it (docs/realignment.md#the-masked-reference)"),
            (false, false, true) => r.fail(&format!(
                "this BAM was aligned to the masked reference (its aligner @PG line names a _maskedGRC file), but REF_FASTA is {}: set REF_FASTA to the masked reference (docs/realignment.md#the-masked-reference)",
                self.ref_fasta
            )),
            (true, false, true) => r.pass("BAM was aligned to the masked reference (its aligner @PG line names a _maskedGRC file)"),
            _ => {}
        }
    }

    /// check_reference_content: REF_FASTA holds the bases of NCBI's GRCh38
    /// no-ALT analysis set, or of its masked copy when its name says so, by
    /// the M5s REF_DICT holds.
    fn check_reference_content(&self, r: &mut Report, fai_path: &str, fai: &[u8], text: &[u8]) {
        const SHAPE: &str = "8502b755744bd2d708d866bf3e68a58c7bd9369c737e922ba32d7fea4aedaf51";
        const STOCK: &str = "f6d0a052602c69fe61c3efe9aab12112f1cafc2b4a5140d4fd240d27e6ba8743";
        const STOCK_MASKED: &str =
            "73724d8ce85ff35460f369c9d0cd899a285258e1e66dcbaeedf22ab90518712c";
        let dict = &self.ref_dict;
        let g = &self.genome;
        let masked = basename(&self.ref_fasta).contains("_maskedGRC.");
        let rows: Vec<_> = sequence_lines(text)
            .map(|l| {
                (
                    last_byte_tag(l, b"SN:"),
                    last_byte_tag(l, b"LN:"),
                    last_byte_tag(l, b"M5:").to_ascii_lowercase(),
                )
            })
            .collect();
        let dict_shape = rows
            .iter()
            .map(|(name, len, _)| [*name, b"\t", *len].concat())
            .collect::<Vec<_>>()
            .join(&b'\n');
        let fai_shape = fai
            .split(|b| *b == b'\n')
            .map(|line| {
                let mut tabs = line.iter().enumerate().filter(|&(_, b)| *b == b'\t');
                tabs.nth(1).map_or(line, |(end, _)| &line[..end])
            })
            .collect::<Vec<_>>()
            .join(&b'\n');
        if dict_shape != trim_newlines(&fai_shape) {
            r.fail(&format!(
                "The sequence dictionary {dict} does not list the names and lengths of {fai_path}: it was made from another FASTA"
            ));
            r.say(&format!(
                "       Delete it and run ./scripts/setup.sh {g}, which makes it again from REF_FASTA."
            ));
            return;
        }
        if older(dict, &self.ref_fasta) {
            r.warn(&format!(
                "The sequence dictionary {dict} is older than REF_FASTA, so the MD5s it holds may be of an earlier FASTA"
            ));
            r.say(&format!(
                "       If the FASTA changed, delete the .dict and run ./scripts/setup.sh {g}; if it was only copied, touch the .dict."
            ));
        }
        // The Bash here-string adds one newline even when there are no rows.
        let digest = |text: &[u8]| {
            use sha2::{Digest, Sha256};
            let mut hash = Sha256::new();
            hash.update(text);
            hash.update(b"\n");
            hex(&hash.finalize())
        };
        if digest(&dict_shape) != SHAPE {
            r.info("Reference is not NCBI's GRCh38 no-ALT analysis set (other sequence names or lengths): no pinned MD5s to check its bases against");
            return;
        }
        if rows.iter().any(|(_, _, m)| m.is_empty()) {
            r.warn(&format!(
                "The sequence dictionary {dict} has no MD5 (M5) for some sequences, so the reference's bases are not checked"
            ));
            r.say(&format!(
                "       Delete it and run ./scripts/setup.sh {g}, which makes it again with them."
            ));
            return;
        }
        let full = rows
            .iter()
            .map(|(name, len, m5)| [*name, b"\t", *len, b"\t", m5].concat())
            .collect::<Vec<_>>()
            .join(&b'\n');
        let bases = digest(&full);
        let nseq = count_index_lines(fai);
        match (bases.as_str(), masked) {
            (STOCK, false) => r.pass(&format!(
                "Reference bases: NCBI's GRCh38 no-ALT analysis set (the MD5 of each of its {nseq} sequences in the .dict is the pinned one)"
            )),
            (STOCK_MASKED, true) => r.pass(&format!(
                "Reference bases: the masked copy of NCBI's GRCh38 no-ALT analysis set (the MD5 of each of its {nseq} sequences in the .dict is the pinned one)"
            )),
            (STOCK, true) => r.fail(&format!(
                "REF_FASTA is named as the masked reference (_maskedGRC) but holds the bases of the default one: build it again (./scripts/setup.sh --masked-reference {g} after deleting it, its .fai and its .dict)"
            )),
            (STOCK_MASKED, false) => r.fail("REF_FASTA holds the bases of the masked reference but its name has no _maskedGRC, which the BAM check goes by: use the file setup.sh --masked-reference writes (docs/realignment.md#the-masked-reference)"),
            _ => {
                r.fail(&format!(
                    "REF_FASTA has the names and lengths of NCBI's GRCh38 no-ALT analysis set but other bases: the MD5s in {dict} match neither that set nor its masked copy"
                ));
                if masked {
                    r.say(&format!(
                        "       Build it again: delete {}, its .fai and its .dict, and run ./scripts/setup.sh --masked-reference {g}.",
                        self.ref_fasta
                    ));
                } else {
                    r.say(&format!(
                        "       Download it again: delete {}, its .fai and its .dict, and run ./scripts/setup.sh {g}.",
                        self.ref_fasta
                    ));
                }
            }
        }
    }

    /// check_stale_indexes DIR: a warning for each index (.bai, .crai, .csi,
    /// .tbi) under DIR, outside DIR/nextflow, older than its data file, in
    /// the order `find` walks the folder.
    pub fn check_stale_indexes(&self, r: &mut Report, dir: &str) {
        let mut found = Vec::new();
        let skip = PathBuf::from(format!("{dir}/nextflow"));
        walk(Path::new(dir), &skip, &mut found);
        let mut n = 0;
        let genome_prefix = format!("{}/", self.genome);
        for idx in found {
            let bytes = idx.as_os_str().as_bytes();
            let mut data = match bytes.iter().rposition(|&b| b == b'.') {
                Some(i) if !bytes[i..].contains(&b'/') => {
                    PathBuf::from(OsStr::from_bytes(&bytes[..i]))
                }
                _ => idx.clone(),
            };
            if !data.exists() {
                if let Some(stem) = bytes.strip_suffix(b".bai") {
                    let mut v = stem.to_vec();
                    v.extend_from_slice(b".bam");
                    data = PathBuf::from(OsStr::from_bytes(&v));
                } else if let Some(stem) = bytes.strip_suffix(b".crai") {
                    let mut v = stem.to_vec();
                    v.extend_from_slice(b".cram");
                    data = PathBuf::from(OsStr::from_bytes(&v));
                }
            }
            if !(data.exists() && older_path(&idx, &data)) {
                continue;
            }
            n += 1;
            let shown = bytes
                .strip_prefix(genome_prefix.as_bytes())
                .unwrap_or(bytes);
            r.warn_bytes("Index older than its data file: ", shown);
        }
        if n > 0 {
            r.say("       If the data file changed after its index was made, index it again (samtools index for a BAM or CRAM, bcftools index for a VCF); if it was only copied, touch the index.");
        }
    }

    /// check_bam_quickcheck.
    fn check_bam_quickcheck(&self, r: &mut Report, img: &str) {
        let bam = self.bam_c();
        if self.run_in(&[img, "samtools", "quickcheck", &bam]).0 == 0 {
            r.pass("BAM passes samtools quickcheck");
        } else {
            r.fail("BAM fails samtools quickcheck (truncated, no sequences in its header, or not a BAM): realign with step 02");
        }
    }

    /// check_bam_read_count: the BAM's primary records equal the reads fastp
    /// wrote, when fastp's report is there.
    fn check_bam_read_count(&self, r: &mut Report, sample_dir: &str, img: &str) {
        let sm = &self.sample;
        let json = format!("{sample_dir}/fastq_trimmed/{sm}_fastp.json");
        let table = format!("{sample_dir}/qc/{sm}_read_count.tsv");
        let bam = format!("{sample_dir}/aligned/{sm}_sorted.bam");
        if !is_file(&json) {
            return;
        }
        if is_file(&table) && !older(&table, &bam) {
            let src = lines(&read_text(&table))
                .iter()
                .find_map(|l| {
                    let mut f = l.split('\t');
                    (f.next() == Some("input_source")).then(|| f.next().unwrap_or("").to_owned())
                })
                .unwrap_or_default();
            if src.starts_with("fastq/") {
                r.info(&format!(
                    "BAM was aligned from the raw reads (qc/{sm}_read_count.tsv: {src}), not from fastp's output: its read count is not compared with fastp's"
                ));
                return;
            }
        }
        let Some(reads) = fastp_total_reads(&json) else {
            r.warn(&format!(
                "fastq_trimmed/{sm}_fastp.json has no summary.after_filtering.total_reads: the BAM's read count is not checked"
            ));
            return;
        };
        r.info(&format!(
            "Counting the BAM's primary records against fastp's {reads} reads (a few minutes on a 30x BAM)..."
        ));
        r.flush();
        let threads = self.vars.nonempty("THREADS").unwrap_or("8").to_owned();
        let bam_c = self.bam_c();
        let (rc, out) = self.run_in(&[
            "--memory", "2g", img, "samtools", "view", "-c", "-F", "0x900", "-@", &threads, &bam_c,
        ]);
        let primary = if rc == 0 { out } else { String::new() };
        let src = format!("fastq_trimmed/{sm}_fastp.json");
        let (rc, msg) = read_count_check(
            &primary,
            &src,
            &[reads.as_str()],
            self.vars.get("READ_COUNT_CHECK"),
        );
        match rc {
            0 => r.pass(&format!(
                "BAM holds the {reads} reads fastp wrote as primary records"
            )),
            1 => r.fail(&format!(
                "BAM read count: {primary} primary records, but fastp wrote {reads} reads"
            )),
            3 => r.warn(&format!(
                "BAM read count: {primary} primary records, but fastp wrote {reads} reads (READ_COUNT_CHECK=warn)"
            )),
            _ => r.warn("Could not compare the BAM's read count with fastp's report"),
        }
        if rc != 0 {
            for l in msg.split('\n') {
                r.say(&format!("       {}", l.trim_start_matches(' ')));
            }
            if rc == 1 || rc == 3 {
                r.say("       Realign with step 02 (docs/troubleshooting.md, \"The BAM lost reads\"). A BAM aligned from the");
                r.say(&format!(
                    "       untrimmed reads (FASTQ_SUBDIR=fastq) before step 02 wrote qc/{sm}_read_count.tsv is not"
                ));
                r.say("       comparable with fastp's count: realigning records its own count, and this check then skips it.");
            }
        }
    }

    /// check_vcf_ref_bases: the REF bases of the VCF's first 1000 records
    /// against REF_FASTA (bcftools norm -c x).
    fn check_vcf_ref_bases(&self, r: &mut Report, img: &str) {
        let v = format!("/genome/{0}/vcf/{0}.vcf.gz", self.sample);
        let script = r#"set -e
    bcftools view -h "$1" > /tmp/in.vcf
    bcftools view -H "$1" | head -n 1000 >> /tmp/in.vcf
    bcftools norm -c x -f "$2" -o /tmp/kept.vcf /tmp/in.vcf 2>/dev/null
    echo "$(grep -vc '^#' /tmp/in.vcf) $(grep -vc '^#' /tmp/kept.vcf)""#;
        let (rc, out) = self.run_in(&[
            img,
            "sh",
            "-c",
            script,
            "check-vcf-ref",
            &v,
            &self.ref_fasta_c,
        ]);
        let counts = if rc == 0 { out } else { String::new() };
        let (n, kept) = vcf_counts(&counts);
        r.vcf_ref_bases_verdict(n.as_deref(), kept.as_deref());
    }

    /// The whole check; its exit status.
    pub fn run(&self, r: &mut Report, err: &mut dyn Write) -> u8 {
        // Keep readiness output private until the pins and installed paths
        // needed by this run have resolved. Sample checks then stream as usual.
        let mut out = Vec::new();
        let mut diagnostics = Vec::new();
        let mut staged = Report::new(&mut out, r.c.clone());
        let checks = (|| -> Result<_, CheckError> {
            let free_gb = self.system(&mut staged).map_err(CheckError::Stop)?;
            self.environment(&mut staged);
            let fai = self.reference(&mut staged, &mut diagnostics)?;
            let missing_images = self.images(&mut staged)?;
            self.og_binary(&mut staged);
            let sample_images = if !self.sample.is_empty() && is_dir(&self.genome) {
                Some((self.v("SAMTOOLS_IMAGE")?, self.v("BCFTOOLS_IMAGE")?))
            } else {
                None
            };
            Ok((free_gb, fai, missing_images, sample_images))
        })();
        if let Err(CheckError::Configuration(message)) = checks {
            let _ = writeln!(err, "ERROR: setup check configuration: {message}");
            return 1;
        }

        (r.failures, r.warnings) = (staged.failures, staged.warnings);
        let _ = r.out.write_all(&out);
        let _ = err.write_all(&diagnostics);
        match checks {
            Ok((free_gb, fai, missing_images, sample_images)) => {
                if !self.sample.is_empty() {
                    self.sample_data(r, free_gb, fai.as_ref(), sample_images);
                }
                summary(r, missing_images);
                u8::from(r.failures != 0)
            }
            Err(CheckError::Stop(code)) => code,
            Err(CheckError::Configuration(_)) => unreachable!(),
        }
    }

    // --- 1. System Requirements -------------------------------------------------------------

    /// The system section; the free GB of GENOME_DIR's disk, which the
    /// sample section reads.
    fn system(&self, r: &mut Report) -> Result<Option<i64>, u8> {
        r.header("System Requirements");
        // 4.4: run-all.sh refuses anything older (it expands empty arrays
        // under set -u). The bash on PATH, which runs run-all.sh.
        let (_, v) = capture(
            "bash",
            &[
                "-c",
                "printf '%s %s' \"${BASH_VERSINFO[0]}\" \"${BASH_VERSINFO[1]}\"",
            ],
        );
        let mut it = v.split(' ');
        let maj = it.next().unwrap_or("").to_owned();
        let min = it.next().unwrap_or("").to_owned();
        let (a, b) = (
            maj.parse::<i64>().unwrap_or(0),
            min.parse::<i64>().unwrap_or(0),
        );
        if a * 100 + b >= 404 {
            r.pass(&format!("bash {maj}.{min} (>= 4.4 required)"));
        } else {
            r.fail(&format!("bash {maj}.{min} — version 4.4+ is required. Install a newer bash (on macOS: brew install bash)."));
        }

        let e = &self.engine;
        let have = command_v(&e.cmd);
        if have {
            let version = child::output(Command::new("bash").args([
                "-o",
                "pipefail",
                "-c",
                r#""$1" --version 2>/dev/null | head -1"#,
                "check-engine-version",
                &e.cmd,
            ]))
            .map_err(|e| {
                if e.kind() == io::ErrorKind::NotFound {
                    127u8
                } else {
                    126
                }
            })?;
            if !version.status.success() {
                return Err(version
                    .status
                    .code()
                    .unwrap_or_else(|| 128 + version.status.signal().unwrap_or(1))
                    as u8);
            }
            let ver = String::from_utf8_lossy(&version.stdout);
            let first = ver.trim_end_matches('\n');
            r.pass(&format!("Docker installed: {first}"));
        } else {
            r.fail("Docker is not installed. Install from https://docs.docker.com/get-docker/");
        }

        let mut engine_mem = String::new();
        if have && e.quiet(&["info"]) {
            r.pass("Docker daemon is running");
            let (ok, output) = capture("docker", &["info", "--format", "{{.MemTotal}}"]);
            engine_mem = if ok { output } else { or_zero(output) };
            if test_int(&engine_mem).is_some_and(|n| n > 0) {
                let bytes: f64 = engine_mem.trim().parse().unwrap_or(0.0);
                let gb = fixed(bytes / 1_073_741_824.0, 1);
                let g: f64 = gb.parse().unwrap_or(0.0);
                if g >= 16.0 {
                    r.pass(&format!("Docker memory: {gb} GB (>= 16 GB recommended)"));
                } else if g >= 8.0 {
                    r.warn(&format!(
                        "Docker memory: {gb} GB — 16 GB+ recommended. Some steps may OOM."
                    ));
                } else {
                    r.fail(&format!(
                        "Docker memory: {gb} GB — far too low. Increase to at least 16 GB."
                    ));
                }
            } else {
                r.warn("Could not detect Docker memory allocation");
            }
        } else if have {
            r.fail("Docker daemon is not running. Start Docker Desktop or run: sudo systemctl start docker");
        }

        if command_v("wget") {
            r.pass("wget available (used for downloading reference data)");
        } else if command_v("curl") {
            r.pass("curl available (can substitute for wget in downloads)");
        } else {
            r.fail(
                "Neither wget nor curl found. Install one: apt install wget OR brew install wget",
            );
        }

        let cpus = if is_file("/proc/cpuinfo") {
            match std::fs::read("/proc/cpuinfo") {
                Ok(b) => {
                    let n = lines(&String::from_utf8_lossy(&b))
                        .iter()
                        .filter(|l| l.starts_with("processor"))
                        .count();
                    if n == 0 {
                        "0\n0".to_owned()
                    } else {
                        n.to_string()
                    }
                }
                Err(_) => "0".to_owned(),
            }
        } else if command_v("sysctl") {
            let (ok, o) = capture("sysctl", &["-n", "hw.ncpu"]);
            if ok { o } else { or_zero(o) }
        } else if command_v("nproc") {
            let (ok, o) = capture("nproc", &[]);
            if ok { o } else { or_zero(o) }
        } else {
            "0".to_owned()
        };
        match test_int(&cpus) {
            Some(n) if n > 0 => {
                if n >= 16 {
                    r.pass(&format!("CPU cores: {n} (excellent for parallel steps)"));
                } else if n >= 4 {
                    r.pass(&format!(
                        "CPU cores: {n} (adequate; 16+ recommended for faster runs)"
                    ));
                } else {
                    r.warn(&format!(
                        "CPU cores: {n} — minimum is 4. Pipeline will be very slow."
                    ));
                }
            }
            _ => r.info("Could not detect CPU count"),
        }

        let ram_kb = if is_file("/proc/meminfo") {
            match std::fs::read("/proc/meminfo") {
                Ok(b) => lines(&String::from_utf8_lossy(&b))
                    .iter()
                    .filter(|l| l.starts_with("MemTotal:"))
                    .map(|l| l.split_whitespace().nth(1).unwrap_or("").to_owned())
                    .collect::<Vec<_>>()
                    .join("\n"),
                Err(_) => "0".to_owned(),
            }
        } else if command_v("sysctl") {
            let (ok, o) = capture("sysctl", &["-n", "hw.memsize"]);
            let bytes = if ok { o } else { or_zero(o) };
            (test_int(&bytes).unwrap_or(0) / 1024).to_string()
        } else {
            "0".to_owned()
        };
        match test_int(&ram_kb) {
            Some(kb) if kb > 0 => {
                let gb: i64 = fixed(kb as f64 / 1_048_576.0, 0).parse().unwrap_or(0);
                if gb >= 32 {
                    r.pass(&format!(
                        "System RAM: {gb} GB (can run multiple steps in parallel)"
                    ));
                } else if gb >= 16 {
                    r.pass(&format!(
                        "System RAM: {gb} GB (adequate; 32 GB+ allows more parallelism)"
                    ));
                } else {
                    r.warn(&format!("System RAM: {gb} GB — 16 GB minimum, 32 GB recommended. Reduce --memory flags in scripts."));
                }
            }
            _ => r.info("Could not detect system RAM"),
        }
        // Docker Desktop and colima run the containers in a VM. run-all.sh
        // then sizes the run to the VM, by the same rule (whole GB).
        let engine_gb = if digits(&engine_mem) {
            engine_mem.parse::<u64>().unwrap_or(0) / 1_073_741_824
        } else {
            0
        };
        let host_gb = if digits(&ram_kb) {
            ram_kb.parse::<u64>().unwrap_or(0) / 1_048_576
        } else {
            0
        };
        if engine_gb >= 1 && host_gb >= 1 && engine_gb < host_gb {
            r.info(&format!("Docker has {engine_gb} GB of this host's {host_gb} GB: run-all.sh sizes the tasks to Docker's {engine_gb} GB, not the host's"));
        }

        let free_gb = self.disk(r);

        let arch = self.uname("-m");
        let os = self.uname("-s");
        if arch == "arm64" || arch == "aarch64" {
            r.warn(&format!("Architecture: {arch} ({os}) — most pipeline Docker images are amd64 only. Expect those to run 2-5x slower under emulation."));
        } else {
            r.info(&format!("Architecture: {arch} ({os})"));
        }
        Ok(free_gb)
    }

    /// `$(uname ARG 2>/dev/null || echo unknown)`.
    fn uname(&self, arg: &str) -> String {
        let (ok, o) = capture("uname", &[arg]);
        if ok {
            o
        } else if o.is_empty() {
            "unknown".to_owned()
        } else {
            format!("{o}\nunknown")
        }
    }

    /// The work directory of SAMPLE's run, as given: NXF_WORK (a relative one
    /// under SAMPLE/nextflow), else SAMPLE/nextflow/work. run-all.sh resolves
    /// its run's folder once and passes the same absolute path here and to
    /// Nextflow as -w, so this is the folder Nextflow writes to. A Nextflow
    /// started another way may use another folder; that is not checked.
    fn work_dir(&self) -> String {
        let (g, sm) = (&self.genome, &self.sample);
        match self.vars.nonempty("NXF_WORK") {
            Some(w) if w.starts_with('/') => w.to_owned(),
            Some(w) if !sm.is_empty() && !g.is_empty() => format!("{g}/{sm}/nextflow/{w}"),
            Some(w) => w.to_owned(),
            None if !sm.is_empty() && !g.is_empty() => format!("{g}/{sm}/nextflow/work"),
            None => String::new(),
        }
    }

    /// The work directory when the run is a resume of an earlier one, ""
    /// otherwise: it holds tasks, SAMPLE's launch folder holds a cache of an
    /// earlier session, and its newest log names this work directory.
    fn resume_work(&self, work: &str) -> String {
        let (g, sm) = (&self.genome, &self.sample);
        if sm.is_empty() || g.is_empty() || work.is_empty() || !is_dir(work) {
            return String::new();
        }
        if std::fs::read_dir(work).map_or(true, |mut d| d.next().is_none()) {
            return String::new();
        }
        let cache = format!("{g}/{sm}/nextflow/.nextflow/cache");
        let session = std::fs::read_dir(&cache).ok().is_some_and(|d| {
            d.flatten().any(|e| {
                e.file_name().as_bytes().first() != Some(&b'.')
                    && std::fs::symlink_metadata(e.path().join("db")).is_ok()
            })
        });
        if !session {
            return String::new();
        }
        let log = format!("{g}/{sm}/nextflow/.nextflow.log");
        if let Some(last) = nf_last_work_dir_os(Path::new(&log))
            && same_dir(&last, Path::new(work))
        {
            work.to_owned()
        } else {
            String::new()
        }
    }

    /// The free disk lines: GENOME_DIR's disk (or the working folder's), and
    /// the work directory's when it is on another one.
    fn disk(&self, r: &mut Report) -> Option<i64> {
        let check_dir = if self.genome.is_empty() {
            self.cwd.clone()
        } else {
            self.genome.clone()
        };
        let work = self.work_dir();
        let resume = self.resume_work(&work);
        let mut told = false;
        let mut free_gb = None;
        if command_v("df") {
            let check_dev = path_dev(&check_dir);
            let mut mount: Option<Vec<u8>> = None;
            if let Some((kb, m)) = disk_of_raw(&check_dir)
                && let Some(k) = test_int(&kb).filter(|k| *k >= 0)
            {
                free_gb = fixed(k as f64 / 1_048_576.0, 0).parse::<i64>().ok();
                check_free(r, &kb, &m, "Free disk space", &resume, &mut told);
                mount = Some(m);
            }
            let work_dev = if work.is_empty() {
                None
            } else {
                path_dev(&work)
            };
            if !work.is_empty()
                && let Some((kb, m)) = disk_of_raw(&work)
                && test_int(&kb).is_some_and(|k| k >= 0)
                && !(check_dev.is_some()
                    && check_dev == work_dev
                    && mount.as_deref() == Some(m.as_slice()))
            {
                check_free(
                    r,
                    &kb,
                    &m,
                    &format!("Free disk space for Nextflow's work directory {work}"),
                    &resume,
                    &mut told,
                );
            }
        }
        free_gb
    }
}

/// `nf_last_work_dir LOG`: the work directory the last
/// "nextflow.Session - Work-dir: PATH [fs]" line of LOG names, "" when none.
pub fn nf_last_work_dir(log: &str) -> String {
    nf_last_work_dir_os(Path::new(log))
        .map(|p| p.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// Raw-byte Nextflow work-dir extraction (no lossy UTF-8 replacement).
fn nf_last_work_dir_os(log: &Path) -> Option<PathBuf> {
    let bytes = std::fs::read(log).ok()?;
    let marker = b" nextflow.Session - Work-dir: ";
    let mut last: Option<Vec<u8>> = None;
    for l in bytes.split(|&b| b == b'\n') {
        let mut from = l.len();
        while from >= marker.len() {
            let Some(i) = l[..from].windows(marker.len()).rposition(|w| w == marker) else {
                break;
            };
            let rest = &l[i + marker.len()..];
            if let Some(path) = bracket_tail_bytes(rest) {
                last = Some(path.to_vec());
                break;
            }
            from = i;
        }
    }
    last.filter(|v| !v.is_empty())
        .map(|v| PathBuf::from(OsStr::from_bytes(&v)))
}

fn bracket_tail_bytes(rest: &[u8]) -> Option<&[u8]> {
    let body = rest.strip_suffix(b"]")?;
    let i = body.windows(2).rposition(|w| w == b" [")?;
    (!body[i + 2..].contains(&b']')).then(|| &body[..i])
}

/// disk_of_raw DIR: free KB and raw mount-point bytes from `df -Pk`.
fn disk_of_raw(dir: &str) -> Option<(String, Vec<u8>)> {
    let mut d = dir.to_owned();
    while !exists(&d) && d != "/" && d != "." {
        d = dirname(&d);
    }
    let out = child::output(
        Command::new("df")
            .args(["-Pk", &d])
            .stdin(Stdio::null())
            .stderr(Stdio::null()),
    )
    .ok()?;
    let line = out.stdout.split(|&b| b == b'\n').nth(1)?;
    let fields: Vec<&[u8]> = line
        .split(|&b| b == b' ' || b == b'\t')
        .filter(|f| !f.is_empty())
        .collect();
    let kb = std::str::from_utf8(fields.get(3).copied()?)
        .ok()?
        .to_owned();
    if kb.is_empty() {
        return None;
    }
    let mut mount = Vec::new();
    for (idx, f) in fields.iter().skip(5).enumerate() {
        if idx > 0 {
            mount.push(b' ');
        }
        mount.extend_from_slice(f);
    }
    Some((kb, mount))
}

/// check_free FREE_KB MOUNT WHAT: the 200 GB minimum and the 500 GB advice.
fn check_free(r: &mut Report, kb: &str, mount: &[u8], what: &str, resume: &str, told: &mut bool) {
    let k: f64 = kb.trim().parse().unwrap_or(0.0);
    let gb: i64 = fixed(k / 1_048_576.0, 0).parse().unwrap_or(0);
    if gb >= 500 {
        r.pass_bytes(&format!("{what}: {gb} GB in "), mount);
    } else if gb >= 200 {
        r.warn(&format!(
            "{what}: {gb} GB — 500 GB+ recommended for full pipeline per sample"
        ));
    } else if !resume.is_empty() && gb > 0 {
        // A full disk (0 GB) fails even on a resume.
        r.warn(&format!(
            "{what}: {gb} GB, under the 200 GB minimum, but {resume} exists: a resume of an earlier run."
        ));
        if !*told {
            r.say("       -resume reuses every task that finished, so it writes only what the unfinished tasks");
            r.say("       write. A task that must start over needs its full space again: a redone alignment");
            r.say("       writes the BAM (80-120 GB) into work/ and a copy into aligned/. Deleting work/ frees");
            r.say("       its space but makes the next run start from the beginning.");
            *told = true;
        }
    } else {
        r.fail(&format!(
            "{what}: {gb} GB, under the 200 GB minimum (500 GB+ recommended per sample)."
        ));
    }
}

/// The files under DIR named *.bai, *.crai, *.csi or *.tbi, not under
/// SKIP, in the order `find DIR -path SKIP -prune -o -type f ... -print`
/// gives them.
fn walk(dir: &Path, skip: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        let p = e.path();
        if p == skip {
            continue;
        }
        let Ok(ft) = e.file_type() else { continue };
        if ft.is_dir() {
            walk(&p, skip, out);
        } else if ft.is_file() {
            let name = e.file_name();
            let bytes = name.as_bytes();
            if [b".bai".as_slice(), b".crai", b".csi", b".tbi"]
                .iter()
                .any(|x| bytes.ends_with(x))
            {
                out.push(p);
            }
        }
    }
}

/// A word of an aligner's command line that names reads or alignments
/// (.fastq, .fq, .bam, .cram, .sam, gzip or bzip2 compressed or not).
fn read_file_word(x: &str) -> bool {
    let x = x
        .strip_suffix(".gz")
        .or_else(|| x.strip_suffix(".bz2"))
        .unwrap_or(x);
    [".fastq", ".fq", ".bam", ".cram", ".sam"]
        .iter()
        .any(|e| x.ends_with(e))
}

/// awk's `sub(/.*\//, "", b)`: the text after the last slash.
fn basename_any(x: &str) -> &str {
    x.rsplit('/').next().unwrap_or(x)
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// `read -r n kept <<< "$counts"`: the first two words of the first line,
/// the second keeping the rest of the line.
fn vcf_counts(counts: &str) -> (Option<String>, Option<String>) {
    let first = counts.split('\n').next().unwrap_or("");
    let t = first.trim_matches(|c| c == ' ' || c == '\t');
    if t.is_empty() {
        return (None, None);
    }
    let mut it = t.splitn(2, [' ', '\t']);
    let n = it.next().map(str::to_owned);
    let kept = it
        .next()
        .map(|k| k.trim_matches(|c| c == ' ' || c == '\t').to_owned());
    (n, kept)
}

impl Report<'_> {
    /// The verdict of check_vcf_ref_bases from N records read and KEPT
    /// records whose REF matched.
    pub fn vcf_ref_bases_verdict(&mut self, n: Option<&str>, kept: Option<&str>) {
        let (Some(n), Some(kept)) = (n.filter(|x| digits(x)), kept.filter(|x| digits(x))) else {
            self.warn("Could not compare the VCF's REF bases with the reference (bcftools norm failed). Check the build yourself:");
            self.say("       docs/vendor-guide.md, Genome Build.");
            return;
        };
        let n: i64 = n.parse().unwrap_or(0);
        let kept: i64 = kept.parse().unwrap_or(0);
        if n == 0 {
            self.info("VCF has no records to compare with the reference");
            return;
        }
        let bad = n - kept;
        if bad == 0 {
            self.pass(&format!(
                "VCF REF bases match the reference in all of the first {n} records"
            ));
        } else if bad * 20 > n {
            self.fail(&format!(
                "VCF REF bases differ from the reference in {bad} of the first {n} records: the VCF is not on GRCh38"
            ));
            self.say("       The pipeline needs GRCh38, and every position would be read on the wrong build. Get a GRCh38");
            self.say("       VCF from your provider, or start from the FASTQ (docs/vendor-guide.md, Genome Build).");
        } else {
            self.warn(&format!(
                "VCF REF bases differ from the reference in {bad} of the first {n} records"
            ));
        }
    }
}

/// The summary lines and their colours.
fn summary(r: &mut Report, missing_images: usize) {
    r.header("Summary");
    r.say("");
    let c = r.c.clone();
    let (f, w) = (r.failures, r.warnings);
    if f == 0 && w == 0 {
        r.say(&format!(
            "  {}{}All checks passed.{} Your setup is ready to run the pipeline.",
            c.green, c.bold, c.reset
        ));
    } else if f == 0 {
        r.say(&format!(
            "  {}{}All critical checks passed{} with {}{w} warning(s){}.",
            c.green, c.bold, c.reset, c.yellow, c.reset
        ));
        r.say("  The pipeline can run, but review the warnings above for best results.");
    } else {
        r.say(&format!(
            "  {}{}{f} critical issue(s){} and {}{w} warning(s){} found.",
            c.red, c.bold, c.reset, c.yellow, c.reset
        ));
        r.say(&format!(
            "  Fix the {}[FAIL]{} items above before running the pipeline.",
            c.red, c.reset
        ));
    }
    if missing_images > 0 {
        r.say("");
        r.say("  To pull all missing Docker images (~10-15 GB total):");
        r.say("    ./scripts/setup.sh --pull-only");
    }
    r.say("");
    r.say("  Documentation:  docs/00-reference-setup.md   (download reference data)");
    r.say("                  docs/hardware-requirements.md (detailed requirements)");
    r.say("                  docs/vendor-guide.md          (data format help)");
    r.say("");
}

impl Check {
    // --- 2. Environment Variables -----------------------------------------------------------

    fn environment(&self, r: &mut Report) {
        r.header("Environment Variables");
        let g = &self.genome;
        if g.is_empty() {
            r.fail("GENOME_DIR is not set. Export it before running the pipeline:");
            r.say("       export GENOME_DIR=/path/to/your/data");
            return;
        }
        r.pass(&format!("GENOME_DIR is set: {g}"));
        if is_dir(g) {
            r.pass("GENOME_DIR directory exists");
        } else {
            r.fail(&format!("GENOME_DIR directory does not exist: {g}"));
            r.say(&format!("       Create it with: mkdir -p \"{g}\""));
        }
    }

    // --- 3. Reference Data ------------------------------------------------------------------

    fn reference(
        &self,
        r: &mut Report,
        err: &mut dyn Write,
    ) -> Result<Option<ReferenceIndex>, CheckError> {
        r.header("Reference Data");
        let g = &self.genome;
        if g.is_empty() {
            r.info("Skipping reference data checks (GENOME_DIR not set)");
            return Ok(None);
        }
        // Every installed path a check below reads, asked of the table first,
        // whichever branch then reads it.
        let qc_rows = components::by_key("sample-qc-data").map_or(&[][..], |c| c.installed);
        let qc: Vec<(String, &str)> = qc_rows
            .iter()
            .map(|t| self.table("sample-qc-data", t).map(|path| (path, *t)))
            .collect::<Result<_, _>>()?;
        let vep_info = self.table(
            "vep-cache",
            "vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt",
        )?;
        let clinical_vep = self.table(
            "clinical-data",
            "vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt",
        )?;
        debug_assert_eq!(vep_info, clinical_vep);
        let pcgr_dir = self.table("clinical-data", "pcgr_data/${PCGR_DATA_BUNDLE}/data/grch38")?;
        let annotsv_genes = self.table(
            "annotsv-data",
            "annotsv_annotations/Annotations_Human/Genes/GRCh38",
        )?;
        let mane_tx = self.table("annotsv-data", "annotsv_annotations/mane_select_refseq.txt")?;
        let mane_release = self.table(
            "annotsv-data",
            "annotsv_annotations/mane_select_refseq.release",
        )?;
        let cyrius = self.table("cyrius", "tools/cyrius-${CYRIUS_VERSION}/INSTALLED")?;
        let parascopy = self.table(
            "parascopy-data",
            "reference/parascopy-${PARASCOPY_DATA_VERSION}/homology_table/GRCh38.bed.gz",
        )?;
        let kir = self.table("kir-data", "kir/IPD-KIR_${KIR_DB_RELEASE}/kir.dat")?;
        let consumer = self.table(
            "consumer-sites",
            "reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz",
        )?;
        let panel = self.table(
            "ancestry-panel",
            "reference/pgsc_calc/${PGSC_PANEL}.tar.zst",
        )?;
        let fine_done = self.table(
            "ancestry-fine-panel",
            "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/model/DONE",
        )?;

        // --- GRCh38 FASTA ---
        let fasta = &self.ref_fasta;
        if is_file(fasta) {
            let size = match std::fs::File::open(fasta).and_then(|file| file.metadata()) {
                Ok(metadata) => metadata.len(),
                Err(error) => {
                    let _ = writeln!(err, "ERROR: cannot read reference FASTA {fasta}: {error}");
                    0
                }
            };
            let gb = fixed(size as f64 / 1_073_741_824.0, 1);
            if size > 3_000_000_000 {
                r.pass(&format!("GRCh38 FASTA: {gb} GB"));
            } else {
                r.fail(&format!("GRCh38 FASTA exists but is too small ({gb} GB). Expected > 3 GB. Re-download it."));
                r.say("       See docs/00-reference-setup.md for download instructions.");
            }
        } else {
            r.fail(&format!("GRCh38 FASTA not found at: {fasta}"));
            r.say(&format!("       Download it: ./scripts/setup.sh {g}"));
        }

        // --- FASTA index (.fai) ---
        let fai_path = format!("{fasta}.fai");
        let fai = if is_file(&fai_path) {
            let bytes = std::fs::read(&fai_path).map_err(|error| {
                let _ = writeln!(err, "ERROR: cannot read FASTA index {fai_path}: {error}");
                CheckError::Stop(2)
            })?;
            r.pass("FASTA index (.fai) present");
            Some(bytes)
        } else {
            r.fail(&format!("FASTA index not found at: {fai_path}"));
            r.say(&format!("       Download it: ./scripts/setup.sh {g}"));
            None
        };

        // --- No ALT or HLA contigs ---
        if let Some(bytes) = fai.as_deref() {
            let alt: Vec<_> = bytes
                .split(|b| *b == b'\n')
                .map(|line| line.split(|b| *b == b'\t').next().unwrap_or_default())
                .filter(|name| name.ends_with(b"_alt") || name.starts_with(b"HLA-"))
                .collect();
            if alt.is_empty() {
                r.pass(&format!(
                    "Reference has no ALT or HLA contigs ({} sequences)",
                    count_index_lines(bytes)
                ));
            } else if self.env("ALLOW_ALT_REFERENCE") == "true" {
                r.warn(&format!(
                    "Reference has {} ALT/HLA contigs (allowed by ALLOW_ALT_REFERENCE=true).",
                    alt.len()
                ));
                r.say("       Reads that match a primary locus and its ALT copy equally get MAPQ 0, so depth");
                r.say("       and calls thin at CYP2D6, the MHC and KIR. See docs/realignment.md.");
            } else {
                r.fail(&format!(
                    "Reference has {} ALT/HLA contigs (first: {}).",
                    alt.len(),
                    String::from_utf8_lossy(alt[0])
                ));
                r.say("       No step aligns ALT-aware, so reads that match a primary locus and its ALT copy");
                r.say("       equally get MAPQ 0 and callers ignore them: depth and calls thin at CYP2D6, the MHC");
                r.say(&format!(
                    "       and KIR. Use the default no-ALT reference (./scripts/setup.sh {g}),"
                ));
                r.say("       or set ALLOW_ALT_REFERENCE=true to keep this one on purpose. See docs/realignment.md.");
            }
        }

        self.clinvar(r);

        // --- Small pinned data files (setup.sh installs them) ---
        let hla = self.v("HLA_DB_RELEASE")?;
        let gencode = self.v("GENCODE_RELEASE")?;
        let asset = self.root.join("assets/reference/cytoBand.hg38.txt");
        for name in DATA_FILES {
            let (what, path) = match name {
                "delly_exclude" => (
                    "Delly exclude map (step 19 runs without it, slower and with more artefacts)".to_owned(),
                    format!("{g}/reference/delly_human.hg38.excl.tsv"),
                ),
                "cytoband" => (
                    "GRCh38 chromosome bands (step 10 installs them from assets/reference when missing)".to_owned(),
                    format!("{g}/reference/cytoBand.hg38.txt"),
                ),
                "hla_dat" => (
                    format!("IPD-IMGT/HLA {hla} (step 08 is skipped without it)"),
                    format!("{g}/hla/IPD-IMGT-HLA_{hla}/hla.dat"),
                ),
                "gencode_genes" => (
                    format!("GENCODE {gencode} gene coordinates (step 08 is skipped without them)"),
                    format!("{g}/reference/gencode.v{gencode}.basic.genes.gtf"),
                ),
                _ => (
                    format!("GENCODE {gencode} exons (steps 06 and 17 skip their cDNA read check without them)"),
                    format!("{g}/reference/gencode.v{gencode}.basic.exons.bed"),
                ),
            };
            let short = what.split(" (").next().unwrap_or(&what).to_owned();
            if s(&path) {
                if name == "cytoband"
                    && !matches!(
                        (std::fs::read(&path), std::fs::read(&asset)),
                        (Ok(installed), Ok(bundled)) if installed == bundled
                    )
                {
                    r.fail(&format!(
                        "{short} (step 10): {path} is not the copy in assets/reference (sha256 {}, expected {})",
                        sha256(Path::new(&path)),
                        sha256(&asset)
                    ));
                    r.say(&format!(
                        "       Delete it and reinstall: ./scripts/setup.sh {g}"
                    ));
                } else {
                    r.pass(&format!("{short}: present"));
                }
            } else {
                r.warn(&format!("{what} not found at: {path}"));
                r.say(&format!("       Install it: ./scripts/setup.sh {g}"));
            }
        }

        // --- gnomAD v3.1's chrM sites, for step 20's annotation ---
        let url = self.v("GNOMAD_MITO_URL")?;
        let mito = format!("{g}/gnomad_mito/{}", url.rsplit('/').next().unwrap_or(&url));
        if !s(&mito) {
            r.warn(&format!("gnomAD v3.1 mitochondrial sites (step 20 leaves its gnomAD columns empty) not found at: {mito}"));
            r.say(&format!("       Install it: ./scripts/setup.sh {g}"));
        } else if sha256(Path::new(&mito)) != self.v("GNOMAD_MITO_SHA256")? {
            r.fail(&format!("gnomAD v3.1 mitochondrial sites (step 20): {mito} is not the pinned file (sha256 differs from GNOMAD_MITO_SHA256)"));
            r.say(&format!(
                "       Delete it and reinstall: ./scripts/setup.sh {g}"
            ));
        } else {
            r.pass("gnomAD v3.1 mitochondrial sites (step 20): present");
        }

        // --- Step 11's allele-frequency panel (setup.sh installs it under roh_af/) ---
        // Missing is a warning: step 11 runs, with AF 0.4 at every site. A
        // file that is not the pinned one is a failure; a panel with no
        // index is not used.
        let url = self.v("ROH_AF_PANEL_URL")?;
        let roh = format!("{g}/roh_af/{}", url.rsplit('/').next().unwrap_or(&url));
        if !s(&roh) {
            r.warn(&format!("ROH allele-frequency panel (step 11 gives every site AF 0.4 without it) not found at: {roh}"));
            r.say(&format!("       Install it: ./scripts/setup.sh {g}"));
        } else if sha256(Path::new(&roh)) != self.v("ROH_AF_PANEL_SHA256")? {
            r.fail(&format!("ROH allele-frequency panel (step 11): {roh} is not the pinned file (sha256 differs from ROH_AF_PANEL_SHA256)"));
            r.say(&format!(
                "       Delete it and reinstall: ./scripts/setup.sh {g}"
            ));
        } else if !s(&format!("{roh}.tbi")) {
            r.warn(&format!("ROH allele-frequency panel (step 11) has no index, so step 11 gives every site AF 0.4: {roh}.tbi"));
            r.say(&format!("       Index it: ./scripts/setup.sh {g}"));
        } else {
            r.pass("ROH allele-frequency panel (step 11): present");
        }

        // --- somalier's sites and VerifyBamID2's panel, for step 33 ---
        let missing: String = qc
            .iter()
            .filter(|(p, _)| !s(p))
            .map(|(_, t)| format!(" {t}"))
            .collect();
        if missing.is_empty() {
            r.pass(&format!(
                "somalier sites and VerifyBamID2 panel (step {}): present",
                Self::steps("sample-qc-data")
            ));
        } else {
            r.warn(&format!(
                "Step {} (sample identity and contamination) data not found:{missing}",
                Self::steps("sample-qc-data")
            ));
            r.say(&format!(
                "       Install it: ./scripts/setup.sh {} {g}",
                Self::flag("sample-qc-data")
            ));
        }

        // --- Clinical data installed by default by setup.sh ---
        let vep_rel = self.v("VEP_CACHE_RELEASE")?;
        let pcgr_rel = self.v("PCGR_VEP_CACHE_RELEASE")?;
        let vep_release_dir = dirname(&vep_info);
        let vep_dir = dirname(&vep_release_dir);
        if is_file(&vep_info) {
            r.pass(&format!("VEP {vep_rel} cache (step 13): present"));
        } else {
            r.warn(&format!(
                "VEP {vep_rel} cache not found at: {vep_release_dir}"
            ));
            r.say("       Missing cache skips steps 13 (VEP), 30 (vcfanno), 23 (clinical filter) and 31 (slivar).");
            r.say(&format!(
                "       Install it: ./scripts/setup.sh --clinical-data \"{g}\""
            ));
            r.say("       See docs/00-reference-setup.md for full instructions.");
        }
        // Step 17's VEP cache, beside step 13's: from the clinical-data row
        // once that row lists it, by its own path before.
        let pcgr_info = self
            .table_if_listed(
                "clinical-data",
                "vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt",
            )?
            .unwrap_or_else(|| format!("{vep_dir}/{pcgr_rel}_GRCh38/info.txt"));
        if is_file(&pcgr_info) {
            r.pass(&format!("VEP {pcgr_rel} cache (step 17 CPSR): present"));
        } else {
            r.warn(&format!(
                "VEP {pcgr_rel} cache not found at: {}",
                dirname(&pcgr_info)
            ));
            r.say(&format!(
                "       Required for step 17 (CPSR). {} needs VEP {pcgr_rel}, separate from step 13's VEP {vep_rel}.",
                self.v("PCGR_IMAGE")?
            ));
            r.say(&format!("       Missing cache skips step 17. Install it: ./scripts/setup.sh --clinical-data \"{g}\""));
            r.say("       See docs/17-cpsr.md for full instructions.");
        }

        // --- PCGR data bundle (optional) ---
        if is_dir(&pcgr_dir) {
            r.pass("PCGR/CPSR ref data bundle: present");
        } else {
            r.warn(&format!("PCGR ref data bundle not found at: {pcgr_dir}"));
            r.say("       Missing bundle skips step 17 (CPSR cancer predisposition).");
            r.say(&format!(
                "       Install it: ./scripts/setup.sh --clinical-data \"{g}\""
            ));
            r.say("       See docs/17-cpsr.md for full instructions.");
        }

        // --- AnnotSV annotation data (step 5) ---
        let annotsv_dir = dirname(&mane_tx);
        if is_dir(&annotsv_genes) {
            r.pass("AnnotSV annotation data (step 5): present");
            let sv = self.v("GNOMAD_SV_VERSION")?;
            let stamp = format!(
                "{annotsv_dir}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed"
            );
            if cat(&stamp) == format!("gnomAD-SV {sv} sha256 {}", self.v("GNOMAD_SV_SHA256")?) {
                r.pass(&format!(
                    "AnnotSV benign set (step 5): gnomAD-SV {sv} common SVs added"
                ));
            } else {
                r.fail(&format!("AnnotSV benign set (step 5): gnomAD-SV {sv} not added ({stamp} missing or of another release)"));
                r.say(&format!("       Without it AnnotSV grades common deletions as if no one carried them. Add it with: ./scripts/setup.sh --annotsv-data {g}"));
            }
            let mane = self.v("MANE_RELEASE")?;
            if s(&mane_tx)
                && cat(&mane_release)
                    == format!("MANE {mane} sha256 {}", self.v("MANE_SUMMARY_SHA256")?)
            {
                let n = std::fs::read(&mane_tx)
                    .map(|b| b.iter().filter(|c| **c == b'\n').count())
                    .unwrap_or(0);
                r.pass(&format!(
                    "AnnotSV transcripts (step 5): MANE {mane} Select list, {n} transcripts"
                ));
            } else {
                r.fail(&format!("AnnotSV transcripts (step 5): MANE {mane} Select list missing or of another release ({mane_tx})"));
                r.say(&format!("       Without it the Tx, Frameshift and exon columns follow whichever transcript overlaps most. Add it with: ./scripts/setup.sh --annotsv-data {g}"));
            }
        } else {
            r.warn(&format!(
                "AnnotSV annotation data not found at: {annotsv_genes}"
            ));
            r.say(&format!("       Step 5 (AnnotSV) will be skipped. Download it (~5.3 GB, ~20 GB unpacked) with: ./scripts/setup.sh {g}"));
        }

        self.annotation_scores(r)?;

        // --- Opt-in steps: Cyrius (21), Parascopy (35), IPD-KIR (08 with KIR=true), the raw-data export (40) ---
        let cv = self.v("CYRIUS_VERSION")?;
        let lock = sha256(&self.root.join("scripts/cyrius-constraints.txt"));
        let py = self.v(Self::image_var("cyrius", "PYTHON_IMAGE"))?;
        if cat(&cyrius) == format!("python={py} lock={lock}") {
            r.pass(&format!(
                "Cyrius {cv} (opt-in step {}): installed",
                Self::steps("cyrius")
            ));
        } else {
            r.info(&format!(
                "Cyrius {cv} not installed (opt-in step {}; non-commercial licence): ./scripts/setup.sh {} {g}",
                Self::steps("cyrius"),
                Self::flag("cyrius")
            ));
        }
        let pv = self.v("PARASCOPY_DATA_VERSION")?;
        if s(&parascopy) {
            r.pass(&format!(
                "Parascopy {pv} homology table and models (opt-in step {}): present",
                Self::steps("parascopy-data")
            ));
        } else {
            r.info(&format!(
                "Parascopy data not installed (opt-in step {}): ./scripts/setup.sh {} {g}",
                Self::steps("parascopy-data"),
                Self::flag("parascopy-data")
            ));
        }
        let kv = self.v("KIR_DB_RELEASE")?;
        if s(&kir) {
            r.pass(&format!(
                "IPD-KIR {kv} (step {} with KIR=true): present",
                Self::steps("kir-data")
            ));
        } else {
            r.info(&format!(
                "IPD-KIR {kv} not installed (KIR=true in step {}): ./scripts/setup.sh {} {g}",
                Self::steps("kir-data"),
                Self::flag("kir-data")
            ));
        }
        let build = self.v("CONSUMER_DBSNP_BUILD")?;
        let flag = Self::flag("consumer-sites");
        let step = Self::steps("consumer-sites");
        if s(&consumer) && gzip_t(&consumer) {
            match consumer_sites_digest(&consumer) {
                Ok(digest) if digest == self.v("CONSUMER_SITES_TABLE_SHA256")? => {
                    r.pass(&format!("Site table of the raw-data export (opt-in step {step}, dbSNP {build}): present, the same as the pinned build"));
                }
                Ok(_) if !consumer_sites_current(&consumer) => {
                    r.fail(&format!("Site table {consumer} was built before og took each site's strand from the liftover chain: it has the wrong bases at sites on inverted blocks, and step {step} refuses it. Build it again: ./scripts/setup.sh {flag} {g}, or delete it if you do not use step {step}: rm {consumer}"));
                }
                Ok(_) => {
                    r.fail(&format!("Site table {consumer} differs from the pinned build (CONSUMER_SITES_TABLE_SHA256): it was built by another version of the pipeline. Build it again: ./scripts/setup.sh {flag} {g}, or delete it if you do not use step {step}: rm {consumer}"));
                }
                Err(error) => r.fail(&format!("Cannot read site table {consumer}: {error}")),
            }
        } else if exists(&consumer) {
            r.fail(&format!(
                "Site table {consumer} is damaged: remove it and run ./scripts/setup.sh {flag} {g}"
            ));
        } else {
            r.info(&format!("Site table of the raw-data export not built (opt-in step {step}): ./scripts/setup.sh {flag} {g}"));
        }

        // --- Step 25 (pgsc_calc, its scores) and its ancestry panel (step 26) ---
        let manifest = self.root.join("assets/pgs_scores.tsv");
        match pgs_rows(&manifest) {
            Ok(rows) => self.pgs_scores(r, rows),
            Err(_) => {
                r.warn(&format!(
                    "PGS Catalog manifest missing or unreadable: {} (step 25 score check skipped). Restore it from the repository checkout.",
                    manifest.display()
                ));
            }
        }
        let pc = self.v("PGSC_CALC_VERSION")?;
        if is_file(&format!("{g}/tools/pgsc_calc-{pc}/main.nf")) {
            r.pass(&format!("pgsc_calc {pc} (step 25): present"));
        } else {
            r.warn(&format!(
                "pgsc_calc {pc} not installed (step 25 fetches it): ./scripts/setup.sh {g}"
            ));
        }
        let pflag = Self::flag("ancestry-panel");
        let sites = format!(
            "{}_GRCh38_sites.tsv",
            panel.strip_suffix(".tar.zst").unwrap_or(&panel)
        );
        if s(&panel) && s(&sites) {
            r.pass(&format!(
                "Ancestry panel {} (step 26, percentiles in step 25): present",
                self.v("PGSC_PANEL")?
            ));
        } else if s(&panel) {
            r.fail(&format!(
                "Ancestry panel {panel} has no site list beside it: ./scripts/setup.sh {pflag} {g}"
            ));
        } else {
            r.info(&format!("Ancestry panel not installed (step 26; step 25 reports raw scores only): ./scripts/setup.sh {pflag} {g}"));
        }
        // Step 26b's panel: model/DONE is the last file setup.sh --ancestry-fine-panel writes.
        let af_panel = dirname(&dirname(&fine_done));
        let fflag = Self::flag("ancestry-fine-panel");
        let fstep = Self::steps("ancestry-fine-panel");
        if s(&fine_done) {
            r.pass(&format!(
                "Fine-grained ancestry panel {} (step {fstep}): present",
                self.v("ANCESTRY_FINE_PANEL")?
            ));
        } else if is_dir(&af_panel) {
            r.warn(&format!("Fine-grained ancestry panel {af_panel} is not finished (no model/DONE): ./scripts/setup.sh {fflag} {g}"));
        } else {
            r.info(&format!("Fine-grained ancestry panel not installed (step {fstep}, opt-in): ./scripts/setup.sh {fflag} {g}"));
        }

        // --- GATK sequence dictionary (optional) ---
        let dict = &self.ref_dict;
        if is_file(dict) {
            r.pass("GATK sequence dictionary (.dict): present");
        } else {
            r.warn(&format!("GATK sequence dictionary not found at: {dict}"));
            r.say("       Some tools (GATK Mutect2/step 20) require it. Generate with:");
            r.say(&format!(
                "       docker run --rm -v \"{g}:/genome\" {} \\",
                self.v("GATK_IMAGE")?
            ));
            r.say(&format!(
                "         gatk CreateSequenceDictionary -R {}",
                self.ref_fasta_c
            ));
        }

        let Some(fai) = fai else {
            return Ok(None);
        };
        let dictionary = if s(dict) {
            let text = std::fs::read(dict).map_err(|error| {
                let _ = writeln!(
                    err,
                    "ERROR: cannot read sequence dictionary {dict}: {error}"
                );
                CheckError::Stop(2)
            })?;
            self.check_reference_content(r, &fai_path, &fai, &text);
            Some(text)
        } else {
            None
        };
        Ok(Some(ReferenceIndex { fai, dictionary }))
    }

    fn pgs_scores(&self, r: &mut Report, rows: Vec<(String, String)>) {
        let g = &self.genome;
        let (mut n_pgs, mut n_acad) = (0, 0);
        let (mut missing_pgs, mut missing_acad) = (String::new(), String::new());
        for (id, lic) in rows {
            let there = s(&format!("{g}/prs_scores/{id}.txt.gz"));
            if lic == "academic-research" {
                n_acad += 1;
                if !there {
                    missing_acad.push_str(&format!(" {id}"));
                }
                continue;
            }
            n_pgs += 1;
            if !there {
                missing_pgs.push_str(&format!(" {id}"));
            }
        }
        if missing_pgs.is_empty() {
            r.pass(&format!(
                "PGS Catalog scores (step 25): all {n_pgs} of assets/pgs_scores.tsv present"
            ));
        } else {
            r.warn(&format!("PGS Catalog scores missing (step 25 downloads them, run-all.sh skips PRS until then):{missing_pgs}"));
        }
        if n_acad > 0 && missing_acad.is_empty() {
            r.pass(&format!("Academic-only PGS Catalog scores (step 25 with PRS_ACADEMIC=true): all {n_acad} present"));
        } else if n_acad > 0 {
            r.info(&format!(
                "Academic-only PGS Catalog scores not installed (opt-in, PRS_ACADEMIC=true):{missing_acad}: ./scripts/setup.sh {} {g}",
                Self::flag("prs-academic")
            ));
        }
    }

    /// The ClinVar lines: the two files step 06 needs (a warning when TOOLS
    /// names no clinvar), the conflicting subset, and the release's age.
    fn clinvar(&self, r: &mut Report) {
        let g = &self.genome;
        let marker = format!("{g}/clinvar/.refresh-incomplete");
        match std::fs::symlink_metadata(&marker) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => {
                r.fail(&format!(
                    "Cannot check ClinVar refresh marker {marker}: {e}"
                ));
                return;
            }
            Ok(_) => {
                let genome = crate::install::shell_quote(g);
                r.fail(&format!(
                    "ClinVar refresh is incomplete. Run ./scripts/setup.sh --refresh clinvar {genome}"
                ));
                return;
            }
        }
        let clinvar = format!("{g}/clinvar/clinvar_chr.vcf.gz");
        let path = format!("{g}/clinvar/clinvar_pathogenic_chr.vcf.gz");
        let tools = self.env("TOOLS");
        let listed = format!(",{},", tools.replace(' ', "")).contains(",clinvar,");
        if !tools.is_empty() && !listed && (!is_file(&clinvar) || !is_file(&path)) {
            r.warn(&format!("ClinVar not installed (clinvar/clinvar_chr.vcf.gz or clinvar/clinvar_pathogenic_chr.vcf.gz): TOOLS ({tools}) has no clinvar, so step 06 does not run; steps 13 and 20 annotate without ClinVar."));
            r.say(&format!("       To add it: ./scripts/setup.sh {g}"));
        } else {
            if is_file(&clinvar) {
                r.pass("ClinVar VCF (chr-prefixed): present");
            } else if is_file(&format!("{g}/clinvar/clinvar.vcf.gz")) {
                r.warn("ClinVar raw VCF found but chr-prefixed version missing.");
                r.say(&format!(
                    "       Run: ./scripts/setup.sh {g}  OR  see docs/00-reference-setup.md"
                ));
            } else {
                r.fail(&format!("ClinVar VCF not found at: {clinvar}"));
                r.say("       Download and prepare it — see docs/00-reference-setup.md");
            }
            if is_file(&path) {
                r.pass("ClinVar pathogenic subset: present");
            } else if is_file(&clinvar) {
                r.fail(
                    "ClinVar chr-prefixed found but pathogenic subset missing (step 6 will fail).",
                );
                r.say(&format!(
                    "       Run: ./scripts/setup.sh {g}  OR  see docs/00-reference-setup.md"
                ));
            } else {
                r.fail("ClinVar pathogenic subset not found (step 6 will fail).");
                r.say("       Download and prepare it — see docs/00-reference-setup.md");
            }
            let conf = format!("{g}/clinvar/clinvar_conflicting_plp_chr.vcf.gz");
            let conf_tbi = format!("{conf}.tbi");
            if is_file(&conf)
                && is_file(&conf_tbi)
                && !(is_file(&clinvar) && newer(&clinvar, &conf))
            {
                r.pass("ClinVar conflicting subset: present");
            } else if is_file(&path) {
                if is_file(&conf) && is_file(&conf_tbi) {
                    r.info("ClinVar conflicting subset is older than clinvar/clinvar_chr.vcf.gz: step 6 lists conflicting records of an older release.");
                } else {
                    r.info("ClinVar conflicting subset not built: step 6's table of conflicting records some labs call pathogenic says \"not checked\".");
                }
                r.say(&format!("       Build it: ./scripts/setup.sh {g}"));
            }
        }

        // NCBI publishes ClinVar monthly; a copy over 35 days old misses the last release.
        if is_file(&format!("{g}/clinvar/clinvar.vcf.gz")) {
            let rel_file = format!("{g}/clinvar/RELEASE");
            let release = std::fs::read(&rel_file)
                .map(|b| {
                    let t = String::from_utf8_lossy(&b).into_owned();
                    t.split('\n').next().unwrap_or("").to_owned()
                })
                .unwrap_or_default();
            if is_date(&release) {
                match days_since(&release) {
                    Some(age) if age > 35 => {
                        r.warn(&format!(
                            "ClinVar release {release} is {age} days old (over 35)."
                        ));
                        r.say(&format!("       Replace it with the current release: ./scripts/setup.sh --refresh clinvar {g}"));
                    }
                    Some(age) => r.pass(&format!("ClinVar release {release} ({age} days old)")),
                    None => r.warn(&format!(
                        "ClinVar release {release}: could not work out its age on this system"
                    )),
                }
            } else {
                r.warn(&format!(
                    "ClinVar release date unknown (no {g}/clinvar/RELEASE)."
                ));
                r.say(&format!("       Record it with the current release: ./scripts/setup.sh --refresh clinvar {g}"));
            }
        }
    }

    /// The seven score tables of steps 30 and 31, in annotations/ (where
    /// setup.sh --annotation-scores writes them). The files that flag
    /// installs come from its row; a user's own raw SpliceAI files and the
    /// gnomAD constraint table are in no row.
    fn annotation_scores(&self, r: &mut Report) -> Result<(), String> {
        let d = format!("{}/annotations", self.genome);
        // Both paths are asked for before either is tested, so each is seen
        // whatever is on disk.
        let both = |f: &str| -> Result<bool, String> {
            let (t, i) = (
                self.table("annotation-scores", &format!("annotations/{f}"))?,
                self.table("annotation-scores", &format!("annotations/{f}.tbi"))?,
            );
            Ok(is_file(&t) && is_file(&i))
        };
        let own = |f: &str| is_file(&format!("{d}/{f}")) && is_file(&format!("{d}/{f}.tbi"));
        let total = 7;
        let mut count = 0;
        let mut missing: Vec<String> = Vec::new();
        let mut one = |ok: bool, what: String| {
            if ok {
                count += 1;
            } else {
                missing.push(what);
            }
        };
        one(
            both("whole_genome_SNVs.tsv.gz")?,
            "CADD SNVs (whole_genome_SNVs.tsv.gz + .tbi)".to_owned(),
        );
        one(
            both("gnomad.genomes.r4.0.indel.tsv.gz")?,
            "CADD indels (gnomad.genomes.r4.0.indel.tsv.gz + .tbi)".to_owned(),
        );
        for kind in ["snv", "indel"] {
            let masked = both(&format!("spliceai_scores.masked.{kind}.hg38.vcf.gz"))?;
            let ok = own(&format!("spliceai_scores.raw.{kind}.hg38.vcf.gz")) || masked;
            one(
                ok,
                format!(
                    "SpliceAI {kind}s (spliceai_scores.raw.{kind}.hg38.vcf.gz or spliceai_scores.masked.{kind}.hg38.vcf.gz, + .tbi)"
                ),
            );
        }
        one(
            both("revel_grch38.tsv.gz")?,
            "REVEL (revel_grch38.tsv.gz + .tbi)".to_owned(),
        );
        one(
            both("AlphaMissense_hg38.tsv.gz")?,
            "AlphaMissense (AlphaMissense_hg38.tsv.gz + .tbi)".to_owned(),
        );
        one(
            is_file(&format!("{d}/gnomad_v4.1_constraint.tsv")),
            "gnomAD constraint (gnomad_v4.1_constraint.tsv)".to_owned(),
        );
        if count == total {
            r.pass(&format!("Annotation databases: all {total} present (CADD SNVs+indels, SpliceAI SNVs+indels, REVEL, AlphaMissense, gnomAD constraint)"));
        } else if count > 0 {
            r.warn(&format!("Annotation databases: {count}/{total} present. Steps 30-31 will degrade gracefully for missing tracks."));
            for m in &missing {
                r.say(&format!("         Missing: {m}"));
            }
            r.say("       See docs/00-reference-setup.md for download instructions.");
        } else {
            r.info("Annotation databases not downloaded (steps 30-31 will be skipped). See docs/00-reference-setup.md");
        }
        Ok(())
    }

    // --- 4. Docker Images -------------------------------------------------------------------

    /// The image lines; the number of images not pulled.
    fn images(&self, r: &mut Report) -> Result<usize, String> {
        r.header("Docker Images");
        // The opt-in images and the data that makes them matter, from their rows.
        let opts: Vec<(&str, &str, String, &str)> = [
            (
                "cyrius",
                "PYTHON_IMAGE",
                "tools/cyrius-${CYRIUS_VERSION}/INSTALLED",
            ),
            (
                "parascopy-data",
                "PARASCOPY_IMAGE",
                "reference/parascopy-${PARASCOPY_DATA_VERSION}/homology_table/GRCh38.bed.gz",
            ),
            (
                "yleaf-data",
                "YLEAF_IMAGE",
                "reference/yleaf-${YLEAF_DATA_VERSION}/data/hg38/new_positions.txt",
            ),
            (
                "ancestry-fine-panel",
                "BEAGLE_IMAGE",
                "reference/ancestry_fine/${ANCESTRY_FINE_PANEL}/model/DONE",
            ),
        ]
        .iter()
        .map(|(k, var, t)| {
            let data = if self.genome.is_empty() {
                String::new()
            } else {
                self.table(k, t)?
            };
            Ok((*k, Self::image_var(k, var), data, Self::flag(k)))
        })
        .collect::<Result<_, String>>()?;
        let e = &self.engine;
        if !command_v(&e.cmd) || !e.quiet(&["info"]) {
            r.info("Skipping Docker image checks (Docker not available)");
            return Ok(0);
        }
        let imgs = &self.pipeline_images;
        let (mut pulled, mut missing) = (0, Vec::new());
        let (mut untagged, mut no_pinned, mut unknown) = (Vec::new(), Vec::new(), Vec::new());
        for img in imgs {
            if e.has(img) {
                pulled += 1;
                if !images::pinned_tag_present(e, img) {
                    match images::image_is_dangling(e, img) {
                        0 => untagged.push(img.clone()),
                        1 => no_pinned.push(img.clone()),
                        _ => unknown.push(img.clone()),
                    }
                }
            } else {
                missing.push(img.clone());
            }
        }
        if missing.is_empty() {
            r.pass(&format!("All {} Docker images are pulled", imgs.len()));
        } else {
            r.pass(&format!(
                "{pulled}/{} Docker images already pulled",
                imgs.len()
            ));
            r.fail(&format!(
                "{} Docker image(s) not yet pulled:",
                missing.len()
            ));
            for img in &missing {
                match images::pinned_tag(img) {
                    Some(t) => r.say(&format!(
                        "         docker pull {img} && docker tag {img} {t}"
                    )),
                    None => r.say(&format!("         docker pull {img}")),
                }
            }
            r.say("");
            r.say("       Pull all missing images at once (and tag the digest-pinned ones):");
            r.say("         ./scripts/setup.sh --pull-only");
        }
        if !untagged.is_empty() {
            r.warn(&format!("{} digest-pinned image(s) have no local tag, so a dangling-image cleanup (docker image prune) would delete them:", untagged.len()));
            for i in &untagged {
                r.say(&format!("         {i}"));
            }
            r.say("       Tag them with: ./scripts/setup.sh --pull-only");
        }
        if !no_pinned.is_empty() {
            r.info(&format!("{} digest-pinned image(s) lack their localhost/pgp-pinned/ tag; Docker does not list them as dangling, so a dangling-image cleanup keeps them:", no_pinned.len()));
            for i in &no_pinned {
                r.say(&format!("         {i}"));
            }
            r.say("       Add it with: ./scripts/setup.sh --pull-only");
        }
        if !unknown.is_empty() {
            r.warn(&format!("{} digest-pinned image(s) are missing their localhost/pgp-pinned/ tag and Docker did not list its dangling images, so a dangling-image cleanup may delete them:", unknown.len()));
            for i in &unknown {
                r.say(&format!("         {i}"));
            }
            r.say("       Tag them with: ./scripts/setup.sh --pull-only");
        }
        // An opt-in step's image matters once its data or the tool is installed.
        if !self.genome.is_empty() {
            for (k, var, data, flag) in &opts {
                if !s(data) {
                    continue;
                }
                let img = self.v(var)?;
                let step = Self::steps(k);
                if e.has(&img) {
                    r.pass(&format!(
                        "Opt-in step {step}: its data and image {img} are present"
                    ));
                } else {
                    r.warn(&format!("Opt-in step {step}: its data is installed but its image is not pulled; the step would pull it mid-run"));
                    r.say(&format!(
                        "         ./scripts/setup.sh {flag} {}   (or: docker pull {img})",
                        self.genome
                    ));
                }
            }
        }
        Ok(missing.len())
    }

    // --- OwnGenome's og binary --------------------------------------------------------------

    fn og_binary(&self, r: &mut Report) {
        r.header("OwnGenome binary");
        // A single build is enough on x86_64. Check both when both were
        // installed, or on Arm where tools may run in amd64 images.
        let set = self.vars.nonempty("OG_ARCHES");
        let mut arches = set.unwrap_or("x86_64 aarch64").to_owned();
        if set.is_none()
            && self.uname_plain() == "x86_64"
            && !self.root.join("bin/.og/og-linux-aarch64").exists()
        {
            arches = "x86_64".to_owned();
        }
        if !is_executable(&self.root.join("bin/og")) {
            r.fail("bin/og is missing or not executable. Restore it from the checkout and run scripts/setup.sh --og.");
            return;
        }
        let og_sh = self.root.join("rust/og.sh");
        let o = child::output(
            Command::new("bash")
                .args(["-c", "exec bash \"$0\" check --required 2>&1"])
                .arg(og_sh)
                .env("OG_ARCHES", &arches)
                .stdin(Stdio::null())
                .stderr(Stdio::null()),
        );
        let (ok, msg) = match o {
            Ok(o) => (
                o.status.success(),
                String::from_utf8_lossy(&o.stdout)
                    .trim_end_matches('\n')
                    .to_owned(),
            ),
            Err(_) => (false, String::new()),
        };
        if ok {
            r.pass(msg.strip_prefix("OK: ").unwrap_or(&msg));
        } else {
            r.fail(msg.strip_prefix("ERROR: ").unwrap_or(&msg));
        }
    }

    /// `$(uname -m)`.
    fn uname_plain(&self) -> String {
        capture("uname", &["-m"]).1
    }

    // --- 5. Sample Data ---------------------------------------------------------------------

    fn sample_data(
        &self,
        r: &mut Report,
        free_gb: Option<i64>,
        reference: Option<&ReferenceIndex>,
        images: Option<(String, String)>,
    ) {
        let (g, sm) = (&self.genome, &self.sample);
        r.header(&format!("Sample Data: {sm}"));
        let Some((samtools, bcftools)) = images else {
            if g.is_empty() {
                r.info("Skipping sample checks (GENOME_DIR not set)");
            } else {
                r.info("Skipping sample checks (GENOME_DIR does not exist)");
            }
            return;
        };
        let sd = format!("{g}/{sm}");
        let fq = format!("{sd}/fastq");
        let (mut has_ora, mut has_fastq, mut has_bam, mut has_vcf) = (false, false, false, false);

        let ora = if is_dir(&fq) {
            count_in(&fq, |n| n.ends_with(b".ora"))
        } else {
            0
        };
        if ora > 0 {
            has_ora = true;
            r.pass(&format!("ORA files found: {ora} file(s) in {fq}/"));
        }

        let r1 = format!("{fq}/{sm}_R1.fastq.gz");
        let r2 = format!("{fq}/{sm}_R2.fastq.gz");
        if is_file(&r1) && is_file(&r2) {
            has_fastq = true;
            let size = std::fs::metadata(&r1).map_or(0, |m| m.len());
            r.pass(&format!(
                "FASTQ files found: R1 ({} GB) + R2",
                fixed(size as f64 / 1_073_741_824.0, 1)
            ));
        } else if is_file(&r1) {
            r.warn(&format!(
                "Only R1 found at {r1} — missing R2. Pipeline expects paired-end reads."
            ));
        } else {
            let n = if is_dir(&fq) {
                count_in(&fq, |n| {
                    [b".fastq.gz".as_slice(), b".fq.gz", b".fastq", b".fq"]
                        .iter()
                        .any(|e| n.ends_with(e))
                })
            } else {
                0
            };
            if n > 0 {
                r.warn(&format!("Found {n} FASTQ file(s) in {fq}/ but not named {sm}_R1.fastq.gz / {sm}_R2.fastq.gz"));
                r.say("       Rename or symlink them:");
                r.say(&format!(
                    "         ln -s your_file_R1.fastq.gz {fq}/{sm}_R1.fastq.gz"
                ));
                r.say(&format!(
                    "         ln -s your_file_R2.fastq.gz {fq}/{sm}_R2.fastq.gz"
                ));
            }
        }

        let bam = format!("{sd}/aligned/{sm}_sorted.bam");
        let bai = format!("{bam}.bai");
        if is_file(&bam) {
            has_bam = true;
            let size = std::fs::metadata(&bam).map_or(0, |m| m.len());
            r.pass(&format!(
                "BAM file found: {} GB",
                fixed(size as f64 / 1_073_741_824.0, 1)
            ));
            if is_file(&bai) {
                r.pass("BAM index (.bai) present");
            } else {
                r.warn("BAM index not found. Create it before running BAM-dependent steps:");
                r.say(&format!(
                    "       docker run --rm -v \"{g}:/genome\" {samtools} \\"
                ));
                r.say(&format!(
                    "         samtools index /genome/{sm}/aligned/{sm}_sorted.bam"
                ));
            }
        }

        let vcf = format!("{sd}/vcf/{sm}.vcf.gz");
        let tbi = format!("{vcf}.tbi");
        if is_file(&vcf) {
            has_vcf = true;
            let size = std::fs::metadata(&vcf).map_or(0, |m| m.len());
            r.pass(&format!(
                "VCF file found: {} MB",
                fixed(size as f64 / 1_048_576.0, 0)
            ));
            if is_file(&tbi) {
                r.pass("VCF index (.tbi) present");
            } else {
                r.warn("VCF index not found. Create it before running VCF-dependent steps:");
                r.say(&format!(
                    "       docker run --rm -v \"{g}:/genome\" {bcftools} \\"
                ));
                r.say(&format!(
                    "         bcftools index -t /genome/{sm}/vcf/{sm}.vcf.gz"
                ));
            }
        }

        self.check_stale_indexes(r, &sd);

        match self.vars.nonempty("INPUT").unwrap_or("auto") {
            "fastq" => {
                if has_bam {
                    r.info("INPUT=fastq: the existing BAM is not read, so it is not checked");
                }
                if has_vcf {
                    r.info("INPUT=fastq: the existing VCF is not read, so it is not checked");
                }
                has_bam = false;
                has_vcf = false;
            }
            "bam" => {
                if has_vcf {
                    r.info("INPUT=bam: the existing VCF is not read, so it is not checked");
                }
                has_vcf = false;
            }
            "vcf" => {
                if has_bam {
                    r.info("INPUT=vcf: the BAM is not read, so it is not checked");
                }
                has_bam = false;
            }
            _ => {}
        }

        let engine = command_v(&self.engine.cmd);
        let bam_c = self.bam_c();
        if has_bam && engine {
            r.say("");
            r.info("Checking genome build of BAM...");
            let mut len = self.bam_chr1_len(&samtools, &bam_c, |l| l.contains("SN:chr1"));
            if len.is_empty() || len == "0" {
                // Try without chr prefix (hg19 style)
                len = self.bam_chr1_len(&samtools, &bam_c, |l| {
                    l.match_indices("SN:1")
                        .any(|(i, _)| l[i + 4..].chars().next().is_some_and(|c| c.is_whitespace()))
                });
                if !len.is_empty() && len != "0" {
                    r.fail("BAM uses chromosome names WITHOUT 'chr' prefix (hg19/GRCh37 style)");
                    r.say("       This pipeline requires GRCh38 (hg38) with 'chr' prefix.");
                    r.say(
                        "       Extract FASTQ and re-align: samtools fastq -> step 2 (alignment)",
                    );
                    r.say("       See docs/vendor-guide.md for build conversion instructions.");
                }
            } else if len == "248956422" {
                r.pass("BAM genome build: GRCh38 (chr1 length = 248,956,422)");
            } else if len == "249250621" {
                r.fail("BAM genome build: GRCh37/hg19 (chr1 length = 249,250,621)");
                r.say("       This pipeline requires GRCh38. Re-align from FASTQ.");
            } else {
                r.warn(&format!(
                    "BAM chr1 length ({len}) does not match known builds"
                ));
                r.say("       Expected: 248956422 (GRCh38) or 249250621 (GRCh37)");
            }

            // Read group: GATK steps (20, 03a, 29) reject reads without one,
            // and DeepVariant takes the sample name from it.
            let (rc, header) = self.run_in_bytes(&[&samtools, "samtools", "view", "-H", &bam_c]);
            if rc == 0 {
                let m5 = self.check_bam_reference(r, &header, reference);
                let header = String::from_utf8_lossy(&header);
                self.check_bam_masked_reference(r, &header, m5);
                if lines(&header).iter().any(|l| l.starts_with("@RG")) {
                    r.pass("BAM has a read group (@RG)");
                } else {
                    r.warn("BAM header has no @RG read group line. GATK steps (20, 03a, 29) will reject its reads.");
                    r.say("       Add one, then replace the BAM and re-index it:");
                    r.say(&format!(
                        "       docker run --rm -v \"{g}:/genome\" {samtools} \\"
                    ));
                    r.say(&format!("         samtools addreplacerg -r ID:{sm} -r SM:{sm} -r PL:ILLUMINA -r LB:{sm} \\"));
                    r.say(&format!(
                        "         -o /genome/{sm}/aligned/{sm}_sorted.rg.bam /genome/{sm}/aligned/{sm}_sorted.bam"
                    ));
                    r.say(&format!(
                        "       mv \"{sd}/aligned/{sm}_sorted.rg.bam\" \"{bam}\""
                    ));
                    r.say(&format!(
                        "       docker run --rm -v \"{g}:/genome\" {samtools} \\"
                    ));
                    r.say(&format!(
                        "         samtools index /genome/{sm}/aligned/{sm}_sorted.bam"
                    ));
                }
            } else {
                r.fail("Could not read the BAM header (samtools view -H failed): the BAM is unreadable or not a BAM");
            }
            self.check_bam_quickcheck(r, &samtools);
            self.check_bam_read_count(r, &sd, &samtools);
        }

        let mut vcf_header = None;
        if has_vcf && engine {
            let vc = format!("/genome/{sm}/vcf/{sm}.vcf.gz");
            let (rc, h) = self.run_in(&[&bcftools, "bcftools", "view", "-h", &vc]);
            if rc == 0 {
                vcf_header = Some(h);
            } else {
                r.fail("Could not read the VCF header (bcftools view -h failed): the VCF is unreadable or not a VCF");
            }
        }

        // Genome build from the header: chr1's ##contig length. When the
        // header cannot tell, compare the REF bases of the first records.
        if has_vcf && let Some(h) = &vcf_header {
            let hl = lines(h);
            let chr1 = hl
                .iter()
                .find(|l| l.starts_with("##contig=<ID=chr1,") || l.starts_with("##contig=<ID=1,"))
                .map(|l| contig_lengths(l))
                .unwrap_or_default();
            if hl.iter().any(|l| l.starts_with("##contig=<ID=1,")) {
                r.warn("VCF uses chromosome aliases (1, 2, MT); the pipeline normalizes supported aliases and rejects collisions");
            }
            if chr1 == "248956422" {
                r.pass("VCF genome build: GRCh38");
            } else if chr1 == "249250621" {
                r.fail("VCF genome build: GRCh37/hg19 — not compatible with this pipeline");
            } else {
                if !chr1.is_empty() {
                    r.warn(&format!("VCF chr1 length ({chr1}) is neither GRCh38's (248956422) nor GRCh37's (249250621)"));
                } else if hl.iter().any(|l| l.starts_with("##contig=")) {
                    r.warn("VCF header has no chr1 length, so it does not show the genome build");
                } else {
                    r.warn(
                        "VCF header has no ##contig lines, so it does not show the genome build",
                    );
                }
                self.check_vcf_ref_bases(r, &bcftools);
            }

            // One sample per run: a joint-called VCF holds one column per person.
            let samples = vcf_header_samples(h);
            let n = if samples.is_empty() {
                0
            } else {
                samples.split('\n').filter(|x| !x.is_empty()).count()
            };
            if n > 1 {
                let mut names = samples
                    .split('\n')
                    .take(5)
                    .collect::<Vec<_>>()
                    .join(",")
                    .replace(',', ", ");
                if n > 5 {
                    names.push_str(", ...");
                }
                r.fail(&format!(
                    "VCF holds {n} samples ({names}); the pipeline analyses one sample per run"
                ));
                r.say("       Give each sample its own folder with its column only, for example:");
                r.say(&format!("       mkdir -p \"{g}/<name>/vcf\""));
                r.say(&format!(
                    "       docker run --rm -v \"{g}:/genome\" {bcftools} \\"
                ));
                r.say(&format!("         bcftools view -s <name> -a -c 1 -Oz -o /genome/<name>/vcf/<name>.vcf.gz /genome/{sm}/vcf/{sm}.vcf.gz"));
                r.say(&format!(
                    "       docker run --rm -v \"{g}:/genome\" {bcftools} \\"
                ));
                r.say("         bcftools index -t /genome/<name>/vcf/<name>.vcf.gz");
                r.say("       (-a drops the ALT alleles that sample does not carry, -c 1 the sites where it carries none:");
                r.say("       the result is a variant-only VCF)");
            } else if n == 1 {
                r.pass(&format!("VCF holds one sample ({samples})"));
            }
        }

        // A FASTQ start writes far more than a BAM or VCF start.
        if has_fastq
            && !has_bam
            && !has_vcf
            && let Some(free) = free_gb
            && free < 450
        {
            r.warn(&format!("FASTQ start with {free} GB free: alignment alone can write about 450 GB before you delete work/"));
            r.say("       Trimmed reads 60-90 GB, alignment intermediate 119 GB in one observed 30x run, the BAM");
            r.say(&format!(
                "       80-120 GB in {sm}/nextflow/work and its copy in {sm}/aligned. Free more space,"
            ));
            r.say("       or put GENOME_DIR on a larger disk.");
        }

        // Suggest pipeline entry path.
        r.say("");
        let hint = format!("       Whole pipeline:  ./scripts/run-all.sh {sm} <male|female>");
        if has_ora && !has_fastq && !has_bam && !has_vcf {
            r.info("Suggested: Path D (ORA -> FASTQ -> BAM -> VCF)");
            r.say(&format!(
                "       First:  ./scripts/01-ora-to-fastq.sh {sm}   (run-all.sh does not read ORA)"
            ));
            r.say(&format!(
                "       Then:   ./scripts/run-all.sh {sm} <male|female>"
            ));
        } else if has_fastq && !has_bam && !has_vcf {
            r.info("Suggested: Path A (FASTQ -> BAM -> VCF)");
            r.say(&hint);
            r.say(&format!(
                "       or step by step, starting with:  ./scripts/02-alignment.sh {sm}"
            ));
        } else if has_bam && !has_vcf {
            r.info("Suggested: Path B (BAM -> VCF)");
            r.say(&hint);
            r.say(&format!(
                "       or step by step, starting with:  ./scripts/03-deepvariant.sh {sm}"
            ));
        } else if has_vcf {
            r.info("Suggested: Path C (VCF already available)");
            r.say(&hint);
            r.say(&format!(
                "       or step by step, starting with:  ./scripts/06-clinvar-screen.sh {sm}"
            ));
            if has_bam {
                r.say("       BAM also available — all pipeline steps can run.");
            } else if is_file(&bam) {
                r.say("       INPUT=vcf: the BAM is not read — BAM-dependent steps (4, 10, 15, 16, 18, 19, 20) will be skipped.");
            } else {
                r.say("       No BAM found — BAM-dependent steps (4, 10, 15, 16, 18, 19, 20) will be skipped.");
            }
        } else if !has_ora && !has_fastq && !has_bam && !has_vcf {
            if is_dir(&sd) {
                r.fail(&format!("No usable data found for sample '{sm}' in {sd}/"));
                r.say("       Expected one of:");
                r.say(&format!(
                    "         {sd}/fastq/{sm}_R1.fastq.gz + {sm}_R2.fastq.gz  (Path A)"
                ));
                r.say(&format!(
                    "         {sd}/aligned/{sm}_sorted.bam                         (Path B)"
                ));
                r.say(&format!(
                    "         {sd}/vcf/{sm}.vcf.gz                                 (Path C)"
                ));
                r.say(&format!(
                    "         {sd}/fastq/*.ora                                          (Path D)"
                ));
            } else {
                r.fail(&format!("Sample directory does not exist: {sd}/"));
                r.say("       Create it and place your data files inside:");
                r.say(&format!("         mkdir -p {sd}/fastq"));
                r.say("         # Copy your FASTQ/BAM/VCF files into the appropriate subdirectory");
            }
        }
    }

    /// `$(run_in SAMTOOLS samtools view -H BAM 2>/dev/null | grep "^@SQ" |
    /// grep PATTERN | head -1 | sed 's/.*LN://' | cut -f1 || echo "0")`
    /// under pipefail: the length after the last LN: of the first matching
    /// @SQ line, with "0" after it when a stage of the pipe failed.
    fn bam_chr1_len(&self, img: &str, bam: &str, pick: impl Fn(&str) -> bool) -> String {
        let (rc, out) = self.run_in(&[img, "samtools", "view", "-H", bam]);
        let first = lines(&out)
            .into_iter()
            .find(|l| l.starts_with("@SQ") && pick(l));
        let v = first.map(|l| {
            let after = match l.rfind("LN:") {
                Some(i) => &l[i + 3..],
                None => l,
            };
            after.split('\t').next().unwrap_or("").to_owned()
        });
        match (rc == 0, v) {
            (true, Some(v)) => v,
            (false, Some(v)) => format!("{v}\n0"),
            (_, None) => "0".to_owned(),
        }
    }
}

/// `grep -oE '[<,]length=[0-9]+' | cut -d= -f2` of one ##contig line: each
/// length, one per line.
fn contig_lengths(l: &str) -> String {
    let b = l.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if (b[i] == b'<' || b[i] == b',') && l[i + 1..].starts_with("length=") {
            let start = i + 1 + "length=".len();
            let end = start + l[start..].bytes().take_while(u8::is_ascii_digit).count();
            if end > start {
                out.push(&l[start..end]);
                i = end;
                continue;
            }
        }
        i += 1;
    }
    out.join("\n")
}

/// `find DIR -maxdepth 1 -name PATTERN | wc -l`: entries of DIR (any kind)
/// whose name matches.
fn count_in(dir: &str, m: impl Fn(&[u8]) -> bool) -> usize {
    std::fs::read_dir(dir).map_or(0, |d| {
        d.flatten().filter(|e| m(e.file_name().as_bytes())).count()
    })
}

/// The (pgs_id, licence) rows of assets/pgs_scores.tsv, as validate-setup.sh's
/// awk reads them: from the header line that starts with pgs_id on, every
/// line whose first column is PGS and digits.
pub fn pgs_rows(p: &Path) -> io::Result<Vec<(String, String)>> {
    let bytes = std::fs::read(p)?;
    let text = String::from_utf8_lossy(&bytes);
    let mut col: Option<usize> = None;
    let mut header = false;
    let mut out = Vec::new();
    for l in lines(&text) {
        let f: Vec<&str> = l.split('\t').collect();
        if !header && f[0] == "pgs_id" {
            col = f.iter().rposition(|c| *c == "licence");
            header = true;
            continue;
        }
        let id = f[0];
        if header
            && id.len() > 3
            && id.starts_with("PGS")
            && id[3..].bytes().all(|b| b.is_ascii_digit())
        {
            let lic = col.and_then(|c| f.get(c)).copied().unwrap_or("");
            out.push((id.to_owned(), lic.trim_end_matches('\t').to_owned()));
        }
    }
    Ok(out)
}

/// `gzip -t FILE 2>/dev/null`, with the host's gzip as the shell ran it.
fn gzip_t(p: &str) -> bool {
    child::status(
        Command::new("gzip")
            .args(["-t", p])
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null()),
    )
    .is_ok_and(|s| s.success())
}

/// consumer_sites_digest of common.sh: the sha256 of the table's content
/// read through gzip.
pub fn consumer_sites_digest(p: &str) -> io::Result<String> {
    let file = std::fs::File::open(p)?;
    let mut d = flate2::read::MultiGzDecoder::new(std::io::BufReader::new(file));
    let mut h = <sha2::Sha256 as sha2::Digest>::new();
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let n = d.read(&mut buf)?;
        if n == 0 {
            return Ok(hex(&sha2::Digest::finalize(h)));
        }
        sha2::Digest::update(&mut h, &buf[..n]);
    }
}

/// consumer_sites_current of common.sh: true when the table's header, before
/// its `#rsid` line, has a `## table_format: ` line whose third field (awk's
/// `$3`) is `2`, the format og consumer export reads.
pub fn consumer_sites_current(p: &str) -> bool {
    use std::io::BufRead;
    let Ok(f) = std::fs::File::open(p) else {
        return false;
    };
    let gz = flate2::read::MultiGzDecoder::new(std::io::BufReader::new(f));
    for line in std::io::BufReader::new(gz).split(b'\n') {
        let Ok(line) = line else {
            return false;
        };
        if line.starts_with(b"## table_format: ") {
            let mut fields = line
                .split(|c| *c == b' ' || *c == b'\t')
                .filter(|w| !w.is_empty());
            return fields.nth(2) == Some(&b"2"[..]);
        }
        if line.starts_with(b"#rsid") {
            return false;
        }
    }
    false
}

/// `[[ X =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]]`.
fn is_date(x: &str) -> bool {
    let b = x.as_bytes();
    b.len() == 10
        && b[4] == b'-'
        && b[7] == b'-'
        && b.iter()
            .enumerate()
            .all(|(i, c)| i == 4 || i == 7 || c.is_ascii_digit())
}

/// Whole days from DATE (YYYY-MM-DD, midnight UTC) to now, as `date -u -d`
/// reads it; `None` for a date that is not on the calendar.
pub fn days_since(date: &str) -> Option<i64> {
    let y: i64 = date[..4].parse().ok()?;
    let m: i64 = date[5..7].parse().ok()?;
    let d: i64 = date[8..].parse().ok()?;
    let leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    let dim = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    if !(1..=12).contains(&m) || d < 1 || d > dim[(m - 1) as usize] {
        return None;
    }
    // Days from 1970-01-01 (Howard Hinnant's days_from_civil).
    let yy = if m <= 2 { y - 1 } else { y };
    let era = yy.div_euclid(400);
    let yoe = yy - era * 400;
    let mp = (m + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    let days = era * 146_097 + doe - 719_468;
    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    Some((now - days * 86_400) / 86_400)
}

const HELP: &str = "usage: og setup check [SAMPLE]

  Checks the setup before a run, as scripts/validate-setup.sh did and
  still does through og: the system, GENOME_DIR, the reference data the
  component table names, the images of versions.env and their pinned tags,
  og's own binaries, and with SAMPLE the sample's reads, BAM or VCF (in the
  samtools and bcftools images).

  Exit codes
    0  Setup is ready.
    1  A readiness or configuration check failed.
    2  Invalid sample name, reference outside GENOME_DIR, unreadable FASTA index or dictionary,
       or OG_SETUP=bash.
  A failed container-engine version probe returns the status of the version pipeline.

  Requires UTF-8 environment variables and configuration paths.

  Reads GENOME_DIR, REF_FASTA, INPUT, TOOLS, ALLOW_ALT_REFERENCE,
  READ_COUNT_CHECK, NXF_WORK, OG_ARCHES, THREADS and CONTAINER_ENGINE.
";

/// `og setup check [SAMPLE]`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args
        .iter()
        .map(String::as_str)
        .take_while(|arg| *arg != "--")
        .any(|arg| matches!(arg, "--help" | "-h"))
    {
        let _ = write!(out, "{HELP}");
        return 0;
    }
    if std::env::var_os("OG_SETUP").is_some_and(|value| value == "bash") {
        let _ = writeln!(
            err,
            "ERROR: The Bash setup check has been removed. Unset OG_SETUP and run og setup check again."
        );
        return 2;
    }
    let vars = Vars::checked_from_process().and_then(|vars| {
        let cwd = std::env::current_dir()
            .map_err(|error| format!("cannot read the working directory path: {error}"))?;
        if cwd.to_str().is_none() {
            return Err(format!("working directory path {cwd:?} is not valid UTF-8"));
        }
        Ok(vars)
    });
    let vars = match vars {
        Ok(vars) => vars,
        Err(message) => {
            let _ = writeln!(err, "ERROR: setup check configuration: {message}");
            return 1;
        }
    };
    let exe = std::env::current_exe().ok();
    let (root, snapshot) =
        match fetch::ConfigSnapshot::discover(vars.nonempty("PGP_ROOT"), exe.as_deref()) {
            Ok(found) => found,
            Err(message) => {
                let message = message.strip_prefix("ERROR: ").unwrap_or(&message);
                let _ = writeln!(err, "ERROR: setup check configuration: {message}");
                return 1;
            }
        };
    let sample = args.first().cloned().unwrap_or_default();
    let check = match Check::new_with_snapshot(&root, snapshot, vars, &sample) {
        Ok(c) => c,
        Err((code, m)) => {
            let _ = write!(err, "{m}");
            return code;
        }
    };
    if !sample.is_empty()
        && let Err(m) = validate_sample(&sample)
    {
        let _ = writeln!(err, "{m}");
        return 2;
    }
    let mut r = Report::new(out, Colors::for_stdout());
    let code = check.run(&mut r, err);
    r.flush();
    code
}

/// The installed paths of ROWS ((component key, its installed templates))
/// that break the rule of this module, each with what is wrong: a path no
/// check asked for (SEEN) and neither [`NOT_CHECKED`] nor a module's
/// `unchecked` ([`crate::install::registry`]) lists, a path both read and
/// listed, and a listed path no row has. Empty when every path is read by
/// a check or listed with its reason. A path may be listed in both places:
/// a slice that ports a flag lists its reasons in its own module and need
/// not delete the line here, so it edits no line of this file.
pub fn uncovered<'a>(
    rows: impl IntoIterator<Item = (&'a str, &'a [&'a str])>,
    seen: &BTreeSet<(String, String)>,
) -> Vec<String> {
    uncovered_from(
        rows,
        seen,
        crate::install::registry().flat_map(|p| p.unchecked.iter().map(|(t, _)| (p.key, *t))),
    )
}

/// [`uncovered`], with UNCHECKED ((component key, template)) as the
/// modules' `unchecked` paths.
pub fn uncovered_from<'a>(
    rows: impl IntoIterator<Item = (&'a str, &'a [&'a str])>,
    seen: &BTreeSet<(String, String)>,
    unchecked: impl IntoIterator<Item = (&'a str, &'a str)>,
) -> Vec<String> {
    let listed: BTreeSet<(String, String)> = NOT_CHECKED
        .iter()
        .map(|(k, t, _)| -> (&'a str, &'a str) { (*k, *t) })
        .chain(unchecked)
        .map(|(k, t)| (k.to_owned(), t.to_owned()))
        .collect();
    let mut out = Vec::new();
    let mut all = BTreeSet::new();
    for (key, templates) in rows {
        for t in templates {
            let p = (key.to_owned(), (*t).to_owned());
            match (seen.contains(&p), listed.contains(&p)) {
                (false, false) => out.push(format!(
                    "{key}: {t} is read by no check and not in NOT_CHECKED"
                )),
                (true, true) => out.push(format!(
                    "{key}: {t} is read by a check and also in NOT_CHECKED"
                )),
                _ => {}
            }
            all.insert(p);
        }
    }
    for (k, t) in listed.difference(&all) {
        out.push(format!("{k}: {t} is in NOT_CHECKED but in no row"));
    }
    for (k, t) in seen.difference(&all) {
        out.push(format!("{k}: {t} is read by a check but in no row"));
    }
    out
}
