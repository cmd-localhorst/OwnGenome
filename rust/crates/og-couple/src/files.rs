//! Reading the inputs line by line, plain or gzip, the way the step's
//! Python read them: universal newlines, and a byte that is no UTF-8 read
//! as U+FFFD unless the file must be strict UTF-8 (the carrier list).

use og_io::{Lines, Utf8};
use og_pedigree::Die;

/// Calls `f` with every line of `path`, without its ending. One line buffer
/// is reused, so memory stays at the longest line.
pub fn each_line(
    path: &str,
    utf8: Utf8,
    mut f: impl FnMut(&str) -> Result<(), Die>,
) -> Result<(), Die> {
    let read = og_io::open(path).map_err(|e| Die::io(path, &e))?;
    let mut lines = Lines::new(read, utf8);
    let mut line = String::new();
    while lines.read_line(&mut line).map_err(|e| Die::io(path, &e))? {
        if line.ends_with('\n') {
            line.pop();
        }
        f(&line)?;
    }
    Ok(())
}

/// Calls `f` with the tab-separated fields of every data line (not starting
/// with `#`) of a VCF.
pub fn each_record(path: &str, mut f: impl FnMut(&[&str]) -> Result<(), Die>) -> Result<(), Die> {
    each_line(path, Utf8::Replace, |line| {
        if line.starts_with('#') {
            return Ok(());
        }
        let fields: Vec<&str> = line.split('\t').collect();
        f(&fields)
    })
}

/// Reads a VCF to EOF and selects the named sample, even in a multisample file.
/// A valid empty body has a complete header. Record counts in newer step 06
/// headers also detect a file cut at a complete line boundary.
pub fn sample_vcf(
    path: &str,
    sample: &str,
    use_single_column: bool,
    mut metadata: impl FnMut(&str),
    mut record: impl FnMut(&[&str], usize) -> Result<(), Die>,
) -> Result<(), Die> {
    const COLUMNS: [&str; 9] = [
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
    ];
    let bad = |reason: &str| Die::one(format!("{path}: VCF for {sample} not assessed: {reason}"));
    let input = og_io::open(path).map_err(|e| bad(&e.to_string()))?;
    let mut lines = Lines::new(input, Utf8::Strict);
    let mut line = String::new();
    let mut header = None;
    let mut expected = None;
    let mut count = 0usize;
    let mut line_no = 0;
    while lines
        .read_line(&mut line)
        .map_err(|e| bad(&e.to_string()))?
    {
        line_no += 1;
        let line = line
            .strip_suffix('\n')
            .ok_or_else(|| bad("unterminated VCF line"))?;
        if line_no == 1 {
            let version = line.strip_prefix("##fileformat=VCFv4.");
            if !version.is_some_and(is_digits) {
                return Err(bad("missing or invalid ##fileformat"));
            }
        }
        if header.is_none() && line.starts_with("##") {
            if let Some(n) = line.strip_prefix("##PGP_CLINVAR_HIT_COUNT=") {
                if expected.is_some() {
                    return Err(bad("duplicate ClinVar record count"));
                }
                expected = Some(
                    n.parse::<usize>()
                        .map_err(|_| bad("invalid ClinVar record count"))?,
                );
            }
            metadata(line);
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if header.is_none() {
            if !fields.starts_with(&COLUMNS) {
                return Err(bad("missing or invalid #CHROM header"));
            }
            let mut seen = std::collections::HashSet::new();
            if fields[9..].iter().any(|s| s.is_empty() || !seen.insert(*s)) {
                return Err(bad("empty or duplicate sample ID in #CHROM header"));
            }
            let index = fields[9..]
                .iter()
                .position(|&s| s == sample)
                // ExpansionHunter uses the BAM filename stem for its sample column.
                // The caller binds a single-sample output to the pedigree ID.
                .or_else(|| (use_single_column && fields.len() == COLUMNS.len() + 1).then_some(0))
                .ok_or_else(|| {
                    bad("sample ID absent from #CHROM header. Supply the correct VCF or use bcftools reheader after verifying the sample's identity")
                })?;
            header = Some((fields.len(), 9 + index));
            continue;
        }
        let (width, index) = header.expect("VCF header checked above");
        if fields.len() != width
            || line.starts_with('#')
            || fields.iter().any(|s| s.is_empty())
            || !fields[1].parse::<u64>().is_ok_and(|pos| pos > 0)
        {
            return Err(bad(&format!("malformed VCF record at line {line_no}")));
        }
        count += 1;
        record(&fields, index)?;
    }
    if header.is_none() {
        return Err(bad("missing #CHROM header"));
    }
    if expected.is_some_and(|n| n != count) {
        return Err(bad("record count disagrees with completed ClinVar screen"));
    }
    Ok(())
}

/// A whole number as Python's `int()` reads a string of ASCII digits (the
/// callers check `isdigit()` first); a value past `i64` is refused.
pub fn int(s: &str, what: &str) -> Result<i64, Die> {
    pycompat::num::parse_int(s)
        .ok()
        .and_then(|v| i64::try_from(v).ok())
        .ok_or_else(|| Die::one(format!("{what}: '{s}' is not a whole number")))
}

/// `str.isdigit()` for ASCII text: not empty, digits only.
pub fn is_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// `info_map`: the `;`-separated `key=value` pairs of an INFO field, a
/// later key over an earlier one.
pub fn info_get<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    let mut found = None;
    for kv in info.split(';') {
        let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
        if k == key {
            found = Some(v);
        }
    }
    found
}
