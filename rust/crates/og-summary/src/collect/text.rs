//! The small readers the clinical sections (group b) share: a VCF's data
//! lines as cells, INFO and FORMAT as maps, a table whose read errors keep
//! their kind, and Python's way of reading a digit cell.

use crate::{basename, os_error, text_lines};
use pycompat::csv::{DictReader, DictRow, Quoting, Reader};
use pycompat::text::{isdigit, strip};
use std::collections::HashMap;

/// Why a file could not be read: an `OSError` (its `str()`), or a fault of
/// another kind, already written as the section's note.
#[derive(Debug, Clone)]
pub enum ReadError {
    Os(String),
    Other(String),
}

impl ReadError {
    /// The note when the Python wrapped the error in `Unreadable(f"{name}: {e}")`.
    pub fn unreadable(&self, path: &str) -> String {
        match self {
            ReadError::Os(e) => format!("{}: {e}", basename(path)),
            ReadError::Other(n) => n.clone(),
        }
    }

    /// The note of the collector's catch-all: `type(e).__name__: e`.
    pub fn note(&self) -> String {
        match self {
            ReadError::Os(e) => format!("{}: {e}", os_kind(e)),
            ReadError::Other(n) => n.clone(),
        }
    }

    /// `str(e)`, as a message that embeds the error prints it.
    pub fn text(&self) -> String {
        match self {
            ReadError::Os(e) => e.clone(),
            ReadError::Other(n) => n.split_once(": ").map_or(n.clone(), |(_, m)| m.to_owned()),
        }
    }
}

fn os_kind(e: &str) -> &'static str {
    if e == GZ_EOF {
        "EOFError"
    } else if e.contains("No such file") {
        "FileNotFoundError"
    } else if e.contains("Permission denied") {
        "PermissionError"
    } else if e.contains("Is a directory") {
        "IsADirectoryError"
    } else {
        "OSError"
    }
}

/// The lines of a text file (gzip by its magic, universal newlines, bad
/// UTF-8 as U+FFFD), each without its line ending.
pub fn lines(path: &str) -> Result<Vec<String>, ReadError> {
    lines_from(og_io::open(path).map_err(|e| ReadError::Os(os_error(&e, path)))?)
}

pub(super) fn lines_from(reader: impl std::io::BufRead) -> Result<Vec<String>, ReadError> {
    og_io::Lines::new(reader, og_io::Utf8::Replace)
        .map(|line| line.map_err(|e| ReadError::Os(gz_text(&e))))
        .collect()
}

/// Python's gzip on a stream cut short (an `EOFError`).
const GZ_EOF: &str = "Compressed file ended before the end-of-stream marker was reached";

/// gzip's own words for a stream cut short; the reader's otherwise.
fn gz_text(e: &std::io::Error) -> String {
    if e.kind() == std::io::ErrorKind::UnexpectedEof {
        GZ_EOF.to_owned()
    } else {
        e.to_string()
    }
}

/// Calls `f` with each line of a text file in turn (as [`lines`] reads
/// them), never holding the whole file.
pub fn each_line(path: &str, mut f: impl FnMut(&str)) -> Result<(), ReadError> {
    let it = og_io::Lines::new(
        og_io::open(path).map_err(|e| ReadError::Os(os_error(&e, path)))?,
        og_io::Utf8::Replace,
    );
    for l in it {
        f(&l.map_err(|e| ReadError::Os(gz_text(&e)))?);
    }
    Ok(())
}

/// Table lines keep their endings so quoted fields may span lines.
fn table_lines<R: std::io::BufRead>(
    mut lines: og_io::Lines<R>,
) -> impl Iterator<Item = std::io::Result<String>> {
    std::iter::from_fn(move || {
        let mut s = String::new();
        match lines.read_line(&mut s) {
            Ok(true) => Some(Ok(s)),
            Ok(false) => None,
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
                Some(Err(std::io::Error::new(e.kind(), gz_text(&e))))
            }
            Err(e) => Some(Err(e)),
        }
    })
}

fn csv_error(e: pycompat::csv::Error) -> ReadError {
    match e.exception() {
        "OSError" => ReadError::Os(e.to_string()),
        kind => ReadError::Other(format!("{kind}: {e}")),
    }
}

/// A clinical evidence reader decodes each record before selecting the
/// records it needs. A decoding error retains the other records and marks
/// the source incomplete automatically.
#[derive(Default)]
pub(super) struct EvidenceRows {
    rejected: usize,
    first_error: Option<String>,
}

impl EvidenceRows {
    pub(super) fn row<T, E: Into<String>>(&mut self, decoded: Result<T, E>) -> Option<T> {
        match decoded {
            Ok(value) => Some(value),
            Err(reason) => {
                self.rejected += 1;
                self.first_error.get_or_insert_with(|| reason.into());
                None
            }
        }
    }

    pub(super) fn collect<I: IntoIterator, T, E: Into<String>>(
        &mut self,
        input: I,
        decode: impl FnMut(I::Item) -> Result<T, E>,
    ) -> Vec<T> {
        input
            .into_iter()
            .map(decode)
            .filter_map(|row| self.row(row))
            .collect()
    }

    /// Decode each data line before applying any source-specific selection.
    pub(super) fn lines(
        &mut self,
        path: &str,
        mut decode: impl FnMut(&str) -> Result<(), String>,
    ) -> Result<(), String> {
        let lines = og_io::Lines::new(
            og_io::open(path).map_err(|e| os_error(&e, path))?,
            og_io::Utf8::Strict,
        );
        for line in lines {
            self.row(decode(&line.map_err(|e| gz_text(&e))?));
        }
        Ok(())
    }

    pub(super) fn table<T>(
        &mut self,
        path: &str,
        required: &[&str],
        mut decode: impl FnMut(DictRow) -> Result<T, String>,
    ) -> Result<Vec<T>, String> {
        let header = columns(path).map_err(|e| e.text())?;
        if required.iter().any(|k| !header.iter().any(|h| h == k)) {
            return Err(format!("required columns: {}", required.join(", ")));
        }
        let data = rows(path).map_err(|e| e.text())?;
        Ok(self.collect(data, |row| {
            if row.cells().len() != header.len() {
                return Err("a table row has the wrong number of fields".into());
            }
            decode(row)
        }))
    }

    pub(super) fn diagnostic(&self) -> Option<String> {
        self.first_error
            .as_ref()
            .map(|why| format!("{} malformed row(s) ({why})", self.rejected))
    }
}

/// The required VCF fields and the optional FORMAT/sample cells, without a heap allocation.
pub(super) fn vcf_record(line: &str) -> Result<([&str; 8], &str), &'static str> {
    let mut fields = line.splitn(9, '\t');
    let mut required = [""; 8];
    for cell in &mut required {
        *cell = fields
            .next()
            .ok_or("a VCF record has fewer than eight fields")?;
    }
    Ok((required, fields.next().unwrap_or_default()))
}

pub(super) fn vcf_fields(line: &str) -> Result<Vec<&str>, &'static str> {
    let (required, rest) = vcf_record(line)?;
    let mut fields = required.to_vec();
    if !rest.is_empty() {
        fields.extend(rest.split('\t'));
    }
    Ok(fields)
}

/// The rows of a tab-separated table with a header (`csv.DictReader`).
pub fn rows(path: &str) -> Result<Vec<DictRow>, ReadError> {
    rows_from(og_io::open(path).map_err(|e| ReadError::Os(os_error(&e, path)))?)
}

pub(super) fn rows_from(reader: impl std::io::BufRead) -> Result<Vec<DictRow>, ReadError> {
    let lines = table_lines(og_io::Lines::new(reader, og_io::Utf8::Replace));
    DictReader::new(lines, '\t', Quoting::Minimal)
        .collect::<Result<Vec<_>, _>>()
        .map_err(csv_error)
}

/// The header of a table as `csv.reader`'s first row reads it.
pub fn columns(path: &str) -> Result<Vec<String>, ReadError> {
    let lines = table_lines(text_lines(path).map_err(ReadError::Os)?);
    Reader::new(lines, '\t', Quoting::Minimal)
        .next()
        .transpose()
        .map(Option::unwrap_or_default)
        .map_err(csv_error)
}

/// `row.get(key)` where a missing key and a short row both read as `None`.
pub fn cell<'a>(row: &'a DictRow, key: &str) -> Option<&'a str> {
    row.get(key).flatten()
}

/// `row.get(key) or ""`.
pub fn cell_or<'a>(row: &'a DictRow, key: &str) -> &'a str {
    cell(row, key).unwrap_or("")
}

/// `(row.get(key) or "").strip()`.
pub fn stripped<'a>(row: &'a DictRow, key: &str) -> &'a str {
    strip(cell_or(row, key), None)
}

/// `row[key]`: a `KeyError` note when the table has no such column. A
/// short row gives `None`.
pub fn need<'a>(row: &'a DictRow, key: &str) -> Result<Option<&'a str>, String> {
    row.get(key)
        .ok_or_else(|| format!("KeyError: {}", crate::repr(key)))
}

/// `int(x) if x.isdigit() else None`.
pub fn digits(x: Option<&str>) -> Option<i128> {
    x.filter(|v| isdigit(v)).and_then(|v| crate::int(v).ok())
}

/// `info_map`: a VCF INFO field as a map, a later key over an earlier one.
pub fn info_map(field: &str) -> HashMap<&str, &str> {
    field
        .split(';')
        .map(|kv| kv.split_once('=').unwrap_or((kv, "")))
        .collect()
}

/// `dict(zip(FORMAT.split(":"), SAMPLE.split(":")))`.
pub fn format_map<'a>(fmt: &'a str, sample: &'a str) -> HashMap<&'a str, &'a str> {
    fmt.split(':').zip(sample.split(':')).collect()
}

/// One FORMAT field of the first sample, `None` when absent, empty or `.`.
pub fn gt_field(r: &[String], key: &str) -> Option<String> {
    if r.len() < 10 {
        return None;
    }
    format_map(&r[8], &r[9])
        .get(key)
        .filter(|v| !v.is_empty() && **v != ".")
        .map(|v| (*v).to_owned())
}

/// The GT of the first sample, `""` without one.
pub fn gt_of(r: &[String]) -> &str {
    r.get(9).map_or("", |s| s.split(':').next().unwrap_or(""))
}

/// `int(r[1])`, as the note of the collector's catch-all when it is not one.
pub fn pos(r: &[String]) -> Result<i128, String> {
    crate::int(&r[1]).map_err(|e| format!("ValueError: {e}"))
}

/// Python's `max()` over floats: the first of the largest, NaN kept only
/// when it comes first.
pub fn py_max(xs: impl IntoIterator<Item = f64>) -> Option<f64> {
    xs.into_iter().fold(None, |best, x| match best {
        Some(b) if x.partial_cmp(&b) != Some(std::cmp::Ordering::Greater) => Some(b),
        _ => Some(x),
    })
}

/// `os.path.relpath(path, base)` for a path found under `base`.
pub fn relpath(base: &str, path: &str) -> String {
    let b = base.trim_end_matches('/');
    path.strip_prefix(b)
        .and_then(|r| r.strip_prefix('/'))
        .unwrap_or(path)
        .to_owned()
}

/// `os.path.dirname(p)`.
pub fn dirname(p: &str) -> &str {
    p.rfind('/').map_or("", |i| &p[..i])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

    #[test]
    fn quoted_columns_match_the_row_keys() {
        let d = Dir::new("text-columns");
        for header in [
            "\"chrom\"\tstart\tend",
            "\"a\tb\"\t\"a\"\"b\"\t\"a\nb\"",
            "\"\"\tstart\tend",
        ] {
            let p = d.put("quoted.tsv", format!("{header}\n1\t2\t3\n").as_bytes());
            let r = rows(&p).unwrap();
            let keys: Vec<_> = r[0].iter().map(|(k, _)| k.to_owned()).collect();
            assert_eq!(columns(&p).unwrap(), keys, "{header}");
        }
    }

    #[test]
    fn columns_read_only_the_first_record() {
        let d = Dir::new("text-first-record");
        // A row is larger than the CSV field limit. Reading the header
        // must not parse or retain that unrelated row.
        let p = d.put(
            "large.tsv",
            format!("\"chrom\"\tstart\n{}\t1\n", "a".repeat(140_000)).as_bytes(),
        );
        assert_eq!(columns(&p).unwrap(), ["chrom", "start"]);
        for (header, expected) in [
            ("", vec![]),
            ("\n", vec![]),
            ("\"\"\n", vec![""]),
            ("\"chrom\"\tstart", vec!["chrom", "start"]),
        ] {
            let p = d.put("empty.tsv", header.as_bytes());
            assert_eq!(columns(&p).unwrap(), expected);
        }
    }

    #[test]
    fn a_table_cut_short_is_python_s_eof_error() {
        let d = Dir::new("text-cut");
        let body = "A\tB\n".to_owned() + &"1\t2\n".repeat(2000);
        let full = std::fs::read(d.put_gz("t.tsv.gz", &body)).unwrap();
        for n in [30, full.len() / 2, full.len() - 4] {
            let p = d.put("cut.tsv.gz", &full[..n]);
            let e = rows(&p).unwrap_err();
            assert_eq!(e.unreadable(&p), format!("cut.tsv.gz: {GZ_EOF}"), "{n}");
            assert_eq!(e.note(), format!("EOFError: {GZ_EOF}"), "{n}");
        }
    }
}
