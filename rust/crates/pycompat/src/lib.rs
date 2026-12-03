//! Python-exact primitives for the Rust ports of OwnGenome's Python tools.
//!
//! Every function here returns the bytes CPython 3.15 returns for the same
//! input, except for the known limits in `docs/rust.md`, where it returns an
//! error instead. The differential test (`og/src/probe.rs`, module `vectors`)
//! checks that against what the isolated interpreter in the pinned `PYTHON_IMAGE` answered,
//! committed in `tests/rust/vectors/pycompat`.
//!
//! - [`fmt`]: `repr(float)`, the `f`, `e`, `g` and `%` format types, `{:,}`,
//!   zero padding, `ljust`/`rjust`, `round(x)` and `round(x, n)`.
//! - [`num`]: `float(str)`, `int(str)`, `math.fsum` and the builtin `sum`.
//! - [`json`]: `json.dumps` and a `json.loads` with Python's leniency.
//! - [`csv`]: `csv.writer`, `csv.reader` and `csv.DictReader` for the
//!   default dialect.
//! - [`mtime`]: float mtimes, `glob.glob` in its order, `max()` by mtime and
//!   `sorted()` of paths.
//! - [`text`]: `str.split`, `strip`, the Unicode classes, `upper`/`lower`,
//!   code-point slices and `html.escape`.
//! - [`stats`]: `statistics.median`, `fmean` and `variance`.
//! - [`value`]: `bool()`, `str()`, `repr()` and `d.get(k) or default` over
//!   JSON values.

pub mod csv;
pub mod fmt;
pub mod json;
#[cfg(unix)]
pub mod mtime;
pub mod num;
pub mod stats;
pub mod text;
pub mod value;

#[cfg(all(test, feature = "planted-failure"))]
mod planted {
    /// Always fails. CI runs it with `--features planted-failure` and
    /// requires a red result, so a test runner that reports nothing cannot
    /// pass for a green one.
    #[test]
    fn planted_failure() {
        assert_eq!(crate::fmt::repr(0.1), "0.2", "planted failure");
    }
}
