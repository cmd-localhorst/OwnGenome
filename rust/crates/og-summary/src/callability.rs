//! The step 16b cutoff and the percentage shown for its measurements.

use pycompat::fmt::{fixed, round};
use pycompat::json::{self, JsonError, Value};
use std::cmp::Ordering;

const MIN_NUMERATOR: u128 = 9;
const MIN_DENOMINATOR: u128 = 10;
const CUTOFF_DECIMAL_PLACES: i64 = 15;
/// The validation message for a saved cutoff outside the supported range or precision.
pub const CUTOFF_ERROR: &str =
    "callability.min_share must be between 0 and 1 with at most 15 decimal places";
const DISPLAY_DECIMALS: usize = 1;
const DISPLAY_STEP: f64 = 0.1;
const DISPLAY_STEP_SHARE: f64 = DISPLAY_STEP / 100.0;

/// The cutoff carried in summary.json.
pub const CALLABLE_SHARE: f64 = MIN_NUMERATOR as f64 / MIN_DENOMINATOR as f64;

/// Read a saved summary. Check the original cutoff token before converting
/// it to a float can conceal unsupported precision.
pub fn load_summary(text: &str) -> Result<Value, JsonError> {
    json::loads_with_field_check(
        text,
        &["sections", "callability", "data", "min_share"],
        check_cutoff,
    )
}

fn check_cutoff(token: &str, value: &Value) -> Result<(), &'static str> {
    match value {
        Value::Float(n) if (0.0..=1.0).contains(n) => {}
        Value::Int(0 | 1) => return Ok(()),
        _ => return Err(CUTOFF_ERROR),
    }
    let (mantissa, exponent) = token.split_once(['e', 'E']).unwrap_or((token, "0"));
    if mantissa.bytes().all(|b| !matches!(b, b'1'..=b'9')) {
        return Ok(());
    }
    let exponent = exponent.parse::<i64>().map_err(|_| CUTOFF_ERROR)?;
    let (integer, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let fraction = fraction.trim_end_matches('0');
    // An exponent moves the point, so zeros in the integer can matter too.
    let decimal_places = if fraction.is_empty() {
        integer.trim_end_matches('0').len() as i64 - integer.len() as i64
    } else {
        fraction.len() as i64
    };
    if decimal_places > exponent.saturating_add(CUTOFF_DECIMAL_PLACES) {
        return Err(CUTOFF_ERROR);
    }
    Ok(())
}

/// The saved run status for a gene with a dedicated caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OwnerStatus {
    /// The caller left a result for this run.
    Ran,
    /// The caller left no result.
    NotRun,
    /// The saved result predates this run.
    Earlier,
    /// An older summary or an unrecognized status gives no run evidence.
    Unknown,
}

impl OwnerStatus {
    /// Read a saved gene row. Only an explicit `ran` is a current result.
    pub fn from_row(row: &Value) -> Self {
        let Value::Object(fields) = row else {
            return Self::Unknown;
        };
        match fields.get("owner_status") {
            Some(Value::Str(status)) => match status.as_str() {
                "ran" => Self::Ran,
                "not run" => Self::NotRun,
                "from an earlier run" => Self::Earlier,
                _ => Self::Unknown,
            },
            _ => Self::Unknown,
        }
    }

    pub fn word(self) -> &'static str {
        match self {
            Self::Ran => "ran",
            Self::NotRun => "not run",
            Self::Earlier => "from an earlier run",
            Self::Unknown => "unknown",
        }
    }
}

#[derive(Default)]
pub struct OwnerCounts {
    pub ran: usize,
    pub no_result: usize,
    pub unknown: usize,
}

impl OwnerCounts {
    pub fn from_rows<'a>(rows: impl IntoIterator<Item = &'a Value>) -> Self {
        let mut counts = Self::default();
        for row in rows {
            match OwnerStatus::from_row(row) {
                OwnerStatus::Ran => counts.ran += 1,
                OwnerStatus::NotRun | OwnerStatus::Earlier => counts.no_result += 1,
                OwnerStatus::Unknown => counts.unknown += 1,
            }
        }
        counts
    }
}

#[derive(Clone, Copy)]
pub(crate) struct CallableBases {
    callable: u64,
    total: u64,
}

impl CallableBases {
    pub(crate) fn new(callable: i128, total: i128) -> Option<Self> {
        let callable = u64::try_from(callable).ok()?;
        let total = u64::try_from(total).ok()?;
        (callable <= total).then_some(Self { callable, total })
    }

    /// Empty intervals are unread. Widen the products before comparing them.
    pub(crate) fn is_read(self) -> bool {
        self.total != 0
            && u128::from(self.callable) * MIN_DENOMINATOR >= u128::from(self.total) * MIN_NUMERATOR
    }

    /// Rank the original fractions, treating an empty interval as zero.
    pub(crate) fn compare_share(self, other: Self) -> Ordering {
        let left = u128::from(self.callable) * u128::from(other.total.max(1));
        let right = u128::from(other.callable) * u128::from(self.total.max(1));
        left.cmp(&right)
    }

    /// Keep the existing wire precision unless rounding would change the
    /// cutoff verdict or hide a nonzero callable-base count.
    pub(crate) fn summary_share(self) -> f64 {
        let read = self.is_read();
        let share = self.callable as f64 / self.total.max(1) as f64;
        let rounded = round(share, 4).unwrap_or(share);
        if self.callable != 0 && rounded == 0.0 {
            share
        } else if !read && rounded == CALLABLE_SHARE {
            share.min(CALLABLE_SHARE.next_down())
        } else {
            rounded
        }
    }
}

/// Read the zero/nonzero count distinction from the wire share. The
/// collector preserves it even when rounding would erase a positive count.
pub fn has_callable_bases(share: f64) -> bool {
    share > 0.0
}

/// Format a measured share at one decimal place. Preserve its side of the
/// cutoff and show positive shares under one display step as a bound.
pub fn format_percent(share: f64, min_share: f64) -> String {
    if has_callable_bases(share) && share < DISPLAY_STEP_SHARE {
        // If the cutoff is itself below one display step, include it so
        // the bound still tells the reader which side the measurement is on.
        if min_share > 0.0 && min_share < DISPLAY_STEP_SHARE {
            let cutoff = format_cutoff(min_share);
            if share < min_share {
                return format!("<{cutoff}");
            }
            return format!("≥{cutoff}% and <{DISPLAY_STEP}");
        }
        return format!("<{DISPLAY_STEP}");
    }
    let rounded = fixed(share * 100.0, DISPLAY_DECIMALS);
    // Convert the displayed decimal to a share in one parse. Dividing a
    // parsed float by 100 would make 87.6% compare below the saved 0.876.
    let Ok(shown_share) = format!("{rounded}e-2").parse::<f64>() else {
        return rounded;
    };
    let adjustment = match (share < min_share, shown_share < min_share) {
        (true, false) => -1.0,
        (false, true) => 1.0,
        _ => return rounded,
    };
    let Ok(shown) = rounded.parse::<f64>() else {
        return rounded;
    };
    fixed(shown + adjustment * DISPLAY_STEP, DISPLAY_DECIMALS)
}

/// State the saved cutoff as a percent with all its decimal digits.
pub fn format_cutoff(min_share: f64) -> String {
    let saved = min_share.to_string();
    let Some(fraction) = saved.strip_prefix("0.") else {
        return fixed(min_share * 100.0, 0);
    };
    let digits = format!("{fraction:0<2}");
    let (whole, rest) = digits.split_at(2);
    let whole = whole.trim_start_matches('0');
    let whole = if whole.is_empty() { "0" } else { whole };
    if rest.is_empty() {
        whole.to_owned()
    } else {
        format!("{whole}.{rest}")
    }
}
