//! Interpret the Lp(a) markers without assigning an ancestry-specific effect
//! to the person. Reuse these rules when reading older saved summaries.

use pycompat::json::Value;

pub const G_MARKER: &str = "rs10455872";
pub const C_MARKER: &str = "rs3798220";
pub const C_MARKER_CAVEAT: &str =
    "The association of rs3798220 C with Lp(a) differs across study populations (PMID 27831500).";

pub fn allele_copies(status: &str, genotype: &str, allele: &str) -> Option<i128> {
    if status != "called" {
        return None;
    }
    let mut bases = genotype.split(['/', '|']);
    let (a, b) = (bases.next()?, bases.next()?);
    if bases.next().is_some()
        || ![a, b]
            .iter()
            .all(|base| matches!(*base, "A" | "C" | "G" | "T"))
    {
        return None;
    }
    Some(i128::from(a == allele) + i128::from(b == allele))
}

fn field<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    let Value::Object(o) = v else { return None };
    o.get(key)
}

fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    match field(v, key) {
        Some(Value::Str(s)) => s,
        _ => "",
    }
}

pub struct Evidence {
    pub g_copies: Option<i128>,
    pub low_kiv2: bool,
}

impl Evidence {
    pub fn has_signal(&self) -> bool {
        self.g_copies.is_some_and(|n| n > 0) || self.low_kiv2
    }

    pub fn message(&self) -> String {
        let mut reasons = Vec::new();
        if let Some(n) = self.g_copies.filter(|n| *n > 0) {
            reasons.push(format!(
                "{n} G {} at {G_MARKER}",
                if n == 1 { "copy" } else { "copies" }
            ));
        }
        if self.low_kiv2 {
            reasons.push("a low total KIV-2 repeat count".to_owned());
        }
        const MEASURE: &str = "A blood test measures your Lp(a) level.";
        if reasons.is_empty() {
            MEASURE.to_owned()
        } else {
            format!(
                "Associated with higher Lp(a) in studies: {}. {MEASURE}",
                reasons.join(" and ")
            )
        }
    }
}

pub fn evidence(data: &Value) -> Evidence {
    let g_copies = match field(data, "variants") {
        Some(Value::Array(rows)) => rows
            .iter()
            .find(|row| text(row, "rsid") == G_MARKER)
            .and_then(|row| allele_copies(text(row, "status"), text(row, "genotype"), "G")),
        _ => None,
    };
    Evidence {
        g_copies,
        low_kiv2: text(data, "status") == "estimated" && text(data, "class") == "low",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ancestry_dependent_marker_never_triggers_the_signal() {
        let cases = [
            (r#""rs3798220","genotype":"T/C""#, "not assessed", false),
            (r#""rs3798220","genotype":"C/C""#, "not assessed", false),
            (r#""rs10455872","genotype":"A|G""#, "not assessed", true),
            (r#""rs3798220","genotype":"C/C""#, "estimated", true),
        ];
        for (marker, status, signal) in cases {
            let input = pycompat::json::loads(&format!(
                r#"{{"status":"{status}","class":"low","flag":"high","risk_alleles":2,"variants":[{{"rsid":{marker},"status":"called"}}]}}"#
            )).unwrap();
            let checked = evidence(&input);
            assert_eq!(checked.has_signal(), signal);
            assert!(!checked.message().contains(C_MARKER));
        }
    }
}
