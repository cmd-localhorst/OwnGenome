//! The couple table and report: what two partners' findings in one gene
//! mean for a child, gene by gene, then in words.

use crate::findings::{DEPTH_MIN, Finding, SV_MIN_SIZE};
use crate::list::{CarrierList, Dominant, Gene, Inheritance};
use og_summary::collect::acmg::words;
use std::collections::{BTreeSet, HashMap};

/// The columns of the couple table, in order.
pub const TABLE_COLUMNS: [&str; 12] = [
    "gene",
    "inheritance",
    "lists",
    "condition",
    "result",
    "offspring_risk",
    "partner_a",
    "findings_a",
    "partner_b",
    "findings_b",
    "explanation",
    "genotype_model",
];

/// What a gene's findings mean for the couple, in table order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Outcome {
    /// Both partners have a finding in the same gene.
    Shared,
    /// A change in an X-linked gene.
    XLinked,
    /// Only one partner has a finding.
    OnePartner,
}

impl Outcome {
    pub fn code(self) -> &'static str {
        match self {
            Outcome::Shared => "shared",
            Outcome::XLinked => "x_linked",
            Outcome::OnePartner => "one_partner",
        }
    }
}

/// One row of the couple table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub gene: String,
    pub inheritance: &'static str,
    pub lists: String,
    pub condition: String,
    pub outcome: Outcome,
    pub risk: String,
    pub partner_a: String,
    pub findings_a: String,
    pub partner_b: String,
    pub findings_b: String,
    pub explanation: String,
    pub genotype_model: &'static str,
}

impl Row {
    fn cells(&self) -> [&str; 12] {
        [
            &self.gene,
            self.inheritance,
            &self.lists,
            &self.condition,
            self.outcome.code(),
            &self.risk,
            &self.partner_a,
            &self.findings_a,
            &self.partner_b,
            &self.findings_b,
            &self.explanation,
            self.genotype_model,
        ]
    }
}

/// `1 in 4`, `1 in 2`, `every`.
fn odds(quarters: u8) -> &'static str {
    match quarters {
        1 => "1 in 4",
        2 => "1 in 2",
        _ => "every",
    }
}

fn two_copies(f: &[&Finding]) -> bool {
    f.iter().any(|x| x.copies == 2)
}

/// The panel supplies a mode for its named disease. Match the complete
/// disease name or an explicitly curated alias/identifier for that pair.
fn panel_condition(g: &Gene, f: &Finding) -> bool {
    let Some(c) = &f.condition else { return false };
    let name = words(&c.name);
    if !name.is_empty() && !g.condition.contains("; and ") && name == words(&g.condition) {
        return true;
    }
    let (aliases, ids): (&[&str], &[&str]) =
        match (g.name.as_str(), g.condition.as_str(), g.inheritance) {
            ("GJB2", "Nonsyndromic hearing loss, recessive (DFNB1A)", Inheritance::Ar) => (
                &[
                    "deafness autosomal recessive 1a",
                    "deafness autosomal recessive 1a dfnb1a",
                    "dfnb1a",
                ],
                &["OMIM:220290"],
            ),
            ("PCDH19", "PCDH19 clustering epilepsy", Inheritance::Xld) => (
                &[
                    "epilepsy female restricted with intellectual disability",
                    "developmental and epileptic encephalopathy 9",
                    "epileptic encephalopathy early infantile 9",
                ],
                &["OMIM:300088"],
            ),
            ("MECP2", "Atypical Rett syndrome; and 4 others", Inheritance::Xld) => {
                (&["rett syndrome"], &["OMIM:312750"])
            }
            ("CFTR", "Cystic fibrosis", Inheritance::Ar) => (&[], &["OMIM:219700"]),
            _ => return false,
        };
    aliases.contains(&name.as_str())
        || (name.is_empty() && c.ids.iter().any(|id| ids.contains(&id.as_str())))
}

/// Exactly one supported allele per parent avoids a point estimate when
/// phase, call quality, gene–disease assignment, or mechanism is unresolved.
fn supports_model(g: &Gene, f: &[&Finding]) -> bool {
    f.is_empty()
        || matches!(f, [one]
        if one.modelable_gt && !one.low && one.hypomorph.is_none() && panel_condition(g, one))
}

fn ar_row(g: &Gene, fa: &[&Finding], fb: &[&Finding]) -> (String, String) {
    let half = |f: &[&Finding]| if two_copies(f) { 2u8 } else { 1 };
    let quarters = half(fa) * half(fb);
    let risk = if quarters == 4 {
        "both changes in every pregnancy (conditional)".to_owned()
    } else {
        format!("{} inherit both changes (conditional)", odds(quarters))
    };
    let why = format!(
        "This model assumes each parent passes on a confirmed {} allele for {} according to their genotype. The chance of symptoms depends on the allele combination and penetrance.",
        g.name, g.condition
    );
    (risk, why)
}

fn pcdh19_lines(who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    let (risk, transmission) = match sex {
        Some("female") if two_copies(f) => (
            "each child inherits a change",
            "Each child inherits a PCDH19 change if both maternal copies carry it.",
        ),
        Some("female") => (
            "each child 1 in 2 to inherit",
            "Each daughter and each son has a 1 in 2 chance of inheriting the maternal PCDH19 change.",
        ),
        Some("male") => (
            "every daughter inherits",
            "Every daughter inherits the paternal PCDH19 change. Sons inherit the paternal Y.",
        ),
        _ => (
            "transmission unresolved",
            "The pedigree lacks the information needed to model transmission.",
        ),
    };
    (
        format!("{who}: {risk}"),
        format!(
            "{who}: {transmission} PCDH19-related epilepsy typically affects heterozygous females and can affect mosaic males. Nonmosaic hemizygous males are usually spared and can pass the change to daughters."
        ),
    )
}

fn fmr1_lines(who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    let (risk, why) = match (sex, f) {
        (Some("female"), [r]) if r.fmr1_repeat == Some(2) && r.modelable_gt && r.copies > 0 => {
            let transmission = if r.copies == 2 {
                "Each child inherits one of the two expanded maternal alleles"
            } else {
                "Each child has a 1 in 2 chance of inheriting the expanded maternal allele"
            };
            let mut why = format!("{transmission} if the estimate is confirmed.");
            if r.fmr1_premutations > 0 {
                why.push_str(" A maternal premutation can expand to a full mutation. The chance depends on repeat length and AGG interruptions.");
            }
            if r.copies > r.fmr1_premutations {
                why.push_str(" A maternally inherited full mutation can cause fragile X syndrome.");
            }
            (format!("{who}: expanded allele transmission, conditional"), why)
        }
        (Some("male"), [r]) if r.fmr1_repeat == Some(1) && r.modelable_gt && r.copies == 1 => (
            format!("{who}: paternal X to daughters, conditional"),
            if r.fmr1_premutations == 1 {
                "Each daughter inherits the paternal X. Sons inherit the paternal Y. A paternal premutation usually stays in the premutation range."
            } else {
                "Each daughter inherits the paternal X. Sons inherit the paternal Y. A paternal full-mutation-range result in blood needs clinical testing before interpreting the transmitted repeat size."
            }.to_owned(),
        ),
        _ => (
            format!("{who}: transmission unresolved"),
            "The available call, repeat interval, or pedigree does not support estimating transmission.".to_owned(),
        ),
    };
    (
        risk,
        format!(
            "{who}: {why} A full mutation can cause fragile X syndrome in either sex. Establishing syndrome risk requires clinical repeat sizing and assessment of methylation and mosaicism."
        ),
    )
}

/// One partner's lines for an X-linked dominant gene: the risk and the
/// explanation. A child who inherits the change can be affected, a
/// daughter as well as a son.
fn xld_lines(
    g: &Gene,
    condition: &str,
    who: &str,
    sex: Option<&str>,
    f: &[&Finding],
) -> (String, String) {
    match sex {
        Some("female") if two_copies(f) => (
            format!("{who}: every child, can be affected"),
            format!(
                "{who} carries the change in {} on both X chromosomes (X-linked dominant: {}): every son and \
                 every daughter inherits it and can be affected.",
                g.name, condition
            ),
        ),
        Some("female") => (
            format!("{who}: each child 1 in 2, can be affected"),
            format!(
                "{who} carries a change in {} on one X chromosome (X-linked dominant: {}). Each child has a 1 in \
                 2 chance of inheriting it, and a daughter or a son who inherits it can be affected; {who} can \
                 have signs herself.",
                g.name, condition
            ),
        ),
        Some("male") => (
            format!("{who}: every daughter, can be affected"),
            format!(
                "{who} has a change in {} on his X chromosome (X-linked dominant: {}). Every daughter inherits it \
                 and can be affected; a son gets his Y chromosome, not this X.",
                g.name, condition
            ),
        ),
        _ => (
            format!("{who}: sex unknown"),
            format!(
                "{who} has a change in {} (X-linked dominant: {}). The pedigree gives no sex for {who}, so the \
                 chance for sons and daughters cannot be said.",
                g.name, condition
            ),
        ),
    }
}

/// One partner's lines for a supported X-linked recessive condition.
fn xlr_lines(g: &Gene, who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    match sex {
        Some("female") if two_copies(f) => (
            format!("{who}: every child inherits"),
            format!(
                "{who} has a change on both X chromosomes. Every child inherits a change. Sons can develop {} and daughters' symptoms depend on their genotype and expression.",
                g.condition
            ),
        ),
        Some("female") => (
            format!("{who}: each child 1 in 2 to inherit"),
            format!(
                "{who} has a change in {} on one X chromosome. Each child has a 1 in 2 chance of inheriting it. Sons who inherit it can develop {}.",
                g.name, g.condition
            ),
        ),
        Some("male") => (
            format!("{who}: every daughter inherits"),
            format!(
                "{who} has a change in {} on his X chromosome. Every daughter inherits it. Sons inherit the paternal Y.",
                g.name
            ),
        ),
        _ => (
            format!("{who}: transmission unresolved"),
            format!(
                "The pedigree gives no sex for {who}, so transmission of the X chromosome is unresolved."
            ),
        ),
    }
}

/// The daughters' risk when a female and a male partner both carry a change
/// in one X-linked recessive gene: each daughter gets the father's X, so she
/// is affected when she also gets a changed X from her mother. `None` for
/// any other pair, and for an X-linked dominant gene, whose lines already
/// say a daughter can be affected.
fn xlr_both(
    g: &Gene,
    partners: [(&str, Option<&str>, &Vec<&Finding>); 2],
) -> Option<(String, String)> {
    if g.inheritance == Inheritance::Xld
        || matches!(g.name.as_str(), "FMR1" | "PCDH19")
        || partners.iter().any(|(_, _, f)| f.is_empty())
    {
        return None;
    }
    let of = |want: &str| {
        partners
            .iter()
            .find(|(_, s, _)| *s == Some(want))
            .map(|(w, _, f)| (*w, f.as_slice()))
    };
    let ((mother, fm), (father, _)) = (of("female")?, of("male")?);
    Some(if two_copies(fm) {
        (
            "every daughter can be affected".to_owned(),
            format!(
                "Both partners carry a change in {}: every daughter inherits a changed X from each parent and \
                 can have {}.",
                g.name, g.condition
            ),
        )
    } else {
        (
            "daughters 1 in 2, can be affected".to_owned(),
            format!(
                "Both partners carry a change in {}: every daughter inherits {father}'s changed X, and has a 1 \
                 in 2 chance of inheriting {mother}'s too; a daughter with both can have {}.",
                g.name, g.condition
            ),
        )
    })
}

fn joined(f: &[&Finding]) -> String {
    if f.is_empty() {
        ".".to_owned()
    } else {
        f.iter()
            .map(|x| x.text.as_str())
            .collect::<Vec<_>>()
            .join("; ")
    }
}

/// The rows of the couple table: shared genes first, then X-linked, then
/// the rest, each by gene. A hypomorph is included for review if the other
/// partner has a finding in the same gene.
pub fn screen_couple(
    a: &str,
    b: &str,
    sexes: &HashMap<String, Option<String>>,
    found: &HashMap<String, Vec<Finding>>,
    list: &CarrierList,
) -> Vec<Row> {
    let none = Vec::new();
    let of = |s: &str| found.get(s).unwrap_or(&none);
    let full = |s: &str| -> BTreeSet<&str> {
        of(s)
            .iter()
            .filter(|x| x.hypomorph.is_none())
            .map(|x| x.gene.as_str())
            .collect()
    };
    let (full_a, full_b) = (full(a), full(b));
    let sex = |s: &str| sexes.get(s).and_then(|x| x.as_deref());
    let mut rows = Vec::new();
    for name in full_a.union(&full_b) {
        let Some(g) = list.get(name) else { continue };
        let pick = |s: &str, other: &BTreeSet<&str>| -> Vec<&Finding> {
            of(s)
                .iter()
                .filter(|x| x.gene == *name && (x.hypomorph.is_none() || other.contains(name)))
                .collect()
        };
        let (fa, fb) = (pick(a, &full_b), pick(b, &full_a));
        let shared = !fa.is_empty() && !fb.is_empty();
        let x_linked = g.inheritance.x_linked();
        let outcome = if x_linked {
            Outcome::XLinked
        } else if shared {
            Outcome::Shared
        } else {
            Outcome::OnePartner
        };
        // An XL row with a separate dominant flag does not identify the
        // applicable X-linked mode for every disorder in that gene.
        let supported = !(g.inheritance == Inheritance::Xl && g.dominant == Dominant::XLinked)
            && supports_model(g, &fa)
            && supports_model(g, &fb);
        let condition =
            if g.name == "MECP2" && g.condition == "Atypical Rett syndrome; and 4 others" {
                "Rett syndrome"
            } else {
                g.condition.as_str()
            };
        let repeat = g.name == "FMR1" && fa.iter().chain(&fb).any(|f| f.fmr1_repeat.is_some());
        let genotype_model = if supported
            && !x_linked
            && shared
            && g.dominant == Dominant::No
            && !two_copies(&fa)
            && !two_copies(&fb)
        {
            "ar_het_cross"
        } else {
            "."
        };
        let (risk, why) = if repeat || (supported && x_linked && g.name != "FMR1") {
            let mut parts: Vec<(String, String)> = [(a, &fa), (b, &fb)]
                .into_iter()
                .filter(|(_, f)| !f.is_empty())
                .map(|(who, f)| {
                    if repeat {
                        fmr1_lines(who, sex(who), f)
                    } else if g.name == "PCDH19" {
                        pcdh19_lines(who, sex(who), f)
                    } else if g.inheritance == Inheritance::Xld {
                        xld_lines(g, condition, who, sex(who), f)
                    } else {
                        xlr_lines(g, who, sex(who), f)
                    }
                })
                .collect();
            if !repeat && let Some(part) = xlr_both(g, [(a, sex(a), &fa), (b, sex(b), &fb)]) {
                parts.push(part);
            }
            (
                parts
                    .iter()
                    .map(|p| p.0.as_str())
                    .collect::<Vec<_>>()
                    .join("; "),
                parts
                    .iter()
                    .map(|p| p.1.as_str())
                    .collect::<Vec<_>>()
                    .join(" "),
            )
        } else if supported && shared && !x_linked {
            ar_row(g, &fa, &fb)
        } else if supported && !x_linked {
            let who = if fa.is_empty() { b } else { a };
            (
                "one partner with a finding".to_owned(),
                format!(
                    "{who} has a finding for {}. A recessive assessment also depends on what the other partner carries and what this screen can detect.",
                    g.condition
                ),
            )
        } else {
            let mut why = format!(
                "Review the {} findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.",
                g.name
            );
            if fa.iter().chain(&fb).any(|f| f.hypomorph.is_some()) {
                why.push_str(" A low-function allele needs condition- and haplotype-specific interpretation.");
            }
            if fa.iter().chain(&fb).any(|f| f.low) {
                why.push_str(" A low-confidence call needs confirmation.");
            }
            if fa.len() > 1 || fb.len() > 1 {
                why.push_str(" Multiple findings in one partner may require phasing.");
            }
            ("condition-specific review".to_owned(), why)
        };
        rows.push(Row {
            gene: (*name).to_owned(),
            inheritance: if repeat {
                "X-repeat"
            } else if supported {
                g.inheritance.code()
            } else {
                "."
            },
            lists: g.lists.clone(),
            condition: if supported || repeat {
                condition.to_owned()
            } else {
                "Condition-specific review".to_owned()
            },
            outcome,
            risk,
            partner_a: a.to_owned(),
            findings_a: joined(&fa),
            partner_b: b.to_owned(),
            findings_b: joined(&fb),
            explanation: why,
            genotype_model,
        });
    }
    rows.sort_by(|x, y| (x.outcome, &x.gene).cmp(&(y.outcome, &y.gene)));
    rows
}

/// The couple table as text: a header, then a line per row. A tab or a
/// newline inside a cell reads as a space.
pub fn table(rows: &[Row]) -> String {
    let mut out = TABLE_COLUMNS.join("\t");
    out.push('\n');
    for r in rows {
        let cells: Vec<String> = r
            .cells()
            .iter()
            .map(|c| c.replace(['\t', '\n'], " "))
            .collect();
        out.push_str(&cells.join("\t"));
        out.push('\n');
    }
    out
}

/// What the screen does not see, whatever the inputs.
fn residual() -> [String; 9] {
    [
        "Changes ClinVar does not list as pathogenic or likely pathogenic: a new loss-of-function change, or one \
         of uncertain significance, is not counted."
            .to_owned(),
        "Genes outside the carrier list (assets/carrier_genes.tsv).".to_owned(),
        "SMN1 silent carriers: two copies on one chromosome and none on the other read as two copies.".to_owned(),
        "Changes in genes with a near-identical copy (HBA1 and HBA2, CYP21A2, GBA1, SMN1): short reads place them \
         poorly, and a gene conversion is not seen. A deletion there counts only when Delly calls it; for CYP21A2, \
         step 35's table (--cyp21a2) adds the 30 kb chimeric deletion and conversions at six of its pseudogene \
         variant sites, nothing else."
            .to_owned(),
        "Repeat expansions other than FMR1 and FXN, and the exact size of a long FMR1 or FXN allele: short reads \
         do not span it."
            .to_owned(),
        format!(
            "Deletions Delly does not call, deletions longer than {DEPTH_MIN} bp that read depth (Delly's RDCN) does \
             not confirm, duplications, inversions and insertions."
        ),
        format!(
            "Delly deletions shorter than {SV_MIN_SIZE} bp: they count only when the small-variant caller also calls \
             them and ClinVar lists them, so one it misses is missed here."
        ),
        format!(
            "With AnnotSV's benign set, a deletion that matches a common one there (1% or more, {}% reciprocal \
             overlap) is not counted: a rare pathogenic deletion at the same place as a common one is missed.",
            crate::findings::COMMON_OVERLAP_PERCENT
        ),
        "Low-level mosaicism, and whether two changes of one person in one gene sit on the same copy.".to_owned(),
    ]
}

const COUNSEL: &str = "This is a screen, not a diagnosis, and not medical advice. Before acting on a result, or on \
its absence, see a genetic counsellor: a clinical carrier test confirms a finding, and the counsellor can say what a \
negative screen leaves out for your ancestry.";

/// What was read for one partner, for the report's table.
#[derive(Debug, Clone, Default)]
pub struct Assessed {
    pub clinvar: String,
    pub delly: String,
    pub smn: String,
    pub eh: String,
}

/// Everything the report of one couple says.
pub struct Report<'a> {
    pub a: &'a str,
    pub b: &'a str,
    pub sexes: &'a HashMap<String, Option<String>>,
    pub rows: &'a [Row],
    pub assessed: &'a HashMap<String, Assessed>,
    pub gaps: &'a [String],
    pub genes: usize,
    pub common: &'a str,
    pub cn: &'a [String],
    pub shared_cn: &'a [String],
}

impl Report<'_> {
    fn section(&self, out: &mut Vec<String>, title: &str, keep: Outcome, none: &str) {
        out.push(format!("## {title}"));
        out.push(String::new());
        let sel: Vec<&Row> = self.rows.iter().filter(|r| r.outcome == keep).collect();
        if sel.is_empty() {
            out.push(none.to_owned());
            out.push(String::new());
            return;
        }
        for r in sel {
            out.push(format!(
                "- **{}** ({}; {}): {}",
                r.gene, r.condition, r.lists, r.risk
            ));
            for (p, f) in [(&r.partner_a, &r.findings_a), (&r.partner_b, &r.findings_b)] {
                if f != "." {
                    out.push(format!("  - {p}: {f}"));
                }
            }
            out.push(format!("  - {}", r.explanation));
        }
        out.push(String::new());
    }

    /// The report as Markdown.
    pub fn markdown(&self) -> String {
        let sx = |s: &str| {
            self.sexes
                .get(s)
                .and_then(|x| x.as_deref())
                .unwrap_or("sex unknown")
                .to_owned()
        };
        let (a, b) = (self.a, self.b);
        let mut out = vec![
            format!("# Couple carrier screen: {a} and {b}"),
            String::new(),
            format!(
                "{a} ({}) and {b} ({}), partners in the pedigree. The screen covers {} genes of autosomal \
                 recessive and X-linked conditions (assets/carrier_genes.tsv: the ACMG and ACOG carrier screening \
                 genes and the recessive and X-linked genes of Orphanet).",
                sx(a),
                sx(b),
                self.genes
            ),
            String::new(),
            COUNSEL.to_owned(),
            String::new(),
        ];
        let shared_none = if self.shared_cn.is_empty() {
            "No listed non-X-linked gene has findings in both partners."
        } else {
            "No listed non-X-linked gene has findings in both partners in the gene table. See the read-depth candidates below."
        };
        self.section(
            &mut out,
            "Shared findings in non-X-linked genes",
            Outcome::Shared,
            shared_none,
        );
        if !self.shared_cn.is_empty() {
            out.push(
                "Possible shared risk from read depth (step 35's carrier deletion alleles, not in the gene table):"
                    .to_owned(),
            );
            out.push(String::new());
            out.extend(self.shared_cn.iter().map(|x| format!("- {x}")));
            out.push(String::new());
        }
        self.section(
            &mut out,
            "X-linked findings",
            Outcome::XLinked,
            "No change in an X-linked gene of the list.",
        );
        self.section(
            &mut out,
            "Genes with findings in one partner",
            Outcome::OnePartner,
            "None.",
        );
        if !self.cn.is_empty() {
            out.push(
                "## Carrier deletion alleles and AZF regions (read depth, step 35)".to_owned(),
            );
            out.push(String::new());
            out.push(
                "Each allele is present, absent or not assessable from the read depth over it. A present deletion \
                 needs a clinical test. The AZF regions are read on a male partner only. The three beta-globin rows \
                 overlap: the Sicilian deletion covers both HBB rows, and the 619 bp and exon 3 rows share 487 bp, \
                 so one deletion can read as present on two or three of them; only a clinical test tells which \
                 allele it is."
                    .to_owned(),
            );
            out.push(String::new());
            out.extend(self.cn.iter().cloned());
            out.push(String::new());
        }
        out.push("## What was assessed".to_owned());
        out.push(String::new());
        out.push(
            "| Partner | ClinVar hits (in listed genes / all) | Deletions | SMN1 | FMR1 and FXN repeats |".to_owned(),
        );
        out.push("|---|---|---|---|---|".to_owned());
        for s in [a, b] {
            let x = &self.assessed[s];
            out.push(format!(
                "| {s} | {} | {} | {} | {} |",
                x.clinvar, x.delly, x.smn, x.eh
            ));
        }
        out.push(String::new());
        out.push(format!(
            "Deletions shorter than {SV_MIN_SIZE} bp are left to the small-variant caller. Common deletions: {}.",
            self.common
        ));
        out.push(String::new());
        out.push("## What this screen does not see".to_owned());
        out.push(String::new());
        out.extend(
            self.gaps
                .iter()
                .cloned()
                .chain(residual())
                .map(|g| format!("- {g}")),
        );
        out.push(String::new());
        out.push(
            "A result without shared findings leaves residual risk for the screened conditions."
                .to_owned(),
        );
        out.push(String::new());
        out.join("\n")
    }
}
