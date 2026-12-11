//! The one visibility rule. [`visible`] decides whether a finding may leave
//! the server; every tool calls it before it builds counts, totals, pages
//! and related lists, so a closed result leaves no trace.
//!
//! A row is hidden when any of these holds:
//!
//! 1. The run's secondary findings are off or unknown, and the row names an
//!    ACMG SF gene (all 84 of `assets/acmg_sf.tsv`, in any of its genes or
//!    words) or a locus in the span of one. Nothing reopens it.
//! 2. Its level is `act` and `act` is not open for the sample.
//! 3. `sensitive` is not open and the row names a sensitive gene
//!    (`assets/ownhealth/sensitive_genes.tsv`: APOE, the ACMG cancer and
//!    heart genes, prion, repeats), a locus in one's padded span, or the
//!    APOE polygenic score PGS000334.
//! 4. The row names the gene or locus of a row hidden by 1 to 3.
//! 5. For a child, or while any family folder cannot be read, `open` is
//!    ignored: 2 and 3 always apply.
//! 6. It names another sample: the sample-identity matches and the couple
//!    screen, whose text and evidence carry the other sample's folder
//!    name. This version serves one sample at a time under its alias, so
//!    they never leave.
//! 7. It stands for a row the report could not read. What that row held,
//!    and so whether 1 to 4 would hide it, cannot be told.

use crate::config::Kind;
use og_facts::panels::{Panels, SPAN_PAD_BP};
use og_live::results::FindingView;
use og_render::index::{Closable, veil_of};
use og_runlog::files::RunStatus;
use std::collections::BTreeSet;
use std::path::Path;

/// The APOE polygenic score: a sensitive result whatever gene it names.
pub const APOE_SCORE: &str = "PGS000334";

/// The fixed gene lists, read once at start.
#[derive(Debug, Clone)]
pub struct Lists {
    /// The ACMG SF genes, upper case.
    acmg: Vec<String>,
    /// gene (upper case), chromosome, start, end (padded), group.
    sensitive: Vec<(String, String, i128, i128, String)>,
}

impl Lists {
    pub fn load(assets: &Path) -> Result<Lists, String> {
        let p = Panels::load(assets)?;
        let acmg: Vec<String> = p.acmg.iter().map(|(g, _)| g.to_uppercase()).collect();
        if acmg.len() < 80 {
            return Err(format!(
                "{}: the ACMG SF list has {} genes, fewer than ACMG SF v3.3's 84",
                assets.display(),
                acmg.len()
            ));
        }
        let pad = i128::from(SPAN_PAD_BP);
        let sensitive = p
            .sensitive
            .iter()
            .map(|(s, group)| {
                (
                    s.gene.to_uppercase(),
                    s.chrom.clone(),
                    (i128::from(s.start) - pad).max(1),
                    i128::from(s.end) + pad,
                    group.clone(),
                )
            })
            .collect();
        Ok(Lists { acmg, sensitive })
    }

    /// The lists as fixed tests give them, padded as [`Lists::load`] pads.
    #[cfg(test)]
    pub fn of(acmg: &[&str], sensitive: &[(&str, &str, i128, i128, &str)]) -> Lists {
        Lists {
            acmg: acmg.iter().map(|g| g.to_uppercase()).collect(),
            sensitive: sensitive
                .iter()
                .map(|(g, c, a, b, grp)| {
                    (
                        (*g).to_uppercase(),
                        (*c).to_owned(),
                        (*a - i128::from(SPAN_PAD_BP)).max(1),
                        *b + i128::from(SPAN_PAD_BP),
                        (*grp).to_owned(),
                    )
                })
                .collect(),
        }
    }
}

/// The run's secondary-findings setting (`CPSR_SECONDARY_FINDINGS`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sf {
    Shown,
    Off,
    Unknown,
}

impl Sf {
    pub fn name(self) -> &'static str {
        match self {
            Sf::Shown => "shown",
            Sf::Off => "off",
            Sf::Unknown => "unknown",
        }
    }
}

/// The name of the sample folder's saved secondary-findings preference,
/// which the pipeline's own opt-out writes and reads first.
pub const SAVED: &str = ".owngenome-secondary-findings";

/// The setting, read in the pipeline's order: the saved preference
/// (`saved`: its bytes, `Ok(None)` when there is none), then the
/// `cpsr_secondary_findings` line of `logs/run_status.tsv`, then the
/// recorded command (read with the parser `og recheck --rerun` uses, which
/// never runs it). Where the pipeline takes a missing record as shown, this
/// takes it as unknown: a run must say what it did.
///
/// The command counts only when its `switches` line names both
/// `CPSR_SECONDARY_FINDINGS` and `TOOLS`, so an unset switch is told from
/// one the run did not record. Its `--cpsr_secondary_findings` arguments
/// pass on to Nextflow; when they and the switch disagree, it is unknown.
/// A switch given twice, or a launcher without its sample and sex, is
/// unknown too.
/// A run limited with `TOOLS` may have rerun a few steps of an earlier
/// opted-out run, so only an explicit `true` shows the findings then.
pub fn secondary_findings(saved: Result<Option<&[u8]>, ()>, status: Option<&RunStatus>) -> Sf {
    let explicit = |v: &str| match v {
        "true" => Sf::Shown,
        "false" => Sf::Off,
        _ => Sf::Unknown,
    };
    match saved {
        Err(()) => return Sf::Unknown,
        Ok(Some(bytes)) => {
            return std::str::from_utf8(bytes).map_or(Sf::Unknown, |v| explicit(v.trim()));
        }
        Ok(None) => {}
    }
    let Some(status) = status else {
        return Sf::Unknown;
    };
    if let Some(v) = status.meta.get("cpsr_secondary_findings") {
        return explicit(v);
    }
    let Some(cmd) = status.meta.get("command").filter(|c| !c.is_empty()) else {
        return Sf::Unknown;
    };
    let Some(switches) = status.meta.get("switches") else {
        return Sf::Unknown;
    };
    let named: Vec<&str> = switches.split_whitespace().collect();
    if !named.contains(&"CPSR_SECONDARY_FINDINGS") || !named.contains(&"TOOLS") {
        return Sf::Unknown;
    }
    let Some(call) = og_recheck::rerun::parse_call(cmd, switches) else {
        return Sf::Unknown;
    };
    // A switch given twice, or a launcher without its sample and sex, is a
    // command of another shape.
    let times = |k: &str| call.env.iter().filter(|(n, _)| n == k).count();
    if times("CPSR_SECONDARY_FINDINGS") > 1 || times("TOOLS") > 1 || call.args.len() < 2 {
        return Sf::Unknown;
    }
    let get = |k: &str| {
        call.env
            .iter()
            .find(|(n, _)| n == k)
            .map(|(_, v)| v.as_str())
    };
    // The sample and the sex come first; the last argument wins.
    let mut arg = None;
    let mut args = call.args.iter().skip(2);
    while let Some(a) = args.next() {
        if a == "--cpsr_secondary_findings" {
            arg = Some(args.next().map_or("", String::as_str));
        } else if let Some(v) = a.strip_prefix("--cpsr_secondary_findings=") {
            arg = Some(v);
        }
    }
    let switch = match get("CPSR_SECONDARY_FINDINGS") {
        Some("false") => Sf::Off,
        Some("true") => Sf::Shown,
        Some("") if get("TOOLS").is_none() => Sf::Shown,
        Some(_) => Sf::Unknown,
        None if get("TOOLS").is_some() => Sf::Unknown,
        None => Sf::Shown,
    };
    match (arg.map(explicit), get("CPSR_SECONDARY_FINDINGS")) {
        (None, _) => switch,
        (Some(a), None) => a,
        (Some(a), Some(_)) if a == switch => a,
        (Some(_), Some(_)) => Sf::Unknown,
    }
}

/// What decides visibility for one sample, built once per request from one
/// read of its files.
#[derive(Debug, Clone)]
pub struct Ctx {
    pub act_closed: bool,
    pub sensitive_closed: bool,
    pub sf: Sf,
    spans: Vec<Closable>,
}

/// The text of a row the rule reads: everything the row shows, and its id
/// split into words.
fn row_text(row: &FindingView) -> String {
    let mut t = String::new();
    for part in [
        row.gene.as_deref().unwrap_or(""),
        &row.title,
        &row.text,
        row.detail.as_deref().unwrap_or(""),
        row.viewer.as_deref().unwrap_or(""),
        &row.id.replace('-', " "),
    ] {
        t.push_str(part);
        t.push(' ');
    }
    for (label, value) in &row.evidence {
        t.push_str(label);
        t.push(' ');
        t.push_str(value);
        t.push(' ');
    }
    t
}

/// The first `chrN:start[-end]` of `text`, with `chr` added when missing.
fn locus(text: &str) -> Option<(String, i128, i128)> {
    for (i, _) in text.match_indices(':') {
        let head = &text[..i];
        let start = head
            .rfind(|c: char| !c.is_ascii_alphanumeric())
            .map_or(0, |p| p + 1);
        let chrom = &head[start..];
        let name = chrom.strip_prefix("chr").unwrap_or(chrom);
        let named = matches!(name, "X" | "Y" | "M" | "MT")
            || ((1..=2).contains(&name.len()) && name.bytes().all(|b| b.is_ascii_digit()));
        if !named {
            continue;
        }
        let rest = &text[i + 1..];
        let num = |s: &str| -> Option<(i128, usize)> {
            let n: String = s
                .chars()
                .take_while(|c| c.is_ascii_digit() || *c == ',')
                .collect();
            let v = n.replace(',', "").parse().ok()?;
            Some((v, n.len()))
        };
        let Some((a, used)) = num(rest) else { continue };
        let b = rest[used..]
            .strip_prefix('-')
            .and_then(num)
            .map_or(a, |(b, _)| b);
        return Some((format!("chr{name}"), a.min(b), a.max(b)));
    }
    None
}

/// The genes a row names: its gene field ("BRCA1,NBR2" is two) and every
/// gene it lists (a structural variant names only its first gene there).
pub(crate) fn genes(row: &FindingView) -> Vec<String> {
    row.gene
        .iter()
        .chain(&row.genes)
        .flat_map(|g| {
            g.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-' || c == '.' || c == '_'))
        })
        .filter(|g| !g.is_empty())
        .map(str::to_uppercase)
        .collect()
}

fn gene_span(id: &str, gene: &str) -> Closable {
    Closable {
        id: id.to_owned(),
        gene: Some(gene.to_owned()),
        locus: None,
    }
}

impl Ctx {
    /// `open` is what the config opens for this sample; `child` says the
    /// sample is a child, or that who is a child cannot be told.
    pub fn new(
        lists: &Lists,
        open: &BTreeSet<Kind>,
        child: bool,
        sf: Sf,
        rows: &[FindingView],
    ) -> Ctx {
        let act_closed = child || !open.contains(&Kind::Act);
        let sensitive_closed = child || !open.contains(&Kind::Sensitive);
        let mut base = Vec::new();
        if sf != Sf::Shown {
            base.extend(lists.acmg.iter().map(|g| gene_span("sf", g)));
            base.extend(
                lists
                    .sensitive
                    .iter()
                    .filter(|s| s.4.starts_with("acmg_sf"))
                    .map(|(g, c, a, b, _)| Closable {
                        id: "sf".into(),
                        gene: Some(g.clone()),
                        locus: Some((c.clone(), *a, *b)),
                    }),
            );
        }
        if sensitive_closed {
            base.extend(lists.sensitive.iter().map(|(g, c, a, b, _)| Closable {
                id: "sensitive".into(),
                gene: Some(g.clone()),
                locus: Some((c.clone(), *a, *b)),
            }));
            base.push(gene_span("sensitive", APOE_SCORE));
        }
        let direct = |row: &FindingView| {
            (act_closed && row.closes_with_act()) || veil_of(&base, &row_text(row)).is_some()
        };
        // Rule 4: whatever names a hidden row's genes or locus.
        let mut spans = base.clone();
        for row in rows.iter().filter(|r| direct(r)) {
            spans.extend(genes(row).iter().map(|g| gene_span(&row.id, g)));
            let place = row
                .viewer
                .as_deref()
                .and_then(locus)
                .or_else(|| row.detail.as_deref().and_then(locus));
            if let Some(place) = place {
                spans.push(Closable {
                    id: row.id.clone(),
                    gene: None,
                    locus: Some(place),
                });
            }
        }
        Ctx {
            act_closed,
            sensitive_closed,
            sf,
            spans,
        }
    }

    /// The kinds closed for this sample.
    pub fn closed(&self) -> Vec<String> {
        let mut out = Vec::new();
        if self.act_closed {
            out.push("act".to_owned());
        }
        if self.sensitive_closed {
            out.push("sensitive".to_owned());
        }
        out
    }

    /// The kinds no setting opens for this sample.
    pub fn withheld(&self) -> Vec<String> {
        if self.sf == Sf::Shown {
            Vec::new()
        } else {
            vec!["secondary_findings".to_owned()]
        }
    }
}

/// The ids of the sample-identity rows that name another sample (rule 6).
const OTHER_SAMPLE: [&str; 2] = ["same-person", "possible-same-person"];

/// Rules 6 and 7: rows no setting shows.
fn never_shown(row: &FindingView) -> bool {
    OTHER_SAMPLE.contains(&row.id.as_str())
        || row.section == "couple"
        || row.id.starts_with("unreadable-")
}

/// Whether `row` may leave the server.
pub fn visible(row: &FindingView, ctx: &Ctx) -> bool {
    if never_shown(row) {
        return false;
    }
    !(ctx.act_closed && row.closes_with_act()) && veil_of(&ctx.spans, &row_text(row)).is_none()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn row(
        id: &str,
        level: &'static str,
        gene: Option<&str>,
        title: &str,
    ) -> FindingView {
        FindingView {
            id: id.into(),
            level,
            level_words: "",
            section: "clinvar",
            title: title.into(),
            text: String::new(),
            gene: gene.map(str::to_owned),
            genes: Vec::new(),
            detail: None,
            evidence: Vec::new(),
            caveat: Vec::new(),
            plan: &[],
            viewer: None,
        }
    }

    fn lists() -> Lists {
        Lists::of(
            &["BRCA1", "ATP7B", "MAX"],
            &[
                ("BRCA1", "chr17", 43_044_295, 43_170_245, "acmg_sf_cancer"),
                ("APOE", "chr19", 44_905_791, 44_909_393, "apoe"),
            ],
        )
    }

    fn status(cmd: &str) -> RunStatus {
        let mut st = RunStatus::default();
        st.meta.insert("command".into(), cmd.into());
        st.meta
            .insert("switches".into(), og_recheck::rerun::SWITCHES.join(" "));
        st
    }

    #[test]
    fn secondary_findings_setting() {
        let base = "cd /d && {}/x/scripts/run-all.sh S male";
        let sf = |st: &RunStatus| secondary_findings(Ok(None), Some(st));
        let run = |pre: &str| sf(&status(&base.replace("{}", pre)));
        assert_eq!(run(""), Sf::Shown);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=false "), Sf::Off);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=true "), Sf::Shown);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=maybe "), Sf::Unknown);
        // A run limited to some steps may sit on an earlier opted-out run.
        assert_eq!(run("TOOLS=prs "), Sf::Unknown);
        assert_eq!(run("TOOLS=prs CPSR_SECONDARY_FINDINGS=true "), Sf::Shown);
        // The arguments pass on to Nextflow; the last one wins.
        let args = |a: &str| {
            sf(&status(&format!(
                "cd /d && /x/scripts/run-all.sh S male {a}"
            )))
        };
        assert_eq!(args("--cpsr_secondary_findings false"), Sf::Off);
        assert_eq!(args("--cpsr_secondary_findings=false"), Sf::Off);
        assert_eq!(
            args("--cpsr_secondary_findings false --cpsr_secondary_findings true"),
            Sf::Shown
        );
        assert_eq!(args("--cpsr_secondary_findings"), Sf::Unknown);
        // A switch and an argument that disagree.
        assert_eq!(
            sf(&status(
                "cd /d && CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S male --cpsr_secondary_findings true"
            )),
            Sf::Unknown
        );
        assert_eq!(
            run("CPSR_SECONDARY_FINDINGS=false CPSR_SECONDARY_FINDINGS=true "),
            Sf::Unknown
        );
        assert_eq!(sf(&status("cd /d && /x/scripts/run-all.sh")), Sf::Unknown);
        // Without a switches line naming both switches, unset is unknown.
        let mut st = status(&base.replace("{}", ""));
        st.meta.shift_remove("switches");
        assert_eq!(sf(&st), Sf::Unknown);
        st.meta.insert("switches".into(), "TOOLS THREADS".into());
        assert_eq!(sf(&st), Sf::Unknown);
        st.meta
            .insert("switches".into(), "CPSR_SECONDARY_FINDINGS THREADS".into());
        assert_eq!(sf(&st), Sf::Unknown);
        // The recorded setting and the saved preference come first.
        let mut st = status(&base.replace("{}", ""));
        st.meta
            .insert("cpsr_secondary_findings".into(), "false".into());
        assert_eq!(sf(&st), Sf::Off);
        let shown = status(&base.replace("{}", ""));
        let saved = |b: &[u8]| secondary_findings(Ok(Some(b)), Some(&shown));
        assert_eq!(saved(b"false\n"), Sf::Off);
        assert_eq!(saved(b"maybe\n"), Sf::Unknown);
        assert_eq!(saved(b"\xff"), Sf::Unknown);
        let off = status(&base.replace("{}", "CPSR_SECONDARY_FINDINGS=false "));
        assert_eq!(
            secondary_findings(Ok(Some(b"true\n")), Some(&off)),
            Sf::Shown
        );
        assert_eq!(secondary_findings(Err(()), Some(&shown)), Sf::Unknown);
        assert_eq!(secondary_findings(Ok(None), None), Sf::Unknown);
        assert_eq!(sf(&status("nextflow run main.nf")), Sf::Unknown);
        assert_eq!(sf(&RunStatus::default()), Sf::Unknown);
    }

    #[test]
    fn every_gene_of_a_multi_gene_row_is_gated() {
        let rows = [
            row(
                "sv-del-1",
                "review",
                Some("FOO1"),
                "Large DEL over FOO1, ATP7B",
            ),
            row("cv-2", "review", Some("CFTR"), "Pathogenic change in CFTR"),
        ];
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Off, &rows);
        assert!(!visible(&rows[0], &ctx));
        assert!(visible(&rows[1], &ctx));
        let shown = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        assert!(visible(&rows[0], &shown));
        // A hidden row closes every one of its genes for the rows that
        // name them, not only its first (rule 4).
        let rows = [
            row("act-1", "act", Some("FOO1,FOO2"), "Two genes"),
            row("cv-3", "review", Some("FOO2"), "Pathogenic change in FOO2"),
        ];
        let ctx = Ctx::new(
            &lists(),
            &BTreeSet::from([Kind::Sensitive]),
            false,
            Sf::Shown,
            &rows,
        );
        assert!(!visible(&rows[1], &ctx));
    }

    #[test]
    fn act_and_sensitive_are_closed_until_opened_and_never_for_a_child() {
        let rows = [
            row("act-1", "act", Some("CFTR"), "Two changes in CFTR"),
            row("apoe", "review", Some("APOE"), "APOE e4"),
            row("score", "review", None, "PGS000334 score"),
            row(
                "cv-cftr",
                "review",
                Some("CFTR"),
                "Pathogenic change in CFTR",
            ),
            row(
                "cv-gjb2",
                "review",
                Some("GJB2"),
                "Pathogenic change in GJB2",
            ),
        ];
        let none = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        let shown: Vec<_> = rows
            .iter()
            .filter(|r| visible(r, &none))
            .map(|r| &r.id[..])
            .collect();
        // cv-cftr names the gene of the closed act row (rule 4).
        assert_eq!(shown, ["cv-gjb2"]);
        let all = BTreeSet::from([Kind::Act, Kind::Sensitive]);
        let open = Ctx::new(&lists(), &all, false, Sf::Shown, &rows);
        assert!(rows.iter().all(|r| visible(r, &open)));
        let child = Ctx::new(&lists(), &all, true, Sf::Shown, &rows);
        assert_eq!(rows.iter().filter(|r| visible(r, &child)).count(), 1);
        assert_eq!(child.closed(), ["act", "sensitive"]);
    }

    #[test]
    fn loci_inside_a_padded_span_are_gated() {
        let mut r = row("cv-x", "review", Some("NBR2"), "Pathogenic change");
        r.viewer = Some("chr17:43043000".into());
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &[]);
        assert!(
            !visible(&r, &ctx),
            "1 295 bp before BRCA1, inside the 2 kb pad"
        );
        r.viewer = Some("chr17:43030000".into());
        assert!(visible(&r, &ctx));
        assert_eq!(
            locus("BRCA1 17:43,057,100-43,057,101 het"),
            Some(("chr17".into(), 43_057_100, 43_057_101))
        );
        assert_eq!(locus("no locus: here"), None);
    }
}
