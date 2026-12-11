//! The live results and home-page overview of a run's summary.

mod clinical;
mod clinvar;
mod lineage;
mod pgx;
mod qc;
mod sv;
mod traits;

use crate::plugins::ResultsFns;
use crate::state::{Obj, get, obj, s};
use crate::{headlines, veil};
use og_render::chapters::{CHAPTERS, FrameState, Sec, step_of};
use og_render::model::{Malformed, State, Summary, num, py, truthy};
use og_render::notes;
use pycompat::json::{Dump, Value, dumps};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;

const EMPTY_CLINVAR: &str = "No P/LP match in this ClinVar file at the call floor. ClinVar lists only part of what can cause disease, so this is information, and the caveats below still apply.";
const TABLE_LIMIT: usize = 200;
const USAGE: &str = "usage: og live results SUMMARY [--sample NAME] [--file PATH]... [--out PATH]\n       og live results SUMMARY --overview | --spans | --tag-search";

/// The result builders used by the live server.
pub const FNS: ResultsFns = ResultsFns {
    build: build_with_steps,
    overview,
};

type Read<T> = Result<T, Malformed>;

pub(crate) fn val<'a>(v: &'a Value, key: &str) -> &'a Value {
    get(v, key).unwrap_or(&Value::Null)
}

pub(crate) fn str_val(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

pub(crate) fn string<'a>(v: &'a Value, key: &str) -> &'a str {
    str_val(val(v, key))
}

pub(crate) fn text(v: &Value) -> String {
    py(v).unwrap_or_default()
}

pub(crate) fn text_or(v: &Value, default: &str) -> String {
    if truthy(v) {
        text(v)
    } else {
        default.to_owned()
    }
}

fn default(v: &Value, key: &str, fallback: &str) -> String {
    get(v, key).map_or_else(|| fallback.to_owned(), text)
}

pub(crate) fn data<'a>(summary: &'a Summary, section: &'a str) -> &'a Value {
    let part = summary.section(section);
    if part.state.ran() && matches!(part.data, Value::Object(_)) {
        part.data
    } else {
        &Value::Null
    }
}

pub(crate) fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

pub(crate) fn rows(v: &Value) -> &[Value] {
    if let Value::Array(items) = v {
        items
    } else if truthy(v) {
        std::slice::from_ref(v)
    } else {
        &[]
    }
}

fn array<'a>(v: &'a Value, key: &str) -> Read<&'a [Value]> {
    match val(v, key) {
        Value::Array(items) => Ok(items),
        other if !truthy(other) => Ok(&[]),
        _ => Err(Malformed(format!("{key} is not a list"))),
    }
}

fn fields(v: &Value) -> impl Iterator<Item = (&str, &Value)> {
    let fields = match v {
        Value::Object(fields) => Some(fields),
        _ => None,
    };
    fields
        .into_iter()
        .flatten()
        .map(|(key, value)| (key.as_str(), value))
}

fn row(v: &Value, keys: &[&str]) -> Vec<String> {
    keys.iter().map(|key| cell(val(v, key))).collect()
}

fn plain(text: &str) -> String {
    let folded = text.replace("**", "");
    let mut out = String::new();
    for word in folded.split_whitespace() {
        if !out.is_empty() {
            let passed_check = out.ends_with(':')
                && word.strip_prefix("ok").is_some_and(|tail| {
                    !tail.starts_with(|c: char| c.is_alphanumeric() || c == '_')
                });
            out.push(' ');
            if passed_check {
                out.push_str("passed");
                out.push_str(&word[2..]);
                continue;
            }
        }
        out.push_str(word);
    }
    out
}

fn cell(v: &Value) -> String {
    match v {
        Value::Null => ".".to_owned(),
        Value::Str(t) if t.is_empty() => ".".to_owned(),
        Value::Float(n) => pycompat::fmt::general(*n, 6),
        Value::Array(a) if !a.is_empty() => a.iter().map(cell).collect::<Vec<_>>().join(", "),
        Value::Array(_) => ".".to_owned(),
        _ => text(v),
    }
}

fn int(n: usize) -> Value {
    Value::Int(n as i128)
}

fn strings(items: impl IntoIterator<Item = impl AsRef<str>>) -> Value {
    Value::Array(items.into_iter().map(|item| s(item.as_ref())).collect())
}

fn table<const N: usize>(columns: &[&str], groups: [Vec<Vec<String>>; N]) -> Value {
    let more = groups
        .iter()
        .map(|rows| rows.len().saturating_sub(TABLE_LIMIT))
        .sum::<usize>();
    let rows: Vec<_> = groups
        .into_iter()
        .flat_map(|rows| rows.into_iter().take(TABLE_LIMIT).map(strings))
        .collect();
    if rows.is_empty() {
        return Value::Null;
    }
    let mut table = Obj::from([
        ("columns".into(), strings(columns)),
        ("rows".into(), Value::Array(rows)),
    ]);
    if more > 0 {
        table.insert("more".into(), int(more));
    }
    Value::Object(table)
}

#[derive(Default)]
struct Adapter {
    facts: Vec<Value>,
    table: Option<Value>,
    lines: Vec<String>,
    attention: bool,
    links: Vec<&'static str>,
    extra: Obj,
}

impl Adapter {
    fn fact(&mut self, label: impl AsRef<str>, value: impl AsRef<str>) {
        self.facts
            .push(strings([plain(label.as_ref()), plain(value.as_ref())]));
    }

    fn facts(&mut self, d: &Value, pairs: &[(&str, &str)]) {
        for (label, key) in pairs {
            self.fact(label, cell(val(d, key)));
        }
    }

    fn table(&mut self, columns: &[&str], rows: Vec<Vec<String>>) {
        self.table = Some(table(columns, [rows]));
    }

    fn fields_table(&mut self, columns: &[&str], items: &[Value], keys: &[&str]) {
        self.table(columns, items.iter().map(|x| row(x, keys)).collect());
    }

    fn extra(&mut self, key: &str, value: Value) {
        if truthy(&value) {
            self.extra.insert(key.into(), value);
        }
    }
}

fn adapter(id: &str, summary: &Summary) -> Read<Adapter> {
    match id {
        "qc" | "callability" | "variants" => qc::card(id, summary),
        "clinvar" => clinvar::card(summary),
        "clinical-filter" | "cpsr" | "slivar" | "exomiser" | "carrier-list" | "couple"
        | "paralogs" => clinical::card(id, summary),
        "structural-variants"
        | "mei"
        | "expansions"
        | "vntyper"
        | "mito"
        | "lpa"
        | "chip"
        | "mosaic"
        | "mosaic-mca" => sv::card(id, summary),
        "pharmcat" | "cpic" | "cyp2d6" | "hla" | "locityper" => pgx::card(id, summary),
        "ancestry-fine" | "mt-haplogroup" | "y-chromosome" | "archaic" | "ancient" | "roh" => {
            lineage::card(id, summary)
        }
        "traits-panel" | "prs" | "bloodtype" | "telomere" | "viral" | "consumer-export" => {
            traits::card(id, summary)
        }
        _ => Ok(Adapter::default()),
    }
}

fn report_links(kinds: &[&str], paths: Option<&BTreeSet<String>>) -> Value {
    let mut links = Vec::new();
    if let Some(paths) = paths {
        for kind in kinds {
            for path in paths {
                let leaf = path.rsplit('/').next().unwrap_or(path);
                let matched = match *kind {
                    "multiqc" | "fastp" => leaf.starts_with(kind) && leaf.ends_with(".html"),
                    "_fastp" => leaf.ends_with("_fastp.html"),
                    "vep" => path.split('/').any(|p| p == "vep") && leaf.ends_with("summary.html"),
                    "cpsr" => path.starts_with("cpsr/"),
                    "pharmcat" => path.rsplit_once('/').is_some_and(|(parent, _)| {
                        parent.rsplit('/').next() == Some("pharmcat") && leaf.ends_with(".html")
                    }),
                    _ => false,
                };
                if matched && !links.contains(&path) {
                    links.push(path);
                    if links.len() == 4 {
                        return strings(links);
                    }
                }
            }
        }
    }
    strings(links)
}

fn card(section: &Sec, chapter: &str, summary: &Summary, files: Option<&BTreeSet<String>>) -> Obj {
    let raw_sections = summary.get("sections").unwrap_or(&Value::Null);
    let mut sections: Vec<_> = section
        .keys
        .iter()
        .map(|key| summary.section(key))
        .collect();
    if section.id == "clinical-filter"
        && let Ok(Some(standalone)) = og_render::sections::acmg_sf::standalone(summary)
    {
        sections.push(standalone);
    }
    let keys: Vec<_> = sections.iter().map(|sec| sec.key).collect();
    let states: Vec<_> = sections.iter().map(|sec| sec.state).collect();
    let state = match FrameState::of(&states) {
        FrameState::Ok => "ran",
        other => other.class(),
    };
    let mut steps = Vec::new();
    let mut state_notes = Vec::new();
    let mut headline = None;
    let mut flagged = false;
    let caveats: Vec<_> = notes::section_notes(section.id)
        .iter()
        .filter_map(|name| {
            let name = match *name {
                "ACMG_NOTE" if og_summary::secondary_findings::filtered(summary.root()) => {
                    return None;
                }
                "MEI_NOTE" => return Some(og_render::sections::mei::note()),
                "ROH_NOTE" => notes::roh_note_key(get(summary.section("roh").data, "af_used")),
                name => name,
            };
            notes::text(name)
        })
        .collect();
    for sec in sections {
        let raw = get(raw_sections, sec.key);
        let step = raw
            .and_then(|v| get(v, "step"))
            .filter(|v| truthy(v))
            .cloned()
            .unwrap_or_else(|| s(step_of(sec.key)));
        if step != s("?") && !steps.contains(&step) {
            steps.push(step);
        }
        if matches!(sec.state, State::Failed | State::Unreadable | State::Stale) {
            state_notes.push(format!(
                "{}: {}",
                text_or(sec.title, sec.key),
                plain(&notes::stale_note(&sec).unwrap_or_default())
            ));
        }
        if sec.state.ran()
            && let Some((line, tone)) = crate::state::headline(sec.key, raw, summary)
        {
            flagged |= tone == "attention";
            let line = plain(&line);
            if headline.is_none() && !line.is_empty() && !line.ends_with("finished, see the report")
            {
                headline = Some(line);
            }
        }
    }
    if let Some(line) = &mut headline
        && let Some(stripped) = caveats
            .iter()
            .map(|c| plain(c))
            .filter(|c| {
                line.strip_suffix(c)
                    .is_some_and(|start| start.ends_with(' '))
            })
            .max_by_key(String::len)
    {
        line.truncate(line.len() - stripped.len());
        line.truncate(line.trim_end().len());
    }
    let adapter = if matches!(state, "missing" | "failed") {
        Adapter::default()
    } else {
        og_render::chapters::guarded(|| adapter(section.id, summary)).unwrap_or_else(|err| {
            Adapter {
                lines: vec![format!(
                    "This card could not be drawn ({}); the report shows the section.",
                    error_kind(&err)
                )],
                ..Adapter::default()
            }
        })
    };
    flagged |= adapter.attention;
    let attention = flagged || !state_notes.is_empty();
    let lines = adapter.lines.iter().map(|line| plain(line)).filter(|line| {
        !line.is_empty()
            && headline.as_ref() != Some(line)
            && !caveats.iter().any(|c| plain(c) == *line)
            && !notes::NOTES.iter().any(|(_, c)| plain(c) == *line)
    });
    let mut card = Obj::from([
        ("id".into(), s(section.id)),
        ("title".into(), s(section.title)),
        ("keys".into(), strings(keys)),
        ("steps".into(), Value::Array(steps)),
        ("state".into(), s(state)),
        ("anchor".into(), s(section.id)),
        ("attention".into(), Value::Bool(attention)),
        (
            "headline".into(),
            headline.as_deref().map_or(Value::Null, s),
        ),
        ("facts".into(), Value::Array(adapter.facts)),
        ("table".into(), adapter.table.unwrap_or(Value::Null)),
        ("lines".into(), strings(lines)),
        ("caveat".into(), strings(caveats)),
        (
            "empty_text".into(),
            if section.id == "clinvar" {
                s(EMPTY_CLINVAR)
            } else {
                Value::Null
            },
        ),
        ("links".into(), report_links(&adapter.links, files)),
        ("notes".into(), strings(state_notes)),
        ("flagged".into(), Value::Bool(flagged)),
        ("chapter".into(), s(chapter)),
    ]);
    card.extend(adapter.extra);
    card
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[cfg_attr(test, derive(Debug))]
pub(crate) enum Level {
    Act,
    Medicine,
    Review,
    Carrier,
    Trust,
    Info,
}

impl Level {
    const ALL: [Self; 6] = [
        Self::Act,
        Self::Medicine,
        Self::Review,
        Self::Carrier,
        Self::Trust,
        Self::Info,
    ];

    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Act => "act",
            Self::Medicine => "medicine",
            Self::Review => "review",
            Self::Carrier => "carrier",
            Self::Trust => "trust",
            Self::Info => "info",
        }
    }

    fn words(self) -> &'static str {
        match self {
            Self::Act => "Take to a doctor",
            Self::Medicine => "Tell your prescriber",
            Self::Review => "Worth a look",
            Self::Carrier => "For family planning",
            Self::Trust => "Data quality",
            Self::Info => "For information",
        }
    }

    fn section(self) -> usize {
        match self {
            Self::Act => 1,
            Self::Medicine => 2,
            Self::Carrier => 3,
            Self::Review => 4,
            Self::Trust => 5,
            Self::Info => 8,
        }
    }

    fn plan(self) -> &'static [&'static str] {
        match self {
            Self::Act => &[
                "Bring this page to a doctor or a genetic counsellor.",
                "Ask for a clinical test in a certified laboratory to confirm it: this pipeline is research software.",
                "Ask what it means for parents, brothers, sisters and children: close relatives may carry it too.",
            ],
            Self::Medicine => &[
                "Show this to whoever prescribes for you, and to your pharmacist.",
                "Do not change a medicine on your own: the guidance is written for the prescriber.",
                "Ask for a clinical pharmacogenetic test before a prescription changes.",
            ],
            Self::Review => &[
                "Read the evidence and its caveat below.",
                "Talk it over with a doctor or a genetic counsellor if it bears on your health or a pregnancy.",
                "A measurement or a clinical test settles it: this result alone is not a diagnosis.",
            ],
            Self::Carrier => &[
                "A carrier is not affected by the condition.",
                "It matters when a partner carries a change in the same gene: compare with the couple screen.",
                "Relatives planning a pregnancy may carry it too.",
            ],
            Self::Trust => &[
                "Read nothing else in this report until this is understood.",
                "Check the sample's label and the run's inputs, then run it again.",
            ],
            Self::Info => &[],
        }
    }
}

/// A chromosome name without its `chr` prefix (any case), upper case, with
/// `MT` read as `M`; `None` when empty or `.`.
fn normal_chrom(chrom: &str) -> Option<String> {
    let chrom = chrom.trim();
    let chrom = match chrom.get(..3) {
        Some(head) if head.eq_ignore_ascii_case("chr") => &chrom[3..],
        _ => chrom,
    };
    let chrom = chrom.to_ascii_uppercase();
    let chrom = if chrom == "MT" { "M".to_owned() } else { chrom };
    (!chrom.is_empty() && chrom != ".").then_some(chrom)
}

/// True when one of the conditions ClinVar names for an allele
/// (`clinvar_condition`, names joined by " / ") says "dominant" or
/// "semidominant" as a word ("semi-dominant" reads as "dominant"), such as
/// "Autosomal dominant nonsyndromic hearing loss 3A".
pub(crate) fn names_dominant_condition(condition: &Value) -> bool {
    og_summary::collect::clinvar::names_dominant_condition(str_val(condition))
}

/// Normalized `(chrom_no_chr, pos, ref, alt)` key for variant-level findings.
/// Alleles are trimmed of the bases they share, last bases first, so a padded
/// spelling (`200 AGT>AT`) and the minimal one (`200 AG>A`) are one key. A
/// repeat that needs the reference to left-align is not shifted here.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct VariantKey {
    chrom: String,
    pos: u64,
    ref_allele: String,
    alt_allele: String,
}

impl VariantKey {
    pub(crate) fn from_parts(
        chrom: &str,
        pos: &str,
        ref_allele: &str,
        alt_allele: &str,
    ) -> Option<Self> {
        let chrom = normal_chrom(chrom)?;
        let mut pos: u64 = pos.trim().parse().ok()?;
        let mut ref_allele = ref_allele.trim().to_ascii_uppercase();
        let mut alt_allele = alt_allele.trim().to_ascii_uppercase();
        if ref_allele.is_empty() || ref_allele == "." || alt_allele.is_empty() || alt_allele == "."
        {
            return None;
        }
        // Only one literal allele on each side: a comma list, a symbolic
        // allele or `*` stays as written.
        let literal = |a: &str| {
            a.bytes()
                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
        };
        let ascii = literal(&ref_allele) && literal(&alt_allele);
        while ascii
            && ref_allele.len() > 1
            && alt_allele.len() > 1
            && ref_allele.as_bytes().last() == alt_allele.as_bytes().last()
        {
            ref_allele.pop();
            alt_allele.pop();
        }
        while ascii
            && ref_allele.len() > 1
            && alt_allele.len() > 1
            && ref_allele.as_bytes()[0] == alt_allele.as_bytes()[0]
        {
            ref_allele.remove(0);
            alt_allele.remove(0);
            pos += 1;
        }
        Some(Self {
            chrom,
            pos,
            ref_allele,
            alt_allele,
        })
    }

    pub(crate) fn parse(variant: &str) -> Option<Self> {
        let trimmed = variant.trim();
        if trimmed.is_empty() || trimmed == "." {
            return None;
        }
        let mut parts = trimmed.split_whitespace();
        if let (Some(loc), Some(change), None) = (parts.next(), parts.next(), parts.next())
            && let Some((chrom, pos)) = loc.split_once(':')
            && let Some((ref_a, alt_a)) = change.split_once('>')
        {
            return Self::from_parts(chrom, pos, ref_a, alt_a);
        }
        let mut colons = trimmed.splitn(4, ':');
        if let (Some(chrom), Some(pos), Some(ref_a), Some(alt_a)) =
            (colons.next(), colons.next(), colons.next(), colons.next())
        {
            return Self::from_parts(chrom, pos, ref_a, alt_a);
        }
        None
    }
}

/// Normalized `(chrom_no_chr, start, end, type)` key of one structural event,
/// as the secondary findings (`DEL chr17:100-200`) and AnnotSV (`type` with
/// `sv` `17:100-200`) write it. It never equals a small variant's key.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct EventKey {
    chrom: String,
    start: u64,
    end: u64,
    kind: String,
}

impl EventKey {
    pub(crate) fn from_parts(kind: &str, span: &str) -> Option<Self> {
        let (chrom, range) = span.trim().rsplit_once(':')?;
        let (start, end) = range.split_once('-')?;
        let kind = kind.trim().to_ascii_uppercase();
        Some(Self {
            chrom: normal_chrom(chrom)?,
            start: start.trim().parse().ok()?,
            end: end.trim().parse().ok()?,
            kind: if matches!(kind.as_str(), "NONE" | ".") {
                String::new()
            } else {
                kind
            },
        })
    }

    /// The secondary findings' `TYPE chrom:start-end`.
    pub(crate) fn parse(variant: &str) -> Option<Self> {
        let (kind, span) = variant.trim().split_once(char::is_whitespace)?;
        Self::from_parts(kind, span)
    }
}

/// What one finding reads: a small variant or a structural event.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Key {
    Allele(VariantKey),
    Event(EventKey),
}

pub(crate) struct Finding {
    pub(crate) id: String,
    pub(crate) level: Level,
    card: &'static str,
    pub(crate) title: String,
    text: String,
    pub(crate) gene: Value,
    /// Every gene the row covers, when `gene` holds only the first; the
    /// page does not show it.
    genes: Vec<String>,
    pub(crate) detail: Option<String>,
    evidence: Vec<Value>,
    pub(crate) viewer: Option<String>,
    af: Value,
    key: Option<Key>,
    /// Alleles a gene-level finding (two hits) stands for: a ClinVar row of
    /// one of them that no other source read folds into it.
    absorbs: Vec<VariantKey>,
    merge_only: bool,
    carrier_context: Option<String>,
    /// ClinVar names a dominant condition for this allele.
    dominant_condition: bool,
    /// A CPSR source remains behind the Act gate at any reporting level.
    close_with_act: bool,
    /// The ids its sources gave it before it took the id of its variant or
    /// event: a link to one of them opens this finding.
    aliases: Vec<String>,
}

impl Finding {
    fn new(
        level: Level,
        card: &'static str,
        key: &[&str],
        title: impl AsRef<str>,
        text: impl AsRef<str>,
    ) -> Self {
        Self {
            id: slug(key),
            level,
            card,
            title: plain(title.as_ref()),
            text: plain(text.as_ref()),
            gene: Value::Null,
            genes: Vec::new(),
            detail: None,
            evidence: Vec::new(),
            viewer: None,
            af: Value::Null,
            key: None,
            absorbs: Vec::new(),
            merge_only: false,
            carrier_context: None,
            dominant_condition: false,
            close_with_act: false,
            aliases: Vec::new(),
        }
    }

    fn variant(mut self, key: Option<VariantKey>) -> Self {
        self.key = key.map(Key::Allele);
        self
    }

    fn event(mut self, key: Option<EventKey>) -> Self {
        self.key = key.map(Key::Event);
        self
    }

    fn event_if_none(mut self, key: Option<EventKey>) -> Self {
        if self.key.is_none() {
            self.key = key.map(Key::Event);
        }
        self
    }

    fn absorbs(mut self, keys: Vec<VariantKey>) -> Self {
        self.absorbs = keys;
        self
    }

    fn dominant_condition(mut self, condition: &Value) -> Self {
        self.dominant_condition = names_dominant_condition(condition);
        self
    }

    fn merge_only(mut self, merge_only: bool) -> Self {
        self.merge_only = merge_only;
        self
    }

    fn carrier_context(mut self, context: String) -> Self {
        let context = plain(&context);
        self.carrier_context = (!context.is_empty()).then_some(context);
        self
    }

    fn gene(mut self, gene: &Value) -> Self {
        self.gene = gene.clone();
        self
    }

    fn genes(mut self, genes: &[&str]) -> Self {
        self.genes = genes.iter().map(|g| (*g).to_owned()).collect();
        self
    }

    fn detail(mut self, detail: impl AsRef<str>) -> Self {
        let detail = plain(detail.as_ref());
        self.detail = (!detail.is_empty()).then_some(detail);
        self
    }

    fn viewer(mut self, viewer: String) -> Self {
        self.viewer = (!viewer.is_empty()).then_some(viewer);
        self
    }

    fn evidence(mut self, label: &str, value: &Value) -> Self {
        if !matches!(value, Value::Null) && !matches!(str_val(value), ".") && value != &s("") {
            self.evidence
                .push(strings([plain(label), plain(&cell(value))]));
        }
        self
    }

    fn evidence_fields(mut self, value: &Value, pairs: &[(&str, &str)]) -> Self {
        for (label, key) in pairs {
            self = self.evidence(label, val(value, key));
        }
        self
    }

    pub(crate) fn closes_with_act(&self) -> bool {
        self.level == Level::Act || self.close_with_act
    }

    fn json(&self, cards: &[Obj], found: &[Finding]) -> Value {
        let card = cards
            .iter()
            .find(|c| c.get("id").is_some_and(|v| str_val(v) == self.card));
        let card_list = |key| {
            card.and_then(|c| c.get(key))
                .cloned()
                .unwrap_or_else(|| Value::Array(Vec::new()))
        };
        let mut out = obj([
            ("id", s(&self.id)),
            ("level", s(self.level.name())),
            ("card", s(self.card)),
            ("title", s(&self.title)),
            ("text", s(&self.text)),
            ("gene", self.gene.clone()),
            ("detail", self.detail.as_deref().map_or(Value::Null, s)),
            ("evidence", Value::Array(self.evidence.clone())),
            ("viewer", self.viewer.as_deref().map_or(Value::Null, s)),
            ("af", self.af.clone()),
            ("section", int(self.level.section())),
            ("steps", card_list("steps")),
            ("caveat", card_list("caveat")),
            ("anchor", s(self.card)),
            ("plan", strings(self.level.plan())),
            ("level_words", s(self.level.words())),
            (
                "related",
                strings(
                    found
                        .iter()
                        .filter(|other| {
                            other.id != self.id
                                && (other.card == self.card
                                    || (truthy(&self.gene) && other.gene == self.gene))
                        })
                        .take(6)
                        .map(|other| &other.id),
                ),
            ),
        ]);
        if let Value::Object(o) = &mut out {
            if !self.aliases.is_empty() {
                o.insert("aliases".into(), strings(&self.aliases));
            }
            if self.close_with_act && self.level != Level::Act {
                o.insert("close_with_act".into(), Value::Bool(true));
            }
        }
        out
    }
}

/// The id of the finding that reads one variant or event, the same whichever
/// source presents it, so a link to it holds while the run's steps finish.
/// A key with a character an id cannot hold (a comma list, a symbolic allele)
/// or too long for an id (80 characters) ends in a 64-bit digest of the key
/// instead of its tail, so two keys share an id only by a 64-bit collision.
fn key_id(key: &Key) -> String {
    let (head, parts) = match key {
        Key::Allele(k) => (
            "variant",
            [
                k.chrom.clone(),
                k.pos.to_string(),
                k.ref_allele.clone(),
                k.alt_allele.clone(),
            ],
        ),
        Key::Event(k) => (
            "event",
            [
                k.chrom.clone(),
                k.start.to_string(),
                k.end.to_string(),
                k.kind.clone(),
            ],
        ),
    };
    let mut all: Vec<&str> = vec![head];
    all.extend(parts.iter().map(String::as_str));
    let text = slug_text(&all);
    let plain = parts
        .iter()
        .all(|p| p.bytes().all(|b| b.is_ascii_alphanumeric()));
    if plain && text.len() <= 80 {
        return text;
    }
    let d = sha1(format!("{head}:{}", parts.join(":")).as_bytes());
    let digest = format!("{:08x}{:08x}", d[0], d[1]);
    let keep = text.len().min(80 - 1 - digest.len());
    format!("{}-{digest}", text[..keep].trim_end_matches('-'))
}

/// `parts` joined by `-`, lower case, every run of other characters one `-`.
fn slug_text(parts: &[&str]) -> String {
    let raw = parts
        .iter()
        .copied()
        .filter(|p| !p.is_empty())
        .collect::<Vec<_>>()
        .join("-");
    let mut id = String::new();
    let mut gap = false;
    for ch in raw.to_lowercase().chars() {
        if ch.is_ascii_alphanumeric() {
            if gap && !id.is_empty() {
                id.push('-');
            }
            id.push(ch);
            gap = false;
        } else {
            gap = true;
        }
    }
    id
}

fn slug(parts: &[&str]) -> String {
    let raw = parts
        .iter()
        .copied()
        .filter(|p| !p.is_empty())
        .collect::<Vec<_>>()
        .join("-");
    let mut id = slug_text(parts);
    if id.len() > 80 {
        // IDs are bookmarked URLs. Keep the original SHA-1 suffix for long alleles.
        id = format!(
            "{}-{:08x}",
            id[..71].trim_end_matches('-'),
            sha1_prefix(raw.as_bytes())
        );
    }
    if id.is_empty() { "finding".into() } else { id }
}

// Only the first digest word is part of the existing finding ID format.
fn sha1_prefix(bytes: &[u8]) -> u32 {
    sha1(bytes)[0]
}

/// The SHA-1 digest of `bytes` as its five words.
fn sha1(bytes: &[u8]) -> [u32; 5] {
    let mut message = bytes.to_vec();
    message.push(0x80);
    message.resize((message.len() + 8).div_ceil(64) * 64 - 8, 0);
    message.extend_from_slice(&(bytes.len() as u64 * 8).to_be_bytes());
    let mut digest = [
        0x67452301_u32,
        0xefcdab89,
        0x98badcfe,
        0x10325476,
        0xc3d2e1f0,
    ];
    for block in message.chunks_exact(64) {
        let mut words = [0_u32; 80];
        for (word, bytes) in words.iter_mut().zip(block.chunks_exact(4)) {
            *word = u32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        }
        for i in 16..80 {
            words[i] = (words[i - 3] ^ words[i - 8] ^ words[i - 14] ^ words[i - 16]).rotate_left(1);
        }
        let [mut a, mut b, mut c, mut d, mut e] = digest;
        for (i, word) in words.into_iter().enumerate() {
            let (f, k) = match i {
                0..20 => ((b & c) | (!b & d), 0x5a827999),
                20..40 => (b ^ c ^ d, 0x6ed9eba1),
                40..60 => ((b & c) | (b & d) | (c & d), 0x8f1bbcdc),
                _ => (b ^ c ^ d, 0xca62c1d6),
            };
            let next = a
                .rotate_left(5)
                .wrapping_add(f)
                .wrapping_add(e)
                .wrapping_add(k)
                .wrapping_add(word);
            [a, b, c, d, e] = [next, a, b.rotate_left(30), c, d];
        }
        for (word, x) in digest.iter_mut().zip([a, b, c, d, e]) {
            *word = word.wrapping_add(x);
        }
    }
    digest
}

fn error_kind(error: &Malformed) -> &'static str {
    if error.0.contains("missing") {
        "KeyError"
    } else if error.0.contains("not a number") || error.0.contains("not an integer") {
        "ValueError"
    } else {
        "TypeError"
    }
}

fn add_row(
    found: &mut Vec<Finding>,
    card: &'static str,
    level: Level,
    read: impl FnOnce() -> Read<Option<Finding>>,
) {
    match read() {
        Ok(Some(f)) => found.push(f),
        Ok(None) => {}
        Err(err) => found.push(unreadable(card, level, found.len(), error_kind(&err))),
    }
}

fn unreadable(card: &'static str, level: Level, index: usize, kind: &str) -> Finding {
    Finding::new(
        level,
        card,
        &["unreadable", card, &index.to_string()],
        "A row of this section could not be read",
        format!(
            "One row of this section holds a value of a kind the page cannot read ({kind}). The other rows show as usual; the report and its files have the row as the step wrote it."
        ),
    )
}

fn object_row(v: &Value) -> Read<()> {
    if matches!(v, Value::Object(_)) {
        Ok(())
    } else {
        Err(Malformed("row is not an object".to_owned()))
    }
}

fn evidence_label_value(item: &Value) -> Option<(&str, &str)> {
    let pair = list(item);
    Some((str_val(pair.first()?), str_val(pair.get(1)?)))
}

fn push_evidence_unique(target: &mut Vec<Value>, label: &str, value: &str) {
    if label.is_empty() || value.is_empty() || value == "." {
        return;
    }
    let entry = strings([plain(label), plain(value)]);
    if !target.contains(&entry) {
        target.push(entry);
    }
}

fn has_evidence_label(target: &[Value], label: &str) -> bool {
    target
        .iter()
        .any(|item| evidence_label_value(item).is_some_and(|(k, _)| k == label))
}

/// Fold a secondary source's evidence and genes into the finding that
/// shows the same variant or event.
fn merge_secondary(winner: &mut Finding, other: Finding) {
    winner.close_with_act |= other.close_with_act;
    for gene in str_val(&winner.gene)
        .split(',')
        .chain(str_val(&other.gene).split(','))
        .chain(other.genes.iter().map(String::as_str))
        .map(str::trim)
        .filter(|gene| !gene.is_empty())
    {
        if !winner.genes.iter().any(|known| known == gene) {
            winner.genes.push(gene.to_owned());
        }
    }
    match other.card {
        "carrier-list" => {
            if let Some(ctx) = &other.carrier_context {
                push_evidence_unique(&mut winner.evidence, "Carrier list", ctx);
            }
            for item in &other.evidence {
                if let Some((k, v)) = evidence_label_value(item) {
                    match k {
                        "Second hit in the gene" => {
                            push_evidence_unique(&mut winner.evidence, k, v)
                        }
                        "Call" => push_evidence_unique(&mut winner.evidence, "Carrier call", v),
                        "Interpretation" => {
                            push_evidence_unique(&mut winner.evidence, "Carrier interpretation", v)
                        }
                        "ClinVar condition" => push_evidence_unique(&mut winner.evidence, k, v),
                        _ => {}
                    }
                }
            }
        }
        "cpsr" => {
            for item in &other.evidence {
                if let Some((k, v)) = evidence_label_value(item) {
                    let mapped = match k {
                        "Class" => "CPSR class".to_owned(),
                        "ClinVar" => "CPSR ClinVar".to_owned(),
                        "Call" => "CPSR call".to_owned(),
                        _ if k.starts_with("CPSR") => k.to_owned(),
                        _ => format!("CPSR {k}"),
                    };
                    push_evidence_unique(&mut winner.evidence, &mapped, v);
                }
            }
        }
        "clinvar" => {
            for item in &other.evidence {
                if let Some((k, v)) = evidence_label_value(item) {
                    if k == "Genotype" && has_evidence_label(&winner.evidence, "Genotype") {
                        continue;
                    }
                    let mapped = match k {
                        "Significance" => "ClinVar significance".to_owned(),
                        "Frequency" => "ClinVar frequency".to_owned(),
                        "Call" => "ClinVar call".to_owned(),
                        _ => k.to_owned(),
                    };
                    push_evidence_unique(&mut winner.evidence, &mapped, v);
                }
            }
        }
        "structural-variants" => {
            for item in &other.evidence {
                if let Some((k, v)) = evidence_label_value(item) {
                    let mapped = match k {
                        "Class" => "AnnotSV class",
                        "Genotype" if has_evidence_label(&winner.evidence, "Genotype") => {
                            "AnnotSV genotype"
                        }
                        _ => k,
                    };
                    push_evidence_unique(&mut winner.evidence, mapped, v);
                }
            }
        }
        _ => {
            for item in &other.evidence {
                if let Some((k, v)) = evidence_label_value(item) {
                    push_evidence_unique(&mut winner.evidence, k, v);
                }
            }
        }
    }
}

/// The run's step states now (`state.json` `steps`: step -> `done`,
/// `running`, `waiting`, `failed`, ...), when the live site knows them.
type LiveSteps = HashMap<String, String>;

fn live_steps(steps: &Value) -> LiveSteps {
    match steps {
        Value::Array(rows) => rows
            .iter()
            .map(|r| (text(val(r, "step")), text(val(r, "state"))))
            .filter(|(k, _)| !k.is_empty())
            .collect(),
        _ => LiveSteps::new(),
    }
}

/// Whether the page shows card `id` now, by the same rule as `gate` in
/// `assets/live/person.js`: a card shows once one of its steps is done
/// (and it has a section), or when none of its steps is in the run and it
/// has one; a step still waiting, running or failed holds it back.
fn card_shows(summary: &Summary, id: &str, steps: &LiveSteps) -> bool {
    let Some(sec) = og_render::chapters::section(id) else {
        return true;
    };
    let raw = summary.get("sections").unwrap_or(&Value::Null);
    let mut card_steps: Vec<String> = Vec::new();
    for key in sec.keys {
        let step = get(raw, key)
            .and_then(|v| get(v, "step"))
            .filter(|v| truthy(v))
            .map_or_else(|| step_of(key).to_owned(), text);
        if step != "?" && !card_steps.contains(&step) {
            card_steps.push(step);
        }
    }
    let missing = card_rank(summary, id) == 3;
    let known: Vec<&str> = card_steps
        .iter()
        .filter_map(|s| steps.get(s).map(String::as_str))
        .collect();
    if known.contains(&"done") {
        !missing
    } else if known
        .iter()
        .any(|s| matches!(*s, "running" | "waiting" | "failed"))
    {
        false
    } else {
        known.is_empty() && !missing
    }
}

/// How well the page can show card `id` and a finding filed under it: 0 for
/// a card whose sections ran, 1 for one partly there, 2 for a failed or stale
/// card (its step failed or must run again, so the page holds it back), 3 for
/// a card none of whose sections ran.
fn card_rank(summary: &Summary, id: &str) -> u8 {
    og_render::chapters::section(id).map_or(0, |sec| {
        let states: Vec<_> = sec.keys.iter().map(|k| summary.section(k).state).collect();
        match FrameState::of(&states) {
            FrameState::Ok => 0,
            FrameState::Part | FrameState::Incomplete => 1,
            FrameState::Failed | FrameState::Stale => 2,
            FrameState::Missing => 3,
        }
    })
}

/// The genome viewer locus of a merged finding: the spelling with a `chr`
/// prefix first (the reference's names), then the smallest, so the order of
/// the source rows never changes it.
fn canonical_viewer(members: &[Finding]) -> Option<String> {
    members
        .iter()
        .filter_map(|f| f.viewer.as_deref())
        .min_by_key(|v| {
            (
                !v.get(..3).is_some_and(|h| h.eq_ignore_ascii_case("chr")),
                *v,
            )
        })
        .map(str::to_owned)
}

/// The allele frequency of a merged finding: the highest known one when
/// several rows give one, so the order of the rows never changes it; the
/// shown finding's own value when none is a number.
fn merged_af(members: &[Finding], shown: &Finding) -> Value {
    members
        .iter()
        .filter_map(|f| match &f.af {
            v @ Value::Int(_) => Some((num(Some(v))?, v)),
            v @ Value::Float(x) if x.is_finite() => Some((*x, v)),
            _ => None,
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map_or_else(|| shown.af.clone(), |(_, v)| v.clone())
}

/// One finding for the sources that read one variant or event, under the id
/// of that variant or event. The carrier list can set the level for a
/// ClinVar row only when it reads the same allele in every gene the row
/// names. A row that may only merge (a dominant gene's single carrier row)
/// never sets the level, and alone it shows nothing.
///
/// One rule picks the source that presents it: the highest level among the
/// sources whose card the page shows now (by the run's step states), then
/// the card that ran best, then source order. With no step states, or when
/// no such card shows, every source that sets the level takes part. A source
/// whose card the page holds back and whose level is above the one shown is
/// not a current call: it adds no evidence until its step is done. The rest
/// fold into the evidence, and their cards count as covered.
fn resolve_group(
    summary: &Summary,
    steps: Option<&LiveSteps>,
    mut members: Vec<Finding>,
    covered: &mut HashSet<&'static str>,
    canonical_ids: bool,
) -> Option<Finding> {
    // A ClinVar condition of the allele that is dominant is not the
    // carrier list's recessive reading, so ClinVar keeps its level then.
    let carrier_genes: HashSet<_> = members
        .iter()
        .filter(|f| f.card == "carrier-list" && !f.merge_only)
        .map(|f| str_val(&f.gene))
        .filter(|gene| !gene.is_empty())
        .collect();
    let has_dominant_condition = members.iter().any(|f| f.dominant_condition);
    let sets_level = |f: &Finding| {
        !f.merge_only
            && (f.card != "clinvar"
                || has_dominant_condition
                || !str_val(&f.gene)
                    .split(',')
                    .all(|gene| carrier_genes.contains(gene.trim())))
    };
    let shows = |f: &Finding| steps.is_none_or(|st| card_shows(summary, f.card, st));
    let eligible: Vec<usize> = (0..members.len())
        .filter(|&i| sets_level(&members[i]))
        .collect();
    if eligible.is_empty() {
        // Only rows that may merge, held back on purpose: their card is
        // read, so it adds no "the report flags this section" finding.
        covered.extend(members.iter().map(|f| f.card));
        return None;
    }
    let showing: Vec<usize> = eligible
        .iter()
        .copied()
        .filter(|&i| shows(&members[i]))
        .collect();
    let pool = if showing.is_empty() {
        eligible
    } else {
        showing
    };
    let level = pool.iter().map(|&i| members[i].level).min()?;
    let pick = pool
        .into_iter()
        .filter(|&i| members[i].level == level)
        .min_by_key(|&i| (card_rank(summary, members[i].card), i))?;
    let id = if canonical_ids {
        members[pick].key.as_ref().map(key_id)
    } else {
        None
    };
    let viewer = canonical_viewer(&members);
    let af = merged_af(&members, &members[pick]);
    let mut aliases: Vec<String> = Vec::new();
    for f in &members {
        if !aliases.contains(&f.id) {
            aliases.push(f.id.clone());
        }
    }
    let mut shown = members.remove(pick);
    for other in members {
        covered.insert(other.card);
        if other.level < shown.level && !shows(&other) {
            continue;
        }
        merge_secondary(&mut shown, other);
    }
    if let Some(id) = id {
        aliases.retain(|a| *a != id);
        shown.id = id;
        shown.aliases = aliases;
    }
    shown.viewer = viewer;
    shown.af = af;
    Some(shown)
}

fn finding_rows(summary: &Summary) -> Vec<Finding> {
    finding_rows_with_cards(summary, None).0
}

fn source_findings(summary: &Summary, page: bool) -> Vec<Finding> {
    let mut rows = Vec::new();
    clinical::clinical_findings(summary, &mut rows);
    clinvar::findings(summary, page, &mut rows);
    sv::findings(summary, page, &mut rows);
    clinical::family_findings(summary, &mut rows);
    pgx::findings(summary, &mut rows);
    qc::findings(summary, &mut rows);
    rows
}

fn finding_rows_with_cards(
    summary: &Summary,
    steps: Option<&LiveSteps>,
) -> (Vec<Finding>, HashSet<&'static str>) {
    group_findings(summary, steps, source_findings(summary, true), true)
}

fn group_findings(
    summary: &Summary,
    steps: Option<&LiveSteps>,
    rows: impl IntoIterator<Item = Finding>,
    canonical_ids: bool,
) -> (Vec<Finding>, HashSet<&'static str>) {
    // Group the findings that read one variant or event, in the order the
    // first of each was found.
    enum Slot {
        Plain(Box<Finding>),
        Group(usize),
    }
    let mut slots = Vec::new();
    let mut groups: Vec<Vec<Finding>> = Vec::new();
    let mut group_of: HashMap<Key, usize> = HashMap::new();
    let mut covered_cards = HashSet::new();
    for f in rows {
        match f.key.clone() {
            Some(key) => {
                if let Some(&g) = group_of.get(&key) {
                    groups[g].push(f);
                } else {
                    group_of.insert(key, groups.len());
                    slots.push(Slot::Group(groups.len()));
                    groups.push(vec![f]);
                }
            }
            None if f.merge_only => {
                covered_cards.insert(f.card);
            }
            None => slots.push(Slot::Plain(Box::new(f))),
        }
    }

    // A ClinVar row no other source read, of an allele a gene-level finding
    // stands for (the two hits of a gene), folds into that finding.
    let mut absorber: HashMap<VariantKey, usize> = HashMap::new();
    for (i, slot) in slots.iter().enumerate() {
        if let Slot::Plain(f) = slot {
            for k in &f.absorbs {
                absorber.entry(k.clone()).or_insert(i);
            }
        }
    }
    let mut absorbed: Vec<(usize, usize)> = Vec::new();
    for (g, members) in groups.iter().enumerate() {
        if let Some(Key::Allele(k)) = members[0].key.as_ref()
            && members.iter().all(|f| f.card == "clinvar")
            && let Some(&i) = absorber.get(k)
        {
            absorbed.push((g, i));
        }
    }

    let mut groups: Vec<Option<Vec<Finding>>> = groups.into_iter().map(Some).collect();
    for &(g, i) in &absorbed {
        if let (Some(members), Slot::Plain(target)) = (groups[g].take(), &mut slots[i]) {
            for other in members {
                covered_cards.insert(other.card);
                if !target.aliases.contains(&other.id) {
                    target.aliases.push(other.id.clone());
                }
                merge_secondary(target, other);
            }
        }
    }

    let mut merged: Vec<Finding> = Vec::new();
    let mut seen_ids: HashSet<String> = HashSet::new();
    for slot in slots {
        let (f, keyed) = match slot {
            Slot::Plain(f) => (Some(*f), false),
            Slot::Group(g) => (
                groups[g].take().and_then(|members| {
                    resolve_group(summary, steps, members, &mut covered_cards, canonical_ids)
                }),
                true,
            ),
        };
        let Some(mut f) = f else { continue };
        if keyed {
            // A distinct variant or event is never dropped: on an id clash
            // (a 64-bit digest collision) it takes the next free `-2`, `-3`.
            let base = f.id.clone();
            let mut n = 2;
            while seen_ids.contains(&f.id) {
                let tail = format!("-{n}");
                let keep = base.len().min(80 - tail.len());
                f.id = format!("{}{tail}", base[..keep].trim_end_matches('-'));
                n += 1;
            }
        }
        if seen_ids.insert(f.id.clone()) {
            merged.push(f);
        }
    }
    // An old id opens a finding only when it names that one finding: one
    // that is another finding's id, or that two findings had, opens none.
    let mut alias_count: HashMap<String, usize> = HashMap::new();
    for f in &merged {
        for a in &f.aliases {
            *alias_count.entry(a.clone()).or_default() += 1;
        }
    }
    for f in &mut merged {
        f.aliases
            .retain(|a| alias_count[a] == 1 && !seen_ids.contains(a));
    }
    (merged, covered_cards)
}

const JOURNAL: [(&str, &str, &str); 10] = [
    ("act", "To act on", "Is there anything to take to a doctor?"),
    (
        "medicines",
        "Medicines",
        "Which medicines should a prescriber know about?",
    ),
    (
        "family",
        "For your family",
        "What could I pass on to a child?",
    ),
    (
        "look",
        "Worth a look",
        "What deserves a conversation, but is not a diagnosis?",
    ),
    (
        "trust",
        "Can I trust this?",
        "This is about the data, not about the person.",
    ),
    ("origins", "Origins", "Where do my ancestors come from?"),
    (
        "traits",
        "Traits and scores",
        "What do studies say about traits and risk scores?",
    ),
    (
        "assessed",
        "Assessed, no finding",
        "What each step looked at, and what it does not see.",
    ),
    (
        "cannot",
        "What it cannot see",
        "What no step of this run looks at.",
    ),
    (
        "sources",
        "Sources and files",
        "The databases, the report and the files behind this page.",
    ),
];

fn journal(
    cards: &mut [Obj],
    found: &mut Vec<Finding>,
    covered_cards: &HashSet<&'static str>,
) -> (Value, Value) {
    let mut have: HashSet<_> = found.iter().map(|f| f.card).collect();
    have.extend(covered_cards.iter().copied());
    let defs = CHAPTERS.iter().flat_map(|chapter| chapter.sections);
    for (card, sec) in cards.iter().zip(defs) {
        if truthy(&card["flagged"])
            && !have.contains(sec.id)
            && !matches!(str_val(&card["state"]), "missing" | "failed")
        {
            let level = if str_val(&card["chapter"]) == "quality" {
                Level::Trust
            } else {
                Level::Review
            };
            let mut finding = Finding::new(
                level,
                sec.id,
                &["card", sec.id],
                sec.title,
                text_or(
                    &card["headline"],
                    &format!("The report flags this section: {}.", sec.title),
                ),
            );
            finding.evidence = list(&card["facts"])
                .iter()
                .take(4)
                .filter(|v| list(v).get(1) != Some(&s(".")))
                .cloned()
                .collect();
            found.push(finding);
        }
    }
    let mut info = 0;
    for card in cards.iter_mut() {
        let id = str_val(&card["id"]);
        let related: Vec<_> = found.iter().filter(|f| f.card == id).collect();
        let top = related.iter().map(|f| f.level).min();
        let chapter = str_val(&card["chapter"]);
        let home = match chapter {
            "quality" => 5,
            "clinical" => top.map_or(8, Level::section),
            "carrier" => 3,
            "medicines" => 2,
            "ancestry" => 6,
            "traits" => 7,
            _ => 10,
        };
        let level = if matches!(str_val(&card["state"]), "missing" | "failed") {
            None
        } else {
            Some(top.unwrap_or(if chapter == "quality" {
                Level::Trust
            } else if truthy(&card["flagged"]) {
                Level::Review
            } else {
                Level::Info
            }))
        };
        info += usize::from(level == Some(Level::Info));
        card.insert("level".into(), level.map_or(Value::Null, |v| s(v.name())));
        card.insert("section".into(), int(home));
        card.insert("findings".into(), strings(related.iter().map(|f| &f.id)));
    }
    let levels = Level::ALL
        .into_iter()
        .map(|lv| {
            (
                lv.name().to_owned(),
                int(if lv == Level::Info {
                    info
                } else {
                    found.iter().filter(|f| f.level == lv).count()
                }),
            )
        })
        .collect();
    let sections = JOURNAL
        .iter()
        .enumerate()
        .map(|(index, (key, title, question))| {
            let n = index + 1;
            obj([
                ("n", int(n)),
                ("key", s(key)),
                ("title", s(title)),
                ("question", s(question)),
                (
                    "findings",
                    strings(
                        found
                            .iter()
                            .filter(|f| f.level.section() == n)
                            .map(|f| &f.id),
                    ),
                ),
                (
                    "cards",
                    strings(
                        cards
                            .iter()
                            .filter(|c| c["section"] == int(n))
                            .map(|c| str_val(&c["id"])),
                    ),
                ),
            ])
        })
        .collect();
    (Value::Object(levels), Value::Array(sections))
}

fn parsed(summary: &Value) -> Result<Summary, String> {
    if get(summary, "sections")
        .is_some_and(|value| truthy(value) && !matches!(value, Value::Object(_)))
    {
        return Err("expected a summary sections object".to_owned());
    }
    let normalized;
    let input = if get(summary, "sections").is_some() {
        summary
    } else if !truthy(summary) || matches!(summary, Value::Object(_)) {
        let mut root: Obj = fields(summary)
            .map(|(k, v)| (k.to_owned(), v.clone()))
            .collect();
        root.insert("sections".into(), Value::Object(Obj::new()));
        normalized = Value::Object(root);
        &normalized
    } else {
        return Err("expected a summary object".to_owned());
    };
    let json = dumps(input, &Dump::default()).map_err(|e| format!("{e:?}"))?;
    Summary::parse(&json).map_err(|e| e.to_string())
}

/// Build the live site's results JSON from an already read summary.
pub fn build(
    sample: &str,
    summary: &Value,
    files: Option<&BTreeSet<String>>,
) -> Result<Value, String> {
    Ok(build_summary(sample, &parsed(summary)?, files, None))
}

/// [`build`] for the live site, which also knows the run's step states now
/// (`state.json` `steps`): a variant several sources report is filed under a
/// source whose card the page shows at this moment.
pub fn build_with_steps(
    sample: &str,
    summary: &Value,
    files: Option<&BTreeSet<String>>,
    steps: Option<&Value>,
) -> Result<Value, String> {
    let steps = steps.map(live_steps);
    Ok(build_summary(
        sample,
        &parsed(summary)?,
        files,
        steps.as_ref(),
    ))
}

fn build_summary(
    sample: &str,
    summary: &Summary,
    files: Option<&BTreeSet<String>>,
    steps: Option<&LiveSteps>,
) -> Value {
    let mut cards: Vec<_> = CHAPTERS
        .iter()
        .flat_map(|chapter| {
            chapter
                .sections
                .iter()
                .map(|sec| card(sec, chapter.id, summary, files))
        })
        .collect();
    let (mut found, covered_cards) = finding_rows_with_cards(summary, steps);
    let (levels, journal) = journal(&mut cards, &mut found, &covered_cards);
    let lead = headlines::lead(summary, &found);
    let veil = veil::build(summary, &found, &cards, &lead);
    let findings = found.iter().map(|f| f.json(&cards, &found)).collect();
    let attention = cards.iter().filter(|c| truthy(&c["attention"])).count();
    let mut cards = cards.into_iter();
    let chapters = CHAPTERS
        .iter()
        .map(|chapter| {
            let cards: Vec<_> = cards.by_ref().take(chapter.sections.len()).collect();
            let attention = cards.iter().filter(|c| truthy(&c["attention"])).count();
            obj([
                ("key", s(chapter.id)),
                ("title", s(chapter.title)),
                ("question", s(chapter.question)),
                (
                    "sections",
                    Value::Array(cards.into_iter().map(Value::Object).collect()),
                ),
                ("attention", int(attention)),
            ])
        })
        .collect();
    let root = summary.root();
    let sex = summary.section("sex_check").data;
    let databases = fields(val(root, "databases"))
        .filter(|(_, v)| {
            matches!(
                v,
                Value::Str(_) | Value::Int(_) | Value::Float(_) | Value::Bool(_)
            )
        })
        .map(|(k, v)| (k.to_owned(), s(&plain(&cell(v)))))
        .collect();
    obj([
        ("schema_version", Value::Int(1)),
        ("sample", s(sample)),
        ("generated_utc", val(root, "generated_utc").clone()),
        (
            "person",
            obj([
                ("sample", s(sample)),
                (
                    "declared_sex",
                    val(val(root, "run"), "declared_sex").clone(),
                ),
                ("inferred_sex", val(sex, "inferred_sex").clone()),
                ("karyotype", val(sex, "karyotype").clone()),
            ]),
        ),
        ("chapters", Value::Array(chapters)),
        ("findings", Value::Array(findings)),
        ("levels", levels),
        ("journal", journal),
        (
            "lead",
            Value::Array(lead.into_iter().map(|p| p.json()).collect()),
        ),
        (
            "level_words",
            Value::Object(
                Level::ALL
                    .into_iter()
                    .map(|lv| (lv.name().into(), s(lv.words())))
                    .collect(),
            ),
        ),
        ("databases", Value::Object(databases)),
        ("attention", int(attention)),
        (
            "not_assessed",
            strings(
                list(val(root, "not_assessed"))
                    .iter()
                    .map(|v| plain(&text(v))),
            ),
        ),
        (
            "not_run",
            strings(list(val(root, "not_run")).iter().map(|v| plain(&text(v)))),
        ),
        (
            "new_since",
            get(root, "new_since")
                .filter(|v| truthy(v))
                .cloned()
                .unwrap_or(Value::Null),
        ),
        (
            "charts",
            obj([
                ("clinvar", s("clinvar")),
                ("genome", s("clinvar")),
                ("mito", s("mito")),
                ("ancestry", s("ancestry-fine")),
                ("prs", s("prs")),
            ]),
        ),
        ("veil", veil),
    ])
}

/// Build the live home page's counts and its open and closed lead.
pub fn overview(summary: &Value) -> Result<Value, String> {
    let summary = parsed(summary)?;
    Ok(headlines::overview(
        &summary,
        &build_summary("", &summary, None, None),
    ))
}

/// The results a report's search index needs to tag.
pub fn closable_of(root: &Value) -> Vec<og_render::index::Closable> {
    parsed(root).map_or_else(
        |_| Vec::new(),
        |summary| veil::spans(&finding_rows(&summary)),
    )
}

/// One finding of the results page, typed for a reader outside the site
/// (`og mcp`), from the page's own builders.
#[derive(Debug, Clone, PartialEq)]
pub struct FindingView {
    pub id: String,
    /// `act`, `medicine`, `review`, `carrier` or `trust`.
    pub level: &'static str,
    /// The level as the page words it ("Tell your prescriber").
    pub level_words: &'static str,
    /// The report section (card) the finding comes from.
    pub section: &'static str,
    pub title: String,
    pub text: String,
    /// The gene as the row gives it; a row over several genes may name
    /// them all here ("BRCA1,NBR2") or only the first, so a reader that
    /// gates by gene must read `genes`, the title and the text too.
    pub gene: Option<String>,
    /// Every gene the row covers, for a row that lists them (a structural
    /// variant over several genes); else empty.
    pub genes: Vec<String>,
    pub detail: Option<String>,
    /// `(label, value)` pairs.
    pub evidence: Vec<(String, String)>,
    pub caveat: Vec<String>,
    pub plan: &'static [&'static str],
    /// The locus the reads viewer opens.
    pub viewer: Option<String>,
}

impl FindingView {
    /// CPSR sensitivity is independent of the finding's clinical level.
    pub fn closes_with_act(&self) -> bool {
        self.level == "act" || self.section == "cpsr"
    }
}

/// Read source findings with their original IDs so a reader can filter each
/// row before deduplicating or relating results. ClinVar and Exomiser rows
/// include entries beyond the page's limits. Exomiser titles omit rank. The
/// live page builds its own findings for flagged cards without source rows.
/// An unreadable summary returns an error.
pub fn findings(summary: &Value) -> Result<Vec<FindingView>, String> {
    let summary = parsed(summary)?;
    let cards = finding_cards(&summary);
    Ok(source_findings(&summary, false)
        .iter()
        .map(|f| finding_view(f, &cards))
        .collect())
}

/// Apply a reader's visibility policy before grouping by exact allele or
/// event. The policy can inspect all raw sources, but only rows it allows
/// contribute to the displayed finding, its level and its evidence.
/// Keep the winning source's ID for readers using the source IDs.
pub fn grouped_findings<T>(
    summary: &Value,
    policy: impl FnOnce(&[FindingView]) -> T,
    allows: impl Fn(&FindingView, &T) -> bool,
) -> Result<(T, Vec<FindingView>), String> {
    let summary = parsed(summary)?;
    let cards = finding_cards(&summary);
    let sources = source_findings(&summary, false);
    let views: Vec<_> = sources.iter().map(|f| finding_view(f, &cards)).collect();
    let policy = policy(&views);
    let visible = sources
        .into_iter()
        .zip(views)
        .filter_map(|(f, view)| allows(&view, &policy).then_some(f));
    let grouped = group_findings(&summary, None, visible, false).0;
    let findings = grouped.iter().map(|f| finding_view(f, &cards)).collect();
    Ok((policy, findings))
}

fn finding_cards(summary: &Summary) -> Vec<Obj> {
    CHAPTERS
        .iter()
        .flat_map(|chapter| {
            chapter
                .sections
                .iter()
                .map(|sec| card(sec, chapter.id, summary, None))
        })
        .collect()
}

fn finding_view(f: &Finding, cards: &[Obj]) -> FindingView {
    let caveat = cards
        .iter()
        .find(|c| c.get("id").is_some_and(|v| str_val(v) == f.card))
        .and_then(|c| c.get("caveat"))
        .map(|v| list(v).iter().map(text).collect())
        .unwrap_or_default();
    let gene = match &f.gene {
        Value::Null => None,
        v => Some(text(v)).filter(|g| !g.is_empty()),
    };
    let evidence = f
        .evidence
        .iter()
        .map(|pair| {
            let pair = list(pair);
            (
                pair.first().map(text).unwrap_or_default(),
                pair.get(1).map(text).unwrap_or_default(),
            )
        })
        .collect();
    FindingView {
        level: f.level.name(),
        level_words: f.level.words(),
        section: f.card,
        plan: f.level.plan(),
        id: f.id.clone(),
        title: f.title.clone(),
        text: f.text.clone(),
        gene,
        genes: f.genes.clone(),
        detail: f.detail.clone(),
        evidence,
        caveat,
        viewer: f.viewer.clone(),
    }
}

#[derive(Default)]
struct Args {
    summary: String,
    sample: Option<String>,
    files: BTreeSet<String>,
    out: Option<String>,
    overview: bool,
    spans: bool,
    tag_search: bool,
}

fn args(argv: &[String]) -> Result<Args, String> {
    let mut args = Args::default();
    let mut argv = argv.iter();
    while let Some(arg) = argv.next() {
        let next = |argv: &mut std::slice::Iter<'_, String>| {
            argv.next()
                .cloned()
                .ok_or_else(|| format!("{arg} needs a value"))
        };
        match arg.as_str() {
            "--overview" => args.overview = true,
            "--spans" => args.spans = true,
            "--tag-search" => args.tag_search = true,
            "--sample" => args.sample = Some(next(&mut argv)?),
            "--file" => {
                args.files.insert(next(&mut argv)?);
            }
            "--out" => args.out = Some(next(&mut argv)?),
            "--summary" if args.summary.is_empty() => args.summary = next(&mut argv)?,
            path if (!path.starts_with('-') || path == "-") && args.summary.is_empty() => {
                args.summary.clone_from(arg)
            }
            _ => return Err(format!("unexpected argument: {arg}")),
        }
    }
    if args.summary.is_empty() {
        return Err("a summary is required".into());
    }
    if [args.overview, args.spans, args.tag_search]
        .into_iter()
        .filter(|flag| *flag)
        .count()
        > 1
    {
        return Err("--overview, --spans and --tag-search are mutually exclusive".into());
    }
    Ok(args)
}

/// Dispatch the live results verb. With `-`, read a filtered summary from stdin.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if argv
        .iter()
        .any(|arg| matches!(arg.as_str(), "-h" | "--help"))
    {
        let _ = writeln!(out, "{USAGE}");
        return 0;
    }
    let args = match args(argv) {
        Ok(args) => args,
        Err(why) => {
            let _ = writeln!(err, "{USAGE}\nog live results: {why}");
            return 2;
        }
    };
    let run = || -> Result<(), String> {
        let text = if args.summary == "-" {
            std::io::read_to_string(std::io::stdin())
        } else {
            std::fs::read_to_string(&args.summary)
        }
        .map_err(|e| e.to_string())?;
        let root = pycompat::json::loads(&text).map_err(|e| e.to_string())?;
        // Stdin has no sample directory that can authorize secondary AnnotSV rows.
        let mut hide_secondary = args.summary == "-";
        if args.summary != "-" && !args.tag_search {
            let dir = std::path::Path::new(&args.summary)
                .parent()
                .unwrap_or(std::path::Path::new("."));
            hide_secondary =
                !og_summary::secondary_findings::enabled(dir).map_err(|e| e.to_string())?;
        }
        if hide_secondary && !args.tag_search && !og_summary::secondary_findings::filtered(&root) {
            return Err("secondary findings are off. Generate a filtered summary first.".into());
        }
        let result = if args.tag_search {
            let root = pycompat::json::loads(&text).map_err(|e| e.to_string())?;
            let summary = parsed(val(&root, "summary"))?;
            let mut terms = val(&root, "terms").clone();
            veil::tag_search(&mut terms, &veil::spans(&finding_rows(&summary)))?;
            terms
        } else {
            let mut root =
                og_summary::callability::load_summary(&text).map_err(|e| e.to_string())?;
            if hide_secondary {
                og_summary::collect::group_c::prune_saved_annotsv(&mut root);
            }
            let summary = parsed(&root)?;
            if args.spans {
                veil::spans_json(&finding_rows(&summary))
            } else if args.overview {
                headlines::overview(&summary, &build_summary("", &summary, None, None))
            } else {
                let sample = args
                    .sample
                    .as_deref()
                    .unwrap_or_else(|| string(summary.root(), "sample"));
                build_summary(sample, &summary, Some(&args.files), None)
            }
        };
        let body = dumps(
            &result,
            &Dump {
                indent: Some(2),
                ..Dump::default()
            },
        )
        .map_err(|e| format!("{e:?}"))?;
        if let Some(path) = args.out {
            let mut file = og_io::AtomicFile::create(path).map_err(|e| e.to_string())?;
            writeln!(file, "{body}")
                .and_then(|_| file.commit())
                .map_err(|e| e.to_string())
        } else {
            writeln!(out, "{body}").map_err(|e| e.to_string())
        }
    };
    match run() {
        Ok(()) => 0,
        Err(why) => {
            let _ = writeln!(err, "og live results: {why}");
            1
        }
    }
}

#[cfg(test)]
mod key_tests {
    use super::*;

    #[test]
    fn a_key_gives_one_id_whatever_its_spelling_and_two_keys_never_share_one() {
        let id = |v: &str| key_id(&Key::Allele(VariantKey::parse(v).unwrap()));
        assert_eq!(id("chr17:43057100 C>T"), "variant-17-43057100-c-t");
        assert_eq!(id("17:43057100 C>T"), id("CHR17:43057100 c>t"));
        assert_eq!(id("13:200 AGT>AT"), id("chr13:200 AG>A"));
        // Characters an id cannot hold add a digest: no collision.
        assert_ne!(id("13:200 A,C>G"), id("13:200 A>C,G"));
        assert!(id("13:200 A>C,G").starts_with("variant-13-200-a-c-g-"));
        let ev = key_id(&Key::Event(EventKey::parse("DEL chr17:100-200").unwrap()));
        assert_eq!(ev, "event-17-100-200-del");
        assert!(plugins_valid(&ev) && plugins_valid(&id("13:200 A>C,G")));
        // A key too long for an id ends in a 64-bit digest, within 80.
        let long = |tail: &str| id(&format!("1:100 A>{}{tail}", "C".repeat(90)));
        let (a, b) = (long("AGAATCAAC"), long("ATTACTAGT"));
        assert_ne!(a, b);
        for x in [&a, &b] {
            assert!(x.len() <= 80 && plugins_valid(x), "{x}");
            let digest = x.rsplit('-').next().unwrap();
            assert!(
                digest.len() == 16 && digest.bytes().all(|c| c.is_ascii_hexdigit()),
                "{x}"
            );
        }
    }

    fn plugins_valid(id: &str) -> bool {
        crate::plugins::valid_finding_id(id)
    }

    #[test]
    fn allele_keys_trim_shared_bases_and_any_chr_case() {
        let k = |c, p, r, a| VariantKey::from_parts(c, p, r, a).unwrap();
        assert_eq!(k("13", "200", "AGT", "AT"), k("chr13", "200", "AG", "A"));
        assert_eq!(k("cHr13", "200", "a", "g"), k("13", "200", "A", "G"));
        assert_eq!(k("1", "100", "CAT", "CGT"), k("1", "101", "A", "G"));
        assert_eq!(k("chrMT", "5", "A", "G"), k("M", "5", "A", "G"));
        assert_ne!(k("13", "200", "A", "G"), k("13", "200", "A", "T"));
        assert_ne!(k("13", "200", "AG", "A"), k("13", "201", "AG", "A"));
    }

    #[test]
    fn event_keys_read_both_spellings_and_never_meet_alleles() {
        let sf = EventKey::parse("DEL chr17:43057100-43060000").unwrap();
        assert_eq!(
            Some(sf.clone()),
            EventKey::from_parts("del", "17:43057100-43060000")
        );
        assert_ne!(
            Some(sf.clone()),
            EventKey::from_parts("DUP", "17:43057100-43060000")
        );
        assert_eq!(EventKey::parse("chr17:43057100 C>T"), None);
        assert_eq!(VariantKey::parse("DEL chr17:43057100-43060000"), None);
        assert_ne!(
            Key::Event(sf),
            Key::Allele(VariantKey::parse("chr17:43057100 C>T").unwrap())
        );
    }
}

#[cfg(test)]
mod literal_tests {
    use super::*;

    #[test]
    fn only_single_literal_alleles_are_trimmed() {
        let k = |c, p, r, a| VariantKey::from_parts(c, p, r, a).unwrap();
        assert_ne!(k("13", "200", "AC", "T,GC"), k("13", "200", "A", "T,G"));
        assert_eq!(k("13", "200", "AC", "T,GC").alt_allele, "T,GC");
        assert_eq!(k("13", "200", "AT", "<DEL>").ref_allele, "AT");
        assert_eq!(k("13", "200", "AT", "*").ref_allele, "AT");
        assert!(names_dominant_condition(&Value::Str(
            "Hearing loss, autosomal dominant".into()
        )));
        assert!(!names_dominant_condition(&Value::Str(
            "Codominant trait / recessive".into()
        )));
    }
}

#[cfg(test)]
mod step_tests {
    use super::*;

    #[test]
    fn a_card_shows_by_the_page_gate() {
        let sm = Summary::parse(
            r#"{"sections": {"clinical": {"state": "ok", "step": "23", "data": {}},
                "cpsr": {"state": "ok", "step": "17", "data": {}}}}"#,
        )
        .unwrap();
        let st = |pairs: &[(&str, &str)]| -> LiveSteps {
            pairs
                .iter()
                .map(|(a, b)| ((*a).to_owned(), (*b).to_owned()))
                .collect()
        };
        let waiting = st(&[("17", "done"), ("23", "waiting")]);
        assert!(card_shows(&sm, "cpsr", &waiting));
        assert!(!card_shows(&sm, "clinical-filter", &waiting));
        for held in ["running", "failed"] {
            assert!(!card_shows(&sm, "clinical-filter", &st(&[("23", held)])));
        }
        assert!(card_shows(&sm, "clinical-filter", &st(&[("23", "done")])));
        assert!(card_shows(&sm, "clinical-filter", &st(&[])));
        assert!(names_dominant_condition(&Value::Str(
            "Autosomal semidominant X".into()
        )));
        assert!(names_dominant_condition(&Value::Str(
            "Semi-dominant X".into()
        )));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merged_clinvar_finding_retains_the_carrier_interpretation() {
        let condition = "Synthetic ClinVar condition";
        let explanation = "result unclear; confirm with clinical testing";
        let mut clinvar = Finding::new(Level::Review, "clinvar", &["clinvar"], "ClinVar", "")
            .evidence("ClinVar condition", &s(condition));
        let carrier = Finding::new(Level::Carrier, "carrier-list", &["carrier"], "Carrier", "")
            .evidence("Interpretation", &s(explanation));

        merge_secondary(&mut clinvar, carrier);

        assert_eq!(clinvar.level, Level::Review);
        assert!(
            clinvar
                .evidence
                .iter()
                .filter_map(evidence_label_value)
                .eq([
                    ("ClinVar condition", condition),
                    ("Carrier interpretation", explanation),
                ]),
            "{:?}",
            clinvar.evidence
        );
    }
}
