//! The 1.0 allowlist for definitive two-allele wording, and its saved witness.

use super::clinvar::{Condition, Floor, obj};
use super::two_hits::{Deletion, VKey};
use indexmap::IndexMap;
use pycompat::json::Value;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub const TWO: &str = "two pathogenic alleles";
pub const UNPHASED: &str =
    "two variants found, phase not determined; confirm with clinical testing";
pub const UNCLEAR: &str = "result unclear; confirm with clinical testing";
const VERSION: i128 = 4;
const PHASE_COLUMNS: [&str; 12] = [
    "PGP_READ_PHASE_V1",
    "CHROM",
    "POS_1",
    "REF_1",
    "ALT_1",
    "POS_2",
    "REF_2",
    "ALT_2",
    "GENE",
    "CIS_READS",
    "TRANS_READS",
    "PHASE",
];

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Quality<'a> {
    pub gq: Option<i128>,
    pub dp: Option<i128>,
    pub ad: Option<&'a str>,
    pub floor: Floor,
    pub flagged: bool,
}

pub(super) struct Call<'a> {
    pub key: &'a VKey,
    pub gt: &'a str,
    pub quality: Quality<'a>,
    pub disease: &'a Disease,
    pub excluded: bool,
    pub specific: bool,
    pub predicted: bool,
}

#[derive(Default)]
pub(super) struct Disease {
    matched: BTreeSet<String>,
    mismatch: bool,
}

impl Disease {
    pub(super) fn of(
        gene: &str,
        conditions: &[Condition],
        matches: impl Fn(&Condition) -> bool,
    ) -> Self {
        let named: Vec<_> = conditions
            .iter()
            .filter(|c| super::acmg::explicit_disease(gene, c))
            .collect();
        let matched: BTreeSet<_> = named
            .iter()
            .filter(|c| matches(c))
            .map(|c| super::acmg::words(&c.name))
            .filter(|name| !name.is_empty())
            .collect();
        let mismatch = !named.is_empty() && !named.iter().any(|c| matches(c));
        Self { matched, mismatch }
    }

    fn shares_name(&self, other: &Self) -> bool {
        !self.matched.is_disjoint(&other.matched)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rule {
    Single,
    Recessive,
    Hemizygous,
    SpecificHomozygous,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Genotype {
    Reference,
    Unknown,
    Het,
    Hom,
}

impl Genotype {
    pub(super) fn word(self) -> &'static str {
        match self {
            Self::Reference | Self::Unknown => "unknown",
            Self::Het => "het",
            Self::Hom => "hom",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Witness {
    Hom(String),
    Trans([String; 2]),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Decision {
    Unphased,
    Unclear,
    Definitive(Witness),
}

impl Decision {
    pub(super) fn message(&self) -> &'static str {
        match self {
            Self::Unphased => UNPHASED,
            Self::Unclear => UNCLEAR,
            Self::Definitive(_) => TWO,
        }
    }

    pub(super) fn record(&self, fields: &mut IndexMap<String, Value>) {
        let (kind, keys) = match self {
            Self::Unphased => ("unphased", &[][..]),
            Self::Unclear => ("unclear", &[][..]),
            Self::Definitive(Witness::Hom(key)) => ("hom", std::slice::from_ref(key)),
            Self::Definitive(Witness::Trans(keys)) => ("trans", keys.as_slice()),
        };
        fields.insert("interpretation".into(), Value::Str(self.message().into()));
        fields.insert(
            "clinical_assessment".into(),
            obj([
                ("version", Value::Int(VERSION)),
                ("outcome", Value::Str(kind.into())),
                (
                    "witness",
                    Value::Array(keys.iter().cloned().map(Value::Str).collect()),
                ),
            ]),
        );
    }
}

pub(super) struct Assessment {
    pub rows: Vec<Row>,
}

pub(super) struct Row {
    pub genotype: Genotype,
    pub decision: Option<Decision>,
    pub report: bool,
    evidence_notes: Vec<String>,
}

impl Row {
    pub(super) fn record(&self, fields: &mut IndexMap<String, Value>) {
        if let Some(decision) = &self.decision {
            decision.record(fields);
        }
        if !self.evidence_notes.is_empty() {
            fields.insert(
                "evidence_notes".into(),
                Value::Array(
                    self.evidence_notes
                        .iter()
                        .cloned()
                        .map(Value::Str)
                        .collect(),
                ),
            );
        }
    }
}

#[derive(Clone)]
pub(super) enum Scope {
    All,
    X,
    Phase,
    Region(String, i128, i128),
}

impl Scope {
    fn includes(&self, key: &VKey, trans: bool) -> bool {
        match self {
            Self::All => true,
            Self::X => key.0 == "X",
            Self::Phase => trans,
            Self::Region(contig, start, stop) => {
                chrom(contig) == key.0 && *start <= end(key) && key.1 <= *stop
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Evidence {
    tracked: bool,
    gaps: Vec<(Scope, String)>,
}

impl Evidence {
    pub(super) fn gap(&mut self, scope: Scope, source: &str, file: &str, reason: &str) {
        self.gaps
            .push((scope, format!("{source} ({file}): {reason}")));
    }

    /// All row decoding in a file-backed proof source reports through this
    /// reader. Consumers can select validated records after decoding them.
    pub(super) fn read_rows<T>(
        &mut self,
        scope: Scope,
        source: &str,
        file: &str,
        read: impl FnOnce(&mut super::text::EvidenceRows) -> T,
    ) -> T {
        let mut rows = super::text::EvidenceRows::default();
        let result = read(&mut rows);
        if let Some(reason) = rows.diagnostic() {
            self.gap(scope, source, file, &format!("{reason}. {UNCLEAR}"));
        }
        result
    }

    pub(super) fn read_file<T>(
        &mut self,
        scope: Scope,
        source: &str,
        file: &str,
        read: impl FnOnce(&mut super::text::EvidenceRows) -> Result<T, String>,
    ) -> Option<T> {
        match self.read_rows(scope.clone(), source, file, read) {
            Ok(value) => Some(value),
            Err(reason) => {
                self.gap(scope, source, file, &reason);
                None
            }
        }
    }

    fn complete(&self, key: &VKey, trans: bool) -> bool {
        self.tracked
            && !self
                .gaps
                .iter()
                .any(|(scope, _)| scope.includes(key, trans))
    }

    fn notes(&self, key: &VKey, trans: bool) -> Vec<String> {
        let notes: BTreeSet<_> = self
            .gaps
            .iter()
            .filter(|(scope, _)| scope.includes(key, trans))
            .map(|(_, note)| note.as_str())
            .collect();
        notes.into_iter().map(str::to_owned).collect()
    }
}

/// All production inputs that can restrict proof. Programmatic callers of
/// the collectors supply their complete normalized call set directly.
#[derive(Default)]
pub(super) struct Context {
    pub copies: (Option<f64>, Option<f64>),
    par_x: Option<Vec<(i128, i128)>>,
    pub source: SourceSites,
    phase: Vec<ReadPair>,
    pub evidence: Evidence,
    pub extra: Vec<Deletion>,
}

#[derive(Default)]
pub(super) enum SourceSites {
    #[default]
    Supplied,
    Unknown,
    Verified(BTreeMap<VKey, u8>),
}

struct ReadPair {
    gene: String,
    a: VKey,
    b: VKey,
    link: PhaseLink,
}

enum PhaseLink {
    Cis,
    Trans,
    Conflicting,
    Uninformative,
}

impl Context {
    pub(super) fn production(assets: &str) -> Self {
        let mut ctx = Self {
            source: SourceSites::Unknown,
            evidence: Evidence {
                tracked: true,
                ..Evidence::default()
            },
            ..Self::default()
        };
        ctx.par_x = ctx.evidence.read_file(
            Scope::X,
            "Pseudoautosomal regions",
            "par_grch38.bed",
            |rows| read_par_x(assets, rows),
        );
        ctx
    }

    pub(super) fn load_sites(
        &mut self,
        path: &str,
        sample: &str,
        hits: &[Vec<String>],
        file: &str,
    ) -> Result<(), String> {
        let verified =
            self.evidence
                .read_rows(Scope::All, "Normalized sample sites", file, |rows| {
                    verified_sites(path, sample, hits, rows)
                })?;
        self.source = SourceSites::Verified(verified);
        Ok(())
    }

    pub(super) fn load_phase(
        &mut self,
        path: &str,
        sample: &str,
        file: &str,
    ) -> Result<(), String> {
        let columns = super::text::columns(path).map_err(|e| e.text())?;
        if !PHASE_COLUMNS
            .iter()
            .all(|name| columns.iter().any(|column| column == name))
        {
            return Err("read-backed phase columns are missing".into());
        }
        self.phase = self
            .evidence
            .read_file(
                Scope::Phase,
                "OwnGenome read-backed phase",
                file,
                |checked| {
                    checked.table(path, &PHASE_COLUMNS, |row| {
                        read_pair(&row, sample).map_err(Into::into)
                    })
                },
            )
            .unwrap_or_default();
        Ok(())
    }
}

fn read_pair(row: &pycompat::csv::DictRow, sample: &str) -> Result<ReadPair, &'static str> {
    let get = |key| {
        super::text::cell(row, key)
            .filter(|s| !s.is_empty())
            .ok_or("missing phase field")
    };
    if get("PGP_READ_PHASE_V1")? != sample {
        return Err("phase row does not belong to this sample");
    }
    let contig = chrom(get("CHROM")?);
    let allele = |p, r, a| -> Result<VKey, &'static str> {
        let pos = get(p)?.parse().map_err(|_| "invalid phase position")?;
        if pos <= 0 || contig.is_empty() {
            return Err("invalid phase position");
        }
        Ok((contig.into(), pos, get(r)?.into(), get(a)?.into()))
    };
    let count = |k| {
        get(k)?
            .parse::<u64>()
            .map_err(|_| "invalid phase read count")
    };
    let (cis, trans) = (count("CIS_READS")?, count("TRANS_READS")?);
    cis.checked_add(trans).ok_or("phase read counts overflow")?;
    let (verdict, _) = og_bam::comphet::verdict(cis, trans);
    if get("PHASE")? != verdict {
        return Err("phase verdict disagrees with its read counts");
    }
    let link = match verdict {
        "cis" => PhaseLink::Cis,
        "trans" => PhaseLink::Trans,
        _ if cis > 0 && trans > 0 => PhaseLink::Conflicting,
        _ => PhaseLink::Uninformative,
    };
    let a = allele("POS_1", "REF_1", "ALT_1")?;
    let b = allele("POS_2", "REF_2", "ALT_2")?;
    if a == b {
        return Err("a phase row links an allele to itself");
    }
    Ok(ReadPair {
        gene: get("GENE")?.into(),
        a,
        b,
        link,
    })
}

/// Step 06's indexed, normalized sample VCF still holds the ALT alleles
/// that ClinVar filtered out. Query each candidate position exactly once.
fn verified_sites(
    path: &str,
    sample: &str,
    hits: &[Vec<String>],
    rows: &mut super::text::EvidenceRows,
) -> Result<BTreeMap<VKey, u8>, String> {
    let mut header = og_io::Lines::new(
        og_io::open(path).map_err(|e| e.to_string())?,
        og_io::Utf8::Replace,
    );
    let mut line = String::new();
    let mut selected = false;
    while header.read_line(&mut line).map_err(|e| e.to_string())? {
        if let Some(names) = line.trim_end().strip_prefix("#CHROM\t") {
            selected = names.split('\t').skip(8).eq([sample]);
            break;
        }
        if !line.starts_with('#') {
            break;
        }
    }
    if !selected {
        return Err("normalized VCF does not hold the exact sample".into());
    }
    let mut index =
        og_io::tabix::Reader::with_index(path, format!("{path}.tbi")).map_err(|e| e.to_string())?;
    let sites: BTreeSet<_> = hits
        .iter()
        .filter_map(|r| Some((r.first()?.as_str(), r.get(1)?.parse::<u64>().ok()?)))
        .collect();
    let mut verified = BTreeMap::new();
    for (contig, pos) in sites.into_iter().filter(|(_, pos)| *pos > 0) {
        let mut alternate = BTreeSet::new();
        let mut complete = BTreeMap::<VKey, BTreeSet<u8>>::new();
        for raw in index.query(contig, pos - 1, pos) {
            rows.row((|| -> Result<(), String> {
                let raw = raw.map_err(|e| e.to_string())?;
                let line = std::str::from_utf8(&raw).map_err(|e| e.to_string())?;
                let fields = super::text::vcf_fields(line.trim_end_matches(['\r', '\n']))?;
                let [ch, at, _, r, alts, _, _, _, fmt, sample] = fields.as_slice() else {
                    return Err("an indexed sample record lacks genotype fields".into());
                };
                if at
                    .parse::<u64>()
                    .map_err(|_| "invalid indexed sample position")?
                    != pos
                {
                    // Tabix can also return a record starting outside the queried site.
                    return Ok(());
                }
                let fmt = super::text::format_map(fmt, sample);
                let gt = fmt.get("GT").ok_or("an indexed sample record has no GT")?;
                let alleles: Vec<_> = alts.split(',').collect();
                let called = gt
                    .split(['|', '/'])
                    .filter(|a| *a != ".")
                    .map(|a| a.parse::<usize>().map_err(|_| "invalid GT allele index"))
                    .collect::<Result<Vec<_>, _>>()?;
                if called.iter().any(|&i| i > alleles.len()) {
                    return Err("a GT allele index exceeds the ALT list".into());
                }
                let allele_key =
                    |alt: &str| (chrom(ch).into(), i128::from(pos), (*r).into(), alt.into());
                if alleles.len() == 1
                    && let Some(n) = dosage(gt)
                {
                    complete
                        .entry(allele_key(alleles[0]))
                        .or_default()
                        .insert(n);
                }
                for a in called.into_iter().filter(|&a| a > 0) {
                    alternate.insert(allele_key(alleles[a - 1]));
                }
                Ok(())
            })());
        }
        if alternate.len() == 1
            && let Some(allele) = alternate.pop_first()
            && let Some(ns) = complete.get(&allele)
            && ns.len() == 1
            && let Some(&n) = ns.first().filter(|&&n| n > 0)
        {
            verified.insert(allele, n);
        }
    }
    Ok(verified)
}

fn chrom(s: &str) -> &str {
    s.strip_prefix("chr").unwrap_or(s)
}

fn key(k: &VKey) -> VKey {
    (chrom(&k.0).into(), k.1, k.2.clone(), k.3.clone())
}

fn end(k: &VKey) -> i128 {
    k.1.saturating_add(k.2.len().saturating_sub(1) as i128)
}

fn read_par_x(
    assets: &str,
    rows: &mut super::text::EvidenceRows,
) -> Result<Vec<(i128, i128)>, String> {
    let path = crate::join(assets, "par_grch38.bed");
    let mut regions = Vec::new();
    rows.lines(&path, |line| {
        if line.is_empty() || line.starts_with('#') {
            return Ok(());
        }
        let mut fields = line.split('\t');
        let (Some(contig), Some(start), Some(end)) = (fields.next(), fields.next(), fields.next())
        else {
            return Err("a BED row lacks interval fields".into());
        };
        let start = start.parse().map_err(|_| "invalid BED start")?;
        let end = end.parse().map_err(|_| "invalid BED end")?;
        if matches!(contig, "" | ".") || start < 0 || start >= end {
            return Err("invalid reference BED interval".into());
        }
        if chrom(contig) == "X" {
            regions.push((start, end));
        }
        Ok(())
    })?;
    regions.sort_unstable();
    if let [(_, first_end), (second_start, _)] = regions.as_slice()
        && first_end < second_start
    {
        return Ok(regions);
    }
    Err("the reference BED needs two separate X intervals".into())
}

fn diploid_locus(k: &VKey, ctx: &Context) -> bool {
    let c = chrom(&k.0);
    if c.parse::<u8>()
        .is_ok_and(|n| (1..=22).contains(&n) && n.to_string() == c)
    {
        return true;
    }
    c == "X"
        && ctx
            .copies
            .0
            .is_some_and(|x| (x - 2.0).abs() <= super::sections::KARYOTYPE_TOL)
        && ctx
            .par_x
            .as_ref()
            .is_some_and(|regions| !regions.iter().any(|&(a, b)| a < end(k) && k.1 <= b))
}

fn small(k: &VKey) -> bool {
    let dna = |a: &str| !a.is_empty() && a.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'));
    dna(&k.2)
        && dna(&k.3)
        && k.2 != k.3
        && ((k.2.len() == 1 && k.3.len() == 1)
            || (k.2.len().abs_diff(k.3.len()) < 50 && k.2.len() != k.3.len()))
}

fn dosage(gt: &str) -> Option<u8> {
    match gt {
        "0/0" | "0|0" => Some(0),
        "0/1" | "1/0" | "0|1" | "1|0" => Some(1),
        "1/1" | "1|1" => Some(2),
        _ => None,
    }
}

fn has_alt(gt: &str) -> bool {
    gt.split(['/', '|'])
        .any(|a| a.parse::<u32>().is_ok_and(|n| n > 0))
}

fn supported(q: Quality<'_>, copies: u8) -> bool {
    if q.flagged || q.gq.is_none_or(|g| g < q.floor.gq) || q.dp.is_none_or(|d| d < q.floor.dp) {
        return false;
    }
    let Some((r, a)) = q.ad.and_then(|ad| ad.split_once(',')) else {
        return false;
    };
    let (Ok(r), Ok(a)) = (r.parse::<u64>(), a.parse::<u64>()) else {
        return false;
    };
    let Some(total) = r
        .checked_add(a)
        .filter(|&n| n > 0 && i128::from(n) >= q.floor.dp)
    else {
        return false;
    };
    let fraction = a as f64 / total as f64;
    match copies {
        0 => fraction <= 0.2,
        1 => (0.2..=0.8).contains(&fraction),
        _ => fraction >= 0.8,
    }
}

fn overlaps(k: &VKey, d: &Deletion) -> bool {
    chrom(&k.0) == chrom(&d.chrom) && d.start <= end(k) && k.1 <= d.end
}

fn label(k: &VKey) -> String {
    format!("{}:{} {}>{}", k.0, k.1, k.2, k.3)
}

/// The sole inference rule. Copy-number and structural records only veto
/// a witness. Imported GT separators and PS tags are never phase evidence.
pub(super) fn evaluate(
    gene: &str,
    calls: &[Call<'_>],
    records: &[Deletion],
    ctx: &Context,
    rule: Rule,
) -> Assessment {
    let keys: Vec<_> = calls.iter().map(|c| key(c.key)).collect();
    let known: Vec<_> = calls
        .iter()
        .map(|c| dosage(c.gt).filter(|&n| supported(c.quality, n)))
        .collect();
    let mut observed = BTreeMap::<&VKey, BTreeSet<u8>>::new();
    let mut alts = BTreeMap::<(&str, i128), BTreeSet<&VKey>>::new();
    for (i, k) in keys.iter().enumerate() {
        if let Some(n) = known[i] {
            observed.entry(k).or_default().insert(n);
        }
        if has_alt(calls[i].gt) {
            alts.entry((&k.0, k.1)).or_default().insert(k);
        }
    }
    let local: Vec<_> = keys
        .iter()
        .map(|k| {
            records
                .iter()
                .chain(&ctx.extra)
                .filter(|d| overlaps(k, d))
                .collect::<Vec<_>>()
        })
        .collect();
    let conflicts: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let dosages = alts
                .get(&(k.0.as_str(), k.1))
                .into_iter()
                .flatten()
                .filter_map(|k| observed.get(k).and_then(|n| n.last().copied()));
            let counts: BTreeSet<_> = local[i]
                .iter()
                .filter_map(|r| {
                    r.remaining.or_else(|| {
                        r.loss
                            .then_some(r.gt.as_deref())
                            .flatten()
                            .and_then(dosage)
                            .filter(|&n| n > 0)
                            .map(|n| 2 - usize::from(n))
                    })
                })
                .collect();
            observed.get(k).is_some_and(|n| n.len() > 1)
                || dosages.map(u32::from).sum::<u32>() > 2
                || counts.len() > 1
                || counts.contains(&0)
                || (known[i].is_some_and(|n| n > 0) && counts.iter().any(|&n| n != 2))
                || (k.0 == "X"
                    && ctx
                        .copies
                        .0
                        .is_some_and(|x| (0.0..super::sections::KARYOTYPE_TOL).contains(&x)))
        })
        .collect();
    let verified: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            alts.get(&(k.0.as_str(), k.1))
                .is_some_and(|site| site.len() == 1)
                && match &ctx.source {
                    SourceSites::Supplied => true,
                    SourceSites::Unknown => false,
                    SourceSites::Verified(v) => known[i].is_some_and(|n| v.get(k) == Some(&n)),
                }
        })
        .collect();
    let eligible: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let c = &calls[i];
            !conflicts[i]
                && local[i].is_empty()
                && verified[i]
                && small(k)
                && diploid_locus(k, ctx)
                && !c.excluded
                && !c.predicted
                && !c.disease.mismatch
        })
        .collect();

    let mut decisions = vec![None; calls.len()];
    for (i, call) in calls.iter().enumerate() {
        if eligible[i]
            && ctx.evidence.complete(&keys[i], false)
            && known[i] == Some(2)
            && call.gt == "1/1"
            && (rule != Rule::SpecificHomozygous || call.specific)
        {
            // Row A. The witness names exactly this raw small allele.
            decisions[i] = Some(Decision::Definitive(Witness::Hom(label(call.key))));
        }
    }

    let mut annotations = BTreeMap::<&VKey, Vec<usize>>::new();
    for (i, key) in keys.iter().enumerate() {
        // An allele can supply phase evidence even when it cannot witness a
        // two-allele finding. Require genotype support and a verified allele.
        if known[i] == Some(1) && verified[i] && small(key) {
            annotations.entry(key).or_default().push(i);
        }
    }
    let mut graph = vec![Vec::new(); calls.len()];
    let mut disputed = vec![false; calls.len()];
    let mut direct = BTreeSet::new();
    for pair in ctx.phase.iter().filter(|p| p.gene == gene) {
        let (Some(a_rows), Some(b_rows)) = (annotations.get(&pair.a), annotations.get(&pair.b))
        else {
            continue;
        };
        // The graph describes physical alleles, independent of their annotations.
        let (a, b) = (a_rows[0], b_rows[0]);
        match pair.link {
            PhaseLink::Cis | PhaseLink::Trans => {
                let trans = matches!(pair.link, PhaseLink::Trans);
                graph[a].push((b, trans));
                graph[b].push((a, trans));
                if trans {
                    direct.insert((
                        std::cmp::min(&keys[a], &keys[b]),
                        std::cmp::max(&keys[a], &keys[b]),
                        a,
                        b,
                    ));
                }
            }
            PhaseLink::Conflicting => {
                graph[a].push((b, false));
                graph[b].push((a, false));
                disputed[a] = true;
                disputed[b] = true;
            }
            PhaseLink::Uninformative => (),
        }
    }
    let mut orientation = vec![None; calls.len()];
    for root in 0..calls.len() {
        if orientation[root].is_some() {
            continue;
        }
        orientation[root] = Some(false);
        let mut queue = VecDeque::from([root]);
        let mut block = Vec::new();
        let mut conflicting = false;
        while let Some(a) = queue.pop_front() {
            block.push(a);
            conflicting |= disputed[a];
            for &(b, trans) in &graph[a] {
                let placed = orientation[a].unwrap_or_default() ^ trans;
                if let Some(previous) = orientation[b] {
                    conflicting |= placed != previous;
                } else {
                    orientation[b] = Some(placed);
                    queue.push_back(b);
                }
            }
        }
        if conflicting {
            for i in block {
                disputed[i] = true;
            }
        }
    }
    for rows in annotations.values() {
        if disputed[rows[0]] {
            for &i in rows {
                disputed[i] = true;
            }
        }
    }
    for (_, _, a, b) in direct {
        if rule == Rule::SpecificHomozygous
            || disputed[a]
            || disputed[b]
            || keys[a].1 == keys[b].1
            || !ctx.evidence.complete(&keys[a], true)
            || !ctx.evidence.complete(&keys[b], true)
        {
            continue;
        }
        let a_rows = &annotations[&keys[a]];
        let b_rows = &annotations[&keys[b]];
        for &i in a_rows.iter().filter(|&&i| eligible[i]) {
            for &j in b_rows.iter().filter(|&&j| eligible[j]) {
                if calls[i].disease.shares_name(calls[j].disease) {
                    // Row B. Select a matching pair after checking every annotation.
                    let mut witness = [label(calls[i].key), label(calls[j].key)];
                    witness.sort();
                    let decision = Decision::Definitive(Witness::Trans(witness));
                    decisions[i].get_or_insert_with(|| decision.clone());
                    decisions[j].get_or_insert(decision);
                }
            }
        }
    }
    let distinct = keys
        .iter()
        .enumerate()
        .filter(|(i, _)| !calls[*i].excluded && has_alt(calls[*i].gt))
        .map(|(_, k)| k)
        .collect::<BTreeSet<_>>()
        .len();
    let rows = calls
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let reference = !has_alt(c.gt) && !conflicts[i];
            let decision = if reference {
                None
            } else if conflicts[i] || disputed[i] {
                Some(Decision::Unclear)
            } else {
                decisions[i].take().or_else(|| {
                    (distinct >= 2
                        || known[i] != Some(1)
                        || !local[i].is_empty()
                        || !diploid_locus(c.key, ctx)
                        || c.disease.mismatch
                        || c.excluded)
                        .then_some(Decision::Unphased)
                })
            };
            let genotype = if reference {
                Genotype::Reference
            } else if conflicts[i] || disputed[i] {
                Genotype::Unknown
            } else if known[i] == Some(1) {
                Genotype::Het
            } else if matches!(decision, Some(Decision::Definitive(Witness::Hom(_)))) {
                Genotype::Hom
            } else {
                Genotype::Unknown
            };
            let report = !reference
                && !c.excluded
                && (rule == Rule::Single
                    || matches!(decision, Some(Decision::Definitive(_)))
                    || (rule != Rule::SpecificHomozygous
                        && distinct >= 2
                        && genotype == Genotype::Het));
            let evidence_notes = if matches!(decision, Some(Decision::Unphased | Decision::Unclear))
                && known[i].is_some_and(|copies| copies > 0)
                && !c.predicted
                && !c.excluded
            {
                ctx.evidence
                    .notes(&keys[i], known[i] == Some(1) && distinct > 1)
            } else {
                Vec::new()
            };
            Row {
                genotype,
                decision,
                report,
                evidence_notes,
            }
        })
        .collect();
    Assessment { rows }
}

/// All presentations decode the same versioned witness. Older summary
/// labels are evidence that a case needs review, never proof.
pub fn interpretation(value: &Value) -> Option<(&'static str, Vec<&str>)> {
    fn field<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
        if let Value::Object(m) = v {
            m.get(k)
        } else {
            None
        }
    }
    fn string(v: &Value) -> Option<&str> {
        if let Value::Str(s) = v { Some(s) } else { None }
    }
    let get = |k| field(value, k).and_then(string);
    if let Some(saved) = field(value, "clinical_assessment")
        && field(saved, "version") == Some(&Value::Int(VERSION))
        && let Some(outcome) = field(saved, "outcome").and_then(string)
        && let Some(Value::Array(keys)) = field(saved, "witness")
        && let Some(witness) = keys.iter().map(string).collect::<Option<Vec<_>>>()
    {
        match outcome {
            "hom"
                if witness.len() == 1
                    && get("variant") == Some(witness[0])
                    && get("genotype") == Some("hom") =>
            {
                return Some((TWO, witness));
            }
            "trans"
                if witness.len() == 2
                    && witness[0] != witness[1]
                    && get("variant").is_some_and(|k| witness.contains(&k))
                    && get("genotype") == Some("het") =>
            {
                return Some((TWO, witness));
            }
            "unclear" if witness.is_empty() => return Some((UNCLEAR, witness)),
            "unphased" if witness.is_empty() => return Some((UNPHASED, witness)),
            _ => {}
        }
    }
    if get("interpretation") == Some(UNCLEAR) {
        return Some((UNCLEAR, Vec::new()));
    }
    ([
        "interpretation",
        "clinical_assessment",
        "pair",
        "two_hit",
        "verdict",
        "hemizygous",
    ]
    .iter()
    .any(|k| field(value, k).is_some_and(|v| *v != Value::Null))
        || matches!(get("genotype"), Some("hom" | "hemizygous"))
        || get("reason").is_some_and(|why| {
            [
                "biallelic",
                TWO,
                "both copies are hit",
                "two changed copies",
            ]
            .iter()
            .any(|phrase| why.to_ascii_lowercase().contains(phrase))
        }))
    .then_some((UNPHASED, Vec::new()))
}
