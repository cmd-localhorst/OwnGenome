//! The 1.0 allowlist for definitive two-allele wording, and its saved witness.

use super::clinvar::{Condition, Floor, obj};
use super::two_hits::{Deletion, VKey};
use indexmap::IndexMap;
use og_bam::comphet::PROVENANCE_COLUMN;
use og_clinvar::biallelic_diploid_alt_copies;
use og_vcf::Gt;
use pycompat::json::Value;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub const TWO: &str = "two pathogenic alleles";
pub const HEMI: &str = "one changed copy on the only X chromosome";
pub const UNPHASED: &str =
    "two variants found, phase not determined; confirm with clinical testing";
pub const UNCLEAR: &str = "result unclear; confirm with clinical testing";
const VERSION: i128 = 4;
const INDEPENDENT_PAIR_VERSION: i128 = 6;
const READ_BACKED_INDEPENDENT_PAIR_VERSION: i128 = 7;

fn pair_outcome(outcome: &str) -> bool {
    matches!(outcome, "trans" | "unphased")
}

fn assessment_version(outcome: &str) -> i128 {
    match outcome {
        "trans" => READ_BACKED_INDEPENDENT_PAIR_VERSION,
        "unphased" => INDEPENDENT_PAIR_VERSION,
        _ => VERSION,
    }
}
// Indexed evidence distinguishes a haploid ALT from a diploid heterozygote.
const HAPLOID_ALT: u8 = 3;
const PHASE_COLUMNS: [&str; 12] = [
    PROVENANCE_COLUMN,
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
    pub(super) mismatch: bool,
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
            .map(|c| super::carrier::condition_key(gene, &c.name))
            .filter(|name| !name.is_empty())
            .collect();
        let mismatch = !named.is_empty() && !conditions.iter().any(matches);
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
    Hemi,
}

impl Genotype {
    pub(super) fn word(self) -> &'static str {
        match self {
            Self::Reference | Self::Unknown => "unknown",
            Self::Het => "het",
            Self::Hom => "hom",
            Self::Hemi => "hemi",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Witness {
    Hom(String),
    Hemi(String),
    Trans([String; 2]),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Decision {
    Unphased([String; 2]),
    Unclear,
    Definitive(Witness),
}

impl Decision {
    pub(super) fn message(&self) -> &'static str {
        match self {
            Self::Unphased(_) => UNPHASED,
            Self::Unclear => UNCLEAR,
            Self::Definitive(Witness::Hemi(_)) => HEMI,
            Self::Definitive(_) => TWO,
        }
    }

    pub(super) fn record(&self, fields: &mut IndexMap<String, Value>) {
        let (kind, keys) = match self {
            Self::Unphased(keys) => ("unphased", keys.as_slice()),
            Self::Unclear => ("unclear", &[][..]),
            Self::Definitive(Witness::Hom(key)) => ("hom", std::slice::from_ref(key)),
            Self::Definitive(Witness::Hemi(key)) => ("hemi", std::slice::from_ref(key)),
            Self::Definitive(Witness::Trans(keys)) => ("trans", keys.as_slice()),
        };
        fields.insert("interpretation".into(), Value::Str(self.message().into()));
        fields.insert(
            "clinical_assessment".into(),
            obj([
                ("version", Value::Int(assessment_version(kind))),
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

    /// A diploid heterozygote in the exact sample callset conflicts with
    /// one measured X copy outside the pseudoautosomal regions.
    pub(super) fn verified_one_copy_x_het(&self, allele: &VKey) -> bool {
        chrom(&allele.0) == "X"
            && self
                .copies
                .0
                .is_some_and(|x| (x - 1.0).abs() <= super::sections::KARYOTYPE_TOL)
            && self.par_x.as_ref().is_some_and(|regions| {
                !regions
                    .iter()
                    .any(|&(start, stop)| start < end(allele) && allele.1 <= stop)
            })
            && matches!(&self.source, SourceSites::Verified(sites) if sites.get(&key(allele)) == Some(&1))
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
        if !columns.iter().any(|column| column == PROVENANCE_COLUMN) {
            return Err(
                "phase output predates the current read quality checks; rerun step 31".into(),
            );
        }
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
    if get(PROVENANCE_COLUMN)? != sample {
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
/// that ClinVar filtered out and complete reference calls for named alleles.
/// Query each candidate position exactly once.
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
                let gt = Gt::parse(gt.as_bytes()).ok_or("invalid GT allele index")?;
                let called = gt.alleles.iter().flatten().map(|&a| a as usize);
                if called.clone().any(|i| i > alleles.len()) {
                    return Err("a GT allele index exceeds the ALT list".into());
                }
                let allele_key =
                    |alt: &str| (chrom(ch).into(), i128::from(pos), (*r).into(), alt.into());
                if alleles.len() == 1
                    && let Some(n) = indexed_dosage(&gt)
                {
                    complete
                        .entry(allele_key(alleles[0]))
                        .or_default()
                        .insert(n);
                }
                for a in called.filter(|&a| a > 0) {
                    alternate.insert(allele_key(alleles[a - 1]));
                }
                Ok(())
            })());
        }
        // An explicit reference call for this exact allele can contradict a
        // cached hit. A different ALT alone cannot establish its dosage.
        for (allele, ns) in &complete {
            if ns.len() == 1 && ns.contains(&0) && !alternate.contains(allele) {
                verified.insert(allele.clone(), 0);
            }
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
    non_par_x_with_copies(k, ctx, 2.0)
}

fn non_par_x_with_copies(k: &VKey, ctx: &Context, copies: f64) -> bool {
    chrom(&k.0) == "X"
        && ctx
            .copies
            .0
            .is_some_and(|x| (x - copies).abs() <= super::sections::KARYOTYPE_TOL)
        && ctx
            .par_x
            .as_ref()
            .is_some_and(|regions| !regions.iter().any(|&(a, b)| a < end(k) && k.1 <= b))
}

fn dna(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn small(k: &VKey) -> bool {
    dna(&k.2)
        && dna(&k.3)
        && k.2 != k.3
        && ((k.2.len() == 1 && k.3.len() == 1)
            || (k.2.len().abs_diff(k.3.len()) < 50 && k.2.len() != k.3.len()))
}

fn indexed_dosage(gt: &Gt) -> Option<u8> {
    match gt.alleles.as_slice() {
        [Some(0)] => Some(0),
        [Some(1)] => Some(HAPLOID_ALT),
        _ => gt.biallelic_diploid_alt_copies(),
    }
}

pub(super) fn has_alt(gt: &str) -> bool {
    Gt::parse(gt.as_bytes()).is_some_and(|g| g.alleles.iter().flatten().any(|&a| a > 0))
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

/// The original allele keys of step 06's synthesized combined records.
/// Individually called components can remain distinct observations. Imported
/// phase does not determine which copies carry them.
/// Each combined record, however, reuses the sequence of its named parts.
#[derive(Default)]
pub(super) struct CombinedAlleles {
    parts: BTreeMap<VKey, BTreeSet<VKey>>,
}

impl CombinedAlleles {
    pub(super) fn from_hits(hits: &[Vec<String>]) -> Self {
        let mut combined = Self::default();
        for r in hits {
            let [contig, pos, _, reference, alternate, _, _, info, ..] = r.as_slice() else {
                continue;
            };
            let Ok(pos) = pos.parse() else { continue };
            let allele = (
                chrom(contig).into(),
                pos,
                reference.clone(),
                alternate.clone(),
            );
            let info = super::text::info_map(info);
            if let Some(from) = info.get("PGP_JOINED_FROM") {
                let parts = combined.parts.entry(allele.clone()).or_default();
                parts.extend(
                    from.split('|')
                        .filter_map(Self::decode)
                        .filter(|part| *part != allele),
                );
            }
            if let Some(of) = info.get("PGP_PART_OF") {
                for whole in of
                    .split('|')
                    .filter_map(Self::decode)
                    .filter(|whole| *whole != allele)
                {
                    combined
                        .parts
                        .entry(whole)
                        .or_default()
                        .insert(allele.clone());
                }
            }
        }
        combined
    }

    fn decode(value: &str) -> Option<VKey> {
        let mut fields = value.split(':');
        let (contig, pos, reference, alternate) = (
            chrom(fields.next()?),
            fields.next()?.parse().ok()?,
            fields.next()?,
            fields.next()?,
        );
        if contig.is_empty()
            || pos <= 0
            || reference.is_empty()
            || alternate.is_empty()
            || fields.next().is_some()
        {
            return None;
        }
        Some((contig.into(), pos, reference.into(), alternate.into()))
    }

    /// Compare raw VCF call keys using the same normalization as phase assessment.
    pub(super) fn shares_call_sequence(&self, a: &VKey, b: &VKey) -> bool {
        self.shares_sequence(&key(a), &key(b))
    }

    fn shares_sequence(&self, a: &VKey, b: &VKey) -> bool {
        let (parts_a, parts_b) = (self.parts.get(a), self.parts.get(b));
        parts_a.is_some_and(|parts| parts.contains(b))
            || parts_b.is_some_and(|parts| parts.contains(a))
            || parts_a.zip(parts_b).is_some_and(|(a, b)| !a.is_disjoint(b))
    }
}

/// The sole inference rule. Copy-number and structural records only veto
/// a witness. Only read-backed links establish phase between calls.
pub(super) fn evaluate(
    gene: &str,
    calls: &[Call<'_>],
    records: &[Deletion],
    ctx: &Context,
    rule: Rule,
    combined: &CombinedAlleles,
) -> Assessment {
    let keys: Vec<_> = calls.iter().map(|c| key(c.key)).collect();
    let known: Vec<_> = calls
        .iter()
        .map(|c| biallelic_diploid_alt_copies(c.gt.as_bytes()).filter(|&n| supported(c.quality, n)))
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
                            .and_then(|gt| biallelic_diploid_alt_copies(gt.as_bytes()))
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
    // A component may start at the same position as its composite.
    // Keep the separate-ALT guard for records without shared provenance.
    let only_alternate = |k: &VKey| {
        alts.get(&(k.0.as_str(), k.1)).is_some_and(|site| {
            site.iter()
                .all(|&other| other == k || combined.shares_sequence(k, other))
        })
    };
    let verified: Vec<_> = keys
        .iter()
        .enumerate()
        .map(|(i, k)| {
            only_alternate(k)
                && match &ctx.source {
                    SourceSites::Supplied => true,
                    SourceSites::Unknown => false,
                    SourceSites::Verified(v) => Gt::parse(calls[i].gt.as_bytes())
                        .as_ref()
                        .and_then(indexed_dosage)
                        .is_some_and(|n| n > 0 && v.get(k) == Some(&n)),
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
        if combined.shares_sequence(&pair.a, &pair.b) {
            continue;
        }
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
    // The root identifies the phase block. Its copy orientation is only
    // comparable with another call in the same block.
    let mut orientation = vec![None; calls.len()];
    for root in 0..calls.len() {
        if orientation[root].is_some() {
            continue;
        }
        orientation[root] = Some((root, false));
        let mut queue = VecDeque::from([root]);
        let mut block = Vec::new();
        let mut conflicting = false;
        while let Some(a) = queue.pop_front() {
            block.push(a);
            conflicting |= disputed[a];
            for &(b, trans) in &graph[a] {
                let (_, copy) = orientation[a].expect("queued allele has a phase block");
                let placed = (root, copy ^ trans);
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
    let alternate_candidates: Vec<_> = calls
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.excluded && !c.predicted && !c.disease.mismatch && has_alt(c.gt))
        .map(|(i, _)| i)
        .collect();
    let independent =
        |i: usize, j: usize| keys[i] != keys[j] && !combined.shares_sequence(&keys[i], &keys[j]);
    let phase_of = |i: usize| {
        annotations
            .get(&keys[i])
            .and_then(|rows| orientation[rows[0]])
    };
    let unphased_pair = |i: usize, j: usize| {
        keys[i].0 == keys[j].0
            && keys[i].1 != keys[j].1
            && independent(i, j)
            && phase_of(i).is_none_or(|left| Some(left) != phase_of(j))
    };
    // Two-variant wording needs two supported sequence calls. An explicit
    // indexed dosage can contradict a het; a missing record, such as for a
    // synthesized combined allele, leaves the original call as supplied.
    let qualifies = |i: usize| {
        let c = &calls[i];
        let contradicted = matches!(&ctx.source, SourceSites::Verified(sites)
            if sites.get(&keys[i]).is_some_and(|&dosage| dosage != 1));
        known[i] == Some(1)
            && !contradicted
            && !conflicts[i]
            && !disputed[i]
            && !c.excluded
            && !c.predicted
            && !c.disease.mismatch
            && diploid_locus(&keys[i], ctx)
            && dna(&keys[i].2)
            && dna(&keys[i].3)
            && keys[i].2 != keys[i].3
            && only_alternate(&keys[i])
    };
    let pair_candidates: BTreeMap<_, _> = keys
        .iter()
        .enumerate()
        .filter(|(i, _)| qualifies(*i))
        .map(|(i, k)| (k, i))
        .collect();
    let rows = calls
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let reference = !has_alt(c.gt) && !conflicts[i];
            let has_independent_pair = alternate_candidates.iter().any(|&j| independent(i, j));
            let hemi = rule == Rule::Hemizygous
                && matches!(
                    Gt::parse(c.gt.as_bytes()).as_ref().and_then(indexed_dosage),
                    Some(HAPLOID_ALT | 2)
                )
                && supported(c.quality, 2)
                && non_par_x_with_copies(&keys[i], ctx, 1.0)
                && !conflicts[i]
                && !disputed[i]
                && local[i].is_empty()
                && verified[i]
                && ctx.evidence.complete(&keys[i], false)
                && small(&keys[i])
                && !c.excluded
                && !c.predicted
                && !c.disease.mismatch;
            let decision = if reference || c.disease.mismatch {
                None
            } else if hemi {
                Some(Decision::Definitive(Witness::Hemi(label(c.key))))
            } else if conflicts[i] || disputed[i] {
                Some(Decision::Unclear)
            } else {
                decisions[i].take().or_else(|| {
                    if qualifies(i)
                        && let Some(j) = pair_candidates
                            .values()
                            .copied()
                            .find(|&j| unphased_pair(i, j))
                    {
                        let mut variants = [label(c.key), label(calls[j].key)];
                        variants.sort();
                        return Some(Decision::Unphased(variants));
                    }
                    (has_independent_pair
                        || known[i] != Some(1)
                        || !local[i].is_empty()
                        || !diploid_locus(c.key, ctx)
                        || c.excluded)
                        .then_some(Decision::Unclear)
                })
            };
            let genotype = if reference {
                Genotype::Reference
            } else if conflicts[i] || disputed[i] {
                Genotype::Unknown
            } else if hemi {
                Genotype::Hemi
            } else if known[i] == Some(1) {
                Genotype::Het
            } else if matches!(decision, Some(Decision::Definitive(Witness::Hom(_)))) {
                Genotype::Hom
            } else {
                Genotype::Unknown
            };
            let report = !reference
                && !c.excluded
                && !c.disease.mismatch
                && (rule == Rule::Single
                    || hemi
                    || matches!(decision, Some(Decision::Definitive(_)))
                    || (rule != Rule::SpecificHomozygous
                        && matches!(decision, Some(Decision::Unphased(_)))));
            let evidence_notes =
                if matches!(decision, Some(Decision::Unphased(_) | Decision::Unclear))
                    && known[i].is_some_and(|copies| copies > 0)
                    && !c.predicted
                    && !c.excluded
                {
                    ctx.evidence
                        .notes(&keys[i], known[i] == Some(1) && has_independent_pair)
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

/// A saved pair that needs independent-allele evidence rechecked. Keep its
/// variants visible for review without treating the saved tier as positive.
pub fn saved_pair_needs_review(value: &Value) -> bool {
    let versioned_pair = field(value, "clinical_assessment")
        .and_then(|saved| field(saved, "outcome"))
        .and_then(string)
        .is_some_and(pair_outcome);
    let legacy_pair = ["pair", "two_hit"]
        .iter()
        .any(|k| field(value, k).is_some_and(|v| *v != Value::Null))
        || field(value, "genotype").and_then(string) == Some("het")
            && field(value, "interpretation")
                .and_then(string)
                .is_some_and(|text| matches!(text, TWO | UNPHASED));
    (versioned_pair || legacy_pair)
        && interpretation(value).is_some_and(|(meaning, _)| meaning == UNCLEAR)
}

/// A saved homozygous or hemizygous witness that the decoder rejected.
pub(super) fn saved_dosage_needs_review(value: &Value) -> bool {
    matches!(
        field(value, "clinical_assessment")
            .and_then(|saved| field(saved, "outcome"))
            .and_then(string),
        Some("hom" | "hemi")
    ) && interpretation(value).is_some_and(|(meaning, _)| meaning == UNCLEAR)
}

/// A saved variant label includes a normalized contig, a positive one-based
/// position and two sequence alleles.
fn witness_site(label: &str) -> Option<(&str, i128)> {
    let (location, alleles) = label.split_once(' ')?;
    let (contig, position) = location.rsplit_once(':')?;
    let (reference, alternate) = alleles.split_once('>')?;
    let contig = chrom(contig);
    let position = position.parse().ok()?;
    (!contig.is_empty()
        && position > 0
        && dna(reference)
        && dna(alternate)
        && reference != alternate)
        .then_some((contig, position))
}

/// All presentations decode the same versioned witness. Older summary
/// labels are evidence that a case needs review, never proof.
pub fn interpretation(value: &Value) -> Option<(&'static str, Vec<&str>)> {
    let get = |k| field(value, k).and_then(string);
    if let Some(saved) = field(value, "clinical_assessment")
        && let Some(outcome) = field(saved, "outcome").and_then(string)
        && field(saved, "version") == Some(&Value::Int(assessment_version(outcome)))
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
            "hemi"
                if witness.len() == 1
                    && get("gene") == Some("ABCD1")
                    && get("variant") == Some(witness[0])
                    && get("genotype") == Some("hemi") =>
            {
                return Some((HEMI, witness));
            }
            "trans" | "unphased"
                if witness.len() == 2
                    && witness_site(witness[0])
                        .zip(witness_site(witness[1]))
                        .is_some_and(|((a_contig, a_pos), (b_contig, b_pos))| {
                            a_contig == b_contig && a_pos != b_pos
                        })
                    && get("variant").is_some_and(|k| witness.contains(&k))
                    && get("genotype") == Some("het") =>
            {
                let meaning = if outcome == "trans" { TWO } else { UNPHASED };
                return Some((meaning, witness));
            }
            "unclear" if witness.is_empty() => return Some((UNCLEAR, witness)),
            _ => {}
        }
    }
    if get("interpretation") == Some(UNCLEAR) || get("genotype") == Some("hemi") {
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
                "two variants found",
                "both copies are hit",
                "two changed copies",
            ]
            .iter()
            .any(|phrase| why.to_ascii_lowercase().contains(phrase))
        }))
    .then_some((UNCLEAR, Vec::new()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn saved_phase_needs_two_distinct_variants_including_this_row() {
        use pycompat::json::loads;

        let saved = |version: i128, outcome: &str, keys: &str, genotype: &str| {
            loads(&format!(
                r#"{{"variant":"chr1:100 C>T","genotype":"{genotype}","clinical_assessment":{{"version":{version},"outcome":"{outcome}","witness":{keys}}}}}"#
            ))
            .unwrap()
        };
        for keys in [
            "[]",
            r#"["chr1:100 C>T"]"#,
            r#"["chr1:100 C>T", "1:100 C>T"]"#,
            r#"["chr1:100 C>T", "1:100 C>G"]"#,
            r#"["chr1:100 C>T", "chr2:200 A>G"]"#,
            r#"["chr1:100 C>T", "garbage"]"#,
            r#"["chr1:200 A>G", "chr1:300 A>G"]"#,
        ] {
            for outcome in ["unphased", "trans"] {
                assert_eq!(
                    interpretation(&saved(assessment_version(outcome), outcome, keys, "het")),
                    Some((UNCLEAR, Vec::new())),
                    "{outcome}: {keys}"
                );
            }
        }
        let keys = r#"["chr1:100 C>T", "chr1:200 A>G"]"#;
        for (outcome, meaning) in [("unphased", UNPHASED), ("trans", TWO)] {
            let pair = saved(assessment_version(outcome), outcome, keys, "het");
            assert_eq!(
                interpretation(&pair),
                Some((meaning, vec!["chr1:100 C>T", "chr1:200 A>G"]))
            );
            assert!(!saved_pair_needs_review(&pair));
            for version in 4..assessment_version(outcome) {
                let old_pair = saved(version, outcome, keys, "het");
                assert_eq!(interpretation(&old_pair), Some((UNCLEAR, Vec::new())));
                assert!(saved_pair_needs_review(&old_pair));
            }
        }
        let old_hom = saved(4, "hom", r#"["chr1:100 C>T"]"#, "hom");
        assert_eq!(interpretation(&old_hom), Some((TWO, vec!["chr1:100 C>T"])));
        assert!(!saved_pair_needs_review(&old_hom));
        let old_hemi = loads(r#"{"gene":"ABCD1","variant":"chrX:153750000 C>T","genotype":"hemi","clinical_assessment":{"version":4,"outcome":"hemi","witness":["chrX:153750000 C>T"]}}"#).unwrap();
        assert_eq!(
            interpretation(&old_hemi),
            Some((HEMI, vec!["chrX:153750000 C>T"]))
        );
        assert!(!saved_pair_needs_review(&old_hemi));
        let old = loads(r#"{"variant":"chr1:100 C>T","pair":"possible two hits"}"#).unwrap();
        assert_eq!(interpretation(&old), Some((UNCLEAR, Vec::new())));
        let old_reason = loads(
            r#"{"variant":"chr1:100 C>T","reason":"two variants found, phase not determined"}"#,
        )
        .unwrap();
        assert_eq!(interpretation(&old_reason), Some((UNCLEAR, Vec::new())));
    }

    #[test]
    fn abcd1_reports_hemizygous_alternate_calls_on_the_measured_single_x() {
        let key = ("X".to_owned(), 153_750_000, "C".to_owned(), "T".to_owned());
        let disease = Disease::default();
        let combined = CombinedAlleles::default();
        for (gt, source_dosage) in [
            ("1", HAPLOID_ALT),
            ("/1", HAPLOID_ALT),
            ("1/1", 2),
            ("1|1", 2),
            ("/1|1", 2),
        ] {
            let call = Call {
                key: &key,
                gt,
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some("0,35"),
                    ..Quality::default()
                },
                disease: &disease,
                excluded: false,
                predicted: false,
                specific: false,
            };
            let mut ctx = Context {
                source: SourceSites::Verified(BTreeMap::from([(key.clone(), source_dosage)])),
                copies: (Some(1.0), None),
                par_x: Some(vec![(10_000, 2_781_479), (155_701_382, 156_030_895)]),
                evidence: Evidence {
                    tracked: true,
                    ..Evidence::default()
                },
                ..Context::default()
            };
            let calls = [call];
            let result = evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined);
            assert!(result.rows[0].report, "{gt}");
            assert_eq!(result.rows[0].genotype.word(), "hemi");
            assert_eq!(
                result.rows[0].decision,
                Some(Decision::Definitive(Witness::Hemi(label(&key)))),
            );
            ctx.copies.0 = None;
            assert!(
                !evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined).rows[0].report
            );

            ctx.copies.0 = Some(1.0);
            ctx.source = SourceSites::Verified(BTreeMap::from([(key.clone(), 1)]));
            assert!(
                !evaluate("ABCD1", &calls, &[], &ctx, Rule::Hemizygous, &combined).rows[0].report
            );
        }
    }

    #[test]
    fn composite_identity_detects_shared_components_at_both_start_positions() {
        let record = |start: &str, ref_: &str, alt: &str, info: &str| {
            ["chr1", start, ".", ref_, alt, ".", "PASS", info]
                .map(str::to_owned)
                .to_vec()
        };
        let first = record(
            "100",
            "ACT",
            "GCG",
            "PGP_JOINED_FROM=chr1:100:A:G|chr1:102:T:G",
        );
        let combined_key = ("1".into(), 100, "ACT".into(), "GCG".into());
        for (start, reference, alternate, info) in [
            (
                100,
                "ACTAA",
                "GCTAT",
                "PGP_JOINED_FROM=chr1:100:A:G|chr1:104:A:T",
            ),
            (
                102,
                "TAA",
                "GAT",
                "PGP_JOINED_FROM=chr1:102:T:G|chr1:104:A:T",
            ),
        ] {
            let second = record(&start.to_string(), reference, alternate, info);
            let other_key = ("1".into(), start, reference.into(), alternate.into());
            let combined = CombinedAlleles::from_hits(&[first.clone(), second]);
            assert!(combined.shares_sequence(&combined_key, &other_key));
            assert!(combined.shares_sequence(&other_key, &combined_key));
        }
    }

    #[test]
    fn only_sequence_alleles_can_be_an_unphased_witness() {
        let disease = Disease::default();
        for (alternate, reports) in [("<DEL>", false), ("TG", true)] {
            let keys = [
                ("1".into(), 100, "AC".into(), alternate.into()),
                ("1".into(), 200, "C".into(), "T".into()),
            ];
            let calls = keys
                .iter()
                .map(|key| Call {
                    key,
                    gt: "0/1",
                    quality: Quality {
                        gq: Some(60),
                        dp: Some(35),
                        ad: Some("17,18"),
                        ..Quality::default()
                    },
                    disease: &disease,
                    excluded: false,
                    specific: false,
                    predicted: false,
                })
                .collect::<Vec<_>>();
            let mut ctx =
                Context::production(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets"));
            ctx.source = SourceSites::Verified(keys.iter().cloned().map(|k| (k, 1)).collect());
            let assessment = evaluate(
                "TEST",
                &calls,
                &[],
                &ctx,
                Rule::Recessive,
                &CombinedAlleles::default(),
            );
            for row in assessment.rows {
                assert_eq!(
                    matches!(row.decision, Some(Decision::Unphased(_))),
                    reports,
                    "{alternate}"
                );
            }
        }
    }

    #[test]
    fn the_gjb2_panel_name_shares_the_specific_dfnb1a_identity() {
        let disease = |name: &str| {
            Disease::of(
                "GJB2",
                &[Condition {
                    name: name.to_owned(),
                    ids: Vec::new(),
                }],
                |_| true,
            )
        };
        let panel = disease("Nonsyndromic hearing loss, recessive (DFNB1A)");
        assert!(panel.shares_name(&disease("Deafness, autosomal recessive 1A")));
        assert!(!panel.shares_name(&disease("Autosomal recessive GJB2-related disorders")));
    }

    #[test]
    fn same_copy_phase_does_not_enter_the_unphased_fallback() {
        let keys = [100, 200, 300].map(|pos| ("1".into(), pos, "C".into(), "T".into()));
        let disease = Disease::default();
        let calls: Vec<_> = keys
            .iter()
            .enumerate()
            .map(|(i, key)| Call {
                key,
                gt: "0/1",
                quality: Quality {
                    gq: Some(60),
                    dp: Some(35),
                    ad: Some("17,18"),
                    ..Quality::default()
                },
                disease: &disease,
                excluded: i == 1, // This call supplies phase only.
                specific: false,
                predicted: false,
            })
            .collect();
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let mut ctx = Context::production(assets);
        ctx.source = SourceSites::Verified(keys.iter().cloned().map(|k| (k, 1)).collect());
        let link = |a: usize, b: usize, phase| ReadPair {
            gene: "TEST".into(),
            a: keys[a].clone(),
            b: keys[b].clone(),
            link: phase,
        };
        let decide = |ctx: &Context| {
            evaluate(
                "TEST",
                &calls,
                &[],
                ctx,
                Rule::Recessive,
                &CombinedAlleles::default(),
            )
        };
        let separate = decide(&ctx);
        for i in [0, 2] {
            assert!(matches!(
                separate.rows[i].decision,
                Some(Decision::Unphased(_))
            ));
        }
        for phase in [
            vec![link(0, 2, PhaseLink::Cis)],
            vec![link(0, 1, PhaseLink::Trans), link(1, 2, PhaseLink::Trans)],
        ] {
            ctx.phase = phase;
            let same_copy = decide(&ctx);
            for i in [0, 2] {
                assert_eq!(same_copy.rows[i].decision, Some(Decision::Unclear));
                assert!(!same_copy.rows[i].report);
            }
        }
    }

    #[test]
    fn an_overlapping_representation_cannot_supply_a_trans_witness() {
        let whole = (
            "1".to_owned(),
            101,
            "GCCAT".to_owned(),
            "ACCATGGG".to_owned(),
        );
        let part = ("1".to_owned(), 105, "T".to_owned(), "TGGG".to_owned());
        let unrelated = ("1".to_owned(), 200, "C".to_owned(), "T".to_owned());
        let combined = CombinedAlleles::from_hits(&[vec![
            "chr1",
            "101",
            ".",
            "GCCAT",
            "ACCATGGG",
            ".",
            "PASS",
            "PGP_JOINED_FROM=chr1:101:G:A|chr1:105:T:TGGG",
            "GT:PS",
            "0|1:7",
        ]
        .into_iter()
        .map(str::to_owned)
        .collect()]);
        let disease = Disease {
            matched: BTreeSet::from(["mutyh associated polyposis".to_owned()]),
            mismatch: false,
        };
        let calls = [&whole, &part, &unrelated].map(|key| Call {
            key,
            gt: "0/1",
            quality: Quality {
                gq: Some(60),
                dp: Some(35),
                ad: Some("17,18"),
                ..Quality::default()
            },
            disease: &disease,
            excluded: false,
            specific: false,
            predicted: false,
        });
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let mut ctx = Context::production(assets);
        ctx.source = SourceSites::Verified(
            [&whole, &part, &unrelated]
                .into_iter()
                .map(|key| ((*key).clone(), 1))
                .collect(),
        );
        let trans = |key: &VKey| ReadPair {
            gene: "MUTYH".into(),
            a: whole.clone(),
            b: key.clone(),
            link: PhaseLink::Trans,
        };
        ctx.phase = vec![trans(&part)];
        let overlapping = evaluate("MUTYH", &calls[..2], &[], &ctx, Rule::Recessive, &combined);
        assert!(overlapping.rows.iter().all(|row| !row.report));
        ctx.phase.push(trans(&unrelated));
        let independent = evaluate("MUTYH", &calls, &[], &ctx, Rule::Recessive, &combined);
        for i in [0, 2] {
            let row = &independent.rows[i];
            assert!(row.report);
            assert_eq!(
                row.decision,
                Some(Decision::Definitive(Witness::Trans([
                    label(&whole),
                    label(&unrelated)
                ])))
            );
        }
    }
}
