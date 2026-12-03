//! The always-report list (`og clinvar deep-intronic`): the sample's call
//! at every site of a list of known pathogenic alleles, carrier or not.
//!
//! The list (`assets/deep_intronic_sites.tsv`) has `#` comment lines, a
//! header row and the columns `chrom pos ref alt gene hgvs clinvar_id`. The
//! calls are `bcftools query
//! '%CHROM\t%POS\t%END\t%REF\t%ALT\t[%GT]\t[%GQ]\t[%DP]\t%FILTER\n'` of the
//! split PASS VCF and of the gVCF at those positions (an input without the
//! FILTER column reads as FILTER `.`). One row per site comes out, with two
//! columns more:
//!
//! - `call`: the genotype in words when the sample carries the site's
//!   allele (`hemizygous` for one copy on chrX or chrY outside the
//!   pseudoautosomal regions); `ref` for a reference call (a record whose
//!   alleles are all `0`, or a gVCF reference block over the site) with
//!   FILTER `PASS`, `.` or `RefCall`, a GQ at or above the call floor (never
//!   below GQ 20) and a depth at or above the depth floor; `ref (low confidence)` for a
//!   reference call with another FILTER, a GQ below the call floor or no GQ;
//!   `ref (shallow)` for one whose only fault is a depth below the depth
//!   floor; `other allele` when the sample carries another allele there;
//!   `no call` otherwise.
//! - `detail`: the call's `GQ n, DP n` (`GQ n (gVCF block)` for a block,
//!   with its DP when that is below the depth floor), each reason a
//!   reference call is not plain `ref`, the other allele, or what the record
//!   at the site holds when there is no call.

use std::io::{self, Write};

use crate::text::{is_digits, nth, same, split};
use crate::zygosity;

/// The floors and whether there is a gVCF to read reference blocks from.
pub struct Options {
    /// The GQ floor as given, for the words.
    pub min_gq: String,
    /// The GQ floor.
    pub min_gq_value: u64,
    /// The depth floor as given, for the words.
    pub min_dp: String,
    /// The depth floor.
    pub min_dp_value: u64,
    pub gvcf: bool,
}

/// The number at the start of a field (after blanks), 0 when there is none.
fn leading_number(s: &[u8]) -> f64 {
    let t = s.trim_ascii_start();
    let n = t.iter().take_while(|c| c.is_ascii_digit()).count();
    std::str::from_utf8(&t[..n])
        .ok()
        .and_then(|d| d.parse().ok())
        .unwrap_or(0.0)
}

/// What a record's GT says.
#[derive(Clone, Copy, PartialEq)]
enum Gt {
    /// Every allele `0`.
    Ref,
    /// An alt allele.
    Carries,
    /// No allele called.
    NoGenotype,
    /// One allele where the genome has two.
    OneCopyWhereTwo,
    /// Anything else, such as `0/.`.
    Other,
}

impl Gt {
    fn of(gt: &[u8], one_copy_site: bool) -> Gt {
        let alleles: Vec<&[u8]> = gt
            .split(|&c| c == b'/' || c == b'|')
            .filter(|a| !a.is_empty())
            .collect();
        if alleles.iter().all(|&a| a == b".") {
            Gt::NoGenotype
        } else if alleles.len() == 1 && !one_copy_site {
            Gt::OneCopyWhereTwo
        } else if alleles.iter().all(|&a| a == b"0") {
            Gt::Ref
        } else if gt.iter().any(|c| (b'1'..=b'9').contains(c)) {
            Gt::Carries
        } else {
            Gt::Other
        }
    }
}

/// A carried GT in words: `hemizygous` for one copy, else as the hits word it.
fn words(gt: &[u8]) -> Vec<u8> {
    let n = gt
        .split(|&c| c == b'/' || c == b'|')
        .filter(|a| !a.is_empty())
        .count();
    if n <= 1 {
        b"hemizygous".to_vec()
    } else {
        zygosity(gt)
    }
}

/// True for a FILTER that leaves a reference call plain: `PASS`, `.`, none,
/// or DeepVariant's `RefCall` (the model reads the site as reference).
fn clean(filter: &[u8]) -> bool {
    matches!(filter, b"" | b"." | b"PASS" | b"RefCall")
}

/// `GQ n, DP n`, each when it is a whole number.
fn quality(gq: &[u8], dp: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    if is_digits(gq) {
        out.extend([b"GQ ", gq].concat());
    }
    if is_digits(dp) {
        if !out.is_empty() {
            out.extend_from_slice(b", ");
        }
        out.extend([b"DP ", dp].concat());
    }
    out
}

/// The lowest GQ a plain `ref` may have, whatever the step's call floor:
/// a lower `CLINVAR_MIN_GQ` lowers the hits' floor, not this one.
const REF_GQ_FLOOR: u64 = 20;

impl Options {
    /// The GQ floor of a reference call: the call floor, never below
    /// [`REF_GQ_FLOOR`], with its words.
    fn ref_gq_floor(&self) -> (u64, Vec<u8>) {
        if self.min_gq_value < REF_GQ_FLOOR {
            (REF_GQ_FLOOR, REF_GQ_FLOOR.to_string().into_bytes())
        } else {
            (self.min_gq_value, self.min_gq.as_bytes().to_vec())
        }
    }

    /// A reference call: its words and detail from its GQ, depth and FILTER.
    fn reference(&self, gq: &[u8], dp: &[u8], filter: &[u8], block: bool) -> (Vec<u8>, Vec<u8>) {
        let (floor, floor_words) = self.ref_gq_floor();
        let filtered = !clean(filter);
        let no_gq = !is_digits(gq);
        let low_gq = !no_gq && leading_number(gq) < floor as f64;
        let shallow = is_digits(dp) && leading_number(dp) < self.min_dp_value as f64;
        let call: &[u8] = if filtered || no_gq || low_gq {
            b"ref (low confidence)"
        } else if shallow {
            b"ref (shallow)"
        } else {
            b"ref"
        };
        let mut detail = quality(gq, if block && !shallow { b"" } else { dp });
        if block {
            if !detail.is_empty() {
                detail.push(b' ');
            }
            detail.extend_from_slice(b"(gVCF block)");
        }
        let mut notes: Vec<Vec<u8>> = Vec::new();
        if filtered {
            notes.push([b"FILTER ", filter].concat());
        }
        if low_gq {
            notes.push([&b"below the call floor of GQ "[..], &floor_words].concat());
        }
        if no_gq {
            notes.push(
                [
                    &b"no GQ to check against the call floor of GQ "[..],
                    &floor_words,
                ]
                .concat(),
            );
        }
        if shallow {
            notes.push([b"below the depth floor of DP ", self.min_dp.as_bytes()].concat());
        }
        for n in notes {
            if !detail.is_empty() {
                detail.extend_from_slice(b", ");
            }
            detail.extend(n);
        }
        (call.to_vec(), detail)
    }
}

/// Why a record (`what`) gives no call.
fn unread(what: &[u8], gt: &[u8], filter: &[u8], state: Gt) -> Vec<u8> {
    let gt: &[u8] = if gt.is_empty() { b"." } else { gt };
    match state {
        Gt::NoGenotype => [what, b" has no genotype (GT ", gt, b")"].concat(),
        Gt::OneCopyWhereTwo => [
            what,
            b" has one copy (GT ",
            gt,
            b") where the genome has two",
        ]
        .concat(),
        _ if !clean(filter) => [
            what,
            b" is not a reference call (GT ",
            gt,
            b", FILTER ",
            filter,
            b")",
        ]
        .concat(),
        _ => [what, b" is not a reference call (GT ", gt, b")"].concat(),
    }
}

/// The lines of a text, without line endings.
fn lines(text: &[u8]) -> Vec<&[u8]> {
    let mut v: Vec<&[u8]> = text.split(|&c| c == b'\n').collect();
    if text.is_empty() || text.ends_with(b"\n") {
        v.pop();
    }
    v
}

/// The call at one site.
fn call(st: &[&[u8]], vcf: &[Vec<&[u8]>], gvcf: &[Vec<&[u8]>], o: &Options) -> (Vec<u8>, Vec<u8>) {
    let pos = leading_number(nth(st, 2));
    let haploid = og_io::one_copy(nth(st, 1), pos as u64);
    let (mut found, mut other, mut why, mut why_other) = (None, Vec::new(), None, None);
    for vr in vcf {
        if !same(nth(vr, 1), nth(st, 1)) || !same(nth(vr, 2), nth(st, 2)) {
            continue;
        }
        let (gt, gq, dp, filter) = (nth(vr, 6), nth(vr, 7), nth(vr, 8), nth(vr, 9));
        let state = Gt::of(gt, haploid);
        if same(nth(vr, 4), nth(st, 3)) && same(nth(vr, 5), nth(st, 4)) {
            match state {
                Gt::Carries => found = Some((words(gt), quality(gq, dp))),
                Gt::Ref => found = Some(o.reference(gq, dp, filter, false)),
                _ => {
                    why.get_or_insert_with(|| {
                        unread(b"the VCF record at the site", gt, filter, state)
                    });
                }
            }
        } else if state == Gt::Carries {
            if other.is_empty() {
                other = [nth(vr, 4), b">", nth(vr, 5), b" ", &words(gt)].concat();
            }
        } else {
            // A record for another allele that carries nothing readable:
            // it is still a record, so the no-call text says what it holds.
            why_other.get_or_insert_with(|| {
                let what = [
                    b"the VCF record ",
                    nth(vr, 4),
                    b">",
                    nth(vr, 5),
                    b" at the site",
                ]
                .concat();
                if state == Gt::Ref {
                    [
                        &what[..],
                        b" is a reference call for another allele (GT ",
                        gt,
                        b")",
                    ]
                    .concat()
                } else {
                    unread(&what, gt, filter, state)
                }
            });
        }
    }
    if let Some(f) = found {
        return f;
    }
    if !other.is_empty() {
        return (b"other allele".to_vec(), other);
    }
    let ref_len = nth(st, 3).len() as u64;
    let site_pos = pos as u64;
    let site_end = site_pos.saturating_add(ref_len.saturating_sub(1));
    if site_end <= site_pos {
        let over = gvcf.iter().find(|gr| {
            same(nth(gr, 1), nth(st, 1))
                && leading_number(nth(gr, 2)) <= pos
                && leading_number(nth(gr, 3)) >= pos
        });
        if let Some(gr) = over {
            let (gt, filter) = (nth(gr, 6), nth(gr, 9));
            return match Gt::of(gt, haploid) {
                Gt::Ref => o.reference(nth(gr, 7), nth(gr, 8), filter, true),
                state => (
                    b"no call".to_vec(),
                    unread(b"the gVCF record over the site", gt, filter, state),
                ),
            };
        }
    } else {
        let mut ref_spans: Vec<(u64, u64, &Vec<&[u8]>)> = Vec::new();
        let mut first_non_ref: Option<(&[u8], &[u8], Gt)> = None;
        for gr in gvcf {
            if !same(nth(gr, 1), nth(st, 1)) {
                continue;
            }
            let s = leading_number(nth(gr, 2)) as u64;
            let e = leading_number(nth(gr, 3)) as u64;
            if s == 0 || e < s || s > site_end || e < site_pos {
                continue;
            }
            let (gt, filter) = (nth(gr, 6), nth(gr, 9));
            match Gt::of(gt, haploid) {
                Gt::Ref => ref_spans.push((s.max(site_pos), e.min(site_end), gr)),
                state => {
                    first_non_ref.get_or_insert((gt, filter, state));
                }
            }
        }
        if !ref_spans.is_empty() || first_non_ref.is_some() {
            ref_spans.sort_by_key(|&(s, e, _)| (s, e));
            let mut covered_to: Option<u64> = None;
            let mut gap = false;
            for &(s, e, _) in &ref_spans {
                match covered_to {
                    None => {
                        if s > site_pos {
                            gap = true;
                            break;
                        }
                        covered_to = Some(e);
                    }
                    Some(cur) => {
                        if s > cur.saturating_add(1) {
                            gap = true;
                            break;
                        }
                        if e > cur {
                            covered_to = Some(e);
                        }
                    }
                }
            }
            if first_non_ref.is_none() && !gap && covered_to.is_some_and(|cur| cur >= site_end) {
                let rank = |call: &[u8]| match call {
                    b"ref (low confidence)" => 0u8,
                    b"ref (shallow)" => 1,
                    _ => 2,
                };
                let mut best = None;
                for &(_, _, gr) in &ref_spans {
                    let gq = nth(gr, 7);
                    let res = o.reference(gq, nth(gr, 8), nth(gr, 9), true);
                    let gq_num = if is_digits(gq) {
                        leading_number(gq) as u64
                    } else {
                        0
                    };
                    let key = (rank(&res.0), gq_num);
                    if best.as_ref().is_none_or(|(bk, _)| key < *bk) {
                        best = Some((key, res));
                    }
                }
                if let Some((_, res)) = best {
                    return res;
                }
            }
            if let Some((gt, filter, state)) = first_non_ref {
                return (
                    b"no call".to_vec(),
                    unread(b"the gVCF record over the site", gt, filter, state),
                );
            }
            return (
                b"no call".to_vec(),
                b"the gVCF reference blocks do not cover the full span of the site".to_vec(),
            );
        }
    }
    if let Some(w) = why.or(why_other) {
        return (b"no call".to_vec(), w);
    }
    let why: &[u8] = if o.gvcf {
        b"no record in the VCF or the gVCF covers the site"
    } else {
        b"no record in the VCF, and no gVCF to tell a reference call from no call"
    };
    (b"no call".to_vec(), why.to_vec())
}

/// Writes the header and one row per site of `sites`, in its order.
pub fn deep_intronic(
    sites: &[u8],
    vcf: &[u8],
    gvcf: &[u8],
    o: &Options,
    out: &mut impl Write,
) -> io::Result<()> {
    let table = |t| {
        lines(t)
            .into_iter()
            .map(|l| split(l, b'\t'))
            .collect::<Vec<_>>()
    };
    let (vcf, gvcf) = (table(vcf), table(gvcf));
    out.write_all(b"chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\tcall\tdetail\n")?;
    for line in lines(sites) {
        let st = split(line, b'\t');
        if line.starts_with(b"#") || nth(&st, 1) == b"chrom" || st.len() < 7 {
            continue;
        }
        let (c, d) = call(&st, &vcf, &gvcf, o);
        let cols: Vec<&[u8]> = (1..=7)
            .map(|k| nth(&st, k))
            .chain([&c[..], &d[..]])
            .collect();
        out.write_all(&cols.join(&b'\t'))?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The call and detail at `site` (CHROM POS REF ALT), joined by `|`.
    fn run_at(site: &str, vcf: &str, gvcf: &str, gvcf_on: bool) -> String {
        let sites = format!(
            "# test\nchrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\n{site}\tG1\tc.1A>G\t1\n"
        );
        let o = Options {
            min_gq: "30".into(),
            min_gq_value: 30,
            min_dp: "10".into(),
            min_dp_value: 10,
            gvcf: gvcf_on,
        };
        let mut out = Vec::new();
        deep_intronic(
            sites.as_bytes(),
            vcf.as_bytes(),
            gvcf.as_bytes(),
            &o,
            &mut out,
        )
        .unwrap();
        let s = String::from_utf8(out).unwrap();
        s.lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .skip(7)
            .collect::<Vec<_>>()
            .join("|")
    }

    fn run(vcf: &str, gvcf: &str, gvcf_on: bool) -> String {
        run_at("chr1\t100\tA\tG", vcf, gvcf, gvcf_on)
    }

    #[test]
    fn every_kind_of_call() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t40\t30\n", "", true),
            "het|GQ 40, DP 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t20\t30\n", "", true),
            "ref (low confidence)|GQ 20, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tT\t1/1\t40\t30\n", "", true),
            "other allele|A>T hom"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\n", true),
            "ref|GQ 50 (gVCF block)"
        );
        assert_eq!(
            run("", "", true),
            "no call|no record in the VCF or the gVCF covers the site"
        );
        assert_eq!(
            run("", "", false),
            "no call|no record in the VCF, and no gVCF to tell a reference call from no call"
        );
    }

    /// Only PASS, `.` (or no FILTER column) and RefCall read as plain
    /// reference; any other FILTER on a `0/0` is a low-confidence reference
    /// call that names it.
    #[test]
    fn a_filtered_reference_call_is_low_confidence() {
        for f in ["PASS", ".", "RefCall"] {
            assert_eq!(
                run(
                    "",
                    &format!("chr1\t90\t120\tA\t<*>\t0/0\t99\t.\t{f}\n"),
                    true
                ),
                "ref|GQ 99 (gVCF block)",
                "FILTER {f}"
            );
        }
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t99\t.\tLowQual\n", true),
            "ref (low confidence)|GQ 99 (gVCF block), FILTER LowQual"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t30\tLowGQ;LowDP\n", "", true),
            "ref (low confidence)|GQ 99, DP 30, FILTER LowGQ;LowDP"
        );
    }

    /// A reference call on fewer reads than the step's depth floor is
    /// shallow, from the record's DP or the block's.
    #[test]
    fn a_shallow_reference_call_says_so() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t1\n", "", true),
            "ref (shallow)|GQ 99, DP 1, below the depth floor of DP 10"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t99\t1\tPASS\n", true),
            "ref (shallow)|GQ 99, DP 1 (gVCF block), below the depth floor of DP 10"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t10\n", "", true),
            "ref|GQ 99, DP 10"
        );
        // Below both floors: the GQ makes it low confidence, and both are named.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t3\t1\n", "", true),
            "ref (low confidence)|GQ 3, DP 1, below the call floor of GQ 30, below the depth floor of DP 10"
        );
        // A carrier's depth is shown, not floored.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t45\t4\n", "", true),
            "het|GQ 45, DP 4"
        );
    }

    /// A reference call with no GQ was never checked against the floor.
    #[test]
    fn a_reference_call_without_gq_is_low_confidence() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t.\t30\n", "", true),
            "ref (low confidence)|DP 30, no GQ to check against the call floor of GQ 30"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t.\t.\n", true),
            "ref (low confidence)|(gVCF block), no GQ to check against the call floor of GQ 30"
        );
    }

    /// A call floor below GQ 20 lowers the hits' floor only: a reference
    /// call still needs GQ 20 to read plain `ref`.
    #[test]
    fn a_reference_call_needs_gq_20_whatever_the_floor() {
        let at = |min_gq: u64, vcf: &str| {
            let o = Options {
                min_gq: min_gq.to_string(),
                min_gq_value: min_gq,
                min_dp: "10".into(),
                min_dp_value: 10,
                gvcf: true,
            };
            let sites =
                "chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\nchr1\t100\tA\tG\tG1\tc.1A>G\t1\n";
            let mut out = Vec::new();
            deep_intronic(sites.as_bytes(), vcf.as_bytes(), b"", &o, &mut out).unwrap();
            let s = String::from_utf8(out).unwrap();
            s.lines()
                .nth(1)
                .unwrap()
                .split('\t')
                .skip(7)
                .collect::<Vec<_>>()
                .join("|")
        };
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t15\t30\n"),
            "ref (low confidence)|GQ 15, DP 30, below the call floor of GQ 20"
        );
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t.\t30\n"),
            "ref (low confidence)|DP 30, no GQ to check against the call floor of GQ 20"
        );
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t20\t30\n"),
            "ref|GQ 20, DP 30"
        );
        assert_eq!(
            at(25, "chr1\t100\t100\tA\tG\t0/0\t22\t30\n"),
            "ref (low confidence)|GQ 22, DP 30, below the call floor of GQ 25"
        );
        assert_eq!(
            at(25, "chr1\t100\t100\tA\tG\t0/0\t25\t30\n"),
            "ref|GQ 25, DP 30"
        );
    }

    /// GLA c.640-801G>A, on chrX outside the pseudoautosomal regions.
    const GLA: &str = "chrX\t101399747\tC\tT";

    /// One copy of chrX or chrY outside the pseudoautosomal regions: an
    /// alt `1` is hemizygous.
    #[test]
    fn a_haploid_alt_call_is_hemizygous() {
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tG\t1\t99\t30\n",
                "",
                true
            ),
            "other allele|C>G hemizygous"
        );
        assert_eq!(
            run_at(
                "chrY\t3000000\tC\tT",
                "chrY\t3000000\t3000000\tC\tT\t1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
    }

    /// There a `0` is a reference call, under the same floors. Elsewhere
    /// (inside PAR1, on an autosome) a one-copy GT is no call, with why.
    #[test]
    fn a_haploid_reference_call_is_ref() {
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t0\t99\t30\n",
                "",
                true
            ),
            "ref|GQ 99, DP 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t0\t20\t30\n",
                "",
                true
            ),
            "ref (low confidence)|GQ 20, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "",
                "chrX\t101399700\t101399800\tC\t<NON_REF>\t0\t50\t.\n",
                true
            ),
            "ref|GQ 50 (gVCF block)"
        );
        // Inside PAR1, and on an autosome, the genome has two copies.
        assert_eq!(
            run_at(
                "chrX\t100000\tC\tT",
                "chrX\t100000\t100000\tC\tT\t0\t99\t30\n",
                "",
                true
            ),
            "no call|the VCF record at the site has one copy (GT 0) where the genome has two"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t1\t50\t.\n", true),
            "no call|the gVCF record over the site has one copy (GT 1) where the genome has two"
        );
    }

    /// A record for another allele that gives no call is still a record:
    /// the text names it, and never says that no record exists.
    #[test]
    fn a_record_for_another_allele_is_named() {
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t1\t99\t30\n", "", true),
            "no call|the VCF record A>C at the site has one copy (GT 1) where the genome has two"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t./.\t.\t.\n", "", true),
            "no call|the VCF record A>C at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t0/.\t30\t20\n", "", false),
            "no call|the VCF record A>C at the site is not a reference call (GT 0/.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t0/0\t99\t30\n", "", true),
            "no call|the VCF record A>C at the site is a reference call for another allele (GT 0/0)"
        );
        // The site's own record, and a gVCF block, still come first.
        assert_eq!(
            run(
                "chr1\t100\t100\tA\tC\t1\t99\t30\nchr1\t100\t100\tA\tG\t./.\t.\t.\n",
                "",
                true
            ),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run(
                "chr1\t100\t100\tA\tC\t1\t99\t30\n",
                "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\n",
                true
            ),
            "ref|GQ 50 (gVCF block)"
        );
    }

    /// A record without a genotype says so, and never that no record exists.
    #[test]
    fn no_call_says_what_was_there() {
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t./.\t.\t.\n", true),
            "no call|the gVCF record over the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t./.\t.\t.\n", "", false),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t./.\t.\t.\n", "", true),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("", "chr1\t100\t100\tA\tG,<*>\t0/1\t30\t20\tLowQual\n", true),
            "no call|the gVCF record over the site is not a reference call (GT 0/1, FILTER LowQual)"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/.\t30\t.\n", true),
            "no call|the gVCF record over the site is not a reference call (GT 0/.)"
        );
    }

    #[test]
    fn multi_base_deletion_requires_full_span_gvcf_ref_coverage() {
        let del = "chr7\t1000\tACGTA\tA";
        // Anchor-only ref block followed by a no-call across the deleted bases.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\n\
                 chr7\t1001\t1004\tC\t<*>\t./.\t0\t0\t.\n",
                true
            ),
            "no call|the gVCF record over the site has no genotype (GT ./.)"
        );
        // Anchor-only ref block with an uncovered gap over 1001-1004.
        let gap = run_at(
            del,
            "",
            "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\n",
            true,
        );
        assert!(
            gap.starts_with("no call|"),
            "expected no call for partial gVCF coverage, got {gap:?}"
        );
        // Contiguous ref blocks spanning the full 1000-1004 deletion rule it out.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\n\
                 chr7\t1001\t1010\tC\t<*>\t0/0\t45\t28\tPASS\n",
                true
            ),
            "ref|GQ 45 (gVCF block)"
        );
    }

    #[test]
    fn chrm_haploid_and_phased_haploid_calls_are_hemizygous_or_ref() {
        assert_eq!(
            run_at(
                "chrM\t1555\tA\tG",
                "chrM\t1555\t1555\tA\tG\t1\t99\t500\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                "chrM\t1555\tA\tG",
                "chrM\t1555\t1555\tA\tG\t0\t99\t500\n",
                "",
                true
            ),
            "ref|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                "MT\t1555\tA\tG",
                "MT\t1555\t1555\tA\tG\t1\t99\t500\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t|1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
    }

    #[test]
    fn multi_base_deletion_with_overlapping_gvcf_alt_and_companion_ref_block_is_no_call() {
        let del = "chr7\t1000\tACGTA\tA";
        // Probe 3: earlier 0/1 deletion in gVCF plus companion 0/0 ref block covering the span.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t998\t1004\tTTACGTA\tT\t0/1\t50\t30\tPASS\n\
                 chr7\t999\t1010\tT\t<*>\t0/0\t40\t28\tPASS\n",
                true
            ),
            "no call|the gVCF record over the site is not a reference call (GT 0/1)"
        );
    }
}
