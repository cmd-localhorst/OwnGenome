//! A decoupled two-level copying model.
//!
//! Level 1, per group a: a Li and Stephens copying HMM over reference
//! haplotypes of a alone (jump rate rho_a, mismatch epsilon), run left to
//! right and right to left. Its per-site predictive probabilities
//! P(x_m | x_<m, a) and P(x_m | x_>m, a) give the local evidence ell_a(m),
//! the mean of their logs. Every group is measured on subsets of about the
//! size of the smallest group, dealt by the haplotypes' alleles, and
//! ell_a is the mean over a's subsets ([`local_evidence`]), so a group
//! does not win by having more references, and the order of the panel
//! changes nothing. Each group's copying keeps running whatever the ancestry
//! is, so a within-group haplotype switch never costs an ancestry switch.
//!
//! Level 2: an ancestry HMM over the A groups, events at rate T per Morgan
//! drawing the new ancestry from mu, whose emission at site m is
//! exp(lambda * ell_a(m)). lambda <= 1 tempers the evidence: the per-site
//! predictive terms of one copied segment are strongly correlated, so their
//! raw sum overstates the evidence for short stretches.

use super::Params;
use super::bits::{Bits, RefPanel};
use super::hmm::{Fb, Stats};

/// lambda, the tempering of the local evidence, chosen on the ancestry
/// engines bench (tests/bench/ancestry-engines.sh). Checked again on its
/// tuning seeds (genomes 1 to 10) with the balanced evidence and the
/// floored map: 0.25 and 0.3 painted the old mixes (S3, S4) up to 0.03
/// better, but called three times the false switches in unadmixed genomes,
/// and 0.25 paints the person of a group with few references in
/// `tests/anc_paint_split.rs` as the larger group on 7% of the sites.
pub const LAMBDA: f64 = 0.2;

/// Site by site, the local evidence of each group: `ell[m * A + a]`.
///
/// Every group's evidence is measured on panels of about one size, the
/// haplotypes `n` of the smallest group. Group a's n_a haplotypes are put
/// in content order (`content_order`) and dealt into k_a = max(1,
/// floor(n_a / n)) subsets, haplotype r of that order to subset r mod k_a,
/// so each subset holds floor(n_a / k_a) or one more: for 392 against 64,
/// six subsets of 65 or 66. The copying model runs on each subset alone,
/// and ell_a(m) is the mean of the subsets' evidence at m. One pass over
/// all n_a haplotypes favours the larger group: among more haplotypes one
/// matches the target closely by chance, so its predictive probabilities
/// are higher wherever two groups share haplotypes. With 64 Native
/// American and 392 East Asian reference haplotypes, that painted one copy
/// of a simulated Native American genome East Asian on 13% of its bases
/// (`tests/bench/ancestry-engines.sh`). A subset of n_s haplotypes jumps at
/// rho_a n_a / n_s, which is 4 Ne / n_s from the start. The passes visit
/// every haplotype once, so the cost is that of one pass over all.
///
/// The subsets depend only on the alleles each group holds, never on where
/// a haplotype sits in the panel or which homolog of a person is written
/// first. Dealt in panel order, with 8 and 16 haplotypes, writing four
/// people of the larger group 1|0 in place of 0|1 turned every call of a
/// test genome from one group to the other.
pub fn local_evidence(panel: &RefPanel, cm: &[f64], target: &Bits, params: &Params) -> Vec<f64> {
    let sites = panel.sites();
    let na = panel.groups();
    let group = panel.group_all();
    let smallest = panel.sizes().iter().copied().min().unwrap_or(1).max(1);
    let x: Vec<u8> = (0..sites).map(|m| target.get(m)).collect();
    let mut ell = vec![0.0f64; sites * na];
    let mut part = vec![0.0f64; sites];
    for a in 0..na {
        let mut all: Vec<usize> = (0..panel.haplotypes()).filter(|&h| group[h] == a).collect();
        content_order(panel, &mut all);
        let k = (all.len() / smallest).max(1);
        for j in 0..k {
            let idx: Vec<usize> = all.iter().skip(j).step_by(k).copied().collect();
            let rho = params.rho[a] * all.len() as f64 / idx.len() as f64;
            copying_evidence(panel, cm, &x, &idx, rho, params.epsilon, &mut part);
            for m in 0..sites {
                ell[m * na + a] += part[m];
            }
        }
        for m in 0..sites {
            ell[m * na + a] /= k as f64;
        }
    }
    ell
}

/// Sorts the haplotypes `haps` by their alleles, site 0 first, 0 before 1.
/// Two haplotypes that tie carry the same allele at every site, so which
/// comes first changes no number of the copying model. Neighbours in this
/// order share their first sites, and dealing it round the subsets spreads
/// them over all of them.
fn content_order(panel: &RefPanel, haps: &mut [usize]) {
    let sites = panel.sites();
    haps.sort_by(|&x, &y| {
        (0..sites)
            .map(|m| panel.allele(m, x))
            .cmp((0..sites).map(|m| panel.allele(m, y)))
    });
}

/// The copying model over the haplotypes `idx` alone (jump rate `rho` per
/// Morgan, mismatch `eps`), run left to right and right to left: at each
/// site, the mean of the logs of its two predictive probabilities, into
/// `out`.
fn copying_evidence(
    panel: &RefPanel,
    cm: &[f64],
    x: &[u8],
    idx: &[usize],
    rho: f64,
    eps: f64,
    out: &mut [f64],
) {
    let sites = panel.sites();
    let n = idx.len() as f64;
    let mut alpha = vec![0.0f64; idx.len()];
    out.iter_mut().for_each(|v| *v = 0.0);
    for backward in [false, true] {
        for k in 0..sites {
            let m = if backward { sites - 1 - k } else { k };
            let pr = if k == 0 {
                1.0
            } else {
                let d = if backward {
                    cm[m + 1] - cm[m]
                } else {
                    cm[m] - cm[m - 1]
                };
                -(-rho * d / 100.0).exp_m1()
            };
            let row = panel.row(m);
            let mut c = 0.0;
            for (i, &h) in idx.iter().enumerate() {
                let e = if ((row[h / 64] >> (h % 64)) & 1) as u8 == x[m] {
                    1.0 - eps
                } else {
                    eps
                };
                let v = e * ((1.0 - pr) * alpha[i] + pr / n);
                alpha[i] = v;
                c += v;
            }
            let inv = 1.0 / c;
            alpha.iter_mut().for_each(|v| *v *= inv);
            out[m] += 0.5 * c.ln();
        }
    }
}

/// The ancestry HMM over `ell` (sites * A) with tempering `lambda`.
pub fn ancestry_fb(ell: &[f64], cm: &[f64], params: &Params, lambda: f64, na: usize) -> Fb {
    let sites = cm.len();
    let mu = &params.mu;
    let t = params.generations;
    let mut stats = Stats::zero(na);
    let mut em = vec![0.0f64; sites * na];
    let mut logoff = 0.0;
    for m in 0..sites {
        let r = &ell[m * na..(m + 1) * na];
        let mx = r.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        logoff += lambda * mx;
        for a in 0..na {
            em[m * na + a] = (lambda * (r[a] - mx)).exp();
        }
    }
    let mut alpha = vec![0.0f64; sites * na];
    for m in 0..sites {
        let mut c = 0.0;
        if m == 0 {
            for a in 0..na {
                let v = mu[a] * em[a];
                alpha[a] = v;
                c += v;
            }
        } else {
            let pt = -(-t * (cm[m] - cm[m - 1]) / 100.0).exp_m1();
            for a in 0..na {
                let v = ((1.0 - pt) * alpha[(m - 1) * na + a] + pt * mu[a]) * em[m * na + a];
                alpha[m * na + a] = v;
                c += v;
            }
        }
        for a in 0..na {
            alpha[m * na + a] /= c;
        }
        stats.loglik += c.ln();
    }
    stats.loglik += logoff;
    let mut posterior = vec![0.0f64; sites * na];
    let mut beta = vec![1.0f64; na];
    let mut g = vec![0.0f64; na];
    for m in (0..sites).rev() {
        let mut tot = 0.0;
        for a in 0..na {
            tot += alpha[m * na + a] * beta[a];
        }
        for a in 0..na {
            let p = alpha[m * na + a] * beta[a] / tot;
            posterior[m * na + a] = p;
            stats.ancestry[a] += p;
        }
        stats.sites += 1.0;
        if m == 0 {
            break;
        }
        let d = (cm[m] - cm[m - 1]) / 100.0;
        let pt = -(-t * d).exp_m1();
        for a in 0..na {
            g[a] = em[m * na + a] * beta[a];
        }
        let enter: f64 = (0..na).map(|a| mu[a] * g[a]).sum();
        let mut z = 0.0;
        let mut s = 0.0;
        for a in 0..na {
            let nb = (1.0 - pt) * g[a] + pt * enter;
            z += alpha[(m - 1) * na + a] * nb;
            s += alpha[(m - 1) * na + a];
            beta[a] = nb;
        }
        stats.events += s * pt * enter / z;
        stats.morgans += d;
        let sc: f64 = beta.iter().sum();
        beta.iter_mut().for_each(|b| *b /= sc);
    }
    Fb { posterior, stats }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ops::Range;

    const CM: [f64; 5] = [0.0, 0.4, 0.4, 2.6, 3.1];
    const GROUPS: usize = 3;

    fn paths(states: usize, sites: usize) -> impl Iterator<Item = Vec<usize>> {
        (0..states.pow(sites as u32)).map(move |mut code| {
            (0..sites)
                .map(|_| {
                    let state = code % states;
                    code /= states;
                    state
                })
                .collect()
        })
    }

    fn distance(site: usize) -> f64 {
        (CM[site] - CM[site - 1]) / 100.0
    }

    // Enumerate all copying paths on an interval with a uniform initial copy.
    // The copying transition is symmetric, so a suffix has the same joint
    // probability whether its states are visited from the left or the right.
    fn copy_likelihood(
        panel: &RefPanel,
        target: &Bits,
        params: &Params,
        group: usize,
        sites: Range<usize>,
    ) -> f64 {
        let haps: Vec<_> = (0..panel.haplotypes())
            .filter(|&hap| panel.group_of(hap) == group)
            .collect();
        copy_likelihood_of(
            panel,
            target,
            &haps,
            params.rho[group],
            params.epsilon,
            sites,
        )
    }

    // The same over the haplotypes `haps` alone, jumping at `rho`.
    fn copy_likelihood_of(
        panel: &RefPanel,
        target: &Bits,
        haps: &[usize],
        rho: f64,
        epsilon: f64,
        sites: Range<usize>,
    ) -> f64 {
        if sites.is_empty() {
            return 1.0;
        }

        let n = haps.len() as f64;
        paths(haps.len(), sites.len())
            .map(|path| {
                let mut probability = 1.0 / n;
                for (i, site) in sites.clone().enumerate() {
                    if i > 0 {
                        let stay = (-rho * distance(site)).exp();
                        let retain = if path[i - 1] == path[i] { stay } else { 0.0 };
                        probability *= retain + (1.0 - stay) / n;
                    }
                    probability *= if target.get(site) == panel.allele(site, haps[path[i]]) {
                        1.0 - epsilon
                    } else {
                        epsilon
                    };
                }
                probability
            })
            .sum()
    }

    struct Exact {
        evidence: Vec<f64>,
        posterior: Vec<f64>,
        loglik: f64,
        events: f64,
    }

    fn enumerate_painting(panel: &RefPanel, target: &Bits, params: &Params) -> Exact {
        let mut evidence = Vec::new();
        for site in 0..CM.len() {
            for group in 0..GROUPS {
                let likelihood = |sites| copy_likelihood(panel, target, params, group, sites);
                let forward = likelihood(0..site + 1) / likelihood(0..site);
                let backward = likelihood(site..CM.len()) / likelihood(site + 1..CM.len());
                evidence.push((forward * backward).sqrt().ln());
            }
        }

        let mut posterior = vec![0.0; evidence.len()];
        let mut likelihood = 0.0;
        let mut events = 0.0;
        for path in paths(GROUPS, CM.len()) {
            // Each bit says whether the model redraws at that boundary.
            // A redraw can keep the same group and still counts as an event.
            for redraws in 0u32..1 << (CM.len() - 1) {
                let mut weight = params.mu[path[0]];
                for (site, &group) in path.iter().enumerate() {
                    if site > 0 {
                        let stay = (-params.generations * distance(site)).exp();
                        weight *= if redraws & (1 << (site - 1)) != 0 {
                            (1.0 - stay) * params.mu[group]
                        } else if path[site - 1] == group {
                            stay
                        } else {
                            0.0
                        };
                    }
                    weight *= (LAMBDA * evidence[site * GROUPS + group]).exp();
                }
                likelihood += weight;
                events += weight * f64::from(redraws.count_ones());
                for (site, &group) in path.iter().enumerate() {
                    posterior[site * GROUPS + group] += weight;
                }
            }
        }
        for value in &mut posterior {
            *value /= likelihood;
        }
        Exact {
            evidence,
            posterior,
            loglik: likelihood.ln(),
            events: events / likelihood,
        }
    }

    fn tiny_painting() -> (Vec<f64>, Fb, Exact) {
        let mut panel = RefPanel::new(vec![0, 1, 2, 0, 2, 1, 2], GROUPS).unwrap();
        for row in [0b001_0101, 0b111_0010, 0b011_1010, 0b110_0101, 0b100_0011] {
            panel.push_site(&[row]);
        }
        let target = Bits::from_alleles(&[1, 0, 1, 1, 0]);
        let params = Params {
            mu: vec![0.2, 0.3, 0.5],
            generations: 35.0,
            epsilon: 0.07,
            rho: vec![20.0, 70.0, 160.0],
        };
        let expected = enumerate_painting(&panel, &target, &params);
        let evidence = local_evidence(&panel, &CM, &target, &params);
        let fb = ancestry_fb(&evidence, &CM, &params, LAMBDA, GROUPS);
        (evidence, fb, expected)
    }

    fn close(label: &str, actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 1e-9,
            "{label}: got {actual}, expected {expected}"
        );
    }

    #[test]
    fn split_posteriors_match_enumerated_paths() {
        let (evidence, fb, expected) = tiny_painting();
        assert_eq!(fb.posterior.len(), expected.posterior.len());
        assert_eq!(evidence.len(), expected.evidence.len());
        for (i, (actual, want)) in fb.posterior.iter().zip(expected.posterior).enumerate() {
            close(&format!("ancestry posterior {i}"), *actual, want);
        }
        for (i, (actual, want)) in evidence.iter().zip(expected.evidence).enumerate() {
            close(&format!("bidirectional copy evidence {i}"), *actual, want);
        }
    }

    #[test]
    fn split_likelihood_and_events_match_enumerated_paths() {
        let (_, fb, expected) = tiny_painting();
        close("ancestry redraws", fb.stats.events, expected.events);
        close("tempered log likelihood", fb.stats.loglik, expected.loglik);
    }

    // Group 1 has 5 haplotypes and the smallest group 2, so its evidence is
    // the mean of two subsets. By their alleles at sites 0 to 4, haplotypes
    // 2 to 6 read 10010, 00100, 11100, 01110 and 01011, so their content
    // order is 3, 6, 5, 2, 4: ranks 0, 2 and 4 (haplotypes 3, 5 and 4) and
    // ranks 1 and 3 (haplotypes 6 and 2), each jumping at rho n_a / n_s.
    #[test]
    fn a_larger_group_is_measured_on_subsets_of_the_smallest_size() {
        let mut panel = RefPanel::new(vec![0, 0, 1, 1, 1, 1, 1], 2).unwrap();
        for row in [0b001_0101, 0b111_0010, 0b011_1010, 0b110_0101, 0b100_0011] {
            panel.push_site(&[row]);
        }
        let target = Bits::from_alleles(&[1, 0, 1, 1, 0]);
        let params = Params {
            mu: vec![0.4, 0.6],
            generations: 35.0,
            epsilon: 0.07,
            rho: vec![40.0, 90.0],
        };
        let evidence = local_evidence(&panel, &CM, &target, &params);
        let exact = |haps: &[usize], rho: f64, site: usize| {
            let l = |s| copy_likelihood_of(&panel, &target, haps, rho, params.epsilon, s);
            let forward = l(0..site + 1) / l(0..site);
            let backward = l(site..CM.len()) / l(site + 1..CM.len());
            (forward * backward).sqrt().ln()
        };
        for site in 0..CM.len() {
            close(
                &format!("group 0 at site {site}"),
                evidence[site * 2],
                exact(&[0, 1], 40.0, site),
            );
            let mean = (exact(&[3, 5, 4], 90.0 * 5.0 / 3.0, site)
                + exact(&[6, 2], 90.0 * 5.0 / 2.0, site))
                / 2.0;
            close(
                &format!("group 1 at site {site}"),
                evidence[site * 2 + 1],
                mean,
            );
        }
    }
}
