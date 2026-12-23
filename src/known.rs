//! Known-motif enrichment, site finding and threshold optimization
//! (the equivalents of `homer2 known`, `homer2 find` and `homer2 norm`).

use crate::motif::{DistStats, Motif};
use crate::scan::{Packed, ScanMotif};
use crate::seq::{SeqSet, Strand};
use crate::stats::Scorer;
use rayon::prelude::*;
use std::fmt::Write as _;

pub const MAX_BACKGROUND_PERCENT: f64 = 0.5;

/// Score each motif for zero-or-one-occurrence enrichment at its own
/// threshold. Fills in counts, frequencies and logp.
pub fn enrichment(
    set: &SeqSet,
    packed: &Packed,
    motifs: &mut [Motif],
    strand: Strand,
    scorer: &Scorer,
) {
    let inner_parallel = motifs.len() < 4 * rayon::current_num_threads();
    motifs.par_iter_mut().for_each(|m| {
        m.logxform();
        let sm = ScanMotif::new(m);
        // Weights are summed in sequence order so totals match HOMER's
        // floating point results exactly.
        let mut nt = 0.0;
        let mut nb = 0.0;
        let mut add = |i: usize| {
            let s = &set.seqs[i];
            if s.g == 1 {
                nt += s.w;
            } else {
                nb += s.w;
            }
        };
        if inner_parallel {
            let hits: Vec<bool> = (0..set.seqs.len())
                .into_par_iter()
                .with_min_len(256)
                .map(|i| sm.has_site(packed, i, &set.seqs[i], strand))
                .collect();
            for (i, hit) in hits.into_iter().enumerate() {
                if hit {
                    add(i);
                }
            }
        } else {
            for i in 0..set.seqs.len() {
                if sm.has_site(packed, i, &set.seqs[i], strand) {
                    add(i);
                }
            }
        }
        m.num_target = nt;
        m.num_background = nb;
        if set.num_target > 0.0 {
            m.freq_target = nt / set.num_target;
        }
        if set.num_background > 0.0 {
            m.freq_background = nb / set.num_background;
        }
        m.logp = if set.num_background > 0.5 && set.num_target > 0.5 {
            scorer.score(nt, nb)
        } else {
            0.0
        };
    });
}

pub struct SeqSites {
    pub best: f64,
    /// (reported position, is_reverse)
    pub sites: Vec<(i32, bool)>,
}

fn default_offset(len: usize) -> i32 {
    -((len / 2) as i32)
}

/// `-opt`: find the score threshold giving the best enrichment for each motif.
pub fn optimize(
    set: &SeqSet,
    packed: &Packed,
    motifs: &mut [Motif],
    strand: Strand,
    offset: Option<i32>,
    scorer: &Scorer,
    max_background_percent: f64,
) {
    motifs.par_iter_mut().for_each(|m| {
        m.logxform();
        let sm = ScanMotif::new(m);
        let per_seq: Vec<SeqSites> = (0..set.seqs.len())
            .into_par_iter()
            .map(|i| {
                let seq = &set.seqs[i];
                let off = offset.unwrap_or_else(|| default_offset(seq.s.len()));
                let mut sites = Vec::new();
                let best = sm.all_sites(packed, i, seq, strand, |p, rev, _| {
                    sites.push((p as i32 + off, rev))
                });
                SeqSites { best, sites }
            })
            .collect();

        let mut nt = 0.0;
        let mut nb = 0.0;
        for (s, st) in set.seqs.iter().zip(&per_seq) {
            if !st.sites.is_empty() {
                if s.g == 1 {
                    nt += s.w;
                } else {
                    nb += s.w;
                }
            }
        }
        m.num_target = nt;
        m.num_background = nb;
        if set.num_target > 0.0 {
            m.freq_target = nt / set.num_target;
        }
        if set.num_background > 0.0 {
            m.freq_background = nb / set.num_background;
        }
        m.stats = Some(distribution_stats(set, &per_seq, m.len() as i32));

        let bests: Vec<f64> = per_seq.iter().map(|p| p.best).collect();
        optimize_threshold(set, &bests, m, scorer, max_background_percent);
    });
}

/// Motif::optimizeThreshold: pick the score cutoff with the best enrichment,
/// given each sequence's best score.
pub fn optimize_threshold(
    set: &SeqSet,
    bests: &[f64],
    m: &mut Motif,
    scorer: &Scorer,
    max_background_percent: f64,
) {
    let mut order: Vec<usize> = (0..set.seqs.len()).collect();
    order.sort_by(|&a, &b| bests[b].partial_cmp(&bests[a]).unwrap());
    let mut logp = 1.0;
    let mut cur_t = 0.0;
    let mut cur_b = 0.0;
    let max_background = scorer.num_background as f64 * max_background_percent;
    let mut threshold = m.threshold;
    for k in 0..order.len().saturating_sub(1) {
        let i = order[k];
        let cur_thresh = bests[i];
        if set.seqs[i].g == 1 {
            cur_t += set.seqs[i].w;
        } else {
            cur_b += set.seqs[i].w;
        }
        if cur_thresh < bests[order[k + 1]] + 0.000001 {
            continue;
        }
        let p = scorer.score(cur_t, cur_b);
        if p < logp {
            logp = p;
            threshold = cur_thresh;
            m.num_target = cur_t;
            m.num_background = cur_b;
        }
        if cur_b > max_background {
            break;
        }
    }
    m.logp = logp;
    m.threshold = threshold - 0.000001;
    m.freq_target = m.num_target / scorer.num_targets as f64;
    m.freq_background = m.num_background / scorer.num_background as f64;
}

pub fn distribution_stats(set: &SeqSet, per_seq: &[SeqSites], length: i32) -> DistStats {
    let half = length / 2;
    let center = |&(p, rev): &(i32, bool)| if rev { p - half } else { p + half };
    let mut avg_t = 0.0f64;
    let mut n_t = 0.0;
    let mut avg_b = 0.0f64;
    let mut n_b = 0.0;
    let mut n_pos = 0.0;
    let mut n_neg = 0.0;
    let mut total_sites = 0.0;
    let mut total_seq_with_sites = 0.0;
    for (s, st) in set.seqs.iter().zip(per_seq) {
        if st.sites.is_empty() {
            continue;
        }
        let w = s.w;
        let mut uniq = 0.0;
        for (j, site) in st.sites.iter().enumerate() {
            let p = center(site);
            if s.g == 1 {
                avg_t += w * p as f64;
                n_t += w;
                if site.1 {
                    n_neg += w;
                } else {
                    n_pos += w;
                }
                let mut good = true;
                for other in &st.sites[j + 1..] {
                    let p2 = center(other);
                    if p - p2 > -half && p - p2 < half {
                        good = false;
                        break;
                    }
                }
                if good {
                    uniq += w;
                }
            } else {
                avg_b += w * p as f64;
                n_b += w;
            }
        }
        if s.g == 1 {
            total_seq_with_sites += w;
            total_sites += uniq;
        }
    }
    if n_t > 0.0 {
        avg_t /= n_t;
    }
    if n_b > 0.0 {
        avg_b /= n_b;
    }
    let mut std_t = 0.0;
    let mut std_b = 0.0;
    n_t = 0.0;
    n_b = 0.0;
    for (s, st) in set.seqs.iter().zip(per_seq) {
        let w = s.w;
        for site in &st.sites {
            let p = center(site) as f64;
            if s.g == 1 {
                let v = w * (p - avg_t);
                std_t += v * v;
                n_t += w;
            } else {
                let v = w * (p - avg_b);
                std_b += v * v;
                n_b += w;
            }
        }
    }
    if n_t > 0.0 {
        std_t /= n_t;
    }
    if n_b > 0.0 {
        std_b /= n_b;
    }
    let strand_log_ratio = if n_neg < 0.00001 && n_pos > 0.00001 {
        10.0
    } else if n_neg > 0.00001 && n_pos < 0.00001 {
        -10.0
    } else if n_neg < 0.00001 && n_pos < 0.00001 {
        0.0
    } else {
        (n_pos / n_neg).ln() / 2.0f64.ln()
    };
    let multiplicity = if total_seq_with_sites > 0.01 {
        total_sites / total_seq_with_sites
    } else {
        1.0
    };
    DistStats {
        avg_target: avg_t,
        std_target: std_t.sqrt(),
        avg_background: avg_b,
        std_background: std_b.sqrt(),
        strand_log_ratio,
        multiplicity,
    }
}

/// `homer2 find`: list every motif instance.
pub fn find_sites(
    set: &SeqSet,
    packed: &Packed,
    motifs: &mut [Motif],
    strand: Strand,
    offset: Option<i32>,
) -> String {
    let chunks: Vec<String> = motifs
        .par_iter_mut()
        .map(|m| {
            m.logxform();
            let sm = ScanMotif::new(m);
            let name = &m.name;
            let len = sm.len;
            let per_seq: Vec<String> = (0..set.seqs.len())
                .into_par_iter()
                .map(|i| {
                    let seq = &set.seqs[i];
                    let off = offset.unwrap_or_else(|| default_offset(seq.s.len()));
                    let mut out = String::new();
                    sm.all_sites(packed, i, seq, strand, |p, rev, score| {
                        let start = if rev { p + 1 - len } else { p };
                        let site: String = seq.s[start..start + len]
                            .iter()
                            .map(|&c| b"ACGTN"[c as usize] as char)
                            .collect();
                        let _ = writeln!(
                            out,
                            "{}\t{}\t{}\t{}\t{}\t{:.6}",
                            seq.name,
                            p as i32 + off,
                            site,
                            name,
                            if rev { '-' } else { '+' },
                            score
                        );
                    });
                    out
                })
                .collect();
            per_seq.concat()
        })
        .collect();
    chunks.concat()
}

/// The enrichment table printed by `homer2 known`.
pub fn enrichment_table(motifs: &[Motif], num_targets: f64, num_background: f64) -> String {
    let mut out = String::new();
    out.push_str("Motif Name\tConsensus\tp-value\tLog p-value\tLog2 enrichment ratio");
    let _ = write!(
        out,
        "\t# target sequences with Motif(total={})",
        num_targets as i32
    );
    out.push_str("\t% of target sequences with Motif");
    let _ = write!(
        out,
        "\t# background sequences with Motif(total={})",
        num_background as i32
    );
    out.push_str("\t% of background sequences with Motif\n");
    for m in motifs {
        let _ = write!(
            out,
            "{}\t{}\t1e{}\t{:.3}",
            m.name,
            m.consensus,
            (m.logp / 2.3026) as i32,
            m.logp
        );
        let tfreq = m.num_target / num_targets;
        let bgfreq = m.num_background / num_background;
        let mut ratio = tfreq;
        if ratio < 1.0 / num_targets {
            ratio = 1.0 / num_targets;
        }
        if bgfreq < 1.0 / num_background {
            ratio /= 1.0 / num_background;
        } else {
            ratio /= bgfreq;
        }
        ratio = ratio.ln() / 2.0f64.ln();
        let _ = write!(out, "\t{:.3}", ratio);
        let _ = write!(out, "\t{}\t{:.2}%", m.num_target as i32, tfreq * 100.0);
        let _ = writeln!(out, "\t{}\t{:.2}%", m.num_background as i32, bgfreq * 100.0);
    }
    out
}

pub fn sort_by_logp(motifs: &mut [Motif]) {
    motifs.sort_by(|a, b| {
        a.logp
            .partial_cmp(&b.logp)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
}

/// Every site of every motif (HOMER's KNOWN_FIND_ALL scan, used by
/// `-siteReduce`). Fills in counts, frequencies and site statistics but not
/// the enrichment p-value, which HOMER leaves as read from the motif file.
pub fn find_all(
    set: &SeqSet,
    packed: &Packed,
    motifs: &mut [Motif],
    strand: Strand,
    offset: Option<i32>,
) -> Vec<Vec<SeqSites>> {
    motifs
        .par_iter_mut()
        .map(|m| {
            m.logxform();
            let sm = ScanMotif::new(m);
            let per_seq: Vec<SeqSites> = (0..set.seqs.len())
                .into_par_iter()
                .map(|i| {
                    let seq = &set.seqs[i];
                    let off = offset.unwrap_or_else(|| default_offset(seq.s.len()));
                    let mut sites = Vec::new();
                    let best = sm.all_sites(packed, i, seq, strand, |p, rev, _| {
                        sites.push((p as i32 + off, rev))
                    });
                    SeqSites { best, sites }
                })
                .collect();
            let mut nt = 0.0;
            let mut nb = 0.0;
            for (s, st) in set.seqs.iter().zip(&per_seq) {
                if !st.sites.is_empty() {
                    if s.g == 1 {
                        nt += s.w;
                    } else {
                        nb += s.w;
                    }
                }
            }
            m.num_target = nt;
            m.num_background = nb;
            if set.num_target > 0.0 {
                m.freq_target = nt / set.num_target;
            }
            if set.num_background > 0.0 {
                m.freq_background = nb / set.num_background;
            }
            m.stats = Some(distribution_stats(set, &per_seq, m.len() as i32));
            per_seq
        })
        .collect()
}

/// Motif::scoreOverlap: the fraction of sites two motifs share, counted the
/// way HOMER counts them (including its running adjustment of the first
/// site's position inside the inner loop).
fn score_overlap(len1: usize, s1: &[SeqSites], len2: usize, s2: &[SeqSites]) -> (f64, f64, f64) {
    let max_len = len1.max(len2);
    let distance = (max_len as f64 * 0.75) as i32;
    let (h1, h2) = ((len1 / 2) as i32, (len2 / 2) as i32);
    let (overlap, total1, total2) = s1
        .par_iter()
        .zip(s2.par_iter())
        .with_min_len(1024)
        .map(|(a, b)| {
            let mut overlap = 0i64;
            if !a.sites.is_empty() && !b.sites.is_empty() {
                for &(pos1, rev1) in &a.sites {
                    let mut p1 = if rev1 { pos1 - h1 } else { pos1 + h1 };
                    for &(pos2, rev2) in &b.sites {
                        let mut p2 = pos2;
                        if rev2 {
                            p1 += h2;
                        } else {
                            p2 -= h2;
                        }
                        if p2 - p1 > -distance && p2 - p1 < distance {
                            overlap += 1;
                        }
                    }
                }
            }
            (overlap, a.sites.len() as i64, b.sites.len() as i64)
        })
        .reduce(|| (0, 0, 0), |x, y| (x.0 + y.0, x.1 + y.1, x.2 + y.2));
    let min_sites = total1.min(total2);
    if min_sites == 0 {
        return (0.0, 0.0, 0.0);
    }
    (
        overlap as f64 / min_sites as f64,
        overlap as f64 / total1 as f64,
        overlap as f64 / total2 as f64,
    )
}

/// KnownMotifs::findOverlappingMotifs: annotate each motif that shares more
/// than `threshold` of its sites with a better-ranked motif. `motifs` must
/// already be sorted by p-value, with `sites` in the same order.
pub fn mark_overlapping(motifs: &mut [Motif], sites: &[Vec<SeqSites>], threshold: f64) {
    let n = motifs.len();
    let mut masked = vec![false; n];
    for i in 0..n {
        if masked[i] {
            continue;
        }
        for j in i + 1..n {
            if masked[j] {
                continue;
            }
            let (score, pct_i, pct_j) =
                score_overlap(motifs[i].len(), &sites[i], motifs[j].len(), &sites[j]);
            if score > threshold {
                masked[j] = true;
                let other = motifs[i].name.clone();
                motifs[j].similar = Some((pct_j, pct_i, other));
            }
        }
    }
}

/// Score of the window starting at `i` (forward) / ending at `i` (reverse),
/// summed in HOMER's order; None if the window holds a non-ACGT base.
#[inline]
fn window_fwd(m: &[[f64; 4]], s: &[u8], i: usize) -> Option<f64> {
    let mut score = 0.0;
    for (j, row) in m.iter().enumerate() {
        let c = s[i + j];
        if c > 3 {
            return None;
        }
        score += row[c as usize];
    }
    Some(score)
}

#[inline]
fn window_rev(m: &[[f64; 4]], s: &[u8], i: usize) -> Option<f64> {
    let mut score = 0.0;
    for (j, row) in m.iter().enumerate() {
        let c = s[i - j];
        if c > 3 {
            return None;
        }
        score += row[3 - c as usize];
    }
    Some(score)
}

/// `homer2 find -mscore`: the best-scoring window of each motif in each
/// sequence, whether or not it reaches the motif's threshold.
pub fn best_scores(
    set: &SeqSet,
    motifs: &mut [Motif],
    strand: Strand,
    offset: Option<i32>,
) -> String {
    let mut out = String::new();
    for m in motifs.iter_mut() {
        m.logxform();
        let len = m.len();
        let mat = &m.m;
        let best: Vec<(f64, Option<(i32, bool)>)> = set
            .seqs
            .par_iter()
            .with_min_len(64)
            .map(|seq| {
                let s = &seq.s;
                let off = offset.unwrap_or_else(|| default_offset(s.len()));
                let mut best = -1e10f64;
                let mut site = None;
                if len > 0 && s.len() >= len {
                    if strand != Strand::Neg {
                        for i in 0..=s.len() - len {
                            if let Some(score) = window_fwd(mat, s, i) {
                                if score > best {
                                    best = score;
                                    site = Some((i as i32 + off, false));
                                }
                            }
                        }
                    }
                    if strand != Strand::Pos {
                        for i in (len - 1..s.len()).rev() {
                            if let Some(score) = window_rev(mat, s, i) {
                                if score > best {
                                    best = score;
                                    site = Some((i as i32 + off, true));
                                }
                            }
                        }
                    }
                }
                (best, site)
            })
            .collect();
        // A sequence with no scorable window repeats the previous sequence's
        // position, as HOMER's reused buffer does.
        let mut last = (0i32, false);
        for (seq, (score, site)) in set.seqs.iter().zip(best) {
            if let Some(s) = site {
                last = s;
            }
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{:.6}",
                seq.name,
                last.0,
                m.consensus,
                m.name,
                if last.1 { '-' } else { '+' },
                score
            );
        }
    }
    out
}

/// `homer2 mask`: replace every site of each motif with N. Motifs are applied
/// one after another, and a masked site hides any later overlapping site, as
/// in HOMER.
pub fn mask_sites(set: &mut SeqSet, motifs: &mut [Motif], strand: Strand) {
    for m in motifs.iter_mut() {
        m.logxform();
        let len = m.len();
        let mat = &m.m;
        let threshold = m.threshold;
        set.seqs.par_iter_mut().with_min_len(64).for_each(|seq| {
            let s = &mut seq.s;
            if len == 0 || s.len() < len {
                return;
            }
            if strand != Strand::Neg {
                for i in 0..=s.len() - len {
                    if let Some(score) = window_fwd(mat, s, i) {
                        if score >= threshold {
                            s[i..i + len].iter_mut().for_each(|c| *c = crate::seq::N);
                        }
                    }
                }
            }
            if strand != Strand::Pos {
                for i in (len - 1..s.len()).rev() {
                    if let Some(score) = window_rev(mat, s, i) {
                        if score >= threshold {
                            s[i + 1 - len..=i]
                                .iter_mut()
                                .for_each(|c| *c = crate::seq::N);
                        }
                    }
                }
            }
        });
    }
}
