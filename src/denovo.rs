//! De novo motif discovery (the equivalent of `homer2 denovo`).
//!
//! The algorithm follows HOMER step for step so that results are identical:
//!
//! 1. Every oligo of the requested length is tallied into a table with its
//!    weighted target and background counts.
//! 2. Global phase: each oligo is scored for enrichment allowing 0, 1, 2...
//!    mismatches; the best become seeds.
//! 3. Local phase: a seed is turned into a probability matrix and refined by
//!    trying matrices built from progressively more degenerate sets of
//!    oligos, keeping whichever is most enriched.
//! 4. The finished motif's sites are masked out of the sequences, the oligos
//!    they covered are subtracted from the table, and the seeds are re-ranked.
//!
//! Floating point sums are accumulated in HOMER's order throughout.

use crate::known::{self, SeqSites};
use crate::motif::Motif;
use crate::scan::{Packed, ScanMotif};
use crate::seq::{Seq, SeqSet, Strand, N};
use crate::stats::{Scorer, Scoring};
use rayon::prelude::*;

const FLOAT_EPS: f64 = 1e-10;
const MISMATCH_PVALUE_MINIMUM: f64 = -1.3863;
const MAX_SEED_OLIGOS_FRACTION: f64 = 0.10;
const MAX_SEED_OLIGOS_TOTAL: f64 = 1e5;
const SEED_MINIMUM_LOGP: f64 = -10.0;
const INITIAL_DEGENERACY: f64 = 0.1;
const MAX_OPT_ITERATIONS: usize = 10;
const MAX_HIT_RATE: f64 = 0.005;
const MAX_LEN: usize = 32;

pub struct Params {
    pub len: usize,
    pub mismatches: i32,
    pub strand: Strand,
    pub scoring: Scoring,
    /// Number of motifs to find (-S).
    pub num_motifs: usize,
    /// Trial matrices per optimization round (-T).
    pub trials: usize,
    /// -minlp
    pub min_seed_logp: f64,
    /// -e (negative: choose from the motif length)
    pub max_expected_per_bp: f64,
    pub max_background_percent: f64,
    /// HOMER rounds the number of trial matrices to a multiple of the CPU
    /// count, so results depend on -p; we follow it.
    pub cpus: usize,
    pub quiet: bool,
}

impl Params {
    pub fn new(len: usize) -> Self {
        Params {
            len,
            mismatches: 2,
            strand: Strand::Both,
            scoring: Scoring::Binomial,
            num_motifs: 25,
            trials: 10,
            min_seed_logp: SEED_MINIMUM_LOGP,
            max_expected_per_bp: -1.0,
            max_background_percent: known::MAX_BACKGROUND_PERCENT,
            cpus: 1,
            quiet: false,
        }
    }
}

/// Oligo table: a 4-ary prefix tree laid out exactly as HOMER builds it
/// (leaves sit at the depth where an oligo becomes unique).
struct Oligos {
    len: usize,
    /// Count an oligo and its reverse complement together.
    rv: bool,
    seqs: Vec<u8>,
    nt: Vec<f64>,
    nb: Vec<f64>,
    logp: Vec<f32>,
    /// Node = 4 consecutive slots. >0: child node offset, <0: -(oligo+1), 0: empty.
    tree: Vec<i32>,
    num_tree: usize,
}

#[derive(Clone, Copy)]
struct Hit {
    o: u32,
    score: f64,
    rev: bool,
}

impl Oligos {
    fn new(len: usize, rv: bool) -> Self {
        Oligos { len, rv, seqs: Vec::new(), nt: Vec::new(), nb: Vec::new(), logp: Vec::new(), tree: Vec::new(), num_tree: 0 }
    }

    fn count(&self) -> usize {
        self.nt.len()
    }

    #[inline]
    fn oseq(&self, o: usize) -> &[u8] {
        &self.seqs[o * self.len..(o + 1) * self.len]
    }

    fn find_fwd(&self, q: &[u8]) -> Option<usize> {
        if self.num_tree == 0 {
            return None;
        }
        let mut node = 0usize;
        for &c in q {
            let v = self.tree[node + c as usize];
            if v == 0 {
                return None;
            }
            if v < 0 {
                let o = (-v - 1) as usize;
                return if self.oseq(o) == q { Some(o) } else { None };
            }
            node = v as usize;
        }
        None
    }

    /// Exact lookup of an oligo in either orientation.
    fn find(&self, q: &[u8]) -> Option<usize> {
        if let Some(o) = self.find_fwd(q) {
            return Some(o);
        }
        if self.rv {
            let mut rc = [0u8; MAX_LEN];
            for (i, &c) in q.iter().rev().enumerate() {
                rc[i] = 3 - c;
            }
            return self.find_fwd(&rc[..self.len]);
        }
        None
    }

    fn alloc_node(&mut self) {
        self.num_tree += 4;
        if self.tree.len() < self.num_tree {
            self.tree.resize(self.num_tree, 0);
        }
    }

    /// OligoArray::addOligo
    fn add(&mut self, q: &[u8], vt: f64, vb: f64) {
        if let Some(o) = self.find(q) {
            self.nt[o] += vt;
            self.nb[o] += vb;
            return;
        }
        let len = self.len;
        let mut index: i32 = 0;
        let mut last = 0usize;
        let mut same = 0usize;
        let mut known: i32 = 0;
        for i in 0..len {
            if index as usize == self.num_tree {
                self.alloc_node();
            }
            last = index as usize + q[i] as usize;
            index = self.tree[last];
            if index < 0 && i < len - 1 {
                same = 1;
                let other = self.oseq((-index - 1) as usize);
                for j in i + 1..len {
                    if q[j] == other[j] {
                        same += 1;
                    } else {
                        break;
                    }
                }
                known = -index;
                index = 0;
            }
            if index == 0 {
                if i < len - 1 && same > 0 {
                    self.tree[last] = self.num_tree as i32;
                    index = self.num_tree as i32;
                    same -= 1;
                } else {
                    break;
                }
            }
        }
        let o = self.nt.len();
        self.seqs.extend_from_slice(q);
        self.nt.push(vt);
        self.nb.push(vb);
        self.logp.push(0.0);
        self.tree[last] = -(o as i32 + 1);
        if known != 0 {
            // push the displaced oligo down to its new leaf
            let ko = (known - 1) as usize;
            let mut index = 0usize;
            let mut last = 0usize;
            for i in 0..len {
                last = index + self.seqs[ko * len + i] as usize;
                let v = self.tree[last];
                if v <= 0 {
                    break;
                }
                index = v as usize;
            }
            self.tree[last] = -known;
        }
    }

    fn finish(&mut self) {
        self.tree.resize(self.num_tree + 4, 0);
        self.seqs.shrink_to_fit();
    }

    /// OligoArray::searchOligo (keep mode): summed counts of every oligo
    /// within `max_mis` mismatches of `q` in either orientation, visited in
    /// tree order.
    fn search_sum(&self, q: &[u8], max_mis: i32) -> (f64, f64) {
        let len = self.len;
        let rv = self.rv;
        let mut idx = [0usize; MAX_LEN];
        let mut alpha = [0u8; MAX_LEN];
        let mut fm = [0i32; MAX_LEN];
        let mut rm = [0i32; MAX_LEN];
        let mut vt = 0.0;
        let mut vb = 0.0;
        let mut sp: isize = 0;
        while sp >= 0 {
            let s = sp as usize;
            let a = alpha[s];
            if a >= 4 {
                sp -= 1;
                continue;
            }
            alpha[s] += 1;
            let mut f = fm[s];
            let mut r = rm[s];
            if rv && 3 - a != q[len - 1 - s] {
                r += 1;
            }
            if a != q[s] {
                f += 1;
            }
            if f > max_mis && (!rv || r > max_mis) {
                continue;
            }
            let v = self.tree[idx[s] + a as usize];
            if v < 0 {
                let o = (-v - 1) as usize;
                let other = self.oseq(o);
                for i in s + 1..len {
                    if q[i] != other[i] {
                        f += 1;
                        if f > max_mis {
                            break;
                        }
                    }
                }
                if rv {
                    for i in s + 1..len {
                        if 3 - q[len - 1 - i] != other[i] {
                            r += 1;
                            if r > max_mis {
                                break;
                            }
                        }
                    }
                }
                if f <= max_mis || (rv && r <= max_mis) {
                    vt += self.nt[o];
                    vb += self.nb[o];
                }
            } else if v > 0 {
                alpha[s + 1] = 0;
                idx[s + 1] = v as usize;
                fm[s + 1] = f;
                rm[s + 1] = r;
                sp += 1;
            }
        }
        (vt, vb)
    }

    /// OligoArray::searchOligo with OLIGO_SEARCH_REMOVE and no mismatches.
    ///
    /// When a node empties, HOMER means to unlink it from its parent but
    /// clears the slot *after* the one it descended through (the parent's
    /// cursor has already advanced). That can drop an unrelated subtree, and
    /// it changes which motifs come out, so it is reproduced here.
    fn remove(&mut self, q: &[u8]) {
        let len = self.len;
        let rv = self.rv;
        let mut idx = [0usize; MAX_LEN];
        let mut alpha = [0u8; MAX_LEN];
        let mut fm = [0i32; MAX_LEN];
        let mut rm = [0i32; MAX_LEN];
        let mut sp: isize = 0;
        while sp >= 0 {
            let s = sp as usize;
            let a = alpha[s];
            if a >= 4 {
                let node = idx[s];
                if s > 0 && self.tree[node..node + 4].iter().all(|&v| v == 0) {
                    self.tree[idx[s - 1] + alpha[s - 1] as usize] = 0;
                }
                sp -= 1;
                continue;
            }
            alpha[s] += 1;
            let mut f = fm[s];
            let mut r = rm[s];
            if rv && 3 - a != q[len - 1 - s] {
                r += 1;
            }
            if a != q[s] {
                f += 1;
            }
            if f > 0 && (!rv || r > 0) {
                continue;
            }
            let slot = idx[s] + a as usize;
            let v = self.tree[slot];
            if v < 0 {
                let other = self.oseq((-v - 1) as usize);
                for i in s + 1..len {
                    if q[i] != other[i] {
                        f += 1;
                        break;
                    }
                }
                if rv {
                    for i in s + 1..len {
                        if 3 - q[len - 1 - i] != other[i] {
                            r += 1;
                            break;
                        }
                    }
                }
                if f <= 0 || (rv && r <= 0) {
                    self.tree[slot] = 0;
                }
            } else if v > 0 {
                alpha[s + 1] = 0;
                idx[s + 1] = v as usize;
                fm[s + 1] = f;
                rm[s + 1] = r;
                sp += 1;
            }
        }
    }

    /// OligoArray::adjustOligoInstances (normWeight is always 1 here).
    fn adjust(&mut self, q: &[u8], vt: f64, vb: f64) {
        let Some(o) = self.find(q) else { return };
        self.nt[o] += vt;
        self.nb[o] += vb;
        let mut remove = true;
        if self.nt[o] < FLOAT_EPS {
            self.nt[o] = 0.0;
        } else {
            remove = false;
        }
        if self.nb[o] < FLOAT_EPS {
            self.nb[o] = 0.0;
        } else {
            remove = false;
        }
        if remove {
            self.remove(q);
        }
    }

    /// OligoArray::scoreOligosWithMotif: score oligos against a log-odds
    /// matrix in the better orientation, skipping branches of the tree that
    /// cannot reach `min_score`.
    fn score_with_motif(&self, w: &Work) -> Vec<Hit> {
        let len = self.len;
        let rv = self.rv;
        let m = &w.motif.m;
        let min_score = w.min_score;
        let mut out = Vec::new();
        let mut idx = [0usize; MAX_LEN];
        let mut alpha = [0u8; MAX_LEN];
        let mut fs = [0f64; MAX_LEN];
        let mut rs = [0f64; MAX_LEN];
        let mut sp: isize = 0;
        while sp >= 0 {
            let s = sp as usize;
            let a = alpha[s] as usize;
            if a >= 4 {
                sp -= 1;
                continue;
            }
            alpha[s] += 1;
            let rpos = len - 1 - s;
            let mut f = fs[s] + m[s][a];
            let mut r = rs[s] + m[rpos][3 - a];
            if s < len - 1
                && f + w.fwd_max[s + 1] < min_score
                && (!rv || r + w.rv_max[rpos - 1] < min_score)
            {
                continue;
            }
            let v = self.tree[idx[s] + a];
            if v < 0 {
                let o = (-v - 1) as usize;
                let seq = self.oseq(o);
                for i in s + 1..len {
                    let bp = seq[i] as usize;
                    f += m[i][bp];
                    r += m[len - 1 - i][3 - bp];
                }
                let (score, rev) = if f < r && rv { (r, true) } else { (f, false) };
                out.push(Hit { o: o as u32, score, rev });
            } else if v > 0 {
                alpha[s + 1] = 0;
                idx[s + 1] = v as usize;
                fs[s + 1] = f;
                rs[s + 1] = r;
                sp += 1;
            }
        }
        out
    }
}

/// EnrichmentScorer with SCORER_APPROXIMATE_ZOOPS: oligo occurrence counts
/// are converted to an expected number of distinct sequences before scoring.
struct ZoopsScorer {
    base: Scorer,
    tz: Vec<f64>,
    bz: Vec<f64>,
}

impl ZoopsScorer {
    fn new(method: Scoring, num_t: f64, num_b: f64) -> Self {
        let max = ((5.0 * (num_t + num_b)) as usize).max(2);
        let mut tz = vec![0.0; max];
        let mut bz = vec![0.0; max];
        tz[1] = 1.0;
        bz[1] = 1.0;
        for i in 2..max {
            tz[i] = tz[i - 1] + (num_t - tz[i - 1]) / num_t;
            bz[i] = bz[i - 1] + (num_b - bz[i - 1]) / num_b;
        }
        ZoopsScorer { base: Scorer::new(method, num_t, num_b), tz, bz }
    }

    #[inline]
    fn clamp(&self, v: u32) -> usize {
        (v as usize).min(self.tz.len() - 1)
    }

    fn score(&self, pv: f64, nv: f64) -> f64 {
        let t = self.tz[self.clamp(pv as u32)] as u32;
        let b = self.bz[self.clamp(nv as u32)] as u32;
        self.base.score(t as f64, b as f64)
    }

    fn approx_target(&self, v: f64) -> f64 {
        let i = if v >= self.tz.len() as f64 { self.tz.len() - 1 } else { v as usize };
        self.tz[i]
    }

    fn approx_background(&self, v: f64) -> f64 {
        let i = if v >= self.bz.len() as f64 { self.bz.len() - 1 } else { v as usize };
        self.bz[i]
    }
}

/// A motif being optimized.
#[derive(Clone)]
struct Work {
    motif: Motif,
    min_score: f64,
    fwd_max: Vec<f64>,
    rv_max: Vec<f64>,
    bad: bool,
}

impl Work {
    fn new(m: Vec<[f64; 4]>) -> Self {
        let len = m.len();
        Work {
            motif: Motif {
                name: String::new(),
                consensus: String::new(),
                threshold: 0.0,
                logp: 0.0,
                m,
                log_flag: false,
                num_target: 0.0,
                num_background: 0.0,
                freq_target: 0.0,
                freq_background: 0.0,
                stats: None,
                similar: None,
            },
            min_score: 0.0,
            fwd_max: vec![0.0; len],
            rv_max: vec![0.0; len],
            bad: false,
        }
    }

    /// Motif::normalize
    fn normalize(&mut self) {
        self.motif.just_normalize();
        self.motif.logxform();
        self.motif.expxform();
    }

    /// Motif::setMinimumScore: estimate the score that a fraction `percent`
    /// of random oligos would reach, and the best score still attainable
    /// from each position.
    fn set_minimum_score(&mut self, percent: f64) {
        self.motif.logxform();
        let m = &self.motif.m;
        let len = m.len();
        let psize = (1.0 / percent).ceil() as usize;
        if psize < 2 {
            self.min_score = -1e60;
            return;
        }
        for i in 0..len {
            let mut max = 0.0;
            for j in 0..4 {
                if m[i][j] > max {
                    max = m[i][j];
                }
            }
            self.rv_max[i] = max;
        }
        self.fwd_max[len - 1] = self.rv_max[len - 1];
        for i in (0..len - 1).rev() {
            self.fwd_max[i] = self.fwd_max[i + 1] + self.rv_max[i];
        }
        for i in 1..len {
            self.rv_max[i] += self.rv_max[i - 1];
        }
        let mut last = vec![0.0f64; psize];
        let mut cur = vec![0.0f64; psize * 4];
        for row in m.iter() {
            for j in 0..psize {
                for k in 0..4 {
                    cur[j * 4 + k] = row[k] + last[j];
                }
            }
            cur.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            for j in 0..psize {
                let mut sum = 0.0;
                for k in 0..4 {
                    sum += cur[j * 4 + k];
                }
                last[j] = sum / 4.0;
            }
        }
        self.min_score = last[psize - 2];
    }
}

struct DeNovo<'a> {
    p: &'a Params,
    trials: usize,
    max_expected: f64,
    oligos: Oligos,
    scorer: ZoopsScorer,
    num_targets: f64,
    num_background: f64,
    /// Per-oligo best enrichment over the mismatch rounds.
    value: Vec<f64>,
    skip: Vec<bool>,
    active: Vec<Option<u32>>,
}

impl DeNovo<'_> {
    /// OligoArray::initializeOligoPvalues
    fn init_pvalues(&mut self) {
        let scorer = &self.scorer;
        let (nt, nb) = (&self.oligos.nt, &self.oligos.nb);
        self.oligos.logp = (0..nt.len()).into_par_iter().map(|o| scorer.score(nt[o], nb[o]) as f32).collect();
        self.value.iter_mut().for_each(|v| *v = 1.0);
        self.skip.iter_mut().for_each(|v| *v = false);
    }

    /// DeNovoMotifs::findMisMatchEnrichment
    fn mismatch_enrichment(&mut self, verbose: bool) {
        let max_mis = self.p.mismatches;
        if verbose {
            eprintln!("\n\tGlobal Optimization Phase: Looking for enriched oligos with up to {} mismatches...", max_mis);
        }
        for j in 0..=max_mis {
            if verbose {
                eprintln!("\n\tScreening oligos {} (allowing {} mismatches):", self.oligos.count(), j);
            }
            let oligos = &self.oligos;
            let scorer = &self.scorer;
            let value = &self.value;
            let skip = &self.skip;
            // (value, skip, checked)
            let res: Vec<(f64, bool, bool)> = self
                .active
                .par_iter()
                .with_min_len(16)
                .map(|a| {
                    let o = a.unwrap() as usize;
                    let mut vt = oligos.nt[o];
                    let mut vb = oligos.nb[o];
                    let mut val = value[o];
                    if skip[o] {
                        return (val, true, false);
                    }
                    if vt < 0.01 {
                        return (val, true, false);
                    }
                    if j > 0 {
                        (vt, vb) = oligos.search_sum(oligos.oseq(o), j);
                    }
                    let logp = scorer.score(vt, vb);
                    let mut sk = false;
                    if val > logp {
                        val = logp;
                    } else if j >= 1 && vt + vb > 1.0 {
                        sk = true;
                    }
                    if j >= 1 && val > MISMATCH_PVALUE_MINIMUM && vt + vb > 1.0 {
                        sk = true;
                    }
                    (val, sk, true)
                })
                .collect();
            let mut checked = 0usize;
            for (a, (val, sk, ck)) in self.active.iter().zip(res) {
                let o = a.unwrap() as usize;
                self.value[o] = val;
                self.skip[o] = sk;
                checked += ck as usize;
            }
            if verbose {
                let n = self.active.len().max(1);
                eprintln!(
                    "\t\t{:.2}% skipped, {:.2}% checked ({} of {})",
                    100.0 * (n - checked) as f64 / n as f64,
                    100.0 * checked as f64 / n as f64,
                    checked,
                    self.active.len()
                );
            }
        }
        let value = &self.value;
        self.active.sort_by(|a, b| {
            value[a.unwrap() as usize]
                .partial_cmp(&value[b.unwrap() as usize])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    }

    /// DeNovoMotifs::optimizeMotifThreshold: rank oligos by motif score and
    /// find the score cutoff with the best enrichment. Returns the ranked
    /// oligos.
    fn optimize_threshold(&self, w: &mut Work) -> Vec<Hit> {
        w.set_minimum_score(self.max_expected);
        let mut hits = self.oligos.score_with_motif(w);
        hits.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap_or(std::cmp::Ordering::Equal));
        if hits.is_empty() {
            w.bad = true;
            return hits;
        }
        let (nt, nb) = (&self.oligos.nt, &self.oligos.nb);
        let mut best_threshold = 0.0;
        let mut best_score = 0.0;
        let mut best_t = 0.0;
        let mut best_b = 0.0;
        let mut cur_t = 0.0;
        let mut cur_b = 0.0;
        let max_background = self.p.max_background_percent * self.num_background;
        let best_possible = hits[0].score;
        let lowest_possible = hits[hits.len() - 1].score;
        for i in 0..hits.len() {
            let o = hits[i].o as usize;
            cur_t += nt[o];
            cur_b += nb[o];
            let cur_threshold = hits[i].score;
            if i + 1 < hits.len() && cur_threshold - hits[i + 1].score < FLOAT_EPS {
                continue;
            }
            let logp = self.scorer.score(cur_t, cur_b);
            if logp < best_score {
                best_score = logp;
                best_threshold = cur_threshold;
                best_t = cur_t;
                best_b = cur_b;
            }
            if cur_threshold < w.min_score {
                break;
            }
            if logp > best_score / 3.0 && cur_t > self.num_targets {
                break;
            }
            if cur_b > max_background {
                break;
            }
        }
        let degfrac = (best_possible - best_threshold) / (best_possible - lowest_possible + 0.01);
        if degfrac > 0.9 && !self.p.quiet {
            eprintln!("Optimal threshold is low - motif appears very degenerate!!!");
        }
        let m = &mut w.motif;
        m.threshold = best_threshold - 0.000001;
        m.logp = best_score;
        m.num_target = best_t;
        m.num_background = best_b;
        m.freq_target = self.scorer.approx_target(best_t) / self.num_targets;
        m.freq_background = self.scorer.approx_background(best_b) / self.num_background;
        hits
    }

    /// DeNovoMotifs::optimizeMotifMatrix: one round of refinement.
    fn optimize_matrix(&self, w: &mut Work) {
        let hits = self.optimize_threshold(w);
        if w.bad {
            return;
        }
        let len = self.p.len;
        let og_t = w.motif.num_target;
        let og_b = w.motif.num_background;
        let og_logp = w.motif.logp;
        let mut matrix = Work::new(vec![[0.0; 4]; len]);
        let half = (((self.trials + 1) as f64 / 2.0) as i32).max(1) as f64;
        let top = hits[0].score;
        let mut inc = (top - w.motif.threshold) / half;
        if inc < top / (2.0 * half) {
            inc = top / (2.0 * half);
        }
        let mut next_threshold = top - inc;
        let mut trials: Vec<Work> = Vec::new();
        let o = &self.oligos;
        for i in 0..hits.len() {
            let h = hits[i];
            let oi = h.o as usize;
            let nlogp = self.scorer.score(og_t + o.nt[oi], og_b + o.nb[oi]);
            let value = if nlogp - og_logp > 0.0 { 0.0 } else { o.logp[oi] as f64 };
            let seq = o.oseq(oi);
            for p in 0..len {
                let b = if h.rev { 3 - seq[len - 1 - p] } else { seq[p] } as usize;
                matrix.motif.m[p][b] += -value;
            }
            if i + 1 < hits.len() && h.score - hits[i + 1].score < FLOAT_EPS {
                continue;
            }
            if h.score < next_threshold {
                // HOMER normalizes (and rounds) the running matrix itself
                // each time it takes a snapshot.
                matrix.motif.expxform();
                let mut t = matrix.clone();
                t.normalize();
                trials.push(t);
                next_threshold -= inc;
                if trials.len() >= self.trials {
                    break;
                }
            }
        }
        trials.par_iter_mut().for_each(|t| {
            t.normalize();
            self.optimize_threshold(t);
        });
        let mut best: Option<usize> = None;
        let mut best_score = w.motif.logp;
        for (i, t) in trials.iter().enumerate() {
            if t.motif.logp < best_score {
                best = Some(i);
                best_score = t.motif.logp;
            }
        }
        if let Some(i) = best {
            *w = trials.swap_remove(i);
        }
    }
}

fn round_line(m: &Motif) -> String {
    format!(
        "{:.2} {} T:{:.1}({:.2}%),B:{:.1}({:.2}%),P:1e{}",
        m.logp,
        m.consensus,
        m.num_target,
        m.freq_target * 100.0,
        m.num_background,
        m.freq_background * 100.0,
        (m.logp / 2.3026) as i32
    )
}

/// Find motifs de novo. `set` must hold targets (group 1) and background
/// (group 0) in HOMER's internal order.
pub fn run(set: &SeqSet, p: &Params) -> Vec<Motif> {
    let len = p.len;
    assert!(len >= 2 && len <= MAX_LEN, "motif length must be between 2 and {}", MAX_LEN);
    let quiet = p.quiet;
    let cpus = p.cpus.max(1);
    let mut trials = p.trials;
    if cpus > 1 {
        let per = ((trials as f64 / cpus as f64 + 0.5) as usize).max(1);
        trials = per * cpus;
        if trials != p.trials && !quiet {
            eprintln!("\tNumber of Trial motifs (-T) set to {} (from {}) to work well with {} CPUs", trials, p.trials, cpus);
        }
    }
    let mut max_expected = p.max_expected_per_bp;
    if max_expected < 0.0 {
        max_expected = match len {
            10 => MAX_HIT_RATE * 2.0,
            9 => MAX_HIT_RATE * 4.0,
            l if l < 9 => MAX_HIT_RATE * 8.0,
            _ => MAX_HIT_RATE,
        };
    }

    // ---- oligo table (DeNovoMotifs::readSequence2Tree) ----
    if !quiet {
        eprintln!("\tScanning input files...");
    }
    let total_len: i64 = set.seqs.iter().map(|s| s.s.len() as i64).sum();
    if set.seqs.is_empty() || total_len < len as i64 {
        eprintln!("!!! Something is wrong... are you sure you chose the right length for motif finding?");
        return Vec::new();
    }
    let avg_len = (total_len / set.seqs.len() as i64) as f64;
    let mut oligos = Oligos::new(len, p.strand == Strand::Both);
    let mut num_targets = 0.0;
    let mut num_background = 0.0;
    let mut total_target_oligos = 0.0;
    let mut total_background_oligos = 0.0;
    let mut total_oligos = 0u64;
    let mut buf: Vec<u8> = Vec::new();
    for seq in set.seqs.iter().rev() {
        let s: &[u8] = if p.strand == Strand::Neg {
            buf.clear();
            buf.extend(seq.s.iter().rev().map(|&c| if c == N { N } else { 3 - c }));
            &buf
        } else {
            &seq.s
        };
        if s.len() < len {
            continue;
        }
        let mut pv = if seq.g == 1 { seq.w } else { 0.0 };
        let mut nv = if seq.g == 0 { seq.w } else { 0.0 };
        let good_at = |i: usize| !s[i..i + len].contains(&N);
        let mut good = 0.0;
        for i in 0..=s.len() - len {
            if good_at(i) {
                good += 1.0;
            }
        }
        if good < 1.0 {
            continue;
        }
        num_targets += pv;
        num_background += nv;
        if good > avg_len {
            pv *= avg_len / good;
            nv *= avg_len / good;
        }
        for i in 0..=s.len() - len {
            if good_at(i) {
                let before = oligos.count();
                oligos.add(&s[i..i + len], pv, nv);
                total_oligos += (oligos.count() - before) as u64;
                total_target_oligos += pv;
                total_background_oligos += nv;
            }
        }
    }
    oligos.finish();
    if !quiet {
        eprintln!("\tTotal number of Oligos: {}", total_oligos);
    }
    if num_targets < 0.1 || num_background < 0.1 {
        eprintln!("!!! Something is wrong - either no target sequences or no background sequences!!!");
        return Vec::new();
    }
    let oligo_per_seq_target = total_target_oligos / num_targets;
    let new_background = total_background_oligos / oligo_per_seq_target;
    if !quiet {
        eprintln!("\tAutoadjustment for sequence coverage in background: {:.2}x", new_background / num_background);
    }
    num_background = new_background;

    let n = oligos.count();
    let mut d = DeNovo {
        p,
        trials,
        max_expected,
        scorer: ZoopsScorer::new(p.scoring, num_targets, num_background),
        oligos,
        num_targets,
        num_background,
        value: vec![1.0; n],
        skip: vec![false; n],
        active: (0..n as u32).map(Some).collect(),
    };
    d.init_pvalues();
    d.mismatch_enrichment(!quiet);

    // ---- full sequences for masking (DeNovoMotifs::loadFullSequences) ----
    let mut full = SeqSet {
        seqs: set.seqs.iter().map(|s| Seq { name: String::new(), s: s.s.clone(), g: s.g, w: s.w }).collect(),
        num_target: set.num_target,
        num_background: set.num_background,
    };
    let full_scorer = Scorer::new(p.scoring, full.num_target, full.num_background);
    let mut packed = Packed::new(&full.seqs);

    // ---- DeNovoMotifs::optimizeSeeds2Motifs ----
    let max_active = (n as f64 * MAX_SEED_OLIGOS_FRACTION) as usize;
    if d.active.len() as f64 > n as f64 * MAX_SEED_OLIGOS_FRACTION {
        d.active.truncate(max_active);
    }
    if d.active.len() as f64 > MAX_SEED_OLIGOS_TOTAL {
        d.active.truncate(MAX_SEED_OLIGOS_TOTAL as usize);
    }
    let mut min_seed_logp = p.min_seed_logp;
    if min_seed_logp > SEED_MINIMUM_LOGP - 0.01 && min_seed_logp < SEED_MINIMUM_LOGP + 0.01 {
        min_seed_logp = SEED_MINIMUM_LOGP + (4.0 - num_targets.ln() / 10.0f64.ln());
    }

    let mut motifs: Vec<Motif> = Vec::new();
    let mut seed_index = 0usize;
    if !quiet {
        eprintln!("\n\tLocal Optimization Phase:");
    }
    while motifs.len() < p.num_motifs {
        if seed_index >= d.active.len() {
            break;
        }
        let seed = d.active[seed_index].unwrap() as usize;
        let seed_logp = d.value[seed];
        if motifs.len() > 4 && seed_logp > min_seed_logp {
            if !quiet {
                eprintln!(
                    "\tRemaining seeds don't look promising (After initial 5 motifs, logp {:.3} > {:.3})",
                    seed_logp, min_seed_logp
                );
            }
            break;
        }
        d.active[seed_index] = None;
        seed_index += 1;
        let seed_seq: Vec<u8> = d.oligos.oseq(seed).to_vec();
        if !quiet {
            let text: String = seed_seq.iter().map(|&c| b"ACGT"[c as usize] as char).collect();
            eprintln!("\t{} of {} Initial Sequence: {}... ({:.3})", motifs.len() + 1, p.num_motifs, text, seed_logp);
        }
        let mut w = Work::new(
            seed_seq
                .iter()
                .map(|&c| {
                    let mut row = [INITIAL_DEGENERACY; 4];
                    row[c as usize] = 1.0 - INITIAL_DEGENERACY * 3.0;
                    row
                })
                .collect(),
        );
        w.motif.compute_consensus();

        let mut cur_logp = 0.0;
        for j in 0..MAX_OPT_ITERATIONS {
            d.optimize_matrix(&mut w);
            if w.bad {
                if !quiet {
                    eprintln!("\t\t!! Motif no longer valid - masked out of existance...");
                }
                break;
            }
            w.motif.compute_consensus();
            if !quiet {
                eprintln!("\t\tRound {}: {}", j + 1, round_line(&w.motif));
            }
            if cur_logp - FLOAT_EPS < w.motif.logp {
                break;
            }
            cur_logp = w.motif.logp;
        }
        if w.bad {
            motifs.push(w.motif);
            continue;
        }
        let mut m = w.motif;

        // SequenceArray::optimizeMotifThreshold: re-fit the cutoff on whole
        // sequences (true zero-or-one-occurrence counting).
        m.logxform();
        m.num_target = 0.0;
        m.num_background = 0.0;
        {
            let sm = ScanMotif::new(&m);
            let bests: Vec<f64> = (0..full.seqs.len())
                .into_par_iter()
                .with_min_len(64)
                .map(|i| sm.all_sites(&packed, i, &full.seqs[i], p.strand, |_, _, _| {}))
                .collect();
            known::optimize_threshold(&full, &bests, &mut m, &full_scorer, known::MAX_BACKGROUND_PERCENT);
        }
        m.compute_consensus();
        if !quiet {
            eprintln!("\t\t=Final=: {}", round_line(&m));
            eprintln!("\t\tPerforming exhaustive masking of motif...");
        }

        // SequenceArray::maskMotifFromOligoArray
        m.logxform();
        let sm = ScanMotif::new(&m);
        let per_seq: Vec<SeqSites> = (0..full.seqs.len())
            .into_par_iter()
            .with_min_len(64)
            .map(|i| {
                let mut sites = Vec::new();
                let best = sm.all_sites(&packed, i, &full.seqs[i], p.strand, |pos, rev, _| sites.push((pos as i32, rev)));
                SeqSites { best, sites }
            })
            .collect();
        let mlen = len as i32;
        let mut mask: Vec<bool> = Vec::new();
        let mut touched: Vec<usize> = Vec::new();
        for (seq, st) in full.seqs.iter_mut().zip(&per_seq) {
            if st.sites.is_empty() {
                continue;
            }
            let slen = seq.s.len() as i32;
            if mask.len() < seq.s.len() {
                mask.resize(seq.s.len(), false);
            }
            let (tv, bv) = if seq.g != 0 { (-seq.w, 0.0) } else { (0.0, -seq.w) };
            for &(sp, rev) in &st.sites {
                let start = if rev { sp - mlen + 1 } else { sp };
                for k in -mlen + 1..mlen {
                    let pos = start + k;
                    if pos < 0 {
                        continue;
                    }
                    if pos > slen - mlen {
                        break;
                    }
                    let pu = pos as usize;
                    if mask[pu] {
                        continue;
                    }
                    let window = &seq.s[pu..pu + len];
                    if !window.contains(&N) {
                        d.oligos.adjust(window, tv, bv);
                    }
                    mask[pu] = true;
                    touched.push(pu);
                }
            }
            for &(sp, rev) in &st.sites {
                let start = if rev { sp - mlen + 1 } else { sp } as usize;
                for c in &mut seq.s[start..start + len] {
                    *c = N;
                }
            }
            for &pu in &touched {
                mask[pu] = false;
            }
            touched.clear();
        }
        m.stats = Some(known::distribution_stats(&full, &per_seq, mlen));
        packed = Packed::new(&full.seqs);
        motifs.push(m);

        // re-rank the remaining seeds against the masked oligo table
        if !quiet {
            eprintln!("\t\tReprioritizing potential motifs...");
        }
        let mut i = 0;
        while i < d.active.len() {
            if d.active[i].is_none() {
                let last = d.active.len() - 1;
                d.active.swap(i, last);
                d.active.pop();
                i += 1;
            } else {
                break;
            }
        }
        d.init_pvalues();
        d.mismatch_enrichment(false);
        seed_index = 0;
    }
    drop(d);

    // ---- final statistics on the unmasked sequences ----
    if !quiet {
        eprintln!("\n\tFinalizing Enrichment Statistics (new in v3.4)");
    }
    let packed = Packed::new(&set.seqs);
    let scorer = Scorer::new(p.scoring, set.num_target, set.num_background);
    known::enrichment(set, &packed, &mut motifs, p.strand, &scorer);
    known::sort_by_logp(&mut motifs);
    for (i, m) in motifs.iter_mut().enumerate() {
        m.compute_consensus();
        m.name = format!("{}-{}", i + 1, m.consensus);
    }
    motifs
}
