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
use crate::seq::{N, Seq, SeqSet, Strand};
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
    /// -olen: normalize 1..=olen-mer content of the oligo table (0 = off).
    pub olen: usize,
    /// -omax
    pub omax: usize,
    /// -oout
    pub oout: Option<String>,
    /// -quickMask: after each motif remove its oligos from the table instead
    /// of masking its sites in the sequences.
    pub quick_mask: bool,
    /// -nozoops clears this: skip re-fitting thresholds on whole sequences
    /// at the end (only matters with -quickMask).
    pub final_zoops: bool,
    /// -blen (negative: choose from the motif length)
    pub blen: i32,
    /// -opt: refine these motifs (resized to `len`) instead of searching
    /// for seeds.
    pub optimize_given: Option<Vec<Motif>>,
    /// -oligos: write every oligo's enrichment after the global phase.
    pub oligos_out: Option<String>,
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
            olen: 0,
            omax: 160,
            oout: None,
            quick_mask: false,
            final_zoops: true,
            blen: -1,
            optimize_given: None,
            oligos_out: None,
        }
    }
}

/// Oligo table: a 4-ary prefix tree laid out exactly as HOMER builds it
/// (leaves sit at the depth where an oligo becomes unique).
/// One oligo unpacked into base codes.
struct OligoSeq {
    buf: [u8; MAX_LEN],
    len: usize,
}

impl std::ops::Deref for OligoSeq {
    type Target = [u8];
    #[inline]
    fn deref(&self) -> &[u8] {
        &self.buf[..self.len]
    }
}

struct Oligos {
    len: usize,
    /// Count an oligo and its reverse complement together.
    rv: bool,
    /// The oligos themselves, 2-bit packed.
    seqs: crate::sparse::Codes,
    nt: Vec<f64>,
    nb: Vec<f64>,
    logp: Vec<f32>,
    /// Background scale applied by -olen normalization (empty: all 1).
    /// Single precision, as in HOMER: masking therefore does not subtract
    /// exactly what normalization put in.
    norm_weight: Vec<f32>,
    /// Node = 4 consecutive slots. >0: child node offset, <0: -(oligo+1), 0: empty.
    tree: Vec<i32>,
    num_tree: usize,
    /// 2-bit packed oligo and its reverse complement (lengths up to 16).
    code_f: Vec<u32>,
    code_r: Vec<u32>,
    /// Oligos whose counts changed since their enrichment was last scored.
    dirty: Vec<u32>,
    /// Is the oligo still reachable in the tree? (Masking unlinks some.)
    alive: Vec<bool>,
    /// Reusable work tables for `ball_run` (large; reuse avoids page faults).
    scratch: std::sync::Mutex<Vec<Vec<f64>>>,
    /// Oligos close enough to their own reverse complement to be reached in
    /// both orientations (for the mismatch count given).
    near_palindromes: std::sync::Mutex<Option<(usize, std::sync::Arc<Vec<(u32, u32, u8)>>)>>,
    /// Oligo indices sorted by forward code and by reverse-complement code.
    by_f: Vec<u32>,
    by_r: Vec<u32>,
}

/// Hamming distance between two 2-bit packed oligos.
#[inline]
fn ham(a: u32, b: u32) -> usize {
    let x = a ^ b;
    ((x | (x >> 1)) & 0x5555_5555).count_ones() as usize
}

/// Call `f(code, distance)` for every oligo within `max_d` mismatches.
fn for_ball(code: u32, len: usize, max_d: usize, f: &mut dyn FnMut(u32, usize)) {
    fn rec(
        code: u32,
        pos: usize,
        len: usize,
        d: usize,
        max_d: usize,
        f: &mut dyn FnMut(u32, usize),
    ) {
        f(code, d);
        if d == max_d {
            return;
        }
        for p in pos..len {
            let shift = 2 * p as u32;
            let orig = (code >> shift) & 3;
            for c in 0..4u32 {
                if c != orig {
                    rec(code ^ ((orig ^ c) << shift), p + 1, len, d + 1, max_d, f);
                }
            }
        }
    }
    rec(code, 0, len, 0, max_d, f)
}

/// Mismatch-neighbourhood recurrence over the `g` positions inside one
/// cache-sized block. The block holds one layer of `n` = 4^g entries per
/// mismatch count; after the pass, layer k holds for each entry the total of
/// layer 0 over entries differing from it in exactly k of those positions
/// (combined with whatever positions were processed before).
fn block_dp(block: &mut [f64], n: usize, g: usize) {
    let layers = block.len() / n;
    for p in 0..g {
        let s = 1usize << (2 * p);
        for k in (1..layers).rev() {
            let (lo, hi) = block.split_at_mut(k * n);
            let src = &lo[(k - 1) * n..];
            let dst = &mut hi[..n];
            for (d, r) in dst.chunks_exact_mut(4 * s).zip(src.chunks_exact(4 * s)) {
                let (d0, rest) = d.split_at_mut(s);
                let (d1, rest) = rest.split_at_mut(s);
                let (d2, d3) = rest.split_at_mut(s);
                let (a, b, c, e) = (&r[..s], &r[s..2 * s], &r[2 * s..3 * s], &r[3 * s..]);
                for t in 0..s {
                    let (va, vb, vc, ve) = (a[t], b[t], c[t], e[t]);
                    d0[t] += vb + vc + ve;
                    d1[t] += va + vc + ve;
                    d2[t] += va + vb + ve;
                    d3[t] += va + vb + vc;
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Hit {
    o: u32,
    score: f64,
    rev: bool,
}

impl Oligos {
    fn new(len: usize, rv: bool) -> Self {
        Oligos {
            len,
            rv,
            seqs: crate::sparse::Codes::new(len),
            nt: Vec::new(),
            nb: Vec::new(),
            logp: Vec::new(),
            norm_weight: Vec::new(),
            tree: Vec::new(),
            num_tree: 0,
            code_f: Vec::new(),
            code_r: Vec::new(),
            dirty: Vec::new(),
            alive: Vec::new(),
            scratch: std::sync::Mutex::new(Vec::new()),
            near_palindromes: std::sync::Mutex::new(None),
            by_f: Vec::new(),
            by_r: Vec::new(),
        }
    }

    fn count(&self) -> usize {
        self.nt.len()
    }

    /// The bases of oligo `o` (codes 0..=3).
    #[inline]
    fn oseq(&self, o: usize) -> OligoSeq {
        let code = self.seqs.get(o);
        let mut buf = [0u8; MAX_LEN];
        for (i, b) in buf[..self.len].iter_mut().enumerate() {
            *b = ((code >> (2 * (self.len - 1 - i))) & 3) as u8;
        }
        OligoSeq { buf, len: self.len }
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
                return if *self.oseq(o) == *q { Some(o) } else { None };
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
        self.insert_new(q, vt, vb);
    }

    /// Add an oligo known not to be in the table yet (OligoArray::addOligoTree).
    fn insert_new(&mut self, q: &[u8], vt: f64, vb: f64) {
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
        self.seqs.push(crate::sparse::pack(q));
        self.nt.push(vt);
        self.nb.push(vb);
        self.logp.push(0.0);
        self.tree[last] = -(o as i32 + 1);
        if known != 0 {
            // push the displaced oligo down to its new leaf
            let ko = (known - 1) as usize;
            let kseq = self.oseq(ko);
            let mut index = 0usize;
            let mut last = 0usize;
            for i in 0..len {
                last = index + kseq[i] as usize;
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
        self.tree.shrink_to_fit();
        self.seqs.shrink_to_fit();
        self.alive = vec![true; self.count()];
    }

    /// Packed codes and sort orders used by the dense seed search.
    fn ensure_codes(&mut self) {
        if !self.code_f.is_empty() || self.len > 16 {
            return;
        }
        for o in 0..self.count() {
            let (mut f, mut r) = (0u32, 0u32);
            for (i, &c) in self.oseq(o).iter().enumerate() {
                f = (f << 2) | c as u32;
                r |= (3 - c as u32) << (2 * i);
            }
            self.code_f.push(f);
            self.code_r.push(r);
        }
        let mut by_f: Vec<u32> = (0..self.count() as u32).collect();
        by_f.par_sort_unstable_by_key(|&o| self.code_f[o as usize]);
        let mut by_r = by_f.clone();
        by_r.par_sort_unstable_by_key(|&o| self.code_r[o as usize]);
        self.by_f = by_f;
        self.by_r = by_r;
    }

    /// Mark everything below a tree slot that is about to be cleared as
    /// unreachable.
    fn mark_dead(&mut self, slot: usize) {
        let v = self.tree[slot];
        if v < 0 {
            self.alive[(-v - 1) as usize] = false;
        } else if v > 0 {
            let mut stack = vec![v as usize];
            while let Some(node) = stack.pop() {
                for a in 0..4 {
                    let c = self.tree[node + a];
                    if c < 0 {
                        self.alive[(-c - 1) as usize] = false;
                    } else if c > 0 {
                        stack.push(c as usize);
                    }
                }
            }
        }
    }

    /// Which oligos are still reachable in the tree, by walking it (the
    /// reference for the incrementally maintained `alive`).
    #[cfg(test)]
    fn in_tree(&self) -> Vec<bool> {
        let mut flags = vec![false; self.count()];
        if self.num_tree == 0 {
            return flags;
        }
        // walk the top two levels here, then each subtree on its own thread
        let mut leaves: Vec<u32> = Vec::new();
        let mut roots: Vec<usize> = Vec::new();
        let mut frontier = vec![0usize];
        for _ in 0..3 {
            let mut next = Vec::new();
            for node in frontier {
                for a in 0..4 {
                    let v = self.tree[node + a];
                    if v < 0 {
                        leaves.push((-v - 1) as u32);
                    } else if v > 0 {
                        next.push(v as usize);
                    }
                }
            }
            frontier = next;
        }
        roots.append(&mut frontier);
        let found: Vec<Vec<u32>> = roots
            .par_iter()
            .map(|&root| {
                let mut out = Vec::new();
                let mut stack = vec![root];
                while let Some(node) = stack.pop() {
                    for a in 0..4 {
                        let v = self.tree[node + a];
                        if v < 0 {
                            out.push((-v - 1) as u32);
                        } else if v > 0 {
                            stack.push(v as usize);
                        }
                    }
                }
                out
            })
            .collect();
        for o in leaves.into_iter().chain(found.into_iter().flatten()) {
            flags[o as usize] = true;
        }
        flags
    }

    /// For one count channel (`w` per oligo), the total over all oligos
    /// within k mismatches (either orientation) of each query, for
    /// k = 1..=mis: the same quantity `search_sum` returns, computed for all
    /// oligos at once. Only oligos selected by `pick` contribute.
    fn ball_run(
        &self,
        w: &[f64],
        pick: &(dyn Fn(f64) -> bool + Sync),
        in_tree: &[bool],
        queries: &[Option<u32>],
        mis: usize,
    ) -> Vec<Vec<f64>> {
        let len = self.len;
        let layers = mis + 1;
        // Positions are split into a low and a high group so that each
        // group's recurrence runs inside blocks that fit in cache; the table
        // is transposed between the two.
        let g_lo = if len > 7 { len.div_ceil(2) } else { len };
        let g_hi = len - g_lo;
        let cols = 1usize << (2 * g_lo);
        let rows = 1usize << (2 * g_hi);
        let split = |code: u32| ((code as usize) >> (2 * g_lo), (code as usize) & (cols - 1));

        let size = layers * cols * rows;
        let mut buf = self.take_scratch(size);
        let used = |o: u32| in_tree[o as usize] && w[o as usize] != 0.0 && pick(w[o as usize]);
        // zero, fill layer 0 and run the low-position recurrence block by block
        buf.par_chunks_mut(layers * cols)
            .enumerate()
            .for_each(|(h, b)| {
                b.fill(0.0);
                let (lo_code, hi_code) = (
                    (h << (2 * g_lo)) as u32,
                    (((h + 1) << (2 * g_lo)) - 1) as u32,
                );
                let mut any = false;
                let a = self
                    .by_f
                    .partition_point(|&o| self.code_f[o as usize] < lo_code);
                for &o in self.by_f[a..]
                    .iter()
                    .take_while(|&&o| self.code_f[o as usize] <= hi_code)
                {
                    if used(o) {
                        b[self.code_f[o as usize] as usize & (cols - 1)] = w[o as usize];
                        any = true;
                    }
                }
                if self.rv {
                    let a = self
                        .by_r
                        .partition_point(|&o| self.code_r[o as usize] < lo_code);
                    for &o in self.by_r[a..]
                        .iter()
                        .take_while(|&&o| self.code_r[o as usize] <= hi_code)
                    {
                        if used(o) {
                            b[self.code_r[o as usize] as usize & (cols - 1)] = w[o as usize];
                            any = true;
                        }
                    }
                }
                if any {
                    block_dp(b, cols, g_lo);
                }
            });
        // final layout: entry (code, k) lives at index(code) + k * stride
        let (buf, block, stride): (Vec<f64>, usize, usize) = if g_hi == 0 {
            (buf, cols, cols)
        } else {
            const TILE: usize = 32;
            let mut out = self.take_scratch(size);
            out.par_chunks_mut(TILE * layers * rows)
                .enumerate()
                .for_each(|(ti, chunk)| {
                    let l0 = ti * TILE;
                    let nl = chunk.len() / (layers * rows);
                    for h in 0..rows {
                        for k in 0..layers {
                            let src = &buf[(h * layers + k) * cols + l0..][..nl];
                            for (j, v) in src.iter().enumerate() {
                                chunk[(j * layers + k) * rows + h] = *v;
                            }
                        }
                    }
                });
            self.scratch.lock().unwrap().push(buf);
            out.par_chunks_mut(layers * rows)
                .for_each(|b| block_dp(b, rows, g_hi));
            (out, rows, rows)
        };
        let index = |code: u32| -> usize {
            if g_hi == 0 {
                code as usize
            } else {
                let (h, l) = split(code);
                l * layers * rows + h
            }
        };
        let mut buf = buf;
        // exactly-k totals -> within-k totals
        buf.par_chunks_mut(layers * block).for_each(|b| {
            for k in 1..layers {
                let (lo, hi) = b.split_at_mut(k * block);
                for (d, s) in hi[..block].iter_mut().zip(&lo[(k - 1) * block..]) {
                    *d += *s;
                }
            }
        });
        if self.rv {
            // An oligo within reach in both orientations was counted twice.
            // (oligo, neighbour, mismatches) for every oligo/neighbour pair
            // within reach in both orientations; fixed for the whole run.
            let fixes = {
                let mut cache = self.near_palindromes.lock().unwrap();
                match &*cache {
                    Some((m, list)) if *m == mis => list.clone(),
                    _ => {
                        let list: Vec<(u32, u32, u8)> = (0..self.count() as u32)
                            .into_par_iter()
                            .with_min_len(4096)
                            .flat_map_iter(|o| {
                                let mut v = Vec::new();
                                let (cf, cr) = (self.code_f[o as usize], self.code_r[o as usize]);
                                if cf != cr && ham(cf, cr) <= 2 * mis {
                                    for_ball(cf, len, mis, &mut |q, d1| {
                                        let m = d1.max(ham(q, cr));
                                        if m <= mis {
                                            v.push((o, q, m as u8));
                                        }
                                    });
                                }
                                v
                            })
                            .collect();
                        let list = std::sync::Arc::new(list);
                        *cache = Some((mis, list.clone()));
                        list
                    }
                }
            };
            for &(o, q, m) in fixes.iter() {
                if !used(o) {
                    continue;
                }
                let wv = w[o as usize];
                let base = index(q);
                for k in (m as usize).max(1)..=mis {
                    buf[base + k * stride] -= wv;
                }
            }
        }
        let res = (1..=mis)
            .map(|k| {
                queries
                    .par_iter()
                    .map(|q| buf[index(self.code_f[q.unwrap() as usize]) + k * stride])
                    .collect()
            })
            .collect();
        self.scratch.lock().unwrap().push(buf);
        res
    }

    fn take_scratch(&self, size: usize) -> Vec<f64> {
        let mut pool = self.scratch.lock().unwrap();
        match pool.iter().position(|b| b.len() == size) {
            Some(i) => pool.swap_remove(i),
            None => vec![0.0f64; size],
        }
    }

    /// Neighbourhood totals for one channel, plus a flag per value saying
    /// whether it might differ in the last bits from summing in tree order.
    ///
    /// Counts that are multiples of 2^-20 (e.g. whole sequences) add up
    /// exactly in any order; the rest are summed separately, and only when
    /// they contribute is the result marked inexact.
    fn ball_channel(
        &self,
        w: &[f64],
        in_tree: &[bool],
        queries: &[Option<u32>],
        mis: usize,
    ) -> (Vec<Vec<f64>>, Vec<Vec<bool>>) {
        let dyadic = |v: f64| (v * 1048576.0).fract() == 0.0;
        let live = |o: usize| in_tree[o] && w[o] != 0.0;
        let n = self.count();
        let total: f64 = (0..n)
            .into_par_iter()
            .filter(|&o| live(o))
            .map(|o| w[o].abs())
            .sum();
        let exact_ok = total < 1e9;
        let is_exact = move |v: f64| exact_ok && dyadic(v);
        let n_all = (0..n).into_par_iter().filter(|&o| live(o)).count();
        let n_exact = (0..n)
            .into_par_iter()
            .filter(|&o| live(o) && is_exact(w[o]))
            .count();
        let zeros = || -> Vec<Vec<f64>> { (0..mis).map(|_| vec![0.0; queries.len()]).collect() };
        if n_exact == n_all {
            let x = if n_all > 0 {
                self.ball_run(w, &is_exact, in_tree, queries, mis)
            } else {
                zeros()
            };
            let flags = (0..mis).map(|_| vec![false; queries.len()]).collect();
            return (x, flags);
        }
        if (n_exact as f64) < 0.02 * n_all as f64 {
            // Nearly everything is inexact: one combined pass, and every
            // non-zero total is treated as inexact.
            let y = self.ball_run(w, &|_| true, in_tree, queries, mis);
            let flags = y
                .iter()
                .map(|r| r.par_iter().map(|&v| v != 0.0).collect())
                .collect();
            return (y, flags);
        }
        let x = self.ball_run(w, &is_exact, in_tree, queries, mis);
        let y = self.ball_run(w, &move |v| !is_exact(v), in_tree, queries, mis);
        let flags = y
            .iter()
            .map(|r| r.par_iter().map(|&v| v != 0.0).collect())
            .collect();
        let sums = x
            .into_iter()
            .zip(y)
            .map(|(a, b)| a.par_iter().zip(b.par_iter()).map(|(p, q)| p + q).collect())
            .collect();
        (sums, flags)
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
                    let slot = idx[s - 1] + alpha[s - 1] as usize;
                    self.mark_dead(slot);
                    self.tree[slot] = 0;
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
                    self.mark_dead(slot);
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

    /// OligoArray::adjustOligoInstances
    fn adjust(&mut self, q: &[u8], vt: f64, vb: f64) {
        let Some(o) = self.find(q) else { return };
        self.dirty.push(o as u32);
        self.nt[o] += vt;
        self.nb[o] += match self.norm_weight.get(o) {
            Some(&w) => vb * w as f64,
            None => vb,
        };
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

    /// OligoArray::normalizeOligos (-olen): rescale background counts until
    /// short k-mers are equally common in target and background oligos.
    fn normalize(&mut self, nlen: usize, norm_file: Option<&str>, max_iters: usize, quiet: bool) {
        if nlen < 1 {
            return;
        }
        self.norm_weight = vec![1.0f32; self.count()];
        let mut last_error = 1e100;
        let mut cur = 0.0;
        let mut next = 1.0;
        for i in 0..max_iters {
            let print = i == 0;
            let cur_error = self.normalize_iteration(
                nlen,
                if print { norm_file } else { None },
                print && !quiet,
            );
            let improvement = (last_error - cur_error) / last_error;
            if cur_error >= last_error {
                break;
            }
            if improvement < 0.01 {
                break;
            }
            last_error = cur_error;
            if !quiet {
                if print {
                    eprint!("\tConverging on autonormalization solution:\n\t");
                } else {
                    cur += 80.0 / max_iters as f64;
                    if cur > next {
                        eprint!(".");
                        next += 1.0;
                    }
                }
            }
        }
        if !quiet {
            eprintln!("\n\n\tFinal normalization:");
        }
        self.normalize_iteration(nlen, None, !quiet);
    }

    /// OligoArray::normalizeOligosIteration
    fn normalize_iteration(&mut self, nlen: usize, norm_file: Option<&str>, print: bool) -> f64 {
        use std::fmt::Write as _;
        let len = self.len;
        let n = self.count();
        let mut file_text = norm_file
            .map(|_| String::from("Oligo\tTargetCounts\tBackgroundCounts\tNormalizationFactor\n"));
        let mut error = 0.0f64;
        for cur_len in 1..=nlen.min(len) {
            let total = 1usize << (2 * cur_len);
            if print {
                eprintln!("\tAutonormalization: {}-mers ({} total)", cur_len, total);
            }
            let nbins = len - cur_len + 1;
            let dnbins = nbins as f64;
            let mut t_levels = vec![0.0f64; total];
            let mut b_levels = vec![0.0f64; total];
            // k-mer index of every window of every oligo (first base = lowest digit)
            let mask = total - 1;
            let shift = 2 * (cur_len - 1);
            let kmers = |seq: &[u8], f: &mut dyn FnMut(usize)| {
                let mut idx = 0usize;
                for (j, &c) in seq.iter().enumerate() {
                    idx = (idx >> 2) | ((c as usize) << shift);
                    if j + 1 >= cur_len {
                        f(idx & mask);
                    }
                }
            };
            for o in 0..n {
                let (t, b) = (self.nt[o] / dnbins, self.nb[o] / dnbins);
                kmers(&self.oseq(o), &mut |idx| {
                    t_levels[idx] += t;
                    b_levels[idx] += b;
                });
            }
            let mut total_t = 0.0;
            let mut total_b = 0.0;
            for i in 0..total {
                total_t += t_levels[i];
                total_b += b_levels[i];
            }
            let min_b = 0.5 / total_b;
            let min_t = 0.5 / total_t;
            let mut factors = vec![1.0f64; total];
            for i in 0..total {
                let mut t = t_levels[i];
                let mut b = b_levels[i];
                if self.rv {
                    let mut rindex = 0usize;
                    for j in 0..cur_len {
                        let digit = (i >> (2 * j)) & 3;
                        rindex += (3 - digit) << (2 * (cur_len - j - 1));
                    }
                    t = (t + t_levels[rindex]) / 2.0;
                    b = (b + b_levels[rindex]) / 2.0;
                }
                if b < min_b {
                    b = min_b;
                }
                if t < min_t {
                    t = min_t;
                }
                let factor = total_b * t / total_t / b;
                if print || file_text.is_some() {
                    let mer: String = (0..cur_len)
                        .map(|j| b"ACGT"[(i >> (2 * j)) & 3] as char)
                        .collect();
                    let line = format!(
                        "\t\t{}\t{:.2}%\t{:.2}%\t{:.3}",
                        mer,
                        100.0 * t / total_t,
                        100.0 * b / total_b,
                        factor
                    );
                    if print && cur_len < 3 {
                        eprintln!("{}", line);
                    }
                    if let Some(text) = file_text.as_mut() {
                        let _ = writeln!(text, "{}", line);
                    }
                }
                factors[i] = factor;
                error += (factor - 1.0) * (factor - 1.0) / total as f64;
            }
            for o in 0..n {
                let mut new_score = 0.0;
                kmers(&self.oseq(o), &mut |idx| new_score += factors[idx]);
                new_score /= dnbins;
                self.nb[o] = new_score * self.nb[o];
                self.norm_weight[o] = (self.norm_weight[o] as f64 * new_score) as f32;
            }
        }
        if let (Some(path), Some(text)) = (norm_file, file_text) {
            if std::fs::write(path, text).is_err() {
                eprintln!("!!! Could not open {} for writing!!!", path);
            } else if print {
                eprintln!("\tNormalization weights can be found in file: {}", path);
            }
        }
        error
    }

    /// OligoArray::searchOligo with no mismatches where N in the query
    /// matches anything: is any matching oligo in the table?
    fn contains_wild(&self, q: &[u8]) -> bool {
        if self.num_tree == 0 {
            return false;
        }
        let len = self.len;
        let rv = self.rv;
        let mut idx = [0usize; MAX_LEN];
        let mut alpha = [0u8; MAX_LEN];
        let mut fm = [false; MAX_LEN];
        let mut rm = [false; MAX_LEN];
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
            if rv {
                let c = q[len - 1 - s];
                if c != N && 3 - a != c {
                    r = true;
                }
            }
            if q[s] != N && a != q[s] {
                f = true;
            }
            if f && (!rv || r) {
                continue;
            }
            let v = self.tree[idx[s] + a as usize];
            if v < 0 {
                let other = self.oseq((-v - 1) as usize);
                for i in s + 1..len {
                    if q[i] != N && q[i] != other[i] {
                        f = true;
                        break;
                    }
                }
                if rv {
                    for i in s + 1..len {
                        let c = q[len - 1 - i];
                        if c != N && 3 - c != other[i] {
                            r = true;
                            break;
                        }
                    }
                }
                if !f || (rv && !r) {
                    return true;
                }
            } else if v > 0 {
                alpha[s + 1] = 0;
                idx[s + 1] = v as usize;
                fm[s + 1] = f;
                rm[s + 1] = r;
                sp += 1;
            }
        }
        false
    }

    /// OligoArray::scoreOligosWithMotif in MOTIF_REMOVE_OLIGOS mode: score
    /// as `score_with_motif` does, and unlink every oligo that reaches the
    /// motif's threshold. Emptied nodes are "unlinked" with the same
    /// off-by-one as `remove`, which can hide a neighbouring branch from the
    /// rest of this very traversal; reproduced as is.
    fn score_and_remove(&mut self, w: &Work) -> Vec<Hit> {
        let len = self.len;
        let rv = self.rv;
        let m = &w.motif.m;
        let min_score = w.min_score;
        let threshold = w.motif.threshold;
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
                let node = idx[s];
                if s > 0 && self.tree[node..node + 4].iter().all(|&v| v == 0) {
                    let slot = idx[s - 1] + alpha[s - 1] as usize;
                    self.mark_dead(slot);
                    self.tree[slot] = 0;
                }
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
            let slot = idx[s] + a;
            let v = self.tree[slot];
            if v < 0 {
                let o = (-v - 1) as usize;
                let seq = self.oseq(o);
                for i in s + 1..len {
                    let bp = seq[i] as usize;
                    f += m[i][bp];
                    r += m[len - 1 - i][3 - bp];
                }
                let (score, rev) = if f < r && rv { (r, true) } else { (f, false) };
                if score >= threshold {
                    self.alive[o] = false;
                    self.tree[slot] = 0;
                }
                out.push(Hit {
                    o: o as u32,
                    score,
                    rev,
                });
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

    /// OligoArray::scoreOligosWithMotif: score oligos against a log-odds
    /// matrix in the better orientation, skipping branches of the tree that
    /// cannot reach `min_score`.
    #[cfg(test)]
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
                out.push(Hit {
                    o: o as u32,
                    score,
                    rev,
                });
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
    /// HOMER's statistics cache for hypergeometric scores, by total count
    /// then target count (filled on demand; the values are the same as
    /// computed directly, only faster)
    hyper: Vec<std::sync::OnceLock<Box<[std::sync::atomic::AtomicU64]>>>,
}

const UNSET: u64 = u64::MAX;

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
        // cacheLength for HOMER's default -cache 500 (MB)
        let rows = if method == Scoring::Hypergeometric {
            ((500_000_000u64 / 8) as f64 * 2.0).sqrt() as usize
        } else {
            0
        };
        ZoopsScorer {
            base: Scorer::new(method, num_t, num_b),
            tz,
            bz,
            hyper: (0..rows).map(|_| std::sync::OnceLock::new()).collect(),
        }
    }

    #[inline]
    fn clamp(&self, v: u32) -> usize {
        (v as usize).min(self.tz.len() - 1)
    }

    fn score(&self, pv: f64, nv: f64) -> f64 {
        if self.base.method == Scoring::Zscore {
            let t = self.tz[self.clamp(pv as u32)];
            let b = self.bz[self.clamp(nv as u32)];
            return self.base.zscore(t, b);
        }
        let t = self.tz[self.clamp(pv as u32)] as u32;
        let b = self.bz[self.clamp(nv as u32)] as u32;
        let total = (t as usize).saturating_add(b as usize);
        if total < self.hyper.len() {
            use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
            let row = self.hyper[total]
                .get_or_init(|| (0..=total).map(|_| AtomicU64::new(UNSET)).collect());
            let v = row[t as usize].load(Relaxed);
            if v != UNSET {
                return f64::from_bits(v);
            }
            let x = self.base.score(t as f64, b as f64);
            row[t as usize].store(x.to_bits(), Relaxed);
            return x;
        }
        self.base.score(t as f64, b as f64)
    }

    fn approx_target(&self, v: f64) -> f64 {
        let i = if v >= self.tz.len() as f64 {
            self.tz.len() - 1
        } else {
            v as usize
        };
        self.tz[i]
    }

    fn approx_background(&self, v: f64) -> f64 {
        let i = if v >= self.bz.len() as f64 {
            self.bz.len() - 1
        } else {
            v as usize
        };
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
    /// Sorted oligo tables: scoring index and long-oligo seed search.
    sparse: crate::sparse::Sparse,
}

impl DeNovo<'_> {
    /// OligoArray::initializeOligoPvalues
    fn init_pvalues(&mut self, all: bool) {
        let scorer = &self.scorer;
        let (nt, nb) = (&self.oligos.nt, &self.oligos.nb);
        if all {
            self.oligos.logp = (0..nt.len())
                .into_par_iter()
                .map(|o| scorer.score(nt[o], nb[o]) as f32)
                .collect();
        } else {
            // only oligos touched by masking can have changed
            let dirty = std::mem::take(&mut self.oligos.dirty);
            let fresh: Vec<f32> = dirty
                .par_iter()
                .map(|&o| scorer.score(nt[o as usize], nb[o as usize]) as f32)
                .collect();
            for (&o, v) in dirty.iter().zip(fresh) {
                self.oligos.logp[o as usize] = v;
            }
        }
        self.oligos.dirty.clear();
        self.value.iter_mut().for_each(|v| *v = 1.0);
        self.skip.iter_mut().for_each(|v| *v = false);
    }

    /// DeNovoMotifs::findMisMatchEnrichment
    fn mismatch_enrichment(&mut self, verbose: bool) {
        let max_mis = self.p.mismatches;
        if verbose {
            eprintln!(
                "\n\tGlobal Optimization Phase: Looking for enriched oligos with up to {} mismatches...",
                max_mis
            );
        }
        let mis = max_mis.max(0) as usize;
        let engine = seed_engine(self.p.len, max_mis);
        if engine == "dense" {
            self.oligos.ensure_codes();
        }
        let in_tree = &self.oligos.alive;
        let fast = if engine == "dense" {
            let (vt, ut) = self
                .oligos
                .ball_channel(&self.oligos.nt, in_tree, &self.active, mis);
            let (vb, ub) = self
                .oligos
                .ball_channel(&self.oligos.nb, in_tree, &self.active, mis);
            Some((vt, ut, vb, ub))
        } else {
            None
        };
        // position of each active oligo in the current round's batch
        let mut slot_of: Vec<u32> = if engine == "sparse" {
            vec![0; self.active.len().min(1 << 20)]
        } else {
            Vec::new()
        };
        // Is the value safely away from a point where truncation to a whole
        // count could go either way?
        let clear = |v: f64| (v - v.round()).abs() > 1e-9 * v.abs().max(1.0);
        for j in 0..=max_mis {
            if verbose {
                eprintln!(
                    "\n\tScreening oligos {} (allowing {} mismatches):",
                    self.oligos.count(),
                    j
                );
            }
            // In blocks of oligos, so the working memory stays small next to
            // the oligo table itself.
            const BLOCK: usize = 1 << 20;
            let mut checked = 0usize;
            let mut start = 0usize;
            while start < self.active.len() {
                let end = (start + BLOCK).min(self.active.len());
                let block = &self.active[start..end];
                // long oligos: totals for the queries this round will look at
                let batch: Option<Vec<crate::sparse::Totals>> = if engine == "sparse" && j > 0 {
                    let mut queries: Vec<u32> = Vec::new();
                    for (bi, a) in block.iter().enumerate() {
                        let o = a.unwrap() as usize;
                        if !self.skip[o] && self.oligos.nt[o] >= 0.01 {
                            slot_of[bi] = queries.len() as u32;
                            queries.push(o as u32);
                        }
                    }
                    Some(self.sparse.totals(
                        &self.oligos.seqs,
                        &self.oligos.nt,
                        &self.oligos.nb,
                        &self.oligos.alive,
                        &queries,
                        j as usize,
                    ))
                } else {
                    None
                };
                let batch = &batch;
                let slot_of = &slot_of;
                let fast = &fast;
                let oligos = &self.oligos;
                let scorer = &self.scorer;
                let value = &self.value;
                let skip = &self.skip;
                // (value, skip, checked)
                let res: Vec<(f64, bool, bool)> = block
                    .par_iter()
                    .enumerate()
                    .with_min_len(16)
                    .map(|(bi, a)| {
                        let ai = start + bi;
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
                            let mut done = false;
                            let quick = if let Some((ft, ut, fb, ub)) = fast {
                                let k = j as usize - 1;
                                Some((ft[k][ai], fb[k][ai], ut[k][ai], ub[k][ai]))
                            } else {
                                batch.as_ref().map(|b| b[slot_of[bi] as usize])
                            };
                            if let Some((t, b, it, ib)) = quick {
                                if (!it || clear(t))
                                    && (!ib || clear(b))
                                    && ((!it && !ib) || (t + b - 1.0).abs() > 1e-6)
                                {
                                    (vt, vb) = (t, b);
                                    done = true;
                                }
                            }
                            if !done {
                                (vt, vb) = oligos.search_sum(&oligos.oseq(o), j);
                            }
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
                for (a, (val, sk, ck)) in block.iter().zip(res) {
                    let o = a.unwrap() as usize;
                    self.value[o] = val;
                    self.skip[o] = sk;
                    checked += ck as usize;
                }
                start = end;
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
        memdbg("seed search done");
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
        let mut hits: Vec<Hit> = self
            .sparse
            .score_walk(
                &self.oligos.seqs,
                &w.motif.m,
                &w.fwd_max,
                &w.rv_max,
                w.min_score,
                &self.oligos.alive,
            )
            .into_iter()
            .map(|(o, score, rev)| Hit { o, score, rev })
            .collect();
        hits.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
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
            let value = if nlogp - og_logp > 0.0 {
                0.0
            } else {
                o.logp[oi] as f64
            };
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

/// How the seed search gets its mismatch-neighbourhood totals. All three
/// give HOMER's numbers: a table over every possible oligo (short oligos),
/// sorted lookup tables (long oligos), or HOMER's own tree search per oligo.
fn seed_engine(len: usize, max_mis: i32) -> &'static str {
    let mis = max_mis.max(0) as usize;
    if mis == 0 {
        return "tree";
    }
    let table_bytes = (1u128 << (2 * len)) * 8 * (mis as u128 + 1);
    match std::env::var("HOMER_RS_SEED_SEARCH").ok().as_deref() {
        Some("tree") => "tree",
        Some("dense") if len <= 15 => "dense",
        Some("sparse") if mis <= 3 => "sparse",
        _ if len <= 15 && table_bytes <= 150_000_000 => "dense",
        _ if mis <= 3 => "sparse",
        _ => "tree",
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
    assert!(
        len >= 2 && len <= MAX_LEN,
        "motif length must be between 2 and {}",
        MAX_LEN
    );
    let quiet = p.quiet;
    let cpus = p.cpus.max(1);
    let mut trials = p.trials;
    if cpus > 1 {
        let per = ((trials as f64 / cpus as f64 + 0.5) as usize).max(1);
        trials = per * cpus;
        if trials != p.trials && !quiet {
            eprintln!(
                "\tNumber of Trial motifs (-T) set to {} (from {}) to work well with {} CPUs",
                trials, p.trials, cpus
            );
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
        eprintln!(
            "!!! Something is wrong... are you sure you chose the right length for motif finding?"
        );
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
    // For lengths where a table of every possible oligo is affordable, look
    // oligos up directly instead of walking the tree for each window.
    let rv = p.strand == Strand::Both;
    let direct = len <= 12;
    let mut slot: Vec<u32> = if direct {
        vec![0u32; 1usize << (2 * len)]
    } else {
        Vec::new()
    };
    let code_mask: u32 = if len >= 16 {
        u32::MAX
    } else {
        (1u32 << (2 * len)) - 1
    };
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
        // number of N-free windows
        let mut good = 0.0;
        let mut run = 0usize;
        for &c in s {
            run = if c == N { 0 } else { run + 1 };
            if run >= len {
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
        let mut run = 0usize;
        let (mut cf, mut cr) = (0u32, 0u32);
        for (end, &c) in s.iter().enumerate() {
            if c == N {
                run = 0;
                continue;
            }
            run += 1;
            if direct {
                cf = ((cf << 2) | c as u32) & code_mask;
                cr = (cr >> 2) | ((3 - c as u32) << (2 * (len - 1)));
            }
            if run < len {
                continue;
            }
            let window = &s[end + 1 - len..=end];
            if direct {
                // direct lookup of the oligo (or its reverse complement)
                let mut id = slot[cf as usize];
                if id == 0 && rv {
                    id = slot[cr as usize];
                }
                if id == 0 {
                    oligos.insert_new(window, pv, nv);
                    slot[cf as usize] = oligos.count() as u32;
                    total_oligos += 1;
                } else {
                    oligos.nt[id as usize - 1] += pv;
                    oligos.nb[id as usize - 1] += nv;
                }
            } else {
                let before = oligos.count();
                oligos.add(window, pv, nv);
                total_oligos += (oligos.count() - before) as u64;
            }
            total_target_oligos += pv;
            total_background_oligos += nv;
        }
    }
    memdbg("oligo table built");
    drop(slot);
    oligos.finish();
    if std::env::var_os("HOMER_RS_MEM").is_some() {
        eprintln!(
            "\tMEM tree {} MB, oligo seqs {} MB, {} oligos",
            oligos.tree.len() * 4 >> 20,
            oligos.seqs.bytes() >> 20,
            oligos.count()
        );
    }
    memdbg("table trimmed");
    if !quiet {
        eprintln!("\tTotal number of Oligos: {}", total_oligos);
    }
    if num_targets < 0.1 || num_background < 0.1 {
        eprintln!(
            "!!! Something is wrong - either no target sequences or no background sequences!!!"
        );
        return Vec::new();
    }
    let oligo_per_seq_target = total_target_oligos / num_targets;
    let new_background = total_background_oligos / oligo_per_seq_target;
    if !quiet {
        eprintln!(
            "\tAutoadjustment for sequence coverage in background: {:.2}x",
            new_background / num_background
        );
    }
    num_background = new_background;
    if p.olen > 0 {
        oligos.normalize(p.olen, p.oout.as_deref(), p.omax, quiet);
    }

    let n = oligos.count();
    let engine = seed_engine(len, p.mismatches);
    let sparse = crate::sparse::Sparse::new(
        &oligos.seqs,
        len,
        rv,
        if engine == "sparse" {
            p.mismatches.max(0) as usize
        } else {
            0
        },
    );
    memdbg("lookup tables");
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
        sparse,
    };
    let t0 = std::time::Instant::now();
    let (mut t_mis, mut t_opt, mut t_mask) = (0.0f64, 0.0f64, 0.0f64);
    d.init_pvalues(true);
    if let Some(given) = &p.optimize_given {
        // DeNovoMotifs::optimizeGivenMotifs: no global phase, no masking
        let mut motifs: Vec<Motif> = Vec::with_capacity(given.len());
        if !quiet {
            eprintln!("\n\tLocal Optimization Phase:");
        }
        for (i, g) in given.iter().enumerate() {
            let mut m = g.clone();
            m.adjust_length(len);
            m.stats = None;
            m.similar = None;
            m.compute_consensus();
            if !quiet {
                eprintln!("\t\tInitial Consensus: {}", m.consensus);
            }
            let mut w = Work::new(Vec::new());
            w.fwd_max = vec![0.0; len];
            w.rv_max = vec![0.0; len];
            w.motif = m;
            let mut cur_logp = 0.0;
            for j in 0..MAX_OPT_ITERATIONS {
                d.optimize_matrix(&mut w);
                w.motif.compute_consensus();
                if !quiet {
                    eprintln!("\t\tRound {}: {}", j + 1, round_line(&w.motif));
                }
                if cur_logp - FLOAT_EPS < w.motif.logp {
                    break;
                }
                cur_logp = w.motif.logp;
            }
            w.motif.compute_consensus();
            if !quiet {
                eprintln!("\t\t=Final=: {}", round_line(&w.motif));
                eprintln!("\t\t{} of {} - {}", i + 1, p.num_motifs, w.motif.consensus);
            }
            motifs.push(w.motif);
        }
        drop(d);
        return finalize(set, p, motifs);
    }
    d.mismatch_enrichment(!quiet);
    t_mis += t0.elapsed().as_secs_f64();
    if let Some(path) = &p.oligos_out {
        // DeNovoMotifs::findMisMatchEnrichment's oligo table
        let mut text = format!(
            "OligoSequence\tTarget Occurences\tBackground Occurences\tEnrichment(ln p, up to {} mismatches)\n",
            p.mismatches
        );
        for a in &d.active {
            let o = a.unwrap() as usize;
            let seq: String = d
                .oligos
                .oseq(o)
                .iter()
                .map(|&c| b"ACGT"[c as usize] as char)
                .collect();
            text.push_str(&format!(
                "{}\t{:.1}\t{:.1}\t{:.3}\n",
                seq, d.oligos.nt[o], d.oligos.nb[o], d.value[o]
            ));
        }
        if std::fs::write(path, text).is_err() {
            eprintln!("!!! Could not open oligo output file ({})!!!", path);
        }
    }

    // ---- full sequences for masking (DeNovoMotifs::loadFullSequences) ----
    let quick = p.quick_mask;
    let mut bound = Oligos::new(len, rv);
    let mut blen = p.blen;
    if blen < 0 {
        blen = if len < 8 { 1 } else { 1 + (len as i32 - 8) / 4 };
        if blen > 1 && !quiet {
            eprintln!("\t-blen automatically set to {}", blen);
        }
        if blen > 1000 {
            blen = 0;
        }
    }
    let blen = (blen.max(0) as usize).min(len);
    let mut full = SeqSet {
        seqs: if quick {
            Vec::new()
        } else {
            set.seqs
                .iter()
                .map(|s| Seq {
                    name: String::new(),
                    s: s.s.clone(),
                    g: s.g,
                    w: s.w,
                })
                .collect()
        },
        num_target: set.num_target,
        num_background: set.num_background,
    };
    let full_scorer = Scorer::new(p.scoring, full.num_target, full.num_background);
    let mut packed = Packed::new(&full.seqs);

    // ---- DeNovoMotifs::optimizeSeeds2Motifs ----
    let max_active = (n as f64 * MAX_SEED_OLIGOS_FRACTION) as usize;
    if d.active.len() as f64 > n as f64 * MAX_SEED_OLIGOS_FRACTION {
        d.active.truncate(max_active);
        d.active.shrink_to_fit();
    }
    if d.active.len() as f64 > MAX_SEED_OLIGOS_TOTAL {
        d.active.truncate(MAX_SEED_OLIGOS_TOTAL as usize);
        d.active.shrink_to_fit();
    }
    let mut min_seed_logp = p.min_seed_logp;
    if min_seed_logp > SEED_MINIMUM_LOGP - 0.01 && min_seed_logp < SEED_MINIMUM_LOGP + 0.01 {
        min_seed_logp = SEED_MINIMUM_LOGP + (4.0 - num_targets.ln() / 10.0f64.ln());
    }

    memdbg("before motif loop");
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
        if !quick && motifs.len() > 4 && seed_logp > min_seed_logp {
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
        if quick {
            // skip seeds already covered by an earlier motif, also when
            // shifted by up to `blen` positions
            let mut there = false;
            let mut pattern = vec![N; len];
            for j in 0..=blen {
                pattern[..j].iter_mut().for_each(|c| *c = N);
                pattern[j..].copy_from_slice(&seed_seq[..len - j]);
                if bound.contains_wild(&pattern) {
                    there = true;
                    break;
                }
                if j == 0 {
                    continue;
                }
                pattern[len - j..].iter_mut().for_each(|c| *c = N);
                pattern[..len - j].copy_from_slice(&seed_seq[j..]);
                if bound.contains_wild(&pattern) {
                    there = true;
                    break;
                }
            }
            if there {
                continue;
            }
        }
        if !quiet {
            let text: String = seed_seq
                .iter()
                .map(|&c| b"ACGT"[c as usize] as char)
                .collect();
            eprintln!(
                "\t{} of {} Initial Sequence: {}... ({:.3})",
                motifs.len() + 1,
                p.num_motifs,
                text,
                seed_logp
            );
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

        let t1 = std::time::Instant::now();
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
        t_opt += t1.elapsed().as_secs_f64();
        if quick {
            // remove the motif's oligos from the table so that later seeds
            // cannot rediscover it
            let t1 = std::time::Instant::now();
            w.motif.compute_consensus();
            if !quiet {
                eprintln!("\t\t=Final=: {}", round_line(&w.motif));
            }
            w.motif.logxform();
            let hits = d.oligos.score_and_remove(&w);
            let mut total_bound = 0usize;
            for h in &hits {
                if h.score > w.motif.threshold {
                    bound.add(&d.oligos.oseq(h.o as usize), 1.0, 1.0);
                    total_bound += 1;
                }
            }
            if !quiet {
                eprintln!(
                    "\t\t{} of {} - {} Bound Oligos: {}",
                    motifs.len() + 1,
                    p.num_motifs,
                    w.motif.consensus,
                    total_bound
                );
            }
            motifs.push(w.motif);
            t_mask += t1.elapsed().as_secs_f64();
            continue;
        }
        let mut m = w.motif;
        let t1 = std::time::Instant::now();

        // SequenceArray::optimizeMotifThreshold: re-fit the cutoff on whole
        // sequences (true zero-or-one-occurrence counting).
        m.logxform();
        m.num_target = 0.0;
        m.num_background = 0.0;
        let bests: Vec<f64> = {
            let sm = ScanMotif::new(&m);
            (0..full.seqs.len())
                .into_par_iter()
                .with_min_len(64)
                .map(|i| sm.all_sites(&packed, i, &full.seqs[i], p.strand, |_, _, _| {}))
                .collect()
        };
        known::optimize_threshold(
            &full,
            &bests,
            &mut m,
            &full_scorer,
            known::MAX_BACKGROUND_PERCENT,
        );
        m.compute_consensus();
        if !quiet {
            eprintln!("\t\t=Final=: {}", round_line(&m));
            eprintln!("\t\tPerforming exhaustive masking of motif...");
        }

        // SequenceArray::maskMotifFromOligoArray
        m.logxform();
        let sm = ScanMotif::new(&m);
        // only sequences whose best window reaches the cutoff have sites
        let per_seq: Vec<SeqSites> = (0..full.seqs.len())
            .into_par_iter()
            .with_min_len(64)
            .map(|i| {
                let mut sites = Vec::new();
                let mut best = bests[i];
                if best >= m.threshold {
                    best = sm.all_sites(&packed, i, &full.seqs[i], p.strand, |pos, rev, _| {
                        sites.push((pos as i32, rev))
                    });
                }
                SeqSites { best, sites }
            })
            .collect();
        let mlen = len as i32;
        let mut mask: Vec<bool> = Vec::new();
        let mut touched: Vec<usize> = Vec::new();
        let mut changed: Vec<usize> = Vec::new();
        for (si, (seq, st)) in full.seqs.iter_mut().zip(&per_seq).enumerate() {
            if st.sites.is_empty() {
                continue;
            }
            changed.push(si);
            let slen = seq.s.len() as i32;
            if mask.len() < seq.s.len() {
                mask.resize(seq.s.len(), false);
            }
            let (tv, bv) = if seq.g != 0 {
                (-seq.w, 0.0)
            } else {
                (0.0, -seq.w)
            };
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
        packed.update(&full.seqs, &changed);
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
        t_mask += t1.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        d.init_pvalues(false);
        d.mismatch_enrichment(false);
        t_mis += t1.elapsed().as_secs_f64();
        seed_index = 0;
    }
    drop(d);
    drop(packed);
    drop(full);
    drop(bound);
    if !quiet {
        eprintln!(
            "\n\tTime: seed search {:.1}s, matrix optimization {:.1}s, masking {:.1}s",
            t_mis, t_opt, t_mask
        );
    }

    finalize(set, p, motifs)
}

/// Final statistics on the unmasked sequences (scoreWithKnownMotifs), then
/// sort and name the motifs.
fn finalize(set: &SeqSet, p: &Params, mut motifs: Vec<Motif>) -> Vec<Motif> {
    let quiet = p.quiet;
    let quick = p.quick_mask;
    if !quiet {
        if quick && p.final_zoops {
            eprintln!("\n\tFinalizing enrichment with proper zoops scoring...");
        } else {
            eprintln!("\n\tFinalizing Enrichment Statistics (new in v3.4)");
        }
    }
    let packed = Packed::new(&set.seqs);
    let scorer = Scorer::new(p.scoring, set.num_target, set.num_background);
    if quick && p.final_zoops {
        known::optimize(
            set,
            &packed,
            &mut motifs,
            p.strand,
            None,
            &scorer,
            known::MAX_BACKGROUND_PERCENT,
        );
    } else {
        known::enrichment(set, &packed, &mut motifs, p.strand, &scorer);
    }
    known::sort_by_logp(&mut motifs);
    for (i, m) in motifs.iter_mut().enumerate() {
        m.compute_consensus();
        m.name = format!("{}-{}", i + 1, m.consensus);
    }
    motifs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::Rng;

    fn random_table(len: usize, rv: bool, n: usize, seed: u64, whole_counts: bool) -> Oligos {
        let mut rng = Rng::new(seed);
        let mut o = Oligos::new(len, rv);
        for _ in 0..n {
            let q: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
            let (t, b) = if whole_counts {
                (rng.below(3) as f64, rng.below(3) as f64)
            } else {
                (rng.below(3) as f64, rng.below(1000) as f64 / 777.0)
            };
            o.add(&q, t, b);
        }
        o.finish();
        o.ensure_codes();
        o
    }

    fn check_fast_equals_tree(o: &Oligos, mis: usize) {
        let reach = o.in_tree();
        assert_eq!(reach, o.alive);
        let queries: Vec<Option<u32>> = (0..o.count() as u32).map(Some).collect();
        for w in [&o.nt, &o.nb] {
            let (vals, flags) = o.ball_channel(w, &reach, &queries, mis);
            for k in 1..=mis {
                for q in 0..o.count() {
                    // search_sum returns both channels; recompute this one
                    let (st, sb) = o.search_sum(&o.oseq(q), k as i32);
                    let slow = if std::ptr::eq(w, &o.nt) { st } else { sb };
                    let fast = vals[k - 1][q];
                    if flags[k - 1][q] {
                        assert!(
                            (fast - slow).abs() <= 1e-9 * slow.abs().max(1.0),
                            "len {} k {} q {}: {} vs {}",
                            o.len,
                            k,
                            q,
                            fast,
                            slow
                        );
                    } else {
                        assert_eq!(fast, slow, "len {} k {} q {}", o.len, k, q);
                    }
                }
            }
        }
    }

    #[test]
    fn neighbourhood_totals_match_tree_search() {
        // short oligos (single block), long ones (two blocks + transpose),
        // odd length (reverse complement never equals itself), one strand
        for &(len, rv, n) in &[
            (5usize, true, 600usize),
            (6, false, 2000),
            (8, true, 20000),
            (9, true, 30000),
        ] {
            for whole in [true, false] {
                let o = random_table(len, rv, n, 7 + len as u64, whole);
                check_fast_equals_tree(&o, 2);
            }
        }
        let o = random_table(8, true, 5000, 3, false);
        check_fast_equals_tree(&o, 1);
        check_fast_equals_tree(&o, 3);
    }

    #[test]
    fn totals_still_match_after_masking() {
        let mut o = random_table(8, true, 20000, 11, false);
        let mut rng = Rng::new(5);
        // zero out a third of the oligos the way masking does
        for q in 0..o.count() {
            if rng.below(3) == 0 {
                let seq = o.oseq(q).to_vec();
                let (t, b) = (o.nt[q], o.nb[q]);
                o.adjust(&seq, -t, -b);
            }
        }
        assert!(o.in_tree().iter().filter(|&&x| x).count() < o.count());
        check_fast_equals_tree(&o, 2);
    }

    /// Scoring oligos through the sorted table must give the same oligos,
    /// scores and order as HOMER's tree traversal.
    fn check_walk_equals_tree(o: &Oligos, sp: &crate::sparse::Sparse) {
        let mut rng = Rng::new(o.count() as u64);
        for round in 0..6 {
            let rows: Vec<[f64; 4]> = (0..o.len)
                .map(|_| {
                    let mut row = [0.0; 4];
                    for v in row.iter_mut() {
                        *v = 0.02 + rng.below(1000) as f64 / 1000.0;
                    }
                    if round % 2 == 0 {
                        row[rng.below(4) as usize] += 3.0;
                    }
                    row
                })
                .collect();
            let mut w = Work::new(rows);
            w.normalize();
            w.set_minimum_score([0.3, 0.05, 0.005][round % 3]);
            let tree = o.score_with_motif(&w);
            let walk = sp.score_walk(
                &o.seqs,
                &w.motif.m,
                &w.fwd_max,
                &w.rv_max,
                w.min_score,
                &o.alive,
            );
            assert_eq!(tree.len(), walk.len(), "len {} round {}", o.len, round);
            for (a, b) in tree.iter().zip(&walk) {
                assert_eq!((a.o, a.score, a.rev), *b, "len {} round {}", o.len, round);
            }
        }
    }

    fn check_sparse_equals_tree(o: &Oligos, mis: usize) {
        let alive = o.in_tree();
        assert_eq!(alive, o.alive);
        let sp = crate::sparse::Sparse::new(&o.seqs, o.len, o.rv, mis);
        check_walk_equals_tree(o, &sp);
        let queries: Vec<u32> = (0..o.count() as u32).collect();
        for j in 1..=mis {
            let got = sp.totals(&o.seqs, &o.nt, &o.nb, &alive, &queries, j);
            for q in 0..o.count() {
                let (st, sb) = o.search_sum(&o.oseq(q), j as i32);
                let (t, b, it, ib) = got[q];
                if it {
                    assert!(
                        (t - st).abs() <= 1e-9 * st.abs().max(1.0),
                        "len {} j {} q {}: {} vs {}",
                        o.len,
                        j,
                        q,
                        t,
                        st
                    );
                } else {
                    assert_eq!(t, st, "len {} j {} q {}", o.len, j, q);
                }
                if ib {
                    assert!(
                        (b - sb).abs() <= 1e-9 * sb.abs().max(1.0),
                        "len {} j {} q {}: {} vs {}",
                        o.len,
                        j,
                        q,
                        b,
                        sb
                    );
                } else {
                    assert_eq!(b, sb, "len {} j {} q {}", o.len, j, q);
                }
            }
        }
    }

    #[test]
    fn lookup_table_totals_match_tree_search() {
        // dense tables (short oligos crowd the space), sparse ones, odd
        // lengths, one strand, more parts than positions, three mismatches
        for &(len, rv, n, mis) in &[
            (4usize, true, 300usize, 2usize),
            (6, true, 3000, 2),
            (7, false, 5000, 2),
            (9, true, 30000, 2),
            (9, true, 30000, 1),
            (8, true, 8000, 3),
            (13, true, 20000, 2),
            (20, false, 5000, 2),
            (31, true, 3000, 3),
            (32, true, 3000, 2),
        ] {
            for whole in [true, false] {
                let o = random_table(len, rv, n, 100 + len as u64, whole);
                check_sparse_equals_tree(&o, mis);
            }
        }
    }

    #[test]
    fn lookup_table_totals_match_on_related_long_oligos() {
        // long random oligos have no neighbours; build families of close
        // variants (and their reverse complements) so the sums are non-trivial
        for &(len, rv) in &[
            (14usize, true),
            (16, true),
            (21, false),
            (24, true),
            (32, true),
        ] {
            let mut rng = Rng::new(len as u64);
            let mut o = Oligos::new(len, rv);
            for _ in 0..300 {
                let base: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
                for _ in 0..40 {
                    let mut q = base.clone();
                    for _ in 0..rng.below(4) {
                        let p = rng.below(len as u64) as usize;
                        q[p] = rng.below(4) as u8;
                    }
                    if rng.below(3) == 0 {
                        q = q.iter().rev().map(|&c| 3 - c).collect();
                    }
                    o.add(&q, rng.below(3) as f64, rng.below(1000) as f64 / 777.0);
                }
            }
            // near-palindromes: within reach of their own reverse complement
            for _ in 0..200 {
                let half: Vec<u8> = (0..len / 2).map(|_| rng.below(4) as u8).collect();
                let mut q = half.clone();
                if len % 2 == 1 {
                    q.push(rng.below(4) as u8);
                }
                q.extend(half.iter().rev().map(|&c| 3 - c));
                for _ in 0..rng.below(3) {
                    let p = rng.below(len as u64) as usize;
                    q[p] = rng.below(4) as u8;
                }
                o.add(&q, 1.0, 0.5);
            }
            o.finish();
            check_sparse_equals_tree(&o, 2);
            // and after masking has emptied part of the table
            for q in 0..o.count() {
                if rng.below(3) == 0 {
                    let seq = o.oseq(q).to_vec();
                    let (t, b) = (o.nt[q], o.nb[q]);
                    o.adjust(&seq, -t, -b);
                }
            }
            check_sparse_equals_tree(&o, 2);
        }
    }

    #[test]
    fn table_counts_both_strands_together() {
        let mut o = Oligos::new(4, true);
        o.add(&[0, 0, 1, 2], 1.0, 0.0); // AACG
        o.add(&[1, 2, 3, 3], 1.0, 0.5); // CGTT = reverse complement
        o.add(&[0, 1, 2, 3], 0.0, 1.0); // ACGT, its own reverse complement
        o.finish();
        assert_eq!(o.count(), 2);
        assert_eq!((o.nt[0], o.nb[0]), (2.0, 0.5));
        assert_eq!(o.find(&[1, 2, 3, 3]), Some(0));
    }

    #[test]
    fn recovers_planted_motif() {
        let mut rng = Rng::new(42);
        let motif = [2u8, 0, 3, 3, 0, 1, 0, 2]; // GATTACAG
        let mut seqs = Vec::new();
        for i in 0..900 {
            let mut s: Vec<u8> = (0..100).map(|_| rng.below(4) as u8).collect();
            let target = i < 300;
            if target && rng.below(10) < 8 {
                let at = 10 + rng.below(70) as usize;
                s[at..at + 8].copy_from_slice(&motif);
            }
            seqs.push(Seq {
                name: format!("s{}", i),
                s,
                g: target as i32,
                w: 1.0,
            });
        }
        let set = SeqSet::from_seqs(seqs);
        let mut p = Params::new(8);
        p.num_motifs = 2;
        p.quiet = true;
        let found = run(&set, &p);
        assert!(!found.is_empty());
        let top = &found[0];
        let best: Vec<u8> = top
            .m
            .iter()
            .map(|r| {
                (0..4)
                    .max_by(|&a, &b| r[a].partial_cmp(&r[b]).unwrap())
                    .unwrap() as u8
            })
            .collect();
        let rc: Vec<u8> = best.iter().rev().map(|&c| 3 - c).collect();
        let agree = |x: &[u8]| x.iter().zip(&motif).filter(|(a, b)| a == b).count();
        assert!(
            agree(&best).max(agree(&rc)) >= 6,
            "top motif was {}",
            top.consensus
        );
        assert!(top.logp < -100.0);
    }
}

/// With HOMER_RS_MEM set, report resident memory at a named point.
pub(crate) fn memdbg(tag: &str) {
    if std::env::var_os("HOMER_RS_MEM").is_none() {
        return;
    }
    let st = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let g = |k: &str| {
        st.lines()
            .find(|l| l.starts_with(k))
            .and_then(|l| l.split_whitespace().nth(1)?.parse::<u64>().ok())
            .unwrap_or(0)
            / 1024
    };
    eprintln!(
        "\tMEM {}: now {} MB, peak {} MB",
        tag,
        g("VmRSS"),
        g("VmHWM")
    );
}
