//! Fast, exact motif scanning.
//!
//! HOMER scores every window by summing log-odds one base at a time. We get
//! the same decisions much faster by first scoring windows four bases at a
//! time from lookup tables. Only windows whose table score comes within a
//! small margin of the cutoff are re-scored in HOMER's exact summation order,
//! so reported scores and hit/no-hit decisions are bit-identical.

use crate::motif::Motif;
use crate::seq::{Seq, Strand, N};

/// Far larger than any floating point reordering error in a motif score.
const MARGIN: f64 = 1e-6;

/// Sequences packed for scanning.
pub struct Packed {
    /// For each position p: 2-bit codes of bases p..p+4 packed into a byte
    /// (N or past-the-end counted as A; validity is tracked by `next_n`).
    codes4: Vec<u8>,
    /// For each position p: offset (within the sequence) of the first N at or
    /// after p, or the sequence length.
    next_n: Vec<u32>,
    offsets: Vec<usize>,
}

impl Packed {
    pub fn new(seqs: &[Seq]) -> Self {
        let total: usize = seqs.iter().map(|s| s.s.len()).sum();
        let mut codes4 = Vec::with_capacity(total);
        let mut next_n = Vec::with_capacity(total);
        let mut offsets = Vec::with_capacity(seqs.len() + 1);
        offsets.push(0);
        for seq in seqs {
            let s = &seq.s;
            let l = s.len();
            let base = codes4.len();
            codes4.resize(base + l, 0);
            next_n.resize(base + l, 0);
            let mut code = 0u8;
            let mut nn = l as u32;
            for p in (0..l).rev() {
                let c = if s[p] == N { 0 } else { s[p] };
                code = (code << 2) | c;
                codes4[base + p] = code;
                if s[p] == N {
                    nn = p as u32;
                }
                next_n[base + p] = nn;
            }
            offsets.push(base + l);
        }
        Packed { codes4, next_n, offsets }
    }

    #[inline]
    fn seq(&self, i: usize) -> (&[u8], &[u32]) {
        let (a, b) = (self.offsets[i], self.offsets[i + 1]);
        (&self.codes4[a..b], &self.next_n[a..b])
    }
}

/// A motif prepared for scanning (log-odds matrix plus lookup tables).
pub struct ScanMotif {
    pub len: usize,
    pub threshold: f64,
    m: Vec<[f64; 4]>,
    fwd: Vec<[f64; 256]>,
    rev: Vec<[f64; 256]>,
}

fn build_tables(rows: &[[f64; 4]]) -> Vec<[f64; 256]> {
    rows.chunks(4)
        .map(|chunk| {
            let mut t = [0.0f64; 256];
            for (code, slot) in t.iter_mut().enumerate() {
                let mut sum = 0.0;
                for (k, row) in chunk.iter().enumerate() {
                    sum += row[(code >> (2 * k)) & 3];
                }
                *slot = sum;
            }
            t
        })
        .collect()
}

impl ScanMotif {
    /// `motif` must already be log-transformed.
    pub fn new(motif: &Motif) -> Self {
        debug_assert!(motif.log_flag);
        let m = motif.m.clone();
        let rc: Vec<[f64; 4]> = m.iter().rev().map(|r| [r[3], r[2], r[1], r[0]]).collect();
        ScanMotif {
            len: m.len(),
            threshold: motif.threshold,
            fwd: build_tables(&m),
            rev: build_tables(&rc),
            m,
        }
    }

    #[inline]
    fn approx(tabs: &[[f64; 256]], codes: &[u8], start: usize) -> f64 {
        let mut s = 0.0;
        for (c, t) in tabs.iter().enumerate() {
            s += t[codes[start + 4 * c] as usize];
        }
        s
    }

    /// Exact forward score, HOMER summation order. Window must be N-free.
    #[inline]
    fn exact_fwd(&self, s: &[u8], i: usize) -> f64 {
        let mut score = 0.0;
        for j in 0..self.len {
            score += self.m[j][s[i + j] as usize];
        }
        score
    }

    /// Exact reverse score for the window whose last base is `i`.
    #[inline]
    fn exact_rev(&self, s: &[u8], i: usize) -> f64 {
        let mut score = 0.0;
        for j in 0..self.len {
            score += self.m[j][3 - s[i - j] as usize];
        }
        score
    }

    /// Zero-or-one-occurrence test: does any window reach the threshold?
    pub fn has_site(&self, packed: &Packed, idx: usize, seq: &Seq, strand: Strand) -> bool {
        let s = &seq.s;
        let l = s.len();
        let len = self.len;
        if len == 0 {
            return false;
        }
        if l < len {
            return false;
        }
        let (codes, next_n) = packed.seq(idx);
        let cut = self.threshold - MARGIN;
        let last = l - len;
        if strand != Strand::Neg {
            let mut i = 0;
            while i <= last {
                let nn = next_n[i] as usize;
                if nn < i + len {
                    i = nn + 1;
                    continue;
                }
                if Self::approx(&self.fwd, codes, i) >= cut && self.exact_fwd(s, i) >= self.threshold {
                    return true;
                }
                i += 1;
            }
        }
        if strand != Strand::Pos {
            let mut st = 0;
            while st <= last {
                let nn = next_n[st] as usize;
                if nn < st + len {
                    st = nn + 1;
                    continue;
                }
                if Self::approx(&self.rev, codes, st) >= cut
                    && self.exact_rev(s, st + len - 1) >= self.threshold
                {
                    return true;
                }
                st += 1;
            }
        }
        false
    }

    /// Report every site at or above the threshold, in HOMER's order (forward
    /// strand left to right, then reverse strand right to left), and return
    /// the best score seen on any window (-1e10 when there is none).
    ///
    /// `f(index, is_reverse, score)`: `index` is the window start for forward
    /// sites and the window's last base for reverse sites, as in HOMER.
    pub fn all_sites<F: FnMut(usize, bool, f64)>(
        &self,
        packed: &Packed,
        idx: usize,
        seq: &Seq,
        strand: Strand,
        mut f: F,
    ) -> f64 {
        let s = &seq.s;
        let l = s.len();
        let len = self.len;
        let mut best = -1e10f64;
        if len == 0 || l < len {
            return best;
        }
        let (codes, next_n) = packed.seq(idx);
        let last = l - len;
        if strand != Strand::Neg {
            let mut i = 0;
            while i <= last {
                let nn = next_n[i] as usize;
                if nn < i + len {
                    i = nn + 1;
                    continue;
                }
                let a = Self::approx(&self.fwd, codes, i);
                if a >= self.threshold.min(best) - MARGIN {
                    let score = self.exact_fwd(s, i);
                    if score > best {
                        best = score;
                    }
                    if score >= self.threshold {
                        f(i, false, score);
                    }
                }
                i += 1;
            }
        }
        if strand != Strand::Pos {
            let mut st = last as isize;
            while st >= 0 {
                let su = st as usize;
                if (next_n[su] as usize) < su + len {
                    st -= 1;
                    continue;
                }
                let a = Self::approx(&self.rev, codes, su);
                if a >= self.threshold.min(best) - MARGIN {
                    let i = su + len - 1;
                    let score = self.exact_rev(s, i);
                    if score > best {
                        best = score;
                    }
                    if score >= self.threshold {
                        f(i, true, score);
                    }
                }
                st -= 1;
            }
        }
        best
    }
}
