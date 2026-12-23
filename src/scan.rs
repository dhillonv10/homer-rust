//! Fast, exact motif scanning.
//!
//! HOMER scores every window by summing log-odds one base at a time. We get
//! the same decisions much faster by first scoring windows four bases at a
//! time from lookup tables. Only windows whose table score comes within a
//! small margin of the cutoff are re-scored in HOMER's exact summation order,
//! so reported scores and hit/no-hit decisions are bit-identical.

use crate::motif::Motif;
use crate::seq::{N, Seq, Strand};

/// Far larger than any floating point reordering error in a motif score.
const MARGIN: f64 = 1e-6;

/// Sequences packed for scanning.
pub struct Packed {
    /// For each position p: 2-bit codes of bases p..p+4 packed into a byte
    /// (N or past-the-end counted as A; validity is tracked by `next_n`).
    codes4: Vec<u8>,
    /// For each position p: number of N-free bases from p to the next N or
    /// the end of the sequence, capped at 255.
    next_n: Vec<u8>,
    offsets: Vec<usize>,
    /// For each position p: 2-bit codes of bases p..p+8 packed into a u16.
    codes8: Vec<u16>,
    /// N-free runs (start, end) within each sequence.
    segs: Vec<(u32, u32)>,
    seg_offsets: Vec<usize>,
}

impl Packed {
    pub fn new(seqs: &[Seq]) -> Self {
        let total: usize = seqs.iter().map(|s| s.s.len()).sum();
        let mut offsets = Vec::with_capacity(seqs.len() + 1);
        offsets.push(0);
        for seq in seqs {
            offsets.push(offsets.last().unwrap() + seq.s.len());
        }
        let mut p = Packed {
            codes4: vec![0; total],
            next_n: vec![0; total],
            offsets,
            codes8: vec![0; total],
            segs: Vec::new(),
            seg_offsets: Vec::new(),
        };
        for (i, seq) in seqs.iter().enumerate() {
            p.pack_seq(i, &seq.s);
        }
        p.rebuild_segments();
        p
    }

    fn pack_seq(&mut self, i: usize, s: &[u8]) {
        let base = self.offsets[i];
        let l = s.len();
        let mut code = 0u16;
        let mut nn = l as u32;
        for p in (0..l).rev() {
            let c = if s[p] == N { 0 } else { s[p] };
            code = (code << 2) | c as u16;
            self.codes4[base + p] = code as u8;
            self.codes8[base + p] = code;
            if s[p] == N {
                nn = p as u32;
            }
            self.next_n[base + p] = (nn as usize - p).min(255) as u8;
        }
    }

    fn rebuild_segments(&mut self) {
        self.segs.clear();
        self.seg_offsets.clear();
        self.seg_offsets.push(0);
        for i in 0..self.offsets.len() - 1 {
            let base = self.offsets[i];
            let l = self.offsets[i + 1] - base;
            let mut p = 0;
            while p < l {
                let mut end = p;
                while end < l {
                    let d = self.next_n[base + end] as usize;
                    end += d;
                    if d < 255 {
                        break;
                    }
                }
                if end == p {
                    p += 1;
                    continue;
                }
                self.segs.push((p as u32, end as u32));
                p = end;
            }
            self.seg_offsets.push(self.segs.len());
        }
    }

    /// Re-pack the sequences listed in `changed` after their bases were
    /// edited in place (lengths must be unchanged).
    pub fn update(&mut self, seqs: &[Seq], changed: &[usize]) {
        for &i in changed {
            self.pack_seq(i, &seqs[i].s);
        }
        self.rebuild_segments();
    }

    #[inline]
    fn seq(&self, i: usize) -> (&[u8], &[u8]) {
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
    /// Prefilter: for the 8-mer at `pre_off` within a window, bit 0 set if a
    /// forward hit is still possible, bit 1 if a reverse hit is.
    pre: Box<[u8; 65536]>,
    pre_off: usize,
}

/// Table of summed scores for every 8-mer over up to 8 matrix rows.
fn table8(rows: &[[f64; 4]]) -> Vec<f64> {
    let lo = build_tables(&rows[..rows.len().min(4)]);
    let hi = if rows.len() > 4 {
        build_tables(&rows[4..])
    } else {
        Vec::new()
    };
    let mut t = vec![0.0f64; 65536];
    for (code, slot) in t.iter_mut().enumerate() {
        let mut v = lo[0][code & 255];
        if let Some(h) = hi.first() {
            v += h[code >> 8];
        }
        *slot = v;
    }
    t
}

fn row_max(r: &[f64; 4]) -> f64 {
    r.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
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
        let len = m.len();
        let mut pre = vec![0u8; 65536].into_boxed_slice();
        let mut pre_off = 0;
        if len > 0 {
            let span = len.min(8);
            // Pick the window offset whose 8 columns are most selective on
            // both strands (largest spread between best and average score).
            let info = |rows: &[[f64; 4]]| -> f64 {
                rows.iter()
                    .map(|r| row_max(r) - (r[0] + r[1] + r[2] + r[3]) / 4.0)
                    .sum()
            };
            let mut best = f64::NEG_INFINITY;
            for o in 0..=(len - span) {
                let v = info(&m[o..o + span]).min(info(&rc[o..o + span]));
                if v > best {
                    best = v;
                    pre_off = o;
                }
            }
            let cut = motif.threshold - MARGIN;
            for (bit, rows) in [(1u8, &m), (2u8, &rc)] {
                let rest: f64 = rows
                    .iter()
                    .enumerate()
                    .filter(|(p, _)| *p < pre_off || *p >= pre_off + span)
                    .map(|(_, r)| row_max(r))
                    .sum();
                let t = table8(&rows[pre_off..pre_off + span]);
                for (code, v) in t.iter().enumerate() {
                    if v + rest >= cut {
                        pre[code] |= bit;
                    }
                }
            }
        }
        ScanMotif {
            len,
            threshold: motif.threshold,
            fwd: build_tables(&m),
            rev: build_tables(&rc),
            pre: pre.try_into().unwrap(),
            pre_off,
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
        let len = self.len;
        if len == 0 || s.len() < len {
            return false;
        }
        let base = packed.offsets[idx];
        let codes = &packed.codes8[base..packed.offsets[idx + 1]];
        let mask = match strand {
            Strand::Pos => 1u8,
            Strand::Neg => 2u8,
            Strand::Both => 3u8,
        };
        let pre = &self.pre;
        let off = self.pre_off;
        for &(a, b) in &packed.segs[packed.seg_offsets[idx]..packed.seg_offsets[idx + 1]] {
            let (a, b) = (a as usize, b as usize);
            if b - a < len {
                continue;
            }
            let window = &codes[a + off..b - len + 1 + off];
            for (k, &code) in window.iter().enumerate() {
                let flags = pre[code as usize] & mask;
                if flags != 0 {
                    let i = a + k;
                    if flags & 1 != 0 && self.exact_fwd(s, i) >= self.threshold {
                        return true;
                    }
                    if flags & 2 != 0 && self.exact_rev(s, i + len - 1) >= self.threshold {
                        return true;
                    }
                }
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
                let run = next_n[i] as usize;
                if run < len.min(255) || (len > 255 && s[i..i + len].contains(&N)) {
                    i += run.min(len - 1) + 1;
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
                if (next_n[su] as usize) < len.min(255)
                    || (len > 255 && s[su..su + len].contains(&N))
                {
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
