//! Mismatch-neighbourhood totals for long oligos.
//!
//! For each query oligo we need the total count of all oligos within `j`
//! mismatches of it in either orientation. Enumerating the neighbours of a
//! query and looking each one up is simple but, done naively, every lookup is
//! a cache miss in a table of millions of oligos.
//!
//! Here the oligo positions are split into `mis + 1` parts. Any set of at
//! most `mis` mismatch positions leaves at least one part untouched, so each
//! neighbour agrees with the query on a whole part. For each part there is a
//! table of all oligos sorted with that part's bases first; a neighbour that
//! keeps the part lies in the same stretch of the table as the query. Queries
//! are processed in table order, so the lookups stay inside the cache.
//!
//! Memory is proportional to the number of distinct oligos, not 4^length.
//!
//! The first table is in plain alphabetical order, which also makes it a
//! compact stand-in for HOMER's oligo tree when scoring oligos with a motif
//! (`score_walk`).

use rayon::prelude::*;

/// The low bits of each entry's reordered code, in the narrowest type that
/// holds them (`None`: the index alone identifies the entry).
enum Keys {
    None,
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
    U64(Vec<u64>),
}

impl Keys {
    fn build(lo_bits: u32, it: impl Iterator<Item = u64>) -> Keys {
        match lo_bits {
            0 => Keys::None,
            1..=8 => Keys::U8(it.map(|v| v as u8).collect()),
            9..=16 => Keys::U16(it.map(|v| v as u16).collect()),
            17..=32 => Keys::U32(it.map(|v| v as u32).collect()),
            _ => Keys::U64(it.collect()),
        }
    }

    #[inline]
    fn get(&self, e: usize) -> u64 {
        match self {
            Keys::None => 0,
            Keys::U8(k) => k[e] as u64,
            Keys::U16(k) => k[e] as u64,
            Keys::U32(k) => k[e] as u64,
            Keys::U64(k) => k[e],
        }
    }

    /// Entry in a..b (sorted) whose key is `lo`.
    #[inline]
    fn find(&self, a: usize, b: usize, lo: u64) -> Option<usize> {
        macro_rules! search {
            ($k:expr, $lo:expr) => {{
                let s = &$k[a..b];
                if s.len() <= 8 {
                    s.iter().position(|&v| v == $lo).map(|i| a + i)
                } else {
                    s.binary_search(&$lo).ok().map(|i| a + i)
                }
            }};
        }
        match self {
            Keys::None => Some(a),
            Keys::U8(k) => search!(k, lo as u8),
            Keys::U16(k) => search!(k, lo as u16),
            Keys::U32(k) => search!(k, lo as u32),
            Keys::U64(k) => search!(k, lo),
        }
    }
}

/// 2-bit packed oligos (first base in the top digit), four or eight bytes
/// each depending on the oligo length.
pub enum Codes {
    U32(Vec<u32>),
    U64(Vec<u64>),
}

impl Codes {
    pub fn new(len: usize) -> Codes {
        if len <= 16 {
            Codes::U32(Vec::new())
        } else {
            Codes::U64(Vec::new())
        }
    }
    #[inline]
    pub fn push(&mut self, code: u64) {
        match self {
            Codes::U32(v) => v.push(code as u32),
            Codes::U64(v) => v.push(code),
        }
    }
    #[inline]
    pub fn get(&self, o: usize) -> u64 {
        match self {
            Codes::U32(v) => v[o] as u64,
            Codes::U64(v) => v[o],
        }
    }
    pub fn count(&self) -> usize {
        match self {
            Codes::U32(v) => v.len(),
            Codes::U64(v) => v.len(),
        }
    }
    pub fn shrink_to_fit(&mut self) {
        match self {
            Codes::U32(v) => v.shrink_to_fit(),
            Codes::U64(v) => v.shrink_to_fit(),
        }
    }
    pub fn bytes(&self) -> usize {
        match self {
            Codes::U32(v) => v.len() * 4,
            Codes::U64(v) => v.len() * 8,
        }
    }
}

struct Table {
    /// Shift of each oligo position's 2-bit digit in the reordered code.
    shift: Vec<u32>,
    /// Number of low bits of the reordered code stored per entry; the rest
    /// index `starts`.
    lo_bits: u32,
    starts: Vec<u32>,
    keys: Keys,
    ids: Vec<u32>,
    /// sets[s-1]: position sets of size s handled by this table, flattened.
    sets: Vec<Vec<u8>>,
}

pub struct Sparse {
    len: usize,
    rv: bool,
    /// Digits of the reordered code that index `starts`.
    ib: usize,
    tables: Vec<Table>,
    /// Mismatches `totals` can answer (0: only the alphabetical table).
    pub max_mis: usize,
}

#[inline]
fn ham(a: u64, b: u64) -> usize {
    let x = a ^ b;
    ((x | (x >> 1)) & 0x5555_5555_5555_5555).count_ones() as usize
}

/// Reverse complement of a 2-bit packed oligo (first base in the top digit).
#[inline]
pub fn revcomp(code: u64, len: usize) -> u64 {
    let mut x = !code;
    x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    x = x.swap_bytes();
    x >> (64 - 2 * len)
}

#[inline]
pub fn pack(seq: &[u8]) -> u64 {
    let mut c = 0u64;
    for &b in seq {
        c = (c << 2) | b as u64;
    }
    c
}

impl Table {
    #[inline]
    fn reorder(&self, code: u64, len: usize) -> u64 {
        let mut out = 0u64;
        for (i, &sh) in self.shift.iter().enumerate() {
            out |= ((code >> (2 * (len - 1 - i))) & 3) << sh;
        }
        out
    }

    #[inline]
    fn lookup(&self, pc: u64) -> Option<u32> {
        let prefix = (pc >> self.lo_bits) as usize;
        let (a, b) = (
            self.starts[prefix] as usize,
            self.starts[prefix + 1] as usize,
        );
        if a == b {
            return None;
        }
        let lo = pc & ((1u64 << self.lo_bits) - 1);
        self.keys.find(a, b, lo).map(|e| self.ids[e])
    }
}

/// One query's totals: (target, background, inexact target, inexact background).
pub type Totals = (f64, f64, bool, bool);

impl Sparse {
    /// `codes`: all oligos, `len` bases each. With `rv`, an oligo also
    /// matches through its reverse complement.
    pub fn new(codes: &Codes, len: usize, rv: bool, max_mis: usize) -> Sparse {
        assert!(len >= 1 && len <= 32);
        let n = codes.count();
        let parts = max_mis + 1;
        let _ = rv;
        // contiguous parts, sizes as equal as possible
        let mut part_of = vec![0usize; len];
        let mut bounds = vec![0usize];
        for k in 0..parts {
            let size = len / parts + usize::from(k < len % parts);
            let start = *bounds.last().unwrap();
            for p in start..start + size {
                part_of[p] = k;
            }
            bounds.push(start + size);
        }
        let entries_est = n;
        let mut ib = 4usize;
        while ib < 12 && (1usize << (2 * (ib + 1))) <= entries_est.max(1) {
            ib += 1;
        }
        let ib = ib.min(len);
        let lo_bits = 2 * (len - ib) as u32;
        let mut tables = Vec::new();
        for k in 0..parts {
            // this part's positions first, then the others
            let mut order: Vec<usize> = (bounds[k]..bounds[k + 1]).collect();
            order.extend((0..len).filter(|&p| part_of[p] != k));
            let mut shift = vec![0u32; len];
            for (rank, &p) in order.iter().enumerate() {
                shift[p] = 2 * (len - 1 - rank) as u32;
            }
            // position sets this table answers: disjoint from its own part
            // and touching every earlier part
            let rest: Vec<usize> = (0..len).filter(|&p| part_of[p] != k).collect();
            let mut sets: Vec<Vec<u8>> = Vec::new();
            for s in 1..=max_mis {
                let mut flat = Vec::new();
                let mut pick = vec![0usize; s];
                fn rec(
                    rest: &[usize],
                    part_of: &[usize],
                    k: usize,
                    from: usize,
                    depth: usize,
                    pick: &mut Vec<usize>,
                    flat: &mut Vec<u8>,
                ) {
                    if depth == pick.len() {
                        let mut hit = vec![false; k];
                        for &p in pick.iter() {
                            if part_of[p] < k {
                                hit[part_of[p]] = true;
                            }
                        }
                        if hit.iter().all(|&h| h) {
                            flat.extend(pick.iter().map(|&p| p as u8));
                        }
                        return;
                    }
                    for i in from..rest.len() {
                        pick[depth] = rest[i];
                        rec(rest, part_of, k, i + 1, depth + 1, pick, flat);
                    }
                }
                rec(&rest, &part_of, k, 0, 0, &mut pick, &mut flat);
                sets.push(flat);
            }
            let mut t = Table {
                shift,
                lo_bits,
                starts: Vec::new(),
                keys: Keys::None,
                ids: Vec::new(),
                sets,
            };
            // (reordered code, oligo) sorted by code; one word per entry
            // when both fit
            let small = 2 * len + 32 <= 64;
            let mut one: Vec<u64> = Vec::new();
            let mut two: Vec<(u64, u32)> = Vec::new();
            if small {
                one = (0..n)
                    .into_par_iter()
                    .with_min_len(4096)
                    .map(|o| (t.reorder(codes.get(o), len) << 32) | o as u64)
                    .collect();
                one.par_sort_unstable();
            } else {
                two = (0..n)
                    .into_par_iter()
                    .with_min_len(4096)
                    .map(|o| (t.reorder(codes.get(o), len), o as u32))
                    .collect();
                two.par_sort_unstable();
            }
            let entry = |e: usize| -> (u64, u32) {
                if small {
                    (one[e] >> 32, one[e] as u32)
                } else {
                    two[e]
                }
            };
            let mut starts = vec![0u32; (1usize << (2 * ib)) + 1];
            for e in 0..n {
                starts[(entry(e).0 >> lo_bits) as usize + 1] += 1;
            }
            for i in 1..starts.len() {
                starts[i] += starts[i - 1];
            }
            let mask = if lo_bits == 0 {
                0
            } else {
                (1u64 << lo_bits) - 1
            };
            t.keys = Keys::build(lo_bits, (0..n).map(|e| entry(e).0 & mask));
            t.ids = (0..n).map(|e| entry(e).1).collect();
            t.starts = starts;
            tables.push(t);
        }
        Sparse {
            len,
            rv,
            ib,
            tables,
            max_mis,
        }
    }

    /// Totals within `j` mismatches for each oligo listed in `queries`
    /// (result i belongs to queries[i]). `alive` marks oligos that may be
    /// counted. A flag is set when a value that is not a multiple of 2^-20
    /// went into the total, i.e. when the last bits may depend on summation
    /// order.
    pub fn totals(
        &self,
        codes: &Codes,
        nt: &[f64],
        nb: &[f64],
        alive: &[bool],
        queries: &[u32],
        j: usize,
    ) -> Vec<Totals> {
        assert!(j >= 1 && j <= self.max_mis);
        let len = self.len;
        let dyadic = |v: f64| (v * 1048576.0).fract() == 0.0;
        let bounded = |w: &[f64]| {
            (0..w.len())
                .into_par_iter()
                .filter(|&o| alive[o])
                .map(|o| w[o].abs())
                .sum::<f64>()
                < 1e9
        };
        let (ok_t, ok_b) = (bounded(nt), bounded(nb));
        let mut acc: Vec<Totals> = vec![(0.0, 0.0, false, false); queries.len()];
        for t in &self.tables {
            // visit the queries in table order so neighbouring lookups share
            // cache lines
            // (reordered code, slot, or slot | RC for the reverse complement)
            const RC: u32 = 1 << 31;
            let rv = self.rv;
            // a block of queries at a time, to bound the working memory
            for (block, some) in queries.chunks(1 << 19).enumerate() {
                let mut order: Vec<(u64, u32)> = some
                    .par_iter()
                    .enumerate()
                    .with_min_len(4096)
                    .flat_map_iter(|(slot, &o)| {
                        let slot = slot + (block << 19);
                        let o = o as usize;
                        let f = codes.get(o);
                        let first = (t.reorder(f, len), slot as u32);
                        let second = if rv {
                            let r = revcomp(f, len);
                            (r != f).then(|| (t.reorder(r, len), slot as u32 | RC))
                        } else {
                            None
                        };
                        std::iter::once(first).chain(second)
                    })
                    .collect();
                order.par_sort_unstable();
                // in batches, so the per-point results never take much memory
                for big in order.chunks(1 << 20) {
                    let chunk = (big.len() / (rayon::current_num_threads() * 16)).max(256);
                    let parts: Vec<Vec<(u32, Totals)>> = big
                        .par_chunks(chunk)
                        .map(|range| {
                            let mut out: Vec<(u32, Totals)> = Vec::with_capacity(range.len());
                            {
                                for &(pc, slot) in range {
                                    // original code of this query point
                                    let mut c = 0u64;
                                    for (i, &sh) in t.shift.iter().enumerate() {
                                        c |= ((pc >> sh) & 3) << (2 * (len - 1 - i));
                                    }
                                    // For the reverse-complement point: the query
                                    // itself, to leave out oligos already counted
                                    // from the forward point.
                                    let fwd = if slot & RC != 0 {
                                        Some(revcomp(c, len))
                                    } else {
                                        None
                                    };
                                    let slot = slot & !RC;
                                    let (mut st, mut sb, mut it, mut ib) =
                                        (0.0f64, 0.0f64, false, false);
                                    let mut visit = |pc2: u64, c2: u64| {
                                        let Some(id2) = t.lookup(pc2) else { return };
                                        let o2 = id2 as usize;
                                        if !alive[o2] {
                                            return;
                                        }
                                        if let Some(q) = fwd {
                                            if ham(q, c2) <= j {
                                                return;
                                            }
                                        }
                                        let (vt, vb) = (nt[o2], nb[o2]);
                                        st += vt;
                                        sb += vb;
                                        it |= vt != 0.0 && !(ok_t && dyadic(vt));
                                        ib |= vb != 0.0 && !(ok_b && dyadic(vb));
                                    };
                                    for s in 1..=j {
                                        let flat = &t.sets[s - 1];
                                        match s {
                                            1 => {
                                                for &p in flat.iter() {
                                                    let (sp, so) = (
                                                        t.shift[p as usize],
                                                        2 * (len - 1 - p as usize) as u32,
                                                    );
                                                    for x in 1..4u64 {
                                                        visit(pc ^ (x << sp), c ^ (x << so));
                                                    }
                                                }
                                            }
                                            2 => {
                                                for pq in flat.chunks_exact(2) {
                                                    let (p, q) = (pq[0] as usize, pq[1] as usize);
                                                    let (sp, so) =
                                                        (t.shift[p], 2 * (len - 1 - p) as u32);
                                                    let (sq, soq) =
                                                        (t.shift[q], 2 * (len - 1 - q) as u32);
                                                    for x in 1..4u64 {
                                                        let (pc1, c1) =
                                                            (pc ^ (x << sp), c ^ (x << so));
                                                        for y in 1..4u64 {
                                                            visit(pc1 ^ (y << sq), c1 ^ (y << soq));
                                                        }
                                                    }
                                                }
                                            }
                                            _ => {
                                                let combos = 3usize.pow(s as u32);
                                                for set in flat.chunks_exact(s) {
                                                    for combo in 0..combos {
                                                        let (mut pc2, mut c2, mut rem) =
                                                            (pc, c, combo);
                                                        for &p in set {
                                                            let x = (rem % 3) as u64 + 1;
                                                            rem /= 3;
                                                            pc2 ^= x << t.shift[p as usize];
                                                            c2 ^= x << (2 * (len - 1 - p as usize));
                                                        }
                                                        visit(pc2, c2);
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    out.push((slot, (st, sb, it, ib)));
                                }
                            }
                            out
                        })
                        .collect();
                    for (slot, (st, sb, it, ib)) in parts.into_iter().flatten() {
                        let a = &mut acc[slot as usize];
                        a.0 += st;
                        a.1 += sb;
                        a.2 |= it;
                        a.3 |= ib;
                    }
                }
            }
        }
        // the query itself
        for (slot, &o) in queries.iter().enumerate() {
            let o = o as usize;
            if alive[o] {
                let a = &mut acc[slot];
                a.0 += nt[o];
                a.1 += nb[o];
                a.2 |= nt[o] != 0.0 && !(ok_t && dyadic(nt[o]));
                a.3 |= nb[o] != 0.0 && !(ok_b && dyadic(nb[o]));
            }
        }
        acc
    }

    /// Every live oligo that HOMER's tree traversal would reach when scoring
    /// oligos against log-odds matrix `m` with cutoff `min_score`, with its
    /// score in the better orientation, in HOMER's (alphabetical) order.
    ///
    /// HOMER walks its prefix tree, giving up on a branch once neither
    /// orientation can still reach the cutoff, and reports an oligo as soon
    /// as the walk arrives at its leaf, which sits where its prefix becomes
    /// unique. A range of the sorted table that holds a single oligo is such
    /// a leaf, so the same walk can be done over the table.
    pub fn score_walk(
        &self,
        codes: &Codes,
        m: &[[f64; 4]],
        fwd_max: &[f64],
        rv_max: &[f64],
        min_score: f64,
        alive: &[bool],
    ) -> Vec<(u32, f64, bool)> {
        let t = &self.tables[0];
        let n = t.ids.len();
        let w = Walk {
            sp: self,
            t,
            codes,
            m,
            fwd_max,
            rv_max,
            min_score,
            alive,
        };
        if self.len < 3 || self.ib < 2 || n < 50_000 {
            let mut out = Vec::new();
            w.node(0, 0, 0, n, 0.0, 0.0, &mut out);
            return out;
        }
        // the 16 two-base prefixes independently, joined in order
        let parts: Vec<Vec<(u32, f64, bool)>> = (0..16usize)
            .into_par_iter()
            .map(|ab| {
                let mut out = Vec::new();
                let (a, b) = (ab >> 2, ab & 3);
                w.child(
                    0,
                    0,
                    0,
                    n,
                    0.0,
                    0.0,
                    a,
                    &mut |s, prefix, lo, hi, f, r, out: &mut Vec<(u32, f64, bool)>| {
                        w.child(
                            s,
                            prefix,
                            lo,
                            hi,
                            f,
                            r,
                            b,
                            &mut |s, prefix, lo, hi, f, r, out: &mut Vec<(u32, f64, bool)>| {
                                w.node(s, prefix, lo, hi, f, r, out)
                            },
                            out,
                        );
                    },
                    &mut out,
                );
                out
            })
            .collect();
        parts.concat()
    }
}

struct Walk<'a> {
    sp: &'a Sparse,
    t: &'a Table,
    codes: &'a Codes,
    m: &'a [[f64; 4]],
    fwd_max: &'a [f64],
    rv_max: &'a [f64],
    min_score: f64,
    alive: &'a [bool],
}

type Hits = Vec<(u32, f64, bool)>;

impl Walk<'_> {
    /// All four extensions of a prefix of `s` bases covering entries lo..hi.
    fn node(&self, s: usize, prefix: usize, lo: usize, hi: usize, f: f64, r: f64, out: &mut Hits) {
        for a in 0..4 {
            self.child(
                s,
                prefix,
                lo,
                hi,
                f,
                r,
                a,
                &mut |s, prefix, lo, hi, f, r, out: &mut Hits| {
                    self.node(s, prefix, lo, hi, f, r, out)
                },
                out,
            );
        }
    }

    /// Extend the prefix by base `a`: prune, report a leaf, or hand the
    /// narrower range to `deeper`.
    #[inline]
    fn child(
        &self,
        s: usize,
        prefix: usize,
        lo: usize,
        hi: usize,
        f: f64,
        r: f64,
        a: usize,
        deeper: &mut dyn FnMut(usize, usize, usize, usize, f64, f64, &mut Hits),
        out: &mut Hits,
    ) {
        let len = self.sp.len;
        let rv = self.sp.rv;
        let rpos = len - 1 - s;
        let mut f = f + self.m[s][a];
        let mut r = r + self.m[rpos][3 - a];
        if s < len - 1
            && f + self.fwd_max[s + 1] < self.min_score
            && (!rv || r + self.rv_max[rpos - 1] < self.min_score)
        {
            return;
        }
        let ib = self.sp.ib;
        let t = self.t;
        let prefix = (prefix << 2) | a;
        // entries whose first s+1 bases are `prefix`
        let (lo, hi) = if s < ib {
            let sh = 2 * (ib - s - 1);
            (
                t.starts[prefix << sh] as usize,
                t.starts[(prefix + 1) << sh] as usize,
            )
        } else {
            let sh = 2 * (len - 1 - s) as u32;
            let digit = |e: usize| (t.keys.get(e) >> sh) & 3;
            let mut x = lo;
            while x < hi && digit(x) < a as u64 {
                x += 1;
            }
            let mut y = x;
            while y < hi && digit(y) == a as u64 {
                y += 1;
            }
            (x, y)
        };
        if lo == hi {
            return;
        }
        if hi - lo == 1 {
            let o = t.ids[lo] as usize;
            if !self.alive[o] {
                return;
            }
            let code = self.codes.get(o);
            for i in s + 1..len {
                let bp = ((code >> (2 * (len - 1 - i))) & 3) as usize;
                f += self.m[i][bp];
                r += self.m[len - 1 - i][3 - bp];
            }
            let (score, rev) = if f < r && rv { (r, true) } else { (f, false) };
            out.push((o as u32, score, rev));
            return;
        }
        deeper(s + 1, prefix, lo, hi, f, r, out);
    }
}
