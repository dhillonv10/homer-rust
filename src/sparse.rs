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

use rayon::prelude::*;

enum Keys {
    U32(Vec<u32>),
    U64(Vec<u64>),
}

/// Flag on an entry id: the entry is the reverse complement of the oligo.
const RC: u32 = 1 << 31;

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
    tables: Vec<Table>,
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
        let (a, b) = (self.starts[prefix] as usize, self.starts[prefix + 1] as usize);
        if a == b {
            return None;
        }
        let lo = pc & ((1u64 << self.lo_bits) - 1);
        match &self.keys {
            Keys::U32(k) => {
                let lo = lo as u32;
                let s = &k[a..b];
                if s.len() <= 8 {
                    s.iter().position(|&v| v == lo).map(|i| self.ids[a + i])
                } else {
                    s.binary_search(&lo).ok().map(|i| self.ids[a + i])
                }
            }
            Keys::U64(k) => {
                let s = &k[a..b];
                if s.len() <= 8 {
                    s.iter().position(|&v| v == lo).map(|i| self.ids[a + i])
                } else {
                    s.binary_search(&lo).ok().map(|i| self.ids[a + i])
                }
            }
        }
    }

    #[inline]
    fn key(&self, e: usize) -> u64 {
        match &self.keys {
            Keys::U32(k) => k[e] as u64,
            Keys::U64(k) => k[e],
        }
    }
}

/// One query's totals: (target, background, inexact target, inexact background).
pub type Totals = (f64, f64, bool, bool);

impl Sparse {
    /// `seqs`: all oligos, `len` bases each (codes 0..=3). With `rv`, an
    /// oligo also matches through its reverse complement.
    pub fn new(seqs: &[u8], len: usize, rv: bool, max_mis: usize) -> Sparse {
        assert!(len >= 1 && len <= 32);
        let n = seqs.len() / len;
        let parts = max_mis + 1;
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
        let entries_est = if rv { 2 * n } else { n };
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
                fn rec(rest: &[usize], part_of: &[usize], k: usize, from: usize, depth: usize, pick: &mut Vec<usize>, flat: &mut Vec<u8>) {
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
            let mut t = Table { shift, lo_bits, starts: Vec::new(), keys: Keys::U32(Vec::new()), ids: Vec::new(), sets };
            let mut entries: Vec<(u64, u32)> = (0..n)
                .into_par_iter()
                .with_min_len(4096)
                .flat_map_iter(|o| {
                    let f = pack(&seqs[o * len..(o + 1) * len]);
                    let first = (t.reorder(f, len), o as u32);
                    let second = if rv {
                        let r = revcomp(f, len);
                        (r != f).then(|| (t.reorder(r, len), o as u32 | RC))
                    } else {
                        None
                    };
                    std::iter::once(first).chain(second)
                })
                .collect();
            entries.par_sort_unstable();
            let mut starts = vec![0u32; (1usize << (2 * ib)) + 1];
            for &(pc, _) in &entries {
                starts[(pc >> lo_bits) as usize + 1] += 1;
            }
            for i in 1..starts.len() {
                starts[i] += starts[i - 1];
            }
            let mask = if lo_bits == 0 { 0 } else { (1u64 << lo_bits) - 1 };
            t.keys = if lo_bits <= 32 {
                Keys::U32(entries.iter().map(|&(pc, _)| (pc & mask) as u32).collect())
            } else {
                Keys::U64(entries.iter().map(|&(pc, _)| pc & mask).collect())
            };
            t.ids = entries.iter().map(|&(_, id)| id).collect();
            t.starts = starts;
            tables.push(t);
        }
        Sparse { len, tables, max_mis }
    }

    /// Totals within `j` mismatches for the oligos with a slot in `slot_of`
    /// (`u32::MAX` = not wanted). `alive` marks oligos that may be counted.
    /// A flag is set when a value that is not a multiple of 2^-20 went into
    /// the total, i.e. when the last bits may depend on summation order.
    pub fn totals(&self, nt: &[f64], nb: &[f64], alive: &[bool], slot_of: &[u32], num_slots: usize, j: usize) -> Vec<Totals> {
        assert!(j >= 1 && j <= self.max_mis);
        let len = self.len;
        let dyadic = |v: f64| (v * 1048576.0).fract() == 0.0;
        let bounded = |w: &[f64]| (0..w.len()).into_par_iter().filter(|&o| alive[o]).map(|o| w[o].abs()).sum::<f64>() < 1e9;
        let (ok_t, ok_b) = (bounded(nt), bounded(nb));
        let mut acc: Vec<Totals> = vec![(0.0, 0.0, false, false); num_slots];
        for t in &self.tables {
            let prefixes = t.starts.len() - 1;
            let chunk = (prefixes / (rayon::current_num_threads() * 16)).max(1);
            let parts: Vec<Vec<(u32, Totals)>> = (0..prefixes)
                .into_par_iter()
                .chunks(chunk)
                .map(|range| {
                    let mut out: Vec<(u32, Totals)> = Vec::new();
                    for prefix in range {
                        for e in t.starts[prefix] as usize..t.starts[prefix + 1] as usize {
                            let id = t.ids[e];
                            if id & RC != 0 {
                                continue;
                            }
                            let slot = slot_of[id as usize];
                            if slot == u32::MAX {
                                continue;
                            }
                            let pc = ((prefix as u64) << t.lo_bits) | t.key(e);
                            // original code of the query
                            let mut c = 0u64;
                            for (i, &sh) in t.shift.iter().enumerate() {
                                c |= ((pc >> sh) & 3) << (2 * (len - 1 - i));
                            }
                            let (mut st, mut sb, mut it, mut ib) = (0.0f64, 0.0f64, false, false);
                            let mut visit = |pc2: u64, c2: u64| {
                                let Some(id2) = t.lookup(pc2) else { return };
                                let o2 = (id2 & !RC) as usize;
                                if !alive[o2] {
                                    return;
                                }
                                // an oligo within reach in both orientations
                                // is counted through its forward entry
                                if id2 & RC != 0 && ham(c, revcomp(c2, len)) <= j {
                                    return;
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
                                            let (sp, so) = (t.shift[p as usize], 2 * (len - 1 - p as usize) as u32);
                                            for x in 1..4u64 {
                                                visit(pc ^ (x << sp), c ^ (x << so));
                                            }
                                        }
                                    }
                                    2 => {
                                        for pq in flat.chunks_exact(2) {
                                            let (p, q) = (pq[0] as usize, pq[1] as usize);
                                            let (sp, so) = (t.shift[p], 2 * (len - 1 - p) as u32);
                                            let (sq, soq) = (t.shift[q], 2 * (len - 1 - q) as u32);
                                            for x in 1..4u64 {
                                                let (pc1, c1) = (pc ^ (x << sp), c ^ (x << so));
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
                                                let (mut pc2, mut c2, mut rem) = (pc, c, combo);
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
        // the query itself
        for (o, &slot) in slot_of.iter().enumerate() {
            if slot != u32::MAX && alive[o] {
                let a = &mut acc[slot as usize];
                a.0 += nt[o];
                a.1 += nb[o];
                a.2 |= nt[o] != 0.0 && !(ok_t && dyadic(nt[o]));
                a.3 |= nb[o] != 0.0 && !(ok_b && dyadic(nb[o]));
            }
        }
        acc
    }

    pub fn bytes(&self) -> usize {
        self.tables
            .iter()
            .map(|t| {
                t.starts.len() * 4
                    + t.ids.len() * 4
                    + match &t.keys {
                        Keys::U32(k) => k.len() * 4,
                        Keys::U64(k) => k.len() * 8,
                    }
            })
            .sum()
    }
}
