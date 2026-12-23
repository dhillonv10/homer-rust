//! HOMER's mappability files (`-uniqmap <directory>`): one bit per
//! position and strand in `<chr>.p.uniqmap` / `<chr>.n.uniqmap`, and the
//! totals in `uniqMapStats.txt`.

use std::fs;

pub struct UniqMap {
    pub size: u32,
    pub max_index: usize,
    pub p: Vec<u8>,
    pub n: Vec<u8>,
    pub num_mappable: i64,
}

/// (mappable positions, genome size) from the `genome` line of the stats
/// file, both counted over the two strands.
pub fn stats(dir: &str) -> Option<(i64, i64)> {
    let path = format!("{}/uniqMapStats.txt", dir);
    let Ok(text) = fs::read_to_string(&path) else {
        eprintln!("Could not open mappability stat file {}", path);
        return None;
    };
    let mut out = None;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0].starts_with('#') || f.len() < 3 {
            continue;
        }
        if f[0] == "genome" {
            let m = crate::tags::scan_int(f[1]).unwrap_or(0);
            let g = crate::tags::scan_int(f[2]).unwrap_or(0);
            out = Some((m, g));
        }
    }
    out
}

impl UniqMap {
    /// An unreadable chromosome gives an empty map, as in HOMER.
    pub fn load(dir: &str, chr: &str) -> UniqMap {
        let empty = UniqMap {
            size: 0,
            max_index: 0,
            p: Vec::new(),
            n: Vec::new(),
            num_mappable: 0,
        };
        let (Ok(p), Ok(n)) = (
            fs::read(format!("{}/{}.p.uniqmap", dir, chr)),
            fs::read(format!("{}/{}.n.uniqmap", dir, chr)),
        ) else {
            return empty;
        };
        if p.len() < 4 || n.len() < 4 {
            return empty;
        }
        let psize = u32::from_le_bytes([p[0], p[1], p[2], p[3]]);
        let nsize = u32::from_le_bytes([n[0], n[1], n[2], n[3]]);
        if psize != nsize {
            eprintln!("!!! psize = {} nsize = {}", psize, nsize);
            eprintln!(
                "Something is probably wrong with your uniqmap files for {}",
                chr
            );
            std::process::exit(0);
        }
        let max_index = psize as usize / 8 + 1;
        let take = |v: Vec<u8>| {
            let mut d = v[4..].to_vec();
            d.resize(max_index + 1, 0);
            d
        };
        let (p, n) = (take(p), take(n));
        let num_mappable = p[..max_index]
            .iter()
            .chain(&n[..max_index])
            .map(|b| b.count_ones() as i64)
            .sum();
        UniqMap {
            size: psize,
            max_index,
            p,
            n,
            num_mappable,
        }
    }

    /// Mappable positions in [start, end]; strand 0 = +, 1 = -, 2 = both.
    pub fn count_region(&self, start: i64, end: i64, strand: u8) -> i32 {
        // HOMER takes these as unsigned ints
        let (start, end) = (start as u32, end as u32);
        let mut s_index = (start / 8) as i64;
        let mut s_offset = start % 8;
        let mut e_index = (end / 8) as i64;
        let mut e_offset = end % 8;
        if end < start || s_index >= self.max_index as i64 {
            return 0;
        }
        if s_index < 0 {
            s_index = 0;
            s_offset = 0;
        }
        if e_index >= self.max_index as i64 {
            e_index = self.max_index as i64 - 1;
            e_offset = 7;
        }
        if e_index < 0 {
            return 0;
        }
        let (si, ei) = (s_index as usize, e_index as usize);
        let smask = 255u8 << s_offset;
        let emask = 255u8 >> (7 - e_offset);
        let mut count = 0i32;
        let mut one = |v: &[u8]| {
            if ei > si + 1 {
                count += v[si + 1..ei]
                    .iter()
                    .map(|b| b.count_ones() as i32)
                    .sum::<i32>();
            }
            count += (v[si] & smask).count_ones() as i32;
            count += (v[ei] & emask).count_ones() as i32;
            if si == ei {
                count -= v[si].count_ones() as i32;
            }
        };
        if strand == 0 || strand == 2 {
            one(&self.p);
        }
        if strand == 1 || strand == 2 {
            one(&self.n);
        }
        count
    }
}
