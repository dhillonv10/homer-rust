//! Sequence sets (HOMER "seq" + "group" files, or FASTA) and autonormalization.

use crate::motif::{scan_f64, scan_i32, split_cols};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io;

pub const MIN_SEQ_WEIGHT: f64 = 0.001;
pub const N: u8 = 4;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Strand {
    Pos,
    Neg,
    Both,
}

#[derive(Clone)]
pub struct Seq {
    pub name: String,
    /// Base codes: A=0 C=1 G=2 T=3 N=4.
    pub s: Vec<u8>,
    pub g: i32,
    pub w: f64,
}

impl Seq {
    pub fn to_ascii(&self) -> String {
        self.s
            .iter()
            .map(|&c| b"ACGTN"[c as usize] as char)
            .collect()
    }
}

/// Sequences in HOMER's internal order (reverse of file order, because HOMER
/// prepends to a linked list). Keeping that order keeps floating point sums
/// bit-identical.
pub struct SeqSet {
    pub seqs: Vec<Seq>,
    pub num_target: f64,
    pub num_background: f64,
}

pub fn encode(seq: &str) -> Vec<u8> {
    seq.bytes()
        .map(|b| match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => N,
        })
        .collect()
}

impl SeqSet {
    pub fn from_seqs(mut file_order: Vec<Seq>) -> Self {
        file_order.reverse();
        let mut set = SeqSet {
            seqs: file_order,
            num_target: 0.0,
            num_background: 0.0,
        };
        set.recount();
        set
    }

    /// homer2 denovo -rand: give each sequence a random label, keeping the
    /// expected fraction of targets (HOMER seeds its RNG from the clock, so
    /// the labels differ from run to run there too).
    pub fn randomize_groups(&mut self) {
        let n = self.seqs.len().max(1) as f64;
        let frac = self.seqs.iter().filter(|s| s.g != 0).count() as f64 / n;
        let seed = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(1);
        let mut rng = crate::pipeline::Rng::new(seed);
        for s in self.seqs.iter_mut() {
            let u = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
            s.g = if u < frac { 1 } else { 0 };
        }
        self.recount();
    }

    pub fn recount(&mut self) {
        let mut t = 0.0;
        let mut b = 0.0;
        for s in &self.seqs {
            if s.g == 0 {
                b += s.w;
            } else {
                t += s.w;
            }
        }
        self.num_target = t;
        self.num_background = b;
    }

    /// Read HOMER seq (name<TAB>sequence) and optional group
    /// (name<TAB>group[<TAB>weight]) files.
    pub fn read(seq_file: &str, group_file: Option<&str>) -> io::Result<Self> {
        let mut groups: Option<HashMap<String, (i32, f64)>> = None;
        if let Some(gf) = group_file {
            let bytes = fs::read(gf)?;
            let text = String::from_utf8_lossy(&bytes);
            let mut map = HashMap::new();
            for line in text.split_inclusive('\n') {
                let cols = split_cols(line);
                if cols.len() < 2 {
                    continue;
                }
                let g = scan_i32(cols[1]).unwrap_or(0);
                let mut w = 1.0;
                if cols.len() > 2 {
                    if let Some(v) = scan_f64(cols[2]) {
                        w = v;
                    }
                }
                map.insert(cols[0].to_string(), (g, w));
            }
            groups = Some(map);
        }
        let bytes = fs::read(seq_file)?;
        let text = String::from_utf8_lossy(&bytes);
        let mut seqs = Vec::new();
        for line in text.split_inclusive('\n') {
            let cols = split_cols(line);
            if cols.len() < 2 {
                continue;
            }
            let (g, w) = match &groups {
                Some(map) => match map.get(cols[0]) {
                    Some(v) => *v,
                    None => continue,
                },
                None => (1, 1.0),
            };
            seqs.push(Seq {
                name: cols[0].to_string(),
                s: encode(cols[1]),
                g,
                w,
            });
        }
        Ok(SeqSet::from_seqs(seqs))
    }

    /// Read target and background FASTA files (homer2 -i / -b).
    pub fn read_fasta(target: Option<&str>, background: Option<&str>) -> io::Result<Self> {
        let mut seqs = Vec::new();
        let mut names: HashMap<String, i32> = HashMap::new();
        for (path, g) in [(target, 1), (background, 0)] {
            let Some(path) = path else { continue };
            let bytes = fs::read(path)?;
            let text = String::from_utf8_lossy(&bytes);
            let mut cur_name = String::new();
            let mut cur_seq = String::new();
            let flush = |name: &mut String, seq: &mut String, seqs: &mut Vec<Seq>| {
                if !seq.is_empty() && !name.is_empty() {
                    seqs.push(Seq {
                        name: name.clone(),
                        s: encode(seq),
                        g,
                        w: 1.0,
                    });
                }
                name.clear();
                seq.clear();
            };
            for raw in text.lines() {
                let line = raw.strip_suffix('\r').unwrap_or(raw);
                if let Some(rest) = line.strip_prefix('>') {
                    flush(&mut cur_name, &mut cur_seq, &mut seqs);
                    if !rest.is_empty() {
                        match names.get_mut(rest) {
                            Some(c) => {
                                *c += 1;
                                cur_name = format!("{}-{}", rest, c);
                            }
                            None => {
                                names.insert(rest.to_string(), 1);
                                cur_name = rest.to_string();
                            }
                        }
                    }
                } else {
                    cur_seq.push_str(line);
                }
            }
            flush(&mut cur_name, &mut cur_seq, &mut seqs);
        }
        Ok(SeqSet::from_seqs(seqs))
    }

    pub fn group_file(&self) -> String {
        let mut out = String::new();
        for s in &self.seqs {
            let _ = writeln!(out, "{}\t{}\t{:.6}", s.name, s.g, s.w);
        }
        out
    }

    pub fn seq_file(&self) -> String {
        let mut out = String::new();
        for s in &self.seqs {
            let _ = writeln!(out, "{}\t{}", s.name, s.to_ascii());
        }
        out
    }

    /// Autonormalization: reweight background sequences so that 1..=nlen-mer
    /// frequencies match the targets. Numerically identical to
    /// SequenceArray::normalizeSequence, restructured so each iteration only
    /// replays precomputed k-mer tallies (and runs in parallel).
    pub fn normalize(
        &mut self,
        nlen: usize,
        strand: Strand,
        norm_file: Option<&str>,
        neutral: bool,
        max_iters: usize,
    ) -> io::Result<()> {
        if nlen < 1 {
            return Ok(());
        }
        if nlen > 7 {
            return Err(io::Error::other("-nlen larger than 7 is not supported"));
        }
        let tallies: Vec<KmerTally> = (1..=nlen)
            .map(|k| KmerTally::build(&self.seqs, k))
            .collect();
        let mut cache: Vec<Option<Vec<f64>>> = vec![None; nlen];

        let mut last_error = 1e100;
        let mut next = 1.0;
        let mut cur = 0.0;
        for i in 0..max_iters {
            let print = i == 0;
            let nf = if print { norm_file } else { None };
            let cur_error =
                self.normalize_iteration(&tallies, &mut cache, strand, nf, print, neutral)?;
            if cur_error >= last_error {
                break;
            }
            last_error = cur_error;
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
        eprintln!();
        eprint!("\tFinal normalization:");
        self.normalize_iteration(&tallies, &mut cache, strand, None, true, neutral)?;
        Ok(())
    }

    fn normalize_iteration(
        &mut self,
        tallies: &[KmerTally],
        target_cache: &mut [Option<Vec<f64>>],
        strand: Strand,
        norm_file: Option<&str>,
        print: bool,
        neutral: bool,
    ) -> io::Result<f64> {
        let mut file_out = norm_file
            .map(|_| String::from("Oligo\tTargetCounts\tBackgroundCounts\tNormalizationFactor\n"));
        let mut error = 0.0;
        let num_seqs = self.seqs.len();

        for (li, tally) in tallies.iter().enumerate() {
            let cur_len = li + 1;
            let total = 1usize << (2 * cur_len);
            if print {
                eprintln!("\tAutonormalization: {}-mers ({} total)", cur_len, total);
            }
            // value added per k-mer occurrence for each sequence
            let unit: Vec<f64> = self
                .seqs
                .iter()
                .zip(&tally.good)
                .map(|(s, &g)| s.w / g as f64)
                .collect();
            let level_for = |want_target: bool| -> Vec<f64> {
                (0..total)
                    .into_par_iter()
                    .map(|idx| {
                        let mut acc = 0.0f64;
                        for &(si, c) in &tally.by_index[idx] {
                            if (self.seqs[si as usize].g == 1) != want_target {
                                continue;
                            }
                            let v = unit[si as usize];
                            for _ in 0..c {
                                acc += v;
                            }
                        }
                        acc
                    })
                    .collect()
            };
            // Target weights never change unless -neutral is used.
            let target_levels: Vec<f64> = if neutral {
                level_for(true)
            } else {
                if target_cache[li].is_none() {
                    target_cache[li] = Some(level_for(true));
                }
                target_cache[li].clone().unwrap()
            };
            let background_levels = level_for(false);

            let mut total_target = 0.0;
            let mut total_background = 0.0;
            for i in 0..total {
                total_target += target_levels[i];
                total_background += background_levels[i];
            }
            let min_t = 0.5 / total_target;
            let min_b = 0.5 / total_background;
            let neutral_freq = 4.0f64.powf(-(cur_len as f64));
            let mut norm_factors = vec![1.0f64; total];
            let mut norm_factors_t = vec![1.0f64; total];
            for i in 0..total {
                let mut mer = String::with_capacity(cur_len);
                let mut rindex = 0usize;
                for j in 0..cur_len {
                    let code = (i >> (2 * j)) & 3;
                    mer.push(b"ACGT"[code] as char);
                    rindex += (3 - code) << (2 * (cur_len - j - 1));
                }
                let mut t_level = target_levels[i];
                let mut b_level = background_levels[i];
                if strand == Strand::Both {
                    t_level = (t_level + target_levels[rindex]) / 2.0;
                    b_level = (b_level + background_levels[rindex]) / 2.0;
                }
                if b_level < min_b {
                    b_level = min_b;
                }
                if t_level < min_t {
                    t_level = min_t;
                }
                if !neutral {
                    let factor = total_background * t_level / total_target / b_level;
                    if print {
                        let line = format!(
                            "{}\t{:.2}%\t{:.2}%\t{:.3}\n",
                            mer,
                            100.0 * t_level / total_target,
                            100.0 * b_level / total_background,
                            factor
                        );
                        if cur_len < 3 {
                            eprint!("\t\t{}", line);
                        }
                        if let Some(f) = file_out.as_mut() {
                            f.push_str(&line);
                        }
                    }
                    norm_factors[i] = factor;
                    error += (factor - 1.0) * (factor - 1.0) / total as f64;
                } else {
                    let ft = total_target / t_level * neutral_freq;
                    let fb = total_background / b_level * neutral_freq;
                    if print {
                        let line = format!(
                            "{}\t{:.2}%\t{:.2}%\t{:.3},{:.3}\n",
                            mer,
                            100.0 * t_level / total_target,
                            100.0 * b_level / total_background,
                            ft,
                            fb
                        );
                        if cur_len < 3 {
                            eprint!("\t\t{}", line);
                        }
                        if let Some(f) = file_out.as_mut() {
                            f.push_str(&line);
                        }
                    }
                    norm_factors_t[i] = ft;
                    norm_factors[i] = fb;
                    error += (ft - 1.0) * (ft - 1.0) / total as f64;
                    error += (fb - 1.0) * (fb - 1.0) / total as f64;
                }
            }

            // New weights: each sequence is independent, so run in parallel.
            let new_w: Vec<f64> = (0..num_seqs)
                .into_par_iter()
                .map(|i| {
                    let s = &self.seqs[i];
                    if !neutral && s.g == 1 {
                        return s.w;
                    }
                    let factors = if s.g == 1 {
                        &norm_factors_t
                    } else {
                        &norm_factors
                    };
                    let mut new_score = 0.0f64;
                    for &idx in tally.positions(i) {
                        if idx != KmerTally::BAD {
                            new_score += factors[idx as usize];
                        }
                    }
                    let g_oligos = tally.good[i] as f64;
                    if g_oligos > 0.5 {
                        new_score /= g_oligos;
                    }
                    let mut new_weight = new_score * s.w;
                    if new_weight < MIN_SEQ_WEIGHT {
                        new_weight = MIN_SEQ_WEIGHT;
                    }
                    if new_weight > 1.0 / MIN_SEQ_WEIGHT {
                        new_weight = 1.0 / MIN_SEQ_WEIGHT;
                    }
                    let mut penalty = new_weight;
                    if new_weight < 1.0 {
                        penalty = 1.0 / new_weight;
                    }
                    penalty *= penalty;
                    let delta = new_weight - s.w;
                    let mut w1 = s.w + delta;
                    if penalty > 1.0
                        && ((delta > 0.0 && new_weight > 1.0) || (delta < 0.0 && new_weight < 1.0))
                    {
                        w1 = s.w + delta / penalty;
                    }
                    w1
                })
                .collect();
            let mut tt = 0.0;
            let mut tb = 0.0;
            for (s, w) in self.seqs.iter_mut().zip(new_w) {
                s.w = w;
                if s.g == 1 {
                    tt += s.w;
                } else {
                    tb += s.w;
                }
            }
            self.num_target = tt;
            self.num_background = tb;
        }
        if let (Some(path), Some(text)) = (norm_file, file_out) {
            match fs::write(path, text) {
                Ok(()) => eprintln!("\tNormalization weights can be found in file: {}", path),
                Err(_) => eprintln!("!!! Could not open {} for writing!!!", path),
            }
        }
        Ok(error)
    }
}

/// Precomputed k-mer occurrences for one k.
struct KmerTally {
    /// k-mer index at each window (HOMER only visits length-k windows, one
    /// fewer than exist), BAD when the window contains N.
    pos: Vec<u16>,
    offsets: Vec<usize>,
    /// Number of valid windows per sequence.
    good: Vec<u32>,
    /// For each k-mer index: (sequence, count) in sequence order.
    by_index: Vec<Vec<(u32, u32)>>,
}

impl KmerTally {
    const BAD: u16 = u16::MAX;

    fn positions(&self, i: usize) -> &[u16] {
        &self.pos[self.offsets[i]..self.offsets[i + 1]]
    }

    fn build(seqs: &[Seq], k: usize) -> Self {
        let total = 1usize << (2 * k);
        let mut pos = Vec::new();
        let mut offsets = Vec::with_capacity(seqs.len() + 1);
        let mut good = Vec::with_capacity(seqs.len());
        let mut by_index: Vec<Vec<(u32, u32)>> = vec![Vec::new(); total];
        let mut counts = vec![0u32; total];
        let mut touched: Vec<usize> = Vec::new();
        offsets.push(0);
        for (si, seq) in seqs.iter().enumerate() {
            let s = &seq.s;
            let nbins = s.len().saturating_sub(k);
            let mut ngood = 0u32;
            for j in 0..nbins {
                let mut index = 0usize;
                let mut bad = false;
                for kk in 0..k {
                    let c = s[j + kk];
                    if c == N {
                        bad = true;
                        break;
                    }
                    index += (c as usize) << (2 * kk);
                }
                if bad {
                    pos.push(Self::BAD);
                } else {
                    pos.push(index as u16);
                    ngood += 1;
                    if counts[index] == 0 {
                        touched.push(index);
                    }
                    counts[index] += 1;
                }
            }
            for &idx in &touched {
                by_index[idx].push((si as u32, counts[idx]));
                counts[idx] = 0;
            }
            touched.clear();
            good.push(ngood);
            offsets.push(pos.len());
        }
        KmerTally {
            pos,
            offsets,
            good,
            by_index,
        }
    }
}
