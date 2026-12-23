//! `findMotifsGenome`: peaks + genome FASTA in, motif enrichment out.
//!
//! Replaces HOMER's chain of Perl scripts, temporary files and the preparsed
//! genome cache with one in-memory pass: sequences are fetched straight from
//! the (memory-mapped) genome, and GC-matched background regions are sampled
//! on the fly.

use crate::genome::Genome;
use crate::peaks::{self, Peak, Size};
use crate::seq::{N, Seq, SeqSet};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io;

pub const GC_BINS: [f64; 10] = [0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8];
pub const CPG_BINS: [f64; 11] = [
    0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16,
];

/// Small deterministic RNG (splitmix64) so runs are reproducible.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, n).
    pub fn below(&mut self, n: u64) -> u64 {
        ((self.next_u64() as u128 * n as u128) >> 64) as u64
    }
    pub fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i as u64 + 1) as usize;
            v.swap(i, j);
        }
    }
}

pub struct Config {
    pub size: Size,
    pub num_seq: usize,
    pub max_n: f64,
    pub mask: bool,
    pub use_cpg: bool,
    pub seed: u64,
    pub bg_file: Option<String>,
    /// Upper bound on candidate background regions examined.
    pub max_candidates: usize,
}

pub struct Prepared {
    pub set: SeqSet,
    pub num_targets: usize,
    pub num_background: usize,
}

/// GC fraction and CpG fraction over the unambiguous bases (homerTools freq).
fn gc_cpg(s: &[u8]) -> Option<(f64, f64)> {
    let mut n = 0u32;
    let mut gc = 0u32;
    let mut nn = 0u32;
    let mut cpg = 0u32;
    for (i, &b) in s.iter().enumerate() {
        if b == N {
            continue;
        }
        n += 1;
        if b == 1 || b == 2 {
            gc += 1;
        }
        if i + 1 < s.len() && s[i + 1] != N {
            nn += 1;
            if b == 1 && s[i + 1] == 2 {
                cpg += 1;
            }
        }
    }
    if n == 0 {
        return None;
    }
    let nn = if nn == 0 { 0.01 } else { nn as f64 };
    Some((gc as f64 / n as f64, cpg as f64 / nn))
}

fn bin_of(s: &[u8], use_cpg: bool) -> Option<usize> {
    let (gc, cpg) = gc_cpg(s)?;
    let (v, bins): (f64, &[f64]) = if use_cpg {
        (cpg, &CPG_BINS)
    } else {
        (gc, &GC_BINS)
    };
    Some(bins.iter().position(|&t| v < t).unwrap_or(bins.len()))
}

fn too_many_n(s: &[u8], max_n: f64) -> bool {
    let l = s.len();
    if !(5..=100_000).contains(&l) {
        return true;
    }
    let good = s.iter().filter(|&&b| b != N).count();
    1.0 - (good as f64 / l as f64) > max_n
}

fn revcomp(s: &mut [u8]) {
    s.reverse();
    for b in s.iter_mut() {
        if *b != N {
            *b = 3 - *b;
        }
    }
}

/// Fetch peak sequences; peaks on unknown chromosomes or with too many Ns are
/// dropped (as HOMER does). `groups[i]` is the group of `peaks[i]`.
///
/// Sequences come back in the order `homerTools extract` writes them, which
/// motif finding is sensitive to: chromosomes in genome-file order, and
/// within a chromosome by the FASTA line a region ends on, then by start.
fn extract(genome: &Genome, peaks: &[Peak], cfg: &Config, groups: &[i32]) -> Vec<Seq> {
    let mut order: Vec<(usize, i64, i64, i64, bool, usize)> = peaks
        .iter()
        .enumerate()
        .filter_map(|(i, p)| {
            let ci = genome.chrom_index(&p.chr)?;
            Some((
                ci,
                p.end.div_euclid(genome.line_bases(ci)),
                p.start,
                p.end,
                p.minus,
                i,
            ))
        })
        .collect();
    order.sort();
    let seqs: Vec<Option<Seq>> = order
        .par_iter()
        .map(|&(ci, _, _, _, _, i)| {
            let p = &peaks[i];
            let group = groups[i];
            if p.end < p.start {
                return None;
            }
            let mut s = genome.fetch(ci, p.start - 1, p.end, cfg.mask);
            if p.minus {
                revcomp(&mut s);
            }
            if too_many_n(&s, cfg.max_n) {
                return None;
            }
            Some(Seq {
                name: p.name.clone(),
                s,
                g: group,
                w: 1.0,
            })
        })
        .collect();
    seqs.into_iter().flatten().collect()
}

struct Intervals {
    /// Per chromosome: sorted (start, end) 0-based half-open, merged.
    by_chrom: Vec<Vec<(i64, i64)>>,
}

impl Intervals {
    fn new(genome: &Genome, peaks: &[Peak]) -> Self {
        let mut by_chrom: Vec<Vec<(i64, i64)>> = vec![Vec::new(); genome.chroms.len()];
        for p in peaks {
            if let Some(ci) = genome.chrom_index(&p.chr) {
                by_chrom[ci].push((p.start - 1, p.end));
            }
        }
        for v in by_chrom.iter_mut() {
            v.sort();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *v = merged;
        }
        Intervals { by_chrom }
    }

    fn overlaps(&self, chrom: usize, start: i64, end: i64) -> bool {
        let v = &self.by_chrom[chrom];
        let i = v.partition_point(|&(_, e)| e <= start);
        i < v.len() && v[i].0 < end
    }
}

/// Decide how many background sequences each bin gets and pick them
/// (randRemoveBackground.pl), then weight each bin so the background GC
/// distribution matches the targets (assignGeneWeights.pl).
fn select_and_weight(
    targets: Vec<(Seq, usize)>,
    mut bg_by_bin: HashMap<usize, Vec<Seq>>,
    num_seq: usize,
    rng: &mut Rng,
    already_sampled: bool,
) -> Vec<Seq> {
    let n = targets.len();
    let num = num_seq.saturating_sub(n);
    let mut pos_bins: HashMap<usize, usize> = HashMap::new();
    for (_, b) in &targets {
        *pos_bins.entry(*b).or_insert(0) += 1;
    }
    let mut real_bins: Vec<usize> = pos_bins
        .keys()
        .copied()
        .filter(|b| bg_by_bin.get(b).map(|v| !v.is_empty()).unwrap_or(false))
        .collect();
    real_bins.sort_by(|a, b| b.cmp(a));
    let total_pos: usize = real_bins.iter().map(|b| pos_bins[b]).sum();

    let mut chosen: HashMap<usize, Vec<Seq>> = HashMap::new();
    let mut leftover = 0usize;
    for &bin in &real_bins {
        let want = (pos_bins[&bin] as f64 / total_pos as f64 * num as f64 + 0.49999999).floor()
            as usize
            + leftover;
        leftover = 0;
        let mut pool = bg_by_bin.remove(&bin).unwrap_or_default();
        if !already_sampled {
            rng.shuffle(&mut pool);
        }
        if pool.len() < want {
            leftover = want - pool.len();
        }
        pool.truncate(want);
        chosen.insert(bin, pool);
    }

    // Weights per bin; bins lacking targets or background are dropped.
    let mut num_all = 0.0;
    let mut num_pos = 0.0;
    for &bin in &real_bins {
        let p = pos_bins[&bin] as f64;
        let b = chosen[&bin].len() as f64;
        if p >= 1.0 && b >= 1.0 {
            num_all += p + b;
            num_pos += p;
        }
    }
    eprintln!("\tBin\t# Targets\t# Background\tBackground Weight");
    let mut weights: HashMap<usize, f64> = HashMap::new();
    let mut ordered = real_bins.clone();
    ordered.sort();
    for &bin in &ordered {
        let p = pos_bins[&bin] as f64;
        let b = chosen[&bin].len() as f64;
        if p >= 1.0 && b >= 1.0 {
            let allocation = p / num_pos * (num_all - num_pos);
            let w = allocation / b;
            eprintln!("\t{}\t{}\t{}\t{:.3}", bin, p as u64, b as u64, w);
            // HOMER writes weights with 5 decimals before re-reading them.
            weights.insert(bin, format!("{:.5}", w).parse().unwrap_or(w));
        }
    }

    let mut out: Vec<Seq> = Vec::with_capacity(num_seq);
    for (s, b) in targets {
        if weights.contains_key(&b) {
            out.push(s);
        }
    }
    for &bin in &ordered {
        if let Some(&w) = weights.get(&bin) {
            for mut s in chosen.remove(&bin).unwrap_or_default() {
                s.w = w;
                out.push(s);
            }
        }
    }
    out
}

/// Drop background regions that coincide with a target region, as
/// findMotifsGenome.pl does with `mergePeaks -d <size> -cobound 1`: regions
/// are compared as given for `-size given`, otherwise after setting both to
/// the requested size around their midpoints.
fn remove_overlapping_bg(bg: &mut Vec<Peak>, targets: &[Peak], size: Size) -> usize {
    let span = |p: &Peak| -> (i64, i64) {
        let n = match size {
            Size::Given => return (p.start, p.end),
            Size::Fixed(n) => n,
            Size::Range(a, b) => b - a,
        }
        .max(1);
        let mid = (p.start + p.end) / 2;
        (mid - n / 2, mid + n / 2)
    };
    let mut by_chr: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    for t in targets {
        by_chr.entry(t.chr.as_str()).or_default().push(span(t));
    }
    for v in by_chr.values_mut() {
        v.sort();
        // running maximum of the ends
        let mut best = i64::MIN;
        for iv in v.iter_mut() {
            best = best.max(iv.1);
            iv.1 = best;
        }
    }
    let before = bg.len();
    bg.retain(|b| {
        let (s, e) = span(b);
        match by_chr.get(b.chr.as_str()) {
            None => true,
            Some(v) => {
                let k = v.partition_point(|iv| iv.0 <= e);
                !(k > 0 && v[k - 1].1 >= s)
            }
        }
    });
    before - bg.len()
}

/// Custom background (`-bg`): every background region is used, and each
/// GC/CpG bin is weighted so the background matches the targets
/// (assignGeneWeights.pl). Bins lacking targets or background are dropped.
fn weight_all(seqs: Vec<Seq>, use_cpg: bool) -> Vec<Seq> {
    let binned: Vec<(Seq, usize)> = seqs
        .into_iter()
        .filter_map(|s| bin_of(&s.s, use_cpg).map(|b| (s, b)))
        .collect();
    let nbins = GC_BINS.len().max(CPG_BINS.len()) + 1;
    let mut pos = vec![0.0f64; nbins];
    let mut neg = vec![0.0f64; nbins];
    for (s, b) in &binned {
        if s.g == 1 {
            pos[*b] += 1.0;
        } else {
            neg[*b] += 1.0;
        }
    }
    let ok = |b: usize| pos[b] >= 1.0 && neg[b] >= 1.0;
    let num_pos: f64 = (0..nbins).filter(|&b| ok(b)).map(|b| pos[b]).sum();
    let num_all: f64 = (0..nbins).filter(|&b| ok(b)).map(|b| pos[b] + neg[b]).sum();
    eprintln!("\tBin\t# Targets\t# Background\tBackground Weight");
    let mut weight = vec![0.0f64; nbins];
    for b in (0..nbins).filter(|&b| ok(b)) {
        let w = pos[b] / num_pos * (num_all - num_pos) / neg[b];
        eprintln!("\t{}\t{}\t{}\t{:.3}", b, pos[b] as u64, neg[b] as u64, w);
        // HOMER writes weights with 5 decimals before re-reading them.
        weight[b] = format!("{:.5}", w).parse().unwrap_or(w);
    }
    binned
        .into_iter()
        .filter(|(_, b)| ok(*b))
        .map(|(mut s, b)| {
            if s.g != 1 {
                s.w = weight[b];
            }
            s
        })
        .collect()
}

fn finish(seqs: Vec<Seq>, n_targets: usize) -> io::Result<Prepared> {
    let num_targets = seqs.iter().filter(|s| s.g == 1).count();
    let num_background = seqs.len() - num_targets;
    if num_background == 0 {
        return Err(io::Error::other(
            "could not find any usable background sequences",
        ));
    }
    if num_targets < n_targets {
        eprintln!(
            "\t{} target sequences dropped (no background available with matching GC content)",
            n_targets - num_targets
        );
    }
    Ok(Prepared {
        set: SeqSet::from_seqs(seqs),
        num_targets,
        num_background,
    })
}

/// Just the target sequences, in HOMER's order (for `-find`).
pub fn targets_only(genome: &Genome, peak_file: &str, cfg: &Config) -> io::Result<SeqSet> {
    let mut target_peaks = peaks::read_peaks(peak_file, "")?;
    peaks::resize(&mut target_peaks, cfg.size);
    let groups = vec![1; target_peaks.len()];
    Ok(SeqSet::from_seqs(extract(
        genome,
        &target_peaks,
        cfg,
        &groups,
    )))
}

pub fn prepare(genome: &Genome, peak_file: &str, cfg: &Config) -> io::Result<Prepared> {
    let mut rng = Rng::new(cfg.seed);
    let mut target_peaks = peaks::read_peaks(peak_file, "")?;
    if target_peaks.is_empty() {
        return Err(io::Error::other(
            "no valid peaks found in the peak/BED file",
        ));
    }
    let unknown = target_peaks
        .iter()
        .filter(|p| genome.chrom_index(&p.chr).is_none())
        .count();
    if unknown > 0 {
        eprintln!(
            "\t!! {} of {} peaks are on chromosomes not found in the genome FASTA (skipped)",
            unknown,
            target_peaks.len()
        );
    }

    // Background fragment size (before resizing: average size of the targets).
    let frag = match cfg.size {
        Size::Fixed(n) => n,
        Size::Range(a, b) => b - a,
        Size::Given => {
            let sum: i64 = target_peaks.iter().map(|p| (p.end - p.start).abs()).sum();
            let avg = sum / target_peaks.len() as i64;
            eprintln!(
                "\tBackground fragment size set to {} (avg size of targets)",
                avg
            );
            avg
        }
    };
    if let Some(bg_file) = &cfg.bg_file {
        eprintln!("\tUsing custom background regions from {}", bg_file);
        let mut bg_peaks = peaks::read_peaks(bg_file, "BG")?;
        let removed = remove_overlapping_bg(&mut bg_peaks, &target_peaks, cfg.size);
        if removed > 0 {
            eprintln!(
                "\t{} background regions removed because they overlap target regions",
                removed
            );
        }
        let n_peaks = target_peaks.len();
        let mut groups = vec![1; n_peaks];
        groups.resize(n_peaks + bg_peaks.len(), 0);
        let mut all = target_peaks;
        all.extend(bg_peaks);
        peaks::resize(&mut all, cfg.size);
        let seqs = extract(genome, &all, cfg, &groups);
        let n_targets = seqs.iter().filter(|s| s.g == 1).count();
        if n_targets == 0 {
            return Err(io::Error::other("no usable target sequences"));
        }
        return finish(weight_all(seqs, cfg.use_cpg), n_targets);
    }
    peaks::resize(&mut target_peaks, cfg.size);

    let target_seqs = extract(genome, &target_peaks, cfg, &vec![1; target_peaks.len()]);
    let dropped = target_peaks.len() - unknown - target_seqs.len();
    if dropped > 0 {
        eprintln!(
            "\t{} target sequences removed (too short, too long, or too many Ns)",
            dropped
        );
    }
    let targets: Vec<(Seq, usize)> = target_seqs
        .into_iter()
        .filter_map(|s| bin_of(&s.s, cfg.use_cpg).map(|b| (s, b)))
        .collect();
    if targets.is_empty() {
        return Err(io::Error::other("no usable target sequences"));
    }
    let n_targets = targets.len();
    let mut num_seq = cfg.num_seq;
    if n_targets * 2 > num_seq {
        num_seq = n_targets * 2;
    }
    eprintln!("\tTotal sequences set to {}", num_seq);
    let num_bg = num_seq - n_targets;

    let mut pos_bins: HashMap<usize, usize> = HashMap::new();
    for (_, b) in &targets {
        *pos_bins.entry(*b).or_insert(0) += 1;
    }

    let mut bg_by_bin: HashMap<usize, Vec<Seq>> = HashMap::new();
    let already_sampled;
    {
        eprintln!(
            "\tChoosing background that matches in {} content...",
            if cfg.use_cpg { "CpG" } else { "GC" }
        );
        already_sampled = true;
        let avoid = Intervals::new(genome, &target_peaks);
        let half = frag / 2;
        let tile = (2 * half + 1).max(5);
        // Per-bin quotas, with headroom so shortfalls in rare bins can spill
        // into neighbouring bins as in HOMER.
        let quota: HashMap<usize, usize> = pos_bins
            .iter()
            .map(|(&b, &c)| {
                (
                    b,
                    (c as f64 / n_targets as f64 * num_bg as f64 + 0.49999999).floor() as usize,
                )
            })
            .collect();
        let cap: HashMap<usize, usize> = quota.iter().map(|(&b, &q)| (b, q + q / 4 + 16)).collect();

        // Tiles: non-overlapping windows of `tile` bp along every chromosome.
        let mut tile_starts: Vec<u64> = Vec::with_capacity(genome.chroms.len() + 1);
        let mut total_tiles = 0u64;
        for c in &genome.chroms {
            tile_starts.push(total_tiles);
            total_tiles += c.len / tile as u64;
        }
        tile_starts.push(total_tiles);
        if total_tiles == 0 {
            return Err(io::Error::other(
                "genome is too small to sample background regions",
            ));
        }
        let max_draws = (cfg.max_candidates as u64).min(total_tiles);
        let exhaustive = total_tiles <= cfg.max_candidates as u64;
        let mut order: Vec<u64> = Vec::new();
        if exhaustive {
            order = (0..total_tiles).collect();
            rng.shuffle(&mut order);
        }
        let mut used: HashSet<u64> = HashSet::new();
        let mut drawn = 0u64;
        let batch = 1 << 16;
        let unmet = |bg: &HashMap<usize, Vec<Seq>>| {
            quota
                .iter()
                .any(|(b, &q)| bg.get(b).map(|v| v.len()).unwrap_or(0) < q)
        };
        while drawn < max_draws && unmet(&bg_by_bin) {
            let mut ids: Vec<(u64, bool)> = Vec::with_capacity(batch);
            while ids.len() < batch && drawn < max_draws {
                let t = if exhaustive {
                    order[drawn as usize]
                } else {
                    let t = rng.below(total_tiles);
                    if !used.insert(t) {
                        continue;
                    }
                    t
                };
                drawn += 1;
                ids.push((t, rng.next_u64() & 1 == 1));
            }
            let cands: Vec<Option<(usize, Seq)>> = ids
                .par_iter()
                .map(|&(t, minus)| {
                    let ci = tile_starts.partition_point(|&s| s <= t) - 1;
                    let k = (t - tile_starts[ci]) as i64;
                    let start = k * tile;
                    let end = start + tile;
                    if avoid.overlaps(ci, start, end) {
                        return None;
                    }
                    let mut s = genome.fetch(ci, start, end, cfg.mask);
                    if too_many_n(&s, 0.70) {
                        return None;
                    }
                    let b = bin_of(&s, cfg.use_cpg)?;
                    if !quota.contains_key(&b) {
                        return None;
                    }
                    if minus {
                        revcomp(&mut s);
                    }
                    let name = format!(
                        "{}:{}-{}({})",
                        genome.chroms[ci].name,
                        start + 1,
                        end,
                        if minus { '-' } else { '+' }
                    );
                    Some((
                        b,
                        Seq {
                            name,
                            s,
                            g: 0,
                            w: 1.0,
                        },
                    ))
                })
                .collect();
            for (b, s) in cands.into_iter().flatten() {
                let v = bg_by_bin.entry(b).or_default();
                if v.len() < cap[&b] {
                    v.push(s);
                }
            }
        }
        eprintln!("\tExamined {} candidate background regions", drawn);
    }

    let seqs = select_and_weight(targets, bg_by_bin, num_seq, &mut rng, already_sampled);
    finish(seqs, n_targets)
}
