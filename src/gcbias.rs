//! `makeTagDirectory -genome <fasta> -checkGC`: nucleotide frequencies
//! around the reads and the GC content of the fragments compared with
//! the genome (HOMER's TagLibrary::checkTagSeqBias).

use crate::genome::Genome;
use crate::tags::{TagLibrary, chr_cmp};
use rayon::prelude::*;
use std::fmt::Write as _;
use std::fs;
use std::io;

struct NucFreq {
    offset: i32,
    length: usize,
    freq: Vec<[f64; 4]>,
    difreq: Vec<[f64; 16]>,
    totals: Vec<f64>,
    ditotals: Vec<f64>,
    gc_inc: f64,
    gc_dist: Vec<f64>,
    gc_dist_total: usize,
}

impl NucFreq {
    fn new(offset: i32, length: usize, frag: i32) -> NucFreq {
        let gc_length = if frag <= 1 { length as i32 } else { frag };
        let gc_inc = 1.0 / gc_length as f64;
        let cap = ((1.0 / gc_inc) + 4.0) as usize;
        let mut z = 0usize;
        let mut sub = 0.0;
        while z < cap {
            sub += gc_inc;
            if sub >= 1.0 {
                break;
            }
            z += 1;
        }
        NucFreq {
            offset,
            length,
            freq: vec![[0.0; 4]; length],
            difreq: vec![[0.0; 16]; length],
            totals: vec![0.0; length],
            ditotals: vec![0.0; length],
            gc_inc,
            gc_dist: vec![0.0; cap + 8],
            gc_dist_total: z + 2,
        }
    }

    /// Add one fragment (base codes, N = 4) with weight `w`; returns its GC
    /// fraction over [gc_start, gc_end] when it has any bases there.
    fn add_sequence(&mut self, seq: &[u8], w: f64, gc_start: usize, gc_end: usize) {
        let n_seq = seq.len();
        let cur = n_seq.min(self.length);
        let mut n = 0.0;
        let mut gc = 0.0;
        for i in 0..n_seq {
            let c = seq[i];
            if c > 3 {
                continue;
            }
            if i < cur {
                self.freq[i][c as usize] += w;
                self.totals[i] += w;
            }
            if i >= gc_start && i <= gc_end {
                n += w;
                if c == 1 || c == 2 {
                    gc += w;
                }
            }
            if i + 1 < n_seq && seq[i + 1] < 4 && i < cur {
                self.difreq[i][(c * 4 + seq[i + 1]) as usize] += w;
                self.ditotals[i] += w;
            }
        }
        if n > 0.0 {
            let idx = ((gc / n) / self.gc_inc + 0.01).floor() as usize;
            self.gc_dist[idx] += w;
        }
    }

    /// Slide a fragment-sized window along a chromosome: the number of
    /// windows falling in each GC bin.
    fn chr_windows(&self, seq: &[u8], gc_length: usize) -> Vec<u64> {
        let mut dist = vec![0u64; self.gc_dist.len()];
        let n_seq = seq.len();
        if n_seq < gc_length {
            return dist;
        }
        // bin of a window with `gc` G/C bases out of `total` bases
        let w = gc_length + 1;
        let mut bin = vec![0u32; w * w];
        for total in 1..w {
            for gc in 0..=total {
                bin[total * w + gc] =
                    ((gc as f64 / total as f64) / self.gc_inc + 0.01).floor() as u32;
            }
        }
        let stop = n_seq - gc_length;
        let mut cur_gc = 0usize;
        let mut cur_total = 0usize;
        for &c in &seq[..gc_length] {
            if c < 4 {
                cur_gc += (c == 1 || c == 2) as usize;
                cur_total += 1;
            }
        }
        for i in 1..=stop {
            if cur_total > 0 {
                dist[bin[cur_total * w + cur_gc] as usize] += 1;
            }
            let last = seq[i - 1];
            let next = seq[i + gc_length - 1];
            if last < 4 {
                cur_gc -= (last == 1 || last == 2) as usize;
                cur_total -= 1;
            }
            if next < 4 {
                cur_gc += (next == 1 || next == 2) as usize;
                cur_total += 1;
            }
        }
        dist
    }

    fn print(&self) -> String {
        let mut s = String::from(
            "Offset\tA\tC\tG\tT\tA/T\tC/G\tA/G\tC/T\tAA\tAC\tAG\tAT\tCA\tCC\tCG\tCT\tGA\tGC\tGG\tGT\tTA\tTC\tTG\tTT\tN\tNN\n",
        );
        for i in 0..self.length {
            let _ = write!(s, "{}", i as i32 + self.offset);
            for j in 0..4 {
                if self.totals[i] < 0.001 {
                    s.push_str("\t0.0");
                } else {
                    let _ = write!(s, "\t{:.6}", self.freq[i][j] / self.totals[i]);
                }
            }
            let d = &self.difreq[i];
            let t = self.ditotals[i];
            if t < 0.001 {
                s.push_str("\t0.0\t0.0\t0.0\t0.0");
            } else {
                let _ = write!(
                    s,
                    "\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
                    (d[0] + d[3] + d[12] + d[15]) / t,
                    (d[5] + d[6] + d[9] + d[10]) / t,
                    (d[0] + d[2] + d[8] + d[10]) / t,
                    (d[5] + d[7] + d[13] + d[15]) / t
                );
            }
            for j in 0..16 {
                if t < 0.001 {
                    s.push_str("\t0.0");
                } else {
                    let _ = write!(s, "\t{:.6}", d[j] / t);
                }
            }
            let _ = writeln!(s, "\t{:.1}\t{:.1}", self.totals[i], t);
        }
        s
    }

    fn print_gc(&self) -> (String, f64) {
        let mut s = String::from("GC%\tTotal\tNormalized Fraction(PDF)\n");
        let mut total = 0.0;
        let mut sum = 0.0;
        for i in 0..self.gc_dist_total {
            total += self.gc_dist[i];
            sum += self.gc_inc * i as f64 * self.gc_dist[i];
        }
        for i in 0..self.gc_dist_total {
            let _ = writeln!(
                s,
                "{:.3}\t{:.1}\t{:.6}",
                self.gc_inc * i as f64,
                self.gc_dist[i],
                self.gc_dist[i] / total / self.gc_inc
            );
        }
        (s, if total > 0.0 { sum / total } else { 0.0 })
    }
}

pub fn check_tag_seq_bias(
    lib: &mut TagLibrary,
    genome_path: &str,
    freq_start: i32,
    freq_end: i32,
) -> io::Result<()> {
    eprintln!("\tChecking GC bias...");
    eprintln!(
        "\t\tCurrent Fragment length estimate: {}",
        lib.fragment_length_estimate
    );
    if lib.fragment_length_estimate < 1 {
        eprintln!("\t\tSomething is wrong - this is too short setting to 41");
        lib.fragment_length_estimate = 41;
    }
    let frag = lib.fragment_length_estimate;
    let genome = Genome::open(genome_path)?;
    let seqlen = (freq_end + frag - freq_start) as usize;
    let mut nf = NucFreq::new(freq_start, seqlen, frag);
    let mut nfuniq = NucFreq::new(freq_start, seqlen, frag);
    let mut nfctrl = NucFreq::new(freq_start, seqlen, frag);
    let gc_start = (-freq_start) as usize;
    let gc_end = gc_start + frag as usize;
    eprintln!("\tChecking Tag/Fragment sequence for bias...");
    let mut order: Vec<usize> = (0..lib.chrs.len()).collect();
    order.sort_by(|&a, &b| chr_cmp(&lib.chrs[a].name, &lib.chrs[b].name));
    // Chromosomes are read and scanned a few at a time in parallel; the
    // reads are then added one chromosome after another, so the sums are
    // made in HOMER's order.
    let batch = rayon::current_num_threads().clamp(1, 4);
    let gc_length = gc_end - gc_start + 1;
    for group in order.chunks(batch) {
        let loaded: Vec<Option<(Vec<u8>, Vec<u64>)>> = group
            .par_iter()
            .map(|&ci| {
                let gi = genome.chrom_index(&lib.chrs[ci].name)?;
                let seq = genome.fetch(gi, 0, genome.chroms[gi].len as i64, false);
                let dist = nfctrl.chr_windows(&seq, gc_length);
                Some((seq, dist))
            })
            .collect();
        for (&ci, item) in group.iter().zip(loaded) {
            let chr = &lib.chrs[ci];
            eprintln!("\t\t{}", chr.name);
            let Some((seq, dist)) = item else {
                eprintln!("Couldn't open a sequence file for \"{}\"", chr.name);
                continue;
            };
            let chr_len = seq.len() as i64;
            let mut frag_seq: Vec<u8> = Vec::with_capacity(seqlen + 1);
            for t in &chr.tags {
                let (start, end) = if t.d == 0 {
                    (
                        t.p as i64 + freq_start as i64,
                        t.p as i64 + frag as i64 + freq_end as i64,
                    )
                } else {
                    (
                        t.p as i64 - frag as i64 - freq_end as i64,
                        t.p as i64 - freq_start as i64,
                    )
                };
                if !(start >= 1 && end < chr_len) || end < start {
                    continue;
                }
                frag_seq.clear();
                frag_seq.extend_from_slice(&seq[(start - 1) as usize..end as usize]);
                if t.d != 0 {
                    frag_seq.reverse();
                    for c in frag_seq.iter_mut() {
                        if *c < 4 {
                            *c = 3 - *c;
                        }
                    }
                }
                nf.add_sequence(&frag_seq, t.v as f64, gc_start, gc_end);
                nfuniq.add_sequence(&frag_seq, 1.0, gc_start, gc_end);
            }
            for (d, &n) in nfctrl.gc_dist.iter_mut().zip(&dist) {
                *d += n as f64;
            }
        }
    }
    fs::write(lib.directory.join("tagFreq.txt"), nf.print())?;
    fs::write(lib.directory.join("tagFreqUniq.txt"), nfuniq.print())?;
    let (text, avg_tag) = nf.print_gc();
    fs::write(lib.directory.join("tagGCcontent.txt"), text)?;
    let (text, avg_genome) = nfctrl.print_gc();
    fs::write(lib.directory.join("genomeGCcontent.txt"), text)?;
    eprintln!("\tAvg Fragment GC% = {:.2}%", avg_tag * 100.0);
    eprintln!("\tAvg Expected GC% = {:.2}%", avg_genome * 100.0);
    lib.gc_average = avg_tag;
    Ok(())
}
