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
    fn add_sequence(&mut self, seq: &[u8], w: f64, gc_start: usize, gc_end: usize) -> Option<f64> {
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
            Some(gc / n)
        } else {
            None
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

/// The fragment GC distribution of a tag directory and each tag's own GC
/// fraction (-1 where there was no sequence), as -normGC needs them.
pub struct GcProfile {
    gc_inc: f64,
    gc_dist: Vec<f64>,
    /// by chromosome index, one value per tag
    tag_gc: Vec<Vec<f32>>,
    /// oligos at the 5' ends (with -oligoStart / -oligoEnd)
    pub oligos: Option<OligoTable>,
    /// by chromosome index, each tag's oligo: an index into `oligos`,
    /// NO_SEQ or HAS_N
    tag_oligo: Vec<Vec<u32>>,
}

const NO_SEQ: u32 = u32::MAX;
const HAS_N: u32 = u32::MAX - 1;

/// Counts of each oligo in the reads and in the genome, in the order the
/// oligos were first seen (HOMER's OligoArray, + strand only).
pub struct OligoTable {
    len: usize,
    direct: Vec<u32>,
    map: std::collections::HashMap<u64, u32>,
    keys: Vec<u64>,
    target: Vec<f64>,
    background: Vec<f64>,
    value: Vec<f64>,
    total_target: f64,
    total_background: f64,
}

impl OligoTable {
    fn new(len: usize) -> OligoTable {
        OligoTable {
            len,
            direct: if len <= 12 {
                vec![u32::MAX; 1 << (2 * len)]
            } else {
                Vec::new()
            },
            map: Default::default(),
            keys: Vec::new(),
            target: Vec::new(),
            background: Vec::new(),
            value: Vec::new(),
            total_target: 0.0,
            total_background: 0.0,
        }
    }

    fn find(&self, key: u64) -> Option<u32> {
        if self.len <= 12 {
            let i = self.direct[key as usize];
            (i != u32::MAX).then_some(i)
        } else {
            self.map.get(&key).copied()
        }
    }

    fn add(&mut self, key: u64, vt: f64, vbg: f64) -> u32 {
        self.total_target += vt;
        self.total_background += vbg;
        let i = match self.find(key) {
            Some(i) => i,
            None => {
                let i = self.keys.len() as u32;
                if self.len <= 12 {
                    self.direct[key as usize] = i;
                } else {
                    self.map.insert(key, i);
                }
                self.keys.push(key);
                self.target.push(0.0);
                self.background.push(0.0);
                self.value.push(0.0);
                i
            }
        };
        self.target[i as usize] += vt;
        self.background[i as usize] += vbg;
        i
    }

    fn key_of(codes: &[u8]) -> Option<u64> {
        let mut k = 0u64;
        for &c in codes {
            if c > 3 {
                return None;
            }
            k = (k << 2) | c as u64;
        }
        Some(k)
    }

    fn name(&self, i: usize) -> String {
        let k = self.keys[i];
        (0..self.len)
            .map(|j| b"ACGT"[((k >> (2 * (self.len - 1 - j))) & 3) as usize] as char)
            .collect()
    }

    /// OligoArray::calculateFoldEnrichment
    fn fold_enrichment(&mut self, pseudo: f64) {
        let ratio = if self.total_background > 0.0 {
            self.total_target / self.total_background
        } else {
            1.0
        };
        eprintln!("\tCalculating Oligo Enrichment");
        eprintln!(
            "\t\tTotal Target Oligos = {:.6}\n\t\tTotal Background Oligos = {:.6}",
            self.total_target, self.total_background
        );
        for i in 0..self.keys.len() {
            let nt = self.target[i].max(pseudo);
            let nb = (self.background[i] * ratio).max(pseudo);
            self.value[i] = nt / nb;
        }
    }

    /// Every window of a chromosome without an N adds one genome count.
    fn add_chr(&mut self, seq: &[u8]) {
        let olen = self.len;
        if seq.len() <= olen {
            return;
        }
        let mask = if olen == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * olen)) - 1
        };
        // HOMER does not notice an N in the very first position of a
        // chromosome: that one window is counted with its Ns read as T.
        if seq[0] > 3 {
            let key = seq[..olen]
                .iter()
                .fold(0u64, |k, &c| (k << 2) | if c > 3 { 3 } else { c as u64 });
            self.add(key, 0.0, 1.0);
        }
        let mut key = 0u64;
        let mut run = 0usize;
        // windows start at 0 ..< len - olen
        for (j, &c) in seq[..seq.len() - 1].iter().enumerate() {
            if c > 3 {
                run = 0;
                key = 0;
                continue;
            }
            key = ((key << 2) | c as u64) & mask;
            run += 1;
            if run >= olen && j + 1 >= olen {
                self.add(key, 0.0, 1.0);
            }
        }
    }

    /// OligoArray::readOligoCountFile
    pub fn read_file(path: &str) -> io::Result<OligoTable> {
        eprintln!("\n\tReading oligos from file {}", path);
        let text = fs::read_to_string(path).map_err(|e| {
            io::Error::other(format!(
                "!!! Couldn't open oligo read count file: {} !!! ({})",
                path, e
            ))
        })?;
        let mut table: Option<OligoTable> = None;
        for line in text.lines() {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }
            let codes: Option<Vec<u8>> = cols[0]
                .bytes()
                .map(|b| match b.to_ascii_uppercase() {
                    b'A' => Some(0),
                    b'C' => Some(1),
                    b'G' => Some(2),
                    b'T' => Some(3),
                    _ => None,
                })
                .collect();
            let Some(codes) = codes else { continue };
            if codes.is_empty() || codes.len() > 31 {
                continue;
            }
            if table.is_none() {
                eprintln!(
                    "\t\tDetected Oligos of length {} from file {}",
                    codes.len(),
                    path
                );
                table = Some(OligoTable::new(codes.len()));
            }
            let t = table.as_mut().unwrap();
            if codes.len() != t.len {
                eprintln!(
                    "\t\t!!! Error - different sized oligos detected (first one {} != {}) ({})!!!",
                    t.len,
                    codes.len(),
                    cols[0]
                );
                continue;
            }
            let tv = crate::tags::scan_float(cols[1]).unwrap_or(0.0);
            let bv = crate::tags::scan_float(cols[2]).unwrap_or(0.0);
            t.add(OligoTable::key_of(&codes).unwrap(), tv, bv);
        }
        let mut t =
            table.ok_or_else(|| io::Error::other(format!("no oligos found in {}", path)))?;
        t.fold_enrichment(0.5);
        Ok(t)
    }
}

pub fn check_tag_seq_bias(
    lib: &mut TagLibrary,
    genome_path: &str,
    freq_start: i32,
    freq_end: i32,
    oligo_start: i32,
    oligo_end: i32,
) -> io::Result<GcProfile> {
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
    let mut oligos = None;
    if oligo_start <= oligo_end {
        eprintln!("\t\tChecking 5' Bias");
        let olen = (oligo_end - oligo_start + 1) as usize;
        if olen > 31 {
            return Err(io::Error::other(
                "-oligoStart/-oligoEnd: oligos longer than 31 bp are not supported",
            ));
        }
        oligos = Some(OligoTable::new(olen));
    }
    let mut tag_oligo: Vec<Vec<u32>> = lib
        .chrs
        .iter()
        .map(|c| {
            if oligos.is_some() {
                vec![NO_SEQ; c.tags.len()]
            } else {
                Vec::new()
            }
        })
        .collect();
    eprintln!("\tChecking Tag/Fragment sequence for bias...");
    let mut order: Vec<usize> = (0..lib.chrs.len()).collect();
    order.sort_by(|&a, &b| chr_cmp(&lib.chrs[a].name, &lib.chrs[b].name));
    // Chromosomes are read and scanned a few at a time in parallel; the
    // reads are then added one chromosome after another, so the sums are
    // made in HOMER's order.
    let batch = rayon::current_num_threads().clamp(1, 4);
    let gc_length = gc_end - gc_start + 1;
    let mut tag_gc: Vec<Vec<f32>> = lib.chrs.iter().map(|c| vec![-1.0; c.tags.len()]).collect();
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
            for (ti, t) in chr.tags.iter().enumerate() {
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
                if let Some(table) = oligos.as_mut() {
                    let (s, e) = if t.d == 0 {
                        (
                            t.p as i64 + oligo_start as i64,
                            t.p as i64 + oligo_end as i64,
                        )
                    } else {
                        (
                            t.p as i64 - oligo_end as i64,
                            t.p as i64 - oligo_start as i64,
                        )
                    };
                    if s >= 1 && e < chr_len {
                        let mut o: Vec<u8> = seq[(s - 1) as usize..e as usize].to_vec();
                        if t.d != 0 {
                            o.reverse();
                            for c in o.iter_mut() {
                                if *c < 4 {
                                    *c = 3 - *c;
                                }
                            }
                        }
                        tag_oligo[ci][ti] = match OligoTable::key_of(&o) {
                            Some(k) => table.add(k, 1.0, 0.0),
                            None => HAS_N,
                        };
                    }
                }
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
                if let Some(gc) = nf.add_sequence(&frag_seq, t.v as f64, gc_start, gc_end) {
                    tag_gc[ci][ti] = gc as f32;
                }
                nfuniq.add_sequence(&frag_seq, 1.0, gc_start, gc_end);
            }
            for (d, &n) in nfctrl.gc_dist.iter_mut().zip(&dist) {
                *d += n as f64;
            }
            if let Some(table) = oligos.as_mut() {
                eprintln!(
                    "\t\t\tAnalyzing Oligos:{}",
                    ".".repeat((seq.len().saturating_sub(table.len) + 9_999_999) / 10_000_000)
                );
                table.add_chr(&seq);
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
    if let Some(table) = oligos.as_mut() {
        table.fold_enrichment(0.5);
        let mut order: Vec<usize> = (0..table.keys.len()).collect();
        order.sort_by(|&a, &b| table.value[a].partial_cmp(&table.value[b]).unwrap());
        let mut text = format!(
            "Oligo\tRead Count({} to {})\tGenome Count\tEnrichment\n",
            oligo_start, oligo_end
        );
        for &i in order.iter().rev() {
            let _ = writeln!(
                text,
                "{}\t{:.1}\t{:.0}\t{:.4}",
                table.name(i),
                table.target[i],
                table.background[i],
                table.value[i]
            );
        }
        fs::write(
            lib.directory
                .join(format!("oligoEnrichment{}to{}.txt", oligo_start, oligo_end)),
            text,
        )?;
    }
    nf.gc_dist.truncate(nf.gc_dist_total);
    Ok(GcProfile {
        gc_inc: nf.gc_inc,
        gc_dist: nf.gc_dist,
        tag_gc,
        oligos,
        tag_oligo,
    })
}

/// TagLibrary::normalizeTagCountsFixedOligo: divide each tag by the
/// enrichment of the oligo at its 5' end. `file` holds the enrichments to
/// use in place of the ones measured from this directory.
pub fn normalize_fixed_oligo(
    lib: &mut TagLibrary,
    profile: &GcProfile,
    file: Option<&OligoTable>,
    min_fold: f64,
    max_fold: f64,
) -> io::Result<()> {
    let own = profile.oligos.as_ref().expect("oligos were counted");
    for (ci, chr) in lib.chrs.iter_mut().enumerate() {
        // HOMER adds to the total of the values it read from the tag file.
        let mut total: f64 = chr.tags.iter().map(|t| t.v as f64).sum();
        for (t, &oi) in chr.tags.iter_mut().zip(&profile.tag_oligo[ci]) {
            if oi == HAS_N {
                continue;
            }
            if oi != NO_SEQ {
                let value = match file {
                    None => Some(own.value[oi as usize]),
                    Some(f) if f.len == own.len => {
                        f.find(own.keys[oi as usize]).map(|i| f.value[i as usize])
                    }
                    Some(_) => None,
                };
                if let Some(mut ratio) = value {
                    if ratio > 0.0000001 {
                        ratio = 1.0 / ratio;
                    }
                    ratio = ratio.max(min_fold).min(max_fold);
                    t.v = (t.v as f64 * ratio) as f32;
                }
            }
            total += t.v as f64;
        }
        chr.total_tags = total;
    }
    let mut order: Vec<usize> = (0..lib.chrs.len()).collect();
    order.sort_by(|&a, &b| chr_cmp(&lib.chrs[a].name, &lib.chrs[b].name));
    lib.total_tags = 0.0;
    for ci in order {
        lib.total_tags += lib.chrs[ci].total_tags;
    }
    lib.oligo_normalized = true;
    lib.save()
}

/// NucleotideFreq::readGCcontentFile: the target GC distribution, from the
/// third column of a tagGCcontent.txt / genomeGCcontent.txt file.
fn read_gc_file(path: &std::path::Path) -> io::Result<(Vec<f64>, f64)> {
    let text = fs::read_to_string(path).map_err(|e| {
        io::Error::other(format!(
            "!!!Could not open GC content file: {}!!! ({})",
            path.display(),
            e
        ))
    })?;
    let mut dist: Vec<f64> = Vec::new();
    let mut fraction = 0.0;
    for line in text.lines().skip(1) {
        if let Some(v) = line.split('\t').nth(2).and_then(crate::tags::scan_float) {
            fraction = v;
        }
        dist.push(fraction);
    }
    let inc = if dist.len() > 1 {
        1.0 / (dist.len() - 1) as f64
    } else {
        0.0
    };
    let total: f64 = dist.iter().sum();
    for d in dist.iter_mut() {
        *d /= total * inc;
    }
    Ok((dist, inc))
}

/// TagLibrary::normalizeTagCountsGC: scale tag counts so the fragment GC
/// distribution follows the one in `ctrl_file`.
pub fn normalize_gc(
    lib: &mut TagLibrary,
    profile: &GcProfile,
    ctrl_file: &std::path::Path,
    min_ratio: f64,
    max_ratio: f64,
    window: f64,
    max_error: f64,
) -> io::Result<()> {
    let (ctrl, ctrl_inc) = read_gc_file(ctrl_file)?;
    let n = profile.gc_dist.len();
    let inc = profile.gc_inc;
    let og = &profile.gc_dist;
    let mut norm = vec![1.0f64; n];
    let mut cur = og.clone();
    let mut last_error = f32::MAX as f64;
    for _ in 0..50 {
        // NucleotideFreq::calculateGCNormalization
        let total: f64 = cur.iter().sum();
        let ctrl_total: f64 = ctrl.iter().sum();
        let mut unaccounted = 0.0;
        let mut step = vec![1.0f64; n];
        for i in 0..n {
            let freq = i as f64 * inc;
            let mut sum = cur[i] / inc;
            let mut sum_ctrl = 0.0;
            let mut n_ctrl = 0.0;
            for (j, c) in ctrl.iter().enumerate() {
                let diff = j as f64 * ctrl_inc - freq;
                if diff < -window {
                    continue;
                }
                if diff > window {
                    break;
                }
                sum_ctrl += c / ctrl_inc;
                n_ctrl += 1.0;
            }
            if n_ctrl < 1.0 {
                n_ctrl = 1.0;
            }
            sum /= total;
            sum_ctrl /= n_ctrl * ctrl_total;
            let mut ratio = if sum > 0.0 { sum_ctrl / sum } else { 1.0 };
            let max_possible = og[i] * max_ratio;
            let min_possible = og[i] * min_ratio;
            let new_total = cur[i] * ratio;
            if new_total < min_possible {
                ratio = min_possible / cur[i];
                unaccounted += (min_possible - new_total).abs();
            }
            if new_total > max_possible {
                ratio = max_possible / cur[i];
                unaccounted += (max_possible - new_total).abs();
            }
            step[i] = ratio;
        }
        if total > 0.0 {
            unaccounted /= total;
        }
        if unaccounted > last_error {
            eprintln!("\tError increasing... stopping optimization.");
            break;
        }
        last_error = unaccounted;
        eprintln!(
            "\t\tNormalizing GC (Unaccounted for reads = {:.2}%)",
            unaccounted * 100.0
        );
        for i in 0..n {
            norm[i] *= step[i];
            cur[i] *= step[i];
        }
        if unaccounted < max_error {
            break;
        }
    }
    let mut text = String::from("GC%\tCount\tNormFactor\tAdjusted Counts\n");
    for i in 0..n {
        let _ = writeln!(
            text,
            "{:.6}\t{:.6}\t{:.6}\t{:.6}",
            i as f64 * inc,
            og[i],
            norm[i],
            norm[i] * og[i]
        );
    }
    fs::write(lib.directory.join("tagGCnormalization.txt"), text)?;
    lib.total_tags = 0.0;
    for (ci, chr) in lib.chrs.iter_mut().enumerate() {
        let mut total = 0.0f64;
        for (t, &gc) in chr.tags.iter_mut().zip(&profile.tag_gc[ci]) {
            if gc > -1.0 {
                let index = (gc as f64 / inc + 0.0001).floor() as usize;
                t.v = (t.v as f64 * norm[index]) as f32;
            }
            total += t.v as f64;
        }
        chr.total_tags = total;
    }
    let mut order: Vec<usize> = (0..lib.chrs.len()).collect();
    order.sort_by(|&a, &b| chr_cmp(&lib.chrs[a].name, &lib.chrs[b].name));
    for ci in order {
        lib.total_tags += lib.chrs[ci].total_tags;
    }
    lib.gc_normalized = true;
    lib.save()
}
