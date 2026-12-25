//! analyzeHiC: contact matrices from a paired-end (Hi-C) tag directory.
//!
//! Covers HOMER's matrix modes: raw counts (-raw), coverage normalized
//! counts per hundred square kb per billion reads (the default), the
//! distance-normalized observed/expected matrix (-distNorm, which builds or
//! reads the directory's HiCbackground_<res>_bp.txt model), -balance, -corr,
//! -expected and -log/-nolog, for the whole genome or a region (-chr, -pos,
//! -chr2, -pos2).
//!
//! Region values and scaling factors are single precision in HOMER (Peak::v,
//! Peak::focusRatio) and are kept that way here; sums run in the order HOMER
//! adds them, so the matrices and the background model files are identical.

use crate::findpeaks::fmt_e;
use crate::tags::chr_cmp;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io::{self, Write};

const MAXIMUM_CHR_LENGTH: i64 = 1_000_000_000;
const PSEUDO: f64 = 0.5;
const MATRIX_LIMIT: f64 = 30000.0;

const NORM_SEQDEPTH: u32 = 0x1;
const NORM_DISTANCE: u32 = 0x2;
const CORRELATION: u32 = 0x4;
const CREATEMODEL: u32 = 0x10;
const CLUSTER: u32 = 0x8;
const EXPECTED: u32 = 0x20;
const LOGPVALUES: u32 = 0x40;
const NO_MATRIX: u32 = 0x80;
const LOCISCORE: u32 = 0x100;
const INTERACTIONS: u32 = 0x200;
const CLUSTERFIXED: u32 = 0x400;
const LOGPVALUESEXACT: u32 = 0x800;
const INTERACTIONBEDFILE: u32 = 0x1000;
const NORM_ZSCORE: u32 = 0x2000;
const BOUNDARIES: u32 = 0x4000;
const INTERACTION4CBEDFILE: u32 = 0x8000;
const INTERACTIONSTATSFILES: u32 = 0x10000;
const INTERACTIONTAGFILE: u32 = 0x20000;
const RAWANDEXPECTED: u32 = 0x40000;
const NORM_BALANCED: u32 = 0x80000;
const DLR_DEFAULT_DISTANCE: i32 = 3_000_000;
const DLR_MIN_DISTANCE: f64 = 1000.0;

fn fail(msg: &str) -> ! {
    eprintln!("{}", msg);
    std::process::exit(1)
}

/// C `%f` (six decimals), with C's spelling of infinities and NaN.
fn c_f(v: f64) -> String {
    if v.is_nan() {
        if v.is_sign_negative() {
            "-nan".into()
        } else {
            "nan".into()
        }
    } else if v.is_infinite() {
        if v < 0.0 { "-inf".into() } else { "inf".into() }
    } else {
        format!("{:.6}", v)
    }
}

// ---------------------------------------------------------------------
// The tag directory

/// One end of a read pair, with its mate.
#[derive(Clone, Copy)]
struct Tag {
    p1: i32,
    d1: u8,
    /// rank of the mate's chromosome in HOMER's chromosome order
    c2: u32,
    p2: i32,
    d2: u8,
    v: f32,
}

struct Chr {
    name: String,
    tags: Vec<Tag>,
    max_pos: i32,
}

struct HicDir {
    dir: String,
    total_tags: f64,
    restriction_site: Option<String>,
    gsize: f64,
    chrs: Vec<Chr>,
    /// chromosome names by rank
    names: Vec<String>,
}

/// ChrTags::getMaxPosition: the largest position among the lines of the
/// last 10000 bytes of the tag file, the first (partial) line skipped.
fn max_position(bytes: &[u8]) -> i32 {
    let from = if bytes.len() > 10000 {
        bytes.len() - 10000
    } else {
        0
    };
    let mut max = -1i32;
    let mut count = 0;
    for line in bytes[from..].split(|&b| b == b'\n') {
        let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if cols.len() < 5 {
            continue;
        }
        count += 1;
        if count < 2 {
            continue;
        }
        let s = String::from_utf8_lossy(cols[2]);
        if let Some(p) = crate::tags::scan_int(&s) {
            if (p as i32) > max {
                max = p as i32;
            }
        }
    }
    max
}

impl HicDir {
    fn open(dir: &str, max_tbp: f32) -> io::Result<HicDir> {
        let info = fs::read_to_string(format!("{}/tagInfo.txt", dir)).map_err(|_| {
            io::Error::other(format!(
                "Could not open tag information file: {}/tagInfo.txt. Probably not a valid tag directory",
                dir
            ))
        })?;
        let mut total_tags = 0.0;
        let mut gsize = 0.0;
        let mut paired = false;
        let mut restriction_site: Option<String> = None;
        let mut chr_names: Vec<String> = Vec::new();
        for (k, raw) in info.lines().enumerate() {
            let line: Vec<&str> = raw.split('\t').collect();
            let first = line[0];
            if k == 0 {
                continue;
            }
            if first == "genome" || first.starts_with("genome=") {
                if line.len() > 2 {
                    total_tags = crate::tags::scan_float(line[2]).unwrap_or(0.0);
                }
            } else if let Some(v) = first.strip_prefix("restrictionSite=") {
                restriction_site = Some(v.to_string());
            } else if first.starts_with("pairedEnd=true") {
                paired = true;
            } else if let Some(v) = first.strip_prefix("gsizeEstimate=") {
                gsize = crate::tags::scan_int(v).unwrap_or(0) as f64;
            } else if !first.contains('=') && line.len() > 2 && !first.is_empty() {
                chr_names.push(first.to_string());
            }
        }
        if !paired {
            fail(&format!(
                "!!! Tag Directory {} doesn't appear to be a Paired-end Tag Directory!!!",
                dir
            ));
        }
        chr_names.sort_by(|a, b| chr_cmp(a, b));
        chr_names.dedup();
        // read the files, naming the mates' chromosomes as they come
        let raw: Vec<(String, Vec<u8>)> = chr_names
            .par_iter()
            .map(|c| {
                let b = fs::read(format!("{}/{}.tags.tsv", dir, c)).unwrap_or_default();
                (c.clone(), b)
            })
            .collect();
        let mut all: Vec<String> = chr_names.clone();
        for (_, b) in &raw {
            let mut seen: std::collections::HashSet<&[u8]> = Default::default();
            for line in b.split(|&c| c == b'\n') {
                if let Some(c2) = line.split(|&c| c == b'\t').nth(6) {
                    if seen.insert(c2) {
                        all.push(String::from_utf8_lossy(c2).into_owned());
                    }
                }
            }
        }
        all.sort_by(|a, b| chr_cmp(a, b));
        all.dedup();
        let rank: HashMap<&str, u32> = all
            .iter()
            .enumerate()
            .map(|(i, n)| (n.as_str(), i as u32))
            .collect();
        let chrs: Vec<Chr> = raw
            .par_iter()
            .map(|(name, b)| {
                let mut tags = Vec::new();
                let mut sorted = true;
                let mut last = i32::MIN;
                let mut names2: Vec<&[u8]> = Vec::new();
                for line in b.split(|&c| c == b'\n') {
                    let cols: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
                    if cols.len() < 3 {
                        continue;
                    }
                    if cols.len() < 10 {
                        fail(&format!(
                            "!!! Expecting paired end tags ({}/{}.tags.tsv) !!!",
                            dir, name
                        ));
                    }
                    let s = |i: usize| String::from_utf8_lossy(cols[i]).into_owned();
                    let p1 = crate::tags::scan_int(&s(2)).unwrap_or(0) as i32;
                    let d1 = crate::tags::scan_int(&s(3)).unwrap_or(0) as u8;
                    let v = crate::tags::scan_float(&s(4)).unwrap_or(0.0) as f32;
                    let c2 = rank[s(6).as_str()];
                    let p2 = crate::tags::scan_int(&s(7)).unwrap_or(0) as i32;
                    let d2 = crate::tags::scan_int(&s(8)).unwrap_or(0) as u8;
                    if p1 < last {
                        sorted = false;
                    }
                    last = p1;
                    names2.push(cols[6]);
                    tags.push(Tag {
                        p1,
                        d1,
                        c2,
                        p2,
                        d2,
                        v,
                    });
                }
                if !sorted {
                    // ChrTags::optimizePETags: sort, merge identical pairs
                    let mut ix: Vec<usize> = (0..tags.len()).collect();
                    ix.sort_by(|&a, &b| {
                        let (x, y) = (&tags[a], &tags[b]);
                        x.p1.cmp(&y.p1)
                            .then(x.d1.cmp(&y.d1))
                            .then(names2[a].cmp(names2[b]))
                            .then(x.p2.cmp(&y.p2))
                            .then(x.d2.cmp(&y.d2))
                    });
                    let mut merged: Vec<Tag> = Vec::with_capacity(tags.len());
                    for i in ix {
                        let t = tags[i];
                        if let Some(l) = merged.last_mut() {
                            if l.p1 == t.p1
                                && l.d1 == t.d1
                                && l.c2 == t.c2
                                && l.p2 == t.p2
                                && l.d2 == t.d2
                            {
                                l.v += t.v;
                                continue;
                            }
                        }
                        merged.push(t);
                    }
                    tags = merged;
                }
                if max_tbp > 0.0 {
                    for t in tags.iter_mut() {
                        if t.v > max_tbp {
                            t.v = max_tbp;
                        }
                    }
                }
                Chr {
                    name: name.clone(),
                    tags,
                    max_pos: max_position(b),
                }
            })
            .collect();
        Ok(HicDir {
            dir: dir.to_string(),
            total_tags,
            restriction_site,
            gsize,
            chrs,
            names: all,
        })
    }

    fn rank(&self, name: &str) -> u32 {
        self.names
            .binary_search_by(|n| chr_cmp(n, name))
            .map(|i| i as u32)
            .unwrap_or(u32::MAX)
    }

    /// TagLibrary::getChrSizesFromTags
    fn chr_sizes(&self) -> Vec<(String, f64)> {
        let mut total = 0.0;
        let mut out = Vec::new();
        for c in &self.chrs {
            total += c.max_pos as f64;
            out.push((c.name.clone(), c.max_pos as f64));
        }
        eprintln!("\tGenome Size={:.1}", total);
        out.push(("genome".to_string(), total));
        out
    }
}

// ---------------------------------------------------------------------
// Regions

#[derive(Clone)]
struct Region {
    /// index into HicDir::chrs (usize::MAX: not in the directory)
    chr: usize,
    chr_name: String,
    rank: u32,
    name: String,
    start: i32,
    end: i32,
    refpos: i32,
    v: f32,
    focus: f32,
    /// 0 for +, 1 for -
    strand: u8,
    /// the coordinates HOMER sorts regions by (Peak::tagStart/tagEnd: the
    /// peak as read, before -window resizing)
    tag_start: i32,
    tag_end: i32,
    /// insertion order into the peak library (hash table ties)
    ins: u32,
}

/// TagLibrary::getCoveragePeaks
fn coverage_regions(
    lib: &HicDir,
    chr: Option<&str>,
    start: i64,
    end: i64,
    res: i32,
    super_res: i32,
) -> Vec<Region> {
    let half = super_res / 2;
    let mut out = Vec::new();
    for (ci, c) in lib.chrs.iter().enumerate() {
        if chr.is_some_and(|x| x != c.name) {
            continue;
        }
        let cstart = start.max(0);
        let cend = end.min(c.max_pos as i64);
        let rank = lib.rank(&c.name);
        let mut j = cstart;
        while j < cend {
            let mid = (j + (res / 2) as i64) as i32;
            out.push(Region {
                chr: ci,
                chr_name: c.name.clone(),
                rank,
                name: format!("{}-{}", c.name, j),
                start: mid - half,
                end: mid + half,
                refpos: mid,
                v: 0.0,
                focus: 0.0,
                strand: 0,
                tag_start: mid - half,
                tag_end: mid + half,
                ins: out.len() as u32,
            });
            j += res as i64;
        }
    }
    out
}

/// PeakLibrary::setMaxChrPositions
fn clamp_regions(r: &mut [Region], sizes: &[(String, f64)]) {
    for p in r.iter_mut() {
        let max = sizes
            .iter()
            .find(|(n, _)| *n == p.chr_name)
            .map_or(0, |s| s.1 as i32);
        if p.start < 0 {
            p.start = 0;
        }
        if p.end < 0 {
            p.end = 1;
        }
        if p.start > max {
            p.start = max;
        }
        if p.end > max {
            p.end = max;
        }
    }
}

/// The contiguous range of regions on each chromosome of the directory.
fn chr_ranges(lib: &HicDir, r: &[Region]) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < r.len() {
        let mut k = i;
        while k < r.len() && r[k].chr == r[i].chr {
            k += 1;
        }
        if r[i].chr < lib.chrs.len() {
            out.push((r[i].chr, i, k));
        }
        i = k;
    }
    out
}

/// The tags whose first end falls in each region, as HOMER walks them
/// (ChrTags::getPETagTotals / the first part of ChrTags::makeHiCMatrix):
/// per region the first and last tag index, or None.
fn assign_tags(tags: &[Tag], r: &[Region]) -> Vec<Option<(usize, usize)>> {
    let mut out: Vec<Option<(usize, usize)>> = vec![None; r.len()];
    if r.is_empty() {
        return out;
    }
    let mut idx = 0;
    let mut cur_min = r[0].start;
    let mut cur_end = r[0].end;
    'tags: for (i, t) in tags.iter().enumerate() {
        let p = t.p1;
        if p < cur_min {
            continue;
        }
        while p > cur_end {
            idx += 1;
            if idx >= r.len() {
                break 'tags;
            }
            cur_min = r[idx].start;
            cur_end = r[idx].end;
        }
        for (j, reg) in r.iter().enumerate().skip(idx) {
            if reg.start > p {
                break;
            }
            if reg.end < p {
                continue;
            }
            match &mut out[j] {
                Some((_, e)) => *e = i,
                o => *o = Some((i, i)),
            }
        }
    }
    out
}

/// TagLibrary::getPETagTotals
fn pe_tag_totals(lib: &HicDir, r: &mut [Region]) {
    eprint!("\tCalculating PE Tag Coverage:");
    // one dot per chromosome of the tag directory, as HOMER walks them
    eprint!("{}", ".".repeat(lib.chrs.len()));
    for (ci, s, e) in chr_ranges(lib, r) {
        let tags = &lib.chrs[ci].tags;
        let regs = &mut r[s..e];
        for reg in regs.iter_mut() {
            reg.v = 0.0;
        }
        // tags are added one at a time to every region they fall in
        let mut idx = 0;
        if regs.is_empty() {
            continue;
        }
        let mut cur_min = regs[0].start;
        let mut cur_end = regs[0].end;
        'tags: for t in tags {
            let p = t.p1;
            if p < cur_min {
                continue;
            }
            while p > cur_end {
                idx += 1;
                if idx >= regs.len() {
                    break 'tags;
                }
                cur_min = regs[idx].start;
                cur_end = regs[idx].end;
            }
            for reg in regs.iter_mut().skip(idx) {
                if reg.start > p {
                    break;
                }
                if reg.end < p {
                    continue;
                }
                reg.v += t.v;
            }
        }
    }
    eprintln!();
}

/// TagLibrary::balancePETagTotals (-balanceNorm): coverage adjusted so
/// that the expected contacts of every region (from the read distance
/// distribution in petag.FreqDistribution_1000.txt) are the same.
fn balance_totals(lib: &HicDir, peaks: &mut [Region]) {
    let damp = 4.0;
    let n = peaks.len();
    let r = peaks[1].start - peaks[0].start;
    let sr = peaks[0].end - peaks[0].start;
    eprintln!("\tInferred res={}, superRes={}", r, sr);
    // PEFreqDistribution::readPEFreqFile
    let file = format!("{}/petag.FreqDistribution_1000.txt", lib.dir);
    let mut file_freq: Vec<f64> = Vec::new();
    let mut total_freq = 0.0;
    match fs::read(&file) {
        Err(_) => eprintln!("!!! Error, problem opening file: {}", file),
        Ok(bytes) => {
            for (k, line) in bytes.split(|&c| c == b'\n').enumerate() {
                let line = String::from_utf8_lossy(line);
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 2 || k < 1 {
                    continue;
                }
                if cols[0].starts_with('M') {
                    break;
                }
                let f = crate::tags::scan_float(cols[1]).unwrap_or(-1.0);
                total_freq += f;
                file_freq.push(f);
            }
            eprintln!(
                "\tFinished reading average contact frequency, interchr = {:.6}",
                1.0 - total_freq
            );
        }
    }
    // PEFreqDistribution::setRes
    if sr < 1000 {
        eprintln!(
            "!!!Error - Unfortunately, resolution({}) needs to equal or larger than the default ({})",
            sr, 1000
        );
        std::process::exit(0);
    }
    let flen = (file_freq.len() as i64 * 1000 / sr as i64 + 10) as usize;
    let mut freq = vec![0.0f64; flen.max(n)];
    let mut fi = 0usize;
    for (i, f) in freq.iter_mut().enumerate().take(flen) {
        let max_dist = i as i64 * sr as i64 + (sr / 2) as i64;
        while fi < file_freq.len() {
            if fi as i64 * 1000 > max_dist {
                break;
            }
            *f += file_freq[fi];
            fi += 1;
        }
    }
    let mut adj = vec![1.0f64; n];
    let mut new_adj = vec![1.0f64; n];
    let mut total = 0.0;
    let mut freq_total = 0.0;
    for (i, p) in peaks.iter().enumerate() {
        total += p.v as f64;
        freq_total += freq[i];
    }
    let mut avg = total / n as f64;
    avg *= freq_total;
    eprintln!(
        "\tavg coverage={:.6} (n={}, freqTotal={:.6})",
        avg, n, freq_total
    );
    let v: Vec<f64> = peaks.iter().map(|p| p.v as f64).collect();
    let mut error = 1e10;
    let mut iter = 0;
    while iter < 100 && error > 1e-5 {
        let diffs: Vec<f64> = (0..n)
            .into_par_iter()
            .map(|i| {
                let v1 = v[i];
                let mut ptotal = 0.0;
                for j in 0..n {
                    let f = freq[i.abs_diff(j)];
                    let expected = if i == j {
                        f * v1 * adj[i]
                    } else {
                        f * v1 * v[j] / avg * adj[i] * adj[j]
                    };
                    ptotal += expected;
                }
                ptotal - avg
            })
            .collect();
        let mut cur = 0.0;
        for i in 0..n {
            let diff = diffs[i];
            let change = (1.0 - diff / avg / damp).clamp(0.9, 1.1);
            new_adj[i] = change * adj[i];
            cur += diff * diff;
        }
        cur = f64::sqrt(cur);
        eprintln!("\terror={:.6}", cur);
        std::mem::swap(&mut adj, &mut new_adj);
        error = cur;
        iter += 1;
    }
    for (i, p) in peaks.iter_mut().enumerate() {
        let v = p.v as f64;
        let simple = avg / (v + 1e-5);
        eprintln!(
            "{:.6}\t{:.6}\t{:.6}\t{:.6}",
            v,
            avg / (v + 0.0001),
            adj[i],
            v * adj[i]
        );
        p.v = (v * (simple / adj[i])) as f32;
    }
}

// ---------------------------------------------------------------------
// The background model

#[derive(Clone)]
struct ChrModel {
    expected: Vec<f64>,
    expected_n: Vec<f64>,
    std: Vec<f64>,
    scale: Vec<f64>,
    std_scale: Vec<f64>,
    max_index: usize,
    max_used: usize,
    inter_chr: f64,
    inter_scale: f64,
    inter_n: f64,
    inter_std: f64,
    inter_std_scale: f64,
    wtotal: f64,
    std_flag: bool,
}

impl ChrModel {
    fn new(res: i32, len: usize) -> ChrModel {
        let max_index = ((MAXIMUM_CHR_LENGTH / res as i64) as usize).min(100_000_000);
        let n = len.min(max_index) + 1;
        ChrModel {
            expected: vec![0.0; n],
            expected_n: vec![0.0; n],
            std: vec![0.0; n],
            scale: vec![0.0; n],
            std_scale: vec![1.0; n],
            max_index,
            max_used: 0,
            inter_chr: 0.0,
            inter_scale: 0.0,
            inter_n: 0.0,
            inter_std: 1.0,
            inter_std_scale: 1.0,
            wtotal: 0.0,
            std_flag: false,
        }
    }

    fn ensure(&mut self, i: usize) {
        if i >= self.expected.len() {
            let n = i + 1;
            self.expected.resize(n, 0.0);
            self.expected_n.resize(n, 0.0);
            self.std.resize(n, 0.0);
            self.scale.resize(n, 0.0);
            self.std_scale.resize(n, 1.0);
        }
    }

    fn get(v: &[f64], i: usize) -> f64 {
        v.get(i).copied().unwrap_or(0.0)
    }

    /// HiCBgModelChr::smooth
    fn smooth(&mut self) {
        let n = self.expected.len().min(self.max_index);
        let mut smoothed = vec![0.0; self.std.len()];
        for i in 0..n {
            let mut avg = self.expected[i];
            let mut vavg = self.std[i];
            let mut nn = 1.0;
            let half = (((i as f64 + 1.0).ln() / 2f64.ln()) as i32) - 1;
            for j in 1..=half.max(0) as usize {
                if i + j >= self.max_index {
                    break;
                }
                avg += Self::get(&self.expected, i + j);
                vavg += Self::get(&self.std, i + j);
                nn += 1.0;
            }
            for j in 1..=half.max(0) as usize {
                if j > i {
                    break;
                }
                avg += self.expected[i - j];
                vavg += self.std[i - j];
                nn += 1.0;
            }
            self.scale[i] = avg / nn;
            smoothed[i] = vavg / nn;
            if i > 1 && self.scale[i] > self.scale[i - 1] {
                self.scale[i] = self.scale[i - 1];
            }
        }
        self.std = smoothed;
    }

    /// HiCBgModelChr::normalize
    fn normalize(&mut self) {
        self.max_used = 0;
        for i in 0..self.expected.len().min(self.max_index) {
            if self.expected_n[i] > 0.0 {
                self.expected[i] /= self.expected_n[i];
                self.expected_n[i] = 0.0;
                self.max_used = i + 1;
            } else {
                self.expected[i] = 0.0;
                self.expected_n[i] = 0.0;
            }
        }
        if self.inter_n > 0.0 {
            self.inter_chr /= self.inter_n;
        }
        self.inter_n = 0.0;
    }

    /// HiCBgModelChr::normalizeStd
    fn normalize_std(&mut self) {
        for i in 0..self.expected.len().min(self.max_index) {
            if self.expected_n[i] > 0.0 {
                self.std[i] /= self.expected_n[i];
                self.std[i] = self.std[i].sqrt();
                self.expected_n[i] = 0.0;
            } else {
                self.std[i] = 0.0;
                self.expected_n[i] = 0.0;
            }
        }
        if self.inter_n > 0.0 {
            self.inter_std /= self.inter_n;
            self.inter_std = self.inter_std.sqrt();
        }
        self.inter_n = 0.0;
    }
}

struct Model {
    g: ChrModel,
    /// chromosome models, in HOMER's chromosome order
    chrs: Vec<(String, ChrModel)>,
    res: i32,
    alloc: usize,
    filename: String,
    ready: bool,
    total_regions: i32,
    total_model_reads: f64,
    total_reads: f64,
    model_error: f64,
    full_model: bool,
    chr_sizes: Vec<(String, f64)>,
    ref_peaks: Option<Vec<Region>>,
    min_cov: f64,
    max_cov: f64,
    min_expect_cov: f64,
    std_filter: f64,
    min_filter: f64,
    min_expect_fraction: f64,
    adj_average: f64,
    good: u64,
    bad: u64,
    std_flag: bool,
}

impl Model {
    fn new(res: i32, dir: &str, lib: &HicDir) -> Model {
        let mut m = Model::empty(res, dir, lib);
        m.ready = m.load(lib);
        m
    }

    /// HiCBgModel(res, file, 1+force): a custom model file
    fn with_file(res: i32, file: &str, lib: &HicDir, load: bool) -> Model {
        let mut m = Model::empty(res, ".", lib);
        m.filename = file.to_string();
        if load {
            m.ready = m.load(lib);
        }
        m
    }

    fn empty(res: i32, dir: &str, lib: &HicDir) -> Model {
        let longest = lib.chrs.iter().map(|c| c.max_pos).max().unwrap_or(0).max(0) as usize;
        let alloc = longest / res.max(1) as usize + 100;
        if res < 100 {
            eprintln!("!!! Warning, resolution less than 100 bp...probably not a good idea!!!");
        }
        Model {
            g: ChrModel::new(res, alloc),
            chrs: Vec::new(),
            res,
            alloc,
            filename: format!("{}/HiCbackground_{}_bp.txt", dir, res),
            ready: false,
            total_regions: 0,
            total_model_reads: 0.0,
            total_reads: 0.0,
            model_error: 0.0,
            full_model: false,
            chr_sizes: Vec::new(),
            ref_peaks: None,
            min_cov: 0.0,
            max_cov: 0.0,
            min_expect_cov: 0.0,
            std_filter: 4.0,
            min_filter: 0.5,
            min_expect_fraction: 0.5,
            adj_average: 0.0,
            good: 0,
            bad: 0,
            std_flag: false,
        }
    }

    fn chr_index(&self, chr: &str) -> Option<usize> {
        self.chrs.iter().position(|(n, _)| n == chr)
    }

    fn add_chr(&mut self, chr: &str) -> usize {
        if let Some(i) = self.chr_index(chr) {
            return i;
        }
        let pos = self
            .chrs
            .iter()
            .position(|(n, _)| chr_cmp(n, chr) == std::cmp::Ordering::Greater)
            .unwrap_or(self.chrs.len());
        self.chrs
            .insert(pos, (chr.to_string(), ChrModel::new(self.res, self.alloc)));
        pos
    }

    /// HiCBgModel::setCoverageLimits
    fn set_coverage_limits(&mut self, a: f64, s: f64) {
        self.max_cov = a + s * self.std_filter;
        if self.std_filter < 0.0 || s < 0.0 {
            self.max_cov = f64::MAX;
        }
        let alt_min = a * self.min_filter;
        self.min_cov = alt_min;
        if self.min_expect_fraction < 1e-6 {
            self.min_expect_fraction = 1e-6;
        }
        self.min_expect_cov = a * self.min_expect_fraction;
        if self.min_cov < 0.5 {
            self.min_cov = 0.5;
        }
    }

    /// HiCBgModel::load
    fn load(&mut self, lib: &HicDir) -> bool {
        let Ok(text) = fs::read_to_string(&self.filename) else {
            return false;
        };
        let mut chr_names: Vec<String> = Vec::new();
        let mut ref_flag = false;
        let mut refs: Vec<Region> = Vec::new();
        self.total_reads = 0.0;
        for raw in text.split_inclusive('\n') {
            let line = raw.strip_suffix('\n').unwrap_or(raw);
            let cols: Vec<&str> = line.split('\t').collect();
            let c0 = cols[0];
            if c0.starts_with('#') {
                continue;
            }
            let f = |i: usize| {
                cols.get(i)
                    .and_then(|s| crate::tags::scan_float(s))
                    .unwrap_or(0.0)
            };
            let d = |i: usize| {
                cols.get(i)
                    .and_then(|s| crate::tags::scan_int(s))
                    .unwrap_or(0) as i32
            };
            if ref_flag {
                let (s, e) = (d(2), d(3));
                let ptotal = f(5) as f32;
                let padj = f(6) as f32;
                let chr = cols.get(1).copied().unwrap_or("");
                refs.push(Region {
                    chr: lib
                        .chrs
                        .iter()
                        .position(|c| c.name == chr)
                        .unwrap_or(usize::MAX),
                    chr_name: chr.to_string(),
                    rank: lib.rank(chr),
                    name: c0.to_string(),
                    start: s,
                    end: e,
                    refpos: ((e as i64 + s as i64) / 2) as i32,
                    v: ptotal,
                    focus: padj,
                    strand: 0,
                    tag_start: s,
                    tag_end: e,
                    ins: refs.len() as u32,
                });
                self.total_model_reads += padj as f64;
                self.total_reads += ptotal as f64;
                continue;
            }
            match c0 {
                "Adjusted Region Totals" => {
                    ref_flag = true;
                    continue;
                }
                "FullModel=true" => {
                    self.full_model = true;
                    continue;
                }
                "FullModel=false" => {
                    self.full_model = false;
                    continue;
                }
                "ModelError=" => {
                    self.model_error = f(1);
                    continue;
                }
                _ => {}
            }
            if c0 == "Resolution=" {
                if cols.len() < 2 {
                    eprintln!(
                        "\t!!! Looks like you could have an older version of a background file (going to remake)..."
                    );
                    return false;
                }
                let r = d(1);
                if r != self.res {
                    eprintln!(
                        "\n!!!!!!!!!!!!!!!!!\n\t Warning, background model has different resolution ({} vs. {} [file])!!!\n!!!!!!!!!!!!!!!!!\n",
                        self.res, r
                    );
                }
            } else if c0 == "TotalRegions=" {
                self.total_regions = d(1);
            } else if c0 == "TotalModelReads=" {
                self.total_model_reads = f(1);
            } else if let Some(chr) = c0.strip_prefix("Inter") {
                if cols.len() > 2 {
                    let (p, s) = (f(1), f(2));
                    if chr == "genome" {
                        self.g.inter_chr = p;
                        self.g.inter_std = s;
                        self.g.inter_n = 1.0;
                    } else {
                        let i = self.add_chr(chr);
                        let cc = &mut self.chrs[i].1;
                        cc.inter_chr = p;
                        cc.inter_std = s;
                        cc.inter_n = 1.0;
                    }
                } else {
                    eprintln!(
                        "\t!!! Looks like you could have an older version of a background file (going to remake)..."
                    );
                    return false;
                }
            } else if let Some(chr) = c0.strip_prefix("Size") {
                if cols.len() > 1 {
                    self.chr_sizes.push((chr.to_string(), f(1)));
                }
            } else if cols.len() > 4 {
                if c0 == "Index" {
                    chr_names = cols.iter().map(|s| s.to_string()).collect();
                }
                let b = c0.as_bytes().first().copied().unwrap_or(0);
                if !(45..=57).contains(&b) {
                    continue;
                }
                let pos = d(0);
                if pos < 0 {
                    continue;
                }
                let pos = pos as usize;
                if pos >= self.g.max_index {
                    eprintln!(
                        "!!! Out of range !!! pos = {} maxIndex = {} (resolution set at = {} Is this right?)",
                        pos, self.g.max_index, self.res
                    );
                    continue;
                }
                self.g.ensure(pos);
                self.g.expected[pos] = f(2);
                self.g.std[pos] = f(3);
                self.g.expected_n[pos] = 1.0;
                if pos >= self.g.max_used {
                    self.g.max_used = pos + 1;
                }
                let mut i = 4;
                while i < cols.len() {
                    let (p, s) = (f(i), f(i + 1));
                    if let Some(name) = chr_names.get(i) {
                        if let Some(ci) = self.chr_index(name) {
                            let cc = &mut self.chrs[ci].1;
                            if pos > cc.max_index {
                                eprintln!(
                                    "!!! Something is probably wrong with the background file - delete it!"
                                );
                            }
                            cc.ensure(pos);
                            cc.expected[pos] = p;
                            cc.std[pos] = s;
                            cc.expected_n[pos] = 1.0;
                            cc.max_used = pos + 1;
                        }
                    }
                    i += 2;
                }
            }
        }
        if ref_flag {
            refs.sort_by(|a, b| {
                chr_cmp(&a.chr_name, &b.chr_name)
                    .then(a.start.cmp(&b.start))
                    .then(a.end.cmp(&b.end))
            });
            self.ref_peaks = Some(refs);
        }
        true
    }

    /// HiCBgModel::save
    fn save(&self) -> io::Result<()> {
        let mut s = String::new();
        s.push_str(if self.full_model {
            "FullModel=true\n"
        } else {
            "FullModel=false\n"
        });
        let _ = writeln!(s, "Resolution=\t{}", self.res);
        let _ = writeln!(s, "TotalRegions=\t{}", self.total_regions);
        let _ = writeln!(s, "TotalModelReads=\t{}", c_f(self.total_model_reads));
        let _ = writeln!(s, "ModelError=\t{}", c_f(self.model_error));
        s.push('\n');
        let mut sizes = self.chr_sizes.clone();
        sizes.sort_by(|a, b| chr_cmp(&a.0, &b.0));
        for (n, v) in &sizes {
            let _ = writeln!(s, "Size{}\t{:.0}", n, v);
        }
        s.push('\n');
        for (n, c) in &self.chrs {
            let _ = writeln!(
                s,
                "Inter{}\t{}\t{}",
                n,
                fmt_e(c.inter_chr, 6),
                c_f(c.inter_std)
            );
        }
        let _ = writeln!(
            s,
            "Intergenome\t{}\t{}",
            fmt_e(self.g.inter_chr, 6),
            c_f(self.g.inter_std)
        );
        s.push('\n');
        s.push_str("Index\tDistance\tExpected Interaction Frequency\tObs/Exp Signal Std");
        for (n, _) in &self.chrs {
            let _ = write!(s, "\t{}\t{} Signal Std ", n, n);
        }
        s.push('\n');
        for i in 0..self.g.max_used {
            let _ = write!(
                s,
                "{}\t{}\t{}\t{:.6}",
                i,
                i as i64 * self.res as i64,
                fmt_e(ChrModel::get(&self.g.expected, i), 6),
                ChrModel::get(&self.g.std, i)
            );
            for (_, c) in &self.chrs {
                let _ = write!(
                    s,
                    "\t{}\t{:.6}",
                    fmt_e(ChrModel::get(&c.expected, i), 6),
                    ChrModel::get(&c.std, i)
                );
            }
            s.push('\n');
        }
        if let Some(refs) = &self.ref_peaks {
            s.push_str("\n\nAdjusted Region Totals\tchr\tstart\tend\tstrand\tPETag total\tScaling Factor\n");
            for p in refs {
                let _ = writeln!(
                    s,
                    "{}\t{}\t{}\t{}\t+\t{}\t{}",
                    p.name,
                    p.chr_name,
                    p.start,
                    p.end,
                    c_f(p.v as f64),
                    c_f(p.focus as f64)
                );
            }
        }
        fs::write(&self.filename, s)
    }

    /// HiCBgModel::normalize
    fn normalize(&mut self) {
        eprintln!("\tNormalizing...");
        let g = &mut self.g;
        g.max_used = 0;
        for i in 0..g.expected.len() {
            g.expected[i] = 0.0;
            g.expected_n[i] = 0.0;
        }
        g.inter_chr = 0.0;
        g.inter_n = 0.0;
        g.wtotal = 0.0;
        for (_, c) in self.chrs.iter_mut() {
            for j in 0..c.expected.len().min(c.max_index) {
                g.ensure(j);
                g.expected[j] += c.expected[j];
                g.expected_n[j] += c.expected_n[j];
            }
            g.wtotal += c.wtotal;
            g.inter_chr += c.inter_chr;
            g.inter_n += c.inter_n;
            c.normalize();
        }
        g.normalize();
    }

    /// HiCBgModel::normalizeStd
    fn normalize_std(&mut self) {
        eprintln!("\tnormalizing std...");
        let g = &mut self.g;
        for i in 0..g.expected.len() {
            g.expected_n[i] = 0.0;
            g.std[i] = 0.0;
        }
        g.inter_n = 0.0;
        g.inter_std = 0.0;
        for (_, c) in self.chrs.iter_mut() {
            for j in 0..c.expected.len().min(c.max_index) {
                g.ensure(j);
                g.std[j] += c.std[j];
                g.expected_n[j] += c.expected_n[j];
            }
            g.inter_std += c.inter_std;
            g.inter_n += c.inter_n;
            c.normalize_std();
        }
        g.normalize_std();
    }

    /// HiCBgModel::scale
    fn scale(&mut self) {
        self.g.smooth();
        eprintln!("\tTotal regions in background model={}", self.total_regions);
        let g = &self.g;
        for (_, c) in self.chrs.iter_mut() {
            let mut chr_total = 0.0;
            let mut avg_total = 0.0;
            for j in 0..c.max_used {
                chr_total += ChrModel::get(&c.expected, j);
                avg_total += ChrModel::get(&g.expected, j);
            }
            let mut norm = 1.0;
            c.inter_scale = g.inter_chr;
            if chr_total > 1e-10 && avg_total > 1e-10 {
                norm = chr_total / avg_total;
                c.inter_scale = c.inter_chr;
            }
            for j in 0..c.max_used {
                c.ensure(j);
                c.scale[j] = ChrModel::get(&g.scale, j) * norm;
                c.std_scale[j] = ChrModel::get(&g.std, j);
            }
            c.inter_std_scale = g.inter_std;
        }
        self.g.inter_scale = self.g.inter_chr;
    }
}

// ---------------------------------------------------------------------
// Matrix calculation (TagLibrary::calcHiCMatrix / ChrTags::makeHiCMatrix)

struct Params {
    /// the resolution the matrix is calculated at (-window)
    res: i32,
    norm_total: f64,
    gsize: f64,
    /// -relative: columns are offsets -r..r around each row (0: off)
    relative: i32,
    /// -maxDist as HOMER's interaction library applies it to the final
    /// matrix: farther cells, and other chromosomes, are left at 0 (-1: off)
    gil_max_dist: i64,
    /// -interactions / -logp: cells hold binomial log p-values
    logp: bool,
    /// -logpn: the p-values of interactions scaled to the simple expectation
    logp_inexact: bool,
    /// -interactions: record the significant cells
    inter: Option<InterOpts>,
}

#[derive(Clone, Copy)]
struct InterOpts {
    /// ln of the p-value cutoff
    threshold: f64,
    zscore: f64,
    min_dist: i64,
}

/// GenomeInteraction
struct Interaction {
    p1: usize,
    p2: usize,
    chr1: String,
    chr2: String,
    start1: i32,
    end1: i32,
    start2: i32,
    end2: i32,
    total1: f64,
    total2: f64,
    interactions: f64,
    expected: f64,
    logp: f64,
    zscore: f64,
    fdr: f64,
    thickness: i32,
    /// name read from an interaction file (-i)
    name: Option<String>,
    /// -ped: the background experiment's values
    bg: BgVals,
}

#[derive(Clone, Copy, Default)]
struct BgVals {
    total1: f64,
    total2: f64,
    interactions: f64,
    expected: f64,
    logp: f64,
    zscore: f64,
    logp_diff: f64,
}

/// One cell's values, for updating an interaction already recorded.
#[derive(Clone, Copy)]
struct CellVals {
    total1: f64,
    total2: f64,
    interactions: f64,
    expected: f64,
    logp: f64,
    zscore: f64,
    mid1: f64,
    mid2: f64,
}

/// A row HOMER went through, handed to the caller in row order.
struct RowCtx<'b> {
    rows: &'b [Region],
    cols: &'b [Region],
    col_ok: &'b [bool],
    p_index: usize,
    /// the rows of the row's chromosome
    block: (usize, usize),
    stats: &'b [f64],
    /// position of the chromosome's last tag
    final_pos: i32,
    pre: f64,
    post: f64,
}

/// Extra inputs and outputs of calc_matrix.
#[derive(Default)]
struct Ext<'a> {
    /// interactions already recorded: per row, (column, interaction index)
    targets: Option<&'a HashMap<usize, Vec<(usize, usize)>>>,
    /// the values found for them
    updates: Vec<(usize, CellVals)>,
    /// called for each row gone through (only for matrix calculations)
    on_row: Option<&'a mut dyn FnMut(&RowCtx)>,
    /// -loci: sum the scores up- and downstream of each row
    loci_min_dist: Option<i64>,
}

/// What one row contributes to a model being built: (same chromosome?,
/// distance index, value, weight) per column.
type RowModel = Vec<(bool, usize, f64, f64)>;

#[allow(clippy::too_many_arguments)]
fn calc_matrix(
    lib: &HicDir,
    peaks1: &[Region],
    peaks2: Option<&[Region]>,
    matrix: Option<&mut Vec<Vec<f64>>>,
    res: i32,
    model: &mut Model,
    flags: u32,
    total_interactions: f64,
    params: &Params,
    mut inters: Option<&mut Vec<Interaction>>,
    mut expect_mat: Option<&mut Vec<Vec<f64>>>,
    ext: &mut Ext,
) {
    let rel = params.relative;
    let same_peaks = peaks2.is_none() || rel > 0;
    let peaks2v: &[Region] = if rel > 0 {
        peaks1
    } else {
        peaks2.unwrap_or(peaks1)
    };
    let n2 = peaks2v.len();
    let seqdepth = flags & NORM_SEQDEPTH != 0;
    let distance_norm = flags & NORM_DISTANCE != 0;
    let create = flags & CREATEMODEL != 0;
    let keep_expect = expect_mat.is_some();
    let mut matrix = matrix;
    for (ci, s, e) in chr_ranges(lib, peaks1) {
        let chr = &lib.chrs[ci];
        let rows = &peaks1[s..e];
        let mut chr1_ratio = 1.0;
        if seqdepth {
            let gavg = model.total_reads / model.total_regions as f64;
            let mut avg = 0.0;
            let mut n = 0.0;
            for r in rows {
                let v = r.v as f64;
                if v < model.min_cov || v > model.max_cov {
                    continue;
                }
                avg += v;
                n += 1.0;
            }
            if n > 0.0 {
                avg /= n;
            }
            chr1_ratio = avg / gavg;
            eprintln!(
                "\t\t{} (avg coverage: {:.1}, coverage ratio={})",
                chr.name,
                avg,
                if chr1_ratio.is_finite() {
                    format!("{:.3}", chr1_ratio)
                } else {
                    c_f(chr1_ratio).replace(".000000", "")
                }
            );
        } else {
            eprintln!("\t\t{}", chr.name);
        }
        let ranges = assign_tags(&chr.tags, rows);
        // the chromosome's model
        let cm_index: Option<usize>;
        if create {
            let i = model.add_chr(&chr.name);
            if model.std_flag {
                model.chrs[i].1.std_flag = true;
            }
            cm_index = Some(i);
        } else {
            cm_index = model.chr_index(&chr.name);
            if cm_index.is_none() && flags & (NORM_DISTANCE | NORM_BALANCED) != 0 {
                eprintln!(
                    "!!! Warning: Could not find background model for {} !!!",
                    chr.name
                );
            }
        }
        let use_genome_model = cm_index.is_none() && flags & (NORM_DISTANCE | NORM_BALANCED) != 0;
        let cm: Option<&ChrModel> = match cm_index {
            Some(i) => Some(&model.chrs[i].1),
            None if use_genome_model => Some(&model.g),
            None => None,
        };
        let cm_std_flag = cm.is_some_and(|c| c.std_flag);
        let has_cm = cm.is_some();
        let cm_scale: Vec<f64> = cm.map(|c| c.scale.clone()).unwrap_or_default();
        let cm_inter = cm.map_or(0.0, |c| c.inter_scale);
        let cm_std_scale: Vec<f64> = cm.map(|c| c.std_scale.clone()).unwrap_or_default();
        let cm_inter_std = cm.map_or(1.0, |c| c.inter_std_scale);
        // inter-chromosomal scale factors of the other chromosomes
        let other_inter: Vec<Option<f64>> = lib
            .names
            .iter()
            .map(|n| model.chr_index(n).map(|i| model.chrs[i].1.inter_scale))
            .collect();
        let (min_cov, max_cov, min_expect_cov) =
            (model.min_cov, model.max_cov, model.min_expect_cov);
        let (tmr, total_reads, total_regions) = (
            model.total_model_reads,
            model.total_reads,
            model.total_regions as f64,
        );

        // the rows HOMER goes through, and the coverage bookkeeping
        let mut row_ok: Vec<bool> = vec![false; rows.len()];
        let mut good = 0u64;
        let mut bad = 0u64;
        for (i, r) in rows.iter().enumerate() {
            if ranges[i].is_none() {
                continue;
            }
            let v = r.v as f64;
            if v < min_cov || v > max_cov {
                bad += 1;
                if seqdepth {
                    continue;
                }
            } else {
                good += 1;
            }
            row_ok[i] = true;
        }
        let col_ok: Vec<bool> = peaks2v
            .iter()
            .map(|p| {
                let v = p.v as f64;
                !(seqdepth && (v < 0.5 || v < min_cov || v > max_cov))
            })
            .collect();
        // chr2 coverage ratios: HOMER works the ratio out again whenever the
        // column's chromosome differs from that of the last column it used
        // (lastChr2, kept from row to row), starting from 1.0; so the first
        // row may see different ratios than all the later ones
        let mut first_ratios: Vec<f64> = vec![1.0; n2];
        let mut later_ratios: Vec<f64> = vec![1.0; n2];
        if seqdepth && rel == 0 {
            let gavg = total_reads / total_regions;
            let ratio_from = |j: usize| -> f64 {
                let c = &peaks2v[j].chr_name;
                let mut avg = 0.0;
                let mut n = 0.0;
                for p in &peaks2v[j..] {
                    if &p.chr_name != c {
                        break;
                    }
                    let v = p.v as f64;
                    if v < min_cov || v > max_cov {
                        continue;
                    }
                    avg += v;
                    n += 1.0;
                }
                if n > 0.0 {
                    avg /= n;
                }
                avg / gavg
            };
            let mut last: Option<&str> = None;
            let mut ratio = 1.0;
            for out in [&mut first_ratios, &mut later_ratios] {
                for j in 0..n2 {
                    if !col_ok[j] {
                        continue;
                    }
                    let c = peaks2v[j].chr_name.as_str();
                    if last.is_some_and(|l| l != c) {
                        ratio = ratio_from(j);
                    }
                    last = Some(c);
                    out[j] = ratio;
                }
            }
        }
        let first_ok = row_ok.iter().position(|&x| x);
        // relative mode: are this chromosome's columns in position order?
        let block_sorted = rel > 0 && peaks2v[s..e].windows(2).all(|w| w[0].refpos <= w[1].refpos);
        let targets = ext.targets;
        let loci_min_dist = ext.loci_min_dist;
        let logp_exact = !params.logp_inexact;

        let row_calc = |i: usize| -> RowRes {
            let r = &rows[i];
            let p_index = s + i;
            let mut found: Vec<Interaction> = Vec::new();
            let mut updates: Vec<(usize, CellVals)> = Vec::new();
            let row_targets: &[(usize, usize)] = targets
                .and_then(|t| t.get(&p_index))
                .map_or(&[], |v| v.as_slice());
            let mut ti = 0usize;
            let mut logpn_msgs = 0u64;
            let (mut pre, mut post) = (0.0f64, 0.0f64);
            let (a, b) = ranges[i].unwrap();
            let peak_mid = r.refpos;
            let peak1total = r.v as f64;
            let mut cur: Vec<&Tag> = chr.tags[a..=b].iter().collect();
            cur.sort_by(|x, y| x.c2.cmp(&y.c2).then(x.p2.cmp(&y.p2)).then(x.d2.cmp(&y.d2)));
            let count = cur.len();
            let mut stats = vec![0.0f64; n2];
            // HOMER's expectedArray: the expected count of each cell
            let mut exps = vec![0.0f64; if keep_expect { n2 } else { 0 }];
            let ratios: &[f64] = if Some(i) == first_ok {
                &first_ratios
            } else {
                &later_ratios
            };
            let mut tag_index = 0usize;
            let mut cur_c2 = cur[0].c2;
            let mut cur_p2 = cur[0].p2;
            let rel_dist = rel as i64 * res as i64;
            let (j0, j1) = if rel > 0 {
                // only this chromosome's columns within maxDist
                if block_sorted {
                    let block = &peaks2v[s..e];
                    let lo =
                        block.partition_point(|p| (p.refpos as i64) < peak_mid as i64 - rel_dist);
                    let hi =
                        block.partition_point(|p| (p.refpos as i64) <= peak_mid as i64 + rel_dist);
                    (s + lo, s + hi)
                } else {
                    (s, e)
                }
            } else {
                (0, n2)
            };
            for j in j0..j1 {
                let p2 = &peaks2v[j];
                if rel > 0 && (p2.refpos as i64 - peak_mid as i64).abs() > rel_dist {
                    continue;
                }
                if params.gil_max_dist > 0 {
                    if p2.chr_name != r.chr_name {
                        continue;
                    }
                    if (p2.refpos as i64 - peak_mid as i64).abs() > params.gil_max_dist {
                        continue;
                    }
                }
                if !col_ok[j] {
                    continue;
                }
                let (cur_start, cur_end) = (p2.start, p2.end);
                let mut interactions = 0.0f64;
                let mut mid1 = 0.0f64;
                let mut mid2 = 0.0f64;
                let mut skip = false;
                let mut cmp = p2.rank.cmp(&cur_c2);
                if cmp == std::cmp::Ordering::Less {
                    skip = true;
                }
                if cmp == std::cmp::Ordering::Equal && cur_p2 > cur_end {
                    skip = true;
                }
                while !skip && (cmp == std::cmp::Ordering::Greater || cur_p2 < cur_start) {
                    tag_index += 1;
                    if tag_index >= count {
                        skip = true;
                        break;
                    }
                    cur_c2 = cur[tag_index].c2;
                    cur_p2 = cur[tag_index].p2;
                    cmp = p2.rank.cmp(&cur_c2);
                    if cmp == std::cmp::Ordering::Less {
                        skip = true;
                        break;
                    }
                    if cmp == std::cmp::Ordering::Equal && cur_p2 > cur_end {
                        skip = true;
                        break;
                    }
                }
                if !skip {
                    for t in &cur[tag_index..] {
                        if t.c2 != p2.rank {
                            break;
                        }
                        if t.p2 > cur_end {
                            break;
                        }
                        interactions += t.v as f64;
                        mid1 += t.p1 as f64 * t.v as f64;
                        mid2 += t.p2 as f64 * t.v as f64;
                    }
                }
                if interactions > 0.0 {
                    mid1 /= interactions;
                    mid2 /= interactions;
                }
                stats[j] = interactions;
                if params.norm_total > 0.0 {
                    stats[j] *= params.norm_total / total_interactions;
                }
                let same = p2.chr_name == r.chr_name;
                let mut distance = i32::MAX;
                if same {
                    distance = peak_mid - p2.refpos;
                    if distance < -1 {
                        distance = -distance;
                    }
                }
                if seqdepth {
                    let mut p1total = peak1total;
                    let mut p2total = p2.v as f64;
                    let simple_expect = p1total * p2total / total_interactions;
                    if p1total < min_expect_cov {
                        p1total = min_expect_cov;
                    }
                    if p2total < min_expect_cov {
                        p2total = min_expect_cov;
                    }
                    let mut expect;
                    let mut esize = 0.0;
                    let mut std_scale = 1.0f64;
                    let mut zscore = 0.0f64;
                    let mut logp = 0.0f64;
                    if distance_norm {
                        expect = (p1total * r.focus as f64) * (p2total * p2.focus as f64);
                        expect /= tmr;
                        if distance < i32::MAX {
                            let dist_bin = distance as f64 / res as f64;
                            let bin1 = dist_bin.floor() as i64;
                            let mut bin2 = dist_bin.ceil() as i64;
                            if bin1 == bin2 {
                                bin2 += 1;
                            }
                            let w1 = 1.0 - (dist_bin - bin1 as f64);
                            let w2 = 1.0 - (bin2 as f64 - dist_bin);
                            let sf = |b: i64| {
                                if b < 0 {
                                    0.0
                                } else {
                                    ChrModel::get(&cm_scale, b as usize)
                                }
                            };
                            expect *= sf(bin1) * w1 + sf(bin2) * w2;
                            let sd = |b: i64| {
                                if b < 0 {
                                    0.0
                                } else {
                                    cm_std_scale.get(b as usize).copied().unwrap_or(1.0)
                                }
                            };
                            std_scale = sd(bin1) * w1 + sd(bin2) * w2;
                        } else {
                            match other_inter[p2.rank as usize] {
                                None => expect *= cm_inter,
                                Some(o) => expect *= (cm_inter * o).sqrt(),
                            }
                            std_scale = cm_inter_std;
                        }
                    } else if flags & NORM_BALANCED != 0 {
                        expect =
                            (p1total * r.focus as f64 / tmr) * (p2total * p2.focus as f64 / tmr);
                        expect *= total_reads;
                        esize = total_regions;
                    } else {
                        expect = p1total * p2total;
                        expect /= total_interactions;
                        esize = params.gsize / res as f64;
                    }
                    if keep_expect {
                        exps[j] = expect;
                    }
                    stats[j] = interactions / expect;
                    if !create && flags & RAWANDEXPECTED != 0 {
                        stats[j] = interactions;
                        if params.norm_total > 0.0 {
                            stats[j] *= params.norm_total / total_interactions;
                        }
                    } else if !create {
                        if distance_norm {
                            stats[j] = (PSEUDO + interactions) / (PSEUDO + expect);
                        } else {
                            let mut erpp = total_interactions / (esize * esize);
                            if params.norm_total > 0.0 {
                                erpp = params.norm_total / (esize * esize);
                            }
                            let prod = chr1_ratio * ratios[j];
                            if prod < 0.75 {
                                erpp *= prod;
                            }
                            if expect < erpp / 100.0 {
                                expect = erpp / 100.0;
                            }
                            let factor = expect / erpp;
                            stats[j] = interactions / factor;
                        }
                        if std_scale > 0.0001 {
                            zscore = stats[j] / std_scale;
                        }
                        if has_cm && flags & NORM_ZSCORE != 0 {
                            stats[j] = zscore;
                        }
                    } else if cm_std_flag {
                        stats[j] = ((PSEUDO + interactions) / (PSEUDO + expect)).ln() / 2f64.ln();
                    } else if p2.v > 0.0 {
                        stats[j] = interactions;
                    } else {
                        stats[j] = 0.0;
                    }
                    if flags & EXPECTED != 0 {
                        stats[j] = expect;
                        if params.norm_total > 0.0 {
                            stats[j] *= params.norm_total / total_interactions;
                        }
                    }
                    if params.logp {
                        let peak2total = p2.v as f64;
                        let min_total = peak1total.min(peak2total);
                        if min_total > 2.0 {
                            let mut x = interactions.min(min_total);
                            let mut ratio = expect / min_total;
                            if !logp_exact {
                                logpn_msgs += 1;
                                x = interactions / expect * simple_expect;
                                ratio = simple_expect / min_total;
                            }
                            let ratio = ratio.clamp(0.0, 1.0);
                            let (n, k) = (min_total as u32, x as u32);
                            logp = if x > expect {
                                crate::stats::logbinomial(n, k, ratio, n)
                            } else {
                                -crate::stats::ilogbinomial(n, k, ratio, n)
                            };
                        }
                        stats[j] = logp;
                    }
                    if let Some(md) = loci_min_dist {
                        if distance as i64 >= md {
                            if same && peak_mid - p2.refpos < -1 {
                                pre += stats[j];
                            } else if same {
                                post += stats[j];
                            }
                        }
                    }
                    if targets.is_some() {
                        while ti < row_targets.len() && row_targets[ti].0 < j {
                            ti += 1;
                        }
                        if ti < row_targets.len() && row_targets[ti].0 == j {
                            updates.push((
                                row_targets[ti].1,
                                CellVals {
                                    total1: peak1total,
                                    total2: p2.v as f64,
                                    interactions,
                                    expected: expect,
                                    logp,
                                    zscore,
                                    mid1,
                                    mid2,
                                },
                            ));
                        }
                    } else if let Some(io) = params.inter {
                        if logp < io.threshold
                            && distance as i64 >= io.min_dist
                            && zscore > io.zscore
                            && (!same_peaks || p2.chr_name != r.chr_name || p2.start < r.start)
                        {
                            let t = (-logp / 5.0 * (10000.0 / (10000.0 + res as f64 / 3.0))) as i32;
                            let thickness = t.max(1) * 2;
                            found.push(Interaction {
                                p1: p_index,
                                p2: j,
                                chr1: r.chr_name.clone(),
                                chr2: p2.chr_name.clone(),
                                start1: mid1 as i32 - res / 2,
                                end1: mid1 as i32 + res / 2,
                                start2: mid2 as i32 - res / 2,
                                end2: mid2 as i32 + res / 2,
                                total1: peak1total,
                                total2: p2.v as f64,
                                interactions,
                                expected: expect,
                                logp,
                                zscore,
                                fdr: 1.0,
                                thickness,
                                name: None,
                                bg: BgVals::default(),
                            });
                        }
                    }
                }
            }
            // the model's share of this row
            let mut rm: RowModel = Vec::new();
            if create {
                rm.reserve(n2);
                for j in 0..n2 {
                    if !col_ok[j] {
                        continue;
                    }
                    let p2 = &peaks2v[j];
                    let peak2total = p2.v as f64;
                    let w = peak1total * peak2total / total_interactions;
                    let mut norm_v = stats[j] / (w * n2 as f64);
                    if cm_std_flag {
                        norm_v = stats[j];
                    }
                    if p2.chr_name == r.chr_name {
                        let diff = ((p2.end as i64 + p2.start as i64) / 2 - peak_mid as i64).abs();
                        let x = (diff as f64 / res as f64 + 0.5).floor() as usize;
                        if cm_std_flag {
                            rm.push((true, x, norm_v * norm_v * w, w));
                        } else {
                            rm.push((true, x, norm_v * w, w));
                        }
                    } else if cm_std_flag {
                        rm.push((false, 0, norm_v * norm_v * w, w));
                    } else {
                        rm.push((false, 0, norm_v * w, w));
                    }
                }
            }
            RowRes {
                stats,
                rm,
                found,
                exps,
                updates,
                logpn_msgs,
                pre,
                post,
            }
        };

        let ok_rows: Vec<usize> = (0..rows.len()).filter(|&i| row_ok[i]).collect();
        let final_pos = chr.tags.last().map_or(0, |t| t.p1);
        let mut logpn_msgs = 0u64;
        if create {
            // contributions are added in HOMER's order, a block at a time
            for chunk in ok_rows.chunks(64) {
                let res_rows: Vec<(usize, RowRes)> =
                    chunk.par_iter().map(|&i| (i, row_calc(i))).collect();
                let cmi = cm_index.unwrap();
                let c = &mut model.chrs[cmi].1;
                for (i, RowRes { rm, .. }) in res_rows {
                    c.wtotal += rows[i].v as f64;
                    for (same, x, a, w) in rm {
                        if same {
                            if x < c.max_index {
                                c.ensure(x);
                                if cm_std_flag {
                                    c.std[x] += a;
                                } else {
                                    c.expected[x] += a;
                                }
                                c.expected_n[x] += w;
                            } else {
                                eprintln!("!! Potential problem, x is greater than max index");
                            }
                        } else {
                            if cm_std_flag {
                                c.inter_std += a;
                            } else {
                                c.inter_chr += a;
                            }
                            c.inter_n += w;
                        }
                    }
                }
            }
        } else if matrix.is_some()
            || inters.is_some()
            || ext.on_row.is_some()
            || ext.targets.is_some()
        {
            // rows a block at a time, so only a block of row vectors is held
            // when there is no matrix; interactions are kept in row order
            for chunk in ok_rows.chunks(256) {
                let out: Vec<(usize, RowRes)> =
                    chunk.par_iter().map(|&i| (i, row_calc(i))).collect();
                for (i, rr) in out {
                    let RowRes {
                        stats,
                        found,
                        exps,
                        updates,
                        pre,
                        post,
                        ..
                    } = rr;
                    logpn_msgs += rr.logpn_msgs;
                    if let Some(list) = inters.as_deref_mut() {
                        list.extend(found);
                    }
                    ext.updates.extend(updates);
                    if let Some(f) = ext.on_row.as_deref_mut() {
                        f(&RowCtx {
                            rows: peaks1,
                            cols: peaks2v,
                            col_ok: &col_ok,
                            p_index: s + i,
                            block: (s, e),
                            stats: &stats,
                            final_pos,
                            pre,
                            post,
                        });
                    }
                    let Some(mat) = matrix.as_deref_mut() else {
                        continue;
                    };
                    let p_index = s + i;
                    let row = &mut mat[p_index];
                    let mut erow = expect_mat.as_deref_mut().map(|e| &mut e[p_index]);
                    for j in 0..n2 {
                        if !col_ok[j] {
                            continue;
                        }
                        let jj = if rel > 0 {
                            let jj = j as i64 - p_index as i64 + rel as i64;
                            if jj < 0 || jj > 2 * rel as i64 {
                                continue;
                            }
                            jj as usize
                        } else {
                            j
                        };
                        row[jj] += stats[j];
                        if let Some(e) = erow.as_deref_mut() {
                            e[jj] += exps[j];
                        }
                    }
                }
            }
        }
        for _ in 0..logpn_msgs {
            eprintln!("Don't use this option (normalizeing logp)- something is wrong...");
        }
        model.good += good;
        model.bad += bad;
    }
    eprintln!();
}

/// What calc_matrix works out for one row.
struct RowRes {
    stats: Vec<f64>,
    rm: RowModel,
    found: Vec<Interaction>,
    exps: Vec<f64>,
    updates: Vec<(usize, CellVals)>,
    logpn_msgs: u64,
    pre: f64,
    post: f64,
}

// ---------------------------------------------------------------------
// Model fitting

/// PeakLibrary::adjustPETagTotalsForModel: iterate each region's scaling
/// factor until the expected coverage matches the observed.
fn adjust_totals_for_model(model: &mut Model) {
    let res = model.res;
    let mut refs = model.ref_peaks.take().unwrap();
    let n = refs.len();
    let mut tmp = vec![1.0f64; n];
    let mut errors = vec![0.0f64; n];
    for p in refs.iter_mut() {
        p.focus = 1.0;
    }
    // Peak::v and Peak::focusRatio are floats: their product is a float
    let sum_in_order = |refs: &[Region]| {
        let mut t = 0.0;
        for p in refs {
            t += (p.v * p.focus) as f64;
        }
        t
    };
    model.total_model_reads = sum_in_order(&refs);
    // chromosome blocks of the reference regions
    let mut blocks: Vec<(String, usize, usize)> = Vec::new();
    {
        let mut i = 0;
        while i < n {
            let mut k = i;
            while k < n && refs[k].chr_name == refs[i].chr_name {
                k += 1;
            }
            blocks.push((refs[i].chr_name.clone(), i, k));
            i = k;
        }
    }
    let max_iter = 1000;
    let large_window = 40;
    let mut history = vec![0.0f64; max_iter];
    let mut no_improve = 0;
    let mut last_change = f32::MAX as f64;
    let mut total_change = 0.0;
    for it in 0..max_iter {
        total_change = 0.0;
        let tmr = if model.total_model_reads < 1.0 {
            1.0
        } else {
            model.total_model_reads
        };
        for (chr, bs, be) in &blocks {
            let cmi = model.chr_index(chr);
            let cm: &ChrModel = cmi.map_or(&model.g, |i| &model.chrs[i].1);
            let mut expect_inter = 0.0;
            let mut min_index = usize::MAX;
            let mut max_index = 0usize;
            for (i, p) in refs.iter().enumerate() {
                if &p.chr_name != chr {
                    let mut e = (p.v * p.focus) as f64;
                    let other = model
                        .chr_index(&p.chr_name)
                        .map_or(cm.inter_scale, |o| model.chrs[o].1.inter_scale);
                    e *= (cm.inter_scale * other).sqrt();
                    expect_inter += e;
                } else {
                    if i < min_index {
                        min_index = i;
                    }
                    if i > max_index {
                        max_index = i + 1;
                    }
                }
            }
            expect_inter /= tmr;
            let refs_ro = &refs;
            let out: Vec<(f64, f64)> = (*bs..*be)
                .into_par_iter()
                .map(|i| {
                    let p = &refs_ro[i];
                    let mut exp_total = expect_inter;
                    for q in refs_ro.iter().take(max_index).skip(min_index) {
                        let mut e = (q.v * q.focus) as f64 / tmr;
                        let distance = (p.refpos - q.refpos).abs();
                        let bin = ((distance + res / 2) / res) as usize;
                        e *= ChrModel::get(&cm.scale, bin);
                        exp_total += e;
                    }
                    let adj = (p.v * p.focus) as f64;
                    exp_total *= adj;
                    let error = (exp_total - p.v as f64).abs();
                    let mut ratio = 1.0;
                    if exp_total > 0.0 {
                        ratio = p.v as f64 / exp_total;
                    }
                    (error, p.focus as f64 * ratio)
                })
                .collect();
            for (k, (e, t)) in out.into_iter().enumerate() {
                errors[bs + k] = e;
                tmp[bs + k] = t;
            }
            for e in &errors[*bs..*be] {
                total_change += e;
            }
        }
        history[it] = total_change;
        eprintln!("\tIteration {}, delta={:.1}", it + 1, total_change);
        if it > large_window && total_change > history[it - large_window] / 4.0 {
            eprintln!("\tProbably not going to converge... hopefully good enough!!");
            break;
        }
        if total_change > last_change - 0.5 {
            no_improve += 1;
        } else {
            no_improve = 0;
        }
        for (p, t) in refs.iter_mut().zip(&tmp) {
            p.focus = *t as f32;
        }
        model.total_model_reads = sum_in_order(&refs);
        if total_change < 1.0 {
            break;
        }
        if no_improve >= 3 {
            break;
        }
        last_change = total_change;
    }
    model.model_error = total_change;
    let mut bad = 0;
    for (i, e) in errors.iter().enumerate() {
        if *e > 1.0 {
            if bad == 0 {
                eprintln!("\tPeaks with scaling problems:");
            }
            eprintln!(
                "\t\t{}\t{}\tError:{:.6}",
                refs[i].chr_name, refs[i].start, e
            );
            bad += 1;
        }
    }
    model.ref_peaks = Some(refs);
}

/// PeakLibrary::adjustPETagTotalsWithModel: each region's coverage and
/// scaling factor from the model's reference regions.
fn adjust_with_model(peaks: &mut [Region], model: &Model, use_totals: bool) -> f64 {
    let Some(refs) = &model.ref_peaks else {
        fail("\tUsing old background model - update with \"-force\" to continue");
    };
    let res = model.res;
    let dres = res as f64;
    let mut accuracy = 0.0;
    let mut acc_n = 0.0;
    let mut avg_factor = 0.0;
    let mut nnn = 0.0;
    let mut ri = 0usize;
    let mut unset: Vec<usize> = Vec::new();
    for (i, p) in peaks.iter_mut().enumerate() {
        while ri < refs.len()
            && chr_cmp(&refs[ri].chr_name, &p.chr_name) == std::cmp::Ordering::Less
        {
            ri += 1;
        }
        while ri < refs.len()
            && chr_cmp(&refs[ri].chr_name, &p.chr_name) == std::cmp::Ordering::Equal
            && refs[ri].refpos + res < p.refpos
        {
            ri += 1;
        }
        if ri >= refs.len() {
            break;
        }
        if chr_cmp(&refs[ri].chr_name, &p.chr_name) != std::cmp::Ordering::Equal {
            continue;
        }
        let mut factor = 0.0f64;
        let mut total_v = 0.0f64;
        let mut w = 0.0f64;
        let mut max = 0.0f64;
        for k in [ri, ri + 1] {
            if k >= refs.len() {
                continue;
            }
            let q = &refs[k];
            if k == ri + 1 && chr_cmp(&q.chr_name, &p.chr_name) != std::cmp::Ordering::Equal {
                continue;
            }
            if q.refpos >= p.refpos - res && q.refpos <= p.refpos + res && q.v > 0.5 {
                // log() of a float is C++'s single precision overload
                let f = q.focus.ln() as f64;
                let dist = q.refpos - p.refpos;
                let w1 = 1.0 - (dist as f64 / dres).abs();
                if w1 > max {
                    max = w1;
                }
                factor += f * w1;
                w += w1;
                total_v += q.v as f64 * w1;
            }
        }
        if w > 0.00001 {
            factor /= w;
            factor = factor.exp();
            p.focus = factor as f32;
            if use_totals {
                p.v = (total_v / w) as f32;
            }
            if p.v > 0.0 {
                avg_factor += factor / p.v as f64;
                nnn += 1.0;
            }
        } else {
            p.focus = -1.0;
            unset.push(i);
        }
        if max > 0.05 {
            accuracy += max;
            acc_n += 1.0;
        }
    }
    if nnn > 0.0 {
        avg_factor /= nnn;
    }
    for p in peaks.iter_mut() {
        if p.focus < 0.0 {
            p.focus = (p.v as f64 * avg_factor) as f32;
        }
    }
    accuracy / acc_n
}

/// TagLibrary::makeHiCBgModel (-fullModel, the default)
/// The regions TagLibrary::makeHiCBgModel builds a model from: None for
/// the whole genome, or the regions given (peaks1 / peaks2, already in
/// their default order), which are the genomic reference themselves when
/// `genome` is set.
struct ModelRegions<'a> {
    peaks1: &'a mut Vec<Region>,
    peaks2: Option<&'a mut Vec<Region>>,
    genome: bool,
}

/// TagLibrary::makeHiCBgModel
fn make_model(
    lib: &HicDir,
    model: &mut Model,
    full_model: bool,
    given: Option<ModelRegions>,
) -> io::Result<()> {
    if !full_model {
        eprintln!("\tGenerating Background using -quickModel");
        fail("!!! -quickModel is not supported by homer-rs");
    }
    eprintln!("\tGenerating Background using -fullModel");
    let res = model.res;
    // refs: the genomic reference; subset: the regions the model is
    // calculated from when they are not the reference
    let (mut refs, mut subset, mut peaks2, genome_ref) = match given {
        Some(g) if g.genome => (std::mem::take(g.peaks1), None, g.peaks2, Some(g.peaks1)),
        Some(g) => (
            coverage_regions(lib, None, -1, 1_000_000_000, res, res),
            Some(g.peaks1),
            g.peaks2,
            None,
        ),
        None => (
            coverage_regions(lib, None, -1, 1_000_000_000, res, res),
            None,
            None,
            None,
        ),
    };
    if subset.is_some() {
        eprintln!("\tGenerating background model from a user specified subset of the genome");
    }
    model.total_regions = refs.len() as i32;
    model.total_model_reads = lib.total_tags;
    if peaks2.is_some() {
        eprintln!("\tNon-symetrical background...");
    }
    let total_interactions = lib.total_tags;
    model.chr_sizes = lib.chr_sizes();
    match subset.as_deref_mut() {
        Some(p) => pe_tag_totals(lib, p),
        None => pe_tag_totals(lib, &mut refs),
    }
    if let Some(p) = peaks2.as_deref_mut() {
        eprintln!("\tCalculating read coverage of 2nd set of peaks");
        pe_tag_totals(lib, p);
    }
    if subset.is_some() {
        eprintln!("\tCalculating read coverage of genomic reference (differs from input files)");
        pe_tag_totals(lib, &mut refs);
    }
    {
        let p1: &[Region] = subset.as_deref().unwrap_or(&refs);
        let p2: &[Region] = peaks2.as_deref().map_or(&[], |p| p);
        let mut avg = 0.0;
        let mut n = 0.0;
        for p in p1.iter().chain(p2) {
            avg += p.v as f64;
            n += 1.0;
        }
        avg /= n;
        let mut std = 0.0;
        for p in p1.iter().chain(p2) {
            std += (p.v as f64 - avg) * (p.v as f64 - avg);
        }
        std /= n;
        std = std.sqrt();
        model.set_coverage_limits(avg, std);
        let mut cavg = 0.0;
        let mut navg = 0.0;
        for p in p1.iter().chain(p2) {
            let v = p.v as f64;
            if v < model.min_cov || v > model.max_cov {
                continue;
            }
            cavg += v;
            navg += 1.0;
        }
        cavg /= navg;
        model.adj_average = cavg;
        eprintln!(
            "\tAvg interactions per peak = {:.1} +/- {:.1} ({:.1})",
            avg, std, cavg
        );
    }
    model.full_model = true;
    eprintln!("\n\tFinding Interactions to average into expected profile (-fullModel)...");
    let params = Params {
        res,
        norm_total: -2.0,
        gsize: lib.gsize,
        relative: 0,
        gil_max_dist: -1,
        logp: false,
        logp_inexact: false,
        inter: None,
    };
    calc_matrix(
        lib,
        subset.as_deref().unwrap_or(&refs),
        peaks2.as_deref().map(|p| &p[..]),
        None,
        res,
        model,
        NORM_SEQDEPTH | CREATEMODEL,
        total_interactions,
        &params,
        None,
        None,
        &mut Ext::default(),
    );
    model.normalize();
    model.scale();
    model.ref_peaks = Some(refs);
    model.save()?;
    adjust_totals_for_model(model);
    model.save()?;
    if let Some(p) = subset.as_deref_mut() {
        adjust_with_model(p, model, false);
    }
    if let Some(p) = peaks2.as_deref_mut() {
        adjust_with_model(p, model, false);
    }
    model.std_flag = true;
    let flags = NORM_SEQDEPTH | CREATEMODEL | NORM_BALANCED | NORM_DISTANCE;
    eprintln!("\n\tCalculating Variation:");
    let refs = model.ref_peaks.take().unwrap();
    calc_matrix(
        lib,
        subset.as_deref().unwrap_or(&refs),
        peaks2.as_deref().map(|p| &p[..]),
        None,
        res,
        model,
        flags,
        total_interactions,
        &params,
        None,
        None,
        &mut Ext::default(),
    );
    // the given genomic reference is the model's own (one object in HOMER)
    if let Some(g) = genome_ref {
        *g = refs.clone();
    }
    model.ref_peaks = Some(refs);
    model.normalize_std();
    model.std_flag = false;
    model.save()?;
    eprintln!("\tFinished Generating Background Model");
    Ok(())
}

// ---------------------------------------------------------------------
// Significant interactions (GenomeInteractionLibrary)

/// optimizeInteractionArray: sort by p-value, drop overlapping calls when
/// windows overlap (-window larger than -res), then Benjamini FDR.
fn optimize_interactions(list: &mut Vec<Interaction>, remove_overlap: bool, total_tests: f64) {
    sort_interactions(list);
    if remove_overlap {
        remove_overlapping(list);
    }
    // calculateBenjaminiFDR
    let log_tests = total_tests.ln();
    let mut last_fdr = -1e10f64;
    let mut last_index: i64 = -1;
    let n = list.len();
    for i in 0..n {
        if i + 1 < n && list[i + 1].logp - list[i].logp < 1e-100 {
            continue;
        }
        let mut log_fdr = list[i].logp + log_tests - (i as f64 + 1.0).ln();
        if log_fdr > 0.0 {
            log_fdr = 0.0;
        }
        if log_fdr < last_fdr {
            log_fdr = last_fdr;
        }
        let mut j = i as i64;
        while j > last_index {
            list[j as usize].fdr = log_fdr.exp();
            j -= 1;
        }
        last_fdr = log_fdr;
        last_index = i as i64;
    }
}

/// cmpInteractions (glibc's qsort is a stable merge sort here)
fn sort_interactions(list: &mut [Interaction]) {
    list.sort_by(|a, b| {
        a.logp
            .partial_cmp(&b.logp)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(
                a.interactions
                    .partial_cmp(&b.interactions)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
    });
}

/// removeOverlappingInteractions
fn remove_overlapping(list: &mut Vec<Interaction>) {
    let n = list.len();
    // `best` walks the p-value order; `loc` is the same set by position
    let mut loc: Vec<usize> = (0..n).collect();
    loc.sort_by(|&a, &b| {
        chr_cmp(&list[a].chr1, &list[b].chr1).then(list[a].start1.cmp(&list[b].start1))
    });
    let mut index = vec![0usize; n];
    for (k, &li) in loc.iter().enumerate() {
        index[li] = k;
    }
    let mut mask = vec![false; n];
    for bi in 0..n {
        let idx = index[bi];
        let logp = list[bi].logp;
        let (b_chr, b_start1, b_end1, b_start2, b_end2) = (
            list[bi].chr1.clone(),
            list[bi].start1,
            list[bi].end1,
            list[bi].start2,
            list[bi].end2,
        );
        for k in idx + 1..n {
            let j = loc[k];
            if list[j].chr1 != b_chr || list[j].start1 > b_end1 {
                break;
            }
            if list[j].start2 <= b_end2 && list[j].end2 >= b_start2 && list[j].logp >= logp {
                list[j].logp += 0.000001;
                mask[k] = true;
            }
        }
        for k in (0..idx).rev() {
            let j = loc[k];
            if list[j].chr1 != b_chr || list[j].end1 < b_start1 {
                break;
            }
            if list[j].start2 <= b_end2 && list[j].end2 >= b_start2 && list[j].logp >= logp {
                list[j].logp += 0.000001;
                mask[k] = true;
            }
        }
    }
    let mut slots: Vec<Option<Interaction>> = std::mem::take(list).into_iter().map(Some).collect();
    for (k, &li) in loc.iter().enumerate() {
        if !mask[k] {
            list.push(slots[li].take().unwrap());
        }
    }
    sort_interactions(list);
}

/// GenomeInteractionLibrary::print
fn print_interactions(
    list: &[Interaction],
    peaks1: &[Region],
    peaks2: &[Region],
    total_tests: f64,
    center: bool,
    bg: bool,
) -> String {
    let mut out = String::new();
    out.push_str("InteractionID\tPeakID(1)\tchr(1)\tstart(1)\tend(1)\tstrand(1)\tTotal Reads(1)");
    out.push_str("\tPeakID(2)\tchr(2)\tstart(2)\tend(2)\tstrand(2)\tTotal Reads(2)\tDistance\t");
    let _ = write!(
        out,
        "Interaction Reads\tExpected Reads\tZ-score\tLogP\tFDR(Benjamini, based on {} total tests)",
        fmt_e(total_tests, 2)
    );
    if bg {
        out.push_str("\tBg Interaction Reads\tBg Expected Reads\tBg Z-score\tBg LogP");
        out.push_str("\tBg Total Reads Peak1\tBg Total Reads Peak2");
        out.push_str("\tLogP vs. Bg\tZ-score Difference vs. Bg");
    }
    out.push_str("\tCircos Thickness\n");
    let sd = |p: &Region| if p.strand == 1 { '-' } else { '+' };
    for (k, g) in list.iter().enumerate() {
        let a = &peaks1[g.p1];
        let b = &peaks2[g.p2];
        match &g.name {
            Some(n) => out.push_str(n),
            None => {
                let _ = write!(out, "interaction{}", k + 1);
            }
        }
        let _ = write!(out, "\t{}\t{}", a.name, g.chr1);
        if center {
            let _ = write!(out, "\t{}\t{}", g.start1, g.end1);
        } else {
            let _ = write!(out, "\t{}\t{}", a.start, a.end);
        }
        let _ = write!(out, "\t{}\t{:.1}\t{}\t{}", sd(a), g.total1, b.name, g.chr2);
        if center {
            let _ = write!(out, "\t{}\t{}", g.start2, g.end2);
        } else {
            let _ = write!(out, "\t{}\t{}", b.start, b.end);
        }
        let _ = write!(out, "\t{}\t{:.1}", sd(b), g.total2);
        if g.chr1 == g.chr2 {
            let _ = write!(out, "\t{}", (g.start1 - g.start2).abs());
        } else {
            out.push_str("\tinterchromosomal");
        }
        let _ = write!(
            out,
            "\t{}\t{}\t{}\t{}\t{}",
            c_f(g.interactions),
            c_f(g.expected),
            c_f(g.zscore),
            c_f(g.logp),
            c_f(g.fdr)
        );
        if bg {
            let z = &g.bg;
            let _ = write!(
                out,
                "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                c_f(z.interactions),
                c_f(z.expected),
                c_f(z.zscore),
                c_f(z.logp),
                c_f(z.total1),
                c_f(z.total2),
                c_f(z.logp_diff),
                c_f(g.zscore - z.zscore)
            );
        }
        let _ = writeln!(out, "\t{}", g.thickness);
    }
    out
}

// ---------------------------------------------------------------------
// Matrix post-processing

/// balanceMatrix (analyzeHiC.cpp)
fn balance(matrix: &[Vec<f64>], size: usize, size2: usize) -> Vec<Vec<f64>> {
    let rel = size != size2;
    let half_j = ((size2 as f64 + 0.5).floor() / 2.0) as i64;
    let damp = 0.5;
    let min_error = 1e-7;
    let max_iter = 100;
    let mut bal: Vec<Vec<f64>> = matrix.to_vec();
    let mut norm = vec![1.0; size];
    let mut adjust = vec![1.0; size];
    let row_sums = |m: &[Vec<f64>], adjust: &mut [f64]| -> f64 {
        let sums: Vec<f64> = m
            .iter()
            .map(|r| {
                let mut s = 0.0;
                for v in r {
                    s += v;
                }
                s
            })
            .collect();
        let mut avg = 0.0;
        let mut n = 0;
        for s in &sums {
            adjust.fill(1.0);
            let _ = s;
        }
        adjust.fill(1.0);
        for s in &sums {
            if *s > 0.0 {
                avg += s;
                n += 1;
            }
        }
        if n > 0 {
            avg /= n as f64;
        }
        let mut error = 0.0;
        for (i, s) in sums.iter().enumerate() {
            if *s > 0.0 {
                adjust[i] = avg / s;
                error += (s - avg) * (s - avg);
            }
        }
        if n > 0 {
            error /= n as f64;
        }
        error.sqrt()
    };
    let _ = row_sums(&bal, &mut adjust);
    let mut iteration = 0;
    loop {
        iteration += 1;
        for i in 0..size {
            let target = norm[i] * adjust[i];
            norm[i] += (target - norm[i]) * damp;
        }
        bal.par_iter_mut().enumerate().for_each(|(i, row)| {
            for j in 0..size2 {
                if rel {
                    let k = i as i64 + (j as i64 - half_j);
                    let nj = if k >= 0 && (k as usize) < size {
                        norm[k as usize]
                    } else {
                        1.0
                    };
                    row[j] = matrix[i][j] * norm[i] * nj;
                } else {
                    row[j] = matrix[i][j] * norm[i] * norm[j];
                }
            }
        });
        let error = row_sums(&bal, &mut adjust);
        if error < min_error || iteration > max_iter {
            break;
        }
    }
    bal
}

/// TagLibrary::calcCorrelation with an expected matrix: neighbouring cells
/// are pooled (averaged) until both rows expect at least `min` reads.
#[allow(clippy::too_many_arguments)]
fn correlation_pooled(
    a1: &[f64],
    a2: &[f64],
    e1: &[f64],
    e2: &[f64],
    min: f64,
    n: usize,
    max_index_diff: i64,
    ri: usize,
    rj: usize,
) -> f64 {
    if max_index_diff >= 0 && (ri as i64 - rj as i64).abs() > max_index_diff / 2 {
        return 0.0;
    }
    let (mut cstart, mut cend) = (0i64, n as i64);
    if max_index_diff >= 0 {
        cstart = rj as i64 - max_index_diff;
        cend = ri as i64 + max_index_diff;
        if rj < ri {
            cstart = ri as i64 - max_index_diff;
            cend = rj as i64 + max_index_diff;
        }
        cstart = cstart.max(0);
        cend = cend.min(n as i64);
    }
    let (mut v1, mut v2) = (Vec::new(), Vec::new());
    let (mut ei, mut ej, mut ci, mut cj, mut cn) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for k in cstart.max(0) as usize..cend.max(0) as usize {
        if a1[k].abs() > 1e-10 || a2[k].abs() > 1e-10 {
            ci += a1[k];
            cj += a2[k];
            cn += 1.0;
        }
        ei += e1[k];
        ej += e2[k];
        if ei >= min && ej >= min {
            if cn > 0.0 {
                v1.push(ci / cn);
                v2.push(cj / cn);
            }
            ci = 0.0;
            cj = 0.0;
            cn = 0.0;
            ei = 0.0;
            ej = 0.0;
        }
    }
    if v1.len() <= 1 {
        return -2.0;
    }
    correlation_vec(&v1, &v2)
}

/// HOMER's correlation() over two arrays.
fn correlation_vec(a: &[f64], b: &[f64]) -> f64 {
    let (mut x1, mut x2, mut y1, mut y2, mut xy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (&p, &q) in a.iter().zip(b) {
        x1 += p;
        y1 += q;
        x2 += p * p;
        y2 += q * q;
        xy += p * q;
    }
    let n = a.len() as f64;
    let num = n * xy - x1 * y1;
    let den = (n * x2 - x1 * x1) * (n * y2 - y1 * y1);
    if den <= 0.0 {
        return -2.0;
    }
    num / den.sqrt()
}

/// TagLibrary::calcCorrelation without pooling (no expected matrix)
fn correlation_rows(
    a1: &[f64],
    a2: &[f64],
    n: usize,
    max_index_diff: i64,
    ri: usize,
    rj: usize,
) -> f64 {
    if max_index_diff >= 0 && (ri as i64 - rj as i64).abs() > max_index_diff / 2 {
        return 0.0;
    }
    let (mut cstart, mut cend) = (0i64, n as i64);
    if max_index_diff >= 0 {
        cstart = rj as i64 - max_index_diff;
        cend = ri as i64 + max_index_diff;
        if rj < ri {
            cstart = ri as i64 - max_index_diff;
            cend = rj as i64 + max_index_diff;
        }
        cstart = cstart.max(0);
        cend = cend.min(n as i64);
    }
    let (mut x1, mut x2, mut y1, mut y2, mut xy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut nn = 0usize;
    for k in cstart.max(0) as usize..cend.max(0) as usize {
        if a1[k].abs() > 1e-10 || a2[k].abs() > 1e-10 {
            let (a, b) = (a1[k], a2[k]);
            x1 += a;
            y1 += b;
            x2 += a * a;
            y2 += b * b;
            xy += a * b;
            nn += 1;
        }
    }
    if nn <= 1 {
        return -2.0;
    }
    let n = nn as f64;
    let num = n * xy - x1 * y1;
    let den = (n * x2 - x1 * x1) * (n * y2 - y1 * y1);
    if den <= 0.0 {
        return -2.0;
    }
    num / den.sqrt()
}

// ---------------------------------------------------------------------
// Command line

fn parse_pos(s: &str) -> (String, i64, i64) {
    let s: String = s.chars().filter(|&c| c != ',').collect();
    let (chr, rest) = s.split_once(':').unwrap_or((s.as_str(), ""));
    let (a, b) = rest.split_once('-').unwrap_or((rest, ""));
    let start = crate::tags::scan_int(a).unwrap_or(-1);
    let end = crate::tags::scan_int(b).unwrap_or(2_000_000_000);
    (chr.to_string(), start, end)
}

const USAGE: &str = concat!(
    "\n\tUsage: analyzeHiC <PE tag directory> [options]\n",
    "\t\t...\n",
    "\n\tResolution Options:\n",
    "\t\t-res <#> (Resolution of matrix in bp or use \"-res site\" [see below], default: 10000000)\n",
    "\t\t-window <#> (size of region to count tags for overlapping windows, default: same as res)\n",
    "\n\tOptions for specifying the region to analyze:\n",
    "\t\t-chr <name> (create matrix on this chromosome, default: whole genome)\n",
    "\t\t-start <#> (start matrix at this position, default:0)\n",
    "\t\t-end <#> (end matrix at this position, default: no limit)\n",
    "\t\t-pos chrN:xxxxxx-yyyyyy (UCSC formatted position instead of -chr/-start/-end)\n",
    "\t\t-chr2 <name>, -start2 <#>, -end2 <#>, or -pos2 (Use these positions on the\n",
    "\t\t\ty-axis of the matrix.  Otherwise the matrix will be sysmetric)\n",
    "\t\t-p <peak file> (specify regions to make matrix, unbalanced, use -p2 <peak file>)\n",
    "\t\t-vsGenome (normally makes a square matrix, this will force 2nd set of peaks to be the genome)\n",
    "\t\t-chopify (divide up peaks into regions the size of the resolution, default: use peak midpoints)\n",
    "\t\t-relative (use with -maxDist <#>, outputs diagonal of matrix up to maxDistance)\n",
    "\t\t-pout <filename> (output peaks used for analysis as a peak file, -pout2 <file> for 2nd set)\n",
    "\n\tContact Matrix Options:\n",
    "\t\t-ihskb <#> (normalize counts to \"interactions per hundred square kilobases per billion, default)\n",
    "\t\t\tUse '-normTotal <#>' and '-normArea <#>' to modify normalization constants, area in bp^2\n",
    "\t\t\tUse '-normTotal given' and '-normArea given' to disable normalizations\n",
    "\t\t-raw (report raw interaction counts)\n",
    "\t\t-coverageNorm (Only adjust reads based on total interactions per region, default)\n",
    "\t\t-balance (balance resulting matrix - row/column totals the same)\n",
    "\t\t-distNorm (return log2 obs/expected counts normalized for interaction distance)\n",
    "\t\t-log | -nolog (force matrix to be linear or log2 transformed)\n",
    "\t\t-corr (report Pearson's correlation coeff, use \"-corrIters <#>\" to recursively calculate)\n",
    "\t\t\t-corrDepth <#> (merge regions in correlation so that minimum # expected tags per data point)\n",
    "\n\tGeneral options:\n",
    "\t\t-o <filename> (Output file name, default: sent to stdout)\n",
    "\t\t-compactionStats <output BEDGRAPH file prefix> (calculates DLR and ICF compaction scores)\n",
    "\t\t\t-dlrDistance <#> (Cutoff distance for distal vs. local interactions for DLR, default: 3Mb\n",
    "\t\t-ifc <outputFile> (outputs interaction frequence curve for regions, can set to \"auto\")\n",
    "\t\t-4C <output BED file> (outputs tags interacting with specified regions)\n",
    "\t\t-cpu <#> (number of CPUs to use, default: 1)\n",
    "\n\tFilters & Other:\n",
    "\t\t-nomatrix (skip matrix creation - use if more than 100,000 loci)\n",
    "\t\t-std <#> (# of std deviations from mean interactions per region to exclude, default:8)\n",
    "\t\t-min <#> (minimum fraction of average read depth to include in analysis, default: 0.05)\n",
    "\t\t-minExpect <#> (minimum fraction of average read depth to use for coverage normalization, default: 0.75)\n",
    "\t\t-override (Allow very large matrices to be created... be carful using this)\n",
    "\n\tOlder options:\n",
    "\n\tBackground Options:\n",
    "\t\t-force (force the creation of a fresh genome-wide background model)\n",
    "\t\t-bgonly (quit after creating the background model)\n",
    "\t\t-createModel <custom bg model output file> (Create custome bg from regions specified, i.e. -p/-pos)\n",
    "\t\t-model <custom bg model input file> (Use Custom background model, -modelBg for -ped)\n",
    "\t\t-randomize <bgmodel> <# reads> (and the output is a PE tag file, initail PE tag directory not used\n",
    "\t\t\tUse makeTagDirectory ... -t outputfile to create the new directory)\n",
    "\n\tOlder normalization options (often require creation of a background model):\n",
    "\t\t-logp (output log p-values from old-style interaction calculations)\n",
    "\t\t-expected (report expected interaction counts based on average profile)\n",
    "\t\t-rawAndExpected <filename for expectd matrix> (raw counts sent to stdout)\n",
    "\t\t-cluster (cluster regions, uses \"-o\" to name cdt/gtr files, default: out.cdt)\n",
    "\t\t-clusterFixed (clusters adjacent regions, good for linear domains)\n",
    "\n\tOld interaction finding options (see findTADsAndLoops.pl):\n",
    "\t\t-interactions <filename> (output interactions, add \"-center\" to adjust pos to avg of reads)\n",
    "\t\t-pvalue <#> (p-value cutoff for interactions, default 0.001)\n",
    "\t\t-zscore <#> (z-score cutoff for interactions, default 1.0)\n",
    "\t\t-minDist <#> (Minimum interaction distance, default: resolution/2)\n",
    "\t\t-maxDist <#> (Maximum interaction distance, default: -1=none)\n",
    "\t\t-boundary <#> (score boundaries at the given scale i.e. 100000)\n",
    "\n\tComparing HiC experiments:\n",
    "\t\t-ped <background PE tag directory>\n",
    "\n\tCreating BED file to view with Wash U Epigenome Browser:\n",
    "\t\t-washu (Both matrix and interaction outputs will be in WashH BED format)\n",
    "\n\tCreating Circos Diagrams:\n",
    "\t\t-circos <filename prefix> (creates circos files with the given prefix)\n",
    "\t\t-d <tag directory 1> [tag directory 2] ... (will plot tag densities with circos)\n",
    "\t\t-b <peak/BED file> (similar to visiualization of genes/-g, but no labels)\n",
    "\t\t-g <gene location file> (shows gene locations)\n",
    "\n\tMaking Histograms:\n",
    "\t\t-hist <#> (create a histogram matrix around peak positions, # is the resolution)\n",
    "\t\t-size <#> (size of region in histogram, default = 100 * resolution)\n",
    "\n\tGiven Interaction Analysis Mode (no matrix is produced):\n",
    "\t\t-i <interaction input file> (for analyzing specific sets of interactions)\n",
    "\t\t-iraw <output BED filename> (output raw reads from interactions, or -irawtags <file>)\n",
    "\n",
);

fn usage() -> ! {
    eprint!("{}", USAGE);
    std::process::exit(0)
}

// ---------------------------------------------------------------------
// Regions from peak files

/// PeakLibrary(file, PEAK_READ_MODE_NORMAL): the regions of a peak or BED
/// file in the order they were read, and the size of the library's hash
/// table.
fn file_regions(lib: &HicDir, path: Option<&str>) -> (Vec<Region>, usize) {
    let text = match path.map(fs::read_to_string) {
        Some(Ok(t)) => t,
        Some(Err(_)) => {
            eprintln!("!!! Could not open peak file: {} !!!", path.unwrap());
            return (Vec::new(), 1_000_000);
        }
        None => return (Vec::new(), 1_000_000),
    };
    let pl = crate::findpeaks::PeakLibrary::from_text(&text);
    let regions = pl
        .peaks
        .iter()
        .enumerate()
        .map(|(k, p)| Region {
            chr: lib
                .chrs
                .iter()
                .position(|c| c.name == p.chr)
                .unwrap_or(usize::MAX),
            chr_name: p.chr.clone(),
            rank: lib.rank(&p.chr),
            name: p.name.clone(),
            start: p.start,
            end: p.end,
            refpos: p.ref_pos,
            v: p.v,
            focus: p.focus_ratio,
            strand: p.strand,
            tag_start: p.tag_start,
            tag_end: p.tag_end,
            ins: k as u32,
        })
        .collect();
    (regions, pl.table)
}

/// The regions in hash table order (PeakLibrary::peaks->keys()).
fn hash_order(r: &mut Vec<Region>, table: usize) {
    r.sort_by_key(|p| p.ins);
    let order = crate::findpeaks::table_order(r.iter().map(|p| p.name.as_str()), table);
    let mut slots: Vec<Option<Region>> = std::mem::take(r).into_iter().map(Some).collect();
    for i in order {
        r.push(slots[i].take().unwrap());
    }
}

/// PeakLibrary::setDefaultPeakOrder (cmpPeaks on the hash table order)
fn default_order(r: &mut Vec<Region>, table: usize) {
    hash_order(r, table);
    r.sort_by(|a, b| {
        chr_cmp(&a.chr_name, &b.chr_name)
            .then(a.tag_start.cmp(&b.tag_start))
            .then(a.tag_end.cmp(&b.tag_end))
            .then(a.strand.cmp(&b.strand))
    });
}

/// PeakLibrary::setPeakSize
fn set_peak_size(r: &mut [Region], size: i32) {
    for p in r.iter_mut() {
        let mid = (p.start + p.end) / 2;
        p.start = mid - size / 2;
        p.end = mid + size / 2;
    }
}

/// PeakLibrary::getCoveragePeaks (-chopify)
fn chopify(lib: &HicDir, peaks: &[Region], table: usize, res: i32, super_res: i32) -> Vec<Region> {
    let mut sorted = peaks.to_vec();
    default_order(&mut sorted, table);
    let half = super_res / 2;
    let mut out = Vec::new();
    for p in &sorted {
        let cstart = p.start.max(0);
        let mut j = cstart as i64;
        while j < p.end as i64 {
            let mid = (j + (res / 2) as i64) as i32;
            out.push(Region {
                chr: p.chr,
                chr_name: p.chr_name.clone(),
                rank: lib.rank(&p.chr_name),
                name: format!("{}-{}", p.chr_name, j),
                start: mid - half,
                end: mid + half,
                refpos: mid,
                v: 0.0,
                focus: 0.0,
                strand: 0,
                tag_start: mid - half,
                tag_end: mid + half,
                ins: out.len() as u32,
            });
            j += res as i64;
        }
    }
    out
}

/// Peak::print, in PeakLibrary::print's order
fn print_regions(path: &str, r: &[Region], table: usize) {
    let mut v = r.to_vec();
    hash_order(&mut v, table);
    v.sort_by(|a, b| {
        if a.v < b.v {
            return std::cmp::Ordering::Greater;
        }
        if b.v < a.v {
            return std::cmp::Ordering::Less;
        }
        chr_cmp(&a.chr_name, &b.chr_name).then(a.start.cmp(&b.start))
    });
    let mut s = String::new();
    for p in &v {
        let dir = if p.strand == 1 { '-' } else { '+' };
        let _ = write!(
            s,
            "{}\t{}\t{}\t{}\t{}\t",
            p.name, p.chr_name, p.start, p.end, dir
        );
        if p.v < 1.0 {
            let _ = write!(s, "{:.3}", p.v);
        } else if p.v < 10.0 {
            let _ = write!(s, "{:.2}", p.v);
        } else {
            let _ = write!(s, "{:.1}", p.v);
        }
        let _ = writeln!(s, "\t{:.3}", p.focus);
    }
    if fs::write(path, s).is_err() {
        fail(&format!("!!! Couldn't open {} for writing peaks !!!", path));
    }
}

/// GenomeInteractionLibrary::read (-i)
fn read_interactions(lib: &HicDir, path: &str) -> Option<(Vec<Region>, Vec<Interaction>, i32)> {
    let Ok(text) = fs::read_to_string(path) else {
        eprintln!("!!! Couldn't open interaction file: {} !!!", path);
        return None;
    };
    let not_int = |s: &str| !s.bytes().all(|c| c >= 45 && c != 46 && c != 47 && c <= 57);
    let mut peaks: Vec<Region> = Vec::new();
    let mut by_name: HashMap<String, usize> = HashMap::new();
    let mut list: Vec<(usize, usize, String)> = Vec::new();
    let mut res_est: i64 = 0;
    let mut res_n: i64 = 0;
    for raw in text.split_inclusive('\n') {
        let line = raw.strip_suffix('\n').unwrap_or(raw);
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 13 {
            continue;
        }
        if not_int(cols[3]) || not_int(cols[4]) || not_int(cols[9]) || not_int(cols[10]) {
            continue;
        }
        let mut idx = [0usize; 2];
        for (k, o) in [1usize, 7].into_iter().enumerate() {
            let name = cols[o];
            let chr = cols[o + 1];
            let s = crate::tags::scan_int(cols[o + 2]).unwrap_or(-1) as i32;
            let e = crate::tags::scan_int(cols[o + 3]).unwrap_or(-1) as i32;
            let strand = u8::from(cols[o + 4].starts_with('-') || cols[o + 4].starts_with('1'));
            let v = crate::tags::scan_float(cols[o + 5]).unwrap_or(0.0) as f32;
            let i = match by_name.get(name) {
                Some(&i) => i,
                None => {
                    peaks.push(Region {
                        chr: lib
                            .chrs
                            .iter()
                            .position(|c| c.name == chr)
                            .unwrap_or(usize::MAX),
                        chr_name: chr.to_string(),
                        rank: lib.rank(chr),
                        name: name.to_string(),
                        start: s,
                        end: e,
                        refpos: (s + e) / 2,
                        v,
                        focus: 0.0,
                        strand,
                        tag_start: s,
                        tag_end: e,
                        ins: peaks.len() as u32,
                    });
                    by_name.insert(name.to_string(), peaks.len() - 1);
                    peaks.len() - 1
                }
            };
            idx[k] = i;
            res_est += (e - s) as i64;
            res_n += 1;
        }
        list.push((idx[0], idx[1], cols[0].to_string()));
    }
    // peak indexes in the default order
    default_order(&mut peaks, 1_000_000);
    let mut pos = vec![0usize; peaks.len()];
    for (k, p) in peaks.iter().enumerate() {
        pos[p.ins as usize] = k;
    }
    let mut inters: Vec<Interaction> = list
        .into_iter()
        .map(|(a, b, name)| {
            let (pa, pb) = (&peaks[pos[a]], &peaks[pos[b]]);
            Interaction {
                p1: pos[a],
                p2: pos[b],
                chr1: pa.chr_name.clone(),
                chr2: pb.chr_name.clone(),
                start1: pa.start,
                end1: pa.end,
                start2: pb.start,
                end2: pb.end,
                total1: 0.0,
                total2: 0.0,
                interactions: 0.0,
                expected: 0.0,
                logp: 0.0,
                zscore: 0.0,
                // calculateBenjaminiFDR runs on logp=0 with totalTests unset
                // (0: the FDR is exp(-1e10))
                fdr: 0.0,
                thickness: 0,
                name: Some(name),
                bg: BgVals::default(),
            }
        })
        .collect();
    inters.sort_by(|a, b| a.p1.cmp(&b.p1).then(a.p2.cmp(&b.p2)));
    if res_n > 0 {
        res_est /= res_n;
    }
    let est = (((res_est as f64) + 50.0) / 100.0) as i32 * 100;
    eprintln!(
        "\tRead {} total interactions from file: {} (resolution estimate: {})",
        inters.len(),
        path,
        est
    );
    Some((peaks, inters, est))
}

// ---------------------------------------------------------------------
// TagLibrary::makeHiCMatrix

#[allow(clippy::too_many_arguments)]
fn make_matrix(
    lib: &HicDir,
    peaks1: &mut Vec<Region>,
    mut peaks2: Option<&mut Vec<Region>>,
    tables: (usize, usize),
    model: &mut Model,
    flags: u32,
    params: &Params,
    np2: usize,
    inters: Option<&mut Vec<Interaction>>,
    expect_mat: Option<&mut Vec<Vec<f64>>>,
    ext: &mut Ext,
) -> Option<Vec<Vec<f64>>> {
    default_order(peaks1, tables.0);
    if let Some(p) = peaks2.as_deref_mut() {
        default_order(p, tables.1);
    }
    let n1 = peaks1.len();
    let total_interactions = lib.total_tags;
    eprintln!(
        "\tTotal Hi-C interactions: {}",
        (total_interactions / 2.0) as i64
    );
    let mut matrix: Option<Vec<Vec<f64>>> = if flags & NO_MATRIX != 0 {
        None
    } else {
        Some(vec![vec![0.0; np2]; n1])
    };
    let mut flags = flags;
    let mut balance_est = false;
    if flags & NORM_BALANCED != 0 && flags & NORM_DISTANCE == 0 {
        eprintln!("\tSetting estimated matrix balancing flag to 1");
        balance_est = true;
        flags &= !NORM_BALANCED;
    }
    if flags & NORM_SEQDEPTH != 0 {
        let mut accuracy = 0.0;
        if flags & NORM_DISTANCE != 0 {
            accuracy = adjust_with_model(peaks1, model, true);
        }
        if accuracy < 0.95 {
            pe_tag_totals(lib, peaks1);
            if balance_est {
                balance_totals(lib, peaks1);
            }
        } else {
            eprintln!("\tUsing model to derive PE Tag densities");
        }
        if let Some(p2) = peaks2.as_deref_mut() {
            eprintln!(
                "\n\tNon-symmetric matrix, Calculating Read Coverage for 2nd Set of Regions..."
            );
            let mut accuracy = 0.0;
            if flags & NORM_DISTANCE != 0 {
                accuracy = adjust_with_model(p2, model, true);
            }
            if accuracy < 0.95 {
                pe_tag_totals(lib, p2);
                if balance_est {
                    balance_totals(lib, p2);
                }
            } else {
                eprintln!("\tUsing model to derive PE Tag densities for 2nd set of peaks");
            }
        }
        eprintln!();
        let p2ref: &[Region] = peaks2.as_deref().map_or(&peaks1[..], |p| &p[..]);
        let mut avg = 0.0;
        for p in peaks1.iter() {
            avg += p.v as f64;
        }
        for p in p2ref {
            avg += p.v as f64;
        }
        let nn = (peaks1.len() + p2ref.len()) as f64;
        avg /= nn;
        let mut std = 0.0;
        for p in peaks1.iter() {
            std += (p.v as f64 - avg) * (p.v as f64 - avg);
        }
        for p in p2ref {
            std += (p.v as f64 - avg) * (p.v as f64 - avg);
        }
        std /= nn;
        std = std.sqrt();
        model.set_coverage_limits(avg, std);
        let mut cavg = 0.0;
        let mut navg = 0.0;
        for p in peaks1.iter().chain(p2ref.iter()) {
            let v = p.v as f64;
            if v < model.min_cov || v > model.max_cov {
                continue;
            }
            cavg += v;
            navg += 1.0;
        }
        if navg > 0.0 {
            cavg /= navg;
        }
        model.adj_average = cavg;
        eprintln!(
            "\tAverage interaction count in regions = {:.1} +/- {:.1} ({:.1} without outliers)",
            avg, std, cavg
        );
    }
    flags &= !NO_MATRIX;
    calc_matrix(
        lib,
        peaks1,
        peaks2.as_deref().map(|p| &p[..]),
        matrix.as_mut(),
        params.res,
        model,
        flags,
        total_interactions,
        params,
        inters,
        expect_mat,
        ext,
    );
    matrix
}

/// The thickness HOMER gives an interaction in circos plots.
fn thickness_of(logp: f64, res: i32) -> i32 {
    let t = (-logp / 5.0 * (10000.0 / (10000.0 + res as f64 / 3.0))) as i32;
    t.max(1) * 2
}

/// logbinomial / -ilogbinomial as the interaction code calls them
fn logp_of(n: f64, x: f64, ratio: f64, expect: f64) -> f64 {
    let ratio = ratio.clamp(0.0, 1.0);
    let (nn, k) = (n as u32, x as u32);
    if x > expect {
        crate::stats::logbinomial(nn, k, ratio, nn)
    } else {
        -crate::stats::ilogbinomial(nn, k, ratio, nn)
    }
}

/// Per-chromosome interaction frequency curve (the "ifc" of
/// ChrTags::makeHiCMatrix), merged into the model's currentRegions.
struct Ifc {
    expected: Vec<f64>,
    expected_n: Vec<f64>,
    inter: f64,
    inter_n: f64,
    total_regions: i64,
}

impl Ifc {
    fn new(res: i32) -> Ifc {
        let n = (MAXIMUM_CHR_LENGTH / res.max(1) as i64).min(100_000_000) as usize + 1;
        Ifc {
            expected: vec![0.0; n],
            expected_n: vec![0.0; n],
            inter: 0.0,
            inter_n: 0.0,
            total_regions: 0,
        }
    }
    fn merge(&mut self, o: &Ifc) {
        let n = o.expected.len().saturating_sub(1).min(self.expected.len());
        for i in 0..n {
            self.expected[i] += o.expected[i];
            self.expected_n[i] += o.expected_n[i];
        }
        self.inter += o.inter;
        self.inter_n += o.inter_n;
        self.total_regions += o.total_regions;
    }
}

/// Sorts a bedGraph file below its track line as HOMER does with
/// `sort -k1,1 -k2,2g`.
fn sort_bedgraph(file: &str) {
    let q = |s: &str| s.replace('"', "\\\"");
    let f = q(file);
    let cmd = format!(
        "(head -n 1 \"{f}\" && tail -n +2 \"{f}\" | sort -k1,1 -k2,2g ) > \"{f}.2\"; mv \"{f}.2\" \"{f}\""
    );
    let _ = std::process::Command::new("sh").arg("-c").arg(cmd).status();
}

/// Everything the rows of the main matrix calculations write out.
struct RowOutputs {
    /// -compactionStats: (resolution, ICF, DLR and COV lines)
    compaction: Option<(i32, String, String, String)>,
    ifc_res: i32,
    ifc: Option<(Ifc, Ifc, Option<(usize, usize)>)>,
    fourc: Option<String>,
    loci: Option<String>,
    /// -boundary: (resolution, scale, -minDist, log values?, output)
    boundary: Option<(i32, i32, i32, bool, String)>,
    dlr: i32,
}

impl RowOutputs {
    fn row(&mut self, c: &RowCtx) {
        let (rows, cols, col_ok) = (c.rows, c.cols, c.col_ok);
        let r = &rows[c.p_index];
        let (start1, end1) = (r.start, r.end);
        if let Some((all, cur, block)) = self.ifc.as_mut() {
            if *block != Some(c.block) {
                if block.is_some() {
                    all.merge(cur);
                }
                *cur = Ifc::new(self.ifc_res);
                *block = Some(c.block);
            }
            let mut rtotal = 0.0;
            for v in c.stats {
                rtotal += v;
            }
            if rtotal > 1e-10 {
                for (j, p2) in cols.iter().enumerate() {
                    let vv = c.stats[j] / rtotal;
                    if p2.chr_name == r.chr_name {
                        let idist = (p2.start as f64 - start1 as f64).abs();
                        let k = (idist / self.ifc_res as f64 + 0.5).floor() as usize;
                        if k < cur.expected.len() {
                            cur.expected[k] += vv;
                            cur.expected_n[k] += 1.0;
                        }
                    } else {
                        cur.inter += vv;
                        cur.inter_n += 1.0;
                    }
                }
                cur.total_regions += 1;
            }
        }
        if let Some((res, icf, dlr, cov)) = self.compaction.as_mut() {
            if c.p_index != c.block.1 - 1 {
                let (mut inter, mut all, mut local, mut cohesin, mut trans) =
                    (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for (j, p2) in cols.iter().enumerate() {
                    let vv = c.stats[j];
                    if p2.chr_name == r.chr_name {
                        let idist = (p2.start as f64 - start1 as f64).abs();
                        if idist < DLR_MIN_DISTANCE {
                            local += vv;
                        } else if idist < self.dlr as f64 {
                            cohesin += vv;
                        } else {
                            trans += vv;
                        }
                    } else {
                        inter += vv;
                    }
                    all += vv;
                }
                let _ = local;
                let ratio = ((trans + 1.0) / (cohesin + 1.0)).ln() / 2f64.ln();
                let frac = if all > 0.5 { inter / all } else { 0.0 };
                let mid = (start1 + end1) / 2;
                let mut up = *res / 2;
                let mut down = *res / 2;
                if c.p_index >= 1 && rows[c.p_index - 1].chr_name == r.chr_name {
                    let ss = (start1 - rows[c.p_index - 1].start) / 2;
                    if ss > 0 && ss < up {
                        up = ss;
                    }
                }
                if c.p_index + 1 < rows.len() && rows[c.p_index + 1].chr_name == r.chr_name {
                    let ss = (rows[c.p_index + 1].start - start1) / 2;
                    if ss > 0 && ss < down {
                        down = ss;
                    }
                }
                let s = (mid - up).max(0);
                let e = (mid + down).min(c.final_pos);
                let _ = writeln!(icf, "{}\t{}\t{}\t{}", r.chr_name, s, e, c_f(frac));
                let _ = writeln!(dlr, "{}\t{}\t{}\t{}", r.chr_name, s, e, c_f(ratio));
                let _ = writeln!(cov, "{}\t{}\t{}\t{}", r.chr_name, s, e, c_f(all));
            }
        }
        if let Some(out) = self.fourc.as_mut() {
            for (j, p2) in cols.iter().enumerate() {
                let v = c.stats[j];
                if p2.start < p2.end && v > 0.0 {
                    let _ = writeln!(out, "{}\t{}\t{}\t{}", p2.chr_name, p2.start, p2.end, c_f(v));
                }
            }
        }
        if let Some(out) = self.loci.as_mut() {
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.name,
                r.chr_name,
                start1,
                end1,
                r.strand,
                c_f(c.pre),
                c_f(c.post)
            );
        }
        if let Some((res, scale, min_dist, log_flag, out)) = self.boundary.as_mut() {
            let mdc = (*res).max(*min_dist);
            let (scale, log_flag) = (*scale, *log_flag);
            let (mut up, mut down) = (0.0f64, 0.0f64);
            for (j, p2) in cols.iter().enumerate() {
                if !col_ok[j] || p2.chr_name != r.chr_name {
                    continue;
                }
                let diff = (p2.end + p2.start) / 2 - r.refpos;
                let v = if log_flag {
                    c.stats[j]
                } else {
                    // HOMER calls pow(2.0, x); a constant base 2 would be compiled to exp2
                    std::hint::black_box(2f64).powf(c.stats[j])
                };
                if diff < -mdc && diff > -scale {
                    down += v;
                } else if diff > mdc && diff < scale {
                    up += v;
                }
            }
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}",
                r.chr_name,
                start1,
                end1,
                c_f(up - down)
            );
        }
    }

    fn finish(&mut self) {
        if let Some((all, cur, block)) = self.ifc.as_mut() {
            if block.is_some() {
                all.merge(cur);
            }
            *block = None;
        }
    }
}

/// Who an argument assignment of -chr/-pos/-chr2/-pos2 came from: HOMER
/// compares the chromosome pointers, not the names.
#[derive(Clone)]
struct ChrArg {
    name: String,
    id: u32,
}

pub fn main(args: &[String]) -> io::Result<()> {
    if args.is_empty() {
        usage();
    }
    if args[0].starts_with('-') {
        eprintln!(
            "\n!!!!!!!!!!!!\n\tNEED to specify paired-end tag directory with first argument!!!"
        );
        usage();
    }
    let directory = args[0].clone();
    let mut bg_directory: Option<String> = None;
    let mut custom_bg_file: Option<String> = None;
    let mut custom_bgbg_file: Option<String> = None;
    let mut ifc_file: Option<String> = None;
    let mut default_resolution = true;
    let mut resolution: i32 = 10_000_000;
    let mut chr1: Option<ChrArg> = None;
    let mut chr2: Option<ChrArg> = None;
    let mut next_id = 0u32;
    let (mut start1, mut start2) = (-1i64, -1i64);
    let (mut end1, mut end2) = (2_000_000_000i64, 2_000_000_000i64);
    let mut iskb = true;
    let mut override_flag = false;
    let mut relative: i32 = 0;
    let mut balance_flag = false;
    let mut washu = false;
    let mut super_res: i32 = -1;
    let mut vs_genome = false;
    let mut boundary_scale = 0i32;
    let mut min_dist: i64 = -1;
    let mut max_dist: i64 = -1;
    let mut log_flag: i32 = -1;
    let mut value_is_log = false;
    let mut chopify_flag = false;
    let mut fixed = false;
    let mut force = false;
    let mut bg_only = false;
    let mut randomize = false;
    let mut site_flag = false;
    let mut restriction_site: Option<String> = None;
    let mut pout: Option<String> = None;
    let mut pout2: Option<String> = None;
    let mut norm_total = -2.0f64;
    let mut norm_area = -2.0f64;
    let mut gene_files: Vec<String> = Vec::new();
    let mut bed_files: Vec<String> = Vec::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let mut output: Option<String> = None;
    let mut hist_flag = false;
    let mut center = false;
    let mut flags: u32 = NORM_SEQDEPTH;
    let mut interaction_file: Option<String> = None;
    let mut circos_prefix: Option<String> = None;
    let mut loci_file: Option<String> = None;
    let mut pvalue_threshold = 1e-3f64;
    let mut zscore_threshold = 1.0f64;
    let mut clustering_iterations = 1i32;
    let mut std_filter = 8.0f64;
    let mut min_filter = 0.05f64;
    let mut min_expect_fraction = 0.75f64;
    let mut min_exp_reads = 0.0f64;
    let mut dlr_distance = DLR_DEFAULT_DISTANCE;
    let mut peak_file1: Option<String> = None;
    let mut peak_file2: Option<String> = None;
    let mut input_interactions: Option<String> = None;
    let mut rawbed_file: Option<String> = None;
    let mut fourc_file: Option<String> = None;
    let mut stats_prefix: Option<String> = None;
    let mut expect_output: Option<String> = None;
    let mut expect_matrix_flag = false;
    let mut full_model = true;

    let int = |s: &str| crate::tags::scan_int(s).map(|v| v as i32);
    let float = |s: &str| crate::tags::scan_float(s);
    let mut i = 1;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    // -b/-d/-g: the arguments up to the next option
    let list = |i: &mut usize, v: &mut Vec<String>| {
        *i += 1;
        while *i < args.len() && !args[*i].starts_with('-') {
            v.push(args[*i].clone());
            *i += 1;
        }
        *i -= 1;
    };
    while i < args.len() {
        let a = args[i].as_str();
        if !a.starts_with('-') {
            i += 1;
            continue;
        }
        match a {
            "-chr" => {
                next_id += 1;
                chr1 = Some(ChrArg {
                    name: next(&mut i),
                    id: next_id,
                });
                if chr2.is_none() {
                    chr2 = chr1.clone();
                }
            }
            "-pos" => {
                let (c, s, e) = parse_pos(&next(&mut i));
                next_id += 1;
                chr1 = Some(ChrArg {
                    name: c,
                    id: next_id,
                });
                start1 = s;
                end1 = e;
                if chr2.is_none() {
                    chr2 = chr1.clone();
                }
                if start2 == -1 {
                    start2 = start1;
                }
                if end2 == 2_000_000_000 {
                    end2 = end1;
                }
            }
            "-vsGenome" => vs_genome = true,
            "-pos2" => {
                let (c, s, e) = parse_pos(&next(&mut i));
                next_id += 1;
                chr2 = Some(ChrArg {
                    name: c,
                    id: next_id,
                });
                start2 = s;
                end2 = e;
            }
            "-center" => center = true,
            "-boundary" => {
                flags |= BOUNDARIES;
                boundary_scale = int(&next(&mut i)).unwrap_or(0);
            }
            "-pout" => pout = Some(next(&mut i)),
            "-pout2" => pout2 = Some(next(&mut i)),
            "-randomize" => {
                let _ = next(&mut i);
                let _ = next(&mut i);
                randomize = true;
            }
            "-model" => custom_bg_file = Some(next(&mut i)),
            "-ihskb" => iskb = true,
            "-modelBg" => custom_bgbg_file = Some(next(&mut i)),
            "-createModel" => {
                custom_bg_file = Some(next(&mut i));
                force = true;
            }
            "-washu" => washu = true,
            "-chopify" => chopify_flag = true,
            "-relative" => relative = 1,
            "-fixed" => fixed = true,
            "-fullModel" => full_model = true,
            "-quickModel" => full_model = false,
            "-override" => override_flag = true,
            "-chr2" => {
                next_id += 1;
                chr2 = Some(ChrArg {
                    name: next(&mut i),
                    id: next_id,
                });
            }
            "-i" => {
                input_interactions = Some(next(&mut i));
                flags |= NO_MATRIX;
            }
            "-ifc" => ifc_file = Some(next(&mut i)),
            "-dlrDistance" => dlr_distance = int(&next(&mut i)).unwrap_or(dlr_distance),
            "-compactionStats" => {
                stats_prefix = Some(next(&mut i));
                flags |= INTERACTIONSTATSFILES;
            }
            "-4C" => {
                fourc_file = Some(next(&mut i));
                flags |= INTERACTION4CBEDFILE;
            }
            "-iraw" => {
                rawbed_file = Some(next(&mut i));
                flags |= INTERACTIONBEDFILE;
            }
            "-irawtags" => {
                rawbed_file = Some(next(&mut i));
                flags |= INTERACTIONBEDFILE | INTERACTIONTAGFILE;
            }
            "-ped" => bg_directory = Some(next(&mut i)),
            "-restrictionSite" => restriction_site = Some(next(&mut i)),
            "-mis" => {
                let _ = next(&mut i);
            }
            "-cpu" => {
                let n = int(&next(&mut i)).unwrap_or(1).max(1) as usize;
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build_global();
            }
            "-size" => {
                let _ = next(&mut i);
            }
            "-normTotal" => {
                let v = next(&mut i);
                norm_total = if v == "none" || v == "given" {
                    -1.0
                } else {
                    float(&v).unwrap_or(norm_total)
                };
            }
            "-normArea" => {
                let v = next(&mut i);
                norm_area = if v == "none" || v == "given" {
                    -1.0
                } else {
                    float(&v).unwrap_or(norm_area)
                };
            }
            "-nolog" => log_flag = 0,
            "-log" => log_flag = 1,
            "-minDist" => min_dist = int(&next(&mut i)).map_or(min_dist, |v| v as i64),
            "-maxDist" => max_dist = int(&next(&mut i)).map_or(max_dist, |v| v as i64),
            "-std" => std_filter = float(&next(&mut i)).unwrap_or(std_filter),
            "-min" => min_filter = float(&next(&mut i)).unwrap_or(min_filter),
            "-minExpect" => {
                min_expect_fraction = float(&next(&mut i)).unwrap_or(min_expect_fraction)
            }
            "-b" => list(&mut i, &mut bed_files),
            "-d" => list(&mut i, &mut tag_dirs),
            "-g" => list(&mut i, &mut gene_files),
            "-res" => {
                let v = next(&mut i);
                if v == "site" {
                    site_flag = true;
                } else {
                    resolution = int(&v).unwrap_or(resolution);
                }
                default_resolution = false;
            }
            "-superRes" | "-win" | "-window" => {
                let v = next(&mut i);
                if v == "site" {
                    site_flag = true;
                } else {
                    super_res = int(&v).unwrap_or(super_res);
                    if default_resolution {
                        resolution = super_res;
                    }
                }
                default_resolution = false;
            }
            "-hist" => {
                resolution = int(&next(&mut i)).unwrap_or(resolution);
                default_resolution = false;
                expect_matrix_flag = true;
                hist_flag = true;
            }
            "-start" => {
                start1 = int(&next(&mut i)).map_or(start1, |v| v as i64);
                if start2 == -1 {
                    start2 = start1;
                }
            }
            "-start2" => start2 = int(&next(&mut i)).map_or(start2, |v| v as i64),
            "-end" => {
                end1 = int(&next(&mut i)).map_or(end1, |v| v as i64);
                if end2 == 2_000_000_000 {
                    end2 = end1;
                }
            }
            "-end2" => end2 = int(&next(&mut i)).map_or(end2, |v| v as i64),
            "-clusterFixed" => flags |= CLUSTER | CLUSTERFIXED,
            "-cluster" => flags |= CLUSTER,
            "-corrDepth" => min_exp_reads = float(&next(&mut i)).unwrap_or(min_exp_reads),
            "-corrIters" => {
                clustering_iterations = int(&next(&mut i)).unwrap_or(clustering_iterations)
            }
            "-nomatrix" => flags |= NO_MATRIX,
            "-pvalue" => pvalue_threshold = float(&next(&mut i)).unwrap_or(pvalue_threshold),
            "-zscore" => zscore_threshold = float(&next(&mut i)).unwrap_or(zscore_threshold),
            "-loci" => {
                loci_file = Some(next(&mut i));
                flags |= LOCISCORE;
            }
            "-interactions" => {
                interaction_file = Some(next(&mut i));
                flags |= LOGPVALUES | LOGPVALUESEXACT | INTERACTIONS;
            }
            "-circos" => {
                circos_prefix = Some(next(&mut i));
                flags |= LOGPVALUES | LOGPVALUESEXACT | INTERACTIONS;
            }
            "-logp" => {
                flags |= LOGPVALUES | LOGPVALUESEXACT;
                if log_flag == -1 {
                    log_flag = 1;
                }
                value_is_log = true;
            }
            "-logpn" => {
                flags |= LOGPVALUES;
                flags &= !LOGPVALUESEXACT;
                if log_flag == -1 {
                    log_flag = 1;
                }
                value_is_log = true;
            }
            "-corr" => {
                flags |= CORRELATION;
                expect_matrix_flag = true;
            }
            "-force" => force = true,
            "-bgonly" => {
                force = true;
                bg_only = true;
                iskb = false;
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE;
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 1;
                }
            }
            "-norm" | "-distNorm" | "-distanceNorm" => {
                iskb = false;
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE;
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 1;
                }
            }
            "-zscoreNorm" => {
                iskb = false;
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE | NORM_ZSCORE;
                value_is_log = true;
                if log_flag == -1 {
                    log_flag = 1;
                }
            }
            "-rawAndExpected" => {
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE | RAWANDEXPECTED;
                expect_matrix_flag = true;
                expect_output = Some(next(&mut i));
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-raw" => {
                iskb = false;
                flags &= !(NORM_SEQDEPTH | NORM_DISTANCE | NORM_BALANCED);
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-expected" => {
                flags |= EXPECTED;
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-balance" => balance_flag = true,
            "-balanceNorm" => {
                flags &= !NORM_DISTANCE;
                flags |= NORM_SEQDEPTH | NORM_BALANCED;
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-simpleNorm" | "-coverageNorm" => {
                flags &= !(NORM_DISTANCE | NORM_BALANCED);
                flags |= NORM_SEQDEPTH;
                value_is_log = false;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-p" => peak_file1 = Some(next(&mut i)),
            "-p2" => peak_file2 = Some(next(&mut i)),
            "-o" => output = Some(next(&mut i)),
            _ => {
                eprintln!("!!! Couldn't recognize \"{}\" !!!", a);
                usage();
            }
        }
        i += 1;
    }
    if log_flag == -1 {
        log_flag = 0;
        value_is_log = false;
    }
    if peak_file1.is_none() && hist_flag {
        eprintln!("!!! Histogram mode only works with a peak file (\"-p <peakfile>\")!!!");
        std::process::exit(0);
    }
    if site_flag {
        resolution = -1;
        fixed = true;
    } else if super_res < 0 {
        super_res = resolution;
    }
    if iskb || norm_area > 0.0 {
        if norm_total < -1.5 {
            norm_total = 1e9;
        }
        if norm_area < -1.5 {
            norm_area = 100000000.0;
        }
        if norm_area > 0.0 {
            let ratio = super_res as f64 * super_res as f64 / norm_area;
            norm_total /= ratio;
        }
    }
    if randomize {
        fail("!!! -randomize is not supported by homer-rs");
    }
    if hist_flag {
        fail("!!! -hist (histogram mode) is not supported by homer-rs");
    }
    if directory == "none" {
        fail("!!! A tag directory of \"none\" is not supported by homer-rs");
    }

    let lib = HicDir::open(&directory, 1.0).unwrap_or_else(|e| fail(&e.to_string()));
    if site_flag && restriction_site.is_none() {
        match &lib.restriction_site {
            None => {
                eprintln!("!!! Need to specify a restriction site for \"site based\" analysis!!!");
                std::process::exit(0);
            }
            Some(s) => eprintln!("\tUsing {} as the restriction site", s),
        }
    }
    let bglib = bg_directory
        .as_ref()
        .map(|d| HicDir::open(d, 1.0).unwrap_or_else(|e| fail(&e.to_string())));

    // the interactions to report / analyse
    let record = circos_prefix.is_some() || interaction_file.is_some();
    let mut inters: Vec<Interaction> = Vec::new();
    let mut given_inters = false;
    let mut peaks1: Option<Vec<Region>> = None;
    let mut table1 = 1_000_000usize;
    let mut table2 = 1_000_000usize;
    let mut remove_overlap = false;
    if let Some(f) = &input_interactions {
        let Some((p, list, est)) = read_interactions(&lib, f) else {
            eprintln!(
                "!!! Something is wrong with your input interaction file: {}!!!",
                f
            );
            std::process::exit(0);
        };
        let mut p = p;
        inters = list;
        given_inters = true;
        if default_resolution && !site_flag {
            eprintln!("\tUsing Estimated Resolution Size: {}", est);
            resolution = est;
            super_res = est;
        } else {
            eprintln!("\tUsing Given Resolution Size: {}", super_res);
            for g in inters.iter_mut() {
                let mid = (g.start1 + g.end1) / 2;
                g.start1 = mid - super_res / 2;
                g.end1 = mid + super_res / 2;
                let mid = (g.start2 + g.end2) / 2;
                g.start2 = mid - super_res / 2;
                g.end2 = mid + super_res / 2;
            }
            if !fixed {
                set_peak_size(&mut p, super_res);
            }
        }
        peaks1 = Some(p);
    } else if super_res > resolution {
        remove_overlap = true;
    }
    if rawbed_file.is_some() {
        fail("!!! -iraw/-irawtags are not supported by homer-rs");
    }
    let mut fourc_out: Option<String> = None;
    if let Some(f) = &fourc_file {
        if fs::File::create(f).is_err() {
            eprintln!("!!! Could not open file {} for writing!!!", f);
            std::process::exit(0);
        }
        fourc_out = Some(format!(
            "track name=\"In silico 4C for {}\" type=bedGraph yLineMark=\"0.0\" alwaysZeron=on maxHeightPixels=100:75:11 visibility=full autoScale=on\n",
            directory
        ));
    }
    let mut stats_files: Option<(String, String, String, String)> = None;
    if flags & INTERACTIONSTATSFILES != 0 {
        let mut prefix = stats_prefix.clone().unwrap();
        if prefix == "auto" {
            prefix = format!("{}/{}", directory, clean_directory_name(&directory));
            eprintln!("\tauto peakStat file prefix set: {}", prefix);
        }
        for x in ["COV", "ICF", "DLR"] {
            let f = format!("{}.{}.bedGraph", prefix, x);
            if fs::File::create(&f).is_err() {
                eprintln!("!!! Could not open {} for writing!!!", f);
                std::process::exit(0);
            }
        }
        let (rd1, rd2) = (resolution / 1000, super_res / 1000);
        stats_files = Some((
            prefix,
            format!(
                "track name=\"{} COV (Read Coverage) {}x{}kb\" type=bedGraph autoScale=on visibility=2 alwaysZero=on maxHeightPixels=100:75:11\n",
                directory, rd1, rd2
            ),
            format!(
                "track name=\"{} ICF (InterChromosomal interaction Fraction) {}x{}kb\" type=bedGraph autoScale=on visibility=2 alwaysZero=on maxHeightPixels=100:75:11\n",
                directory, rd1, rd2
            ),
            format!(
                "track name=\"{} DLR (Distal Local (log2) Ratio of interactions, local<{} bp) {}x{}kb\" type=bedGraph autoScale=on visibility=2 alwaysZero=on maxHeightPixels=100:75:11\n",
                directory, dlr_distance, rd1, rd2
            ),
        ));
    }
    let mut loci_out: Option<String> = None;
    if let Some(f) = &loci_file {
        if fs::File::create(f).is_err() {
            eprintln!("!!! Could not open file {} for writing!!!", f);
            std::process::exit(0);
        }
        loci_out = Some("PositionID\tchr\tstart\tend\tstrand\tSum(logp)\n".to_string());
    }
    if let Some(f) = &interaction_file {
        let _ = fs::File::create(f);
    }
    let gil_min_dist = if min_dist == -1 {
        (resolution / 2) as i64
    } else {
        min_dist
    };

    // ---- the regions ----
    let mut peaks1_is_genome = false;
    let mut peaks2: Option<Vec<Region>> = None;
    let same_chr_arg = match (&chr1, &chr2) {
        (Some(a), Some(b)) => a.id == b.id,
        (None, None) => true,
        _ => false,
    };
    if peaks1.is_none() {
        if peak_file1.is_none() {
            if site_flag {
                // HOMER has no regions for site resolution without a peak file
            } else {
                peaks1 = Some(coverage_regions(
                    &lib,
                    chr1.as_ref().map(|c| c.name.as_str()),
                    start1,
                    end1,
                    resolution,
                    super_res,
                ));
            }
            if chr1.is_none() {
                peaks1_is_genome = true;
            }
        } else {
            let (mut p, t) = file_regions(&lib, peak_file1.as_deref());
            table1 = t;
            if chopify_flag {
                let pre = p.len();
                p = chopify(&lib, &p, t, resolution, super_res);
                table1 = 1_000_000;
                eprintln!(
                    "\tChopify: {} peaks chopped into {} peaks separated by {} of size {}",
                    pre,
                    p.len(),
                    resolution,
                    super_res
                );
            } else if !fixed {
                set_peak_size(&mut p, super_res);
            }
            peaks1 = Some(p);
        }
        if peak_file2.is_none() && !vs_genome {
            if !same_chr_arg || start1 != start2 || end1 != end2 {
                peaks2 = Some(coverage_regions(
                    &lib,
                    chr2.as_ref().map(|c| c.name.as_str()),
                    start2,
                    end2,
                    resolution,
                    super_res,
                ));
            }
        } else {
            let (mut p, t) = file_regions(&lib, peak_file2.as_deref());
            table2 = t;
            if chopify_flag {
                let pre = p.len();
                p = chopify(&lib, &p, t, resolution, super_res);
                table2 = 1_000_000;
                eprintln!(
                    "\tChopify: {} peaks chopped into {} peaks separated by {} of size {}",
                    pre,
                    p.len(),
                    resolution,
                    super_res
                );
            } else if !fixed {
                set_peak_size(&mut p, super_res);
            }
            peaks2 = Some(p);
        }
    }
    if vs_genome {
        peaks2 = Some(coverage_regions(
            &lib,
            None,
            -1,
            2_000_000_000,
            resolution,
            super_res,
        ));
        table2 = 1_000_000;
    }
    let sizes = lib.chr_sizes();
    if let Some(p) = peaks1.as_mut() {
        clamp_regions(p, &sizes);
    }
    if let Some(p) = peaks2.as_mut() {
        clamp_regions(p, &sizes);
    }
    if let Some(f) = &pout {
        match &peaks1 {
            Some(p) => print_regions(f, p, table1),
            None => fail("!!! no regions to print"),
        }
    }
    if let (Some(f), Some(p)) = (&pout2, &peaks2) {
        print_regions(f, p, table2);
    }
    if site_flag {
        // HiCBgModel with a resolution of -1
        eprintln!("terminate called after throwing an instance of 'std::bad_array_new_length'");
        eprintln!("  what():  std::bad_array_new_length");
        std::process::abort();
    }
    let mut peaks1 = peaks1.unwrap();

    // ---- the background model ----
    let custom = custom_bg_file.is_some();
    let mut fg_model_made = false;
    let mut model = match &custom_bg_file {
        Some(f) => Model::with_file(super_res, f, &lib, !force),
        None => {
            peaks1_is_genome = false;
            Model::new(super_res, &directory, &lib)
        }
    };
    model.std_filter = std_filter;
    model.min_filter = min_filter;
    model.min_expect_fraction = min_expect_fraction;
    if flags & NORM_DISTANCE != 0 {
        if model.ready && !force {
            eprintln!(
                "\tFound Hi-C background model for {} bp resolution (-force to overwrite)",
                super_res
            );
        } else {
            eprintln!(
                "\tNo Hi-C background model found for {} bp resolution. Creating...",
                super_res
            );
            if super_res != resolution {
                eprintln!(
                    "\n\t!!!!Warning... It is HIGHLY recommended that the -res and -superRes are the same"
                );
                eprintln!(
                    "\twhen generating a background model!!! (consider building the bg model first...)\n"
                );
            }
            if custom && !peaks1_is_genome {
                // HOMER crashes after building such a model
                fail(
                    "!!! Custom background models of a part of the genome are not supported by homer-rs",
                );
            }
            let filename = model.filename.clone();
            let mut fresh = Model::empty(super_res, &directory, &lib);
            fresh.filename = filename;
            fresh.std_filter = std_filter;
            fresh.min_filter = min_filter;
            fresh.min_expect_fraction = min_expect_fraction;
            model = fresh;
            let given = if custom {
                default_order(&mut peaks1, table1);
                if let Some(p) = peaks2.as_mut() {
                    default_order(p, table2);
                }
                Some(ModelRegions {
                    peaks1: &mut peaks1,
                    peaks2: peaks2.as_mut(),
                    genome: true,
                })
            } else {
                None
            };
            make_model(&lib, &mut model, full_model, given)?;
            fg_model_made = true;
            eprintln!("\tFinished creating background model.\n");
            if bg_only {
                return Ok(());
            }
        }
        model.scale();
    } else {
        // TagLibrary::makeHiCBgModelSimple
        model.total_regions = (lib.gsize / super_res as f64) as i32;
        model.total_model_reads = lib.total_tags;
        model.total_reads = lib.total_tags;
    }
    model.std_filter = std_filter;
    model.min_filter = min_filter;
    model.min_expect_fraction = min_expect_fraction;

    let mut bg_model: Option<Model> = None;
    if let (Some(bgl), Some(bgd)) = (&bglib, &bg_directory) {
        if custom && !peaks1_is_genome {
            fail(
                "!!! Custom background models of a part of the genome are not supported by homer-rs",
            );
        }
        let mut m = match &custom_bgbg_file {
            Some(f) => Model::with_file(super_res, f, bgl, true),
            None => Model::new(super_res, bgd, bgl),
        };
        m.std_filter = std_filter;
        m.min_filter = min_filter;
        if flags & NORM_DISTANCE != 0 {
            if m.ready && !force {
                eprintln!(
                    "\tFound HiC background model (for bg directory) for {} bp resolution (-force to overwrite)",
                    super_res
                );
            } else {
                eprintln!(
                    "\tNo HiC background model (for bg directory) found for {} bp resolution. Creating...",
                    super_res
                );
                let filename = m.filename.clone();
                let mut fresh = Model::empty(super_res, bgd, bgl);
                fresh.filename = filename;
                fresh.std_filter = std_filter;
                fresh.min_filter = min_filter;
                m = fresh;
                // makeHiCBgModel hands back the genomic reference it made as
                // the regions to build the next model from (modelPeaks1)
                if custom {
                    default_order(&mut peaks1, table1);
                    if let Some(p) = peaks2.as_mut() {
                        default_order(p, table2);
                    }
                    make_model(
                        bgl,
                        &mut m,
                        full_model,
                        Some(ModelRegions {
                            peaks1: &mut peaks1,
                            peaks2: peaks2.as_mut(),
                            genome: true,
                        }),
                    )?;
                    if fg_model_made {
                        // one object: the experiment's model reference too
                        model.ref_peaks = Some(peaks1.clone());
                    }
                } else if fg_model_made {
                    let mut refs = model.ref_peaks.take().unwrap();
                    make_model(
                        bgl,
                        &mut m,
                        full_model,
                        Some(ModelRegions {
                            peaks1: &mut refs,
                            peaks2: None,
                            genome: false,
                        }),
                    )?;
                    model.ref_peaks = Some(refs);
                } else {
                    make_model(bgl, &mut m, full_model, None)?;
                }
                eprintln!("\tFinished creating background model.\n");
                if bg_only {
                    return Ok(());
                }
            }
            m.scale();
        }
        bg_model = Some(m);
    }

    // ---- matrix mode ----
    let n1 = peaks1.len();
    let total_matrix = n1 as f64 * peaks2.as_ref().map_or(n1, |p| p.len()) as f64;
    let report_y = peaks2.as_ref().map_or(n1, |p| p.len());
    let max_matrix = MATRIX_LIMIT * MATRIX_LIMIT;
    let no_matrix = flags & NO_MATRIX != 0;
    if !no_matrix && relative == 0 && total_matrix > max_matrix {
        eprintln!(
            "!!! Matrix way to big ({} x {} = {} elements) !!!",
            n1,
            report_y,
            fmt_e(total_matrix, 2)
        );
        eprintln!(
            "\n\tTry using \"-nomatrix\" (max is {})\n",
            fmt_e(max_matrix, 2)
        );
        if !override_flag {
            eprintln!("!!! If you're sure about this, add \"-override\"");
            std::process::exit(0);
        }
    } else if !no_matrix && relative != 0 {
        relative = if max_dist > 0 {
            (max_dist as f64 / resolution as f64) as i32
        } else {
            n1 as i32
        };
        if max_matrix < (n1 as i64 * relative as i64) as f64 {
            eprintln!(
                "!!! When making a relative matrix consider lowering the -maxDist <#> parameter."
            );
            eprintln!("!!! If you're sure about this, add \"-override\"");
            if !override_flag {
                eprintln!("!!! If you're sure about this, add \"-override\"");
                std::process::exit(0);
            }
        }
    }
    let mut np2 = peaks2.as_ref().map_or(n1, |p| p.len());
    if relative != 0 {
        np2 = relative as usize * 2 + 1;
        peaks2 = None;
    }
    // expected counts: for -corrDepth and -rawAndExpected
    let keep_expect = expect_matrix_flag
        && !no_matrix
        && ((flags & CORRELATION != 0 && min_exp_reads > 0.0) || expect_output.is_some());
    let mut expect_matrix: Vec<Vec<f64>> = if keep_expect {
        vec![vec![0.0; np2]; n1]
    } else {
        Vec::new()
    };
    let mut expect_matrix_bg: Vec<Vec<f64>> = if keep_expect && bglib.is_some() {
        vec![vec![0.0; np2]; n1]
    } else {
        Vec::new()
    };

    let mut params = Params {
        res: super_res,
        norm_total,
        gsize: lib.gsize,
        relative,
        gil_max_dist: max_dist,
        logp: flags & LOGPVALUES != 0,
        logp_inexact: flags & LOGPVALUESEXACT == 0,
        inter: None,
    };
    if flags & INTERACTIONS != 0 && record && !given_inters {
        params.inter = Some(InterOpts {
            threshold: pvalue_threshold.ln(),
            zscore: zscore_threshold,
            min_dist: gil_min_dist,
        });
    }
    let mut outs = RowOutputs {
        compaction: stats_files
            .as_ref()
            .map(|_| (super_res, String::new(), String::new(), String::new())),
        ifc_res: super_res,
        ifc: Some((Ifc::new(resolution), Ifc::new(super_res), None)),
        fourc: fourc_out.take(),
        loci: loci_out.take(),
        boundary: if flags & BOUNDARIES != 0 {
            Some((
                super_res,
                boundary_scale,
                min_dist as i32,
                log_flag == 1,
                String::new(),
            ))
        } else {
            None
        },
        dlr: dlr_distance,
    };
    let index_targets = |list: &[Interaction]| -> HashMap<usize, Vec<(usize, usize)>> {
        let mut m: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        for (k, g) in list.iter().enumerate() {
            m.entry(g.p1).or_default().push((g.p2, k));
        }
        for v in m.values_mut() {
            v.sort();
        }
        m
    };
    let given_targets = if given_inters {
        Some(index_targets(&inters))
    } else {
        None
    };
    let mut ext = Ext {
        targets: given_targets.as_ref(),
        loci_min_dist: if flags & LOCISCORE != 0 {
            Some(gil_min_dist)
        } else {
            None
        },
        ..Default::default()
    };
    let mut on_row = |c: &RowCtx| outs.row(c);
    ext.on_row = Some(&mut on_row);
    let mut found: Vec<Interaction> = Vec::new();
    let mut matrix = make_matrix(
        &lib,
        &mut peaks1,
        peaks2.as_mut(),
        (table1, table2),
        &mut model,
        flags,
        &params,
        np2,
        if params.inter.is_some() {
            Some(&mut found)
        } else {
            None
        },
        if keep_expect {
            Some(&mut expect_matrix)
        } else {
            None
        },
        &mut ext,
    );
    let updates = std::mem::take(&mut ext.updates);
    drop(ext);
    outs.finish();
    for (k, c) in updates {
        apply_fg(&mut inters[k], &c, super_res);
    }
    let mut total_tests = 0.0;
    if !given_inters {
        inters = found;
    }
    if record {
        total_tests = n1 as f64 * np2 as f64 / 2.0;
        if !given_inters {
            optimize_interactions(&mut inters, remove_overlap, total_tests);
        }
        eprintln!(
            "\tRegions with too many or too few reads: {:.2}%",
            100.0 * model.bad as f64 / (model.good + model.bad) as f64
        );
        eprintln!("\tTotal Significant Interactions: {}", inters.len());
    }

    // ---- the background experiment ----
    let mut bg_matrix: Option<Vec<Vec<f64>>> = None;
    let record_bg = record && bglib.is_some();
    if let (Some(bgl), Some(bgm)) = (&bglib, bg_model.as_mut()) {
        let bgd = bg_directory.as_deref().unwrap();
        if record {
            inters.sort_by(|a, b| a.p1.cmp(&b.p1).then(a.p2.cmp(&b.p2)));
        }
        if let Some(f) = outs.fourc.as_mut() {
            let _ = writeln!(
                f,
                "track name=\"In silico 4C for {}\" type=bedGraph yLineMark=\"0.0\" alwaysZeron=on maxHeightPixels=100:75:11 visibility=full autoScale=on",
                bgd
            );
        }
        // interactions found in the experiment are looked up, not recorded
        let targets = if !inters.is_empty() {
            Some(index_targets(&inters))
        } else {
            None
        };
        let mut ext = Ext {
            targets: targets.as_ref(),
            loci_min_dist: if flags & LOCISCORE != 0 {
                Some(gil_min_dist)
            } else {
                None
            },
            ..Default::default()
        };
        // the background's interaction frequencies go to its own model
        let saved_ifc = outs.ifc.take();
        outs.ifc = None;
        let mut on_row = |c: &RowCtx| outs.row(c);
        ext.on_row = Some(&mut on_row);
        let mut bg_params = Params { ..params };
        bg_params.inter = None;
        let mut new_found: Vec<Interaction> = Vec::new();
        bg_matrix = make_matrix(
            bgl,
            &mut peaks1,
            peaks2.as_mut(),
            (table1, table2),
            bgm,
            flags,
            &bg_params,
            np2,
            if bg_params.inter.is_some() {
                Some(&mut new_found)
            } else {
                None
            },
            if keep_expect {
                Some(&mut expect_matrix_bg)
            } else {
                None
            },
            &mut ext,
        );
        let updates = std::mem::take(&mut ext.updates);
        drop(ext);
        outs.ifc = saved_ifc;
        for (k, c) in updates {
            if record {
                apply_bg(&mut inters[k], &c, pvalue_threshold.ln(), zscore_threshold);
            } else {
                apply_fg(&mut inters[k], &c, super_res);
            }
        }
        if record {
            eprintln!(
                "\tRegions with too many or too few reads: {:.2}%",
                100.0 * bgm.bad as f64 / (bgm.good + bgm.bad) as f64
            );
            eprintln!("\tTotal Significant Interactions: {}", inters.len());
        }
    }

    if record {
        if let Some(f) = &interaction_file {
            let p2ref: &[Region] = peaks2.as_deref().unwrap_or(&peaks1);
            let text = print_interactions(&inters, &peaks1, p2ref, total_tests, center, record_bg);
            fs::write(f, text)
                .unwrap_or_else(|_| fail(&format!("!!! Could not open {} for writing !!!", f)));
        }
    }
    // boundary scores went to stdout as they were calculated
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    if let Some((_, _, _, _, b)) = &outs.boundary {
        stdout.write_all(b.as_bytes())?;
    }

    let mut crashed = false;
    if let Some(mut matrix) = matrix.take() {
        if balance_flag {
            matrix = balance(&matrix, n1, np2);
        }
        let to_linear = |m: &mut Vec<Vec<f64>>| {
            m.par_iter_mut().for_each(|row| {
                for v in row.iter_mut() {
                    *v = 2f64.powf(*v);
                }
            })
        };
        let dn = flags & NORM_DISTANCE != 0;
        let to_log = |m: &mut Vec<Vec<f64>>| {
            m.par_iter_mut().for_each(|row| {
                for v in row.iter_mut() {
                    let mut x = *v;
                    if x < 1e-200 {
                        x = if dn { 1.0 } else { 1e-200 };
                    }
                    *v = x.ln() / 2f64.ln();
                }
            })
        };
        if log_flag == 0 && value_is_log {
            eprintln!("\tReporting linear (not log2) ratios");
            to_linear(&mut matrix);
            if let Some(b) = bg_matrix.as_mut() {
                to_linear(b);
            }
        }
        if log_flag == 1 && !value_is_log {
            eprintln!("\tReporting log2 values");
            to_log(&mut matrix);
            if let Some(b) = bg_matrix.as_mut() {
                to_log(b);
            }
        }
        let symmetric = peaks2.is_none();
        let p2ref: Vec<Region> = peaks2.clone().unwrap_or_else(|| peaks1.clone());
        if flags & CORRELATION != 0 {
            if relative != 0 {
                eprintln!("\tWarning - correlation in relative mode might produce a problem...");
                std::process::exit(0);
            }
            if !symmetric {
                eprintln!(
                    "\tCorrelation analysis can only be performed with a symetric matrix, skipping..."
                );
            } else {
                let max_diff = if max_dist >= 0 {
                    max_dist / resolution as i64
                } else {
                    -1
                };
                let em = if min_exp_reads > 0.0 {
                    Some(&expect_matrix)
                } else {
                    None
                };
                for z in 0..clustering_iterations {
                    if z > 0 {
                        eprintln!("\tClustering Iteration: {}", z + 1);
                    }
                    matrix = correlation_matrix(&matrix, n1, em, min_exp_reads, max_diff);
                }
                if let Some(mut bgm) = bg_matrix.take() {
                    let emb = if min_exp_reads > 0.0 {
                        Some(&expect_matrix_bg)
                    } else {
                        None
                    };
                    for z in 0..clustering_iterations {
                        if z > 0 {
                            eprintln!("\tClustering Bg Iteration: {}", z + 1);
                        }
                        bgm = correlation_matrix(&bgm, n1, emb, min_exp_reads, max_diff);
                    }
                    for i in 0..n1 {
                        let c = match (em, emb) {
                            (Some(e), Some(eb)) => correlation_pooled(
                                &matrix[i],
                                &bgm[i],
                                &e[i],
                                &eb[i],
                                min_exp_reads,
                                n1,
                                max_diff,
                                i,
                                i,
                            ),
                            _ => correlation_rows(&matrix[i], &bgm[i], n1, max_diff, i, i),
                        };
                        writeln!(stdout, "{}\t{}", peaks1[i].name, c_f(c))?;
                    }
                    stdout.flush()?;
                    std::process::exit(0);
                }
            }
        }
        if let Some(b) = &bg_matrix {
            matrix.par_iter_mut().zip(b.par_iter()).for_each(|(r, br)| {
                for (v, bv) in r.iter_mut().zip(br) {
                    *v -= bv;
                }
            });
        }
        eprintln!(
            "\tPrinting Interaction Matrix: {} x {}{}",
            n1,
            np2,
            if relative != 0 {
                " (relative mode)"
            } else {
                ""
            }
        );
        let text = if washu {
            washu_text(
                &matrix, &peaks1, &p2ref, symmetric, relative, min_dist, resolution,
            )
        } else {
            matrix_text(&directory, &matrix, &peaks1, &p2ref, relative, resolution)
        };
        let cluster_crash = flags & CLUSTER != 0 && symmetric;
        match &output {
            Some(f) => fs::write(f, &text)
                .unwrap_or_else(|_| fail(&format!("!!! Could not open {} for writing !!!", f))),
            None if cluster_crash => {
                // HOMER crashes below with this still in its stdout buffer
                stdout.write_all(&text.as_bytes()[..text.len() / 4096 * 4096])?;
            }
            None => stdout.write_all(text.as_bytes())?,
        }
        if let Some(f) = &expect_output {
            let mut s = format!("Expected HiCMatrix (directory={})\tRegions", directory);
            let mut to_stdout = String::new();
            if relative != 0 {
                for i in 0..np2 as i64 {
                    let _ = write!(to_stdout, "\t{}", (i - relative as i64) * resolution as i64);
                }
            } else {
                for p in p2ref.iter().take(np2) {
                    s.push('\t');
                    s.push_str(&p.name);
                }
            }
            s.push('\n');
            for (i, p) in peaks1.iter().enumerate() {
                let _ = write!(s, "{}\t{}", p.name, p.name);
                for v in &expect_matrix[i] {
                    s.push('\t');
                    s.push_str(&fmt_e(*v, 3));
                }
                s.push('\n');
            }
            if output.is_none() {
                stdout.write_all(to_stdout.as_bytes())?;
            }
            fs::write(f, s)
                .unwrap_or_else(|_| fail(&format!("!!! Could not open {} for writing !!!", f)));
        }
        if flags & CLUSTER != 0 {
            if !symmetric {
                eprintln!("\tClustering can only be performed with a symetric matrix, skipping...");
            } else {
                eprintln!("\tClustering regions");
                let kept = peaks1
                    .iter()
                    .filter(|p| model.min_cov <= p.v as f64 && model.max_cov >= p.v as f64)
                    .count();
                eprintln!(
                    "\tOmitting {}(of {}) peaks due to low/high read depth (>{:.1} std or <{:.2} of average depth)",
                    kept, n1, std_filter, min_filter
                );
                // TreeCluster(matrix,n) reads its (unset) region names here
                eprintln!("\tDistance matrix size = {}", kept);
                crashed = true;
            }
        }
    }
    stdout.flush()?;
    drop(stdout);
    if crashed {
        // HOMER's TreeCluster segfaults at this point
        std::process::exit(139);
    }

    if let Some(prefix) = &circos_prefix {
        let p2 = peaks2.as_deref();
        print_circos_files(
            prefix,
            resolution,
            &lib,
            &peaks1,
            p2,
            (start1, end1),
            &gene_files,
            &tag_dirs,
            &bed_files,
            bglib.is_some(),
        );
        let mut s = String::new();
        for (k, g) in inters.iter().enumerate() {
            let _ = writeln!(
                s,
                "interaction{} {} {} {} thickness={}",
                k + 1,
                g.chr1,
                g.start1,
                g.end1,
                g.thickness
            );
            let _ = writeln!(
                s,
                "interaction{} {} {} {} thickness={}",
                k + 1,
                g.chr2,
                g.start2,
                g.end2,
                g.thickness
            );
        }
        let _ = fs::write(format!("{}.circos.interactions.txt", prefix), s);
        let cmd = format!("circos -conf {}.circos.conf", prefix);
        let ok = std::process::Command::new("sh")
            .arg("-c")
            .arg(&cmd)
            .status()
            .map(|s| s.success())
            .unwrap_or(false);
        if !ok {
            eprintln!("\t!!! Problem running circos.  Command:");
            eprintln!("\t\t{}", cmd);
        } else {
            eprintln!("\tCircos output should be in {}.circos.png", prefix);
        }
    }

    if let Some(f) = &ifc_file {
        let mut f = f.clone();
        if f == "auto" {
            f = format!("{}/{}.ifc.tsv", directory, clean_directory_name(&directory));
            eprintln!("\tauto ifc file set to: {}", f);
        }
        let (all, _, _) = outs.ifc.as_mut().unwrap();
        // HiCBgModelChr::normalizeCurve
        let max_index = (MAXIMUM_CHR_LENGTH / resolution.max(1) as i64).min(100_000_000) as usize;
        let mut max_used = 0;
        for i in 0..max_index.min(all.expected.len()) {
            if all.expected_n[i] > 0.0 {
                max_used = i + 1;
            }
        }
        let total = all.total_regions as f64;
        if total > 0.0 {
            all.inter /= total;
            for v in all.expected.iter_mut().take(max_used) {
                *v /= total;
            }
        }
        let mut s = format!(
            "Distance\tInteraction Frequency (interChr={})\n",
            fmt_e(all.inter, 6)
        );
        for i in 0..max_used {
            let _ = writeln!(
                s,
                "{}\t{}",
                i as i64 * resolution as i64,
                fmt_e(all.expected[i], 6)
            );
        }
        if fs::write(&f, s).is_err() {
            eprintln!("!!! Couldn't open {} for writing ifc file !!!", f);
            std::process::exit(0);
        }
    }
    if let Some(f) = &pout {
        print_regions(f, &peaks1, table1);
    }
    if let (Some(f), Some(p)) = (&pout2, &peaks2) {
        print_regions(f, p, table2);
    }
    if let Some((prefix, cov_h, icf_h, dlr_h)) = &stats_files {
        let (_, icf, dlr, cov) = outs.compaction.take().unwrap();
        for (x, h, body) in [
            ("COV", cov_h, cov),
            ("ICF", icf_h, icf),
            ("DLR", dlr_h, dlr),
        ] {
            let f = format!("{}.{}.bedGraph", prefix, x);
            fs::write(&f, format!("{}{}", h, body))?;
            sort_bedgraph(&f);
        }
    }
    if let (Some(f), Some(body)) = (&fourc_file, &outs.fourc) {
        fs::write(f, body)?;
        sort_bedgraph(f);
    }
    if let (Some(f), Some(body)) = (&loci_file, &outs.loci) {
        fs::write(f, body)?;
    }
    Ok(())
}

/// A given interaction's values (-i).
fn apply_fg(g: &mut Interaction, c: &CellVals, res: i32) {
    g.start1 = c.mid1 as i32 - res / 2;
    g.end1 = c.mid1 as i32 + res / 2;
    g.start2 = c.mid2 as i32 - res / 2;
    g.end2 = c.mid2 as i32 + res / 2;
    g.total1 = c.total1;
    g.total2 = c.total2;
    g.interactions = c.interactions;
    g.expected = c.expected;
    g.zscore = c.zscore;
    g.logp = c.logp;
    g.thickness = thickness_of(c.logp, res);
}

/// The background experiment's values for an interaction (-ped).
fn apply_bg(g: &mut Interaction, c: &CellVals, threshold: f64, zthresh: f64) {
    let (peak1total, peak2total) = (c.total1, c.total2);
    let (interactions, expect, zscore) = (c.interactions, c.expected, c.zscore);
    g.bg = BgVals {
        total1: peak1total,
        total2: peak2total,
        interactions,
        expected: expect,
        logp: c.logp,
        zscore,
        logp_diff: 0.0,
    };
    let mut diff_tg = 0.0;
    let mut diff_bg = 0.0;
    let min_tg = g.total1.min(g.total2);
    let bg_expect = (g.interactions - g.expected) / g.zscore * zscore + g.expected;
    if min_tg > 2.0 {
        let x = g.interactions.min(min_tg);
        diff_tg = logp_of(min_tg, x, bg_expect / min_tg, bg_expect);
    }
    let min_bg = peak1total.min(peak2total);
    let test = (interactions - expect) / zscore * g.zscore + expect;
    if min_bg > 2.0 {
        let x = test.min(min_bg);
        diff_bg = logp_of(min_bg, x, interactions / min_bg, interactions);
    }
    let diff = if diff_bg.abs() < diff_tg.abs() {
        diff_bg
    } else {
        diff_tg
    };
    g.bg.logp_diff = diff;
    if diff < threshold && g.zscore - zscore > zthresh {
        g.thickness = -g.thickness;
    }
}

/// HOMER's cleanDirectoryName: the last part of a path
fn clean_directory_name(p: &str) -> String {
    let t = p.trim_end_matches('/');
    match t.rfind('/') {
        Some(i) => t[i + 1..].to_string(),
        None => t.to_string(),
    }
}

/// TagLibrary::calcCorrelationMatrix
fn correlation_matrix(
    m: &[Vec<f64>],
    n1: usize,
    em: Option<&Vec<Vec<f64>>>,
    min_exp_reads: f64,
    max_diff: i64,
) -> Vec<Vec<f64>> {
    if em.is_some() {
        eprintln!(
            "\tPooling regions during correlation calculation (need >{:.1} expected reads)",
            min_exp_reads
        );
    }
    eprintln!("\tCalculating Correlation Matrix:");
    eprint!(
        "\t|0%                                    |50%                                100%|\n\t"
    );
    let bar = 80.0;
    let mut progress = 0.0f64;
    let mut next = 1.0 / bar;
    let mut dots = String::new();
    for _ in 0..n1 {
        progress += 1.0 / n1 as f64;
        while progress >= next {
            dots.push('=');
            next += 1.0 / bar;
        }
    }
    let out: Vec<Vec<f64>> = (0..n1)
        .into_par_iter()
        .map(|i| {
            let limit = if max_diff < 0 { i64::MAX } else { max_diff / 2 };
            (0..n1)
                .map(|j| {
                    if (i as i64 - j as i64).abs() > limit {
                        return 0.0;
                    }
                    let c = match em {
                        Some(e) => correlation_pooled(
                            &m[i],
                            &m[j],
                            &e[i],
                            &e[j],
                            min_exp_reads,
                            n1,
                            max_diff,
                            i,
                            j,
                        ),
                        None => correlation_rows(&m[i], &m[j], n1, max_diff, i, j),
                    };
                    if c < -1.9 { 0.0 } else { c }
                })
                .collect()
        })
        .collect();
    eprintln!("{}", dots);
    out
}

/// The matrix as analyzeHiC prints it.
fn matrix_text(
    directory: &str,
    matrix: &[Vec<f64>],
    peaks1: &[Region],
    peaks2: &[Region],
    relative: i32,
    resolution: i32,
) -> String {
    let mut head = format!("HiCMatrix (directory={})\tRegions", directory);
    if relative != 0 {
        for i in 0..(relative as i64 * 2 + 1) {
            let _ = write!(head, "\t{}", (i - relative as i64) * resolution as i64);
        }
    } else {
        for p in peaks2 {
            head.push('\t');
            head.push_str(&p.name);
        }
    }
    head.push('\n');
    let lines: Vec<String> = matrix
        .par_iter()
        .zip(peaks1.par_iter())
        .map(|(row, p)| {
            let mut s = String::with_capacity(row.len() * 11 + 64);
            s.push_str(&p.name);
            s.push('\t');
            s.push_str(&p.name);
            for v in row {
                s.push('\t');
                s.push_str(&fmt_e(*v, 3));
            }
            s.push('\n');
            s
        })
        .collect();
    let mut out = head;
    for l in lines {
        out.push_str(&l);
    }
    out
}

/// -washu: the matrix as WashU browser interaction lines
fn washu_text(
    matrix: &[Vec<f64>],
    peaks1: &[Region],
    peaks2: &[Region],
    symmetric: bool,
    relative: i32,
    min_dist: i64,
    resolution: i32,
) -> String {
    let mut out = String::new();
    let mut id = 1u64;
    let min_off: i64 = if min_dist > 0 {
        min_dist / resolution as i64
    } else {
        -1
    };
    for (i, p) in peaks1.iter().enumerate() {
        for (j, v) in matrix[i].iter().enumerate() {
            let q = if relative != 0 {
                if j as i32 == relative {
                    continue;
                }
                let jj = j as i64 + i as i64 - relative as i64;
                if jj < 0 || jj >= peaks1.len() as i64 {
                    continue;
                }
                if (j as i64 - relative as i64).abs() < min_off {
                    continue;
                }
                &peaks1[jj as usize]
            } else {
                if symmetric && j == i {
                    continue;
                }
                &peaks2[j]
            };
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}:{}-{},{:.3}\t{}\t.",
                p.chr_name, p.start, p.end, q.chr_name, q.start, q.end, v, id
            );
            id += 1;
        }
    }
    out
}

/// printCircosFiles (analyzeHiC.cpp)
#[allow(clippy::too_many_arguments)]
fn print_circos_files(
    prefix: &str,
    resolution: i32,
    lib: &HicDir,
    peaks1: &[Region],
    peaks2: Option<&[Region]>,
    (start1, end1): (i64, i64),
    gene_files: &[String],
    tag_dirs: &[String],
    bed_files: &[String],
    bg: bool,
) {
    let sizes = lib.chr_sizes();
    let size_of = |c: &str| sizes.iter().find(|(n, _)| n == c).map(|s| s.1);
    let mut chrs: Vec<(String, i32)> = Vec::new();
    let mut add = |c: &str| {
        if let Some(s) = size_of(c) {
            if !chrs.iter().any(|(n, _)| n == c) {
                chrs.push((c.to_string(), s as i32));
            }
        }
    };
    for p in peaks1 {
        add(&p.chr_name);
    }
    if let Some(p2) = peaks2 {
        for p in p2 {
            add(&p.chr_name);
        }
    }
    chrs.sort_by(|a, b| chr_cmp(&a.0, &b.0));
    if chrs.is_empty() {
        eprintln!("!!! Something seems to be wrong - no valid chromosomes are available...");
    }
    let mut c = String::new();
    c.push_str("# automated circos file generated by HOMER (analyzeHiC)\n");
    c.push_str(
        "\n<colors>\n\t<<include etc/colors.conf>>\n\t<<include etc/brewer.conf>>\n</colors>\n\n",
    );
    c.push_str("\n<fonts>\n\t<<include etc/fonts.conf>>\n</fonts>\n");
    c.push_str("\n<ideogram>\n\n<spacing>\n\tdefault = 50u\n\tbreak = 10u\n\taxis_break_at_edge = yes\n\taxis_break = yes\n\taxis_break_style = 2\n");
    c.push_str("\n\t<break_style 1>\n\t\tstroke_color = black\n\t\tfill_color = blue\n\t\tthickness = 0.25r\n\t\tstroke_thickness = 2\n\t</break>\n");
    c.push_str("\n\t<break_style 2>\n\t\tstroke_color = black\n\t\tthickness = 1.5r\n\t\tstroke_thickness = 3\n\t</break>\n</spacing>\n");
    c.push_str("\nthickness = 10p\nstroke_thickness = 2\nstroke_color = black\nfill = no\nfill_color = black\n");
    c.push_str("radius = 0.80r\nshow_label = yes\nlabel_with_tag = yes\nlabel_font = default\n");
    c.push_str("label_radius = dims(ideogram,radius) + 0.075r\nlabel_size = 60p\n");
    c.push_str("band_stroke_thinkness = 2\nshow_bands = yes\nfill_bands = yes\n");
    c.push_str("\n</ideogram>\n");
    c.push_str("\n<image>\n\tdir = ./\n");
    let _ = writeln!(c, "\tfile = ./{}.circos.png", prefix);
    c.push_str("\t24bit = yes\n\tpng = yes\n\tsvg = yes\n\tradius = 1500p\n\tbackground = white\n");
    c.push_str(
        "\tangle_offset = -90\n\tauto_alpha_colors = yes\n\tauto_alpha_steps = 20\n</image>\n",
    );
    let _ = writeln!(c, "\nkaryotype = {}.circos.karyotype.txt", prefix);
    c.push_str("\nchromosomes_display_default = no\n");
    let _ = writeln!(c, "\nchromosomes_units = {}", resolution);
    c.push_str("\nchromosomes = ");
    let start1 = start1 as i32;
    let end1 = end1 as i32;
    let mut total_bp = 0.0f64;
    for (i, (name, len)) in chrs.iter().enumerate() {
        if i > 0 {
            c.push(';');
        }
        c.push_str(name);
        if start1 > 1 || end1 < *len {
            let mut end = end1;
            if end > *len {
                end = *len;
            }
            let cur = end - start1 + 1;
            let end = end / resolution + 1;
            let start = (start1 / resolution - 1).max(0);
            let _ = write!(c, ":{}-{}", start, end);
            total_bp += cur as f64;
        } else {
            total_bp += *len as f64;
        }
    }
    eprintln!("\tTotal bp to visualize in Circos: {:.0}", total_bp);
    let max_size_names = 10e6;
    let (nt, ng, nb) = (
        tag_dirs.len() as f64,
        gene_files.len() as f64,
        bed_files.len() as f64,
    );
    let mut extras = nt * 0.1 + ng * 0.15 + nb * 0.025;
    if total_bp > max_size_names {
        extras = nt * 0.1 + ng * 0.10 + nb * 0.025;
    }
    let default_space = 0.5;
    let mut scale = 1.0;
    if extras > default_space {
        scale = default_space / extras;
    }
    let interaction_radius = 1.0 - extras * scale - 0.005;
    let unadj = total_bp / resolution as f64 / 75.0;
    let tic_res = (unadj.ln() / 10f64.ln()) as i32;
    let mut tic1 = 10f64.powf(tic_res as f64) as i32;
    let mut tic2 = 10f64.powf(tic_res as f64 + 1.0) as i32;
    if tic1 < 1 {
        tic1 = 1;
    }
    if tic2 < 10 {
        tic2 = 10;
    }
    c.push_str("\nshow_ticks = yes\nshow_tick_labels=yes\n");
    c.push_str(
        "\n<ticks>\n\tradius = dims(ideogram,radius_outer)\n\tmultiplier = 1e-6\n\t<tick>\n",
    );
    let _ = writeln!(c, "\t\tspacing = {}u", tic1);
    c.push_str("\t\tsize = 8p\n\t\tthickness = 2p\n\t\tcolor = black\n\t\tshow_label = no\n");
    c.push_str("\t\tlabel_size = 20p\n\t\tformat = %.3f\n\t</tick>\n\t<tick>\n");
    let _ = writeln!(c, "\t\tspacing = {}u", tic2);
    c.push_str("\t\tsize = 8p\n\t\tthickness = 2p\n\t\tcolor = black\n\t\tshow_label = yes\n");
    c.push_str(
        "\t\tlabel_size = 40p\n\t\tlabel_offset = 5p\n\t\tformat = %.3f\n\t</tick>\n</ticks>\n",
    );
    c.push_str("\n<links>\n\n\tz = 5\n");
    let _ = writeln!(c, "\n\tradius = {:.2}r", interaction_radius);
    c.push_str(
        "\tbezier_radius = 0.4r\n\tbezier_radius_purity = 0.45\n\tcrest = 0.4\n\tperturb = yes\n",
    );
    c.push_str("\n\t<link segdup>\n\t\tshow = yes\n\t\tcolor = black_a8\n\t\tthickness = 2\n\t\trecord_limit=5000\n");
    let _ = writeln!(c, "\t\tfile = {}.circos.interactions.txt", prefix);
    c.push_str("\t\t<rules>\n");
    if bg {
        c.push_str("\t\t\t<rule>\n\t\t\t\timportance = 210\n\t\t\t\tcondition = _THICKNESS1_ < 0\n\t\t\t\tthickness = eval(abs(_THICKNESS1_))\n\t\t\t\tcolor = red_a3\n\t\t\t\tz = 10\n\t\t\t\tflow = continue\n\t\t\t</rule>\n");
    }
    c.push_str("\t\t\t<rule>\n\t\t\t\timportance = 205\n\t\t\t\tcondition = _THICKNESS1_ > 20\n\t\t\t\tthickness = 20\n\t\t\t</rule>\n");
    c.push_str("\t\t\t<rule>\n\t\t\t\timportance = 200\n\t\t\t\tcondition = _THICKNESS1_ < -20\n\t\t\t\tthickness = 20\n\t\t\t</rule>\n");
    c.push_str("\t\t\t<rule>\n\t\t\t\timportance = 195\n\t\t\t\tcondition = _THICKNESS1_ < 0\n\t\t\t\tthickness = eval(abs(_THICKNESS1_))\n\t\t\t</rule>\n");
    c.push_str("\t\t\t<rule>\n\t\t\t\timportance = 190\n\t\t\t\tcondition = _THICKNESS1_ < 1\n\t\t\t\tthickness = 1\n\t\t\t</rule>\n");
    c.push_str("\t\t</rules>\n\t</link>\n\n</links>\n");
    let colors = ["red", "green", "blue", "orange", "purple", "grey"];
    let mut cur_color = 0usize;
    c.push_str("<plots>\n");
    let mut ucsc_res = (total_bp / 3e3) as i32;
    if ucsc_res < 1 {
        ucsc_res = 1;
    }
    eprintln!("\tSetting UCSC resolution at {}", ucsc_res);
    let mut ucsc_pos = "genome".to_string();
    if chrs.len() == 1 {
        let s = start1.max(0);
        ucsc_pos = format!("{}:{}-{}", chrs[0].0, s, end1);
    }
    let mut radius = interaction_radius;
    let in_view = |p: &Region| -> bool {
        if chrs.len() == 1 {
            if chrs[0].0 != p.chr_name || p.end < start1 || p.start > end1 {
                return false;
            }
        }
        true
    };
    let read_sorted = |f: &str| -> Vec<Region> {
        let (mut r, t) = file_regions(lib, Some(f));
        default_order(&mut r, t);
        r
    };
    for (i, bf) in bed_files.iter().enumerate() {
        let fname = format!("{}.circos.bed{}.txt", prefix, i + 1);
        let thick = scale * 0.025;
        c.push_str("\t<plot>\n\t\tshow = yes\n\t\tz=5\n\t\ttype = tile\n");
        let _ = writeln!(
            c,
            "\t\tr0 = {:.2}r\n\t\tr1 = {:.2}r",
            radius,
            radius + thick
        );
        radius += thick;
        let _ = writeln!(c, "\t\tcolor = {}", colors[cur_color]);
        cur_color = (cur_color + 1) % colors.len();
        c.push_str("\t\tlayers = 2\n\t\tmargin = 0.2u\n\t\tthickness=15\n\t\tpadding=2\n");
        c.push_str("\t\torientation = out\n\t\tlayers_overflow=hide\n");
        let _ = writeln!(c, "\t\tfile = {}\n\t</plot>", fname);
        let mut s = String::new();
        for p in read_sorted(bf).iter().filter(|p| in_view(p)) {
            let _ = writeln!(s, "{} {} {}", p.chr_name, p.start, p.end);
        }
        let _ = fs::write(&fname, s);
    }
    cur_color = 0;
    for (i, td) in tag_dirs.iter().enumerate() {
        let thick = scale * 0.10;
        c.push_str("\t<plot>\n\t\tshow = yes\n\t\tz=5\n\t\ttype = histogram\n");
        let _ = writeln!(
            c,
            "\t\tr0 = {:.2}r\n\t\tr1 = {:.2}r",
            radius,
            radius + thick
        );
        radius += thick;
        let _ = writeln!(
            c,
            "\t\tcolor = {}\n\t\tfill_color = {}",
            colors[cur_color], colors[cur_color]
        );
        cur_color = (cur_color + 1) % colors.len();
        c.push_str("\t\tfill_under = yes\n\t\tthickness = 1\n\t\textend_bin = no\n");
        let fname = format!("{}.circos.histogram{}.txt", prefix, i + 1);
        let _ = writeln!(
            c,
            "\t\tfile = {}\n\t\tmin = 0\n\t\tmax = 75\n\t</plot>",
            fname
        );
        let exe = std::env::current_exe().unwrap_or_else(|_| "homer-rs".into());
        let _ = std::process::Command::new(exe)
            .args([
                "makeUCSCfile",
                td,
                "-circos",
                &ucsc_pos,
                "-fsize",
                "1e10",
                "-res",
                &ucsc_res.to_string(),
                "-o",
                &fname,
            ])
            .status();
    }
    for (i, gf) in gene_files.iter().enumerate() {
        let fname = format!("{}.circos.genes{}.txt", prefix, i + 1);
        let fname2 = format!("{}.circos.geneNames{}.txt", prefix, i + 1);
        let mut thick = scale * 0.025;
        if total_bp > max_size_names {
            thick = scale * 0.10;
        }
        c.push_str("\t<plot>\n\t\tshow = yes\n\t\tz=5\n\t\ttype = tile\n");
        let _ = writeln!(
            c,
            "\t\tr0 = {:.2}r\n\t\tr1 = {:.2}r",
            radius,
            radius + thick
        );
        radius += thick;
        c.push_str("\t\tcolor = purple\n");
        c.push_str("\t\tlayers = 5\n\t\tmargin = 0.2u\n\t\tthickness=15\n\t\tpadding=8\n");
        c.push_str("\t\torientation = out\n\t\tlayers_overflow=hide\n");
        let _ = writeln!(c, "\t\tfile = {}\n\t</plot>", fname);
        let thick = scale * 0.10;
        c.push_str("\t<plot>\n");
        if total_bp <= max_size_names {
            c.push_str("\t\tshow = yes\n");
        } else {
            c.push_str("\t\tshow = no\n");
        }
        c.push_str("\t\tz=5\n\t\ttype = text\n");
        let _ = writeln!(
            c,
            "\t\tr0 = {:.2}r\n\t\tr1 = {:.2}r",
            radius,
            radius + thick
        );
        if total_bp <= max_size_names {
            radius += thick;
        }
        c.push_str("\t\tcolor = black\n");
        c.push_str("\t\tshow_links = yes\n\t\tlink_dims=4p,4p,8p,4p,4p\n\t\tlink_thickness=4p\n");
        c.push_str("\t\tlink_color = red\n\t\tlabel_size=25p\n\t\tlabel_font=condensed\n");
        c.push_str("\t\tpadding = 0p\n\t\trpadding=0p\n");
        c.push_str("\t\tlabel_snuggle=yes\n\t\tmax_snuggle_distance = 1r\n");
        c.push_str("\t\tsnuggle_sampling = 2\n\t\tsnuggle_tolerance = 0.25r\n");
        c.push_str(
            "\t\tsnuggle_link_overlap_test = yes\n\t\tsnuggle_link_overlap_tolerance = 2p\n",
        );
        c.push_str("\t\tsnuggle_refine = yes\n");
        let _ = writeln!(c, "\t\tfile = {}\n\t</plot>", fname2);
        let (mut s, mut s2) = (String::new(), String::new());
        for p in read_sorted(gf).iter().filter(|p| in_view(p)) {
            let _ = writeln!(s, "{} {} {}", p.chr_name, p.start, p.end);
            let _ = writeln!(s2, "{} {} {} {}", p.chr_name, p.start, p.end, p.name);
        }
        let _ = fs::write(&fname, s);
        let _ = fs::write(&fname2, s2);
    }
    c.push_str("</plots>\n\n\n<<include etc/housekeeping.conf>>\n");
    let _ = fs::write(format!("{}.circos.conf", prefix), c);
    let mut k = String::new();
    for (n, len) in &chrs {
        let _ = writeln!(k, "chr - {} {} 0 {} {}", n, n, len, n);
    }
    let _ = fs::write(format!("{}.circos.karyotype.txt", prefix), k);
}
