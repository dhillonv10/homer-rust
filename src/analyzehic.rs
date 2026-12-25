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
const EXPECTED: u32 = 0x20;
const NORM_BALANCED: u32 = 0x80000;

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
    total_tags: f64,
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
            total_tags,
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
    for (ci, s, e) in chr_ranges(lib, r) {
        eprint!(".");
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
    norm_total: f64,
    gsize: f64,
    /// -relative: columns are offsets -r..r around each row (0: off)
    relative: i32,
    /// -maxDist as HOMER's interaction library applies it to the final
    /// matrix: farther cells, and other chromosomes, are left at 0 (-1: off)
    gil_max_dist: i64,
    /// -interactions / -logp: cells hold binomial log p-values
    logp: bool,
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

        let row_calc = |i: usize| -> (Vec<f64>, RowModel, Vec<Interaction>, Vec<f64>) {
            let r = &rows[i];
            let p_index = s + i;
            let mut found: Vec<Interaction> = Vec::new();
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
            let (j0, j1) = if rel > 0 {
                // only this chromosome's columns within maxDist
                let max_dist = rel as i64 * res as i64;
                let block = &peaks2v[s..e];
                let lo = block.partition_point(|p| (p.refpos as i64) < peak_mid as i64 - max_dist);
                let hi = block.partition_point(|p| (p.refpos as i64) <= peak_mid as i64 + max_dist);
                (s + lo, s + hi)
            } else {
                (0, n2)
            };
            for j in j0..j1 {
                let p2 = &peaks2v[j];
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
                    if !create {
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
                            let x = interactions.min(min_total);
                            let ratio = (expect / min_total).clamp(0.0, 1.0);
                            let (n, k) = (min_total as u32, x as u32);
                            logp = if x > expect {
                                crate::stats::logbinomial(n, k, ratio, n)
                            } else {
                                -crate::stats::ilogbinomial(n, k, ratio, n)
                            };
                        }
                        stats[j] = logp;
                    }
                    if let Some(io) = params.inter {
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
            (stats, rm, found, exps)
        };

        let ok_rows: Vec<usize> = (0..rows.len()).filter(|&i| row_ok[i]).collect();
        if create {
            // contributions are added in HOMER's order, a block at a time
            for chunk in ok_rows.chunks(64) {
                let res_rows: Vec<(usize, (Vec<f64>, RowModel, Vec<Interaction>, Vec<f64>))> =
                    chunk.par_iter().map(|&i| (i, row_calc(i))).collect();
                let cmi = cm_index.unwrap();
                let c = &mut model.chrs[cmi].1;
                for (i, (_, rm, _, _)) in res_rows {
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
        } else if matrix.is_some() || inters.is_some() {
            // rows a block at a time, so only a block of row vectors is held
            // when there is no matrix; interactions are kept in row order
            for chunk in ok_rows.chunks(256) {
                let out: Vec<(usize, (Vec<f64>, RowModel, Vec<Interaction>, Vec<f64>))> =
                    chunk.par_iter().map(|&i| (i, row_calc(i))).collect();
                for (i, (stats, _, found, exps)) in out {
                    if let Some(list) = inters.as_deref_mut() {
                        list.extend(found);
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
        model.good += good;
        model.bad += bad;
    }
    eprintln!();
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
fn make_model(lib: &HicDir, model: &mut Model) -> io::Result<()> {
    eprintln!("\tGenerating Background using -fullModel");
    let res = model.res;
    let mut refs = coverage_regions(lib, None, -1, 1_000_000_000, res, res);
    model.total_regions = refs.len() as i32;
    model.total_model_reads = lib.total_tags;
    let total_interactions = lib.total_tags;
    model.chr_sizes = lib.chr_sizes();
    pe_tag_totals(lib, &mut refs);
    let mut avg = 0.0;
    let mut n = 0.0;
    for p in &refs {
        avg += p.v as f64;
        n += 1.0;
    }
    avg /= n;
    let mut std = 0.0;
    for p in &refs {
        std += (p.v as f64 - avg) * (p.v as f64 - avg);
    }
    std /= n;
    std = std.sqrt();
    model.set_coverage_limits(avg, std);
    let mut cavg = 0.0;
    let mut navg = 0.0;
    for p in &refs {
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
    model.full_model = true;
    eprintln!("\n\tFinding Interactions to average into expected profile (-fullModel)...");
    let params = Params {
        norm_total: -2.0,
        gsize: lib.gsize,
        relative: 0,
        gil_max_dist: -1,
        logp: false,
        inter: None,
    };
    calc_matrix(
        lib,
        &refs,
        None,
        None,
        res,
        model,
        NORM_SEQDEPTH | CREATEMODEL,
        total_interactions,
        &params,
        None,
        None,
    );
    model.normalize();
    model.scale();
    model.ref_peaks = Some(refs);
    model.save()?;
    adjust_totals_for_model(model);
    model.save()?;
    model.std_flag = true;
    let flags = NORM_SEQDEPTH | CREATEMODEL | NORM_BALANCED | NORM_DISTANCE;
    eprintln!("\n\tCalculating Variation:");
    let refs = model.ref_peaks.take().unwrap();
    calc_matrix(
        lib,
        &refs,
        None,
        None,
        res,
        model,
        flags,
        total_interactions,
        &params,
        None,
        None,
    );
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
) -> String {
    let mut out = String::new();
    out.push_str("InteractionID\tPeakID(1)\tchr(1)\tstart(1)\tend(1)\tstrand(1)\tTotal Reads(1)");
    out.push_str("\tPeakID(2)\tchr(2)\tstart(2)\tend(2)\tstrand(2)\tTotal Reads(2)\tDistance\t");
    let _ = write!(
        out,
        "Interaction Reads\tExpected Reads\tZ-score\tLogP\tFDR(Benjamini, based on {} total tests)",
        fmt_e(total_tests, 2)
    );
    out.push_str("\tCircos Thickness\n");
    for (k, g) in list.iter().enumerate() {
        let a = &peaks1[g.p1];
        let b = &peaks2[g.p2];
        let _ = write!(out, "interaction{}\t{}\t{}", k + 1, a.name, g.chr1);
        if center {
            let _ = write!(out, "\t{}\t{}", g.start1, g.end1);
        } else {
            let _ = write!(out, "\t{}\t{}", a.start, a.end);
        }
        let _ = write!(out, "\t+\t{:.1}\t{}\t{}", g.total1, b.name, g.chr2);
        if center {
            let _ = write!(out, "\t{}\t{}", g.start2, g.end2);
        } else {
            let _ = write!(out, "\t{}\t{}", b.start, b.end);
        }
        let _ = write!(out, "\t+\t{:.1}", g.total2);
        if g.chr1 == g.chr2 {
            let _ = write!(out, "\t{}", (g.start1 - g.start2).abs());
        } else {
            out.push_str("\tinterchromosomal");
        }
        let _ = writeln!(
            out,
            "\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}",
            g.interactions, g.expected, g.zscore, g.logp, g.fdr, g.thickness
        );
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

fn usage() -> ! {
    eprintln!(
        "\n\tUsage: analyzeHiC <PE tag directory> [options]\n\
         \n\tResolution Options:\n\
         \t\t-res <#> (Resolution of matrix in bp, default: 10000000)\n\
         \t\t-window <#> (size of region to count tags for overlapping windows, default: same as res)\n\
         \t\t-relative (use with -maxDist <#>, outputs diagonal of matrix up to maxDistance)\n\
         \n\tOptions for specifying the region to analyze:\n\
         \t\t-chr <name> (create matrix on this chromosome, default: whole genome)\n\
         \t\t-pos chrN:xxxxxx-yyyyyy (UCSC formatted position)\n\
         \t\t-chr2 <name> or -pos2 (Use these positions on the y-axis of the matrix)\n\
         \n\tContact Matrix Options:\n\
         \t\t-ihskb (normalize counts to \"interactions per hundred square kilobases per billion, default)\n\
         \t\t\tUse '-normTotal <#>' and '-normArea <#>' to modify normalization constants, area in bp^2\n\
         \t\t\tUse '-normTotal given' and '-normArea given' to disable normalizations\n\
         \t\t-raw (report raw interaction counts)\n\
         \t\t-coverageNorm (Only adjust reads based on total interactions per region, default)\n\
         \t\t-balance (balance resulting matrix - row/column totals the same)\n\
         \t\t-distNorm (return log2 obs/expected counts normalized for interaction distance)\n\
         \t\t-log | -nolog (force matrix to be linear or log2 transformed)\n\
         \t\t-corr (report Pearson's correlation coeff)\n\
         \t\t-expected (report expected interaction counts based on average profile)\n\
         \t\t-logp (report binomial log p-values of the interactions)\n\
         \n\tSignificant interactions:\n\
         \t\t-interactions <filename> (output interactions, add \"-center\" to adjust pos to avg of reads)\n\
         \t\t-pvalue <#> (p-value cutoff for interactions, default 0.001)\n\
         \t\t-zscore <#> (z-score cutoff for interactions, default 1.0)\n\
         \t\t-minDist <#> (minimum interaction distance, default: res/2)\n\
         \t\t-maxDist <#> (maximum interaction distance, default: -1=none)\n\
         \t\t-nomatrix (skip matrix creation)\n\
         \n\tGeneral options:\n\
         \t\t-o <filename> (Output file name, default: sent to stdout)\n\
         \t\t-cpu <#> (number of CPUs to use)\n\
         \t\t-force (force the creation of a fresh genome-wide background model)\n\
         \t\t-bgonly (quit after creating the background model)\n\
         \t\t-std <#>, -min <#>, -minExpect <#> (region coverage filters, defaults: 8, 0.05, 0.75)\n\
         \t\t-override (Allow very large matrices to be created)\n"
    );
    std::process::exit(0)
}

pub fn main(args: &[String]) -> io::Result<()> {
    if args.is_empty() || args[0].starts_with('-') {
        if !args.is_empty() {
            eprintln!(
                "\n!!!!!!!!!!!!\n\tNEED to specify paired-end tag directory with first argument!!!"
            );
        }
        usage();
    }
    let directory = args[0].clone();
    let mut resolution: i32 = 10_000_000;
    let mut super_res: i32 = -1;
    let mut chr1: Option<String> = None;
    let mut chr2: Option<String> = None;
    let (mut start1, mut end1) = (-1i64, 2_000_000_000i64);
    let (mut start2, mut end2) = (-1i64, 2_000_000_000i64);
    let mut second = false;
    let mut iskb = true;
    let mut flags: u32 = NORM_SEQDEPTH;
    let mut log_flag: i32 = -1;
    let mut balance_flag = false;
    let mut relative: i32 = 0;
    let mut force = false;
    let mut min_exp_reads = 0.0f64;
    let mut bg_only = false;
    let mut norm_total = -2.0f64;
    let mut norm_area = -2.0f64;
    let mut std_filter = 8.0;
    let mut min_filter = 0.05;
    let mut min_expect_fraction = 0.75;
    let mut max_dist: i64 = -1;
    let mut override_flag = false;
    let mut value_is_log = false;
    let mut logp_flag = false;
    let mut interaction_file: Option<String> = None;
    let mut pvalue_threshold = 1e-3f64;
    let mut zscore_threshold = 1.0f64;
    let mut min_dist: i64 = -1;
    let mut center_flag = false;
    let mut no_matrix = false;
    let mut output: Option<String> = None;
    let mut i = 1;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_else(|| usage())
    };
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-chr" => {
                chr1 = Some(next(&mut i));
                if chr2.is_none() {
                    chr2 = chr1.clone();
                }
            }
            "-pos" => {
                let (c, s, e) = parse_pos(&next(&mut i));
                chr1 = Some(c);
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
            "-pos2" => {
                let (c, s, e) = parse_pos(&next(&mut i));
                chr2 = Some(c);
                start2 = s;
                end2 = e;
                second = true;
            }
            "-chr2" => {
                chr2 = Some(next(&mut i));
                second = true;
            }
            "-res" => {
                let v = next(&mut i);
                if v == "site" {
                    fail("!!! -res site is not supported by homer-rs");
                }
                resolution = crate::tags::scan_int(&v).unwrap_or(resolution as i64) as i32;
            }
            "-superRes" | "-win" | "-window" => {
                let v = next(&mut i);
                super_res = crate::tags::scan_int(&v).unwrap_or(-1) as i32;
            }
            "-ihskb" => iskb = true,
            "-normTotal" => {
                let v = next(&mut i);
                norm_total = if v == "none" || v == "given" {
                    -1.0
                } else {
                    crate::tags::scan_float(&v).unwrap_or(norm_total)
                };
            }
            "-normArea" => {
                let v = next(&mut i);
                norm_area = if v == "none" || v == "given" {
                    -1.0
                } else {
                    crate::tags::scan_float(&v).unwrap_or(norm_area)
                };
            }
            "-nolog" => log_flag = 0,
            "-log" => log_flag = 1,
            "-raw" => {
                value_is_log = false;
                iskb = false;
                flags &= !(NORM_SEQDEPTH | NORM_DISTANCE | NORM_BALANCED);
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-norm" | "-distNorm" | "-distanceNorm" => {
                value_is_log = false;
                iskb = false;
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE;
                if log_flag == -1 {
                    log_flag = 1;
                }
            }
            "-simpleNorm" | "-coverageNorm" => {
                value_is_log = false;
                flags &= !(NORM_DISTANCE | NORM_BALANCED);
                flags |= NORM_SEQDEPTH;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-expected" => {
                value_is_log = false;
                flags |= EXPECTED;
                if log_flag == -1 {
                    log_flag = 0;
                }
            }
            "-balance" => balance_flag = true,
            "-relative" => relative = 1,
            "-corr" => flags |= CORRELATION,
            "-corrDepth" => min_exp_reads = crate::tags::scan_float(&next(&mut i)).unwrap_or(0.0),
            "-force" => force = true,
            "-bgonly" => {
                value_is_log = false;
                force = true;
                bg_only = true;
                iskb = false;
                flags |= NORM_SEQDEPTH | NORM_BALANCED | NORM_DISTANCE;
                if log_flag == -1 {
                    log_flag = 1;
                }
            }
            "-fullModel" => {}
            "-std" => std_filter = crate::tags::scan_float(&next(&mut i)).unwrap_or(std_filter),
            "-min" => min_filter = crate::tags::scan_float(&next(&mut i)).unwrap_or(min_filter),
            "-minExpect" => {
                min_expect_fraction =
                    crate::tags::scan_float(&next(&mut i)).unwrap_or(min_expect_fraction)
            }
            "-maxDist" => max_dist = crate::tags::scan_int(&next(&mut i)).unwrap_or(-1),
            "-minDist" => min_dist = crate::tags::scan_int(&next(&mut i)).unwrap_or(-1),
            "-interactions" => {
                interaction_file = Some(next(&mut i));
                logp_flag = true;
            }
            "-logp" => {
                logp_flag = true;
                if log_flag == -1 {
                    log_flag = 1;
                }
                value_is_log = true;
            }
            "-pvalue" => {
                pvalue_threshold =
                    crate::tags::scan_float(&next(&mut i)).unwrap_or(pvalue_threshold)
            }
            "-zscore" => {
                zscore_threshold =
                    crate::tags::scan_float(&next(&mut i)).unwrap_or(zscore_threshold)
            }
            "-center" => center_flag = true,
            "-nomatrix" => no_matrix = true,
            "-override" => override_flag = true,
            "-o" => output = Some(next(&mut i)),
            "-cpu" => {
                let n = crate::tags::scan_int(&next(&mut i)).unwrap_or(1).max(1) as usize;
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build_global();
            }
            _ => {
                eprintln!("!!! Couldn't recognize \"{}\" !!!", a);
                usage();
            }
        }
        i += 1;
    }
    if log_flag == -1 {
        log_flag = 0;
    }
    if super_res < 0 {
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
    let params = Params {
        norm_total,
        gsize: 0.0,
        relative: 0,
        gil_max_dist: -1,
        logp: false,
        inter: None,
    };

    let lib = HicDir::open(&directory, 1.0).unwrap_or_else(|e| fail(&e.to_string()));
    let mut peaks1 = coverage_regions(&lib, chr1.as_deref(), start1, end1, resolution, super_res);
    let mut peaks2: Option<Vec<Region>> = None;
    if second || chr1 != chr2 || start1 != start2 || end1 != end2 {
        peaks2 = Some(coverage_regions(
            &lib,
            chr2.as_deref(),
            start2,
            end2,
            resolution,
            super_res,
        ));
    }
    let sizes = lib.chr_sizes();
    let mut params = Params {
        gsize: lib.gsize,
        ..params
    };
    clamp_regions(&mut peaks1, &sizes);
    if let Some(p) = peaks2.as_mut() {
        clamp_regions(p, &sizes);
    }

    let mut model = Model::new(super_res, &directory, &lib);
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
            let mut fresh = Model::empty(super_res, &directory, &lib);
            fresh.std_filter = std_filter;
            fresh.min_filter = min_filter;
            fresh.min_expect_fraction = min_expect_fraction;
            model = fresh;
            make_model(&lib, &mut model)?;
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

    let n1 = peaks1.len();
    let mut np2 = peaks2.as_ref().map_or(n1, |p| p.len());
    if no_matrix {
        if relative != 0 {
            // HOMER only works out the band width when it makes a matrix
            np2 = 3;
            peaks2 = None;
        }
    } else if relative != 0 {
        relative = if max_dist > 0 {
            (max_dist as f64 / resolution as f64) as i32
        } else {
            n1 as i32
        };
        if MATRIX_LIMIT * MATRIX_LIMIT < (n1 as i64 * relative as i64) as f64 {
            eprintln!(
                "!!! When making a relative matrix consider lowering the -maxDist <#> parameter."
            );
            eprintln!("!!! If you're sure about this, add \"-override\"");
            if !override_flag {
                eprintln!("!!! If you're sure about this, add \"-override\"");
                std::process::exit(0);
            }
        }
        np2 = relative as usize * 2 + 1;
        peaks2 = None;
    } else if n1 as f64 * np2 as f64 > MATRIX_LIMIT * MATRIX_LIMIT {
        eprintln!(
            "!!! Matrix way to big ({} x {} = {} elements) !!!",
            n1,
            np2,
            fmt_e(n1 as f64 * np2 as f64, 2)
        );
        eprintln!(
            "\n\tTry using \"-nomatrix\" (max is {})\n",
            fmt_e(MATRIX_LIMIT * MATRIX_LIMIT, 2)
        );
        if !override_flag {
            eprintln!("!!! If you're sure about this, add \"-override\"");
            std::process::exit(0);
        }
    }

    params.relative = relative;
    params.gil_max_dist = max_dist;
    params.logp = logp_flag;
    if interaction_file.is_some() {
        params.inter = Some(InterOpts {
            threshold: pvalue_threshold.ln(),
            zscore: zscore_threshold,
            min_dist: if min_dist == -1 {
                (resolution / 2) as i64
            } else {
                min_dist
            },
        });
    }
    // ---- TagLibrary::makeHiCMatrix ----
    let total_interactions = lib.total_tags;
    eprintln!(
        "\tTotal Hi-C interactions: {}",
        (total_interactions / 2.0) as i64
    );
    let mut matrix: Vec<Vec<f64>> = if no_matrix {
        Vec::new()
    } else {
        vec![vec![0.0; np2]; n1]
    };
    // -corrDepth: expected counts, to pool cells in the correlation
    let mut expect_matrix: Vec<Vec<f64>> = Vec::new();
    let keep_expect = flags & CORRELATION != 0 && min_exp_reads > 0.0 && !no_matrix;
    if keep_expect {
        expect_matrix = vec![vec![0.0; np2]; n1];
    }
    let mut flags_m = flags;
    let mut balance_est = false;
    if flags_m & NORM_BALANCED != 0 && flags_m & NORM_DISTANCE == 0 {
        eprintln!("\tSetting estimated matrix balancing flag to 1");
        balance_est = true;
        flags_m &= !NORM_BALANCED;
    }
    if balance_est {
        fail("!!! -balanceNorm is not supported by homer-rs");
    }
    if flags_m & NORM_SEQDEPTH != 0 {
        let mut accuracy = 0.0;
        if flags_m & NORM_DISTANCE != 0 {
            accuracy = adjust_with_model(&mut peaks1, &model, true);
        }
        if accuracy < 0.95 {
            pe_tag_totals(&lib, &mut peaks1);
        } else {
            eprintln!("\tUsing model to derive PE Tag densities");
        }
        if let Some(p2) = peaks2.as_mut() {
            eprintln!(
                "\n\tNon-symmetric matrix, Calculating Read Coverage for 2nd Set of Regions..."
            );
            let mut accuracy = 0.0;
            if flags_m & NORM_DISTANCE != 0 {
                accuracy = adjust_with_model(p2, &model, true);
            }
            if accuracy < 0.95 {
                pe_tag_totals(&lib, p2);
            } else {
                eprintln!("\tUsing model to derive PE Tag densities for 2nd set of peaks");
            }
        }
        eprintln!();
        let p2ref: &[Region] = peaks2.as_deref().unwrap_or(&peaks1);
        let mut avg = 0.0;
        for p in &peaks1 {
            avg += p.v as f64;
        }
        for p in p2ref {
            avg += p.v as f64;
        }
        let nn = (peaks1.len() + p2ref.len()) as f64;
        avg /= nn;
        let mut std = 0.0;
        for p in &peaks1 {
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
    let mut inters: Vec<Interaction> = Vec::new();
    calc_matrix(
        &lib,
        &peaks1,
        peaks2.as_deref(),
        if no_matrix { None } else { Some(&mut matrix) },
        super_res,
        &mut model,
        flags_m,
        total_interactions,
        &params,
        if interaction_file.is_some() {
            Some(&mut inters)
        } else {
            None
        },
        if keep_expect {
            Some(&mut expect_matrix)
        } else {
            None
        },
    );
    if let Some(f) = &interaction_file {
        let np2_tests = if relative != 0 {
            np2
        } else {
            peaks2.as_ref().map_or(n1, |p| p.len())
        };
        let total_tests = n1 as f64 * np2_tests as f64 / 2.0;
        optimize_interactions(&mut inters, super_res > resolution, total_tests);
        eprintln!(
            "\tRegions with too many or too few reads: {:.2}%",
            100.0 * model.bad as f64 / (model.good + model.bad) as f64
        );
        eprintln!("\tTotal Significant Interactions: {}", inters.len());
        let p2ref: &[Region] = peaks2.as_deref().unwrap_or(&peaks1);
        let text = print_interactions(&inters, &peaks1, p2ref, total_tests, center_flag);
        fs::write(f, text)
            .unwrap_or_else(|_| fail(&format!("!!! Could not open {} for writing !!!", f)));
    }
    if no_matrix {
        return Ok(());
    }

    if balance_flag {
        matrix = balance(&matrix, n1, np2);
    }
    if log_flag == 0 && value_is_log {
        eprintln!("\tReporting linear (not log2) ratios");
        matrix.par_iter_mut().for_each(|row| {
            for v in row.iter_mut() {
                *v = 2f64.powf(*v);
            }
        });
    }
    if log_flag == 1 && !value_is_log {
        eprintln!("\tReporting log2 values");
        let dn = flags & NORM_DISTANCE != 0;
        matrix.par_iter_mut().for_each(|row| {
            for v in row.iter_mut() {
                let mut x = *v;
                if x < 1e-200 {
                    x = if dn { 1.0 } else { 1e-200 };
                }
                *v = x.ln() / 2f64.ln();
            }
        });
    }
    let p2names: Vec<&str> = peaks2
        .as_deref()
        .unwrap_or(&peaks1)
        .iter()
        .map(|p| p.name.as_str())
        .collect();
    if flags & CORRELATION != 0 {
        if relative != 0 {
            eprintln!("\tWarning - correlation in relative mode might produce a problem...");
            std::process::exit(0);
        }
        if peaks2.is_some() {
            eprintln!(
                "\tCorrelation analysis can only be performed with a symetric matrix, skipping..."
            );
        } else {
            let max_diff = if max_dist >= 0 {
                max_dist / resolution as i64
            } else {
                -1
            };
            let em = if keep_expect {
                eprintln!(
                    "\tPooling regions during correlation calculation (need >{:.1} expected reads)",
                    min_exp_reads
                );
                Some(&expect_matrix)
            } else {
                None
            };
            eprintln!("\tCalculating Correlation Matrix:");
            let m = &matrix;
            matrix = (0..n1)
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
        }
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
    let mut out: Box<dyn Write> = match &output {
        Some(f) => Box::new(io::BufWriter::new(fs::File::create(f).unwrap_or_else(
            |_| fail(&format!("!!! Could not open {} for writing !!!", f)),
        ))),
        None => Box::new(io::BufWriter::new(io::stdout().lock())),
    };
    let mut head = format!("HiCMatrix (directory={})\tRegions", directory);
    if relative != 0 {
        for i in 0..np2 as i64 {
            let _ = write!(head, "\t{}", (i - relative as i64) * resolution as i64);
        }
    } else {
        for n in &p2names {
            head.push('\t');
            head.push_str(n);
        }
    }
    head.push('\n');
    out.write_all(head.as_bytes())?;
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
    for l in lines {
        out.write_all(l.as_bytes())?;
    }
    out.flush()
}
