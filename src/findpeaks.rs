//! Peak calling (HOMER's `findPeaks`): fixed-width peaks for transcription
//! factors, stitched regions for histone marks, super-enhancers, and the
//! filters against a control experiment, the local background and clonal
//! reads.
//!
//! HOMER keeps peaks in hash tables and walks them in table order, and that
//! order decides ties in its (stable) sorts, so the table order is
//! reproduced here.

use crate::tags::{ChrTags, Tag, TagLibrary, chr_cmp, cmp_tags, scan_float, scan_int};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};

pub(crate) const TAGADJUST_AUTO: i32 = -123456789;
pub(crate) const NULL_OFFSET: i32 = -123456789;
pub(crate) const STRAND_BOTH: u8 = 2;
const STRAND_SEPARATE: u8 = 3;
const DEFAULT_GSIZE: i64 = 2_000_000_000;
const FDR_SIZE: usize = 100_000;
const PEAK_TABLE: usize = 1_000_000;
pub(crate) const COUNT_TABLE: usize = 100_000;
const PEAKRATIO_TOLERANCE_BP: i32 = 5;
const TSS_DISPERSION_SIZE: i32 = 5;

/// C `%.{prec}e`.
pub fn fmt_e(v: f64, prec: usize) -> String {
    if v.is_nan() {
        return if v.is_sign_negative() {
            "-nan".into()
        } else {
            "nan".into()
        };
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf".into() } else { "inf".into() };
    }
    let s = format!("{:.*e}", prec, v);
    let (mant, exp) = s.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    format!(
        "{}e{}{:02}",
        mant,
        if exp < 0 { '-' } else { '+' },
        exp.abs()
    )
}

fn hash_name(s: &str) -> u32 {
    let mut h: u32 = 5381;
    for &c in s.as_bytes() {
        h = (h << 5)
            .wrapping_add(h.wrapping_mul(33))
            .wrapping_add(c as i8 as i32 as u32);
    }
    h
}

/// The order HOMER's hash table of `size` bins lists keys in, for keys
/// inserted in the order given.
pub(crate) fn table_order<'a>(names: impl Iterator<Item = &'a str>, size: usize) -> Vec<usize> {
    let bins: Vec<u32> = names.map(|n| hash_name(n) % size as u32).collect();
    let mut order: Vec<usize> = (0..bins.len()).collect();
    order.sort_by_key(|&i| bins[i]);
    order
}

fn factln_f32(n: i32) -> f64 {
    if n <= 1 {
        return 0.0;
    }
    // HOMER's float gammln: float argument, float result
    crate::stats::gammln((n as f64 + 1.0) as f32 as f64) as f32 as f64
}

fn log_poisson(x: i32, lambda: f64) -> f64 {
    x as f64 * lambda.ln() - lambda - factln_f32(x)
}

/// log of P(X >= x) for a Poisson with mean lambda, summed HOMER's way.
pub(crate) fn ilog_cumulative_poisson(x: i32, lambda: f64) -> f64 {
    let mut p_total = 0.0;
    let mut diff = 1.0;
    let limit = (lambda as i32).wrapping_mul(10).wrapping_add(x);
    let mut i = x;
    while i <= limit {
        let p = log_poisson(i, lambda);
        if i == x {
            p_total = p;
        } else {
            diff = (1.0 + (p - p_total).exp()).ln();
            p_total += diff;
        }
        if diff <= 0.0 {
            break;
        }
        i += 1;
    }
    p_total
}

#[derive(Clone, Debug)]
pub struct Peak {
    pub name: String,
    pub chr: String,
    pub ref_pos: i32,
    pub start: i32,
    pub end: i32,
    pub tag_start: i32,
    pub tag_end: i32,
    pub strand: u8,
    pub v: f32,
    pub focus_ratio: f32,
    pub data: Option<String>,
    pub uniq_map: i32,
}

impl Peak {
    pub(crate) fn add_data(&mut self, s: &str) {
        match &mut self.data {
            Some(d) => {
                d.push('\t');
                d.push_str(s);
            }
            None => self.data = Some(s.to_string()),
        }
    }

    fn set_offset(&mut self, offset: i32) {
        if offset == NULL_OFFSET {
            self.ref_pos = (self.start + self.end) / 2;
        } else if self.strand == 0 {
            self.ref_pos = self.start - offset;
        } else {
            self.ref_pos = self.end + offset;
        }
    }

    fn set_tag_size_ref_pos(&mut self, offset: i32, start_offset: i32, end_offset: i32) {
        self.set_offset(offset);
        if self.strand == 0 {
            self.tag_start = self.ref_pos + start_offset;
            self.tag_end = self.ref_pos + end_offset;
        } else {
            self.tag_start = self.ref_pos - end_offset;
            self.tag_end = self.ref_pos - start_offset;
        }
    }

    fn set_tag_size_fixed(&mut self, start_offset: i32, end_offset: i32) {
        self.set_offset(0);
        if self.strand == 0 {
            self.tag_start = self.start + start_offset;
            self.tag_end = self.end + end_offset;
            self.ref_pos = self.start;
        } else {
            self.tag_start = self.start - end_offset;
            self.tag_end = self.end - start_offset;
            self.ref_pos = self.end;
        }
    }

    /// A copy as PeakLibrary::addPeak(Peak*) makes it: the tag window is
    /// reset to the peak itself.
    pub(crate) fn fresh(&self) -> Peak {
        let mut p = self.clone();
        p.tag_start = p.start;
        p.tag_end = p.end;
        p
    }

    pub fn line(&self) -> String {
        let dir = if self.strand == 1 { '-' } else { '+' };
        let mut s = String::new();
        let v = self.v;
        let _ = write!(
            s,
            "{}\t{}\t{}\t{}\t{}\t",
            self.name, self.chr, self.start, self.end, dir
        );
        if v < 1.0 {
            let _ = write!(s, "{:.3}", v);
        } else if v < 10.0 {
            let _ = write!(s, "{:.2}", v);
        } else {
            let _ = write!(s, "{:.1}", v);
        }
        let _ = write!(s, "\t{:.3}", self.focus_ratio);
        if let Some(d) = &self.data {
            s.push('\t');
            s.push_str(d);
        }
        s.push('\n');
        s
    }
}

fn cmp_peaks(a: &Peak, b: &Peak) -> std::cmp::Ordering {
    chr_cmp(&a.chr, &b.chr)
        .then(a.tag_start.cmp(&b.tag_start))
        .then(a.tag_end.cmp(&b.tag_end))
        .then((a.strand as i8).cmp(&(b.strand as i8)))
}

/// PeakLibrary: peaks in insertion order, a hash table of `table` bins over
/// their names, and per-chromosome lists kept in HOMER's sorted order.
pub struct PeakLibrary {
    pub peaks: Vec<Peak>,
    pub(crate) table: usize,
    /// chromosome -> (sorted peak indices, indices added since the last sort)
    pub(crate) chrs: HashMap<String, (Vec<usize>, Vec<usize>)>,
}

impl PeakLibrary {
    pub fn new(table: usize) -> PeakLibrary {
        PeakLibrary {
            peaks: Vec::new(),
            table,
            chrs: HashMap::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.peaks.len()
    }

    /// PeakLibrary(file, PEAK_READ_MODE_NORMAL): a HOMER peak file or BED
    /// file.
    pub fn read_file(path: &str) -> PeakLibrary {
        match std::fs::read_to_string(path) {
            Ok(t) => PeakLibrary::from_text(&t),
            Err(_) => {
                eprintln!("!!! Could not open peak file: {} !!!", path);
                PeakLibrary::new(1_000_000)
            }
        }
    }

    /// The contents of a peak or BED file.
    pub fn from_text(text: &str) -> PeakLibrary {
        let check_int = |s: &str| s.bytes().all(|c| c >= 45 && c != 46 && c != 47 && c <= 57);
        let check_strand = |s: &str| match s {
            "0" | "+" | "." => Some(0u8),
            "1" | "-" => Some(1u8),
            _ => None,
        };
        let int = |s: &str| crate::tags::scan_int(s).unwrap_or(-1) as i32;
        let mut lib = PeakLibrary::new(text.split_inclusive('\n').count() + 1000);
        let mut dups: HashMap<String, i32> = HashMap::new();
        let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut default_count = 0;
        for line in text.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 3 || f[0].starts_with('#') {
                continue;
            }
            let c2 = f[2].as_bytes().first().copied().unwrap_or(0);
            if c2 != b'-' && !c2.is_ascii_digit() {
                continue;
            }
            let col1 = check_int(f[1]);
            if !check_int(f[2]) {
                continue;
            }
            let mut name: Option<&str> = None;
            let mut dir: Option<u8> = None;
            let bed;
            if f.len() == 3 {
                if !col1 {
                    continue;
                }
                bed = true;
            } else {
                let col3 = check_int(f[3]);
                if !col1 && !col3 {
                    continue;
                }
                if f.len() == 4 {
                    if !col3 {
                        bed = true;
                        match check_strand(f[3]) {
                            None => name = Some(f[3]),
                            d => dir = d,
                        }
                    } else {
                        bed = false;
                    }
                } else {
                    let s4 = check_strand(f[4]);
                    let s3 = check_strand(f[3]);
                    if s4.is_some() && col3 {
                        bed = false;
                        dir = s4;
                    } else if !col3 {
                        bed = true;
                        match s3 {
                            None => name = Some(f[3]),
                            d => dir = d,
                        }
                        if f.len() > 5 {
                            if let d @ Some(_) = check_strand(f[5]) {
                                dir = d;
                            }
                        }
                    } else {
                        continue;
                    }
                }
            }
            let (chr, start, end);
            if bed {
                chr = f[0];
                start = int(f[1]) + 1;
                end = int(f[2]);
            } else {
                name = Some(f[0]);
                chr = f[1];
                start = int(f[2]);
                end = int(f[3]);
            }
            let default_name;
            let name = match name {
                Some(n) => n,
                None => {
                    default_count += 1;
                    default_name = format!("default-{}", default_count);
                    &default_name
                }
            };
            let mut p = Peak {
                name: name.to_string(),
                chr: chr.to_string(),
                ref_pos: (start + end) / 2,
                start,
                end,
                tag_start: start,
                tag_end: end,
                strand: dir.unwrap_or(0),
                v: 0.0,
                focus_ratio: 0.0,
                data: None,
                uniq_map: -1,
            };
            if !bed {
                if f.len() > 5 {
                    p.v = crate::tags::scan_float(f[5]).unwrap_or(0.0) as f32;
                }
                if f.len() > 6 {
                    p.focus_ratio = crate::tags::scan_float(f[6]).unwrap_or(0.0) as f32;
                }
            }
            if seen.contains(name) {
                let n = dups.entry(name.to_string()).or_insert(1);
                *n += 1;
                p.name = format!("{}--{}", name, n);
            }
            seen.insert(p.name.clone());
            lib.add(p);
        }
        lib.sort_chr();
        lib
    }

    pub fn add(&mut self, p: Peak) {
        let e = self.chrs.entry(p.chr.clone()).or_default();
        e.1.push(self.peaks.len());
        self.peaks.push(p);
    }

    /// Peak indices in hash-table order.
    pub fn keys(&self) -> Vec<usize> {
        table_order(self.peaks.iter().map(|p| p.name.as_str()), self.table)
    }

    pub fn sort_chr(&mut self) {
        let peaks = &self.peaks;
        for (sorted, added) in self.chrs.values_mut() {
            sorted.append(added);
            sorted.sort_by(|&a, &b| cmp_peaks(&peaks[a], &peaks[b]));
        }
    }

    pub(crate) fn chr_names(&self) -> Vec<String> {
        let mut names: Vec<String> = self.chrs.keys().cloned().collect();
        names.sort_by(|a, b| chr_cmp(a, b));
        names
    }

    pub(crate) fn set_tag_size_ref_pos(&mut self, offset: i32, start_offset: i32, end_offset: i32) {
        for p in self.peaks.iter_mut() {
            p.set_tag_size_ref_pos(offset, start_offset, end_offset);
        }
        self.sort_chr();
    }

    pub(crate) fn set_tag_size_fixed(&mut self, start_offset: i32, end_offset: i32) {
        for p in self.peaks.iter_mut() {
            p.set_tag_size_fixed(start_offset, end_offset);
        }
        self.sort_chr();
    }

    /// Indices in final print order: by score, chromosome, start.
    pub fn print_order(&self) -> Vec<usize> {
        let mut keys = self.keys();
        let peaks = &self.peaks;
        keys.sort_by(|&a, &b| {
            let (p1, p2) = (&peaks[a], &peaks[b]);
            if p1.v < p2.v {
                return std::cmp::Ordering::Greater;
            }
            if p2.v < p1.v {
                return std::cmp::Ordering::Less;
            }
            chr_cmp(&p1.chr, &p2.chr).then(p1.start.cmp(&p2.start))
        });
        keys
    }

    /// PeakLibrary::printGTF
    pub fn print_gtf(&self, out: &mut impl Write) -> io::Result<()> {
        for chr in self.chr_names() {
            for &i in &self.chrs[&chr].0 {
                let p = &self.peaks[i];
                writeln!(
                    out,
                    "{}\thomer\texon\t{}\t{}\t{:.6}\t{}\t.\tgene_id \"{}\"; transcript_id \"{}\"",
                    p.chr,
                    p.start,
                    p.end,
                    p.v,
                    if p.strand == 1 { '-' } else { '+' },
                    p.name,
                    p.name
                )?;
            }
        }
        Ok(())
    }

    pub fn print(&self, out: &mut impl Write) -> io::Result<()> {
        let mut buf = String::new();
        for i in self.print_order() {
            buf.push_str(&self.peaks[i].line());
        }
        out.write_all(buf.as_bytes())
    }

    /// PeakLibrary::countPeakTagsLowMemory with COUNT_MODE_TOTAL: tags of
    /// `tags` inside each peak's tag window. Returns the count per peak
    /// (by peak index) and the order HOMER's result table lists the peaks.
    pub(crate) fn count_tags(
        &self,
        tags: &mut TagSet,
        direction: u8,
        exclude: Option<&PeakLibrary>,
    ) -> Counts {
        let keys = self.keys();
        let order: Vec<usize> = table_order(
            keys.iter().map(|&i| self.peaks[i].name.as_str()),
            COUNT_TABLE,
        )
        .into_iter()
        .map(|k| keys[k])
        .collect();
        let mut values = vec![0.0f64; self.peaks.len()];
        let mut positions = vec![0.0f64; self.peaks.len()];
        for chr in self.chr_names() {
            let Some(ci) = tags.lib.chr_index(&chr) else {
                continue;
            };
            let idx = &self.chrs[&chr].0;
            if idx.is_empty() {
                continue;
            }
            let loaded = tags.load(ci);
            let ex: Vec<&Peak> = match exclude.and_then(|e| e.chrs.get(&chr).map(|c| (e, c))) {
                Some((e, c)) => c.0.iter().map(|&i| &e.peaks[i]).collect(),
                None => Vec::new(),
            };
            let has_ex = exclude.is_some_and(|e| e.chrs.contains_key(&chr));
            let peaks: Vec<&Peak> = idx.iter().map(|&i| &self.peaks[i]).collect();
            let n = peaks.len();
            let running = |ps: &[&Peak]| -> Vec<i32> {
                let mut f = Vec::with_capacity(ps.len());
                for (i, p) in ps.iter().enumerate() {
                    if i == 0 || f[i - 1] <= p.tag_end {
                        f.push(p.tag_end);
                    } else {
                        let prev = f[i - 1];
                        f.push(prev);
                    }
                }
                f
            };
            let finished = running(&peaks);
            let ex_finished = running(&ex);
            let mut totals = vec![0.0f64; n];
            let mut used = vec![0.0f64; n];
            let mut peak_index = 0usize;
            let mut ex_index = 0usize;
            let skip = |peak_strand: u8, d: u8| -> bool {
                if direction == STRAND_BOTH {
                    false
                } else if direction == STRAND_SEPARATE || direction == 0 {
                    peak_strand != d
                } else {
                    peak_strand == d
                }
            };
            for t in &loaded {
                let (p, d, v) = (t.p, t.d, t.v);
                if has_ex && ex_index < ex.len() && p >= ex[ex_index].tag_start {
                    let mut stop = false;
                    while p > ex_finished[ex_index] {
                        ex_index += 1;
                        if ex_index >= ex.len() {
                            stop = true;
                            break;
                        }
                    }
                    if !stop {
                        let mut bad = false;
                        for e in &ex[ex_index..] {
                            if skip(e.strand, d) {
                                continue;
                            }
                            if p >= e.tag_start && p <= e.tag_end {
                                bad = true;
                                break;
                            }
                            if p <= e.tag_start {
                                break;
                            }
                        }
                        if bad {
                            continue;
                        }
                    }
                }
                if p < peaks[peak_index].tag_start {
                    continue;
                }
                let mut stop = false;
                while p > finished[peak_index] {
                    peak_index += 1;
                    if peak_index >= n {
                        stop = true;
                        break;
                    }
                }
                if stop {
                    break;
                }
                for j in peak_index..n {
                    let pk = peaks[j];
                    if skip(pk.strand, d) {
                        continue;
                    }
                    if p >= pk.tag_start && p <= pk.tag_end {
                        totals[j] += v as f64;
                        used[j] += 1.0;
                    }
                    if p <= pk.tag_start {
                        break;
                    }
                }
            }
            for (j, &i) in idx.iter().enumerate() {
                values[i] = totals[j];
                positions[i] = used[j];
            }
        }
        Counts {
            values,
            positions,
            order,
        }
    }

    /// PeakLibrary::addTagLibrary: the tags inside each peak's tag window,
    /// relative to the peak's reference position and strand, sorted.
    pub(crate) fn peak_tags(&self, tags: &mut TagSet) -> Vec<Vec<Tag>> {
        let mut out: Vec<Vec<Tag>> = vec![Vec::new(); self.peaks.len()];
        for chr in self.chr_names() {
            let Some(ci) = tags.lib.chr_index(&chr) else {
                continue;
            };
            let idx = &self.chrs[&chr].0;
            if idx.is_empty() {
                continue;
            }
            let loaded = tags.load(ci);
            let n = idx.len();
            let mut finished: Vec<i32> = Vec::with_capacity(n);
            for (i, &pi) in idx.iter().enumerate() {
                let e = self.peaks[pi].tag_end;
                if i == 0 || finished[i - 1] <= e {
                    finished.push(e);
                } else {
                    let prev = finished[i - 1];
                    finished.push(prev);
                }
            }
            let mut peak_index = 0usize;
            for t in &loaded {
                let p = t.p;
                if p < self.peaks[idx[peak_index]].tag_start {
                    continue;
                }
                let mut stop = false;
                while p > finished[peak_index] {
                    peak_index += 1;
                    if peak_index >= n {
                        stop = true;
                        break;
                    }
                }
                if stop {
                    break;
                }
                for &pi in &idx[peak_index..] {
                    let pk = &self.peaks[pi];
                    if p >= pk.tag_start && p <= pk.tag_end {
                        let mut nt = *t;
                        if pk.strand == 0 {
                            nt.p -= pk.ref_pos;
                        } else {
                            nt.p = pk.ref_pos - nt.p;
                            nt.d = if nt.d == 0 { 1 } else { 0 };
                        }
                        out[pi].push(nt);
                    }
                    if p <= pk.tag_start {
                        break;
                    }
                }
            }
        }
        for v in out.iter_mut() {
            v.sort_by(cmp_tags);
        }
        out
    }

    /// ChrPeaks::stitchRegions (histone mode): join peaks whose centres are
    /// within `max_distance` into one region.
    fn stitch_regions(&mut self, max_distance: i32) -> PeakLibrary {
        let mut regions = PeakLibrary::new(PEAK_TABLE);
        for chr in self.chr_names() {
            let idx = self.chrs[&chr].0.clone();
            let n = idx.len() as i64;
            for k in 0..2u8 {
                let mut index: i64 = 0;
                while index < n {
                    let mut i = index;
                    let mut peak_limit = n;
                    if k == 1 {
                        i = n - index - 1;
                        peak_limit = i + i + 1;
                    }
                    if self.peaks[idx[i as usize]].strand != k {
                        index += 1;
                        continue;
                    }
                    let mut cur_start = self.peaks[idx[i as usize]].start;
                    let mut cur_end = self.peaks[idx[i as usize]].end;
                    let mut v = self.peaks[idx[i as usize]].v;
                    let mut last_added = i;
                    let mut indexj = i + 1;
                    while indexj < peak_limit {
                        let j = if k == 1 { i - (indexj - i) } else { indexj };
                        indexj += 1;
                        let pj = &self.peaks[idx[j as usize]];
                        if pj.strand != k {
                            continue;
                        }
                        let gap = pj.ref_pos - self.peaks[idx[last_added as usize]].ref_pos;
                        if gap < max_distance && gap > -max_distance {
                            if k == 1 {
                                cur_start = pj.start;
                            } else {
                                cur_end = pj.end;
                            }
                            v += pj.v;
                            last_added = j;
                        } else {
                            break;
                        }
                    }
                    let p = &mut self.peaks[idx[i as usize]];
                    p.start = cur_start;
                    p.end = cur_end;
                    p.focus_ratio = (cur_end - cur_start) as f32;
                    p.v = v;
                    regions.add(p.fresh());
                    index = if k == 1 {
                        n - last_added - 1
                    } else {
                        last_added
                    };
                    index += 1;
                }
            }
        }
        regions.sort_chr();
        regions
    }

    /// PeakLibrary::checkForOutOfBoundsCoordinates
    pub(crate) fn clamp_to_tags(&mut self, tags: &TagSet) {
        for p in self.peaks.iter_mut() {
            let Some(ci) = tags.lib.chr_index(&p.chr) else {
                continue;
            };
            let max_p = tags.lib.chrs[ci].appearent_size as i32;
            p.start = p.start.max(1).min(max_p);
            p.end = p.end.max(1).min(max_p);
        }
    }
}

pub(crate) struct Counts {
    pub(crate) values: Vec<f64>,
    /// Tag positions counted in each peak (COUNT_MODE_RATIO divides by it).
    pub(crate) positions: Vec<f64>,
    /// Peak indices in the order of HOMER's result table.
    pub(crate) order: Vec<usize>,
}

/// The regions TagLibrary::estimateContamination (homerTools decontaminate)
/// finds in the contaminant: `-region -size <size> -tagThreshold <min>`
/// style settings on separate strands, no clonal filter, no tbp limit.
pub(crate) fn contamination_peaks(tags: &mut TagSet, dir: &str, size: i32, min: f32) -> PeakLibrary {
    let mut pf = PeakFinder::new();
    pf.directory = dir.to_string();
    pf.region = true;
    pf.peak_size = size;
    pf.tag_thresh = min;
    pf.filter_mode = Filter::Thresh;
    pf.strand = STRAND_SEPARATE;
    pf.clonal_fold = 0.0;
    pf.tbp_auto = false;
    pf.maxtbp = 0.0;
    pf.maxtbp_input = 0.0;
    pf.find_peaks(tags, None)
}

/// A tag directory plus the settings HOMER applies each time it loads a
/// chromosome: the cap on tags per position and the shift towards the
/// fragment centre.
pub struct TagSet {
    pub lib: TagLibrary,
    pub maxtbp: f32,
    pub tag_adjust: i32,
    /// Total per chromosome as of its last load.
    chr_totals: Vec<f64>,
}

impl TagSet {
    pub fn open(dir: &str, rev: bool) -> io::Result<TagSet> {
        let mut lib = TagLibrary::open(dir)?;
        if rev {
            lib.reverse_strands();
        }
        let chr_totals = lib.chrs.iter().map(|c| c.total_tags).collect();
        Ok(TagSet {
            lib,
            maxtbp: 0.0,
            tag_adjust: 0,
            chr_totals,
        })
    }

    pub fn set_tag_adjust(&mut self, dist: i32) {
        self.tag_adjust = if dist == TAGADJUST_AUTO {
            self.lib.fragment_length_estimate / 2
        } else {
            dist
        };
    }

    /// ChrTags::loadTags: the chromosome's tags with the current settings
    /// applied.
    pub fn load(&mut self, ci: usize) -> Vec<Tag> {
        let src = &self.lib.chrs[ci];
        let mut c = ChrTags {
            name: String::new(),
            tags: src.tags.clone(),
            total_tags: src.total_tags,
            appearent_size: src.appearent_size,
            ..Default::default()
        };
        c.adjust(self.maxtbp, 0.0, self.tag_adjust);
        self.chr_totals[ci] = c.total_tags;
        c.tags
    }

    fn adjusted_total(&self) -> f64 {
        self.chr_totals.iter().sum()
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Style {
    Chipseq,
    Histone,
    Super,
    Dnase,
    Tss,
    Groseq,
    MethylC,
}

#[derive(Clone, Copy, PartialEq)]
enum Filter {
    Fdr,
    Poisson,
    Thresh,
}

struct PeakFinder {
    directory: String,
    cmd: String,
    peak_size: i32,
    local_size: i32,
    input_size: i32,
    tag_thresh: f32,
    min_tag_thresh: f32,
    min_dist: i32,
    total_tags: f64,
    tags_used_for_clustering: f64,
    maxtbp: f32,
    maxtbp_input: f32,
    tbp_auto: bool,
    tag_adjust: i32,
    strand: u8,
    region_sub_division: f64,
    gsize: i64,
    fdr: f64,
    fdr_thresh: f32,
    norm_total: f64,
    poisson: f64,
    poisson_input: f64,
    poisson_local: f64,
    poisson_thresh: f32,
    tbp: f32,
    tbp_input: f32,
    tpp: f32,
    num_super: i32,
    super_window: i32,
    super_slope: f64,
    typical_file: Option<String>,
    filter_mode: Filter,
    fdr_table: Vec<f64>,
    poisson_table: Vec<f64>,
    fdr_size: usize,
    tags_in_peaks: f64,
    extra_header: String,
    center: bool,
    nfr: bool,
    region: bool,
    style: Style,
    input_fold: f64,
    local_fold: f64,
    clonal_fold: f64,
    num_peaks: usize,
    num_filter_peaks: usize,
    input_peaks: i64,
    input_peaks_file: Option<String>,
    gro: crate::groseq::GroParams,
    gro_conf: f64,
    max_body_size: i32,
    mc_methylated: Option<bool>,
    mc_expected: f64,
    mc_threshold: f64,
    mc_min_c: i32,
    uniq_map_directory: Option<String>,
    real_gsize: i64,
    exclude_peaks_file: Option<String>,
    clonal_peaks: i64,
    local_peaks: i64,
    input_dir: Option<String>,
}

impl PeakFinder {
    fn new() -> PeakFinder {
        PeakFinder {
            directory: String::new(),
            cmd: String::new(),
            peak_size: 0,
            local_size: 10000,
            input_size: 0,
            tag_thresh: 0.0,
            min_tag_thresh: -1.0,
            min_dist: 0,
            total_tags: 0.0,
            tags_used_for_clustering: 0.0,
            maxtbp: 0.0,
            maxtbp_input: 0.0,
            tbp_auto: true,
            tag_adjust: 0,
            strand: STRAND_BOTH,
            region_sub_division: 4.0,
            gsize: DEFAULT_GSIZE,
            fdr: 0.001,
            fdr_thresh: 0.0,
            norm_total: 1e7,
            poisson: 0.0,
            poisson_input: 0.0001,
            poisson_local: 0.0001,
            poisson_thresh: 0.0,
            tbp: 0.0,
            tbp_input: 0.0,
            tpp: 0.0,
            num_super: 0,
            super_window: 10,
            super_slope: 1.0,
            typical_file: None,
            filter_mode: Filter::Fdr,
            fdr_table: Vec::new(),
            poisson_table: Vec::new(),
            fdr_size: FDR_SIZE,
            tags_in_peaks: 0.0,
            extra_header: String::new(),
            center: false,
            nfr: false,
            region: false,
            style: Style::Chipseq,
            input_fold: 4.0,
            local_fold: 4.0,
            clonal_fold: 2.0,
            num_peaks: 0,
            num_filter_peaks: 0,
            input_peaks: 0,
            input_peaks_file: None,
            gro: crate::groseq::GroParams {
                tss_size: 250,
                min_body_size: 1000,
                threshold: 0.0,
                fold_start: 4.0,
                fold_body: 4.0,
                end_fold: 10.0,
                pseudo: 2.0,
                level_method: false,
                frag_length: 150,
            },
            gro_conf: 0.00001,
            max_body_size: 10000,
            mc_methylated: None,
            mc_expected: -1234.0,
            mc_threshold: -10000.0,
            mc_min_c: 6,
            uniq_map_directory: None,
            real_gsize: 0,
            exclude_peaks_file: None,
            clonal_peaks: 0,
            local_peaks: 0,
            input_dir: None,
        }
    }

    fn add_header(&mut self, s: &str) {
        self.extra_header.push('\t');
        self.extra_header.push_str(s);
    }

    fn check_parameters(&mut self, tags: &mut TagSet, input: Option<&mut TagSet>) {
        let est = tags.lib.gsize_estimate;
        if est > 10 && est < self.gsize && self.gsize == DEFAULT_GSIZE {
            self.gsize = est;
            eprintln!("\t!!! Estimated genome size (from tag directory) is smaller than default");
            eprintln!(
                "\t    genome size.  Using estimate ({}) [to change specify -gsize]",
                self.gsize
            );
        }
        let mut tbp = tags.lib.total_tags / self.gsize as f64;
        if self.strand != STRAND_BOTH {
            tbp /= 2.0;
        }
        self.tbp = tbp as f32;
        tags.lib.tbp = self.tbp as f64;
        self.total_tags = tags.lib.total_tags;
        self.tag_adjust = tags.lib.fragment_length_estimate / 2;
        if let Some(input) = input {
            let mut t = input.lib.total_tags / self.gsize as f64;
            if self.strand != STRAND_BOTH {
                t /= 2.0;
            }
            self.tbp_input = t as f32;
            input.lib.tbp = self.tbp_input as f64;
        }
        if self.peak_size == 0 {
            self.peak_size = tags.lib.peak_size_estimate;
        }
        if self.min_dist == 0 {
            self.min_dist = (self.peak_size as f64 * 2.0).floor() as i32;
        }
        if self.tbp_auto {
            self.maxtbp = 1.0;
            self.maxtbp_input = 1.0;
            eprintln!("\tTotal Tags = {:.1}", self.total_tags);
            eprintln!("\tTags per bp = {:.6}", self.tbp);
            if self.tbp > 0.01 {
                self.maxtbp = (self.tbp as f64 / 0.01f32 as f64).floor() as f32;
            }
            if self.tbp_input > 0.01 {
                self.maxtbp_input = (self.tbp as f64 / 0.01f32 as f64).floor() as f32;
            }
            eprintln!("\tMax tags per bp set automatically to {:.1}", self.maxtbp);
        }
        tags.maxtbp = self.maxtbp;
        if self.strand == STRAND_SEPARATE {
            eprintln!("\tFinding tags on separate strands: doubling effective genome size");
        }
    }

    /// TagLibrary::findPutativePeaks: for every tag position the tags in the
    /// next `peak_size` bp; the best windows become peaks, each masking
    /// its neighbourhood.
    fn find_putative_peaks(&self, tags: &mut TagSet, min_dist: i32) -> PeakLibrary {
        let mut lib = PeakLibrary::new(10_000_000);
        let peak_size = self.peak_size;
        let strand = self.strand;
        let min_count = self.min_tag_thresh as f64;
        for ci in 0..tags.lib.chrs.len() {
            let t = tags.load(ci);
            let chr = tags.lib.chrs[ci].name.clone();
            let n = t.len();
            eprintln!(
                "\t\tFinding peaks on {} (minCount={:.1}), total tags positions = {}",
                chr, min_count, n
            );
            let mut min_dist = min_dist;
            let mut region = false;
            if min_dist < 0 {
                min_dist = -min_dist;
                region = true;
            }
            let max_end = if n > 0 { t[n - 1].p } else { 0 };
            let mut count_v = vec![0.0f64; n];
            let mut count_vp = vec![0.0f64; n];
            for i in 0..n {
                let p = t[i].p;
                let d = t[i].d;
                let mut v = t[i].v as f64;
                let mut vp = 0.0f64;
                for tj in &t[i + 1..] {
                    if tj.p - p > peak_size {
                        break;
                    }
                    if strand == STRAND_SEPARATE && d != tj.d {
                        continue;
                    }
                    v += tj.v as f64;
                    vp += tj.v as f64 * (tj.p - p) as f64;
                }
                count_v[i] = v;
                count_vp[i] = vp;
            }
            let mut centers = vec![0i32; n];
            for i in 0..n {
                if count_v[i] < 0.000001 {
                    count_v[i] = 1.0;
                }
                centers[i] = t[i].p + (count_vp[i] / count_v[i]).floor() as i32;
            }
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| {
                count_v[b]
                    .partial_cmp(&count_v[a])
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            let mut mask = vec![false; n];
            let half_size = peak_size / 2;
            let mut pid = 1;
            for &index in &order {
                let value = count_v[index];
                let center = centers[index];
                if value < min_count {
                    break;
                }
                let d = if strand == STRAND_BOTH { 0 } else { t[index].d };
                let was_masked = mask[index];
                if !was_masked {
                    let mut start = center - half_size;
                    let mut end = start + peak_size;
                    if start < 1 {
                        start = 1;
                    }
                    if end > max_end {
                        end = max_end;
                    }
                    lib.add(Peak {
                        name: format!("{}-{}", chr, pid),
                        chr: chr.clone(),
                        ref_pos: center,
                        start,
                        end,
                        tag_start: start,
                        tag_end: end,
                        strand: d,
                        v: value as f32,
                        focus_ratio: 0.0,
                        data: None,
                        uniq_map: -1,
                    });
                    pid += 1;
                }
                if !region || !was_masked {
                    for j in index..n {
                        if centers[j] - center < min_dist {
                            if strand == STRAND_BOTH || d == t[j].d {
                                mask[j] = true;
                            }
                        } else {
                            break;
                        }
                    }
                    for j in (0..index).rev() {
                        if center - centers[j] < min_dist {
                            if strand == STRAND_BOTH || d == t[j].d {
                                mask[j] = true;
                            }
                        } else {
                            break;
                        }
                    }
                }
            }
        }
        lib.sort_chr();
        lib
    }

    fn approx_fdr_table(&mut self) {
        let tbp = self.tags_used_for_clustering / self.gsize as f64;
        self.tbp = tbp as f32;
        let tbp = self.tbp as f64;
        let mut tpp = tbp * self.peak_size as f64;
        if self.strand != STRAND_BOTH {
            tpp = tbp * (self.peak_size as f64 / 2.0);
        }
        self.tpp = tpp as f32;
        let tpp = self.tpp as f64;
        eprintln!("\tExpected tags per peak = {:.6} (tbp = {:.6})", tpp, tbp);
        let mut num_tests = if self.region {
            2.0 * self.gsize as f64 / (self.peak_size as f64 / self.region_sub_division / 2.0)
        } else {
            2.0 * self.gsize as f64 / (self.min_dist as f64 / 2.0)
        };
        if self.strand == STRAND_SEPARATE {
            num_tests *= 2.0;
            eprintln!("\tFinding tags on separate strands: doubling effective genome size");
        }
        self.fdr_size = FDR_SIZE;
        self.fdr_table = vec![0.0; FDR_SIZE];
        self.poisson_table = vec![0.0; FDR_SIZE];
        let mut cum = 0.0f64;
        let mut min_index: i64 = -1;
        for i in (0..FDR_SIZE).rev() {
            cum += log_poisson(i as i32, tpp).exp();
            if num_tests * cum > self.fdr_thresh as f64 {
                if min_index < 0 {
                    self.fdr_size = i;
                    min_index = i as i64;
                }
                self.fdr_table[i] = num_tests * cum;
                self.poisson_table[i] = cum;
            }
            if cum < self.poisson {
                self.poisson_thresh = i as f32;
            }
        }
        if self.filter_mode == Filter::Poisson {
            eprintln!(
                "\tPoisson Threshold set at {} tags",
                self.poisson_thresh as i32
            );
        }
    }

    fn filter_peaks(&mut self, putative: &mut PeakLibrary) -> PeakLibrary {
        let size = self.fdr_size;
        let mut heights = vec![0.0f64; size.max(1)];
        let keys = putative.keys();
        for &k in &keys {
            let mut index = putative.peaks[k].v as i32 as i64;
            if index >= size as i64 {
                index = size as i64 - 1;
            }
            if index >= 0 {
                heights[index as usize] += 1.0;
            }
        }
        eprintln!("\t\tThreshold\tPeak Count\tExpected Peak Count\tFDR\tPoisson");
        for i in (0..size.saturating_sub(1)).rev() {
            heights[i] += heights[i + 1];
            let mut cfdr = 0.0;
            if heights[i] > 0.0 {
                cfdr = self.fdr_table[i] / heights[i];
            }
            if cfdr < self.fdr {
                self.fdr_thresh = i as f32;
            }
            if cfdr > self.fdr / 10000.0 {
                if cfdr > 1.0 {
                    cfdr = 1.0;
                }
                eprintln!(
                    "\t\t{}\t{:.3}\t{:.3}\t{}\t{}",
                    i,
                    heights[i],
                    self.fdr_table[i],
                    fmt_e(cfdr, 2),
                    fmt_e(self.poisson_table[i], 2)
                );
            }
        }
        if self.filter_mode == Filter::Fdr {
            self.poisson = self.poisson_table[self.fdr_thresh as usize];
            eprintln!(
                "\t{:.2}% FDR Threshold set at {:.1} (poisson pvalue ~ {})",
                100.0 * self.fdr,
                self.fdr_thresh,
                fmt_e(self.poisson, 2)
            );
        }
        let threshold = match self.filter_mode {
            Filter::Fdr => self.fdr_thresh as f64,
            Filter::Poisson => self.poisson_thresh as f64,
            Filter::Thresh => self.tag_thresh as f64,
        };
        let mut good = PeakLibrary::new(PEAK_TABLE);
        self.tags_in_peaks = 0.0;
        for &k in &keys {
            let p = &mut putative.peaks[k];
            if p.v as f64 >= threshold - 0.1 {
                self.tags_in_peaks += p.v as f64;
                let score = format!("{:.6}", p.v);
                p.add_data(&score);
                good.add(p.fresh());
            }
        }
        eprintln!("\t{} peaks passed threshold", good.len());
        good.sort_chr();
        good
    }

    /// PeakLibrary::getDifferentialPeaks (mode "diff"): keep peaks with
    /// enough signal over the control.
    fn differential(
        &self,
        peaks: &mut PeakLibrary,
        tags: &mut TagSet,
        input: &mut TagSet,
        write_columns: bool,
    ) -> PeakLibrary {
        differential_peaks(
            peaks,
            tags,
            input,
            self.input_fold,
            self.poisson_input,
            DiffMode::Diff,
            self.strand,
            write_columns,
        )
    }

    fn filter_local(&self, peaks: &mut PeakLibrary, tags: &mut TagSet) -> PeakLibrary {
        let half_peak = self.peak_size / 2;
        let half_local = self.local_size / 2;
        peaks.set_tag_size_ref_pos(NULL_OFFSET, -half_peak, half_peak);
        let exp = peaks.count_tags(tags, self.strand, None);
        peaks.set_tag_size_ref_pos(NULL_OFFSET, -half_local, half_local);
        let local = peaks.count_tags(tags, self.strand, None);
        let peak_length = self.peak_size as f64;
        let local_length = (self.local_size - self.peak_size) as f64;
        let adjust = peak_length / local_length;
        let pseudo = if tags.lib.tbp > 0.0 { 0.5 } else { 0.0 };
        let mut good = PeakLibrary::new(PEAK_TABLE);
        let keys = peaks.keys();
        for &k in &keys {
            let pt = exp.values[k];
            let mut lt = local.values[k] - pt;
            if lt < pseudo {
                lt = pseudo;
            }
            let lt_adjusted = lt * adjust;
            let fold = pt / lt_adjusted;
            let fold_good = self.local_fold <= 0.000001 || fold > self.local_fold;
            let pp = ilog_cumulative_poisson(pt as i32, lt_adjusted).exp();
            let poisson_good = self.poisson_local >= 1.0 || pp < self.poisson_local;
            if fold_good && poisson_good {
                let p = &mut peaks.peaks[k];
                let s = format!("{:.2}\t{}", fold, fmt_e(pp, 2));
                p.add_data(&s);
                good.add(p.fresh());
            }
        }
        if keys.is_empty() {
            eprintln!("\t!! Something is wrong - no peaks were checked!");
        } else {
            eprintln!(
                "\tLocal Background Filtering: {} of {} ({:.2}% passed)",
                good.len(),
                keys.len(),
                good.len() as f64 / keys.len() as f64 * 100.0
            );
        }
        good.sort_chr();
        good
    }

    fn filter_clonal(&self, peaks: &mut PeakLibrary, tags: &mut TagSet) -> PeakLibrary {
        let peak_size = self.peak_size;
        let half_peak = peak_size / 2;
        let current = tags.maxtbp;
        peaks.set_tag_size_ref_pos(NULL_OFFSET, -half_peak, half_peak);
        tags.maxtbp = 0.0;
        let exp = peaks.count_tags(tags, self.strand, None);
        tags.maxtbp = 1.0;
        let pos = peaks.count_tags(tags, self.strand, None);
        tags.maxtbp = current;
        let mut avg = tags.lib.average_tags_per_position;
        if avg < 1.0 {
            avg = 1.0;
        }
        let expected_size = (peak_size * 10).max(0) as usize;
        let mut expected = vec![0.0f64; expected_size];
        for i in 0..expected_size {
            expected[i] = match i {
                0 => 0.0,
                1 => 1.0,
                _ => expected[i - 1] + (peak_size as f64 - expected[i - 1]) / peak_size as f64,
            };
        }
        let mut good = PeakLibrary::new(PEAK_TABLE);
        let total_checked = exp.order.len();
        for &k in &exp.order {
            let pt = exp.values[k];
            let ct = pos.values[k];
            let mut index = (pt / avg) as i32 as i64;
            if index > expected_size as i64 - 1 {
                index = expected_size as i64 - 1;
            }
            let et = if index >= 0 {
                expected[index as usize]
            } else {
                0.0
            };
            let fold = et / ct;
            if ct > 0.0 && fold < self.clonal_fold {
                let p = &mut peaks.peaks[k];
                let s = format!("{:.2}", fold);
                p.add_data(&s);
                good.add(p.fresh());
            }
        }
        if total_checked == 0 {
            eprintln!("\t!! Something is wrong - no peaks were checked!");
        } else {
            eprintln!(
                "\tClonal filtering: {} of {} ({:.2}% passed)",
                good.len(),
                total_checked,
                good.len() as f64 / total_checked as f64 * 100.0
            );
        }
        good.sort_chr();
        good
    }

    /// PeakFinder::findPeaks
    fn find_peaks(&mut self, tags: &mut TagSet, mut input: Option<&mut TagSet>) -> PeakLibrary {
        if let Some(dir) = &self.uniq_map_directory {
            self.real_gsize = 0;
            if let Some((m, g)) = crate::uniqmap::stats(dir) {
                self.gsize = m;
                self.real_gsize = g;
            }
            self.gsize /= 2;
            self.real_gsize /= 2;
            eprintln!(
                "\tMappable genome size set to {} (out of {})",
                self.gsize, self.real_gsize
            );
        }
        self.check_parameters(tags, input.as_deref_mut());
        let mut cur_min_dist = self.min_dist;
        if !self.region {
            eprintln!(
                "\tFinding peaks of size {}, no closer than {}",
                self.peak_size, self.min_dist
            );
        } else {
            eprintln!(
                "\tInitially finding peaks of size {} bp for stitching into regions with {} bp stitching size)",
                self.peak_size, self.min_dist
            );
            cur_min_dist = (-(self.peak_size as f64 / self.region_sub_division)) as i32;
        }
        if self.min_tag_thresh < 0.0 {
            self.min_tag_thresh = (self.tbp as f64 * self.peak_size as f64 - 1.0) as f32;
        }
        let half_peak_size = (self.peak_size + 1) / 2;
        let mut filtered = if let Some(f) = self.input_peaks_file.clone() {
            eprintln!("\tUsing provided input peaks to find super enhancers with");
            PeakLibrary::read_file(&f)
        } else {
            let mut putative = self.find_putative_peaks(tags, cur_min_dist);
            self.tags_used_for_clustering = tags.adjusted_total();
            eprintln!(
                "\t\tTags Used for cluster (less clonal tags) = {:.1} / {:.1}",
                self.tags_used_for_clustering, self.total_tags
            );
            self.approx_fdr_table();
            self.add_header("findPeaks Score");
            let mut filtered = self.filter_peaks(&mut putative);
            self.num_filter_peaks = filtered.len();
            drop(putative);
            filtered.set_tag_size_ref_pos(NULL_OFFSET, -half_peak_size, half_peak_size);
            if let Some(input) = input.as_deref_mut() {
                if self.input_fold > 0.0 {
                    let before = filtered.len() as i64;
                    tags.maxtbp = 0.0;
                    input.maxtbp = 0.0;
                    if tags.lib.total_tags > input.lib.total_tags {
                        self.add_header("Total Tags (normalized to Control Experiment)");
                        self.add_header("Control Tags");
                    } else {
                        self.add_header("Total Tags");
                        self.add_header("Control Tags (normalized to IP Experiment)");
                    }
                    self.add_header("Fold Change vs Control");
                    self.add_header("p-value vs Control");
                    filtered = self.differential(&mut filtered, tags, input, !self.region);
                    self.input_peaks = before - filtered.len() as i64;
                }
            }
            if self.local_fold > 0.0 {
                let before = filtered.len() as i64;
                tags.maxtbp = 0.0;
                self.add_header("Fold Change vs Local");
                self.add_header("p-value vs Local");
                filtered = self.filter_local(&mut filtered, tags);
                self.local_peaks = before - filtered.len() as i64;
            }
            if self.region && self.style != Style::Super {
                eprintln!("\tStitching together putative peaks into regions");
                filtered = filtered.stitch_regions(self.min_dist);
                if let Some(input) = input.as_deref_mut() {
                    if self.input_fold > 0.0 {
                        eprintln!("\tChecking regions against input...");
                        let before = filtered.len() as i64;
                        tags.maxtbp = 0.0;
                        input.maxtbp = 0.0;
                        filtered.set_tag_size_fixed(0, 0);
                        filtered = self.differential(&mut filtered, tags, input, true);
                        self.input_peaks = before - filtered.len() as i64;
                    }
                }
            }
            if self.clonal_fold > 0.0 {
                let before = filtered.len() as i64;
                tags.maxtbp = 0.0;
                self.add_header("Clonal Fold Change");
                filtered = self.filter_clonal(&mut filtered, tags);
                self.clonal_peaks = before - filtered.len() as i64;
            }
            filtered
        };
        let exclude = self.exclude_peaks_file.clone().map(|f| {
            eprintln!("\tUsing provided excluded peaks to modify super enhancers");
            PeakLibrary::read_file(&f)
        });
        if self.style == Style::Super {
            eprintln!("\tStitching together putative peaks into regions");
            filtered = filtered.stitch_regions(self.min_dist);
        }
        tags.maxtbp = 0.0;
        filtered.set_tag_size_fixed(0, 0);
        let exp = filtered.count_tags(tags, self.strand, exclude.as_ref());
        let norm_factor = self.norm_total / tags.lib.total_tags;
        let mut in_peaks = 0.0f64;
        if let (Style::Super, Some(input)) = (self.style, input.as_deref_mut()) {
            let inp = filtered.count_tags(input, self.strand, exclude.as_ref());
            let input_norm = self.norm_total / input.lib.total_tags;
            for (i, p) in filtered.peaks.iter_mut().enumerate() {
                p.v = exp.values[i] as f32;
                in_peaks += p.v as f64;
                p.v = (p.v as f64 * norm_factor) as f32;
                p.v = (p.v as f64 - inp.values[i] * input_norm) as f32;
            }
        } else {
            // the sum runs in HOMER's coordinate order
            let mut order: Vec<usize> = filtered.keys();
            order.sort_by(|&a, &b| cmp_peaks(&filtered.peaks[a], &filtered.peaks[b]));
            for &i in &order {
                filtered.peaks[i].v = exp.values[i] as f32;
                in_peaks += filtered.peaks[i].v as f64;
            }
            let nf = norm_factor as f32;
            for p in filtered.peaks.iter_mut() {
                p.v *= nf;
            }
        }
        self.tags_in_peaks = in_peaks;
        self.num_peaks = filtered.len();
        eprintln!("\tTotal Peaks identified = {}", self.num_peaks);
        filtered
    }

    /// PeakFinder::printGroSeq
    fn gro_header(&self) -> String {
        let mut s = String::new();
        s.push_str("# HOMER Nascent RNA (GroSeq) transcripts\n# Transcript finding parameters:\n");
        let _ = writeln!(s, "# tag directory = {}\n#", self.directory);
        let _ = writeln!(s, "# total transcripts = {}", self.num_peaks);
        if self.strand == STRAND_BOTH {
            s.push_str("# transcripts found using tags on both strands\n");
        } else {
            s.push_str("# transcripts found separately for each strand\n");
        }
        let _ = writeln!(s, "# fragment length = {}", self.tag_adjust * 2);
        let _ = writeln!(s, "# Total tags = {:.1}", self.total_tags);
        if self.maxtbp > 0.0 {
            let _ = writeln!(s, "# maximum tags considered per bp = {:.1}", self.maxtbp);
        } else {
            s.push_str("# maximum tags considered per bp = no limit\n");
        }
        let _ = writeln!(s, "# TSS region size = {}", self.gro.tss_size);
        let _ = writeln!(
            s,
            "# minimum transcript body resolution = {}",
            self.gro.min_body_size
        );
        let _ = writeln!(
            s,
            "# maximum transcript body resolution = {}",
            self.max_body_size
        );
        let _ = writeln!(
            s,
            "# transcript body size tag threshold = {:.1}",
            self.tag_thresh
        );
        let _ = writeln!(
            s,
            "# transcript body size tag threshold confidence p-value = {:.8}",
            self.gro_conf
        );
        let _ = writeln!(
            s,
            "# initiation fold change threshold =  {:.3}",
            self.gro.fold_start
        );
        let _ = writeln!(
            s,
            "# transcript body fold change threshold =  {:.3}",
            self.gro.fold_body
        );
        let _ = writeln!(
            s,
            "# transcript termination fold change threshold =  {:.3}",
            self.gro.end_fold
        );
        if let Some(d) = &self.uniq_map_directory {
            let _ = writeln!(s, "#\n# uniqMapDirectory = {}", d);
        }
        let _ = writeln!(s, "#\n# cmd = {}", self.cmd);
        s.push_str("#\n# Column Headers:\n#PeakID\tchr\tstart\tend\tstrand\tInitial read depth\tlength (bp)\t");
        s.push_str(&self.extra_header);
        s.push('\n');
        s
    }

    /// PeakFinder::print: the header of a peak file.
    fn header(&self) -> String {
        let mut s = String::new();
        s.push_str("# HOMER Peaks\n# Peak finding parameters:\n");
        let _ = writeln!(s, "# tag directory = {}\n#", self.directory);
        if self.num_super != 0 {
            if self.num_super > 0 {
                let _ = writeln!(s, "# total super enhancers = {}", self.num_super);
            } else {
                let _ = writeln!(
                    s,
                    "# total typical(non-super) enhancers = {}",
                    -self.num_super
                );
            }
            let _ = writeln!(s, "# super enhancer stitching window = {}", self.min_dist);
            let _ = writeln!(
                s,
                "# super enhancer slope threshold = {:.2}",
                self.super_slope
            );
            let _ = writeln!(
                s,
                "# super enhancer slope moving window = {}\n#",
                self.super_window
            );
        }
        let _ = writeln!(s, "# total peaks = {}", self.num_peaks);
        let _ = writeln!(s, "# peak size = {}", self.peak_size);
        if self.strand == STRAND_BOTH {
            s.push_str("# peaks found using tags on both strands\n");
        } else {
            s.push_str("# peaks found separately for each strand\n");
        }
        let _ = writeln!(s, "# minimum distance between peaks = {}", self.min_dist);
        let _ = writeln!(s, "# fragment length = {}", self.tag_adjust * 2);
        let _ = writeln!(s, "# genome size = {}", self.gsize);
        let _ = writeln!(s, "# Total tags = {:.1}", self.total_tags);
        let _ = writeln!(s, "# Total tags in peaks = {:.1}", self.tags_in_peaks);
        let _ = writeln!(
            s,
            "# Approximate IP efficiency = {}%",
            c_float(self.tags_in_peaks / self.total_tags * 100.0, 2)
        );
        let _ = writeln!(s, "# tags per bp = {:.6}", self.tbp);
        let _ = writeln!(s, "# expected tags per peak = {:.3}", self.tpp);
        let _ = writeln!(s, "# maximum tags considered per bp = {:.1}", self.maxtbp);
        let _ = writeln!(
            s,
            "# effective number of tags used for normalization = {:.1}",
            self.norm_total
        );
        if self.region {
            s.push_str(
                "# Individual peaks have been stitched together into variable length regions\n",
            );
        }
        if self.center {
            s.push_str("# Peaks have been centered at maximum tag pile-up\n");
        }
        if self.nfr {
            s.push_str(
                "# Peaks/Regions have been centered on the most likely Nucleosome Free Region\n",
            );
        }
        match self.filter_mode {
            Filter::Fdr => {
                let _ = writeln!(s, "# FDR rate threshold = {:.9}", self.fdr);
                let _ = writeln!(
                    s,
                    "# FDR effective poisson threshold = {}",
                    fmt_e(self.poisson, 6)
                );
                let _ = writeln!(s, "# FDR tag threshold = {:.1}", self.fdr_thresh);
            }
            Filter::Poisson => {
                let _ = writeln!(
                    s,
                    "# Poisson p-value threshold = {}",
                    fmt_e(self.poisson, 6)
                );
                let _ = writeln!(s, "# Poisson tag threshold = {:.1}", self.poisson_thresh);
            }
            Filter::Thresh => {}
        }
        let _ = writeln!(s, "# number of putative peaks = {}", self.num_filter_peaks);
        if let Some(input) = &self.input_dir {
            if self.input_fold > 0.0 || self.poisson_input < 1.0 {
                let _ = writeln!(s, "#\n# input tag directory = {}", input);
                if self.input_fold > 0.0 {
                    let _ = writeln!(s, "# Fold over input required = {:.2}", self.input_fold);
                }
                if self.poisson_input < 1.0 {
                    let _ = writeln!(
                        s,
                        "# Poisson p-value over input required = {}",
                        fmt_e(self.poisson_input, 2)
                    );
                }
                let _ = writeln!(
                    s,
                    "# Putative peaks filtered by input = {}",
                    self.input_peaks
                );
            }
        }
        if self.local_fold > 0.0 || self.poisson_local < 1.0 {
            let _ = writeln!(
                s,
                "#\n# size of region used for local filtering = {}",
                self.local_size
            );
            if self.local_fold > 0.0 {
                let _ = writeln!(
                    s,
                    "# Fold over local region required = {:.2}",
                    self.local_fold
                );
            }
            if self.poisson_local < 1.0 {
                let _ = writeln!(
                    s,
                    "# Poisson p-value over local region required = {}",
                    fmt_e(self.poisson_local, 2)
                );
            }
            let _ = writeln!(
                s,
                "# Putative peaks filtered by local signal = {}",
                self.local_peaks
            );
        }
        if self.clonal_fold > 0.0 {
            let _ = writeln!(
                s,
                "#\n# Maximum fold under expected unique positions for tags = {:.2}",
                self.clonal_fold
            );
            let _ = writeln!(
                s,
                "# Putative peaks filtered for being too clonal = {}",
                self.clonal_peaks
            );
        }
        if let Some(d) = &self.uniq_map_directory {
            let _ = writeln!(s, "#\n# uniqMapDirectory = {}", d);
        }
        let _ = writeln!(s, "#\n# cmd = {}", self.cmd);
        s.push_str("#\n# Column Headers:\n#PeakID\tchr\tstart\tend\tstrand");
        s.push_str(if self.style == Style::MethylC {
            "\tAvg. mC%"
        } else {
            "\tNormalized Tag Count"
        });
        if self.num_super != 0 {
            s.push_str("\tsuperEnhancer slope");
        } else if self.style == Style::MethylC {
            s.push_str("\ttotal cytosines");
        } else if self.region {
            s.push_str("\tregion size");
        } else if self.center {
            s.push_str("\tfocus ratio");
        } else {
            s.push_str("\tNot used");
        }
        s.push_str(&self.extra_header);
        s.push('\n');
        s
    }
}

/// Peak::getCoverageTags: fragment coverage around a peak as a step
/// function (position, running depth).
fn coverage_tags(tags: &[Tag], frag_length: i32, strand_info: u8) -> Vec<Tag> {
    let mut cov: Vec<Tag> = Vec::with_capacity(tags.len() * 2);
    for t in tags {
        if (strand_info == STRAND_SEPARATE || strand_info == 0) && t.d == 1 {
            continue;
        }
        if strand_info == 1 && t.d == 0 {
            continue;
        }
        let mut a = Tag {
            p: t.p,
            len: t.len,
            v: t.v,
            d: 0,
        };
        let mut b = Tag {
            p: 0,
            len: t.len,
            v: 0.0,
            d: 0,
        };
        if t.d == 0 {
            b.p = t.p + frag_length;
            b.v = -t.v;
        } else {
            b.p = t.p - frag_length;
            a.v = -t.v;
            b.v = t.v;
        }
        cov.push(a);
        cov.push(b);
    }
    if cov.is_empty() {
        return cov;
    }
    cov.sort_by(cmp_tags);
    let mut last = 0usize;
    for i in 1..cov.len() {
        if cov[i].p == cov[last].p {
            cov[last].v += cov[i].v;
        } else {
            last += 1;
            if last != i {
                cov[last] = cov[i];
            }
        }
    }
    cov.truncate(last + 1);
    let mut total = 0.0f32;
    for c in cov.iter_mut() {
        total += c.v;
        c.v = total;
    }
    cov
}

/// Peak::centerPeak: move the peak to the highest point of the fragment
/// pile-up and record how focused the tags are around it.
pub(crate) fn center_peak(p: &mut Peak, tags: &[Tag], frag_length: i32, strand_info: u8) {
    let cov = coverage_tags(tags, frag_length, strand_info);
    if cov.is_empty() {
        p.focus_ratio = 0.0;
        return;
    }
    let mut center_sum = 0.0f32;
    let mut center_n = 0.0f32;
    let mut max = 0.0f32;
    for i in 0..cov.len() {
        if cov[i].v > max {
            let mut diff = 1;
            let mut pos = cov[i].p;
            if i < cov.len() - 1 {
                diff = cov[i + 1].p - cov[i].p;
                pos += diff / 2;
            }
            max = cov[i].v;
            center_sum = diff.wrapping_mul(pos) as f32;
            center_n = diff as f32;
        }
    }
    let mut offset = 0;
    if center_n != 0.0 {
        offset = (center_sum as f64 / center_n as f64) as i32;
        if p.strand == 0 {
            p.ref_pos += offset;
        } else {
            p.ref_pos -= offset;
        }
        let half = ((p.end - p.start) as f64 / 2.0) as i32;
        p.start = p.ref_pos - half;
        p.end = p.ref_pos + half;
    }
    let mut total = 1.0f64;
    let mut good = 0.0f64;
    for t in tags {
        if t.d == 0 {
            if t.p - PEAKRATIO_TOLERANCE_BP < offset {
                good += t.v as f64;
            }
        } else if t.p + PEAKRATIO_TOLERANCE_BP > offset {
            good += t.v as f64;
        }
        total += t.v as f64;
    }
    p.focus_ratio = (good / total) as f32;
}

/// Peak::centerNFR: move the peak to the position that looks most like a
/// nucleosome-free gap flanked by two nucleosomes.
fn center_nfr(
    p: &mut Peak,
    tags: &[Tag],
    frag_length: i32,
    strand_info: u8,
    nfr_size: i32,
    nuc_size: i32,
) {
    let cov_tags = coverage_tags(tags, frag_length, strand_info);
    if cov_tags.is_empty() {
        p.focus_ratio = 0.0;
        return;
    }
    let n = cov_tags.len();
    let nfr_half = nfr_size / 2;
    let cov_offset = -(nuc_size + nfr_half) + cov_tags[0].p;
    let cov_end = cov_tags[n - 1].p - cov_offset + (nuc_size + nfr_half);
    let mut cov = vec![0.0f64; (cov_end + 1).max(0) as usize];
    let mut index = 0usize;
    for i in 0..=cov_end {
        let pos = i + cov_offset;
        if index > n - 1 {
            continue;
        }
        if pos < cov_tags[0].p {
            cov[i as usize] = 0.0;
        } else if index + 1 < n && pos < cov_tags[index + 1].p {
            cov[i as usize] = cov_tags[index].v as f64;
        } else {
            index += 1;
            if index <= n - 1 {
                cov[i as usize] = cov_tags[index].v as f64;
            }
        }
    }
    let at = |i: i32| -> f64 {
        if i >= 0 && (i as usize) < cov.len() {
            cov[i as usize]
        } else {
            0.0
        }
    };
    let (mut nuc1, mut nuc2, mut nfr) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..nuc_size {
        nuc1 += at(i);
    }
    for i in nuc_size..nuc_size + nfr_size {
        nfr += at(i);
    }
    for i in nuc_size + nfr_size..2 * nuc_size + nfr_size {
        nuc2 += at(i);
    }
    let (mut center_sum, mut center_n, mut max) = (0.0f64, 0.0f64, -1e10f64);
    for i in nuc_size + nfr_half..cov_end - (nuc_size + nfr_half) {
        nuc1 -= at(i - nuc_size - nfr_half);
        nuc1 += at(i - nfr_half);
        nuc2 -= at(i + nfr_half);
        nuc2 += at(i + nuc_size + nfr_half);
        nfr -= at(i - nfr_half);
        nfr += at(i + nfr_half);
        let ss = (nuc1 + nuc2) / (2.0 * nuc_size as f64) - nfr / nfr_size as f64;
        if ss >= max {
            let pos = i + cov_offset;
            if max < ss {
                max = ss;
                center_sum = pos as f64;
                center_n = 1.0;
            } else {
                center_sum += pos as f64;
                center_n += 1.0;
            }
        }
    }
    p.focus_ratio = max as f32;
    if center_n >= 0.5 {
        let offset = (center_sum / center_n) as i32;
        if p.strand == 0 {
            p.ref_pos += offset;
        } else {
            p.ref_pos -= offset;
        }
        let half = ((p.end - p.start) as f64 / 2.0) as i32;
        p.start = p.ref_pos - half;
        p.end = p.ref_pos + half;
    }
}

/// PeakLibrary::getSuperEnhancers: rank regions by signal and cut where the
/// curve's slope falls below the threshold. Returns (super, typical).
fn super_enhancers(
    lib: &mut PeakLibrary,
    slope_thresh: f64,
    window: i32,
) -> (PeakLibrary, PeakLibrary) {
    let mut supers = PeakLibrary::new(PEAK_TABLE);
    let mut typical = PeakLibrary::new(PEAK_TABLE);
    let total = lib.len() as i64;
    if total < 1 {
        eprintln!("!!Warning: zero peaks to find superenhancers from...");
        return (supers, typical);
    }
    let half = (window / 2) as i64;
    let keys = lib.print_order();
    let step = window as f64 / total as f64;
    let max = lib.peaks[keys[0]].v as f64;
    let mut num_super: i64 = -1;
    for i in 0..total {
        if i < half || i >= total - half {
            if num_super == -1 {
                supers.add(lib.peaks[keys[i as usize]].fresh());
            } else {
                typical.add(lib.peaks[keys[i as usize]].fresh());
            }
            continue;
        }
        let v1 = lib.peaks[keys[(i - half) as usize]].v;
        let v2 = lib.peaks[keys[(i + half) as usize]].v;
        let slope = (v1 - v2) as f64 / max / step;
        if slope < slope_thresh && num_super == -1 {
            num_super = i;
        }
        lib.peaks[keys[i as usize]].focus_ratio = slope as f32;
        if num_super == -1 {
            supers.add(lib.peaks[keys[i as usize]].fresh());
        } else {
            typical.add(lib.peaks[keys[i as usize]].fresh());
        }
        if i == total - half - 1 {
            // the last half-window has no slope of its own
            for j in i + 1..total {
                lib.peaks[keys[j as usize]].focus_ratio = slope as f32;
            }
        }
    }
    if num_super == -1 {
        num_super = supers.len() as i64;
    }
    eprintln!("\t{} super enhancers found (of {} total)", num_super, total);
    (supers, typical)
}

fn usage() -> ! {
    eprintln!(
        "
\tUsage: homer-rs findPeaks <tag directory> [options]

\tFinds peaks in a tag directory. The peak list goes to stdout unless -o is given.

\tOptions:
\t\t-o <filename|auto>   output file (auto: peaks.txt / regions.txt / ... in the tag directory)
\t\t-style <factor|histone|super|superhistone|atac|dnase|tss|clip|damid>   (default: factor-like, not centred)
\t\t-i <input tag directory>   control experiment
\t\t-size <#>            peak size (default: estimated)
\t\t-minDist <#>         minimum distance between peaks (default: 2x size)
\t\t-gsize <#>           effective genome size (default: 2e9)
\t\t-fragLength <#|auto> / -inputFragLength <#|auto>
\t\t-tbp <#> / -inputtbp <#>   maximum tags per position (default: auto)
\t\t-strand <both|separate>
\t\t-norm <#>            tag count to normalise to (default: 10000000)
\t\t-region, -regionRes <#>, -center, -nfr, -rev
\t\t-fdr <#>, -poisson <#>, -tagThreshold <#>, -ntagThreshold <#>, -minTagThreshold <#>
\t\t-F <#>, -P <#>       fold and p-value over input (default: 4.0, 0.0001)
\t\t-L <#>, -LP <#>      fold and p-value over local region (default: 4.0, 0.0001)
\t\t-C <#>               clonal fold threshold (default: 2.0)
\t\t-inputSize <#>, -localSize <#>
\t\t-superSlope <#>, -superWindow <#>, -typical <file>

"
    );
    std::process::exit(1);
}

/// `homer-rs findPeaks ...`
pub fn find_peaks_cmd(args: &[String]) {
    if args.is_empty() || args[0].starts_with('-') {
        if !args.is_empty() {
            eprintln!("!!! First argument needs to be a <tag directory>");
        }
        usage();
    }
    let mut pf = PeakFinder::new();
    pf.cmd = format!("findPeaks {}", args.join(" "));
    pf.directory = args[0].clone();
    let directory = args[0].clone();
    let mut input_directory: Option<String> = None;
    let mut output: Option<String> = None;
    let mut fragment_length = TAGADJUST_AUTO;
    let mut fragment_length_input = TAGADJUST_AUTO;
    let mut maxtbp = -1.0f64;
    let mut maxtbp_input = -1.0f64;
    let mut center = false;
    let mut nfr = false;
    let mut super_flag = false;
    let mut rev = false;
    let mut normalize_thresh = false;
    let mut gtf_file: Option<String> = None;
    let mut i = 1;
    let val = |i: &mut usize| -> &str {
        *i += 1;
        args.get(*i).map(|s| s.as_str()).unwrap_or_else(|| usage())
    };
    let fl = |s: &str, default: f64| scan_float(s).unwrap_or(default);
    let int = |s: &str, default: i32| scan_int(s).map(|v| v as i32).unwrap_or(default);
    while i < args.len() {
        let a = args[i].as_str();
        if !a.starts_with('-') {
            i += 1;
            continue;
        }
        match a {
            "-i" => input_directory = Some(val(&mut i).to_string()),
            "-uniqmap" => pf.uniq_map_directory = Some(val(&mut i).to_string()),
            "-expectmC" => pf.mc_expected = fl(val(&mut i), pf.mc_expected),
            "-mCthresh" => pf.mc_threshold = fl(val(&mut i), pf.mc_threshold),
            "-minNumC" => pf.mc_min_c = int(val(&mut i), pf.mc_min_c),
            "-methylC" => pf.mc_methylated = Some(true),
            "-mC" | "-unmethylC" => {
                if pf.mc_methylated.is_none() {
                    pf.mc_methylated = Some(false);
                }
            }
            "-gtf" => gtf_file = Some(val(&mut i).to_string()),
            "-confPvalue" => pf.gro_conf = fl(val(&mut i), pf.gro_conf),
            "-tsrSize" | "-tssSize" => pf.gro.tss_size = int(val(&mut i), pf.gro.tss_size),
            "-minBodySize" => pf.gro.min_body_size = int(val(&mut i), pf.gro.min_body_size),
            "-maxBodySize" => pf.max_body_size = int(val(&mut i), pf.max_body_size),
            "-pseudoCount" => pf.gro.pseudo = fl(val(&mut i), pf.gro.pseudo),
            "-endFold" => pf.gro.end_fold = fl(val(&mut i), 10.0),
            "-tsrFold" | "-tssFold" => pf.gro.fold_start = fl(val(&mut i), 3.0),
            "-bodyFold" => pf.gro.fold_body = fl(val(&mut i), 3.0),
            "-method" => match val(&mut i) {
                "fold" => pf.gro.level_method = false,
                "level" => pf.gro.level_method = true,
                other => {
                    eprintln!("Didn't recognize -method {} !!!", other);
                    usage();
                }
            },
            "-inputPeaks" => pf.input_peaks_file = Some(val(&mut i).to_string()),
            "-excludePeaks" => pf.exclude_peaks_file = Some(val(&mut i).to_string()),
            "-o" => output = Some(val(&mut i).to_string()),
            "-fragLength" | "-len" => {
                let v = val(&mut i);
                fragment_length = if v == "auto" {
                    TAGADJUST_AUTO
                } else {
                    int(v, fragment_length)
                };
            }
            "-inputFragLength" => {
                let v = val(&mut i);
                fragment_length_input = if v == "auto" {
                    TAGADJUST_AUTO
                } else {
                    int(v, fragment_length_input)
                };
            }
            "-rev" => rev = true,
            "-center" => {
                center = true;
                pf.center = true;
            }
            "-nfr" => {
                nfr = true;
                pf.nfr = true;
            }
            "-region" => {
                pf.region = true;
                center = false;
                pf.center = false;
            }
            "-regionRes" => pf.region_sub_division = fl(val(&mut i), pf.region_sub_division),
            "-gsize" => {
                eprintln!(
                    "\tReminder, this recently changed: put actualy genome size, not 2x like before..."
                );
                pf.gsize = fl(val(&mut i), 0.0) as i64;
            }
            "-size" => pf.peak_size = int(val(&mut i), 0),
            "-superWindow" => pf.super_window = int(val(&mut i), pf.super_window),
            "-superSlope" => pf.super_slope = fl(val(&mut i), pf.super_slope),
            "-typical" => pf.typical_file = Some(val(&mut i).to_string()),
            "-norm" => pf.norm_total = fl(val(&mut i), pf.norm_total),
            "-minDist" => {
                let mut d = int(val(&mut i), 0);
                if d < 1 {
                    eprintln!(
                        "!!! -minDist set to a value less than 1 - must be 1 or greater.  Using default..."
                    );
                    d = 0;
                }
                pf.min_dist = d;
            }
            "-tbp" => maxtbp = fl(val(&mut i), maxtbp),
            "-inputtbp" => maxtbp_input = fl(val(&mut i), maxtbp_input),
            "-style" => match val(&mut i) {
                "factor" => {
                    pf.style = Style::Chipseq;
                    center = true;
                    pf.center = true;
                }
                "clip" => {
                    pf.style = Style::Chipseq;
                    center = true;
                    pf.center = true;
                    pf.strand = STRAND_SEPARATE;
                }
                "super" => {
                    pf.style = Style::Super;
                    pf.region = true;
                    pf.min_dist = 12500;
                    super_flag = true;
                    pf.filter_mode = Filter::Fdr;
                }
                "superhistone" => {
                    pf.region = true;
                    pf.peak_size = 500;
                    pf.poisson = 0.001;
                    pf.filter_mode = Filter::Poisson;
                    pf.local_fold = 0.0;
                    pf.style = Style::Super;
                    pf.min_dist = 25000;
                    super_flag = true;
                }
                "atac" => {
                    pf.style = Style::Histone;
                    pf.region = true;
                    pf.local_fold = 2.0;
                    pf.region_sub_division = 8.0;
                    pf.peak_size = 50;
                    pf.min_dist = 50;
                    pf.poisson = 0.001;
                    pf.filter_mode = Filter::Poisson;
                }
                "histone" => {
                    pf.style = Style::Histone;
                    pf.region = true;
                    pf.local_fold = 0.0;
                    pf.peak_size = 500;
                    pf.min_dist = 1000;
                    pf.poisson = 0.001;
                    pf.filter_mode = Filter::Poisson;
                }
                "damid" => {
                    pf.style = Style::Histone;
                    pf.region = true;
                    pf.peak_size = 2500;
                    pf.min_dist = 2500;
                    maxtbp = 0.0;
                    maxtbp_input = 0.0;
                    pf.poisson = 0.001;
                    fragment_length = 1;
                    fragment_length_input = 1;
                    pf.clonal_fold = 0.0;
                    pf.input_fold = 2.0;
                    pf.tag_thresh = 50.0;
                    pf.min_tag_thresh = 50.0;
                    pf.filter_mode = Filter::Thresh;
                    normalize_thresh = true;
                }
                "dnase" => {
                    pf.style = Style::Dnase;
                    center = false;
                    pf.center = false;
                    pf.peak_size = 150;
                    fragment_length = 1;
                    fragment_length_input = 1;
                }
                "mC" => {
                    pf.style = Style::MethylC;
                    if pf.mc_methylated.is_none() {
                        pf.mc_methylated = Some(false);
                    }
                    fragment_length = 1;
                    fragment_length_input = 1;
                    maxtbp = 0.0;
                    maxtbp_input = 0.0;
                    pf.peak_size = 500;
                    pf.clonal_fold = 0.0;
                }
                "groseq" => {
                    pf.style = Style::Groseq;
                    pf.strand = STRAND_SEPARATE;
                    pf.tag_thresh = 25.0;
                    pf.min_tag_thresh = 25.0;
                    pf.region = true;
                    pf.clonal_fold = 0.0;
                    eprintln!("\tWill find transcripts from GR0-Seq data");
                    pf.filter_mode = Filter::Poisson;
                }
                "tsr" | "tss" => {
                    pf.style = Style::Tss;
                    center = true;
                    pf.center = true;
                    pf.peak_size = 150;
                    pf.strand = STRAND_SEPARATE;
                    fragment_length = 1;
                    fragment_length_input = 1;
                    maxtbp = 0.0;
                    maxtbp_input = 0.0;
                    pf.clonal_fold = 0.0;
                    pf.local_fold = 2.0;
                    pf.input_fold = 2.0;
                }
                other => {
                    eprintln!("-style {} is not supported !!!", other);
                    usage();
                }
            },
            "-strand" => match val(&mut i) {
                "separate" => pf.strand = STRAND_SEPARATE,
                _ => pf.strand = STRAND_BOTH,
            },
            "-fdr" => {
                pf.fdr = fl(val(&mut i), 0.001);
                pf.filter_mode = Filter::Fdr;
            }
            "-poisson" => {
                pf.poisson = fl(val(&mut i), 0.001);
                pf.filter_mode = Filter::Poisson;
            }
            "-tagThreshold" | "-minReadDepth" => {
                pf.tag_thresh = fl(val(&mut i), 0.0) as f32;
                pf.min_tag_thresh = pf.tag_thresh;
                pf.filter_mode = Filter::Thresh;
            }
            "-minTagThreshold" => pf.min_tag_thresh = fl(val(&mut i), 0.0) as f32,
            "-ntagThreshold" => {
                pf.tag_thresh = fl(val(&mut i), 0.0) as f32;
                pf.min_tag_thresh = pf.tag_thresh;
                pf.filter_mode = Filter::Thresh;
                normalize_thresh = true;
            }
            "-P" => pf.poisson_input = fl(val(&mut i), 1.0),
            "-F" => pf.input_fold = fl(val(&mut i), 4.0),
            "-L" => pf.local_fold = fl(val(&mut i), 4.0),
            "-LP" => pf.poisson_local = fl(val(&mut i), 1.0),
            "-C" => pf.clonal_fold = fl(val(&mut i), 4.0),
            "-inputSize" => pf.input_size = int(val(&mut i), 0),
            "-localSize" => pf.local_size = int(val(&mut i), 0),
            _ => usage(),
        }
        i += 1;
    }
    let _ = pf.input_size;
    if maxtbp >= -0.1 || maxtbp_input >= -0.1 {
        pf.tbp_auto = false;
        let (mut a, mut b) = (maxtbp, maxtbp_input);
        if a < 0.0 {
            a = b;
        }
        if b < 0.0 {
            b = a;
        }
        pf.maxtbp = a as f32;
        pf.maxtbp_input = b as f32;
    }
    if output.as_deref() == Some("auto") {
        let file = match pf.style {
            Style::Histone | Style::MethylC => "regions.txt",
            Style::Super => "superEnhancers.txt",
            Style::Tss => "tsr.txt",
            Style::Groseq => {
                if gtf_file.is_none() {
                    gtf_file = Some(format!("{}/transcripts.gtf", directory));
                }
                "transcripts.txt"
            }
            _ => "peaks.txt",
        };
        output = Some(format!("{}/{}", directory, file));
    }
    let die = |e: io::Error| -> ! {
        eprintln!("!!! {} !!!", e);
        std::process::exit(1);
    };
    let mut tags = TagSet::open(&directory, rev).unwrap_or_else(|e| die(e));
    if normalize_thresh {
        pf.tag_thresh = (pf.tag_thresh as f64 * (tags.lib.total_tags / pf.norm_total)) as f32;
        pf.min_tag_thresh = pf.tag_thresh;
    }
    let tag_adjust = if fragment_length == TAGADJUST_AUTO {
        TAGADJUST_AUTO
    } else {
        tags.lib.fragment_length_estimate = fragment_length;
        (fragment_length as f64 / 2.0).floor() as i32
    };
    tags.set_tag_adjust(tag_adjust);
    let mut input = input_directory.as_ref().map(|d| {
        let mut t = TagSet::open(d, rev).unwrap_or_else(|e| die(e));
        let adj = if fragment_length_input == TAGADJUST_AUTO {
            TAGADJUST_AUTO
        } else {
            t.lib.fragment_length_estimate = fragment_length_input;
            (fragment_length_input as f64 / 2.0).floor() as i32
        };
        t.set_tag_adjust(adj);
        t
    });
    pf.input_dir = input_directory.clone();
    eprintln!("\tFragment Length = {}", tags.lib.fragment_length_estimate);
    let mut out: Box<dyn Write> = match &output {
        Some(f) => Box::new(io::BufWriter::new(std::fs::File::create(f).unwrap_or_else(
            |_| {
                eprintln!("Could not open {} for writing!!!", f);
                std::process::exit(1);
            },
        ))),
        None => Box::new(io::BufWriter::new(io::stdout())),
    };
    if pf.style == Style::Groseq {
        tags.set_tag_adjust(0);
        tags.maxtbp = 0.0;
        tags.lib.fragment_length_estimate = if fragment_length != TAGADJUST_AUTO {
            fragment_length
        } else {
            150
        };
        eprintln!("\tGRO-Seq Transcript Analysis (new version June 2012)...");
        if pf.tag_thresh < 1.0 {
            pf.tag_thresh = gro_seq_threshold(pf.gro.fold_body, pf.gro_conf) as f32;
        }
        pf.gro.threshold = pf.tag_thresh as f64;
        pf.gro.frag_length = tags.lib.fragment_length_estimate;
        let mut order: Vec<usize> = (0..tags.lib.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&tags.lib.chrs[a].name, &tags.lib.chrs[b].name));
        let mut peaks = PeakLibrary::new(PEAK_TABLE);
        let mut gro_scratch: [Vec<f32>; 2] = [Vec::new(), Vec::new()];
        for ci in order {
            let name = tags.lib.chrs[ci].name.clone();
            let loaded = tags.load(ci);
            let umc = pf
                .uniq_map_directory
                .as_ref()
                .map(|d| crate::uniqmap::UniqMap::load(d, &name));
            let strands: &[u8] = if pf.strand == STRAND_SEPARATE {
                &[0, 1]
            } else {
                &[pf.strand]
            };
            let results: Vec<PeakLibrary> = strands
                .par_iter()
                .zip(gro_scratch.par_iter_mut())
                .map(|(&st, buf)| {
                    crate::groseq::find_transcripts(&name, &loaded, umc.as_ref(), st, &pf.gro, buf)
                })
                .collect();
            for found in results {
                for k in found.keys() {
                    peaks.add(found.peaks[k].fresh());
                }
                peaks.sort_chr();
            }
        }
        pf.tag_adjust = tags.lib.fragment_length_estimate / 2;
        pf.total_tags = tags.lib.total_tags;
        pf.num_peaks = peaks.len();
        eprintln!("\t{} total transcripts discovered", pf.num_peaks);
        peaks.clamp_to_tags(&tags);
        if let Some(g) = &gtf_file {
            match std::fs::File::create(g) {
                Ok(f) => {
                    let mut w = io::BufWriter::new(f);
                    let _ = peaks.print_gtf(&mut w);
                }
                Err(_) => eprintln!("!!! Couldn't open {} for writing the GTF file...!!!!", g),
            }
        }
        out.write_all(pf.gro_header().as_bytes())
            .unwrap_or_else(|e| die(e));
        peaks.print(&mut out).unwrap_or_else(|e| die(e));
        out.flush().unwrap_or_else(|e| die(e));
        return;
    }
    if pf.style == Style::MethylC {
        let methylated = pf.mc_methylated.unwrap_or(false);
        if pf.mc_expected < -1233.0 {
            pf.mc_expected = tags.lib.total_tags / tags.lib.total_positions as f64;
        }
        eprintln!("\tAverage(or expected) mC = {:.2}%", pf.mc_expected * 100.0);
        eprintln!("\tMinimum size of peaks = {}", pf.peak_size);
        if pf.mc_threshold < -1000.0 {
            pf.mc_threshold = if methylated {
                pf.mc_expected + (1.0 - pf.mc_expected) * 1.0 / 2.0
            } else {
                pf.mc_expected / 2.0
            };
            eprintln!("\tmC% threshold automatically set:");
        }
        eprintln!("\tmC% threshold = {:.2}%", pf.mc_threshold * 100.0);
        eprintln!("\tMinimum number of cytosines per peak = {}", pf.mc_min_c);
        eprintln!(
            "\tWill find {}methylated regions...\n",
            if methylated { "" } else { "un" }
        );
        tags.maxtbp = 0.0;
        if let Some(inp) = input.as_mut() {
            inp.maxtbp = 0.0;
        }
        let mut order: Vec<usize> = (0..tags.lib.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&tags.lib.chrs[a].name, &tags.lib.chrs[b].name));
        let mut peaks = PeakLibrary::new(PEAK_TABLE);
        let mut seen: HashMap<String, i32> = HashMap::new();
        for ci in order {
            let name = tags.lib.chrs[ci].name.clone();
            let inp = match input.as_mut() {
                Some(inp) => match inp.lib.chr_index(&name) {
                    Some(ii) => Some(inp.load(ii)),
                    None => continue,
                },
                None => None,
            };
            let loaded = tags.load(ci);
            for r in crate::methylc::find_regions(
                &name,
                &loaded,
                inp.as_deref(),
                pf.peak_size,
                methylated,
                pf.mc_threshold,
                pf.mc_min_c,
            ) {
                let mut id = format!("{}:{}-{}", name, r.start, r.end);
                let n = seen.entry(id.clone()).or_insert(0);
                *n += 1;
                if *n > 1 {
                    id = format!("{}--{}", id, n);
                }
                peaks.add(Peak {
                    name: id,
                    chr: name.clone(),
                    ref_pos: (r.start + r.end) / 2,
                    start: r.start,
                    end: r.end,
                    tag_start: r.start,
                    tag_end: r.end,
                    strand: 0,
                    v: r.stat as f32,
                    focus_ratio: r.n as f32,
                    data: None,
                    uniq_map: 0,
                });
            }
        }
        peaks.sort_chr();
        eprintln!("\n\tTotal Regions = {}\n", peaks.len());
        pf.num_peaks = peaks.len();
        peaks.clamp_to_tags(&tags);
        out.write_all(pf.header().as_bytes())
            .unwrap_or_else(|e| die(e));
        peaks.print(&mut out).unwrap_or_else(|e| die(e));
        out.flush().unwrap_or_else(|e| die(e));
        return;
    }
    let mut peaks = pf.find_peaks(&mut tags, input.as_mut());
    let strand = pf.strand;
    if center || nfr || pf.style == Style::Tss {
        let frag = tags.lib.fragment_length_estimate;
        tags.set_tag_adjust(0);
        if center {
            eprintln!(
                "\tCentering peaks of size {} using a fragment length of {}",
                pf.peak_size, frag
            );
            let half = (pf.peak_size as f64 / 2.0) as i32;
            if pf.peak_size == 0 {
                peaks.set_tag_size_fixed(-half - frag, half + frag);
            } else {
                peaks.set_tag_size_ref_pos(NULL_OFFSET, -half - frag, half + frag);
            }
            let pt = peaks.peak_tags(&mut tags);
            for (p, t) in peaks.peaks.iter_mut().zip(&pt) {
                center_peak(p, t, frag, strand);
            }
        } else if nfr {
            let nfr_size = 100;
            let nuc_size = 150;
            eprintln!(
                "\tCentering peaks on Nucleosome Free Region of size {} using a fragment length of {}",
                nfr_size, frag
            );
            let half = ((nfr_size + pf.peak_size) as f64 / 2.0) as i32;
            if pf.peak_size == 0 {
                peaks.set_tag_size_fixed(-half - frag - nuc_size, half + frag + nuc_size);
            } else {
                peaks.set_tag_size_ref_pos(
                    NULL_OFFSET,
                    -half - frag - nuc_size,
                    half + frag + nuc_size,
                );
            }
            let pt = peaks.peak_tags(&mut tags);
            for (p, t) in peaks.peaks.iter_mut().zip(&pt) {
                center_nfr(p, t, frag, strand, nfr_size, nuc_size);
            }
        }
        if pf.style == Style::Tss {
            pf.add_header("Dispersion Ratio");
            pf.add_header("Periodic Ratio");
            eprintln!("\tAnalysing TSS initiation patterns {}", pf.peak_size);
            let half = (pf.peak_size as f64 / 2.0) as i32;
            if pf.peak_size == 0 {
                peaks.set_tag_size_fixed(-half - 1, half + 1);
            } else {
                peaks.set_tag_size_ref_pos(NULL_OFFSET, -half - 1, half + 1);
            }
            let pt = peaks.peak_tags(&mut tags);
            for (p, t) in peaks.peaks.iter_mut().zip(&pt) {
                let r = TSS_DISPERSION_SIZE;
                let (mut total, mut focus, mut period) = (0.0f64, 0.0f64, 0.0f64);
                let mut total_outside = 0.0f64;
                for tg in t {
                    if strand == STRAND_SEPARATE && tg.d == 1 {
                        continue;
                    }
                    let inside = tg.p <= r && tg.p >= -r;
                    if inside {
                        focus += tg.v as f64;
                    } else {
                        let m = tg.p.abs() % 10;
                        if m <= 2 || m >= 8 {
                            period += tg.v as f64;
                        }
                        total_outside += tg.v as f64;
                    }
                    total += tg.v as f64;
                }
                let dispersion = if total > 0.0 { focus / total } else { 0.0 };
                let periodic = if total_outside > 0.0 {
                    period / total_outside
                } else {
                    0.0
                };
                p.add_data(&format!("{:.6}\t{:.6}", dispersion, periodic));
            }
        }
    }
    peaks.clamp_to_tags(&tags);
    if super_flag {
        let (supers, typical) = super_enhancers(&mut peaks, pf.super_slope, pf.super_window);
        if let Some(f) = &pf.typical_file {
            if typical.len() > 0 {
                if let Ok(file) = std::fs::File::create(f) {
                    let mut w = io::BufWriter::new(file);
                    pf.num_super = -(typical.len() as i32);
                    let _ = w.write_all(pf.header().as_bytes());
                    let _ = typical.print(&mut w);
                    let _ = w.flush();
                }
            }
        }
        peaks = supers;
        pf.num_super = peaks.len() as i32;
    }
    out.write_all(pf.header().as_bytes())
        .unwrap_or_else(|e| die(e));
    peaks.print(&mut out).unwrap_or_else(|e| die(e));
    out.flush().unwrap_or_else(|e| die(e));
}

/// PeakFinder::getGroSeqThreshold
fn gro_seq_threshold(fold: f64, confidence: f64) -> f64 {
    let mut t = 0.0;
    for i in 1..200 {
        let lam = i as f64;
        let mut extreme = 0.0;
        for j in 0..2000 {
            let p = log_poisson(j, lam).exp();
            if j == 0 {
                extreme += p;
            } else {
                let jf = j as f64;
                let f = if jf < lam { lam / jf } else { jf / lam };
                if f >= fold {
                    extreme += p;
                }
            }
        }
        if extreme < confidence {
            t = lam;
            break;
        }
    }
    eprintln!(
        "\tTag threshold for {:.1}-fold set at {:.1} ({})",
        fold,
        t,
        fmt_e(confidence, 2)
    );
    t
}

/// `%.*lf` as glibc prints it, including 0/0.
pub(crate) fn c_float(v: f64, prec: usize) -> String {
    if v.is_nan() {
        if v.is_sign_negative() {
            "-nan".into()
        } else {
            "nan".into()
        }
    } else if v.is_infinite() {
        if v < 0.0 { "-inf".into() } else { "inf".into() }
    } else {
        format!("{:.*}", prec, v)
    }
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum DiffMode {
    Diff,
    Same,
    Rev,
}

/// PeakLibrary::getDifferentialPeaks: peaks whose tag counts differ (or
/// agree) between two tag directories.
#[allow(clippy::too_many_arguments)]
pub(crate) fn differential_peaks(
    peaks: &mut PeakLibrary,
    tags: &mut TagSet,
    input: &mut TagSet,
    fold_thresh: f64,
    poisson_thresh: f64,
    mode: DiffMode,
    strand: u8,
    write_columns: bool,
) -> PeakLibrary {
    let exp = peaks.count_tags(tags, strand, None);
    let inp = peaks.count_tags(input, strand, None);
    let input_pseudo = if input.lib.tbp > 0.0 { 0.5 } else { 0.0 };
    let tag_pseudo = if tags.lib.tbp > 0.0 { 0.5 } else { 0.0 };
    let min_total = tags.lib.total_tags.min(input.lib.total_tags);
    let tags_ratio = min_total / tags.lib.total_tags;
    let input_ratio = min_total / input.lib.total_tags;
    let mut good = PeakLibrary::new(PEAK_TABLE);
    let total_checked = exp.order.len();
    for &k in &exp.order {
        let mut tp = exp.values[k];
        let mut ip = inp.values[k];
        if ip < input_pseudo {
            ip = input_pseudo;
        }
        if tp < tag_pseudo {
            tp = tag_pseudo;
        }
        let ipn = ip * input_ratio;
        let tpn = tp * tags_ratio;
        let fold = if ipn > 0.0 { tpn / ipn } else { tpn };
        let fold_good = fold_thresh <= 0.000001
            || match mode {
                DiffMode::Diff => fold > fold_thresh,
                DiffMode::Same => fold < fold_thresh && fold > 1.0 / fold_thresh,
                DiffMode::Rev => fold < 1.0 / fold_thresh,
            };
        let mut pp = ilog_cumulative_poisson(tpn as i32, ipn).exp();
        let poisson_good = poisson_thresh >= 1.0
            || match mode {
                DiffMode::Diff => pp < poisson_thresh && fold > 1.0,
                DiffMode::Same => {
                    let ppr = ilog_cumulative_poisson(ipn as i32, tpn).exp();
                    ppr > poisson_thresh && pp > poisson_thresh
                }
                DiffMode::Rev => {
                    let ppr = ilog_cumulative_poisson(ipn as i32, tpn).exp();
                    if ppr < poisson_thresh && fold < 1.0 {
                        pp = ppr;
                        true
                    } else {
                        false
                    }
                }
            };
        if poisson_good && fold_good {
            let p = &mut peaks.peaks[k];
            if write_columns {
                let s = format!("{:.1}\t{:.1}\t{:.2}\t{}", tpn, ipn, fold, fmt_e(pp, 2));
                p.add_data(&s);
            }
            good.add(p.fresh());
        }
    }
    if total_checked == 0 {
        eprintln!("\t!! Something is wrong - no peaks were checked!");
    } else {
        eprintln!(
            "\tDifferential Peaks: {} of {} ({:.2}% passed)",
            good.len(),
            total_checked,
            good.len() as f64 / total_checked as f64 * 100.0
        );
    }
    good.sort_chr();
    good
}

fn diff_usage() -> ! {
    eprintln!(
        "\n\tUsage: getDifferentialPeaks <peak file> <target tag directory> <background tag directory>  [options]"
    );
    eprintln!("\n\tExtracts tags near each peak from the tag directories and counts them,");
    eprintln!("\toutputting peaks with significantly different tag densities");
    eprintln!("\n\tGeneral Options:");
    eprintln!("\t\t-F <#> (fold enrichment over background tag count, default: 4.0)");
    eprintln!("\t\t-P <#> (poisson enrichment p-value over background tag count, default: 0.0001)");
    eprintln!("\t\t-same (return similar peaks instead of different peaks)");
    eprintln!(
        "\t\t-rev (return peaks with higher tag counts in background instead of target library)"
    );
    eprintln!("\t\t-size <#> (size of region around peak to count tags, default: -fixed)");
    eprintln!("\t\t-fixed (Count tags relative to actual peak start and stop, default)");
    eprintln!("\t\t\t\"-size given\" is the same as \"-fixed\"");
    eprintln!("\n\tAdvanced Options:");
    eprintln!(
        "\t\t-strand <both|+|-> (Strand [relative to peak] to count tags from, default:both)"
    );
    eprintln!(
        "\t\t-tagAdjust <#> (bp to shift tag positions to estimate fragment centers, default: auto)"
    );
    eprintln!("\t\t-tagAdjustBg <#> (bp to shift background tag positions, default: auto)");
    eprintln!("\t\t-tbp <#> (Maximum tags per bp to count, 0 = no limit, default: 0)");
    eprintln!("\t\t-tbpBg <#> (Maximum background tags per bp to count, 0 = no limit, default: 0)");
    eprintln!();
    std::process::exit(0);
}

/// The `getDifferentialPeaks` command.
pub fn differential_peaks_cmd(args: &[String]) {
    if args.len() < 3 {
        diff_usage();
    }
    for a in &args[..3] {
        if a.starts_with('-') {
            eprintln!("!!! First and 2nd arguments are <peak file> and <tag directory>");
            diff_usage();
        }
    }
    let (peak_file, directory, bg_directory) = (&args[0], &args[1], &args[2]);
    let mut fold = 4.0f64;
    let mut poisson = 0.0001f64;
    let mut fixed = true;
    let mut tag_adjust = TAGADJUST_AUTO;
    let mut tag_adjust_bg = TAGADJUST_AUTO;
    let mut size = 0i32;
    let mut mode = DiffMode::Diff;
    let mut strand = STRAND_BOTH;
    let mut tbp = 0.0f32;
    let mut tbp_bg = 0.0f32;
    let int = |s: &str, d: i32| crate::tags::scan_int(s).map(|v| v as i32).unwrap_or(d);
    let mut i = 3;
    while i < args.len() {
        let a = args[i].as_str();
        if a.starts_with('-') {
            let mut val = || {
                i += 1;
                args.get(i)
                    .map(|s| s.as_str())
                    .unwrap_or_else(|| diff_usage())
            };
            match a {
                "-size" => {
                    let v = val();
                    if v == "given" {
                        fixed = true;
                    } else {
                        fixed = false;
                        size = int(v, size);
                    }
                }
                "-same" => mode = DiffMode::Same,
                "-rev" => mode = DiffMode::Rev,
                "-tagAdjust" => {
                    let v = val();
                    tag_adjust = if v == "auto" {
                        TAGADJUST_AUTO
                    } else {
                        int(v, tag_adjust)
                    };
                }
                "-tagAdjustBg" => {
                    let v = val();
                    tag_adjust_bg = if v == "auto" {
                        TAGADJUST_AUTO
                    } else {
                        int(v, tag_adjust_bg)
                    };
                }
                "-tbp" => {
                    tbp = crate::tags::scan_float(val())
                        .map(|v| v as f32)
                        .unwrap_or(tbp)
                }
                "-tbpBg" => {
                    tbp_bg = crate::tags::scan_float(val())
                        .map(|v| v as f32)
                        .unwrap_or(tbp_bg)
                }
                "-strand" => match val() {
                    "+" => strand = 0,
                    "-" => strand = 1,
                    "both" => strand = STRAND_BOTH,
                    _ => {}
                },
                "-fixed" => fixed = true,
                "-F" => fold = crate::tags::scan_float(val()).unwrap_or(fold),
                "-P" => poisson = crate::tags::scan_float(val()).unwrap_or(poisson),
                _ => diff_usage(),
            }
        }
        i += 1;
    }
    let die = |e: io::Error| -> ! {
        eprintln!("!!! {}", e);
        std::process::exit(1)
    };
    let mut tags = TagSet::open(directory, false).unwrap_or_else(|e| die(e));
    tags.maxtbp = tbp;
    tags.set_tag_adjust(tag_adjust);
    let mut background = TagSet::open(bg_directory, false).unwrap_or_else(|e| die(e));
    background.maxtbp = tbp_bg;
    background.set_tag_adjust(tag_adjust_bg);
    let mut peaks = PeakLibrary::read_file(peak_file);
    let maxadj = tags.tag_adjust.abs().max(background.tag_adjust.abs());
    let half = size / 2;
    if fixed {
        for p in peaks.peaks.iter_mut() {
            p.set_tag_size_fixed(-maxadj, maxadj);
        }
        size = 0;
        eprintln!("\tUsing fixed size peaks");
    } else {
        for p in peaks.peaks.iter_mut() {
            p.set_tag_size_ref_pos(NULL_OFFSET, -half - maxadj, half + maxadj);
        }
    }
    let total = peaks.len();
    let diff = differential_peaks(
        &mut peaks,
        &mut tags,
        &mut background,
        fold,
        poisson,
        mode,
        strand,
        true,
    );
    let mut s = String::new();
    s.push_str("# HOMER Differential Peaks\n");
    let _ = writeln!(s, "# Original Peak File = {}", peak_file);
    let _ = writeln!(s, "# Peak File Tag Directory = {}", directory);
    let _ = writeln!(s, "# Background Tag Directory = {}", bg_directory);
    s.push_str("#\n# Mode = ");
    s.push_str(match mode {
        DiffMode::Same => "Similar Peaks (-same)\n",
        DiffMode::Rev => "Reverse - Peaks higher in background (-rev)\n",
        DiffMode::Diff => "Peaks enriched over background\n",
    });
    let _ = writeln!(s, "# Differential peaks = {}", diff.len());
    let _ = writeln!(
        s,
        "# Fraction of original peaks = {}%",
        c_float(100.0 * diff.len() as f64 / total as f64, 2)
    );
    let _ = writeln!(s, "# Original number of peaks = {}", total);
    s.push_str("# Size of region used to count tags = ");
    if fixed {
        s.push_str("given peak sizes (-fixed)\n");
    } else {
        let _ = writeln!(s, "{}", size);
    }
    if fold > 0.0 {
        let _ = writeln!(s, "# Fold change cutoff = {:.2}", fold);
    }
    if poisson < 1.0 {
        let _ = writeln!(s, "# Poisson p-value cutoff = {}", fmt_e(poisson, 2));
    }
    let _ = writeln!(
        s,
        "# strand = {} (tags counted on 0=+strand, 1=-strand, 2=both strands)",
        strand
    );
    let _ = writeln!(s, "# peak directory tagAdjust = {}", tags.tag_adjust);
    if tbp > 0.0 {
        let _ = writeln!(s, "# peak directory max tags per bp = {:.1}", tbp);
    }
    let _ = writeln!(
        s,
        "# background directory tagAdjust = {}",
        background.tag_adjust
    );
    if tbp_bg > 0.0 {
        let _ = writeln!(s, "# background directory max tags per bp = {:.1}", tbp_bg);
    }
    let _ = writeln!(s, "#\n# cmd = getDifferentialPeaks {}\n#", args.join(" "));
    s.push_str("#PeakID\tchr\tstart\tend\tstrand\tscore\tfocus ratio/other\tTotal Tags\tBackground Tags\tFold Change vs. Background\tp-value\n");
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    out.write_all(s.as_bytes()).unwrap_or_else(|e| die(e));
    diff.print(&mut out).unwrap_or_else(|e| die(e));
    out.flush().unwrap_or_else(|e| die(e));
}
