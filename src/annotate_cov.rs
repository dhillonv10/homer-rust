//! Coverage files as `annotatePeaks.pl` data: `-bedGraph` and `-wig`
//! (HOMER's `getPeakTags <peaks> -bedGraph|-wig <file>`, i.e.
//! `PeakLibrary::processBedGraphFile` / `processWiggleFile`).

use crate::findpeaks::{PeakLibrary, table_order};

/// One coverage interval clipped to a peak: position relative to the
/// peak's reference point, length and value.
#[derive(Clone, Copy)]
pub struct Link {
    pub p: i32,
    pub len: i32,
    pub v: f32,
}

/// C `sscanf("%d")`: Some only if an integer could be read.
fn c_int(s: &str) -> Option<i32> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == d0 {
        return None;
    }
    t[..i].parse::<i64>().ok().map(|v| v as i32)
}

/// C `sscanf("%f")` into a float.
pub(crate) fn c_float(s: &str) -> Option<f32> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let rest = t[i..].to_ascii_lowercase();
    for w in ["infinity", "inf", "nan"] {
        if rest.starts_with(w) {
            let neg = b.first() == Some(&b'-');
            let v = if w == "nan" { f32::NAN } else { f32::INFINITY };
            return Some(if neg { -v } else { v });
        }
    }
    let m0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - m0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        digits += i - f0;
    }
    if digits == 0 {
        return None;
    }
    let mant = i;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'-' || b[j] == b'+') {
            j += 1;
        }
        let e0 = j;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j > e0 {
            i = j;
        }
    }
    let text = &t[..i];
    text.parse::<f32>()
        .ok()
        .or_else(|| t[..mant].parse::<f32>().ok())
}

/// HOMER's `split(buf, cols, n, WHITE_SPACE)` on one line (without its
/// newline): columns split at tabs and spaces, each cut at a CR.
fn split_ws(line: &str) -> Vec<&str> {
    line.split(['\t', ' '])
        .map(|c| match c.find(['\r', '\n']) {
            Some(k) => &c[..k],
            None => c,
        })
        .collect()
}

type Chrs = std::collections::HashMap<String, (Vec<usize>, Vec<usize>)>;

/// A new chromosome name selects its peaks (and restarts the sweep).
fn set_chr<'a>(
    chrs: &'a Chrs,
    c: &str,
    last_chr: &mut String,
    cp: &mut Option<&'a Vec<usize>>,
    cp_index: &mut usize,
) {
    if c != last_chr.as_str() {
        *cp = chrs.get(c).map(|x| &x.0);
        *cp_index = 0;
        *last_chr = c.to_string();
    }
}

pub struct CovPeaks {
    pub lib: PeakLibrary,
    /// the regions are the peaks themselves (`-fixed`)
    pub fixed: bool,
    pub rel_start: i32,
    pub rel_end: i32,
}

impl CovPeaks {
    /// `getPeakTags` set-up: `-fixed` or `[-offset o] -start s -end e`,
    /// widened by `2*|tagAdjust|` for sorting.
    pub fn new(
        mut lib: PeakLibrary,
        fixed: bool,
        offset: i32,
        start: i32,
        end: i32,
        tag_adjust: i32,
    ) -> CovPeaks {
        let (start, end) = if fixed { (0, 0) } else { (start, end) };
        let extra = (2.0 * (tag_adjust as f64).abs()) as i32;
        if fixed {
            lib.set_tag_size_fixed(start - extra, end + extra);
        } else {
            lib.set_tag_size_ref_pos(offset, start - extra, end + extra);
        }
        CovPeaks {
            lib,
            fixed,
            rel_start: start,
            rel_end: end,
        }
    }

    /// The intervals of a bedGraph (`wig` false) or wiggle file within each
    /// peak, for the peaks with any, in the order getPeakTags prints them.
    pub fn links(&self, path: &str, wig: bool) -> Vec<(usize, Vec<Link>)> {
        let n = self.lib.len();
        let mut links: Vec<Vec<Link>> = vec![Vec::new(); n];
        let mut first: Vec<usize> = Vec::new();
        let text = match std::fs::read(path) {
            Ok(b) => b,
            Err(_) => {
                if wig {
                    eprintln!("!!! Error could not open wiggle file: {}!!!", path);
                } else {
                    eprintln!("!!! Could not open bedGraph file: {}!!!", path);
                }
                return Vec::new();
            }
        };
        let text = String::from_utf8_lossy(&text);
        let mut last_chr = String::new();
        let mut cp: Option<&Vec<usize>> = None;
        let mut cp_index = 0usize;
        let (mut start, mut end, mut v) = (0i32, 0i32, 0f32);
        let (mut step, mut span) = (1i32, 1i32);
        let mut fixed_step = false;
        let peaks = &self.lib.peaks;
        let chrs = &self.lib.chrs;
        for raw in text.split_inclusive('\n') {
            let line = split_ws(raw.strip_suffix('\n').unwrap_or(raw));
            if wig {
                if line[0].starts_with('#') || line[0] == "track" {
                    continue;
                }
                if line[0] == "variableStep" || line[0] == "fixedStep" {
                    span = 1;
                    fixed_step = line[0] == "fixedStep";
                    if fixed_step {
                        step = 1;
                    }
                    for c in &line[1..] {
                        if c.len() > 6 && c.starts_with("chrom=") {
                            set_chr(chrs, &c[6..], &mut last_chr, &mut cp, &mut cp_index);
                        }
                        if c.len() > 5 && c.starts_with("span=") {
                            if let Some(x) = c_int(&c[5..]) {
                                span = x;
                            }
                        }
                        if fixed_step {
                            if c.len() > 5 && c.starts_with("step=") {
                                if let Some(x) = c_int(&c[5..]) {
                                    step = x;
                                }
                            }
                            if c.len() > 6 && c.starts_with("start=") {
                                if let Some(x) = c_int(&c[6..]) {
                                    start = x;
                                }
                            }
                        }
                    }
                    continue;
                }
                if cp.is_none() {
                    continue;
                }
                if !fixed_step {
                    if line.len() < 2 {
                        continue;
                    }
                    if let Some(x) = c_int(line[0]) {
                        start = x;
                    }
                    v = c_float(line[1]).unwrap_or(0.0);
                } else {
                    v = c_float(line[0]).unwrap_or(0.0);
                }
                end = start.wrapping_add(span);
            } else {
                if line.len() < 4 || line[0].starts_with('#') || line[0] == "track" {
                    continue;
                }
                set_chr(chrs, line[0], &mut last_chr, &mut cp, &mut cp_index);
                if cp.is_none() {
                    continue;
                }
                if let Some(x) = c_int(line[1]) {
                    start = x;
                }
                start = start.wrapping_add(1);
                if let Some(x) = c_int(line[2]) {
                    end = x;
                }
                if let Some(x) = c_float(line[3]) {
                    v = x;
                }
            }
            let idx = cp.unwrap();
            let mut i = cp_index;
            while i < idx.len() {
                let pk = &peaks[idx[i]];
                let neg = pk.strand == 1;
                let (pstart, pend) = match (self.fixed, neg) {
                    (false, false) => (pk.ref_pos + self.rel_start, pk.ref_pos + self.rel_end),
                    (false, true) => (pk.ref_pos - self.rel_end, pk.ref_pos - self.rel_start),
                    (true, false) => (pk.start + self.rel_start, pk.end + self.rel_end),
                    (true, true) => (pk.start - self.rel_end, pk.end - self.rel_start),
                };
                if pstart > end {
                    break;
                }
                if i == cp_index && pend < start {
                    cp_index += 1;
                }
                if end > pstart && start < pend {
                    let tstart = start.max(pstart);
                    let tend = end.min(pend);
                    let len = if wig {
                        tend - tstart
                    } else {
                        tend - tstart + 1
                    };
                    let peak_pos = match (self.fixed, neg) {
                        (false, _) => pk.ref_pos,
                        (true, false) => pk.start,
                        (true, true) => pk.end,
                    };
                    let p = match (neg, wig) {
                        (false, _) => tstart - peak_pos,
                        (true, false) => peak_pos - tend,
                        (true, true) => peak_pos - tend + 1,
                    };
                    let l = &mut links[idx[i]];
                    if l.is_empty() {
                        first.push(idx[i]);
                    }
                    l.push(Link { p, len, v });
                }
                i += 1;
            }
            if wig && fixed_step {
                start = start.wrapping_add(step);
            }
        }
        let size = (n * 2).max(1);
        let order = table_order(first.iter().map(|&i| peaks[i].name.as_str()), size);
        order
            .into_iter()
            .map(|k| {
                let i = first[k];
                (i, std::mem::take(&mut links[i]))
            })
            .collect()
    }
}

/// `getPeakTags` count output: the average value over the peak, "%.3lf".
pub fn average(lib: &PeakLibrary, i: usize, links: &[Link]) -> String {
    let p = &lib.peaks[i];
    let plength = p.end - p.start + 1;
    let mut total = 0.0f64;
    for l in links {
        total += l.len as f64 * l.v as f64;
    }
    if plength > 0 {
        total /= plength as f64;
    }
    format!("{:.3}", total)
}
