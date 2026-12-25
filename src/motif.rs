//! Position weight matrices in HOMER's `.motif` format.

use std::fmt::Write as _;
use std::fs;
use std::io;

pub const PROB_MIN: f64 = 0.001;
const IUPAC_THRESHOLD: f64 = 0.15;

/// Mimic C `sscanf("%lf")`: parse the longest leading float, ignoring leading
/// whitespace. Returns None when nothing parses (C leaves the target untouched).
pub fn scan_f64(s: &str) -> Option<f64> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut end = 0;
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let lower = t[i..].to_ascii_lowercase();
    for word in ["infinity", "inf", "nan"] {
        if lower.starts_with(word) {
            return t[..i + word.len()].parse().ok();
        }
    }
    let mut digits = false;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        digits = true;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            digits = true;
        }
    }
    if digits {
        end = i;
        if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
            let mut j = i + 1;
            if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
                j += 1;
            }
            if j < b.len() && b[j].is_ascii_digit() {
                while j < b.len() && b[j].is_ascii_digit() {
                    j += 1;
                }
                end = j;
            }
        }
    }
    if end == 0 {
        None
    } else {
        t[..end].parse().ok()
    }
}

/// Mimic C `sscanf("%d")`.
pub fn scan_i32(s: &str) -> Option<i32> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == start {
        None
    } else {
        t[..i].parse::<i64>().ok().map(|v| v as i32)
    }
}

/// Split a line the way HOMER's splitMotif2 does: on the delimiter, with the
/// first '\n' or '\r' terminating whichever column it falls in.
pub fn split_cols(line: &str) -> Vec<&str> {
    line.split('\t')
        .map(|c| match c.find(['\n', '\r']) {
            Some(p) => &c[..p],
            None => c,
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct Motif {
    pub name: String,
    pub consensus: String,
    pub threshold: f64,
    pub logp: f64,
    /// Row-major [position][A,C,G,T].
    pub m: Vec<[f64; 4]>,
    pub log_flag: bool,
    pub num_target: f64,
    pub num_background: f64,
    pub freq_target: f64,
    pub freq_background: f64,
    pub stats: Option<DistStats>,
    /// (similar percent, percent of other, name of other)
    pub similar: Option<(f64, f64, String)>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct DistStats {
    pub avg_target: f64,
    pub std_target: f64,
    pub avg_background: f64,
    pub std_background: f64,
    pub strand_log_ratio: f64,
    pub multiplicity: f64,
}

impl Motif {
    pub fn len(&self) -> usize {
        self.m.len()
    }

    pub fn logxform(&mut self) {
        if !self.log_flag {
            for row in self.m.iter_mut() {
                for v in row.iter_mut() {
                    if *v < PROB_MIN {
                        *v = PROB_MIN;
                    }
                    *v = (*v / 0.25).ln();
                }
            }
            self.log_flag = true;
        }
    }

    pub fn expxform(&mut self) {
        if self.log_flag {
            for row in self.m.iter_mut() {
                for v in row.iter_mut() {
                    *v = v.exp() * 0.25;
                }
            }
            self.log_flag = false;
        }
        self.just_normalize();
    }

    pub fn just_normalize(&mut self) {
        for row in self.m.iter_mut() {
            let mut sum = 0.0;
            for v in row.iter() {
                sum += *v;
            }
            for v in row.iter_mut() {
                *v /= sum;
            }
            let mut total_error = 0.0;
            let mut count = 0.0;
            for v in row.iter() {
                if *v < PROB_MIN {
                    total_error += PROB_MIN - *v;
                    count += 1.0;
                }
            }
            if count > 0.0 {
                let adjust = total_error / (4.0 - count);
                for v in row.iter_mut() {
                    if *v < PROB_MIN {
                        *v = PROB_MIN;
                    } else {
                        *v -= adjust;
                    }
                }
            }
            for v in row.iter_mut() {
                // HOMER round-trips through "%.3lf" for rounding (a NaN,
                // "-nan" in C, keeps its sign)
                if !v.is_nan() {
                    *v = format!("{:.3}", *v).parse().unwrap_or(*v);
                }
            }
        }
    }

    /// Motif::adjustLength: pad (with uniform rows) or trim the matrix to
    /// `new_len` positions, keeping it centered.
    pub fn adjust_length(&mut self, new_len: usize) {
        self.expxform();
        let len = self.m.len();
        let mut matrix = vec![[0.25f64; 4]; new_len];
        if len <= new_len {
            let start = (new_len - len) / 2;
            matrix[start..start + len].copy_from_slice(&self.m);
        } else {
            let start = (len - new_len) / 2;
            matrix.copy_from_slice(&self.m[start..start + new_len]);
        }
        self.m = matrix;
    }

    /// Recompute the IUPAC consensus (leaves the matrix in probability space).
    pub fn compute_consensus(&mut self) {
        self.expxform();
        let mut s = String::with_capacity(self.m.len());
        for row in self.m.iter() {
            let mut best = 0.0;
            for v in row.iter() {
                if *v > best {
                    best = *v;
                }
            }
            let mut p = [false; 4];
            for j in 0..4 {
                if best - row[j] < IUPAC_THRESHOLD {
                    p[j] = true;
                }
            }
            s.push(iupac(p));
        }
        self.consensus = s;
    }

    /// Serialize in HOMER motif format (matches Motif::print).
    pub fn print(&mut self, out: &mut String) {
        self.compute_consensus();
        let _ = write!(out, ">{}\t", self.consensus);
        out.push_str(&self.name);
        let _ = write!(
            out,
            "\t{}\t{}\t0",
            c_fixed(self.threshold, 6),
            c_fixed(self.logp, 6)
        );
        let _ = write!(
            out,
            "\tT:{:.1}({:.2}%),B:{:.1}({:.2}%),P:1e{}",
            self.num_target,
            self.freq_target * 100.0,
            self.num_background,
            self.freq_background * 100.0,
            (self.logp / 2.3026) as i32
        );
        let mult = self.stats.map(|s| s.multiplicity).unwrap_or(0.0);
        if let Some(s) = self.stats.filter(|s| s.multiplicity > 0.5) {
            let _ = write!(
                out,
                "\tTpos:{:.1},Tstd:{:.1},Bpos:{:.1},Bstd:{:.1},StrandBias:{:.1},Multiplicity:{:.2}",
                s.avg_target,
                s.std_target,
                s.avg_background,
                s.std_background,
                s.strand_log_ratio,
                s.multiplicity
            );
        }
        if let Some((pct, pct_other, other)) = &self.similar {
            if mult < 0.5 {
                out.push('\t');
            }
            let _ = write!(
                out,
                "\tShares {:.2}% of sites with {}({:.2}%)",
                pct * 100.0,
                other,
                pct_other * 100.0
            );
        }
        out.push('\n');
        for row in self.m.iter() {
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}",
                c_fixed(row[0], 3),
                c_fixed(row[1], 3),
                c_fixed(row[2], 3),
                c_fixed(row[3], 3)
            );
        }
    }
}

/// printf("%.<prec>f") as glibc prints it, including "nan"/"-nan" and
/// "inf"/"-inf" (a motif masked out of existence ends up all NaN).
pub fn c_fixed(v: f64, prec: usize) -> String {
    if v.is_nan() {
        return if v.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    format!("{:.*}", prec, v)
}

fn iupac(p: [bool; 4]) -> char {
    match (p[0], p[1], p[2], p[3]) {
        (true, true, true, true) => 'N',
        (true, true, true, false) => 'V',
        (true, true, false, true) => 'H',
        (true, true, false, false) => 'M',
        (true, false, true, true) => 'D',
        (true, false, true, false) => 'R',
        (true, false, false, true) => 'W',
        (true, false, false, false) => 'A',
        (false, true, true, true) => 'B',
        (false, true, true, false) => 'S',
        (false, true, false, true) => 'Y',
        (false, true, false, false) => 'C',
        (false, false, true, true) => 'K',
        (false, false, true, false) => 'G',
        (false, false, false, true) => 'T',
        (false, false, false, false) => 'N',
    }
}

fn new_motif(name: &str, consensus: &str, threshold: f64, logp: f64, m: Vec<[f64; 4]>) -> Motif {
    Motif {
        name: name.to_string(),
        consensus: consensus.to_string(),
        threshold,
        logp,
        m,
        log_flag: false,
        num_target: 0.0,
        num_background: 0.0,
        freq_target: 0.0,
        freq_background: 0.0,
        stats: None,
        similar: None,
    }
}

/// Parse a HOMER motif file (matches Motif::readMotifFile).
pub fn parse_motifs(text: &str) -> Vec<Motif> {
    let mut motifs = Vec::new();
    let mut consensus = String::new();
    let mut name = String::new();
    let mut threshold = 0.0;
    let mut logp = 0.0;
    let mut matrix: Vec<[f64; 4]> = Vec::new();
    let mut started = false;
    // Carried across lines like the reused C buffer.
    let mut last_row = [0.0f64; 4];

    for line in text.split_inclusive('\n') {
        let cols = split_cols(line);
        if cols.len() < 3 {
            continue;
        }
        if cols[0].starts_with('>') {
            if started {
                motifs.push(new_motif(
                    &name,
                    &consensus,
                    threshold,
                    logp,
                    std::mem::take(&mut matrix),
                ));
            }
            matrix.clear();
            started = true;
            consensus = cols[0][1..].to_string();
            name = cols[1].to_string();
            if let Some(v) = scan_f64(cols[2]) {
                threshold = v;
            }
            logp = 0.0;
            if cols.len() > 3 {
                if let Some(v) = scan_f64(cols[3]) {
                    logp = v;
                }
            }
        } else if cols.len() > 3 {
            let mut row = last_row;
            for i in 0..4 {
                if let Some(v) = scan_f64(cols[i]) {
                    row[i] = v;
                }
            }
            last_row = row;
            matrix.push(row);
        }
    }
    if started {
        motifs.push(new_motif(&name, &consensus, threshold, logp, matrix));
    }
    motifs
}

pub fn read_motif_file(path: &str) -> io::Result<Vec<Motif>> {
    let bytes = fs::read(path)?;
    Ok(parse_motifs(&String::from_utf8_lossy(&bytes)))
}
