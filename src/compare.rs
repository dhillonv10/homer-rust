//! De novo result report (the equivalent of HOMER's `compareMotifs.pl`):
//! removes redundant motifs, matches each motif against a library of known
//! motifs, and writes `homerResults.html` plus per-motif pages and files.
//!
//! Like the Perl original, values read from motif files are kept as text and
//! echoed unchanged; only derived numbers are formatted.

use crate::motif::scan_f64;
use crate::results::{fmt_e3, perl_num, svg_logo_cells};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::Path;

/// A matrix entry: its numeric value and the text HOMER would print for it.
#[derive(Clone, Debug)]
pub struct Cell {
    pub v: f64,
    pub text: String,
}

impl Cell {
    fn num(v: f64) -> Self {
        Cell {
            v,
            text: perl_num(v),
        }
    }
}

type Row = [Cell; 4];

#[derive(Clone, Debug)]
pub struct CMotif {
    cons: String,
    name: String,
    v: String,
    logp_text: String,
    logp: f64,
    gapinfo: String,
    stat: String,
    homer2: bool,
    matrix: Vec<Row>,
    info: String,
    target_n: String,
    target_p: String,
    back_n: String,
    back_p: String,
    pvalue: String,
    /// parseStr2's FDR field ("NA" without one; from findMotifsGenome -fdr)
    fdr: String,
    stats: HashMap<String, String>,
    /// Match score to the motif this one was merged into.
    ms: f64,
    similar: Vec<CMotif>,
    best_guess: Option<String>,
}

fn num(s: &str) -> f64 {
    scan_f64(s).unwrap_or(0.0)
}

/// parseStr2: "T:22223.0(52.97%),B:2034.1(3.60%),P:1e-19806"
fn parse_stat(s: &str) -> (String, String, String, String, String) {
    let s = s.replace(')', "");
    let parts: Vec<&str> = s.split(',').collect();
    let field = |i: usize, k: usize| -> String {
        parts
            .get(i)
            .and_then(|p| p.split(|c| c == ':' || c == '(').nth(k))
            .unwrap_or("")
            .to_string()
    };
    let p = parts
        .get(2)
        .and_then(|p| p.split(':').nth(1))
        .unwrap_or("")
        .to_string();
    (field(0, 1), field(0, 2), field(1, 1), field(1, 2), p)
}

/// parseStr2's 6th value: "%.3lf" of the 4th comma field's value, or "NA".
fn parse_fdr(s: &str) -> String {
    let s = s.replace(')', "");
    match s.split(',').nth(3) {
        Some(f) => format!("{:.3}", f.split(':').nth(1).map(num).unwrap_or(0.0)),
        None => "NA".to_string(),
    }
}

fn perl_split_tabs(line: &str) -> Vec<&str> {
    let mut v: Vec<&str> = line.split('\t').collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

fn finish(mut m: CMotif) -> CMotif {
    // calcInfoContent
    let l = m.matrix.len();
    let mut info = 0.0;
    for row in &m.matrix {
        info += 2.0;
        for c in row {
            let v = if c.v < 0.0001 { 0.0001 } else { c.v };
            info += v * v.ln() / 2.0;
        }
    }
    info /= l as f64;
    m.info = format!("{:.3}", info);
    m
}

/// cleanUpMotif: for motifs without HOMER statistics, rescale rows to sum to
/// one and derive a simple consensus.
fn clean_up(m: &mut CMotif) {
    if m.homer2 {
        return;
    }
    let mut consensus = String::new();
    for row in m.matrix.iter_mut() {
        let mut sum = 0.0;
        let mut code = 'A';
        let mut best = 0.0;
        for (j, c) in row.iter().enumerate() {
            sum += c.v;
            if c.v > best {
                best = c.v;
                code = ['A', 'C', 'G', 'T'][j];
            }
            if best < 0.4 {
                code = 'N';
            }
        }
        for c in row.iter_mut() {
            *c = Cell::num(if sum < 1e-100 { 0.25 } else { c.v / sum });
        }
        consensus.push(code);
    }
    m.cons = consensus;
    if m.name.is_empty() {
        m.name = m.cons.clone();
    }
}

/// readMotifFile
pub fn parse_motifs(text: &str) -> Result<Vec<CMotif>, String> {
    let mut motifs: Vec<CMotif> = Vec::new();
    let mut cur: Option<CMotif> = None;
    let logp_thresh = 1e10f64.ln();
    let flush = |cur: &mut Option<CMotif>, motifs: &mut Vec<CMotif>| {
        if let Some(m) = cur.take() {
            if m.logp < logp_thresh && !m.matrix.is_empty() {
                motifs.push(finish(m));
            }
        }
    };
    for line in text.lines() {
        let line = line.replace('\r', "");
        let cols = perl_split_tabs(&line);
        if let Some(first) = cols.first().and_then(|c| c.strip_prefix('>')) {
            flush(&mut cur, &mut motifs);
            let mut m = CMotif {
                cons: first.to_string(),
                name: cols.get(1).unwrap_or(&"").to_string(),
                v: cols.get(2).unwrap_or(&"0").to_string(),
                logp_text: cols.get(3).unwrap_or(&"1").to_string(),
                logp: 0.0,
                gapinfo: cols.get(4).unwrap_or(&"0").to_string(),
                stat: cols.get(5).unwrap_or(&"").to_string(),
                homer2: false,
                matrix: Vec::new(),
                info: String::new(),
                target_n: "0".into(),
                target_p: "0".into(),
                back_n: "0".into(),
                back_p: "0".into(),
                pvalue: "1".into(),
                fdr: "NA".into(),
                stats: HashMap::new(),
                ms: 0.0,
                similar: Vec::new(),
                best_guess: None,
            };
            m.logp = num(&m.logp_text);
            if m.stat.starts_with("T:") {
                m.homer2 = true;
                let (tn, tp, bn, bp, p) = parse_stat(&m.stat);
                m.target_n = tn;
                m.target_p = tp;
                m.back_n = bn;
                m.back_p = bp;
                m.pvalue = p;
                m.fdr = parse_fdr(&m.stat);
            }
            if let Some(stats) = cols.get(6) {
                for kv in stats.split(',') {
                    let mut it = kv.split(':');
                    if let (Some(k), Some(v)) = (it.next(), it.next()) {
                        m.stats.insert(k.to_string(), v.to_string());
                    }
                }
            }
            cur = Some(m);
        } else {
            if cols.len() != 4 {
                return Err("Wrong file format".to_string());
            }
            if let Some(m) = cur.as_mut() {
                let cell = |i: usize| Cell {
                    v: num(cols[i]),
                    text: cols[i].to_string(),
                };
                m.matrix.push([cell(0), cell(1), cell(2), cell(3)]);
            }
        }
    }
    flush(&mut cur, &mut motifs);
    for m in motifs.iter_mut() {
        clean_up(m);
    }
    Ok(motifs)
}

fn revopp_consensus(cons: &str) -> String {
    cons.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            'R' => 'Y',
            'Y' => 'R',
            'M' => 'K',
            'K' => 'M',
            'B' => 'V',
            'V' => 'B',
            'D' => 'H',
            'H' => 'D',
            other => other,
        })
        .collect()
}

fn revopp(m: &CMotif) -> CMotif {
    let mut rv = m.clone();
    rv.similar.clear();
    rv.best_guess = None;
    rv.matrix = m
        .matrix
        .iter()
        .rev()
        .map(|row| {
            [
                row[3].clone(),
                row[2].clone(),
                row[1].clone(),
                row[0].clone(),
            ]
        })
        .collect();
    rv.cons = revopp_consensus(&m.cons);
    rv
}

/// Numeric matrices used for similarity scoring.
struct Num {
    fwd: Vec<[f64; 4]>,
    rev: Vec<[f64; 4]>,
}

impl Num {
    fn new(m: &CMotif) -> Self {
        let fwd: Vec<[f64; 4]> = m
            .matrix
            .iter()
            .map(|r| [r[0].v, r[1].v, r[2].v, r[3].v])
            .collect();
        let rev = fwd.iter().rev().map(|r| [r[3], r[2], r[1], r[0]]).collect();
        Num { fwd, rev }
    }
}

const DEFAULT_ROW: [f64; 4] = [0.25; 4];

/// Pearson correlation of two aligned matrices (Statistics::correlation);
/// undefined correlations count as 0.
fn correlation(n_rows: usize, a: impl Fn(usize) -> [f64; 4], b: impl Fn(usize) -> [f64; 4]) -> f64 {
    let n = (n_rows * 4) as f64;
    if n_rows == 0 {
        return 0.0;
    }
    let (mut xy, mut xs, mut ys, mut x2, mut y2) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..n_rows {
        let (x, y) = (a(i), b(i));
        for j in 0..4 {
            xy += x[j] * y[j];
            xs += x[j];
            ys += y[j];
            x2 += x[j] * x[j];
            y2 += y[j] * y[j];
        }
    }
    let numerator = xy - xs * ys / n;
    let den = (x2 - xs * xs / n) * (y2 - ys * ys / n);
    if den <= 0.0 {
        return 0.0;
    }
    let den = den.sqrt();
    if den > 0.0 { numerator / den } else { 0.0 }
}

/// compareMotifsRehli: best correlation over all relative offsets and both
/// orientations, padding overhangs with uniform columns.
/// Returns (score, offset, reverse).
fn compare(m1: &Num, m2: &Num, norevopp: bool) -> (f64, i32, bool) {
    let len1 = m1.fwd.len() as i32;
    let len2 = m2.fwd.len() as i32;
    let mut best = -1e10;
    let mut best_offset = 0;
    let mut best_rev = false;
    let mut offset2 = len1 - 1;
    while offset2 > -len2 {
        let lead1 = (-offset2).max(0);
        let tail1 = (offset2 + len2 - len1).max(0);
        let n = (lead1 + len1 + tail1) as usize;
        let lead2 = offset2.max(0);
        let row1 = |i: usize| -> [f64; 4] {
            let k = i as i32 - lead1;
            if k >= 0 && k < len1 {
                m1.fwd[k as usize]
            } else {
                DEFAULT_ROW
            }
        };
        let score = correlation(n, row1, |i| {
            let k = i as i32 - lead2;
            if k >= 0 && k < len2 {
                m2.fwd[k as usize]
            } else {
                DEFAULT_ROW
            }
        });
        let rv_score = correlation(n, row1, |i| {
            let k = i as i32 - lead2;
            if k >= 0 && k < len2 {
                m2.rev[k as usize]
            } else {
                DEFAULT_ROW
            }
        });
        if !norevopp && rv_score > score {
            if rv_score > best {
                best = rv_score;
                best_offset = offset2;
                best_rev = true;
            }
        } else if score > best {
            best = score;
            best_offset = offset2;
            best_rev = false;
        }
        offset2 -= 1;
    }
    (best, best_offset, best_rev)
}

/// reduceMotifs: keep the most significant motif of each group of similar
/// ones; the rest are attached to it.
fn reduce(mut motifs: Vec<CMotif>, threshold: f64, norevopp: bool) -> Vec<CMotif> {
    motifs.sort_by(|a, b| {
        a.logp
            .partial_cmp(&b.logp)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let nums: Vec<Num> = motifs.iter().map(Num::new).collect();
    let n = motifs.len();
    let mut mask = vec![false; n];
    let mut groups: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
    for i in 0..n {
        if mask[i] {
            continue;
        }
        let mut similar = Vec::new();
        for j in i + 1..n {
            if mask[j] {
                continue;
            }
            let (s, _, _) = compare(&nums[i], &nums[j], norevopp);
            if s > threshold {
                mask[j] = true;
                similar.push((j, s));
            }
        }
        groups.push((i, similar));
    }
    let mut slots: Vec<Option<CMotif>> = motifs.into_iter().map(Some).collect();
    groups
        .into_iter()
        .map(|(i, similar)| {
            let mut m = slots[i].take().unwrap();
            for (j, s) in similar {
                let mut sm = slots[j].take().unwrap();
                sm.ms = s;
                m.similar.push(sm);
            }
            m
        })
        .collect()
}

fn motif_text(m: &CMotif) -> String {
    let mut name = m.name.clone();
    if let Some(bg) = &m.best_guess {
        name.push_str(",BestGuess:");
        name.push_str(bg);
    }
    let mut s = format!(
        ">{}\t{}\t{}\t{}\t{}\t{}\n",
        m.cons, name, m.v, m.logp_text, m.gapinfo, m.stat
    );
    for row in &m.matrix {
        let _ = writeln!(
            s,
            "{}\t{}\t{}\t{}",
            row[0].text, row[1].text, row[2].text, row[3].text
        );
    }
    s
}

fn svg(m: &[Row]) -> String {
    svg_logo_cells(m.len(), |i, j| (m[i][j].v, m[i][j].text.as_str()))
}

fn stat<'a>(m: &'a CMotif, key: &str, default: &'a str) -> &'a str {
    m.stats.get(key).map(|s| s.as_str()).unwrap_or(default)
}

fn info_table(m: &CMotif, matrix_file: &str, rv_matrix_file: &str, fdr: bool) -> String {
    let lp = fmt_e3(m.logp);
    let mut s = String::new();
    s.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    let _ = writeln!(s, "<TR><TD>p-value:</TD><TD>{}</TD></TR>", m.pvalue);
    let _ = writeln!(s, "<TR><TD>log p-value:</TD><TD>{}</TD></TR>", lp);
    if fdr {
        let _ = writeln!(s, "<TR><TD>FDR:</TD><TD>{}</TD></TR>", m.fdr);
    }
    let _ = writeln!(
        s,
        "<TR><TD>Information Content per bp:</TD><TD>{}</TD></TR>",
        m.info
    );
    let _ = writeln!(
        s,
        "<TR><TD>Number of Target Sequences with motif</TD><TD>{}</TD></TR>",
        m.target_n
    );
    let _ = writeln!(
        s,
        "<TR><TD>Percentage of Target Sequences with motif</TD><TD>{}</TD></TR>",
        m.target_p
    );
    let _ = writeln!(
        s,
        "<TR><TD>Number of Background Sequences with motif</TD><TD>{}</TD></TR>",
        m.back_n
    );
    let _ = writeln!(
        s,
        "<TR><TD>Percentage of Background Sequences with motif</TD><TD>{}</TD></TR>",
        m.back_p
    );
    let _ = writeln!(
        s,
        "<TR><TD>Average Position of motif in Targets</TD><TD>{} +/- {}bp</TD></TR>",
        stat(m, "Tpos", "0"),
        stat(m, "Tstd", "0")
    );
    let _ = writeln!(
        s,
        "<TR><TD>Average Position of motif in Background</TD><TD>{} +/- {}bp</TD></TR>",
        stat(m, "Bpos", "0"),
        stat(m, "Bstd", "0")
    );
    let _ = writeln!(
        s,
        "<TR><TD>Strand Bias (log2 ratio + to - strand density)</TD><TD>{}</TD></TR>",
        stat(m, "StrandBias", "0")
    );
    let _ = writeln!(
        s,
        "<TR><TD>Multiplicity (# of sites on avg that occur together)</TD><TD>{}</TD></TR>",
        stat(m, "Multiplicity", "1")
    );
    let _ = writeln!(
        s,
        "<TR><TD>Motif File:</TD><TD><A target=\"_blank\" HREF=\"{}\">file (matrix)</A><BR/><A target=\"_blank\" HREF=\"{}\">reverse opposite</A></TD></TR>",
        matrix_file, rv_matrix_file
    );
    s
}

struct Match {
    known: usize,
    score: f64,
    offset: i32,
    rev: bool,
}

/// printFocusPage: details and best matches to known motifs.
/// Returns the page and sets `m.best_guess`.
fn focus_page(
    m: &mut CMotif,
    known: &[CMotif],
    known_nums: &[Num],
    n: usize,
    top_n: usize,
    norevopp: bool,
    fdr: bool,
    basic: bool,
    dir: &Path,
) -> io::Result<()> {
    let hr = dir.join("homerResults");
    let rv = revopp(m);
    fs::write(hr.join(format!("motif{}RV.motif", n)), motif_text(&rv))?;
    let mut f = String::new();
    let _ = writeln!(f, "<HTML><HEAD><TITLE>Motif {}</TITLE></HEAD>", n);
    let _ = writeln!(f, "<H2>Information for {} (Motif {})</H2>", m.name, n);
    let s1 = svg(&m.matrix);
    let _ = write!(f, "{}\n<BR>\n", s1);
    fs::write(hr.join(format!("motif{}.logo.svg", n)), &s1)?;
    let s2 = svg(&rv.matrix);
    let _ = write!(f, "Reverse Opposite:<BR/>{}<BR>\n", s2);
    fs::write(hr.join(format!("motif{}RV.logo.svg", n)), &s2)?;
    f.push_str(&info_table(
        m,
        &format!("motif{}.motif", n),
        &format!("motif{}RV.motif", n),
        fdr,
    ));
    let _ = writeln!(
        f,
        "<TR><TD>SVG Files for Logos:</TD><TD><A HREF=\"motif{}.logo.svg\">forward logo</A><BR/><A HREF=\"motif{}RV.logo.svg\">reverse opposite</A></TD></TR>",
        n, n
    );
    f.push_str("</TABLE>\n");
    if basic {
        f.push_str("<P></P>\n</BODY></HTML>\n");
        return fs::write(hr.join(format!("motif{}.info.html", n)), f);
    }

    // matchMotif
    let mn = Num::new(m);
    let mut matches: Vec<Match> = known_nums
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let (score, offset, rev) = compare(&mn, k, norevopp);
            Match {
                known: i,
                score,
                offset,
                rev,
            }
        })
        .collect();
    matches.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    if let Some(top) = matches.first() {
        m.best_guess = Some(format!("{}({:.3})", known[top.known].name, top.score));
    }
    f.push_str("<H3>Matches to Known Motifs</H3>\n");
    f.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    for (i, mt) in matches.iter().take(top_n).enumerate() {
        let rank = i + 1;
        let k = &known[mt.known];
        f.push_str("<TR><TD>\n");
        let _ = writeln!(f, "<H4>{}</H4>", k.name);
        f.push_str("<TABLE><TR><TD>\n<TABLE>\n");
        let _ = writeln!(f, "<TR><TD>Match Rank:</TD><TD>{}</TD></TR>", rank);
        let _ = writeln!(f, "<TR><TD>Score:</TD><TD>{:.2}</TD</TR>", mt.score);
        let _ = writeln!(f, "<TR><TD>Offset:</TD><TD>{}</TD</TR>", mt.offset);
        let mut orientation = "forward strand";
        let vis = if mt.rev {
            orientation = "reverse strand";
            let mut r = revopp(k);
            clean_up(&mut r);
            r
        } else {
            k.clone()
        };
        let pad = || -> Row {
            std::array::from_fn(|_| Cell {
                v: 0.25,
                text: "0.25".to_string(),
            })
        };
        let mut a1 = String::new();
        let mut a2 = String::new();
        let mut m1: Vec<Row> = Vec::new();
        let mut m2: Vec<Row> = Vec::new();
        if mt.offset < 0 {
            for _ in 0..-mt.offset {
                a1.push('-');
                m1.push(pad());
            }
        } else {
            for _ in 0..mt.offset {
                a2.push('-');
                m2.push(pad());
            }
        }
        a1.push_str(&m.cons);
        m1.extend(m.matrix.iter().cloned());
        a2.push_str(&vis.cons);
        m2.extend(vis.matrix.iter().cloned());
        while a1.len() > a2.len() {
            a2.push('-');
            m2.push(pad());
        }
        while a1.len() < a2.len() {
            a1.push('-');
            m1.push(pad());
        }
        let _ = writeln!(f, "<TR><TD>Orientation:</TD><TD>{}</TD></TR>", orientation);
        f.push_str("<TR><TD>Alignment:</TD><TD>");
        let _ = write!(f, "<FONT face=\"courier\">{}</FONT><BR>", a1);
        let _ = write!(f, "<FONT face=\"courier\">{}</FONT>", a2);
        f.push_str("</TD></TR></TABLE>\n</TD><TD>\n");
        let _ = write!(f, "{}\n<BR/>\n{}\n", svg(&m1), svg(&m2));
        f.push_str("</TD></TR></TABLE>\n</TD></TR>\n");
    }
    f.push_str("</TABLE>\n<P></P>\n</BODY></HTML>\n");
    fs::write(hr.join(format!("motif{}.info.html", n)), f)
}

/// printSimilarPage: the redundant motifs merged into this one.
fn similar_page(m: &CMotif, n: usize, dir: &Path, fdr: bool) -> io::Result<()> {
    let hr = dir.join("homerResults");
    let mut f = String::new();
    let _ = writeln!(f, "<HTML><HEAD><TITLE>motif{}</TITLE></HEAD>", n);
    let _ = writeln!(f, "<H2>Information for motif{}</H2>", n);
    let _ = write!(f, "{}<BR/>\n", svg(&m.matrix));
    let _ = write!(f, "Reverse Opposite:<BR/>{}<BR/>\n", svg(&revopp(m).matrix));
    f.push_str(&info_table(
        m,
        &format!("motif{}.motif", n),
        &format!("motif{}RV.motif", n),
        fdr,
    ));
    f.push_str("</TABLE>\n<H3>Similar de novo motifs found</H3>\n");
    f.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    f.push_str("<TR><TD>Rank</TD><TD>Match Score</TD><TD>Redundant Motif</TD><TD>P-value</TD><TD>log P-value</TD>");
    if fdr {
        f.push_str("<TD>FDR</TD>");
    }
    f.push_str("<TD>% of Targets</TD><TD>% of Background</TD><TD>Motif file</TD></TR>\n");
    // Perl's $mfdr carries over from the last homer2-format motif
    let mut last_fdr = m.fdr.clone();
    for (i, s) in m.similar.iter().enumerate() {
        let rank = i + 1;
        let file = format!("motif{}.similar{}.motif", n, rank);
        fs::write(hr.join(&file), motif_text(s))?;
        let _ = write!(
            f,
            "<TR><TD>{}</TD><TD>{:.3}</TD><TD>{}\n",
            rank,
            s.ms,
            svg(&s.matrix)
        );
        let pvalue = if s.homer2 {
            s.pvalue.clone()
        } else {
            fmt_e3(s.logp.exp())
        };
        let _ = write!(f, "</TD><TD>{}</TD><TD>{}</TD>", pvalue, s.logp_text);
        if s.homer2 {
            last_fdr = s.fdr.clone();
        }
        if fdr {
            let _ = write!(f, "<TD>{}</TD>", last_fdr);
        }
        let _ = write!(f, "<TD>{}</TD><TD>{}</TD>", s.target_p, s.back_p);
        let _ = writeln!(
            f,
            "<TD><A target=\"_blank\" HREF=\"{}\">motif file (matrix)</A></TD></TR>",
            file
        );
    }
    f.push_str("</TABLE>\n<P></P>\n</BODY></HTML>\n");
    fs::write(hr.join(format!("motif{}.similar.html", n)), f)
}

pub struct Options {
    pub reduce_thresh: f64,
    pub top_n: usize,
    pub norevopp: bool,
    /// -basic: no matching to known motifs and no similar-motif pages
    pub basic: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            reduce_thresh: 0.6,
            top_n: 10,
            norevopp: false,
            basic: false,
        }
    }
}

/// Write the de novo report into `dir`. `label` is the directory name shown
/// in page titles. Returns (motifs in, motifs kept, best match per motif).
pub fn write_report(
    motif_text_in: &str,
    known_text: &str,
    dir: &Path,
    label: &str,
    opt: &Options,
) -> io::Result<(usize, Vec<(String, String, String)>)> {
    let bad = |e: String| io::Error::new(io::ErrorKind::InvalidData, e);
    let raw = parse_motifs(motif_text_in).map_err(bad)?;
    if raw.is_empty() {
        return Ok((0, Vec::new()));
    }
    let known = parse_motifs(known_text).map_err(bad)?;

    // total sequence counts, estimated from the first well-supported motif
    let (mut nt, mut pt, mut nb, mut pb) = (0.0, 0.0, 0.0, 0.0);
    let mut i = 0;
    // homer2Flag == 2: the motifs carry FDRs
    let mut fdr = false;
    while i < raw.len() && (nb < 5.0 || pb < 0.01) {
        (nt, pt, nb, pb) = (0.0, 0.0, 0.0, 0.0);
        if raw[0].stat.starts_with("T:") && (!raw[i].stat.starts_with("T:") || raw[i].fdr != "NA") {
            // parseStr2 is skipped for these, leaving $mfdr = 1.0
            fdr = true;
        }
        if raw[i].stat.starts_with("T:") {
            nt = num(&raw[i].target_n);
            pt = num(&raw[i].target_p);
            nb = num(&raw[i].back_n);
            pb = num(&raw[i].back_p);
        }
        i += 1;
    }
    let min_percent = 0.005;
    let total_targets = (nt / (pt.max(min_percent) * 0.01) + 0.5).floor();
    let total_background = (nb / (pb.max(min_percent) * 0.01) + 0.5).floor();

    let n_raw = raw.len();
    let mut motifs = reduce(raw, opt.reduce_thresh, opt.norevopp);
    let hr = dir.join("homerResults");
    fs::create_dir_all(&hr)?;
    let known_nums: Vec<Num> = known.iter().map(Num::new).collect();
    motifs
        .par_iter_mut()
        .enumerate()
        .map(|(i, m)| {
            let n = i + 1;
            focus_page(
                m,
                &known,
                &known_nums,
                n,
                opt.top_n,
                opt.norevopp,
                fdr,
                opt.basic,
                dir,
            )?;
            fs::write(hr.join(format!("motif{}.motif", n)), motif_text(m))?;
            if opt.basic {
                return Ok(());
            }
            similar_page(m, n, dir, fdr)
        })
        .collect::<io::Result<Vec<()>>>()?;

    let mut main = String::new();
    let _ = writeln!(
        main,
        "<HTML><HEAD><TITLE>{} - Homer de novo Motif Results</TITLE></HEAD>",
        label
    );
    main.push_str("<BODY>\n");
    let _ = writeln!(
        main,
        "<H1>Homer <i>de novo</i> Motif Results ({})</H1>",
        label
    );
    main.push_str("<A HREF=\"nonRedundant.motifs\">Non-redundant Motif File of Results</A><BR/>\n");
    main.push_str("<A HREF=\"knownResults.html\">Known Motif Enrichment Results</A><BR/>\n");
    main.push_str("<A HREF=\"geneOntology.html\">Gene Ontology Enrichment Results</A><BR/>\n");
    main.push_str("If Homer is having trouble matching a motif to a known motif, try copy/pasting the matrix file into \n");
    main.push_str("<A HREF=\"http://www.benoslab.pitt.edu/stamp/\">STAMP</A><BR/>\n");
    main.push_str("More information on motif finding results: ");
    main.push_str("<A HREF=\"http://biowhat.ucsd.edu/homer/\">HOMER</A>\n");
    main.push_str(" | <A HREF=\"http://biowhat.ucsd.edu/homer/motif/index.html\">Description of Results</A>\n");
    main.push_str(
        " | <A HREF=\"http://biowhat.ucsd.edu/homer/motif/practicalTips.html\">Tips</A>\n",
    );
    main.push_str("<BR/>\n");
    let _ = writeln!(
        main,
        "Total target sequences = {}<BR/>",
        perl_num(total_targets)
    );
    let _ = writeln!(
        main,
        "Total background sequences = {}<BR/>",
        perl_num(total_background)
    );
    main.push_str("<FONT color=\"red\">* - possible false positive</FONT><BR/>\n");
    main.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    main.push_str("<TR><TD>Rank</TD><TD>Motif</TD><TD>P-value</TD><TD>log P-pvalue</TD>");
    if fdr {
        main.push_str("<TD>q-value/FDR</TD>");
    }
    main.push_str("<TD>% of Targets</TD><TD>% of Background</TD>\n<TD>STD(Bg STD)</TD>\n<TD>Best Match/Details</TD><TD>Motif File</TD></TR>\n");
    let mut non_redundant = String::new();
    let mut summary = Vec::new();
    for (i, m) in motifs.iter().enumerate() {
        let n = i + 1;
        non_redundant.push_str(&motif_text(m));
        let _ = write!(main, "<TR><TD>{}\n", n);
        let star = if fdr {
            num(&m.fdr) > 0.10
        } else {
            num(&m.pvalue) > 1e-12
        };
        if star {
            main.push_str("<FONT color=\"red\">*</FONT>");
        }
        let best = m.best_guess.clone().unwrap_or_else(|| m.name.clone());
        let _ = write!(main, "</TD><TD>{}</TD>", svg(&m.matrix));
        let _ = write!(main, "<TD>{}</TD><TD>{}</TD>", m.pvalue, fmt_e3(m.logp));
        if fdr {
            let _ = write!(main, "<TD>{}</TD>", m.fdr);
        }
        let _ = write!(main, "<TD>{}</TD><TD>{}</TD>", m.target_p, m.back_p);
        let _ = write!(
            main,
            "<TD>{}bp ({}bp)</TD>",
            stat(m, "Tstd", "0"),
            stat(m, "Bstd", "0")
        );
        let _ = write!(
            main,
            "<TD>{}<BR/><A target=\"_blank\" HREF=\"homerResults/motif{}.info.html\">More Information</A>",
            best, n
        );
        if !opt.basic {
            let _ = write!(
                main,
                " | <A target=\"blank\" HREF=\"homerResults/motif{}.similar.html\">Similar Motifs Found</A>",
                n
            );
        }
        let _ = writeln!(
            main,
            "</TD><TD><A target=\"_blank\" HREF=\"homerResults/motif{}.motif\">motif file (matrix)</A></TD></TR>",
            n
        );
        summary.push((m.name.clone(), m.pvalue.clone(), best));
    }
    main.push_str("</TABLE>\n<P></P>\n</BODY></HTML>\n");
    fs::write(dir.join("homerResults.html"), main)?;
    // compareMotifs.pl appends each motif to nonRedundant.motifs, so a
    // rerun into the same directory (findMotifs.pl -reuse) adds to it
    {
        use std::io::Write;
        fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(dir.join("nonRedundant.motifs"))?
            .write_all(non_redundant.as_bytes())?;
    }
    Ok((n_raw, summary))
}
