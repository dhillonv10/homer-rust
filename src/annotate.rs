//! Peak annotation (HOMER's `annotatePeaks.pl` with a custom genome and a
//! GTF file): nearest TSS, the genomic feature each peak centre falls in,
//! gene details from the GTF attributes, tag counts from tag directories,
//! motif instances and CpG/GC content.
//!
//! Gene annotation comes from `-gtf`, `-gff` or `-gff3` (read as
//! `parseGTF.pl` reads them) or, for an installed genome given by name
//! (found through `$HOMER`), from its package (`<genome>.tss`,
//! `.basic.annotation`, `.full.annotation`, organism files in
//! `data/accession`). `-cTSS <peak file>` replaces the TSS set used for
//! the nearest-gene columns with the midpoints of the file's regions.
//!
//! HOMER does this by chaining `bed2pos.pl`, `cleanUpPeakFile.pl`,
//! `adjustPeakFile.pl`, `parseGTF.pl`, `annotateRelativePosition.pl`,
//! `assignGenomeAnnotation`, `getPeakTags`, `homerTools` and `homer2`; the
//! steps here follow those programs one by one.
//!
//! Three things in HOMER depend on Perl's randomised hash order and so
//! differ between two runs of HOMER itself: the order of rows with equal
//! scores, which promoter is reported when several share a TSS position,
//! and which transcript fills the gene columns of a gene with several
//! transcripts. Here those are fixed: input order, the first/last
//! transcript in ID order as HOMER's scan would meet them, and the last
//! transcript in GTF order.

use crate::findpeaks::{self, TagSet};
use crate::genome::Genome;
use crate::known;
use crate::motif;
use crate::scan;
use crate::seq::{Seq, SeqSet, Strand};
use crate::stats;
use crate::tags::chr_cmp;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::fs;
use std::io::{self, Write};

fn fail(msg: &str) -> ! {
    eprintln!("!!! {}", msg);
    std::process::exit(1);
}

/// Perl `split /\t/`: trailing empty fields are dropped.
pub(crate) fn psplit(line: &str, sep: char) -> Vec<&str> {
    let mut v: Vec<&str> = line.split(sep).collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

fn all_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit())
}

/// A string as Perl uses it in arithmetic: the longest numeric prefix.
pub(crate) fn perl_num(s: &str) -> f64 {
    let b = s.trim_start().as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - d0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        digits += i - f0;
    }
    if digits == 0 {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_digit() {
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    std::str::from_utf8(&b[..i])
        .ok()
        .and_then(|t| t.parse().ok())
        .unwrap_or(0.0)
}

fn perl_int(s: &str) -> i64 {
    perl_num(s) as i64
}

/// A number as Perl prints it (`%.15g`).
pub fn perl_fmt(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    if !v.is_finite() {
        return if v.is_nan() {
            "NaN".into()
        } else if v > 0.0 {
            "Inf".into()
        } else {
            "-Inf".into()
        };
    }
    let e = format!("{:.14e}", v);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let trimmed = digits.trim_end_matches('0');
    let trimmed = if trimmed.is_empty() { "0" } else { trimmed };
    let mut out = String::new();
    if neg {
        out.push('-');
    }
    if exp < -4 || exp >= 15 {
        out.push_str(&trimmed[..1]);
        if trimmed.len() > 1 {
            out.push('.');
            out.push_str(&trimmed[1..]);
        }
        out.push_str(&format!(
            "e{}{:02}",
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        ));
    } else if exp < 0 {
        out.push_str("0.");
        for _ in 0..(-exp - 1) {
            out.push('0');
        }
        out.push_str(trimmed);
    } else {
        let int_len = exp as usize + 1;
        if trimmed.len() <= int_len {
            out.push_str(trimmed);
            for _ in trimmed.len()..int_len {
                out.push('0');
            }
        } else {
            out.push_str(&trimmed[..int_len]);
            out.push('.');
            out.push_str(&trimmed[int_len..]);
        }
    }
    out
}

// ---------------------------------------------------------------------
// Peak file preparation
// ---------------------------------------------------------------------

/// `bed2pos.pl -check -unique`.
fn bed2pos(text: &str) -> Vec<Vec<String>> {
    let mut out = Vec::new();
    let mut names: HashMap<String, ()> = HashMap::new();
    let mut dup: HashMap<String, u32> = HashMap::new();
    let mut id = 1u64;
    for raw in text.lines() {
        let line_owned = raw.replace('\r', "");
        let line = psplit(&line_owned, '\t');
        if line.len() < 3 {
            continue;
        }
        let first = line[0].trim_start();
        if first.starts_with("browser") || first.starts_with("track") || first.starts_with('#') {
            continue;
        }
        let mut pos_format = false;
        let mut name = id.to_string();
        if line.len() > 4 {
            let strand_ok =
                line[4].len() == 1 && matches!(line[4].as_bytes()[0], b'0' | b'1' | b'+'..=b'.');
            if all_digits(line[2]) && all_digits(line[3]) && strand_ok {
                pos_format = true;
                name = line[0].to_string();
            } else if all_digits(line[1]) && all_digits(line[2]) {
            } else {
                continue;
            }
        }
        let mut fields: Vec<String> = Vec::new();
        if !pos_format {
            let mut dir = "+";
            let mut v = "0".to_string();
            let start = perl_int(line[1]) + 1;
            let end = line[2];
            if line.len() > 3 {
                match line[3] {
                    "-" => dir = "-",
                    "+" | "." => dir = "+",
                    other => name = other.to_string(),
                }
            } else {
                id += 1;
            }
            if line.len() > 4
                && !line[4].is_empty()
                && line[4]
                    .bytes()
                    .all(|c| c.is_ascii_digit() || matches!(c, b'.' | b'-' | b'+' | 0x1b))
            {
                v = line[4].to_string();
            }
            if line.len() > 5 {
                match line[5] {
                    "+" | "." => dir = "+",
                    "-" => dir = "-",
                    _ => {}
                }
            }
            fields.push(String::new());
            fields.push(line[0].to_string());
            fields.push(start.to_string());
            fields.push(end.to_string());
            fields.push(dir.to_string());
            fields.push(v);
        } else {
            for f in &line {
                fields.push(f.to_string());
            }
        }
        if names.contains_key(&name) {
            let c = dup.entry(name.clone()).and_modify(|c| *c += 1).or_insert(2);
            name = format!("{}-{}", name, c);
            names.insert(name.clone(), ());
        } else {
            names.insert(name.clone(), ());
        }
        fields[0] = name;
        out.push(fields);
    }
    out
}

/// `cleanUpPeakFile.pl`: rename any names that are still duplicated.
fn clean_up(rows: &mut [Vec<String>]) {
    let mut ids: HashMap<String, ()> = HashMap::new();
    let mut counts: HashMap<String, u32> = HashMap::new();
    for r in rows.iter_mut() {
        let id = r[0].clone();
        let mut nid = id.clone();
        if ids.contains_key(&id) {
            nid = format!("{}-Dup{}", id, counts.get(&id).copied().unwrap_or(0));
        }
        ids.insert(nid.clone(), ());
        *counts.entry(id).or_insert(0) += 1;
        r[0] = nid;
    }
}

/// `adjustPeakFile.pl -size <size> -move <mv>`.
fn adjust(rows: Vec<Vec<String>>, size_arg: i64, mv: i64) -> Vec<Vec<String>> {
    let size = size_arg + 1;
    let half = (size - 1).div_euclid(2);
    let mut out = Vec::new();
    for mut line in rows {
        if line[0].starts_with('#') || line.len() < 5 || !all_digits(&line[2]) {
            continue;
        }
        for f in line.iter_mut() {
            *f = f.trim().to_string();
        }
        let mut s = perl_int(&line[2]);
        let mut e = perl_int(&line[3]);
        let mut strand = line[4].clone();
        if strand == "0" {
            strand = "+".into();
        } else if strand == "1" {
            strand = "-".into();
        }
        let minus = strand == "-";
        if minus {
            s -= mv;
            e -= mv;
        } else {
            s += mv;
            e += mv;
        }
        let sum = s + e;
        let mut center = sum.div_euclid(2);
        if minus && sum.rem_euclid(2) != 0 {
            center += 1;
        }
        s = center - half;
        e = s + size - 1;
        if minus {
            e = center + half;
            s = e - size + 1;
        }
        if e < s {
            continue;
        }
        let mut r = vec![
            line[0].clone(),
            line[1].clone(),
            s.to_string(),
            e.to_string(),
            strand,
        ];
        r.extend(line.into_iter().skip(5));
        out.push(r);
    }
    out
}

struct Row {
    id: String,
    chr: String,
    start: String,
    end: String,
    s: i64,
    e: i64,
    minus: bool,
    v: String,
    fdr: String,
    /// Strand as `PeakLibrary::readPeakFile` reads it; None when it would
    /// skip the line.
    lib_strand: Option<u8>,
    tss: String,
    tss_dist: String,
    ann: String,
    fullann: String,
    cpg: String,
    gc: String,
}

fn check_int(s: &str) -> bool {
    s.bytes().all(|c| c >= 45 && c != 46 && c != 47 && c <= 57)
}

fn check_strand(s: &str) -> Option<u8> {
    match s {
        "0" | "+" | "." => Some(0),
        "1" | "-" => Some(1),
        _ => None,
    }
}

fn read_rows(pos: &[Vec<String>]) -> Vec<Row> {
    let mut rows = Vec::new();
    for line in pos {
        if line[0].starts_with('#') {
            continue;
        }
        let get = |i: usize| line.get(i).map(|s| s.as_str()).unwrap_or("");
        let start = get(2);
        if start
            .chars()
            .next()
            .is_some_and(|c| !(c.is_ascii_digit() || c == '-' || c == '.'))
        {
            continue;
        }
        let end = get(3);
        let minus = get(4) == "-" || get(4) == "1";
        // readPeakFile's view of the same line
        let mut lib_strand = None;
        let c2 = get(2).bytes().next();
        if line.len() >= 4
            && c2.is_some_and(|c| c == b'-' || c.is_ascii_digit())
            && check_int(get(2))
            && check_int(get(3))
        {
            if line.len() == 4 {
                lib_strand = Some(0);
            } else {
                lib_strand = check_strand(get(4));
            }
        }
        rows.push(Row {
            id: line[0].clone(),
            chr: get(1).to_string(),
            start: start.to_string(),
            end: end.to_string(),
            s: perl_int(start),
            e: perl_int(end),
            minus,
            v: if line.len() > 5 {
                line[5].clone()
            } else {
                "0".into()
            },
            fdr: if line.len() > 6 {
                line[6].clone()
            } else {
                "NA".into()
            },
            lib_strand,
            tss: "NA".into(),
            tss_dist: "NA".into(),
            ann: "NA".into(),
            fullann: "NA".into(),
            cpg: "NA".into(),
            gc: "NA".into(),
        });
    }
    rows
}

// ---------------------------------------------------------------------
// GTF
// ---------------------------------------------------------------------

pub(crate) struct GtfLine {
    pub(crate) g: String,
    pub(crate) t: String,
    pub(crate) c: String,
    pub(crate) s: i64,
    pub(crate) e: i64,
    pub(crate) score: String,
    pub(crate) d: String,
    pub(crate) typ: String,
}

/// The attributes `annotatePeaks.pl` reads from the table that
/// `parseGTF.pl anntable` writes.
#[derive(Default, Clone)]
pub(crate) struct AttrRow {
    pub(crate) gene_name: String,
    pub(crate) gene_type: String,
    pub(crate) gene_biotype: String,
    pub(crate) transcript_type: String,
    pub(crate) transcript_biotype: String,
    pub(crate) transcript_id: String,
    pub(crate) gene_id: String,
    pub(crate) transcript_name: String,
    /// which of the attributes above the file gave, in that order
    pub(crate) has: [bool; 8],
}

pub(crate) struct Gtf {
    pub(crate) lines: Vec<GtfLine>,
    pub(crate) gid_map: HashMap<String, String>,
    /// attribute rows by ID, in order of first appearance
    pub(crate) table_ids: Vec<String>,
    pub(crate) table: HashMap<String, AttrRow>,
}

/// How `parseGTF.pl` reads the annotation file: GTF (default), `-gff`
/// (the whole 9th column is the transcript and gene ID) or `-gff3`
/// (`key=value` attributes; `Parent`, else `ID`, names the transcript).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum GtfFormat {
    Gtf,
    Gff,
    Gff3,
}

pub(crate) fn read_gtf(path: &str, gid_flag: bool) -> io::Result<Gtf> {
    read_gtf_fmt(path, gid_flag, GtfFormat::Gtf)
}

pub(crate) fn read_gtf_fmt(path: &str, gid_flag: bool, fmt: GtfFormat) -> io::Result<Gtf> {
    let gff3 = fmt == GtfFormat::Gff3;
    let bytes = fs::read(path)?;
    let text = String::from_utf8_lossy(&bytes);
    let mut g = Gtf {
        lines: Vec::new(),
        gid_map: HashMap::new(),
        table_ids: Vec::new(),
        table: HashMap::new(),
    };
    for raw in text.lines() {
        let owned;
        let l = if raw.contains('\r') {
            owned = raw.replace('\r', "");
            owned.as_str()
        } else {
            raw
        };
        if l.starts_with('#') || l.starts_with("track") || l.starts_with("browser") {
            continue;
        }
        let line = psplit(l, '\t');
        if line.len() < 9 {
            continue;
        }
        let strand = if line[6] == "." { "+" } else { line[6] };
        if fmt == GtfFormat::Gff {
            // -gff: no attributes, the 9th column is the ID
            let id = line[8].to_string();
            if !g.table.contains_key(&id) {
                g.table_ids.push(id.clone());
                g.table.insert(id.clone(), AttrRow::default());
            }
            if line[2] != "exon" {
                continue;
            }
            g.gid_map.insert(id.clone(), id.clone());
            g.lines.push(GtfLine {
                g: id.clone(),
                t: id,
                c: line[0].to_string(),
                s: perl_int(line[3]),
                e: perl_int(line[4]),
                score: line[5].to_string(),
                d: strand.to_string(),
                typ: String::new(),
            });
            continue;
        }
        let mut gid = String::new();
        let mut tid = String::new();
        let mut typ = String::new();
        let mut att_id = String::new();
        let mut tgid = String::new();
        let mut ttid = String::new();
        let mut row = AttrRow::default();
        let mut set = [false; 8];
        for att in psplit(line[8], ';') {
            let att = att.trim_start();
            let pair = psplit(att, if gff3 { '=' } else { ' ' });
            if pair.len() < 2 {
                continue;
            }
            let val: String = pair[1].chars().filter(|&c| c != '"').collect();
            // gene model view
            match pair[0] {
                "gene_id" => gid = val.clone(),
                "transcript_id" => tid = val.clone(),
                "Parent" if gff3 => {
                    gid = val.clone();
                    tid = val.clone();
                }
                "ID" if gff3 => att_id = val.clone(),
                "gene_type" | "gene_biotype" => typ = val.clone(),
                "transcript_type" | "transcript_biotype" if typ.is_empty() => typ = val.clone(),
                _ => {}
            }
            // attribute table view
            match pair[0] {
                "gene_id" => {
                    tgid = val.clone();
                    row.gene_id = val;
                    set[6] = true;
                }
                "transcript_id" => {
                    ttid = val.clone();
                    row.transcript_id = val;
                    set[5] = true;
                }
                "ID" if gff3 => {
                    tgid = val.clone();
                    ttid = val;
                }
                "gene_name" => {
                    row.gene_name = val;
                    set[0] = true;
                }
                "gene_type" => {
                    row.gene_type = val;
                    set[1] = true;
                }
                "gene_biotype" => {
                    row.gene_biotype = val;
                    set[2] = true;
                }
                "transcript_type" => {
                    row.transcript_type = val;
                    set[3] = true;
                }
                "transcript_biotype" => {
                    row.transcript_biotype = val;
                    set[4] = true;
                }
                "transcript_name" => {
                    row.transcript_name = val;
                    set[7] = true;
                }
                _ => {}
            }
        }
        let id = if gid_flag { tgid } else { ttid };
        let entry = match g.table.get_mut(&id) {
            Some(e) => e,
            None => {
                g.table_ids.push(id.clone());
                g.table.entry(id).or_default()
            }
        };
        if set[0] {
            entry.gene_name = row.gene_name;
        }
        if set[1] {
            entry.gene_type = row.gene_type;
        }
        if set[2] {
            entry.gene_biotype = row.gene_biotype;
        }
        if set[3] {
            entry.transcript_type = row.transcript_type;
        }
        if set[4] {
            entry.transcript_biotype = row.transcript_biotype;
        }
        if set[5] {
            entry.transcript_id = row.transcript_id;
        }
        if set[6] {
            entry.gene_id = row.gene_id;
        }
        if set[7] {
            entry.transcript_name = row.transcript_name;
        }
        for (h, s) in entry.has.iter_mut().zip(set) {
            *h |= s;
        }

        if line[2] != "exon" {
            continue;
        }
        if gff3 {
            // one line per parent (Parent=a,b); with none, the line's own ID
            let mut ids: Vec<String> = if gid.contains(',') {
                gid.split(',')
                    .filter(|s| !s.is_empty())
                    .map(String::from)
                    .collect()
            } else if gid.is_empty() {
                Vec::new()
            } else {
                vec![gid.clone()]
            };
            if ids.is_empty() {
                if att_id.is_empty() {
                    continue;
                }
                ids.push(att_id);
            }
            for id in ids {
                g.gid_map.insert(id.clone(), id.clone());
                g.lines.push(GtfLine {
                    g: id.clone(),
                    t: id,
                    c: line[0].to_string(),
                    s: perl_int(line[3]),
                    e: perl_int(line[4]),
                    score: line[5].to_string(),
                    d: strand.to_string(),
                    typ: typ.clone(),
                });
            }
            continue;
        }
        if !gid.is_empty() && tid.is_empty() {
            tid = gid.clone();
        }
        if gid.is_empty() && !tid.is_empty() {
            gid = tid.clone();
        }
        g.gid_map.insert(tid.clone(), gid.clone());
        g.lines.push(GtfLine {
            g: gid,
            t: tid,
            c: line[0].to_string(),
            s: perl_int(line[3]),
            e: perl_int(line[4]),
            score: line[5].to_string(),
            d: strand.to_string(),
            typ,
        });
    }
    g.lines.sort_by(|a, b| {
        a.c.as_bytes()
            .cmp(b.c.as_bytes())
            .then_with(|| a.g.as_bytes().cmp(b.g.as_bytes()))
            .then_with(|| a.t.as_bytes().cmp(b.t.as_bytes()))
            .then(a.s.cmp(&b.s))
            .then(a.e.cmp(&b.e))
    });
    Ok(g)
}

pub(crate) struct Gene {
    pub(crate) c: String,
    pub(crate) d: String,
    pub(crate) s: i64,
    pub(crate) e: i64,
    pub(crate) exons: Vec<(i64, i64)>,
    pub(crate) introns: Vec<(i64, i64)>,
    pub(crate) typ: String,
}

/// Transcript models as `parseGTF.pl` builds them, keyed (and so ordered)
/// by ID; a transcript ID met again elsewhere pushes the earlier one aside
/// under a `-HOMER<n>` name.
pub(crate) fn gene_models(gtf: &Gtf) -> BTreeMap<String, Gene> {
    let mut genes: BTreeMap<String, Gene> = BTreeMap::new();
    let mut gnames: HashMap<String, u32> = HashMap::new();
    let mut cur: Option<&str> = None;
    for l in &gtf.lines {
        let id = l.t.as_str();
        if let Some(g) = genes.get(id) {
            if g.c == l.c && g.d != l.d {
                continue;
            }
        }
        if cur != Some(id) && !(cur.is_none() && id.is_empty()) {
            if let Some(old) = genes.remove(id) {
                let n = gnames.entry(id.to_string()).or_insert(1);
                *n += 1;
                genes.insert(format!("{}-HOMER{}", id, n), old);
            } else {
                gnames.insert(id.to_string(), 1);
            }
            genes.insert(
                id.to_string(),
                Gene {
                    c: l.c.clone(),
                    d: l.d.clone(),
                    s: l.s,
                    e: l.e,
                    exons: Vec::new(),
                    introns: Vec::new(),
                    typ: l.typ.clone(),
                },
            );
        }
        let g = genes.entry(id.to_string()).or_insert_with(|| Gene {
            c: l.c.clone(),
            d: l.d.clone(),
            s: l.s,
            e: l.e,
            exons: Vec::new(),
            introns: Vec::new(),
            typ: l.typ.clone(),
        });
        if g.s > l.s {
            g.s = l.s;
        }
        if g.e < l.e {
            g.e = l.e;
        }
        if let Some(&(_, prev_end)) = g.exons.last() {
            g.introns.push((prev_end, l.s));
        }
        g.exons.push((l.s, l.e));
        cur = Some(id);
    }
    genes
}

struct AnnEntry {
    name: String,
    chr: String,
    s: i64,
    e: i64,
    minus: bool,
    code: String,
}

/// `parseGTF.pl <gtf> ann` (or `anntype` with `with_type`).
fn ann_entries(
    genes: &BTreeMap<String, Gene>,
    gtf: &Gtf,
    gid_flag: bool,
    with_type: bool,
) -> Vec<AnnEntry> {
    let mut names: HashMap<String, u32> = HashMap::new();
    let mut check = |name: String| -> String {
        match names.get_mut(&name) {
            Some(n) => {
                *n += 1;
                format!("{}-HOMER{}", name, n)
            }
            None => {
                names.insert(name.clone(), 1);
                name
            }
        }
    };
    let print_id = |id: &str| -> String {
        if gid_flag {
            gtf.gid_map.get(id).cloned().unwrap_or_default()
        } else {
            id.to_string()
        }
    };
    let label = |typ: &str, what: &str| -> (String, String) {
        // (name prefix, code)
        let short = match what {
            "promoter-TSS" => "P",
            "TTS" => "TTS",
            "exon" => "E",
            _ => "I",
        };
        if with_type {
            let code_word = if what == "promoter-TSS" {
                "promoter"
            } else {
                what
            };
            (
                format!("{}-{}", typ, what),
                format!("{}-{}", typ, code_word),
            )
        } else {
            (what.to_string(), short.to_string())
        }
    };
    let mut out = Vec::new();
    for (id, g) in genes {
        let minus = g.d == "-";
        let (s, e) = if minus {
            (g.e - 100, g.e + 1000)
        } else {
            (g.s - 1000, g.s + 100)
        };
        let (pre, code) = label(&g.typ, "promoter-TSS");
        out.push(AnnEntry {
            name: check(format!("{} ({})", pre, print_id(id))),
            chr: g.c.clone(),
            s,
            e,
            minus,
            code,
        });
    }
    for (id, g) in genes {
        let minus = g.d == "-";
        let (s, e) = if minus {
            (g.s - 1000, g.s + 100)
        } else {
            (g.e - 100, g.e + 1000)
        };
        let (pre, code) = label(&g.typ, "TTS");
        out.push(AnnEntry {
            name: check(format!("{} ({})", pre, print_id(id))),
            chr: g.c.clone(),
            s,
            e,
            minus,
            code,
        });
    }
    for (id, g) in genes {
        let minus = g.d == "-";
        let n = g.exons.len();
        let pid = print_id(id);
        for (i, &(s, e)) in g.exons.iter().enumerate() {
            let num = if minus { n - i } else { i + 1 };
            let (pre, code) = label(&g.typ, "exon");
            out.push(AnnEntry {
                name: check(format!("{} ({}, exon {} of {})", pre, pid, num, n)),
                chr: g.c.clone(),
                s,
                e,
                minus,
                code,
            });
        }
    }
    for (id, g) in genes {
        let minus = g.d == "-";
        let n = g.exons.len();
        if n < 2 {
            continue;
        }
        let pid = print_id(id);
        for i in 0..n - 1 {
            let num = if minus { n - i - 1 } else { i + 1 };
            let (s, e) = g.introns[i];
            let (pre, code) = label(&g.typ, "intron");
            out.push(AnnEntry {
                name: check(format!("{} ({}, intron {} of {})", pre, pid, num, n - 1)),
                chr: g.c.clone(),
                s,
                e,
                minus,
                code,
            });
        }
    }
    out
}

// ---------------------------------------------------------------------
// assignGenomeAnnotation
// ---------------------------------------------------------------------

#[derive(Clone, Copy)]
struct AP {
    name: u32,
    code: u32,
    start: i32,
    end: i32,
    ts: i32,
    te: i32,
    strand: u8,
    prio: u32,
}

fn ap_cmp(a: &AP, b: &AP) -> std::cmp::Ordering {
    a.ts.cmp(&b.ts)
        .then(a.te.cmp(&b.te))
        .then(a.strand.cmp(&b.strand))
}

/// ChrPeaks::prioritizeAnnotations: cut overlapping annotations so that
/// each stretch keeps the annotation listed first in the file.
fn prioritize_chr(mut peaks: Vec<AP>) -> Vec<AP> {
    peaks.sort_by(ap_cmp);
    let mut out: Vec<AP> = Vec::with_capacity(peaks.len() * 2);
    let mut active: Vec<AP> = Vec::new();
    let mut still: Vec<AP> = Vec::new();
    let emit = |out: &mut Vec<AP>, a: AP| {
        if a.end - a.start >= 0 {
            out.push(AP {
                ts: a.start,
                te: a.end,
                ..a
            });
        }
    };
    let copy = |a: &AP| AP {
        ts: a.start,
        te: a.end,
        ..*a
    };
    for &p in &peaks {
        let mut cur = p;
        let original_start = cur.start;
        still.clear();
        let mut skip = false;
        for &a0 in &active {
            let mut a = a0;
            if a.end < original_start {
                emit(&mut out, a);
            } else if a.end < cur.start {
                still.push(a);
            } else if a.end <= cur.end {
                if a.start >= cur.start {
                    if a.prio < cur.prio {
                        let mut sub = copy(&cur);
                        sub.end = a.start - 1;
                        still.push(sub);
                        cur.start = a.end + 1;
                        still.push(a);
                    }
                } else if a.prio < cur.prio {
                    cur.start = a.end + 1;
                    still.push(a);
                } else {
                    a.end = cur.start - 1;
                    still.push(a);
                }
            } else if a.start < cur.start {
                if a.prio < cur.prio {
                    skip = true;
                    still.push(a);
                } else {
                    let mut sub = copy(&a);
                    sub.end = cur.start - 1;
                    still.push(sub);
                    a.start = cur.end + 1;
                    still.push(a);
                }
            } else if a.start <= cur.end {
                if a.prio < cur.prio {
                    cur.end = a.start - 1;
                    still.push(a);
                } else {
                    a.start = cur.end + 1;
                    still.push(a);
                }
            } else {
                still.push(a);
            }
        }
        if !skip {
            still.push(cur);
        }
        std::mem::swap(&mut active, &mut still);
        active.sort_by(ap_cmp);
    }
    for &a in &active {
        emit(&mut out, a);
    }
    out.sort_by(ap_cmp);
    out
}

struct AnnLib {
    names: Vec<String>,
    codes: Vec<String>,
    chrs: HashMap<String, Vec<AP>>,
}

/// `assignGenomeAnnotation <ann> <ann> -prioritize`: read the annotation
/// file, add an intergenic stretch to every chromosome and prioritise.
fn build_annotations(entries: Vec<AnnEntry>) -> AnnLib {
    let mut names = Vec::with_capacity(entries.len() + 1);
    let mut codes: Vec<String> = Vec::new();
    let mut code_ix: HashMap<String, u32> = HashMap::new();
    let mut raw: HashMap<String, Vec<AP>> = HashMap::new();
    let mut priority = 0u32;
    for e in entries {
        if !e.code.starts_with('I') {
            priority += 1;
        }
        let code = *code_ix.entry(e.code.clone()).or_insert_with(|| {
            codes.push(e.code.clone());
            codes.len() as u32 - 1
        });
        let (s, en) = (e.s as i32, e.e as i32);
        raw.entry(e.chr).or_default().push(AP {
            name: names.len() as u32,
            code,
            start: s,
            end: en,
            ts: s,
            te: en,
            strand: e.minus as u8,
            prio: priority,
        });
        names.push(e.name);
    }
    let n_code = *code_ix.entry("N".into()).or_insert_with(|| {
        codes.push("N".into());
        codes.len() as u32 - 1
    });
    let inter = names.len() as u32;
    names.push("Intergenic".into());
    let chrs: HashMap<String, Vec<AP>> = raw
        .into_par_iter()
        .map(|(chr, mut v)| {
            v.push(AP {
                name: inter,
                code: n_code,
                start: 1,
                end: 1_500_000_000,
                ts: 1,
                te: 1_500_000_000,
                strand: 0,
                prio: 1_900_000_000,
            });
            (chr, prioritize_chr(v))
        })
        .collect();
    AnnLib { names, codes, chrs }
}

fn strip_dash_number(s: &str) -> &str {
    let b = s.as_bytes();
    let mut i = b.len();
    while i > 0 && b[i - 1].is_ascii_digit() {
        i -= 1;
    }
    if i == b.len() || i == 0 || b[i - 1] != b'-' {
        return s;
    }
    while i > 0 && b[i - 1] == b'-' {
        i -= 1;
    }
    &s[..i]
}

fn strip_homer_number(s: &str) -> &str {
    let b = s.as_bytes();
    let mut i = b.len();
    while i > 0 && b[i - 1].is_ascii_digit() {
        i -= 1;
    }
    if i == b.len() {
        return s;
    }
    match s[..i].strip_suffix("-HOMER") {
        Some(t) => t,
        None => s,
    }
}

fn ilogbinomial(n: u32, k: u32, r: f64, big_n: u32) -> f64 {
    let llimit = 1.0 / big_n as f64;
    let hlimit = (big_n as f64 - 1.0) / big_n as f64;
    let r = 1.0 - r.clamp(llimit, hlimit);
    let k = n.wrapping_sub(k);
    if k == 0 {
        return 0.0;
    }
    stats::logbetai(k as f64, n.wrapping_sub(k).wrapping_add(1) as f64, r)
}

/// `assignGenomeAnnotation <peaks> <annotations> -ann .. -stats ..`: the
/// annotation the centre of each peak falls in, and the enrichment table.
fn assign(rows: &[Row], lib: &AnnLib) -> (Vec<Option<u32>>, String) {
    let mut by_chr: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, r) in rows.iter().enumerate() {
        if r.lib_strand.is_some() {
            by_chr.entry(r.chr.as_str()).or_default().push(i);
        }
    }
    let mut chr_names: Vec<&str> = by_chr.keys().copied().collect();
    chr_names.sort_by(|a, b| chr_cmp(a, b));
    let mut result: Vec<Option<u32>> = vec![None; rows.len()];
    let mut counts = vec![0.0f64; lib.codes.len()];
    let mut size_keys: Vec<u32> = Vec::new();
    let mut sizes = vec![0.0f64; lib.codes.len()];
    let mut seen = vec![false; lib.codes.len()];
    for chr in chr_names {
        let Some(ann) = lib.chrs.get(chr) else {
            continue;
        };
        let idx = by_chr.get_mut(chr).unwrap();
        idx.sort_by(|&a, &b| {
            let (x, y) = (&rows[a], &rows[b]);
            (x.s as i32)
                .cmp(&(y.s as i32))
                .then((x.e as i32).cmp(&(y.e as i32)))
                .then(x.lib_strand.cmp(&y.lib_strand))
        });
        let mut ann_index = 0usize;
        for &i in idx.iter() {
            let (start, end) = (rows[i].s as i32, rows[i].e as i32);
            let p = ((start as i64 + end as i64) / 2) as i32;
            let mut last_end = -1;
            let mut j = ann_index;
            while j < ann.len() {
                let a = &ann[j];
                if a.end > last_end {
                    last_end = a.end;
                }
                if last_end < start {
                    ann_index += 1;
                }
                if p <= a.end && p >= a.start {
                    counts[a.code as usize] += 1.0;
                    result[i] = Some(a.name);
                    break;
                }
                j += 1;
            }
        }
        for a in ann {
            let s = a.end - a.start + 1;
            if s < 1 || a.start < 0 || a.end > 1_400_000_000 {
                continue;
            }
            if !seen[a.code as usize] {
                seen[a.code as usize] = true;
                size_keys.push(a.code);
            }
            sizes[a.code as usize] += s as f64;
        }
    }
    let order = findpeaks::table_order(
        size_keys.iter().map(|&c| lib.codes[c as usize].as_str()),
        findpeaks::COUNT_TABLE,
    );
    let mut text = String::from(
        "Annotation\tNumber of peaks\tTotal size (bp)\tLog2 Ratio (obs/exp)\tLogP enrichment (+values depleted)\n",
    );
    let mut total_size = 0.0;
    let mut total_regions = 0.0;
    for &c in &size_keys {
        total_size += sizes[c as usize];
        total_regions += counts[c as usize];
    }
    if total_size < 0.001 {
        total_size = 1.0;
    }
    if total_regions < 0.001 {
        total_regions = 1.0;
    }
    for k in order {
        let c = size_keys[k] as usize;
        let name = match lib.codes[c].as_str() {
            "I" => "Intron",
            "N" => "Intergenic",
            "P" => "Promoter",
            "E" => "Exon",
            other => other,
        };
        let s = sizes[c];
        let n = counts[c];
        let ss = if s < 1.0 { 0.5 } else { s };
        let expected = ss / total_size;
        let mut nn = n;
        let mut ratio;
        if nn < 1.0 {
            nn = 1.0 - expected;
            let obs = nn / total_regions;
            ratio = obs / (expected + obs);
        } else {
            let obs = nn / total_regions;
            ratio = obs / expected;
        }
        if ratio > 1e-200 {
            ratio = ratio.ln() / 2.0f64.ln();
        }
        let big = i32::MAX as u32;
        let mut logp = stats::logbinomial(total_regions as u32, nn as u32, expected, big);
        if ratio < 0.0 {
            logp = -ilogbinomial(total_regions as u32, nn as u32, expected, big);
        }
        let _ = writeln!(
            text,
            "{}\t{:.1}\t{:.0}\t{:.3}\t{:.3}",
            name, n, s, ratio, logp
        );
    }
    (result, text)
}

// ---------------------------------------------------------------------
// Nearest TSS
// ---------------------------------------------------------------------

struct Tss {
    id: String,
    p: i64,
    minus: bool,
}

/// `parseGTF.pl <gtf> tss` as `annotateRelativePosition.pl` loads it: per
/// chromosome, one entry per ID (the last one listed), sorted by position.
fn tss_targets(
    genes: &BTreeMap<String, Gene>,
    gtf: &Gtf,
    gid_flag: bool,
) -> HashMap<String, Vec<Tss>> {
    let mut by_chr: HashMap<String, Vec<Tss>> = HashMap::new();
    let mut slot: HashMap<(String, String), usize> = HashMap::new();
    for (id, g) in genes {
        let minus = g.d == "-";
        let p = if minus { g.e } else { g.s };
        let pid = if gid_flag {
            gtf.gid_map.get(id).cloned().unwrap_or_default()
        } else {
            id.clone()
        };
        let list = by_chr.entry(g.c.clone()).or_default();
        let t = Tss {
            id: pid.clone(),
            p,
            minus,
        };
        match slot.get(&(g.c.clone(), pid.clone())) {
            Some(&i) => list[i] = t,
            None => {
                slot.insert((g.c.clone(), pid), list.len());
                list.push(t);
            }
        }
    }
    for v in by_chr.values_mut() {
        v.sort_by_key(|t| t.p);
    }
    by_chr
}

/// `-map <file>`: peak ID, gene and (optional) distance per line; of a
/// peak's several lines the smallest distance wins.
fn map_tss(rows: &mut [Row], file: &str) {
    let text = fs::read(file)
        .map(|b| String::from_utf8_lossy(&b).into_owned())
        .unwrap_or_default();
    let ix: HashMap<String, usize> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.id.clone(), i))
        .collect();
    for l in text.lines() {
        let l = l.replace('\r', "");
        let f = psplit(&l, '\t');
        let Some(&i) = ix.get(f[0]) else { continue };
        let mut dist = String::from("0");
        if f.len() > 2 {
            dist = if f[2] == "interchromosomal" {
                "1000000000".into()
            } else {
                f[2].to_string()
            };
        }
        let gene = f.get(1).copied().unwrap_or("");
        let gene = match gene.find("-HOMER") {
            Some(k) => &gene[..k],
            None => gene,
        };
        let r = &mut rows[i];
        if r.tss == "NA" || perl_num(&dist) < perl_num(&r.tss_dist) {
            r.tss = gene.to_string();
            r.tss_dist = dist;
        }
    }
}

/// `-cTSS <file>`: the nearest of the file's region midpoints (any peak
/// file, read as annotateRelativePosition.pl reads "file,").
fn custom_tss(rows: &mut [Row], file: &str, genome: &str) {
    let path = std::path::Path::new(file);
    if path.is_file() {
        assign_tss(rows, &pos_targets(path, None));
    } else {
        eprintln!(
            "\tSkipping TSS assignment (can't find file for genome {})",
            genome
        );
        eprintln!("\t\tCan't find promoterFile {}", file);
    }
}

fn assign_tss(rows: &mut [Row], targets: &HashMap<String, Vec<Tss>>) {
    for r in rows.iter_mut() {
        let Some(list) = targets.get(&r.chr) else {
            continue;
        };
        if list.is_empty() {
            continue;
        }
        let q = (r.s + r.e).div_euclid(2);
        // first target at or right of the peak centre
        let right = list.partition_point(|t| t.p < q);
        let best = if right == 0 {
            0
        } else if right < list.len() && (list[right].p - q).abs() < (q - list[right - 1].p).abs() {
            right
        } else {
            right - 1
        };
        let t = &list[best];
        // distance from the TSS, positive downstream in the gene's direction
        let dist = if t.minus { t.p - q } else { q - t.p };
        r.tss = match t.id.find("-HOMER") {
            Some(i) => t.id[..i].to_string(),
            None => t.id.clone(),
        };
        r.tss_dist = dist.to_string();
    }
}

// ---------------------------------------------------------------------
// Gene details
// ---------------------------------------------------------------------

#[derive(Default, Clone)]
struct GeneRec {
    ug: String,
    name: String,
    ttype: String,
    refseq: String,
    ensembl: String,
    alias: String,
    desc: String,
}

fn strip_version(s: &str) -> &str {
    let b = s.as_bytes();
    let mut i = b.len();
    while i > 0 && b[i - 1].is_ascii_digit() {
        i -= 1;
    }
    if i < b.len() && i > 0 && b[i - 1] == b'.' {
        &s[..i - 1]
    } else {
        s
    }
}

/// The gene table `annotatePeaks.pl` fills from the GTF attributes.
fn gene_table(
    gtf: &Gtf,
    acc2gene: &mut HashMap<String, String>,
    gene: &mut HashMap<String, GeneRec>,
) {
    for raw_id in &gtf.table_ids {
        let a = &gtf.table[raw_id];
        let name = a.gene_name.clone();
        let mut typ = a.gene_type.clone();
        if typ.is_empty() {
            typ = a.gene_biotype.clone();
        }
        if typ.is_empty() {
            typ = a.transcript_type.clone();
        }
        if typ.is_empty() {
            typ = a.transcript_biotype.clone();
        }
        let tid = strip_version(&a.transcript_id).to_string();
        let gid = strip_version(&a.gene_id).to_string();
        let id = strip_version(raw_id).to_string();
        let fill = |g: &mut GeneRec| {
            if !name.is_empty() {
                g.name = name.clone();
            }
            if !typ.is_empty() {
                g.ttype = typ.clone();
            }
            if !tid.is_empty() {
                g.ug = tid.clone();
            }
        };
        if !gid.is_empty() {
            acc2gene.insert(id.clone(), gid.clone());
            let g = gene.entry(gid.clone()).or_insert_with(|| GeneRec {
                ug: tid.clone(),
                name: name.clone(),
                ttype: "NA".into(),
                ..Default::default()
            });
            fill(g);
        }
        if !gene.contains_key(&id) {
            gene.insert(
                gid.clone(),
                GeneRec {
                    ug: tid.clone(),
                    name: name.clone(),
                    ttype: typ.clone(),
                    ..Default::default()
                },
            );
            gene.entry(id.clone()).or_default().ttype = "NA".into();
        }
        fill(gene.get_mut(&id).unwrap());
    }
}

/// annotatePeaks.pl's gene table from the organism package:
/// `<org>2gene.tsv` (first entry per accession) and `<org>.description`.
fn organism_genes(
    org: &str,
    acc2gene: &mut HashMap<String, String>,
    gene: &mut HashMap<String, GeneRec>,
) {
    eprintln!("\tLoading Gene Informaiton...");
    let read = |f: String| -> String {
        crate::homerdata::accession_file(&f)
            .and_then(|p| fs::read(p).ok())
            .map(|b| String::from_utf8_lossy(&b).into_owned())
            .unwrap_or_default()
    };
    for l in read(format!("{}2gene.tsv", org)).lines() {
        let f = psplit(l, '\t');
        if f.is_empty() || acc2gene.contains_key(f[0]) {
            continue;
        }
        acc2gene.insert(f[0].to_string(), f.get(1).unwrap_or(&"").to_string());
    }
    for l in read(format!("{}.description", org)).lines() {
        let l = l.replace('\r', "");
        let f = psplit(&l, '\t');
        if f.is_empty() {
            continue;
        }
        let g = |i: usize| f.get(i).unwrap_or(&"").to_string();
        let rec = gene.entry(g(0)).or_default();
        rec.ug = g(1);
        rec.refseq = g(2);
        rec.ensembl = g(3);
        rec.name = g(4);
        rec.alias = g(5);
        rec.desc = g(8);
        rec.ttype = if f.len() > 9 { g(9) } else { "NA".into() };
    }
}

/// A genome package's `<genome>.tss` as annotateRelativePosition.pl loads
/// it with offset -2000: each ID's TSS (the last line per chromosome wins).
fn package_tss(path: &std::path::Path) -> HashMap<String, Vec<Tss>> {
    pos_targets(path, Some(-2000))
}

/// A position file as annotateRelativePosition.pl loads it as the target
/// ("file,offset"): the reference point is start-offset (end+offset on the
/// - strand), or with no offset ("file,", as for `-cTSS`) the midpoint
/// floor((start+end)/2). Lines whose start is not an integer are skipped;
/// a missing strand reads as +.
fn pos_targets(path: &std::path::Path, offset: Option<i64>) -> HashMap<String, Vec<Tss>> {
    let text = fs::read(path)
        .map(|b| String::from_utf8_lossy(&b).into_owned())
        .unwrap_or_default();
    let mut by_chr: HashMap<String, Vec<Tss>> = HashMap::new();
    let mut slot: HashMap<(String, String), usize> = HashMap::new();
    for l in text.lines() {
        let l = l.replace('\r', "");
        if l.starts_with('#') {
            continue;
        }
        let f = psplit(&l, '\t');
        let col = |i: usize| f.get(i).copied().unwrap_or("");
        if f.len() < 2 || col(2).bytes().any(|c| !(c.is_ascii_digit() || c == b'-')) {
            continue;
        }
        let minus = col(4) == "-" || col(4) == "1";
        let p = match offset {
            None => (perl_int(col(2)) + perl_int(col(3))).div_euclid(2),
            Some(o) if minus => perl_int(col(3)) + o,
            Some(o) => perl_int(col(2)) - o,
        };
        let t = Tss {
            id: f[0].to_string(),
            p,
            minus,
        };
        let list = by_chr.entry(f[1].to_string()).or_default();
        match slot.get(&(f[1].to_string(), f[0].to_string())) {
            Some(&i) => list[i] = t,
            None => {
                slot.insert((f[1].to_string(), f[0].to_string()), list.len());
                list.push(t);
            }
        }
    }
    for v in by_chr.values_mut() {
        v.sort_by_key(|t| t.p);
    }
    by_chr
}

/// An already prioritized annotation file (a genome package's
/// `.basic.annotation` / `.full.annotation`), read the way
/// `assignGenomeAnnotation` reads one without `-prioritize`.
fn read_annotation_file(path: &std::path::Path) -> Option<AnnLib> {
    let bytes = fs::read(path).ok()?;
    let text = String::from_utf8_lossy(&bytes);
    let mut names: Vec<String> = Vec::new();
    let mut codes: Vec<String> = Vec::new();
    let mut code_ix: HashMap<String, u32> = HashMap::new();
    let mut chrs: HashMap<String, Vec<AP>> = HashMap::new();
    let mut priority = 0u32;
    for l in text.lines() {
        let f = psplit(l, '\t');
        if f.len() < 5 || l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = f.iter().map(|x| x.trim_end_matches('\r')).collect();
        if !check_int(f[2]) || !check_int(f[3]) {
            continue;
        }
        let code = f.get(5).copied().unwrap_or("");
        if !code.starts_with('I') {
            priority += 1;
        }
        let ci = *code_ix.entry(code.to_string()).or_insert_with(|| {
            codes.push(code.to_string());
            codes.len() as u32 - 1
        });
        let (s, e) = (perl_int(f[2]) as i32, perl_int(f[3]) as i32);
        let strand = matches!(f[4], "-" | "1") as u8;
        chrs.entry(f[1].to_string()).or_default().push(AP {
            name: names.len() as u32,
            code: ci,
            start: s,
            end: e,
            ts: s,
            te: e,
            strand,
            prio: priority,
        });
        names.push(f[0].to_string());
    }
    chrs.par_iter_mut().for_each(|(_, v)| v.sort_by(ap_cmp));
    Some(AnnLib { names, codes, chrs })
}

// ---------------------------------------------------------------------
// Sequence, motifs
// ---------------------------------------------------------------------

fn extract(genome: &Genome, rows: &[Row], mask: bool) -> Vec<Seq> {
    let mut order: Vec<(usize, i64, i64, i64, bool, usize)> = rows
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let ci = genome.chrom_index(&r.chr)?;
            Some((
                ci,
                r.e.div_euclid(genome.line_bases(ci)),
                r.s,
                r.e,
                r.minus,
                i,
            ))
        })
        .collect();
    order.sort();
    order
        .par_iter()
        .filter_map(|&(ci, _, _, _, _, i)| {
            let r = &rows[i];
            if r.e < r.s {
                return None;
            }
            let mut s = genome.fetch(ci, r.s - 1, r.e, mask);
            if r.minus {
                s.reverse();
                for c in s.iter_mut() {
                    if *c < 4 {
                        *c = 3 - *c;
                    }
                }
            }
            Some(Seq {
                name: r.id.clone(),
                s,
                g: 1,
                w: 1.0,
            })
        })
        .collect()
}

/// `homerTools freq -gc`: CpG and GC fraction of a sequence.
fn cpg_gc(s: &[u8]) -> Option<(f64, f64)> {
    let mut n = 0.0;
    let mut nn = 0.0;
    let mut gc = 0.0;
    let mut cpg = 0.0;
    for i in 0..s.len() {
        if s[i] > 3 {
            continue;
        }
        n += 1.0;
        if s[i] == 1 || s[i] == 2 {
            gc += 1.0;
        }
        if i + 1 < s.len() && s[i + 1] < 4 {
            nn += 1.0;
            if s[i] == 1 && s[i + 1] == 2 {
                cpg += 1.0;
            }
        }
    }
    if n > 0.0 {
        if nn < 0.01 {
            nn = 0.01;
        }
        Some((cpg / nn, gc / n))
    } else {
        None
    }
}

struct Site {
    p: i64,
    seq: String,
    dir: String,
    score: String,
    /// summed conservation digits / length (-cons), else 0
    cons: f64,
    /// not removed by -rm / -rmrevopp
    valid: bool,
}

// ---------------------------------------------------------------------
// Command
// ---------------------------------------------------------------------

fn usage() -> ! {
    eprintln!(
        "
\tUsage: homer-rs annotatePeaks <peak/BED file> <genome FASTA | none> [options] > output.txt

\tAnnotation:
\t\t-gtf <file>        gene annotation (GTF) for TSS, feature and gene columns
\t\t-gff <file> | -gff3 <file>  the same from a GFF / GFF3 file
\t\t                   (default with an installed genome: its packaged annotation)
\t\t-cTSS <file>       peak file of regions centred on TSSs to use for the
\t\t                   nearest-TSS columns
\t\t-gid               use gene_id instead of transcript_id as the identifier
\t\t-noann             skip the feature annotation
\t\t-nogene            skip TSS, feature and gene columns
\t\t-annStats <file>   write the feature enrichment table to a file
\tRegion:
\t\t-size <#|given|a,b> region size around the peak centre (default: given)
\tTag directories:
\t\t-d <dir> [dir2 ..]  count tags in each region
\t\t-norm <#>          normalise to this many tags (default 1e7; 0 = average)
\t\t-raw | -noadj      do not normalise
\t\t-vst | -rlog       DESeq2 variance stabilization of the counts (no R needed)
\t\t-fpkm | -rpkm      report FPKM
\t\t-len|-fragLength <#|auto>  fragment length (default: auto)
\t\t-strand <both|+|->  strand of tags (and motifs) to use
\t\t-pc|-tbp <#>       maximum tags per position
\t\t-hist <bin size>   histogram of tags/motifs around the peak centres
\t\t\t-ghist           (with -hist) one row per peak instead of the average
\tSequence:
\t\t-m <motif file> [file2 ..]  motif instances in each region
\t\t-nmotifs | -mdist | -mscore  report count / nearest distance / best score
\t\t-norevopp          search the + strand only
\t\t-CpG               CpG and GC content
\t\t-mask              treat lowercase sequence as masked
\t\t-cpu <#>           threads
"
    );
    std::process::exit(1);
}

pub fn annotate_peaks_cmd(args: &[String]) {
    if args.len() < 2 {
        usage();
    }
    let peak_file = &args[0];
    let genome_arg = &args[1];
    let package = crate::homerdata::genome_package(genome_arg);
    let mut organism = package
        .as_ref()
        .map_or("unknown".to_string(), |p| p.organism.clone());
    let sequence_path: String = match &package {
        Some(p) => p.fasta().unwrap_or_else(|| {
            fail(&format!(
                "Genome package {} has no genome.fa (per-chromosome packages are not supported)",
                p.name
            ))
        }),
        None => genome_arg.clone(),
    };
    let mut cmd = String::from("annotatePeaks.pl");
    for a in args {
        cmd.push(' ');
        cmd.push_str(a);
    }

    let mut motif_files: Vec<String> = Vec::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let mut gtf_file: Option<String> = None;
    let mut gtf_fmt = GtfFormat::Gtf;
    let mut ctss_file: Option<String> = None;
    let mut gid_flag = false;
    let mut no_ann = false;
    let mut no_gene = false;
    let mut ann_stats: Option<String> = None;
    let mut size = String::from("300");
    let mut size_move = 0i64;
    let mut update_size = false;
    let mut master_offset: Option<i64> = None;
    let mut norm_value = String::from("10000000");
    let mut adjust_flag = true;
    let mut adv_norm: Option<crate::deseq2::Method> = None;
    let mut fpkm = false;
    let mut frag_length = String::from("auto");
    let mut strand_flag = String::from("both");
    let mut pc = String::from("0");
    let mut seq_flag = false;
    let mut cpg_flag = false;
    let mut nmotifs = false;
    let mut mdist = false;
    let mut mscore = false;
    let mut revopp = true;
    let mut mask = false;
    let mut hist_bin = 0i64;
    let mut ghist = false;
    let mut center_motif: Option<String> = None;
    let mut peak_files: Vec<String> = Vec::new();
    let mut p_mode = 0u8; // 0 distance,id  1 -pdist  2 -nfr  3 -pcount
    let mut multi = false;
    let mut ratio = false;
    let mut go_dir: Option<String> = None;
    let mut cons_flag = false;
    let mut vcf_file: Option<String> = None;
    let mut individuals: Vec<String> = Vec::new();
    let mut edit_distance = false;
    let mut hist_norm = 0.0f64;
    let mut mirror = false;
    let mut bedgraph_files: Vec<String> = Vec::new();
    let mut wig_files: Vec<String> = Vec::new();
    let mut di_flag = false;
    let mut noblanks = false;
    let mut norm_length = String::from("100");
    let mut motif_codes: HashMap<String, &'static str> = HashMap::new();
    let mut mbed_file: Option<String> = None;
    let mut mpeak = false;
    let mut mfasta_file: Option<String> = None;
    let mut remove_close = 0i32;
    let mut remove_revopp = false;
    let mut rm_thresh = 10.0f64;
    let mut matrix_prefix: Option<String> = None;
    let mut matrix_min = 4.0f64;
    let mut matrix_max = 1e10f64;
    let mut mlogic_file: Option<String> = None;
    let mut genome_ontology: Option<String> = None;
    let mut input_dirs: Vec<String> = Vec::new();
    let mut pseudo = String::from("5");
    let mut local = 0i64;
    let mut custom_ann: Option<String> = None;
    let mut map_file: Option<String> = None;
    let mut promoter_set = String::from("default");
    let mut nfr = false;
    let mut nfr_size = String::from("100");
    let mut gene_files: Vec<String> = Vec::new();
    let mut gwas_file: Option<String> = None;
    let mut se_files: Vec<String> = Vec::new();
    let mut gene_list: Option<String> = None;

    let mut i = 2;
    while i < args.len() {
        let a = args[i].as_str();
        let list = |i: &mut usize, into: &mut Vec<String>| {
            while *i + 1 < args.len() && !args[*i + 1].starts_with('-') {
                *i += 1;
                into.push(args[*i].clone());
            }
        };
        let next = |i: &mut usize| -> String {
            *i += 1;
            args.get(*i).cloned().unwrap_or_else(|| usage())
        };
        match a {
            "-m" | "-fm" => {
                seq_flag = true;
                let code: &'static str = if a == "-m" { "-m" } else { "-fm" };
                eprintln!("\tMotif files:");
                let start = motif_files.len();
                list(&mut i, &mut motif_files);
                for f in &motif_files[start..] {
                    eprintln!("\t\t{}\t{}", f, code);
                    motif_codes.insert(f.clone(), code);
                }
            }
            "-d" => list(&mut i, &mut tag_dirs),
            "-i" => {
                eprintln!("\tInput Directories:");
                let start = input_dirs.len();
                list(&mut i, &mut input_dirs);
                for f in &input_dirs[start..] {
                    eprintln!("\t\t{}", f);
                }
            }
            "-bedGraph" | "-wig" => {
                let wig = a == "-wig";
                eprintln!("\t{} Files:", if wig { "Wiggle" } else { "bedGraph" });
                let into = if wig {
                    &mut wig_files
                } else {
                    &mut bedgraph_files
                };
                let start = into.len();
                list(&mut i, into);
                for f in &into[start..] {
                    eprintln!("\t\t{}", f);
                }
            }
            "-se" => {
                eprintln!("\tSuper Enhancer Peak Files:");
                let start = se_files.len();
                list(&mut i, &mut se_files);
                for f in &se_files[start..] {
                    eprintln!("\t\t{}", f);
                }
            }
            "-gene" => {
                eprintln!("\tGene Data Files:");
                let start = gene_files.len();
                list(&mut i, &mut gene_files);
                for f in &gene_files[start..] {
                    eprintln!("\t\t{}", f);
                }
            }
            "-dfile" => {
                let f = next(&mut i);
                eprintln!("\tAdding Tag Directories:");
                if let Ok(t) = fs::read(&f) {
                    for l in String::from_utf8_lossy(&t).lines() {
                        let l = l.replace('\r', "");
                        let d = l.split('\t').next().unwrap_or("").to_string();
                        eprintln!("\t\t{}", d);
                        tag_dirs.push(d);
                    }
                }
            }
            "-di" => {
                seq_flag = true;
                di_flag = true;
                eprintln!("\tWill report dinucleotide frequencies");
            }
            "-nuc" => {
                seq_flag = true;
                eprintln!("\tWill report nucleotide frequencies");
            }
            "-noblanks" | "-noBlanks" => {
                eprintln!("\tWill remove rows with data values of '' or 'NA'");
                noblanks = true;
            }
            "-normLength" => {
                norm_length = next(&mut i);
                eprintln!(
                    "\tSetting normalization length to {} (set to 0 to disable)",
                    norm_length
                );
            }
            "-mbed" | "-mpeak" => {
                let f = next(&mut i);
                mpeak = a == "-mpeak";
                eprintln!(
                    "\tWill produce a motif {} file: {}",
                    if mpeak { "peak" } else { "bed" },
                    f
                );
                mbed_file = Some(f);
            }
            "-mfasta" => {
                let f = next(&mut i);
                eprintln!("\tWill output motif site sequences to FASTA file: {}", f);
                mfasta_file = Some(f);
            }
            "-rm" => {
                remove_close = 1;
                rm_thresh = perl_num(&next(&mut i));
                if rm_thresh < 0.0 {
                    remove_close = -1;
                    rm_thresh = rm_thresh.abs();
                }
            }
            "-rmrevopp" => {
                remove_close = -1;
                remove_revopp = true;
                rm_thresh = perl_num(&next(&mut i));
            }
            "-matrix" => {
                let f = next(&mut i);
                eprintln!(
                    "\tWill produce a motif co-occurence of motifs analysis files, prefix: {}",
                    f
                );
                matrix_prefix = Some(f);
            }
            "-matrixMinDist" => {
                let v = next(&mut i);
                eprintln!(
                    "\tWhen producing a motif co-occurence matrix, will only consider co-bound if > {} bp away",
                    v
                );
                matrix_min = perl_num(&v);
            }
            "-matrixMaxDist" => {
                let v = next(&mut i);
                eprintln!(
                    "\tWhen producing a motif co-occurence matrix, will only consider co-bound if < {} bp away",
                    v
                );
                matrix_max = perl_num(&v);
            }
            "-mlogic" => {
                let f = next(&mut i);
                eprintln!("\tWill outptu motif orientation stats to file: {}", f);
                mlogic_file = Some(f);
            }
            "-genomeOntology" => {
                let d = next(&mut i);
                eprintln!(
                    "\tWill perform Genome Ontology analysis - output to directory = {}",
                    d
                );
                eprintln!(
                    "\t\tWarning - might want to set the genome size with -gsize (currently 2000000000)"
                );
                genome_ontology = Some(d);
            }
            "-gsize" => {
                let v = next(&mut i);
                eprintln!("\tEffective Genome size set to {}", v);
            }
            "-pseudo" => {
                pseudo = next(&mut i);
                eprintln!("\tSetting pseudo count to: {}", pseudo);
            }
            "-local" => {
                let v = next(&mut i);
                eprintln!(
                    "\tWill count tags in local backgound in {} bp around peak",
                    v
                );
                local = perl_int(&v);
            }
            "-ann" => {
                let f = next(&mut i);
                eprintln!("\tCustom annotation file: {}", f);
                custom_ann = Some(f);
            }
            "-map" => {
                // HOMER prints the file name before reading it
                eprintln!("\tWill map peaks to promoters using map file: ");
                map_file = Some(next(&mut i));
            }
            "-TSS" => {
                promoter_set = next(&mut i);
                eprintln!("\tPromoter Set will be {}", promoter_set);
            }
            "-list" => {
                let f = next(&mut i);
                eprintln!("\tPromoters for genes found in {} will be analyzed", f);
                gene_list = Some(f);
            }
            "-nfr" => {
                nfr = true;
                eprintln!(
                    "\tReporting tag directory counts as Nucleosome Free Region scores ({} bp size)",
                    nfr_size
                );
            }
            "-nfrSize" => {
                nfr_size = next(&mut i);
                eprintln!("\tUsing Nucleosome Free Region size of {} bp", nfr_size);
            }
            "-gwasCatalog" => {
                let f = next(&mut i);
                eprintln!(
                    "\tWill annotate transcripts using GWAS catalog (from file: {})",
                    f
                );
                gwas_file = Some(f);
            }
            "-snp" => {
                let f = next(&mut i);
                let id = next(&mut i);
                eprintln!("\tWill use {} with ID: {} for genotype", f, id);
            }
            "-normCpG" => eprintln!("\tTreating tag files like CpG methylation ratios"),
            "-bestScore" | "-blastn" => {}
            "-homer2" => eprintln!("\tUsing homer2..."),
            "-gtf" => {
                gtf_file = Some(next(&mut i));
                gtf_fmt = GtfFormat::Gtf;
            }
            "-gff" | "-gff3" => {
                gtf_file = Some(next(&mut i));
                gtf_fmt = if a == "-gff" {
                    GtfFormat::Gff
                } else {
                    GtfFormat::Gff3
                };
            }
            "-cTSS" => ctss_file = Some(next(&mut i)),
            "-gid" => gid_flag = true,
            "-organism" => {
                organism = next(&mut i);
                eprintln!("\tSetting organism to: {}", organism);
            }
            "-noann" => no_ann = true,
            "-nogene" => no_gene = true,
            "-annStats" => ann_stats = Some(next(&mut i)),
            "-size" => {
                size = next(&mut i);
                if size.contains(',') {
                    let parts: Vec<&str> = size.split(',').collect();
                    let (a, b) = (perl_int(parts[0]), perl_int(parts[1]));
                    if b < a {
                        fail(&format!(
                            "Size end must be less than the size start range in -size {},{}",
                            a, b
                        ));
                    }
                    size_move = (a + b).div_euclid(2);
                    size = (b - a + 1).to_string();
                    master_offset = Some(a);
                }
                update_size = true;
            }
            "-norm" => norm_value = next(&mut i),
            "-raw" | "-noadj" => adjust_flag = false,
            "-rlog" | "-vst" => {
                adjust_flag = false;
                adv_norm = Some(if a == "-rlog" {
                    crate::deseq2::Method::Rlog
                } else {
                    crate::deseq2::Method::Vst
                });
                eprintln!(
                    "\tNormalizing with {} (DESeq2, computed by homer-rs)",
                    &a[1..]
                );
            }
            "-fpkm" | "-rpkm" => {
                fpkm = true;
                norm_value = "1000000".into();
            }
            "-len" | "-fragLength" => frag_length = next(&mut i),
            "-strand" => strand_flag = next(&mut i),
            "-pc" | "-tbp" => pc = next(&mut i),
            "-CpG" => {
                cpg_flag = true;
                seq_flag = true;
            }
            "-nmotifs" => nmotifs = true,
            "-mdist" => mdist = true,
            "-mscore" => mscore = true,
            "-norevopp" => revopp = false,
            "-mask" => mask = true,
            "-hist" => {
                hist_bin = perl_int(&next(&mut i));
            }
            "-ghist" => ghist = true,
            "-center" => {
                let m = next(&mut i);
                eprintln!("\tPeaks/Regions will be centered on motif in file {}", m);
                center_motif = Some(m);
                seq_flag = true;
            }
            "-p" => {
                eprintln!("\tPeak Files:");
                let start = peak_files.len();
                list(&mut i, &mut peak_files);
                for f in &peak_files[start..] {
                    eprintln!("\t\t{}", f);
                }
            }
            "-pdist" => {
                p_mode = 1;
                eprintln!("\tWill only report absolute distance for nearest peaks");
            }
            "-pdist2" => {
                p_mode = 2;
                eprintln!("\tWill only report distance for nearest peaks");
            }
            "-pcount" => {
                p_mode = 3;
                eprintln!("\tWill report number of peaks");
            }
            "-cons" => {
                cons_flag = true;
                eprintln!("\tWill extract conservation information");
            }
            "-go" => {
                let d = next(&mut i);
                eprintln!(
                    "\tWill perform Gene Ontology analysis - output to directory = {}",
                    d
                );
                go_dir = Some(d);
            }
            "-vcf" => {
                let f = next(&mut i);
                eprintln!("\tWill get SNP info from VCF file: {}", f);
                vcf_file = Some(f);
            }
            "-individuals" => {
                eprintln!("\tVCF file individuals to analyze:");
                let start = individuals.len();
                list(&mut i, &mut individuals);
                for n in &individuals[start..] {
                    eprintln!("\t\t{}", n);
                }
            }
            "-editDistance" => {
                edit_distance = true;
                eprintln!(
                    "\tWill calculate total variation (edit disance) from reference sequence"
                );
            }
            "-ratio" | "-mC" => {
                ratio = true;
                eprintln!("\tTreating tag values like ratios");
            }
            "-histNorm" => {
                let v = next(&mut i);
                eprintln!(
                    "\tWill normalize Tag histograms with minimum total of {}",
                    v
                );
                hist_norm = perl_num(&v);
            }
            "-multi" => {
                multi = true;
                eprintln!("\tWill return all motif positions when centering...");
            }
            "-mirror" => mirror = true,
            "-cpu" => {
                let n: usize = next(&mut i).parse().unwrap_or(1);
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n.max(1))
                    .build_global();
            }
            _ => {
                eprintln!("{} not recognized\n", a);
                usage();
            }
        }
        i += 1;
    }
    if !update_size && hist_bin == 0 {
        size = "given".into();
        update_size = true;
    }

    // options homer-rs does not implement: refuse rather than ignore them
    for (on, opt) in [
        (nfr, "-nfr"),
        (!gene_files.is_empty(), "-gene"),
        (gwas_file.is_some(), "-gwasCatalog"),
        (!se_files.is_empty(), "-se"),
    ] {
        if on {
            fail(&format!("homer-rs: annotatePeaks {} is not supported", opt));
        }
    }
    let _ = &nfr_size;
    // -TSS <set>: a promoter set from config.txt's PROMOTERS section
    let promoter_cfg = if promoter_set != "default" {
        match crate::annotate_extra::promoter_set(&promoter_set) {
            Some(p) => Some(p),
            None => {
                eprintln!("!! Promoter Set {} not recognized", promoter_set);
                std::process::exit(0);
            }
        }
    } else {
        None
    };

    // ---- peak file ----
    // "tss", "tts", "rna" (or any <genome>.<name> file of the genome
    // package): the package's own regions, annotated in TSS mode
    let special = package.as_ref().map(|p| p.file(peak_file));
    let tss_mode = matches!(peak_file.as_str(), "tss" | "tts" | "rna")
        || special.as_ref().is_some_and(|f| f.exists());
    let mut peak_path = peak_file.to_string();
    if tss_mode {
        eprintln!(
            "\tFound special file: {}",
            special
                .as_ref()
                .map_or(format!("/{}.{}", genome_arg, peak_file), |f| f
                    .display()
                    .to_string())
        );
        eprintln!("\n\t*****************\n\t{} Mode enabled", peak_file);
        eprintln!("\t*****************\n");
        if peak_file == "rna" {
            size = "given".into();
            update_size = true;
        } else if !update_size {
            size = match &promoter_cfg {
                Some(p) if gtf_file.is_none() && ctss_file.is_none() => (2 * p.end).to_string(),
                _ => "4000".into(),
            };
        }
        if gtf_file.is_some() {
            fail("homer-rs: tss/tts/rna mode with -gtf is not supported");
        } else if let Some(c) = &ctss_file {
            peak_path = c.clone();
        } else if let Some(p) = &promoter_cfg {
            peak_path = p.file.to_string_lossy().into_owned();
        } else {
            match special.filter(|f| f.is_file()) {
                Some(f) => peak_path = f.to_string_lossy().into_owned(),
                None => {
                    let f = package
                        .as_ref()
                        .map_or(String::new(), |p| p.file(peak_file).display().to_string());
                    eprintln!("!!! This isn't going to work - can't find {} !!!", f);
                    eprintln!("!!! Have you upgraded lately? !!!");
                    eprintln!(
                        "!!! Can't use the \"tss\" option with a custom genome - don't know where the TSS are... !!!"
                    );
                    std::process::exit(0);
                }
            }
        }
        if gene_list.is_some() {
            fail("homer-rs: -list is not supported");
        }
    }
    if custom_ann.is_some() && (gtf_file.is_some() || package.is_none()) && !no_ann && !no_gene {
        fail("homer-rs: -ann is only supported with an installed genome and no -gtf");
    }
    let given = size == "given";
    let bytes = fs::read(&peak_path)
        .unwrap_or_else(|_| fail(&format!("Could not open file {}", peak_path)));
    let text = String::from_utf8_lossy(&bytes);
    let mut pos = if tss_mode {
        if update_size && !given {
            bed2pos(&text)
        } else {
            // copied as is, each field trimmed
            text.lines()
                .map(|l| {
                    psplit(&l.replace('\r', ""), '\t')
                        .iter()
                        .map(|f| f.to_string())
                        .collect()
                })
                .collect()
        }
    } else {
        let mut pos = bed2pos(&text);
        clean_up(&mut pos);
        pos
    };
    if update_size && !given {
        eprintln!("\tResizing peaks...");
        pos = adjust(pos, perl_int(&size), size_move);
    } else {
        for line in pos.iter_mut() {
            for f in line.iter_mut() {
                *f = f.trim().to_string();
            }
        }
    }
    eprintln!("\tReading Positions...");
    let mut rows = read_rows(&pos);
    if !update_size {
        // HOMER quirk: -hist without -size takes the last peak's size
        if let Some(r) = rows.last() {
            size = (r.e - r.s + 1).to_string();
        }
    }
    let size_num = if given { 0 } else { perl_int(&size) };
    let half_size = size_num.div_euclid(2);

    // ---- sequence ----
    let mut seqs: Vec<Seq> = Vec::new();
    if seq_flag {
        cpg_flag = true;
        eprintln!("\tExtracting Sequence...");
        if genome_arg == "none" {
            fail(
                "Cannot do anything with genomic sequences (i.e. motifs) if genome is set to: none",
            );
        }
        let genome = Genome::open(&sequence_path)
            .unwrap_or_else(|e| fail(&format!("Could not open genome {}: {}", genome_arg, e)));
        seqs = extract(&genome, &rows, mask);
    }
    let row_ix: HashMap<String, usize> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.id.clone(), i))
        .collect();
    // ---- conservation ----
    let mut cons_seqs: Vec<Option<Vec<u8>>> = Vec::new();
    let mut cons_order: Vec<usize> = Vec::new();
    let mut cons_col: Vec<String> = Vec::new();
    if cons_flag {
        let dir = package.as_ref().map(|p| p.dir.join("conservation"));
        match dir.filter(|d| d.join("chr1.fa").is_file()) {
            Some(d) => {
                eprintln!("\tExtracting Conservation...");
                let (seqs, order) = extract_conservation(&rows, &d);
                cons_seqs = seqs;
                cons_order = order;
            }
            None => {
                let shown = package
                    .as_ref()
                    .map_or(String::from("/conservation/"), |p| {
                        p.dir.join("conservation").to_string_lossy().into_owned() + "/"
                    });
                eprintln!(
                    "Conservation information not present in {} (refer to documentation)",
                    if package.is_some() {
                        shown.as_str()
                    } else {
                        ""
                    }
                );
                eprintln!("Skipping Conservation");
                cons_flag = false;
            }
        }
        eprintln!("\tCalculating average conservation...");
        cons_col = cons_seqs
            .iter()
            .map(|c| match c {
                None => "NA".to_string(),
                Some(v) => {
                    // conservationPerLocus.pl prints the mean, which is read back
                    let n = v.len();
                    let sum: f64 = v.iter().map(|&b| digit(b)).sum();
                    let avg = if n > 0 { sum / n as f64 } else { 0.0 };
                    format!("{:.2}", perl_num(&perl_fmt(avg)) / 9.0)
                }
            })
            .collect();
    }
    if seq_flag && cpg_flag {
        eprintln!("\tCalculating CpG/GC Content of Peaks");
        for s in &seqs {
            if let Some((cpg, gc)) = cpg_gc(&s.s) {
                let r = &mut rows[row_ix[&s.name]];
                r.cpg = format!("{:.6}", cpg);
                r.gc = format!("{:.6}", gc);
            }
        }
    }

    // ---- motifs ----
    let mut offset = -half_size + size_move;
    if given {
        offset = 0;
    }
    if let Some(m) = master_offset {
        offset = m;
    }
    if let Some(mfile) = &center_motif {
        center_on_motif(
            &rows, &seqs, mfile, offset, revopp, mscore, mirror, multi, given, size_num,
        );
        return;
    }
    let mut motif_names: Vec<String> = Vec::new();
    let mut sites: Vec<HashMap<String, Vec<Site>>> =
        (0..rows.len()).map(|_| HashMap::new()).collect();
    let mut mbed = mbed_file.as_ref().map(|f| {
        let mut w = String::new();
        if !mpeak {
            let _ = writeln!(
                w,
                "track name=\"{0} motifs\" description=\"{0} motifs\" visibility=\"pack\" useScore=\"1\"",
                peak_file
            );
        }
        (f.clone(), w)
    });
    let mut mfasta = mfasta_file.as_ref().map(|f| (f.clone(), String::new()));
    // -fm files are scanned first (HOMER sorts the files by option name)
    motif_files.sort_by_key(|f| motif_codes.get(f).copied().unwrap_or("-m"));
    let mut mask_pos: HashMap<usize, HashSet<i64>> = HashMap::new();
    if !motif_files.is_empty() {
        eprintln!("\tLooking for Motifs...");
        let set = SeqSet {
            seqs: std::mem::take(&mut seqs),
            num_target: 0.0,
            num_background: 0.0,
        };
        let packed = scan::Packed::new(&set.seqs);
        let strand = if revopp { Strand::Both } else { Strand::Pos };
        for mfile in &motif_files {
            let code = motif_codes.get(mfile).copied().unwrap_or("-m");
            let mtext = fs::read(mfile)
                .map(|b| String::from_utf8_lossy(&b).into_owned())
                .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", mfile)));
            for l in mtext.lines() {
                let l = l.replace('\r', "");
                let line = psplit(&l, '\t');
                if line.len() >= 2
                    && line[0].starts_with('>')
                    && !motif_names.iter().any(|n| n == line[1])
                {
                    motif_names.push(line[1].to_string());
                }
            }
            let mut motifs = motif::parse_motifs(&mtext);
            let found = if mscore {
                known::best_scores(&set, &mut motifs, strand, Some(offset as i32))
            } else {
                known::find_sites(&set, &packed, &mut motifs, strand, Some(offset as i32))
            };
            // homer2 lists the sequences last to first (each one's sites in
            // order), which the -mbed / -mfasta files show
            let mut groups: Vec<Vec<&str>> = Vec::new();
            for l in found.lines() {
                let name = l.split('\t').next().unwrap_or("");
                match groups.last_mut() {
                    Some(g) if g[0].split('\t').next() == Some(name) => g.push(l),
                    _ => groups.push(vec![l]),
                }
            }
            for l in groups.iter().rev().flatten() {
                let line: Vec<&str> = l.split('\t').collect();
                if line.len() < 6 {
                    continue;
                }
                let (hit, seq, mname, dir, score) = (line[0], line[2], line[3], line[4], line[5]);
                let raw_p = perl_int(line[1]);
                let mut p = raw_p;
                if dir == "-" {
                    p -= seq.len() as i64 - 1;
                }
                let Some(&ri) = row_ix.get(hit) else { continue };
                let mut cons = 0.0;
                if cons_flag {
                    // getSiteConservation.pl keeps only sites of regions
                    // with conservation
                    let Some(c) = &cons_seqs[ri] else { continue };
                    let l = seq.len() as i64;
                    let start = raw_p - offset;
                    let n = c.len() as i64;
                    for k in start..start + l {
                        let k = if k < 0 { k + n } else { k };
                        if (0..n).contains(&k) {
                            cons += digit(c[k as usize]);
                        }
                    }
                    cons /= l as f64;
                }
                if (strand_flag == "+" || strand_flag == "0") && dir == "-" {
                    continue;
                }
                if (strand_flag == "-" || strand_flag == "1") && dir == "+" {
                    continue;
                }
                if let Some((_, w)) = mfasta.as_mut() {
                    let fs_seq = if dir == "-" {
                        perl_revopp(seq)
                    } else {
                        seq.to_string()
                    };
                    let _ = writeln!(w, ">{} {} {} {} {}\n{}", mname, score, hit, p, dir, fs_seq);
                }
                let slen = seq.len() as i64;
                if code == "-fm" {
                    let m = mask_pos.entry(ri).or_default();
                    for j in p..=p + slen {
                        m.insert(j);
                    }
                    continue;
                } else if let Some(m) = mask_pos.get(&ri) {
                    if (p..=p + slen).any(|j| m.contains(&j)) {
                        continue;
                    }
                }
                if let Some((_, w)) = mbed.as_mut() {
                    let r = &rows[ri];
                    let (mut bs, be) = if r.minus {
                        let be = r.e - p + offset;
                        (be - slen, be)
                    } else {
                        let bs = r.s + p - offset - 1;
                        (bs, bs + slen)
                    };
                    let bed_dir = if (dir == "-") != r.minus { '-' } else { '+' };
                    if !mpeak {
                        let _ = writeln!(
                            w,
                            "{}\t{}\t{}\t{}\t{}\t{}",
                            r.chr, bs, be, mname, score, bed_dir
                        );
                    } else {
                        bs += 1;
                        let _ = writeln!(
                            w,
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            mname, r.chr, bs, be, bed_dir, score, seq
                        );
                    }
                }
                let list = sites[ri].entry(mname.to_string()).or_default();
                list.push(Site {
                    p,
                    seq: seq.to_string(),
                    dir: dir.to_string(),
                    score: score.to_string(),
                    cons,
                    valid: true,
                });
                if remove_close != 0 {
                    let num = list.len();
                    for i in 0..num {
                        if !list[i].valid {
                            continue;
                        }
                        let (p1, d1) = (list[i].p, list[i].dir.clone());
                        for j in 0..num {
                            if j == i {
                                continue;
                            }
                            let (p2, same) = (list[j].p, list[j].dir == d1);
                            if (((p1 - p2).abs()) as f64) < rm_thresh
                                && ((remove_close == 1 && same) || (remove_close == -1 && !same))
                            {
                                if !remove_revopp {
                                    list[i].valid = false;
                                }
                                list[j].valid = false;
                            }
                        }
                    }
                }
                if !motif_names.iter().any(|n| n == mname) {
                    motif_names.push(mname.to_string());
                }
            }
        }
        seqs = set.seqs;
    }
    for (f, w) in mbed.iter().chain(mfasta.iter()) {
        if fs::write(f, w).is_err() {
            eprintln!("Could not open file {} for writing!", f);
        }
    }
    if mlogic_file.is_some() || matrix_prefix.is_some() {
        let brief: Vec<HashMap<String, Vec<crate::annotate_extra::MSite>>> = sites
            .iter()
            .map(|m| {
                m.iter()
                    .map(|(k, v)| {
                        (
                            k.clone(),
                            v.iter()
                                .map(|s| crate::annotate_extra::MSite {
                                    p: s.p,
                                    len: s.seq.len() as i64,
                                    minus: s.dir == "-" || s.dir == "1",
                                    valid: s.valid,
                                })
                                .collect(),
                        )
                    })
                    .collect()
            })
            .collect();
        if let Some(f) = &mlogic_file {
            let peaks: Vec<crate::annotate_extra::PeakBrief> = rows
                .iter()
                .map(|r| crate::annotate_extra::PeakBrief {
                    id: &r.id,
                    chr: &r.chr,
                    start: &r.start,
                    end: &r.end,
                    minus: r.minus,
                })
                .collect();
            crate::annotate_extra::motif_logic(&peaks, &motif_names, &brief, &strand_flag, f);
        }
        if let Some(prefix) = &matrix_prefix {
            let avg_size = if given {
                if rows.is_empty() {
                    0.0
                } else {
                    rows.iter().map(|r| (r.e - r.s + 1) as f64).sum::<f64>() / rows.len() as f64
                }
            } else {
                size_num as f64
            };
            crate::annotate_extra::motif_matrix(
                prefix,
                &motif_names,
                &brief,
                avg_size,
                matrix_min,
                matrix_max,
            );
        }
    }
    let hist_seqs = seqs;

    if hist_bin > 0 {
        crate::annotate_hist::histogram(&crate::annotate_hist::HistInput {
            cmd: &cmd,
            rows: rows
                .iter()
                .map(|r| crate::annotate_hist::HistRow {
                    id: &r.id,
                    chr: &r.chr,
                    s: r.s,
                    e: r.e,
                    lib_strand: r.lib_strand,
                })
                .collect(),
            table: pos.len() + 1000,
            given,
            size: size_num,
            half_size,
            offset,
            bin: hist_bin,
            ghist,
            tag_dirs: &tag_dirs,
            frag_length: &frag_length,
            strand: &strand_flag,
            pc: &pc,
            norm_value: &norm_value,
            adjust: adjust_flag,
            motif_names: &motif_names,
            motif_sites: sites
                .iter()
                .map(|m| {
                    m.iter()
                        .map(|(k, v)| {
                            (
                                k.as_str(),
                                v.iter()
                                    .filter(|s| s.valid)
                                    .map(|s| (s.p, s.seq.len() as i64, s.dir == "-"))
                                    .collect(),
                            )
                        })
                        .collect()
                })
                .collect(),
            seqs: if seq_flag { Some(&hist_seqs) } else { None },
            freq_offset: master_offset.unwrap_or(-half_size),
            ratio,
            hist_norm,
            revopp,
            cons: cons_flag.then(|| {
                (
                    cons_order
                        .iter()
                        .filter_map(|&i| cons_seqs[i].as_deref())
                        .collect(),
                    -half_size,
                )
            }),
            di: di_flag,
            norm_length: perl_num(&norm_length),
            cov_files: bedgraph_files
                .iter()
                .map(|f| (f.as_str(), false))
                .chain(wig_files.iter().map(|f| (f.as_str(), true)))
                .collect(),
        });
        return;
    }

    // ---- TSS and annotation ----
    let mut acc2gene: HashMap<String, String> = HashMap::new();
    let mut gene: HashMap<String, GeneRec> = HashMap::new();
    let mut stats_text = String::new();
    // TSS mode: each region is its own TSS; -map: peak-gene pairs given;
    // -TSS: the promoter set's positions
    let mut tss_done = tss_mode;
    if !no_gene && !tss_mode {
        eprintln!("\tFinding Closest TSS...");
        if let Some(m) = &map_file {
            map_tss(&mut rows, m);
            tss_done = true;
        } else if ctss_file.is_none() {
            if let Some(p) = &promoter_cfg {
                if p.file.is_file() {
                    assign_tss(&mut rows, &pos_targets(&p.file, Some(p.start)));
                } else {
                    eprintln!(
                        "\tSkipping TSS assignment (can't find file for genome {})",
                        genome_arg
                    );
                    eprintln!("\t\tCan't find promoterFile {}", p.file.display());
                }
                tss_done = true;
            }
        }
    }
    if !no_gene {
        if let Some(gf) = &gtf_file {
            eprintln!("\tProcessing custom annotation file...");
            let gtf = read_gtf_fmt(gf, gid_flag, gtf_fmt)
                .unwrap_or_else(|_| fail(&format!("Could not open \"{}\"", gf)));
            let genes = gene_models(&gtf);
            match &ctss_file {
                _ if tss_done => {}
                Some(c) => custom_tss(&mut rows, c, genome_arg),
                None => assign_tss(&mut rows, &tss_targets(&genes, &gtf, gid_flag)),
            }
            if !no_ann {
                let (basic, full) = rayon::join(
                    || {
                        let lib = build_annotations(ann_entries(&genes, &gtf, gid_flag, false));
                        let (res, st) = assign(&rows, &lib);
                        (
                            res.into_iter()
                                .map(|r| r.map(|n| lib.names[n as usize].clone()))
                                .collect::<Vec<_>>(),
                            st,
                        )
                    },
                    || {
                        let lib = build_annotations(ann_entries(&genes, &gtf, gid_flag, true));
                        let (res, st) = assign(&rows, &lib);
                        (
                            res.into_iter()
                                .map(|r| r.map(|n| lib.names[n as usize].clone()))
                                .collect::<Vec<_>>(),
                            st,
                        )
                    },
                );
                for (i, r) in rows.iter_mut().enumerate() {
                    if let Some(n) = &basic.0[i] {
                        r.ann = strip_homer_number(strip_dash_number(n)).to_string();
                    }
                    if let Some(n) = &full.0[i] {
                        r.fullann = strip_homer_number(strip_dash_number(n)).to_string();
                    }
                }
                stats_text = basic.1 + &full.1;
            }
            if organism != "unknown" {
                organism_genes(&organism, &mut acc2gene, &mut gene);
            }
            gene_table(&gtf, &mut acc2gene, &mut gene);
        } else if let Some(pkg) = &package {
            let tss = pkg.file("tss");
            if tss_done {
            } else if let Some(c) = &ctss_file {
                custom_tss(&mut rows, c, genome_arg);
            } else if tss.is_file() {
                assign_tss(&mut rows, &package_tss(&tss));
            } else {
                eprintln!(
                    "\tSkipping TSS assignment (can't find file for genome {})",
                    genome_arg
                );
                eprintln!("\t\tCan't find promoterFile {}", tss.display());
            }
            if !no_ann {
                let pick = |kind: &str| {
                    let f = pkg.file(kind);
                    if f.is_file() {
                        f
                    } else {
                        pkg.file("annotation")
                    }
                };
                let (mut basic_f, full_f) = (pick("basic.annotation"), pick("full.annotation"));
                if let Some(c) = &custom_ann {
                    basic_f = std::path::PathBuf::from(c);
                }
                let run = |f: &std::path::Path| -> Option<(Vec<Option<String>>, String)> {
                    let lib = read_annotation_file(f)?;
                    let (res, st) = assign(&rows, &lib);
                    Some((
                        res.into_iter()
                            .map(|r| r.map(|n| lib.names[n as usize].clone()))
                            .collect(),
                        st,
                    ))
                };
                let basic = run(&basic_f);
                if basic.is_none() {
                    eprintln!(
                        "\tCould not find basic annotation file ({})",
                        basic_f.display()
                    );
                }
                let full = run(&full_f);
                if full.is_none() {
                    eprintln!(
                        "\tCould not find full/detailed annotation file ({})",
                        full_f.display()
                    );
                }
                for (i, r) in rows.iter_mut().enumerate() {
                    if let Some(Some(n)) = basic.as_ref().map(|b| &b.0[i]) {
                        r.ann = strip_homer_number(strip_dash_number(n)).to_string();
                    }
                    if let Some(Some(n)) = full.as_ref().map(|b| &b.0[i]) {
                        r.fullann = strip_homer_number(strip_dash_number(n)).to_string();
                    }
                }
                stats_text =
                    basic.map_or(String::new(), |b| b.1) + &full.map_or(String::new(), |b| b.1);
            }
            if organism != "unknown" {
                organism_genes(&organism, &mut acc2gene, &mut gene);
            }
        } else if let Some(c) = &ctss_file {
            if !tss_done {
                custom_tss(&mut rows, c, genome_arg);
            }
            if !no_ann {
                eprintln!("\tSkipping annotation (no -gtf file given)");
            }
            if organism != "unknown" {
                organism_genes(&organism, &mut acc2gene, &mut gene);
            }
        } else {
            if !tss_done {
                eprintln!("\tSkipping TSS assignment and annotation (no -gtf file given)");
            }
            if organism != "unknown" {
                organism_genes(&organism, &mut acc2gene, &mut gene);
            }
        }
    }
    if tss_mode {
        for r in rows.iter_mut() {
            r.tss = match r.id.find("-HOMER") {
                Some(i) => r.id[..i].to_string(),
                None => r.id.clone(),
            };
            r.tss_dist = "0".into();
        }
    }
    if let (Some(d), false, true) = (&go_dir, no_gene, organism != "unknown") {
        eprintln!("\tPerforming Gene Ontology Analysis...");
        let mut seen: HashSet<&str> = HashSet::new();
        let ids: Vec<String> = rows
            .iter()
            .filter(|r| r.tss != "NA" && seen.insert(r.tss.as_str()))
            .map(|r| r.tss.clone())
            .collect();
        crate::go::find_go(&ids, &organism, d);
    }
    if let Some(d) = &genome_ontology {
        eprintln!("\t--------------------------------------");
        eprintln!("\tPerforming Genome Ontology Analysis...");
        let mut text = String::new();
        for l in &pos {
            text.push_str(&l.join("\t"));
            text.push('\n');
        }
        let name = format!("{}.pos", std::process::id() as f64 / 1e6);
        crate::annotate_extra::genome_ontology(&text, &name, genome_arg, d);
    }
    if let Some(f) = &ann_stats {
        if fs::write(f, &stats_text).is_err() {
            eprintln!("!! Could not open {} for annotation stats!", f);
        }
    }

    // ---- tag directories, inputs, bedGraph and wiggle files ----
    #[derive(Clone, Copy, PartialEq)]
    enum Kind {
        Tag,
        Input,
        BedGraph,
        Wig,
    }
    struct DirCol {
        name: String,
        kind: Kind,
        total_s: String,
        total: f64,
        factor: String,
        values: Vec<Option<String>>,
        back: bool,
    }
    let mut dir_cols: Vec<DirCol> = Vec::new();
    let mut specs: Vec<(String, Kind)> = Vec::new();
    specs.extend(tag_dirs.iter().map(|d| (d.clone(), Kind::Tag)));
    specs.extend(input_dirs.iter().map(|d| (d.clone(), Kind::Input)));
    specs.extend(bedgraph_files.iter().map(|d| (d.clone(), Kind::BedGraph)));
    specs.extend(wig_files.iter().map(|d| (d.clone(), Kind::Wig)));
    eprintln!("\tCounting Tags in Peaks from each directory...");
    let half_local = local.div_euclid(2);
    // rows HOMER's peak reader keeps, as a PeakLibrary for coverage files
    let cov_lib = || {
        let mut lib = findpeaks::PeakLibrary::new(1_000_000);
        let mut row_of = Vec::new();
        for (ri, r) in rows.iter().enumerate() {
            if let Some(st) = r.lib_strand {
                lib.add(crate::annotate_hist::make_peak(&r.id, &r.chr, r.s, r.e, st));
                row_of.push(ri);
            }
        }
        (lib, row_of)
    };
    let cov_values = |file: &str, wig: bool, fixed: bool, h: i32, tag_adjust: i32| {
        let (lib, row_of) = cov_lib();
        let cp = crate::annotate_cov::CovPeaks::new(
            lib,
            fixed,
            findpeaks::NULL_OFFSET,
            -h,
            h,
            tag_adjust,
        );
        let mut values: Vec<Option<String>> = vec![None; rows.len()];
        for (i, links) in cp.links(file, wig) {
            values[row_of[i]] = Some(crate::annotate_cov::average(&cp.lib, i, &links));
        }
        values
    };
    let tag_values =
        |dir: &str, frag: &str, strand: &str, pc: &str, half: Option<i32>, ratio: bool| {
            let mut tags = TagSet::open(dir, false)
                .unwrap_or_else(|e| fail(&format!("Could not open tag directory {}: {}", dir, e)));
            let counts = crate::annotate_hist::count_in_peaks(
                &mut tags,
                rows.iter()
                    .map(|r| (r.id.as_str(), r.chr.as_str(), r.s, r.e, r.lib_strand)),
                frag,
                strand,
                pc,
                half,
                ratio,
            );
            counts
                .iter()
                .map(|c| {
                    c.map(|v| {
                        if v.is_nan() {
                            "NA".into()
                        } else {
                            format!("{:.2}", v)
                        }
                    })
                })
                .collect::<Vec<Option<String>>>()
        };
    let frag_adjust = if frag_length == "auto" {
        findpeaks::TAGADJUST_AUTO
    } else {
        (perl_num(&frag_length) / 2.0).floor() as i32
    };
    for (name, kind) in &specs {
        let (total_s, total) = match kind {
            Kind::Tag | Kind::Input => crate::annotate_hist::tag_total(name, &pc),
            _ => ("0".to_string(), 0.0),
        };
        let values = match kind {
            Kind::Tag | Kind::Input => tag_values(
                name,
                &frag_length,
                &strand_flag,
                &pc,
                if given { None } else { Some(half_size as i32) },
                ratio,
            ),
            Kind::BedGraph | Kind::Wig => cov_values(
                name,
                *kind == Kind::Wig,
                given,
                half_size as i32,
                frag_adjust,
            ),
        };
        dir_cols.push(DirCol {
            name: name.clone(),
            kind: *kind,
            total_s: total_s.clone(),
            total,
            factor: "1".into(),
            values,
            back: false,
        });
        if local > 0 && !given {
            // HOMER counts the local background with getPeakTags defaults
            // (both strands, no fragment shift, no per-bp limit)
            let factor = format!("{:.1}", local as f64 / size_num as f64);
            let values = match kind {
                Kind::Tag | Kind::Input => {
                    tag_values(name, "0", "both", "0", Some(half_local as i32), false)
                }
                Kind::BedGraph | Kind::Wig => {
                    cov_values(name, *kind == Kind::Wig, false, half_local as i32, 0)
                }
            };
            dir_cols.push(DirCol {
                name: format!("{}-x{}", name, factor),
                kind: *kind,
                total_s,
                total,
                factor: "1".into(),
                values,
                back: true,
            });
        }
    }
    let is_tag = |k: Kind| k == Kind::Tag || k == Kind::Input;
    if !ratio && adjust_flag && !nfr {
        let mut norm = perl_num(&norm_value);
        if norm < 1.0 {
            let mut nn = 0.0;
            for d in dir_cols.iter().filter(|d| is_tag(d.kind)) {
                norm += d.total;
                nn += 1.0;
            }
            if nn > 0.0 {
                norm /= nn;
            }
            norm_value = perl_fmt(norm);
        }
        for d in dir_cols.iter_mut().filter(|d| is_tag(d.kind)) {
            if d.total < 1.0 {
                continue;
            }
            let ratio = norm / d.total;
            eprintln!("\tRatio for {} : {}", d.name, perl_fmt(ratio));
            d.factor = format!("{:.2}", ratio);
            for (v, r) in d.values.iter_mut().zip(rows.iter()) {
                if let Some(s) = v {
                    let mut x = perl_num(s) * ratio;
                    if fpkm {
                        let mut pl = (r.e - r.s) as f64;
                        if pl < 0.001 {
                            pl = 1.0;
                        }
                        x *= 1000.0 / pl;
                    }
                    *s = format!("{:.2}", x);
                }
            }
        }
    }
    let input_cols: Vec<DirCol> = {
        let (inp, rest): (Vec<DirCol>, Vec<DirCol>) =
            dir_cols.into_iter().partition(|d| d.kind == Kind::Input);
        dir_cols = rest;
        inp
    };

    // DESeq2 on the rounded read counts (HOMER: R and DESeq2); the values are
    // printed as R writes them
    if let Some(method) = adv_norm {
        if !dir_cols.is_empty() {
            let ids: Vec<String> = rows.iter().map(|r| r.id.clone()).collect();
            let counts: Vec<Vec<f64>> = (0..rows.len())
                .map(|i| {
                    dir_cols
                        .iter()
                        .map(|d| {
                            d.values[i]
                                .as_ref()
                                .map_or(0.0, |v| (perl_num(v) + 0.5).floor())
                        })
                        .collect()
                })
                .collect();
            match crate::deseq2::transform_or_r(&ids, &counts, method) {
                Some(t) => {
                    for (i, row) in t.into_iter().enumerate() {
                        for (d, v) in dir_cols.iter_mut().zip(row) {
                            if let Some(s) = d.values[i].as_mut() {
                                *s = v;
                            }
                        }
                    }
                }
                None => {
                    // HOMER's message (its two prints run in this order)
                    eprintln!(
                        "\tEither there are too few samples (2 is not enough), or something is wrong with the R/DEseq2 install"
                    );
                    eprintln!(
                        "!!!Error: Something probably went wrong with running rlog with R/DESeq2\n1"
                    );
                }
            }
        }
    }

    // ---- output ----
    let (all_individuals, snps) = match &vcf_file {
        Some(f) => {
            eprintln!("\tExtracting genetic variation information from VCF file...");
            // HOMER passes the names on only when there are at least two
            let pick: &[String] = if individuals.len() > 1 {
                &individuals
            } else {
                &[]
            };
            vcf_snps(&rows, f, given, half_size, pick, edit_distance)
        }
        None => (Vec::new(), Vec::new()),
    };
    eprintln!("\tOutputing Annotation File...");
    let mut out = String::new();
    let _ = write!(
        out,
        "PeakID (cmd={})\tChr\tStart\tEnd\tStrand\t{}\tFocus Ratio/Region Size",
        cmd,
        if tss_mode { "Not Used" } else { "Peak Score" }
    );
    if !no_gene {
        out.push_str(
            "\tAnnotation\tDetailed Annotation\tDistance to TSS\tNearest PromoterID\tEntrez ID\tNearest Unigene\tNearest Refseq\tNearest Ensembl\tGene Name\tGene Alias\tGene Description\tGene Type",
        );
    }
    if cpg_flag {
        out.push_str("\tCpG%\tGC%");
    }
    if cons_flag {
        out.push_str("\tConservation Average (0=low to 1=high conservation)");
    }
    if !all_individuals.is_empty() {
        if edit_distance {
            for n in &all_individuals {
                let _ = write!(out, "\t{} Edit Distance from ref", n);
            }
        } else {
            // sic: HOMER leaves the parenthesis open
            let _ = write!(out, "\tSNPs ({}", all_individuals.join(","));
        }
    }
    for d in &dir_cols {
        match d.kind {
            Kind::BedGraph => {
                let _ = write!(out, "\t{} bedGraph avg over {} bp", d.name, size);
            }
            Kind::Wig => {
                let _ = write!(out, "\t{} wig avg over {} bp", d.name, size);
            }
            _ if fpkm => {
                let _ = write!(out, "\t{} FPKM", d.name);
            }
            _ => {
                let _ = write!(
                    out,
                    "\t{} Tag Count in {} bp ({} Total, normalization factor = {}, effective total = {})",
                    d.name, size, d.total_s, d.factor, norm_value
                );
            }
        }
    }
    if !input_cols.is_empty() {
        eprintln!("\tNormalizing tag counts by input (pseudo={})", pseudo);
        let ps = perl_num(&pseudo);
        let ninput = input_cols.len();
        for ri in 0..rows.len() {
            for (i, inp) in input_cols.iter().enumerate() {
                let iv = inp.values[ri].as_deref().map_or(0.0, perl_num);
                let mut j = i;
                while j < tag_dirs.len() {
                    // the j-th tag directory column (local background
                    // columns sit between them)
                    if let Some(d) = dir_cols
                        .iter_mut()
                        .filter(|d| d.kind == Kind::Tag && !d.back)
                        .nth(j)
                    {
                        let v = d.values[ri].as_deref().map_or(0.0, perl_num);
                        let vv = ((v + ps) / (iv + ps)).ln() / 2f64.ln();
                        d.values[ri] = Some(perl_fmt(vv));
                    }
                    j += ninput;
                }
            }
        }
    }
    let peak_cols: Vec<Vec<Option<String>>> = peak_files
        .iter()
        .map(|f| nearby_peaks(&rows, f, &strand_flag, p_mode))
        .collect();
    for f in &peak_files {
        let _ = write!(out, "\t{} Distance to nearest Peak, Peak ID", f);
    }
    for m in &motif_names {
        if mscore {
            let _ = write!(out, "\t{} Best Motif log-odds Score", m);
        } else {
            let _ = write!(
                out,
                "\t{} Distance From Peak(sequence,strand,conservation)",
                m
            );
        }
    }
    out.push('\n');

    let numeric = rows.iter().all(|r| {
        !r.v.is_empty()
            && r.v != "."
            && r.v
                .bytes()
                .all(|c| c.is_ascii_digit() || matches!(c, b'-' | b'.' | b'+' | b'e'))
    });
    let mut order: Vec<usize> = (0..rows.len()).collect();
    if numeric {
        let vals: Vec<f64> = rows.iter().map(|r| perl_num(&r.v)).collect();
        order.sort_by(|&a, &b| {
            vals[b]
                .partial_cmp(&vals[a])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    } else {
        order.sort_by(|&a, &b| rows[b].v.as_bytes().cmp(rows[a].v.as_bytes()));
    }
    let gene_data_cells = |_ri: usize, _blanks: &mut usize| String::new();
    let mut total_rows = 0usize;
    for &ri in &order {
        let r = &rows[ri];
        let row_start = out.len();
        let mut blanks = 0;
        let _ = write!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.id,
            r.chr,
            r.start,
            r.end,
            if r.minus { '-' } else { '+' },
            r.v,
            r.fdr
        );
        if !no_gene {
            let _ = write!(out, "\t{}\t{}\t{}", r.ann, r.fullann, r.tss_dist);
            let mut tss_id = r.tss.as_str();
            let alt = strip_version(tss_id);
            if !acc2gene.contains_key(tss_id) && acc2gene.contains_key(alt) {
                tss_id = alt;
            }
            match acc2gene
                .get(tss_id)
                .filter(|g| g.as_str() != "NA")
                .and_then(|g| gene.get(g).map(|rec| (g, rec)))
            {
                Some((gid, rec)) => {
                    let _ = write!(
                        out,
                        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        r.tss,
                        gid,
                        rec.ug,
                        rec.refseq,
                        rec.ensembl,
                        rec.name,
                        rec.alias,
                        rec.desc,
                        rec.ttype
                    );
                }
                None => {
                    let _ = write!(out, "\t{}\t\t\t\t\t\t\t\t", r.tss);
                }
            }
        }
        if cpg_flag {
            let _ = write!(out, "\t{}\t{}", r.cpg, r.gc);
            blanks += (r.cpg == "NA" || r.cpg.is_empty()) as usize;
            blanks += (r.gc == "NA" || r.gc.is_empty()) as usize;
        }
        if cons_flag {
            out.push('\t');
            out.push_str(&cons_col[ri]);
            blanks += (cons_col[ri] == "NA" || cons_col[ri].is_empty()) as usize;
        }
        if !all_individuals.is_empty() {
            let v = snps[ri].as_deref();
            if edit_distance {
                let parts: Vec<&str> = v.map(|v| v.split(',').collect()).unwrap_or_default();
                for k in 0..all_individuals.len() {
                    out.push('\t');
                    out.push_str(parts.get(k).copied().unwrap_or("0"));
                }
            } else {
                out.push('\t');
                out.push_str(v.unwrap_or(""));
            }
        }
        for d in &dir_cols {
            out.push('\t');
            match &d.values[ri] {
                Some(v) => out.push_str(v),
                None => blanks += 1,
            }
        }
        for col in &peak_cols {
            out.push('\t');
            match &col[ri] {
                Some(v) => out.push_str(v),
                None => blanks += 1,
            }
        }
        for m in &motif_names {
            let mut s = String::new();
            let mut n = 0;
            let mut min_dist: Option<i64> = None;
            if let Some(list) = sites[ri].get(m) {
                let mut idx: Vec<usize> = (0..list.len()).collect();
                idx.sort_by_key(|&k| list[k].p);
                let mut c = 0;
                for &k in idx.iter() {
                    let site = &list[k];
                    if mscore {
                        s.push_str(&site.score);
                        break;
                    }
                    if remove_close != 0 && !site.valid {
                        continue;
                    }
                    n += 1;
                    if c > 0 {
                        s.push(',');
                    }
                    c += 1;
                    let _ = write!(
                        s,
                        "{}({},{},{:.2})",
                        site.p,
                        site.seq,
                        site.dir,
                        site.cons / 9.0
                    );
                    if min_dist.is_none_or(|d| site.p.abs() < d.abs()) {
                        min_dist = Some(site.p);
                    }
                }
            }
            if nmotifs {
                s = n.to_string();
            }
            if mdist {
                s = min_dist.map(|d| d.to_string()).unwrap_or_default();
            }
            out.push('\t');
            out.push_str(&s);
        }
        out.push_str(&gene_data_cells(ri, &mut blanks));
        out.push('\n');
        total_rows += 1;
        if noblanks && blanks > 0 {
            out.truncate(row_start);
        }
    }
    if noblanks {
        // sic: HOMER never counts the rows it removes
        eprintln!("\tRemoved 0 with missing data (out of {})", total_rows);
    }
    let stdout = io::stdout();
    let mut lock = stdout.lock();
    let _ = lock.write_all(out.as_bytes());
    eprintln!("\tDone annotating peaks file\n");
}

/// annotatePeaks.pl -center: move each region onto the motif site nearest
/// its center (or, with -multi, print one region per site).
#[allow(clippy::too_many_arguments)]
fn center_on_motif(
    rows: &[Row],
    seqs: &[Seq],
    mfile: &str,
    offset: i64,
    revopp: bool,
    mscore: bool,
    mirror: bool,
    multi: bool,
    given: bool,
    size: i64,
) {
    eprintln!("\tLooking for motifs to center regions...");
    let set = SeqSet {
        seqs: seqs.to_vec(),
        num_target: 0.0,
        num_background: 0.0,
    };
    let packed = scan::Packed::new(&set.seqs);
    let strand = if revopp { Strand::Both } else { Strand::Pos };
    let mtext = fs::read(mfile)
        .map(|b| String::from_utf8_lossy(&b).into_owned())
        .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", mfile)));
    let mut motifs = motif::parse_motifs(&mtext);
    let found = if mscore {
        known::best_scores(&set, &mut motifs, strand, Some(offset as i32))
    } else {
        known::find_sites(&set, &packed, &mut motifs, strand, Some(offset as i32))
    };
    let row_ix: HashMap<&str, usize> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.id.as_str(), i))
        .collect();
    // (distance, direction, score) of the nearest site
    let mut best: Vec<Option<(i64, i64, String)>> = vec![None; rows.len()];
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    let mut num_multi = 0usize;
    for l in found.lines() {
        let line: Vec<&str> = l.split('\t').collect();
        if line.len() < 6 {
            continue;
        }
        let Some(&ri) = row_ix.get(line[0]) else {
            continue;
        };
        let r = &rows[ri];
        let dir = if line[4] == "+" || line[4] == "0" {
            0
        } else {
            1
        };
        let mut pos = perl_int(line[1]);
        if mirror {
            pos = -pos;
        }
        if given {
            pos -= (r.e - r.s).div_euclid(2);
        }
        let score = line[5].to_string();
        let closer = match &best[ri] {
            None => true,
            Some((d, _, _)) => pos.abs() < d.abs(),
        };
        if closer {
            best[ri] = Some((pos, dir, score.clone()));
        }
        if multi {
            let (mut start, mut end, mut dd) = (r.s, r.e, r.minus as i64);
            if dd == 0 {
                start += pos;
                end += pos;
                if dir == 1 {
                    dd = 1;
                }
            } else {
                start -= pos;
                end -= pos;
                if dir == 1 {
                    dd = 0;
                }
            }
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.id, r.chr, start, end, dd, r.v, score
            );
            num_multi += 1;
        }
    }
    if multi {
        let _ = out.flush();
        eprintln!("\tCentered on {} motifs total\n", num_multi);
        return;
    }
    let (mut good, mut total_change) = (0i64, 0i64);
    for (r, b) in rows.iter().zip(&best) {
        let Some((d, change_dir, score)) = b else {
            continue;
        };
        if !given && d.abs() > size {
            continue;
        }
        good += 1;
        total_change += d.abs();
        let (mut start, mut end, mut dir) = (r.s, r.e, r.minus as i64);
        if dir == 0 {
            start += d;
            end += d;
            if *change_dir == 1 {
                dir = 1;
            }
        } else {
            start -= d;
            end -= d;
            if *change_dir == 1 {
                dir = 0;
            }
        }
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.id, r.chr, start, end, dir, r.v, score
        );
    }
    let _ = out.flush();
    let (avg, status) = if good > 0 {
        (perl_fmt(total_change as f64 / good as f64), "successful")
    } else {
        ("N/A".to_string(), "failed")
    };
    eprintln!("\nTotal Peaks/Regions:     {}", rows.len());
    eprintln!("Total Peaks re-centered: {}", good);
    eprintln!("Avg. Adjustement size:   {}", avg);
    eprintln!("\nPeak/Region centering was {}", status);
}

/// annotatePeaks.pl -p: for each region, the nearest peak of another file
/// (annotateRelativePosition.pl with region midpoints) or, with -pcount,
/// the number of its peaks that overlap the region.
fn nearby_peaks(rows: &[Row], file: &str, strand_flag: &str, mode: u8) -> Vec<Option<String>> {
    let same_strand = strand_flag == "+" || strand_flag == "-";
    eprintln!("\tFinding nearby peaks in {}", file);
    let bytes = fs::read(file).unwrap_or_else(|_| fail(&format!("Could not open file {}", file)));
    let mut pos = bed2pos(&String::from_utf8_lossy(&bytes));
    clean_up(&mut pos);
    // for -pcount, mergePeaks sees the peaks on their own strands (HOMER
    // flips the strands of the file twice for -strand -)
    let mut overlap: HashMap<String, Vec<(i64, i64, u8)>> = HashMap::new();
    // targets: (chr, strand group) -> (midpoint, strand, id, start, end)
    let mut targets: HashMap<(String, u8), Vec<(i64, u8, String, i64, i64)>> = HashMap::new();
    let mut seen: HashMap<(String, u8, String), usize> = HashMap::new();
    for l in &pos {
        if l.len() < 5 {
            continue;
        }
        let (id, chr, st, en) = (l[0].trim(), l[1].trim(), l[2].trim(), l[3].trim());
        if st.bytes().any(|c| !(c.is_ascii_digit() || c == b'-')) {
            continue;
        }
        let (s, e) = (perl_int(st), perl_int(en));
        let mut d = if l[4].trim() == "-" || l[4].trim() == "1" {
            1u8
        } else {
            0
        };
        overlap.entry(chr.to_string()).or_default().push((s, e, d));
        if strand_flag == "-" {
            d ^= 1;
        }
        let g = if same_strand { d } else { 0 };
        let p = (s + e).div_euclid(2);
        let list = targets.entry((chr.to_string(), g)).or_default();
        let key = (chr.to_string(), g, id.to_string());
        match seen.get(&key) {
            Some(&k) => list[k] = (p, d, id.to_string(), s, e),
            None => {
                seen.insert(key, list.len());
                list.push((p, d, id.to_string(), s, e));
            }
        }
    }
    for v in targets.values_mut() {
        v.sort_by_key(|t| t.0);
    }
    rows.iter()
        .map(|r| {
            let d = r.minus as u8;
            let g = if same_strand { d } else { 0 };
            let found = targets.get(&(r.chr.clone(), g)).filter(|l| !l.is_empty());
            if mode == 3 {
                // mergePeaks -cobound 1: peaks overlapping the region; a
                // region with none still shows 0 when it had a nearest peak
                let n = overlap.get(&r.chr).map_or(0, |v| {
                    v.iter()
                        .filter(|t| t.0 <= r.e && t.1 >= r.s && (!same_strand || t.2 == d))
                        .count()
                });
                return if n > 0 || found.is_some() {
                    Some(n.to_string())
                } else {
                    None
                };
            }
            let list = found?;
            let q = (r.s + r.e).div_euclid(2);
            // nearest midpoint; the one on the left wins a tie
            let right = list.partition_point(|t| t.0 < q);
            let best = if right == 0 {
                0
            } else if right < list.len()
                && (list[right].0 - q).abs() < (q - list[right - 1].0).abs()
            {
                right
            } else {
                right - 1
            };
            let t = &list[best];
            let mut dist = t.0 - q;
            if d == 1 {
                dist = -dist;
            }
            Some(match mode {
                1 => dist.abs().to_string(),
                2 => dist.to_string(),
                _ => format!("{},{}", dist, t.2),
            })
        })
        .collect()
}

/// HomerConfig::revopp: reversed, with upper-case A/T and C/G swapped.
fn perl_revopp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            c => c,
        })
        .collect()
}

/// HOMER's revopp(): reverse complement, anything but ACGT becoming N; a
/// string starting with a digit is only reversed.
fn rev_opp(s: &str) -> String {
    let b = s.as_bytes();
    if b.first().is_some_and(|c| c.is_ascii_digit()) {
        return s.chars().rev().collect();
    }
    b.iter()
        .rev()
        .map(|&c| match c {
            b'A' | b'a' => 'T',
            b'C' | b'c' => 'G',
            b'G' | b'g' => 'C',
            b'T' | b't' => 'A',
            _ => 'N',
        })
        .collect()
}

/// `getPeakTags <pos> -vcf <file> (-peaksnps)`: the variants inside each
/// region with every individual's genotype, or with -editDistance the
/// summed edit distance per individual. Returns the individuals' names and
/// the column text per row.
fn vcf_snps(
    rows: &[Row],
    file: &str,
    given: bool,
    half_size: i64,
    individuals: &[String],
    edit: bool,
) -> (Vec<String>, Vec<Option<String>>) {
    use crate::annotate_hist::make_peak;
    let mut lib = findpeaks::PeakLibrary::new(rows.len() + 1000);
    let mut row_of: Vec<usize> = Vec::new();
    for (ri, r) in rows.iter().enumerate() {
        if let Some(st) = r.lib_strand {
            lib.add(make_peak(&r.id, &r.chr, r.s, r.e, st));
            row_of.push(ri);
        }
    }
    if given {
        lib.set_tag_size_fixed(0, 0);
    } else {
        lib.set_tag_size_ref_pos(findpeaks::NULL_OFFSET, -half_size as i32, half_size as i32);
    }
    let Ok(bytes) = fs::read(file) else {
        eprintln!("!!! Could not open vcf file {} !!!", file);
        return (Vec::new(), vec![None; rows.len()]);
    };
    // genotypes of a variant, and each individual's two allele indices
    struct Snp {
        genotypes: Vec<String>,
        alleles: Vec<(usize, usize)>,
    }
    let mut snps: Vec<Snp> = Vec::new();
    // per peak: (offset, variant)
    let mut per_peak: Vec<Vec<(i32, usize)>> = vec![Vec::new(); lib.peaks.len()];
    let mut names: Vec<String> = individuals.to_vec();
    let mut columns: Vec<Option<usize>> = Vec::new();
    let mut last_chr: Option<String> = None;
    let mut cur: Option<&Vec<usize>> = None;
    let mut index = 0usize;
    let text = String::from_utf8_lossy(&bytes);
    // HOMER's split() ends a field at a newline or carriage return
    let clean = |f: &str| -> String {
        match f.find(['\n', '\r']) {
            Some(i) => f[..i].to_string(),
            None => f.to_string(),
        }
    };
    let chrs = lib.chrs.clone();
    for raw in text.split_inclusive('\n') {
        let line: Vec<String> = raw.split('\t').map(clean).collect();
        if line[0].starts_with('#') {
            if line[0].len() < 2 || line[0].as_bytes()[1] == b'#' {
                continue;
            }
            if line[0].starts_with("#CHR") {
                if names.is_empty() {
                    names = line.iter().skip(9).cloned().collect();
                    columns = (9..line.len()).map(Some).collect();
                } else {
                    columns = names
                        .iter()
                        .map(|n| (9..line.len()).rev().find(|&i| &line[i] == n))
                        .collect();
                    for (n, c) in names.iter().zip(&columns) {
                        if c.is_none() {
                            eprintln!("Warning: Didn't find individual {} in VCF file {}", n, file);
                            eprintln!(
                                "         Maybe you didn't spell it right??? (case-sensitive)"
                            );
                        }
                    }
                }
            }
            continue;
        }
        if line.len() < 5 {
            continue;
        }
        let chr = line[0].clone();
        let pos = perl_int(&line[1]) as i32;
        if last_chr.as_deref() != Some(chr.as_str()) {
            cur = chrs.get(&chr).map(|c| &c.0);
            index = 0;
            eprintln!("\t\t{}", chr);
            last_chr = Some(chr.clone());
        }
        let Some(idx) = cur else { continue };
        while index < idx.len() && lib.peaks[idx[index]].tag_end < pos {
            index += 1;
        }
        if index >= idx.len() {
            continue;
        }
        let mut snp: Option<usize> = None;
        for &pi in &idx[index..] {
            let p = &lib.peaks[pi];
            if pos < p.tag_start {
                break;
            }
            if pos > p.tag_end {
                continue;
            }
            let k = *snp.get_or_insert_with(|| {
                let mut genotypes = vec![line[3].clone()];
                genotypes.extend(line[4].split(',').map(|s| s.to_string()));
                let alleles = columns
                    .iter()
                    .map(|c| {
                        let Some(c) = c else { return (0, 0) };
                        let f = line.get(*c).map(|s| s.as_str()).unwrap_or("");
                        if f == "." {
                            return (0, 0);
                        }
                        let g = f.split(':').next().unwrap_or("");
                        if g == "." {
                            return (0, 0);
                        }
                        let mut parts: Vec<&str> = g.split('/').collect();
                        if parts.len() < 2 {
                            parts = g.split('|').collect();
                        }
                        if parts.len() < 2 {
                            eprintln!("Having trouble parsing...");
                            return (0, 0);
                        }
                        let a = |s: &str| {
                            if s == "." {
                                0
                            } else {
                                perl_int(s).max(0) as usize
                            }
                        };
                        (a(parts[0]), a(parts[1]))
                    })
                    .collect();
                snps.push(Snp { genotypes, alleles });
                snps.len() - 1
            });
            let mut diff = pos - p.ref_pos;
            if p.strand == 1 {
                diff = -diff;
            }
            per_peak[pi].push((diff, k));
        }
    }
    let mut out: Vec<Option<String>> = vec![None; rows.len()];
    if names.is_empty() {
        return (names, out);
    }
    for (pi, list) in per_peak.iter().enumerate() {
        if list.is_empty() {
            continue;
        }
        let minus = lib.peaks[pi].strand == 1;
        let mut s = String::new();
        if edit {
            let mut totals = vec![0.0f64; names.len()];
            for &(_, k) in list {
                let snp = &snps[k];
                let g = &snp.genotypes;
                let l1 = g[0].len();
                let compare: Vec<f64> = (0..g.len())
                    .map(|i| {
                        if i == 0 {
                            return 0.0;
                        }
                        let l2 = g[i].len();
                        if l1 == l2 {
                            return l1 as f64;
                        }
                        let (short, long) = if l1 < l2 {
                            (&g[0], &g[i])
                        } else {
                            (&g[i], &g[0])
                        };
                        let (sb, lb) = (short.as_bytes(), long.as_bytes());
                        let front = sb.iter().zip(lb).take_while(|(a, b)| a == b).count();
                        let back = sb
                            .iter()
                            .rev()
                            .zip(lb.iter().rev())
                            .take_while(|(a, b)| a == b)
                            .count();
                        front.max(back) as f64
                    })
                    .collect();
                for (t, &(a1, a2)) in totals.iter_mut().zip(&snp.alleles) {
                    let c = |a: usize| compare.get(a).copied().unwrap_or(0.0);
                    *t += (c(a1) + c(a2)) / 2.0;
                }
            }
            let v: Vec<String> = totals.iter().map(|t| format!("{:.1}", t)).collect();
            s = v.join(",");
        } else {
            for (n, &(off, k)) in list.iter().enumerate() {
                let snp = &snps[k];
                let geno: Vec<String> = if minus {
                    snp.genotypes.iter().map(|g| rev_opp(g)).collect()
                } else {
                    snp.genotypes.clone()
                };
                if n > 0 {
                    s.push(',');
                }
                let _ = write!(s, "{}({})=", off, geno[0]);
                for (j, &(a1, a2)) in snp.alleles.iter().enumerate() {
                    if j > 0 {
                        s.push(';');
                    }
                    let g = |a: usize| geno.get(a).map(|s| s.as_str()).unwrap_or(".");
                    let _ = write!(s, "{}/{}", g(a1), g(a2));
                }
            }
        }
        out[row_of[pi]] = Some(s);
    }
    (names, out)
}

/// A conservation character as Perl adds it up: a digit is its value,
/// anything else 0.
fn digit(b: u8) -> f64 {
    if b.is_ascii_digit() {
        (b - b'0') as f64
    } else {
        0.0
    }
}

/// `homerTools extract <pos> <genome>/conservation/`: the conservation
/// characters of each region (in its orientation), from per-chromosome
/// `<chr>.fa` files; and the order the regions come out of the extraction
/// (chromosomes in order, regions as their ends are passed).
fn extract_conservation(rows: &[Row], dir: &std::path::Path) -> (Vec<Option<Vec<u8>>>, Vec<usize>) {
    let mut out: Vec<Option<Vec<u8>>> = vec![None; rows.len()];
    let mut by_chr: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, r) in rows.iter().enumerate() {
        if r.lib_strand.is_some() {
            by_chr.entry(r.chr.as_str()).or_default().push(i);
        }
    }
    let mut chrs: Vec<&str> = by_chr.keys().copied().collect();
    chrs.sort_by(|a, b| chr_cmp(a, b));
    let mut order: Vec<usize> = Vec::new();
    for chr in chrs {
        let mut f = dir.join(format!("{}.fa", chr));
        if !f.is_file() {
            f = dir.join(format!("{}.fa.masked", chr));
        }
        let Ok(g) = Genome::open(&f.to_string_lossy()) else {
            eprintln!("\t!!Could not open file for {} (.fa or .fa.masked)", chr);
            continue;
        };
        // HOMER reads the file's first record only if it is this chromosome
        let Some(ci) = g.chrom_index(chr).filter(|&c| c == 0) else {
            continue;
        };
        let len = g.chroms[ci].len as i64;
        let line = g.line_bases(ci);
        let mut idx = by_chr[chr].clone();
        idx.sort_by(|&a, &b| {
            let (x, y) = (&rows[a], &rows[b]);
            x.s.cmp(&y.s)
                .then(x.e.cmp(&y.e))
                .then(x.minus.cmp(&y.minus))
        });
        let mut done: Vec<(i64, usize, usize)> = Vec::new();
        for (k, &i) in idx.iter().enumerate() {
            let r = &rows[i];
            // a region is written once a line past its end has been read
            if r.e >= len {
                continue;
            }
            let mut v = g.fetch_raw(ci, r.s - 1, r.e);
            if r.minus {
                let s = String::from_utf8_lossy(&v).into_owned();
                v = rev_opp(&s).into_bytes();
            }
            out[i] = Some(v);
            done.push((r.e.div_euclid(line), k, i));
        }
        done.sort();
        order.extend(done.into_iter().map(|d| d.2));
    }
    (out, order)
}
