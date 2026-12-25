//! Tag directories (HOMER's `makeTagDirectory` and the `TagLibrary` behind
//! it): aligned reads reduced to (position, strand, length, count) "tags",
//! one file per chromosome, plus the quality-control tables HOMER writes.
//!
//! The file formats and every number in them follow HOMER, including where
//! HOMER's own arithmetic is single precision or passes through a text file.

use std::collections::HashMap;
use std::fs;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

pub const FRAGMENT_LEN_AUTO: i32 = -123456789;
pub const FRAGMENT_LEN_GIVEN: i32 = -12345;
pub const FRAGMENT_LEN_PE: i32 = -123456;
pub const NULL_INT_VALUE: i32 = -123456789;
const MAX_READ_LENGTH: usize = 32000;
const MAX_TAGS_PER_BP: usize = 32000;
const AUTOCORRELATION_HALFWINDOW: i32 = 7;
const AUTOCORRELATION_OFFSETMIN: i32 = 40;
const AUTOCORRELATION_BACKOFFSET: i32 = -2;
const AUTOCORRELATION_RNA_THRESHOLD: f64 = 8.0;
const AUTOCORRELATION_CHIP_THRESHOLD: f64 = 1.5;
const FLOAT_ZERO: f32 = 1e-30;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tag {
    /// Position (1-based) of the 5' end.
    pub p: i32,
    pub len: i32,
    /// Number of reads.
    pub v: f32,
    /// 0 = + strand, 1 = - strand.
    pub d: u8,
}

/// HOMER's tag order: position, strand, then length compared as a signed
/// byte (as in HOMER's comparison function).
pub fn cmp_tags(a: &Tag, b: &Tag) -> std::cmp::Ordering {
    a.p.cmp(&b.p)
        .then(a.d.cmp(&b.d))
        .then((a.len as i8).cmp(&(b.len as i8)))
}

fn chr_index() -> &'static HashMap<String, i32> {
    static INDEX: OnceLock<HashMap<String, i32>> = OnceLock::new();
    INDEX.get_or_init(|| {
        let mut m = HashMap::new();
        let mut index = 1;
        let mut add = |m: &mut HashMap<String, i32>, s: String| {
            m.insert(s, index);
            index += 1;
        };
        for i in 0..=100 {
            add(&mut m, format!("chr{}", i));
            add(&mut m, format!("chr{}_random", i));
            add(&mut m, format!("chr{}L", i));
            add(&mut m, format!("chr{}L_random", i));
            add(&mut m, format!("chr{}R", i));
            add(&mut m, format!("chr{}R_random", i));
        }
        for s in [
            "chrI",
            "chrII",
            "chrIII",
            "chrIV",
            "chrV",
            "chrVI",
            "chrVII",
            "chrVIII",
            "chrIX",
            "chrU",
            "chrU_random",
            "chrX",
            "chrX_random",
            "chrXI",
            "chrXII",
            "chrXIII",
            "chrXIV",
            "chrXV",
            "chrXVI",
            "chrXVII",
            "chrXVIII",
            "chrXIX",
            "chrY",
            "chrY_random",
            "chrZ",
            "chrZ_random",
            "chrM",
            "chrM_random",
            "chrMT",
            "chrMT_random",
            "chrUn",
            "chrUn_random",
            "genome",
            "null",
        ] {
            add(&mut m, s.to_string());
        }
        m
    })
}

/// HOMER's chromosome order: its table of well-known names first, in table
/// order, then everything else alphabetically.
pub fn chr_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    if a == b {
        return Equal;
    }
    let idx = chr_index();
    match (idx.get(a), idx.get(b)) {
        (Some(x), Some(y)) => x.cmp(y),
        (Some(_), None) => Less,
        (None, Some(_)) => Greater,
        (None, None) => a.as_bytes().cmp(b.as_bytes()),
    }
}

/// C `sscanf("%d")`: leading whitespace, optional sign, digits; `None` when
/// no number starts the text (the caller then keeps its old value).
pub fn scan_int(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && (b[i] == b' ' || b[i] == b'\t') {
        i += 1;
    }
    let start = i;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let digits = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == digits {
        return None;
    }
    s[start..i]
        .parse::<i64>()
        .ok()
        .or(Some(if b[start] == b'-' {
            i32::MIN as i64
        } else {
            i32::MAX as i64
        }))
}

/// C `sscanf("%lf")` on the leading part of the text.
pub fn scan_float(s: &str) -> Option<f64> {
    let t = s.trim_start_matches([' ', '\t']);
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let mut seen = false;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        seen = true;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            seen = true;
        }
    }
    if !seen {
        return None;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'-' || b[j] == b'+') {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_digit() {
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    t[..i].parse::<f64>().ok()
}

fn set_int(dst: &mut i32, s: &str) {
    if let Some(v) = scan_int(s) {
        *dst = v as i32;
    }
}

/// A value as it reads back from a tag file written with `precision`
/// decimals.
pub(crate) fn through_file(v: f32, precision: usize) -> f32 {
    format!("{:.*}", precision, v).parse().unwrap_or(v)
}

#[derive(Default, Clone)]
pub struct ChrTags {
    pub name: String,
    pub tags: Vec<Tag>,
    pub total_tags: f64,
    /// Largest position seen.
    pub appearent_size: i64,
    /// Paired-end (Hi-C) tags that start on this chromosome. When these are
    /// in use, `tags` is the single-read view of them.
    pub pe: Vec<crate::petags::PeTag>,
    /// Reads of the first and second file, waiting to be paired.
    pub(crate) r1: Vec<crate::petags::PeRead>,
    pub(crate) r2: Vec<crate::petags::PeRead>,
}

impl ChrTags {
    /// ChrTags::optimizeTags with the sort forced: sort, merge identical
    /// tags, apply the per-position limits.
    pub(crate) fn optimize(&mut self, maxtbp: f32, mintbp: f32, mc: bool) {
        if self.tags.is_empty() {
            return;
        }
        self.tags.sort_by(cmp_tags);
        let tags = &mut self.tags;
        let mut last = 0usize;
        for i in 1..tags.len() {
            let j = i - 1;
            if mc {
                if tags[i].p == tags[j].p && tags[i].d == tags[j].d {
                    // read-depth weighted mean of the two methylation levels
                    let mut sum = (tags[last].v * tags[last].len as f32
                        + tags[i].v * tags[i].len as f32) as f64;
                    let d = (tags[last].len + tags[i].len) as f64;
                    if d > 0.0 {
                        sum /= d;
                    }
                    tags[last].v = sum as f32;
                    tags[last].len = d as i32;
                } else {
                    last += 1;
                    if last != i {
                        tags[last] = tags[i];
                    }
                }
            } else if tags[i].p == tags[j].p && tags[i].d == tags[j].d && tags[i].len == tags[j].len
            {
                tags[last].v += tags[i].v;
            } else {
                last += 1;
                if last == i {
                    continue;
                }
                tags[last] = tags[i];
            }
        }
        tags.truncate(last + 1);
        if maxtbp > 0.0 {
            for t in tags.iter_mut() {
                if t.v > maxtbp {
                    t.v = maxtbp;
                }
            }
        }
        if mintbp > 0.0 {
            for t in tags.iter_mut() {
                if t.v < mintbp {
                    t.v = mintbp;
                }
            }
        }
        self.sum();
    }

    pub(crate) fn sum(&mut self) {
        let mut total = 0.0f64;
        for t in &self.tags {
            total += t.v as f64;
        }
        self.total_tags = total;
    }

    /// ChrTags::adjustTags: clamp counts, then shift each tag `adjust` bp
    /// towards its 3' end (kept within the chromosome's first and last tag).
    pub fn adjust(&mut self, maxtbp: f32, mintbp: f32, adjust: i32) {
        if self.tags.is_empty() {
            return;
        }
        let min_position = self.tags[0].p;
        let max_position = self.tags[self.tags.len() - 1].p;
        if maxtbp > FLOAT_ZERO || mintbp > FLOAT_ZERO {
            let mut total = 0.0f64;
            for t in self.tags.iter_mut() {
                if t.v > maxtbp {
                    t.v = maxtbp;
                }
                if t.v < mintbp {
                    t.v = mintbp;
                }
                total += t.v as f64;
            }
            self.total_tags = total;
        }
        if adjust != 0 {
            for t in self.tags.iter_mut() {
                if t.d == 0 {
                    t.p += adjust;
                } else {
                    t.p -= adjust;
                }
                if t.p > max_position {
                    t.p = max_position;
                }
                if t.p < min_position {
                    t.p = min_position;
                }
            }
            self.tags.sort_by(cmp_tags);
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Unique,
    KeepOne,
    KeepAll,
    BedForce5th,
}

#[derive(Clone, Copy, PartialEq)]
enum Format {
    Unknown,
    Sam,
    Bed,
    Bowtie,
    McpgBed,
    AllC,
    Bismark,
    HicSummary,
}

#[derive(Clone, Copy, PartialEq)]
enum PeRead {
    Both,
    First,
    Second,
}

pub struct TagLibrary {
    pub directory: PathBuf,
    pub chrs: Vec<ChrTags>,
    by_name: HashMap<String, usize>,
    pub name: Option<String>,
    pub genome: Option<String>,
    pub cmd: Option<String>,
    pub total_tags: f64,
    pub total_positions: i64,
    pub fragment_length_setting: i32,
    pub fragment_length_estimate: i32,
    pub peak_size_estimate: i32,
    pub tbp: f64,
    pub average_tags_per_position: f64,
    pub median_tags_per_position: i32,
    pub average_tag_length: f64,
    pub gsize_estimate: i64,
    pub gc_average: f64,
    pub gc_normalized: bool,
    pub oligo_normalized: bool,
    pub single_file: bool,
    pub paired_end: bool,
    /// Names of the chromosomes paired-end tags point to.
    pub pe_names: Vec<String>,
    pub(crate) pe_name_index: HashMap<String, u32>,
    /// 1 or 2 while the first or second file of a pair is being read.
    pub(crate) pe_collect: u8,
    pub(crate) pe_read_name: String,
    pub local_interaction_fraction: f64,
    pub inter_chr_interaction_fraction: f64,
    pub restriction_site: Option<String>,
    pub(crate) pe_single_loaded: bool,
    /// Methylation data: tag values are mC fractions, lengths are read depths.
    pub mc: bool,
    pub mc_min_counts: f64,
    pub precision: usize,
    total_tags_multi_mappers: f64,
    // -single: was the raw genome.tags.tsv already in order?
    raw_sorted: bool,
    raw_last: Option<(usize, i32)>,
    raw_changes: usize,
}

struct ParseOpts {
    mode: Mode,
    format: Format,
    minmapq: f64,
    max_mismatches: i32,
    min_len: i32,
    max_len: i32,
    flip: bool,
    sspe: bool,
    pe_read: PeRead,
    omit_soft: bool,
    /// Cytosine context kept from methylation files (None = all).
    mc_context: Option<&'static str>,
}

/// TagLibrary::getRightCoordFromCIGAR: offset of the read's 5' end from the
/// SAM position, and the length of the aligned block at that end.
/// `Err(true)`: skip the read; `Err(false)`: malformed CIGAR.
fn cigar_offset(cigar: &str, dir: u8, omit_soft: bool) -> Result<(i32, i32), bool> {
    let mut total_len = 0i32;
    let (mut first_start, mut first_end, mut last_start, mut last_end) =
        (-1i32, -1i32, -1i32, -1i32);
    let (mut first_active, mut last_active) = (false, false);
    let b = cigar.as_bytes();
    let mut num_start = 0usize;
    for (i, &c) in b.iter().enumerate() {
        if c.is_ascii_digit() {
            continue;
        }
        if i == num_start {
            return Err(false);
        }
        let n = scan_int(&cigar[num_start..i]).unwrap_or(0) as i32;
        if omit_soft && (c == b'S' || c == b'N') {
            return Err(true);
        }
        match c {
            b'M' | b'=' => {
                if first_start < 0 {
                    first_start = total_len;
                    first_active = true;
                }
                if first_active {
                    first_end = total_len + n;
                }
                if !last_active {
                    last_start = total_len;
                    last_active = true;
                }
                last_end = total_len + n;
                total_len += n;
            }
            b'D' | b'N' | b'X' | b'H' | b'P' => {
                total_len += n;
                first_active = false;
                last_active = false;
            }
            b'I' => total_len -= n,
            _ => {}
        }
        num_start = i + 1;
    }
    if dir == 0 {
        Ok((first_start, first_end - first_start))
    } else {
        Ok((last_end - 1, last_end - last_start))
    }
}

impl TagLibrary {
    pub fn new(directory: &str) -> TagLibrary {
        TagLibrary {
            directory: PathBuf::from(directory),
            chrs: Vec::new(),
            by_name: HashMap::new(),
            name: None,
            genome: None,
            cmd: None,
            total_tags: 0.0,
            total_positions: 0,
            fragment_length_setting: FRAGMENT_LEN_AUTO,
            fragment_length_estimate: NULL_INT_VALUE,
            peak_size_estimate: NULL_INT_VALUE,
            tbp: 0.0,
            average_tags_per_position: 0.0,
            median_tags_per_position: -1,
            average_tag_length: 0.0,
            gsize_estimate: 0,
            gc_average: -1.0,
            gc_normalized: false,
            oligo_normalized: false,
            single_file: false,
            paired_end: false,
            pe_names: Vec::new(),
            pe_name_index: HashMap::new(),
            pe_collect: 0,
            pe_read_name: String::new(),
            local_interaction_fraction: -1.0,
            inter_chr_interaction_fraction: -1.0,
            restriction_site: None,
            pe_single_loaded: false,
            precision: 1,
            mc: false,
            mc_min_counts: 0.0,
            total_tags_multi_mappers: 0.0,
            raw_sorted: true,
            raw_last: None,
            raw_changes: 0,
        }
    }

    pub fn set_frag_length(&mut self, len: i32) {
        self.fragment_length_setting = len;
        self.fragment_length_estimate = len;
    }

    pub(crate) fn chr_mut(&mut self, chr: &str) -> usize {
        if let Some(&i) = self.by_name.get(chr) {
            return i;
        }
        self.chrs.push(ChrTags {
            name: chr.to_string(),
            ..Default::default()
        });
        self.by_name.insert(chr.to_string(), self.chrs.len() - 1);
        self.chrs.len() - 1
    }

    /// TagLibrary::addAlignedTag. The value is kept as it would read back
    /// from the tag file.
    fn add_aligned_tag(&mut self, chr: &str, pos: i32, dir: u8, len: i32, value: f32) {
        let pos = pos.max(1);
        let ci = self.chr_mut(chr);
        let v = through_file(value, self.precision);
        let c = &mut self.chrs[ci];
        if self.pe_collect != 0 {
            let read = crate::petags::PeRead {
                name: self.pe_read_name.as_str().into(),
                p: pos,
                d: dir,
                v,
                len,
            };
            if self.pe_collect == 1 {
                c.r1.push(read);
            } else {
                c.r2.push(read);
            }
            self.total_tags += value as f64;
            return;
        }
        c.tags.push(Tag {
            p: pos,
            len,
            v,
            d: dir,
        });
        if pos as i64 > c.appearent_size {
            c.appearent_size = pos as i64;
        }
        match self.raw_last {
            Some((last_chr, last_pos)) if last_chr == ci => {
                if last_pos > pos {
                    self.raw_sorted = false;
                }
            }
            _ => self.raw_changes += 1,
        }
        self.raw_last = Some((ci, pos));
        self.total_tags += value as f64;
    }

    fn read_alignment(&mut self, path: &str, o: &ParseOpts) -> io::Result<()> {
        let reader: Box<dyn BufRead> = open_maybe_compressed(path)?;
        let mut format = if path.ends_with(".bam") {
            Format::Sam
        } else {
            o.format
        };
        let mut pos = 0i32;
        // bowtie format keeps the previous line to judge uniqueness
        let mut last: Option<(String, i32, u8)> = None;
        let mut last_name = String::new();
        let mut second = false;
        let (mut last_mis, mut last_qual) = (0i32, 0i32);
        let mut len = -1i32;
        let mut reader = reader;
        let mut raw: Vec<u8> = Vec::with_capacity(1024);
        // Bismark reports list every cytosine: lines whose context column
        // cannot match are dropped before they are split into fields
        let ctx_needle = match (format, o.mc_context) {
            (Format::Bismark, Some(c)) => Some(format!("\t{}\t", c).into_bytes()),
            _ => None,
        };
        let ctx_finder = ctx_needle.as_deref().map(memchr::memmem::Finder::new);
        loop {
            raw.clear();
            if reader.read_until(b'\n', &mut raw)? == 0 {
                break;
            }
            if let Some(f) = &ctx_finder {
                if f.find(&raw).is_none() {
                    continue;
                }
            }
            let text = String::from_utf8_lossy(&raw);
            let text = text.trim_end_matches(['\r', '\n']);
            let line: Vec<&str> = text.split('\t').collect();
            if line.len() < 3 {
                continue;
            }
            if format == Format::Unknown {
                if line.len() > 6 && (line[1].starts_with('-') || line[1].starts_with('+')) {
                    eprintln!("\tGuessing that your alignment file is bowtie format");
                    format = Format::Bowtie;
                }
                if format == Format::Unknown && line[0].starts_with("chr") {
                    eprintln!("\tGuessing that your alignment file is BED format");
                    format = Format::Bed;
                }
                if format == Format::Unknown && line.len() > 20 {
                    eprintln!(
                        "\tGuessing that your alignment file is SAM format (lots of columns though...)"
                    );
                    format = Format::Sam;
                }
                if format == Format::Unknown && line.len() == 4 {
                    return Err(io::Error::other(
                        "eland alignment files are not supported; convert to SAM or BED",
                    ));
                }
                if format == Format::Unknown && matches!(line[0], "@SQ" | "@HD" | "@RG") {
                    eprintln!("\tGuessing that your alignment file is SAM format");
                    format = Format::Sam;
                }
                if format == Format::Unknown {
                    format = Format::Sam;
                    eprintln!("\tGuessing (by default) that your alignment file is sam format");
                }
            }
            match format {
                Format::HicSummary => {
                    if line.len() < 7 {
                        continue;
                    }
                    self.paired_end = true;
                    let strand = |s: &str| (s.starts_with('-') != o.flip) as u8;
                    let (p1, p2) = (
                        scan_int(line[2]).unwrap_or(0) as i32,
                        scan_int(line[5]).unwrap_or(0) as i32,
                    );
                    let (d1, d2) = (strand(line[3]), strand(line[6]));
                    self.add_pe_pair(line[1], p1, d1, 1, line[4], p2, d2, 1, 1.0);
                    self.add_pe_pair(line[4], p2, d2, 1, line[1], p1, d1, 1, 1.0);
                }
                Format::Sam => {
                    if line[0].starts_with('@') || line[2].starts_with('*') || line.len() < 10 {
                        continue;
                    }
                    if self.pe_collect != 0 {
                        self.pe_read_name.clear();
                        self.pe_read_name.push_str(line[0]);
                    }
                    let flag = scan_int(line[1]).unwrap_or(0);
                    if flag & 0x4 != 0 {
                        continue;
                    }
                    len = line[9].len() as i32;
                    if self.fragment_length_setting == FRAGMENT_LEN_PE {
                        let pelen = scan_int(line[8]).unwrap_or(0).unsigned_abs() as i32;
                        if pelen > 0 {
                            len = pelen;
                        }
                    }
                    if len < o.min_len || len > o.max_len {
                        continue;
                    }
                    set_int(&mut pos, line[3]);
                    if pos == 0 || line[5].starts_with('*') {
                        continue;
                    }
                    let mut dir = if flag & 0x10 != 0 { 1u8 } else { 0 };
                    if o.flip {
                        dir ^= 1;
                    }
                    if o.sspe && flag & 0x80 != 0 {
                        dir ^= 1;
                    }
                    let paired = flag & 0x1 != 0;
                    if (o.pe_read == PeRead::First && flag & 0x80 != 0)
                        || (o.pe_read == PeRead::Second && flag & 0x80 == 0)
                    {
                        continue;
                    }
                    if o.max_mismatches > -1 {
                        let mut mis = 0;
                        for f in &line[11.min(line.len())..] {
                            if f.len() >= 6 && f.starts_with("MD:Z:") {
                                mis = f[5..].bytes().filter(|c| c.is_ascii_alphabetic()).count()
                                    as i32;
                                break;
                            }
                        }
                        if mis > o.max_mismatches {
                            continue;
                        }
                    }
                    if flag & 0x100 == 0 {
                        self.total_tags_multi_mappers += if paired { 0.5 } else { 1.0 };
                    }
                    if o.mode == Mode::Unique {
                        if flag & 0x100 != 0 {
                            continue;
                        }
                        if o.minmapq < 0.0 {
                            let mut good = true;
                            let (mut aln, mut sec) = (-1e8f64, -1e9f64);
                            for f in &line[11.min(line.len())..] {
                                if f.len() < 6 {
                                    continue;
                                }
                                if let Some(v) = f.strip_prefix("X0:i:") {
                                    if v != "1" {
                                        good = false;
                                    }
                                } else if let Some(v) = f.strip_prefix("AS:i:") {
                                    aln = scan_float(v).unwrap_or(aln);
                                } else if let Some(v) = f.strip_prefix("XS:i:") {
                                    sec = scan_float(v).unwrap_or(sec);
                                }
                            }
                            if !(aln > sec) || !good {
                                continue;
                            }
                        } else if scan_float(line[4]).unwrap_or(0.0) < o.minmapq {
                            continue;
                        }
                    } else if o.mode == Mode::KeepOne && flag & 0x100 != 0 {
                        continue;
                    }
                    let (offset, init_len) = match cigar_offset(line[5], dir, o.omit_soft) {
                        Ok(v) => v,
                        Err(true) => continue,
                        Err(false) => {
                            eprintln!("\tError in read: {}", line[0]);
                            (0, 0)
                        }
                    };
                    let p = pos.wrapping_add(offset);
                    if self.fragment_length_setting != FRAGMENT_LEN_PE {
                        len = init_len;
                    }
                    self.add_aligned_tag(line[2], p, dir, len, if paired { 0.5 } else { 1.0 });
                }
                Format::Bed => {
                    let mut dir = 0u8;
                    if self.pe_collect != 0 {
                        self.pe_read_name.clear();
                        if line.len() > 3 {
                            self.pe_read_name.push_str(line[3]);
                        }
                    }
                    if line.len() > 3 {
                        if line[3].starts_with('+') || line[3].starts_with('-') {
                            if line[3].starts_with('-') {
                                dir = 1;
                            }
                        } else if line.len() > 5 && line[5].starts_with('-') {
                            dir = 1;
                        }
                    }
                    if o.flip {
                        dir ^= 1;
                    }
                    let mut num = 1.0f32;
                    if line.len() > 4 && o.mode == Mode::BedForce5th {
                        if let Some(v) = scan_float(line[4]) {
                            num = v as f32;
                        }
                    }
                    let start = scan_int(line[1]).unwrap_or(0) as i32;
                    let end = scan_int(line[2]).unwrap_or(0) as i32;
                    let p = if dir == 0 { start + 1 } else { end };
                    len = end - start;
                    if len < o.min_len || len > o.max_len {
                        continue;
                    }
                    self.add_aligned_tag(line[0], p, dir, len, num);
                }
                Format::McpgBed => {
                    if line.len() < 11 {
                        continue;
                    }
                    let unm = scan_float(line[9]).unwrap_or(0.0);
                    let m = scan_float(line[10]).unwrap_or(0.0);
                    let total = m + unm;
                    let ratio = if total > 0.0 { m / total } else { 0.0 };
                    let start = scan_int(line[1]).unwrap_or(0) as i32;
                    let end = scan_int(line[2]).unwrap_or(0) as i32;
                    let dir = line[5].starts_with('-') as u8;
                    let p = if dir == 0 { start + 1 } else { end };
                    len = end - start;
                    if len < o.min_len || len > o.max_len {
                        continue;
                    }
                    self.add_aligned_tag(line[0], p, dir, total as i32, ratio as f32);
                }
                Format::AllC => {
                    if line.len() < 7 {
                        continue;
                    }
                    if o.mc_context.is_some_and(|c| c != line[3]) {
                        continue;
                    }
                    let chr = if line[0].starts_with(['c', 'C']) {
                        line[0].to_string()
                    } else {
                        format!("chr{}", line[0])
                    };
                    let unm = scan_float(line[6]).unwrap_or(0.0);
                    let m = scan_float(line[4]).unwrap_or(0.0);
                    let total = m + unm;
                    let ratio = if total > 0.0 { m / total } else { 0.0 };
                    set_int(&mut pos, line[1]);
                    pos = pos.wrapping_add(1);
                    let dir = line[2].starts_with('-') as u8;
                    self.add_aligned_tag(&chr, pos, dir, total as i32, ratio as f32);
                }
                Format::Bismark => {
                    if line.len() < 6 {
                        continue;
                    }
                    if o.mc_context.is_some_and(|c| c != line[5]) {
                        continue;
                    }
                    let unm = scan_float(line[4]).unwrap_or(0.0);
                    let m = scan_float(line[3]).unwrap_or(0.0);
                    let total = m + unm;
                    let ratio = if total > 0.0 { m / total } else { 0.0 };
                    set_int(&mut pos, line[1]);
                    let dir = line[2].starts_with('-') as u8;
                    self.add_aligned_tag(line[0], pos, dir, total as i32, ratio as f32);
                }
                Format::Bowtie => {
                    if line.len() < 6 {
                        continue;
                    }
                    let mut dir = if line[1].starts_with('-') { 1u8 } else { 0 };
                    if o.flip {
                        dir ^= 1;
                    }
                    set_int(&mut pos, line[3]);
                    pos += 1;
                    let taglen = line[4].len() as i32;
                    if dir == 1 {
                        pos += taglen - 1;
                    }
                    len = taglen;
                    if len < o.min_len || len > o.max_len {
                        continue;
                    }
                    let qual = -(line[5].bytes().map(|c| c as i8 as i32).sum::<i32>());
                    let mut mis = 0;
                    if line.len() > 7 && !line[7].is_empty() {
                        mis = line[7].split(',').count() as i32;
                    }
                    let same = line[0] == last_name;
                    let mut good = false;
                    if o.mode == Mode::Unique {
                        if !same {
                            if !second {
                                good = true;
                            }
                            second = false;
                        } else {
                            second = true;
                            if last_qual < qual || last_mis < mis {
                                good = true;
                            }
                        }
                    } else if o.mode == Mode::KeepOne {
                        if !second {
                            good = true;
                        }
                        second = same;
                    }
                    if good {
                        if let Some((c, p, d)) = &last {
                            let (c, p, d) = (c.clone(), *p, *d);
                            self.add_aligned_tag(&c, p, d, len, 1.0);
                        }
                    }
                    last = Some((line[2].to_string(), pos, dir));
                    last_name = line[0].to_string();
                    last_mis = mis;
                    // HOMER never updates the previous line's quality total
                    let _ = &mut last_qual;
                }
                Format::Unknown => unreachable!(),
            }
        }
        if format == Format::Bowtie && !second {
            if let Some((c, p, d)) = last {
                if !(len < o.min_len || len > o.max_len) {
                    self.add_aligned_tag(&c, p, d, len, 1.0);
                }
            }
        }
        Ok(())
    }

    /// TagLibrary::readNewTagFile: add the tags of an existing tag file.
    fn read_new_tag_file(&mut self, path: &Path, o: &ParseOpts) -> io::Result<()> {
        let reader = BufReader::new(fs::File::open(path)?);
        let (mut pos, mut dir, mut value) = (0i32, 0i32, 0.0f32);
        for raw in reader.split(b'\n') {
            let raw = raw?;
            let text = String::from_utf8_lossy(&raw);
            let line: Vec<&str> = text.trim_end_matches('\r').split('\t').collect();
            if line.len() < 5 {
                continue;
            }
            set_int(&mut pos, line[2]);
            set_int(&mut dir, line[3]);
            if let Some(v) = scan_float(line[4]) {
                value = v as f32;
            }
            let mut len = -1i32;
            if line.len() > 5 {
                set_int(&mut len, line[5]);
            }
            let mut d = dir as u8;
            if o.flip {
                d = if d == 0 { 1 } else { 0 };
            }
            if line.len() >= 9 {
                return Err(io::Error::other(
                    "paired-end (Hi-C style) tag files are not supported",
                ));
            }
            if len < o.min_len || len > o.max_len {
                continue;
            }
            self.add_aligned_tag(line[1], pos, d, len, value);
        }
        Ok(())
    }

    pub(crate) fn sort_chrs(&mut self) {
        self.chrs.sort_by(|a, b| chr_cmp(&a.name, &b.name));
        self.by_name = self
            .chrs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.clone(), i))
            .collect();
    }

    pub(crate) fn tag_file(&self, chr: &str) -> PathBuf {
        self.directory.join(format!("{}.tags.tsv", chr))
    }

    fn write_chr(&self, out: &mut impl Write, c: &ChrTags) -> io::Result<()> {
        let mut buf = String::with_capacity(c.tags.len() * 28);
        for t in &c.tags {
            use std::fmt::Write as _;
            let _ = writeln!(
                buf,
                "\t{}\t{}\t{}\t{:.*}\t{}",
                c.name, t.p, t.d, self.precision, t.v, t.len
            );
        }
        out.write_all(buf.as_bytes())
    }

    /// Write the tag files; afterwards the values in memory are what a
    /// reader of those files would see.
    pub(crate) fn save(&mut self) -> io::Result<()> {
        if self.single_file {
            let mut f =
                io::BufWriter::new(fs::File::create(self.directory.join("genome.tags.tsv"))?);
            for c in &self.chrs {
                self.write_chr(&mut f, c)?;
            }
            f.flush()?;
        } else {
            for c in &self.chrs {
                let mut f = io::BufWriter::new(fs::File::create(self.tag_file(&c.name)).map_err(|e| {
                    io::Error::other(format!(
                        "Could not open file {} for printing tags ({}); try the \"-single\" flag",
                        self.tag_file(&c.name).display(),
                        e
                    ))
                })?);
                self.write_chr(&mut f, c)?;
                f.flush()?;
            }
        }
        let precision = self.precision;
        for c in self.chrs.iter_mut() {
            for t in c.tags.iter_mut() {
                t.v = through_file(t.v, precision);
            }
        }
        Ok(())
    }

    /// TagLibrary::optimizeTagFiles
    pub(crate) fn optimize_tag_files(&mut self) -> io::Result<()> {
        eprintln!("\n\tOptimizing tag files...");
        self.sort_chrs();
        self.total_tags = 0.0;
        self.total_positions = 0;
        self.gsize_estimate = 0;
        let single = self.single_file;
        // a single raw file that happened to be in order is left as it is
        let already = single && self.raw_sorted && self.raw_changes <= self.chrs.len();
        for c in self.chrs.iter_mut() {
            if already {
                c.sum();
            } else {
                c.optimize(0.0, 0.0, self.mc);
                if self.mc && self.mc_min_counts > 0.0 {
                    // HOMER re-reads the file it just wrote and drops
                    // positions with too few reads
                    let min = self.mc_min_counts as i32;
                    let precision = self.precision;
                    c.tags.retain_mut(|t| {
                        t.v = through_file(t.v, precision);
                        t.len >= min
                    });
                    c.sum();
                }
            }
            self.total_tags += c.total_tags;
            self.total_positions += c.tags.len() as i64;
            self.gsize_estimate += c.appearent_size;
        }
        if single {
            if !already {
                eprintln!("\tOptimizing single genome.tags.tsv file...");
                eprintln!("\tEstimated genome size = {}", self.gsize_estimate);
            }
        } else {
            eprintln!("\tEstimated genome size = {}", self.gsize_estimate);
            if self.gsize_estimate > 1 {
                self.tbp = self.total_tags / self.gsize_estimate as f64;
                eprintln!("\tEstimated average read density = {:.6} per bp", self.tbp);
            }
        }
        self.save()?;
        // totals per chromosome as a later reader of the files computes them
        for c in self.chrs.iter_mut() {
            c.sum();
        }
        Ok(())
    }

    /// TagLibrary::printTagInfo
    pub fn print_tag_info(&self) -> io::Result<()> {
        let mut s = String::new();
        use std::fmt::Write as _;
        match &self.name {
            Some(n) => {
                let _ = writeln!(s, "name={}\tUnique Positions\tTotal Tags", n);
            }
            None => s.push_str("name\tUnique Positions\tTotal Tags\n"),
        }
        match &self.genome {
            Some(g) => {
                let _ = writeln!(
                    s,
                    "genome={}\t{}\t{:.1}",
                    g, self.total_positions, self.total_tags
                );
            }
            None => {
                let _ = writeln!(
                    s,
                    "genome\t{}\t{:.1}",
                    self.total_positions, self.total_tags
                );
            }
        }
        if self.paired_end {
            s.push_str("pairedEnd=true\n");
        }
        if self.local_interaction_fraction > -0.5 {
            let _ = writeln!(
                s,
                "localInteractionFraction={:.6}",
                self.local_interaction_fraction
            );
        }
        if self.inter_chr_interaction_fraction > -0.5 {
            let _ = writeln!(
                s,
                "interChrInteractionFraction={:.6}",
                self.inter_chr_interaction_fraction
            );
        }
        if self.mc {
            s.push_str("mC=true\n");
        }
        if let Some(site) = &self.restriction_site {
            let _ = writeln!(s, "restrictionSite={}", site);
        }
        let _ = writeln!(
            s,
            "fragmentLengthEstimate={}\t\t",
            self.fragment_length_estimate
        );
        let _ = writeln!(s, "peakSizeEstimate={}\t\t", self.peak_size_estimate);
        let _ = writeln!(s, "tagsPerBP={:.6}\t\t", self.tbp);
        let _ = writeln!(
            s,
            "averageTagsPerPosition={:.3}\t\t",
            self.average_tags_per_position
        );
        let _ = writeln!(
            s,
            "medianTagsPerPosition={}\t\t",
            self.median_tags_per_position
        );
        let _ = writeln!(s, "averageTagLength={:.3}\t\t", self.average_tag_length);
        let _ = writeln!(s, "gsizeEstimate={}\t\t", self.gsize_estimate);
        let _ = writeln!(s, "averageFragmentGCcontent={:.3}\t\t", self.gc_average);
        if self.single_file {
            s.push_str("singleTagFile=true\t\t\n");
        }
        if self.gc_normalized {
            s.push_str("Tag Directory has been GC-normalized\t\t\n");
        }
        if self.oligo_normalized {
            s.push_str("Tag Directory has been oligo-normalized\t\t\n");
        }
        for c in &self.chrs {
            // HOMER prints the count of whichever view it loaded last
            let positions = if self.paired_end && !self.pe_single_loaded {
                c.pe.len()
            } else {
                c.tags.len()
            };
            let _ = writeln!(s, "{}\t{}\t{:.1}", c.name, positions, c.total_tags);
        }
        if let Some(cmd) = &self.cmd {
            let _ = writeln!(s, "cmd={}\t\t", cmd);
        }
        fs::write(self.directory.join("tagInfo.txt"), s)
    }

    /// TagLibrary::normalizeTagCountsLength: scale tags so the read length
    /// distribution follows the one in `ctrl_file`.
    fn normalize_length(
        &mut self,
        ctrl_file: &str,
        min_ratio: f64,
        max_ratio: f64,
    ) -> io::Result<()> {
        fn read(path: &Path, table: &mut [f64], mut longest: Option<&mut usize>) -> io::Result<()> {
            let text = fs::read_to_string(path).map_err(|e| {
                io::Error::other(format!(
                    "!!!Could not open read length distribution file: {}!!! ({})",
                    path.display(),
                    e
                ))
            })?;
            let (mut len, mut frac) = (0i64, 0.0f64);
            for line in text.lines().skip(1) {
                let mut cols = line.split('\t');
                if let Some(v) = cols.next().and_then(scan_int) {
                    len = v;
                }
                if let Some(v) = cols.next().and_then(scan_float) {
                    frac = v;
                }
                if len < 0 || len >= MAX_READ_LENGTH as i64 {
                    eprintln!("!!! Warning - read length out of range: {}", len);
                    continue;
                }
                if let Some(m) = longest.as_deref_mut() {
                    *m = (*m).max(len as usize);
                }
                table[len as usize] = frac;
            }
            Ok(())
        }
        let mut obs = vec![0.0f64; MAX_READ_LENGTH];
        let mut exp = vec![0.0f64; MAX_READ_LENGTH];
        let mut ratio = vec![1.0f64; MAX_READ_LENGTH];
        let mut longest = 0usize;
        read(Path::new(ctrl_file), &mut exp, Some(&mut longest))?;
        read(
            &self.directory.join("tagLengthDistribution.txt"),
            &mut obs,
            None,
        )?;
        let pseudo = 0.00001;
        let mut text = String::from("\tLen\tObs\tExp\tRatio\n");
        for i in 0..=longest {
            ratio[i] = ((exp[i] + pseudo) / (obs[i] + pseudo))
                .min(max_ratio)
                .max(min_ratio);
            text.push_str(&format!(
                "\t{}\t{:.6}\t{:.6}\t{:.6}",
                i, obs[i], exp[i], ratio[i]
            ));
            text.push('\n');
        }
        fs::write(self.directory.join("tagLengthNormalization.txt"), text)?;
        for c in self.chrs.iter_mut() {
            let mut total = 0.0f64;
            for t in c.tags.iter_mut() {
                let r = ratio[(t.len.max(0) as usize).min(MAX_READ_LENGTH - 1)];
                t.v = (t.v as f64 * r) as f32;
                total += t.v as f64;
            }
            c.total_tags = total;
        }
        self.sum_chr_totals();
        self.save()
    }

    /// Library total as the sum over chromosomes in HOMER's order.
    pub(crate) fn sum_chr_totals(&mut self) {
        let mut order: Vec<usize> = (0..self.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&self.chrs[a].name, &self.chrs[b].name));
        self.total_tags = 0.0;
        for ci in order {
            self.total_tags += self.chrs[ci].total_tags;
        }
    }

    /// TagLibrary::removeTagSpikes: drop the tags in `size` bp windows that
    /// hold more than `fold` times the average number of tags.
    pub(crate) fn remove_spikes(&mut self, size: i32, fold: f64) {
        eprintln!(
            "\tRemoving tags spikes ({} bp regions with >{:.1}x tags than average)...",
            size, fold
        );
        let mut order: Vec<usize> = (0..self.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&self.chrs[a].name, &self.chrs[b].name));
        let old_positions = self.total_positions;
        let old_total = self.total_tags;
        let size = size as i64;
        // window totals by chromosome
        let mut windows: Vec<Vec<f64>> = vec![Vec::new(); self.chrs.len()];
        let (mut sum, mut n) = (0.0f64, 0usize);
        for &ci in &order {
            let c = &self.chrs[ci];
            let mut index = 0;
            let mut chr_total = 0.0f64;
            let mut i = 0i64;
            while i < c.appearent_size {
                let mut local = 0.0f64;
                while index < c.tags.len() && (c.tags[index].p as i64) < i + size {
                    if c.tags[index].p as i64 >= i {
                        local += c.tags[index].v as f64;
                    }
                    index += 1;
                }
                chr_total += local;
                windows[ci].push(local as f32 as f64);
                i += size;
            }
            n += windows[ci].len();
            sum += chr_total;
        }
        let avg = if n > 0 { sum / n as f64 } else { 0.0 };
        eprintln!("\t\tAverage tags per {} bp is {:.1}", size, avg);
        let mut bad = 0usize;
        self.total_positions = 0;
        self.total_tags = 0.0;
        for &ci in &order {
            let w = &windows[ci];
            let spikes: Vec<bool> = w.iter().map(|&v| v > avg * fold).collect();
            bad += spikes.iter().filter(|&&b| b).count();
            let c = &mut self.chrs[ci];
            // a window covers start..=start+size, so a tag on a boundary
            // also belongs to the window before it
            c.tags.retain(|t| {
                let p = t.p as i64;
                let k = p.div_euclid(size);
                let hit = |k: i64| k >= 0 && (k as usize) < spikes.len() && spikes[k as usize];
                !(hit(k) || (p % size == 0 && hit(k - 1)))
            });
            c.sum();
            self.total_positions += c.tags.len() as i64;
            self.total_tags += c.total_tags;
        }
        eprintln!(
            "\t\t{} of {} regions exceeded tag coverage limit ({:.1}%)",
            bad,
            n,
            100.0 * bad as f64 / n as f64
        );
        eprintln!(
            "\t\tNew Total Positions: {} ({:.2}% kept)",
            self.total_positions,
            self.total_positions as f64 / old_positions as f64 * 100.0
        );
        eprintln!(
            "\t\tNew Total Tags: {:.1} ({:.2}% kept)",
            self.total_tags,
            self.total_tags / old_total * 100.0
        );
    }

    /// TagLibrary::filterReadsWithOligo: keep or remove the reads that have
    /// `oligo` in the genome `offset` bp from their 5' end.
    fn filter_reads(
        &mut self,
        genome_path: &str,
        oligo: &str,
        offset: i32,
        keep: bool,
    ) -> io::Result<()> {
        eprintln!("\tFiltering reads based on presense of a sequence");
        let genome = crate::genome::Genome::open(genome_path)?;
        let want: Vec<u8> = oligo
            .bytes()
            .map(|b| match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                b'N' => 4,
                _ => 255,
            })
            .collect();
        let olen = want.len() as i64;
        let before = self.total_tags;
        let mut order: Vec<usize> = (0..self.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&self.chrs[a].name, &self.chrs[b].name));
        for ci in order {
            let c = &mut self.chrs[ci];
            let Some(gi) = genome.chrom_index(&c.name) else {
                eprintln!("Couldn't open a sequence file for \"{}\"", c.name);
                continue;
            };
            eprintln!("\t\t{}", c.name);
            // only the few bases next to each read are needed, so read them
            // from the mapped genome instead of decoding the chromosome
            let chr_len = genome.chroms[gi].len as i64;
            let mut buf: Vec<u8> = Vec::with_capacity(want.len());
            c.tags.retain(|t| {
                let (start, end) = if t.d == 0 {
                    (
                        t.p as i64 + offset as i64,
                        t.p as i64 + offset as i64 + olen - 1,
                    )
                } else {
                    (
                        t.p as i64 - offset as i64 - olen + 1,
                        t.p as i64 - offset as i64,
                    )
                };
                buf.clear();
                if start >= 1 && end < chr_len && end >= start {
                    buf = genome.fetch(gi, start - 1, end, false);
                    if t.d != 0 {
                        buf.reverse();
                        for b in buf.iter_mut() {
                            if *b < 4 {
                                *b = 3 - *b;
                            }
                        }
                    }
                }
                (buf == want) == keep
            });
            c.sum();
        }
        self.sum_chr_totals();
        eprintln!(
            "\tKept {:.1} of {:.1} ({:.2}%)",
            self.total_tags,
            before,
            self.total_tags / before * 100.0
        );
        self.save()
    }

    /// TagLibrary::getTagLengthDistribution
    pub(crate) fn tag_length_distribution(&mut self) -> io::Result<()> {
        let max = MAX_READ_LENGTH;
        let mut dist = vec![0.0f64; max];
        for c in &self.chrs {
            for t in &c.tags {
                let len = (t.len.max(0) as usize).min(max - 1);
                dist[len] += t.v as f64;
            }
        }
        self.average_tag_length = 0.0;
        let mut max_value = 0;
        for (i, d) in dist.iter_mut().enumerate() {
            *d /= self.total_tags;
            if *d > 0.0 {
                max_value = i;
            }
            self.average_tag_length += i as f64 * *d;
        }
        let mut s = if self.mc {
            eprintln!(
                "\tAverage read depth (from read depth of data exceeding {:.1} threshold) = {:.1}",
                self.mc_min_counts, self.average_tag_length
            );
            format!(
                "Read depth (Average read depth = {:.6})\tFraction of Positions\n",
                self.average_tag_length
            )
        } else {
            eprintln!("\tAverage tag length = {:.1}", self.average_tag_length);
            format!(
                "Tag Length (Average tag length = {:.6})\tFraction of Tags\n",
                self.average_tag_length
            )
        };
        for (i, d) in dist.iter().enumerate().take(max_value + 1) {
            s.push_str(&format!("{}\t{:.6}\n", i, d));
        }
        let file = if self.mc {
            "mCreadCoverageDistribution.txt"
        } else {
            "tagLengthDistribution.txt"
        };
        fs::write(self.directory.join(file), s)
    }

    /// TagLibrary::getTagCountDistribution
    pub(crate) fn tag_count_distribution(&mut self) -> io::Result<()> {
        let max = MAX_TAGS_PER_BP;
        let scale = if self.mc { 20.0f64 } else { 1.0 };
        let mut dist = vec![0.0f64; max];
        for c in &self.chrs {
            // paired-end directories count their pairs
            let values: Box<dyn Iterator<Item = f32> + '_> = if self.paired_end {
                Box::new(c.pe.iter().map(|t| t.v))
            } else {
                Box::new(c.tags.iter().map(|t| t.v))
            };
            for tv in values {
                let v =
                    ((tv as f64 * scale).floor() as i64).clamp(i32::MIN as i64, (max - 1) as i64);
                dist[v.max(0) as usize] += 1.0;
            }
        }
        // HOMER accumulates the running fraction in single precision
        let mut total_dist = 0.0f32;
        self.average_tags_per_position = 0.0;
        let mut max_value = 0;
        for (i, d) in dist.iter_mut().enumerate() {
            *d /= self.total_positions as f64;
            if *d > 0.0 {
                max_value = i;
            }
            self.average_tags_per_position += i as f64 / scale * *d;
            if total_dist < 0.5 && total_dist as f64 + *d > 0.5 {
                self.median_tags_per_position = i as i32;
            }
            total_dist = (total_dist as f64 + *d) as f32;
        }
        if self.mc {
            let median = self.median_tags_per_position as f64 / scale;
            eprintln!("\tMedian mC/C = {:.2}", median);
            eprintln!("\tAverage mC/C = {:.3}", self.average_tags_per_position);
            let mut s = format!(
                "Tags per tag position (Median = {:.2}, tags per genomic bp = {:.3})\tFraction of Positions\n",
                median, self.tbp
            );
            for (i, d) in dist.iter().enumerate().take(max_value + 1) {
                s.push_str(&format!("{:.2}\t{:.6}\n", i as f64 / scale, d));
            }
            return fs::write(self.directory.join("mCratioDistribution.txt"), s);
        }
        let ideal = (self.tbp * 2.0 + 0.001).ceil() as i32;
        eprintln!(
            "\tMedian tags per position = {} (ideal: {})",
            self.median_tags_per_position, ideal
        );
        eprintln!(
            "\tAverage tags per position = {:.3}",
            self.average_tags_per_position
        );
        if self.median_tags_per_position > ideal * 3 {
            eprintln!(
                "\t\t!! Might have some clonal amplification in this sample if sonication was used"
            );
            eprintln!(
                "\t\tIf this is ChIP-Seq using sonicated fragments, consider adding the option \"-tbp {}\"",
                ideal
            );
            eprintln!("\t\tIgnore if analyzing RNA, MNase, etc. data");
        } else if self.median_tags_per_position > ideal {
            eprintln!(
                "\t\t!! Might have some clonal amplification in this sample if sonication was used"
            );
            eprintln!("\t\tIf using BED files, try using -forceBED to ignore the 5th column");
            eprintln!("\t\tIgnore if analyzing RNA, MNase, etc. data");
        }
        let mut s = format!(
            "Tags per tag position (Median = {}, tags per genomic bp = {:.3})\tFraction of Positions\n",
            self.median_tags_per_position, self.tbp
        );
        for (i, d) in dist.iter().enumerate().take(max_value + 1) {
            s.push_str(&format!("{}\t{:.6}\n", i, d));
        }
        fs::write(self.directory.join("tagCountDistribution.txt"), s)
    }

    /// TagLibrary::autoCorrelateTags: distances between nearby tags on the
    /// same and on opposite strands; estimates fragment length and peak
    /// width from the opposite-strand curve.
    pub(crate) fn auto_correlate(&mut self, window: usize, max_tags: f64) -> io::Result<()> {
        if self.mc {
            return self.auto_correlate_mc(max_tags);
        }
        use rayon::prelude::*;
        let half = (window / 2) as i32;
        let mut same = vec![0.0f64; window + 1];
        let mut diff = vec![0.0f64; window + 1];
        // counts are whole numbers, so chromosomes can be tallied separately
        let per_chr: Vec<(Vec<u64>, Vec<u64>, f64)> = self
            .chrs
            .par_iter()
            .map(|c| {
                let mut s = vec![0u64; window + 1];
                let mut d = vec![0u64; window + 1];
                let mut count = 0.0f64;
                let tags = &c.tags;
                for i in 0..tags.len() {
                    for j in i + 1..tags.len() {
                        let dist = tags[j].p - tags[i].p;
                        if dist > half {
                            break;
                        }
                        let slot = if tags[i].d == 0 {
                            half + dist
                        } else {
                            half - dist
                        } as usize;
                        if tags[i].d == tags[j].d {
                            s[slot] += 1;
                        } else {
                            d[slot] += 1;
                        }
                        count += 1.0;
                    }
                }
                (s, d, count)
            })
            .collect();
        let mut total_count = 0.0;
        for (s, d, count) in per_chr {
            for i in 0..=window {
                same[i] += s[i] as f64;
                diff[i] += d[i] as f64;
            }
            total_count += count;
            if total_count > max_tags {
                // HOMER stops reading chromosomes here (1e9 pairs by default)
                break;
            }
        }
        let avg_window = AUTOCORRELATION_HALFWINDOW;
        let mut back_est = 0.0;
        let mut maximum = 0.0;
        let mut last_estimate = 0;
        let mut min_frag_len = AUTOCORRELATION_OFFSETMIN;
        if self.average_tag_length > 0.0 {
            min_frag_len = self.average_tag_length as i32 + 3;
        }
        let mut bottom = false;
        self.fragment_length_estimate = 0;
        self.peak_size_estimate = 0;
        let w = window as i32;
        let mut smoothed = vec![0.0f64; window + 1];
        for i in 0..w {
            let offset = i - half;
            let mut avg = 0.0;
            let mut n = 0.0;
            for j in -avg_window..avg_window {
                if j + i < 0 {
                    continue;
                }
                if j + i >= w {
                    break;
                }
                avg += diff[(j + i) as usize];
                n += 1.0;
            }
            if n > 0.5 {
                avg /= n;
            }
            smoothed[i as usize] = avg;
            if offset == AUTOCORRELATION_BACKOFFSET - AUTOCORRELATION_HALFWINDOW {
                back_est = avg;
            }
            if offset > min_frag_len {
                if avg > maximum && bottom {
                    self.fragment_length_estimate = offset;
                    maximum = avg;
                } else if !bottom && avg > smoothed[i as usize - 1] {
                    bottom = true;
                }
                if avg < back_est && last_estimate != self.fragment_length_estimate {
                    self.peak_size_estimate = offset - self.fragment_length_estimate;
                    last_estimate = self.fragment_length_estimate;
                }
            }
        }
        eprintln!(
            "\tFragment Length Estimate: {}",
            self.fragment_length_estimate
        );
        if self.fragment_length_estimate <= min_frag_len {
            eprintln!("\t\t!!! No reliable estimate for fragment length");
            eprintln!(
                "\t\t!!! PLEASE SET MANUALLY (currently set to 150, edit tagInfo.txt to change)"
            );
            self.fragment_length_estimate = 150;
        }
        eprintln!("\tPeak Width Estimate: {}", self.peak_size_estimate);
        if self.peak_size_estimate < self.fragment_length_estimate {
            self.peak_size_estimate = self.fragment_length_estimate;
            eprintln!("\t\t!!! No reliable estimate for peak size");
            eprintln!("\t\tSetting Peak width estimate to be equal to fragment length estimate");
        }
        let (mut pos_back, mut neg_back, mut back_n) = (0.0, 0.0, 0.0);
        let (mut pos_sig, mut neg_sig, mut sig_n) = (0.0, 0.0, 0.0);
        for i in 0..w {
            let offset = i - half;
            if offset < -self.fragment_length_estimate || offset > self.fragment_length_estimate * 2
            {
                pos_back += same[i as usize];
                neg_back += diff[i as usize];
                back_n += 1.0;
            } else {
                pos_sig += same[i as usize];
                neg_sig += diff[i as usize];
                sig_n += 1.0;
            }
        }
        if sig_n > 0.0 {
            pos_sig /= sig_n;
            neg_sig /= sig_n;
        }
        if back_n > 0.0 {
            pos_back /= back_n;
            neg_back /= back_n;
        }
        let pos_enrichment = if pos_back > 0.0 {
            pos_sig / pos_back
        } else {
            1.0
        };
        let neg_enrichment = if neg_back > 0.0 {
            neg_sig / neg_back
        } else {
            1.0
        };
        let pos_vs_neg = if neg_sig > 0.0 {
            pos_sig / neg_sig
        } else {
            1.0
        };
        eprintln!("\tAutocorrelation quality control metrics:");
        eprintln!("\t\tSame strand fold enrichment: {:.1}", pos_enrichment);
        eprintln!("\t\tDiff strand fold enrichment: {:.1}", neg_enrichment);
        eprintln!("\t\tSame / Diff fold enrichment: {:.1}", pos_vs_neg);
        eprintln!();
        if pos_vs_neg > AUTOCORRELATION_RNA_THRESHOLD {
            eprintln!("\t\tGuessing sample is strand specific RNA-Seq");
            eprintln!("\t\tSetting fragment length estimate to 75, edit tagInfo.txt to change");
            self.fragment_length_estimate = 75;
            self.peak_size_estimate = 75;
        } else if pos_enrichment > AUTOCORRELATION_CHIP_THRESHOLD
            || neg_enrichment > AUTOCORRELATION_CHIP_THRESHOLD
        {
            if neg_enrichment <= 0.01 || (pos_enrichment / neg_enrichment).ln().abs() > 0.50 {
                eprintln!(
                    "\t\tGuessing sample is ChIP-Seq - uneven enrichment between same strand and"
                );
                eprintln!(
                    "\t\tdifferent strands - may have problems such as clonal amplification."
                );
                if self.fragment_length_estimate > 400 {
                    eprintln!(
                        "\t\tMay be strand-unspecific RNA-Seq (i.e. fragmented cDNA lib).  If so,"
                    );
                    eprintln!("\t\tmanually set the fragment length estimate in tagInfo.txt");
                }
            } else {
                eprintln!(
                    "\t\tGuessing sample is ChIP-Seq or unstranded RNA-Seq - autocorrelation looks good."
                );
            }
        } else {
            eprintln!(
                "\t\tGuessing sample is ChIP-Seq - may have low enrichment with lots of background"
            );
        }
        eprintln!();
        let mut s = format!(
            "Distance in bp(Fragment Length Estimate: {})(Peak Width Estimate: {})\tSame Strand (+ for Watson strand, - for Crick)\tOpposite Strand\n",
            self.fragment_length_estimate, self.peak_size_estimate
        );
        for i in 0..w {
            s.push_str(&format!(
                "{}\t{:.1}\t{:.1}\n",
                i - half,
                same[i as usize],
                diff[i as usize]
            ));
        }
        fs::write(self.directory.join("tagAutocorrelation.txt"), s)
    }

    /// Autocorrelation for methylation data: the average absolute change
    /// in methylation between cytosines by distance.
    fn auto_correlate_mc(&mut self, max_tags: f64) -> io::Result<()> {
        let window = 20000usize;
        let half = (window / 2) as i32;
        let mut same = vec![0.0f64; window + 1];
        let mut diff = vec![0.0f64; window + 1];
        let mut same_n = vec![0.0f64; window + 1];
        let mut diff_n = vec![0.0f64; window + 1];
        let mut total = 0.0f64;
        for c in &self.chrs {
            let tags = &c.tags;
            for i in 0..tags.len() {
                let r = tags[i].v as f64;
                for j in i + 1..tags.len() {
                    let dist = tags[j].p - tags[i].p;
                    if dist > half {
                        break;
                    }
                    let v = (tags[j].v as f64 - r).abs();
                    let slot = if tags[i].d == 0 {
                        half + dist
                    } else {
                        half - dist
                    } as usize;
                    if tags[i].d == tags[j].d {
                        same[slot] += v;
                        same_n[slot] += 1.0;
                    } else {
                        diff[slot] += v;
                        diff_n[slot] += 1.0;
                    }
                    total += v;
                }
                if total > max_tags {
                    break;
                }
            }
            if total > max_tags {
                break;
            }
        }
        for i in 0..=window {
            if diff_n[i] > 0.0 {
                diff[i] /= diff_n[i];
            }
            if same_n[i] > 0.0 {
                same[i] /= same_n[i];
            }
        }
        self.fragment_length_estimate = 1;
        self.peak_size_estimate = 1000;
        let mut s = String::from(
            "Distance between nucleotides\tAvg abs change in mC%, Same Strand (+ for Watson strand, - for Crick)\tAvg abs change in mC%, Opposite Strand\n",
        );
        for i in 0..window {
            s.push_str(&format!(
                "{}\t{:.6}\t{:.6}\n",
                i as i32 - half,
                same[i],
                diff[i]
            ));
        }
        fs::write(self.directory.join("tagAutocorrelation.txt"), s)
    }

    /// Open an existing tag directory (TagLibrary::readTagDirectory): the
    /// settings in tagInfo.txt and every tag file.
    pub fn open(directory: &str) -> io::Result<TagLibrary> {
        TagLibrary::open_only(directory, &|_: &str| true)
    }

    /// `open`, reading only the per-chromosome tag files of the chromosomes
    /// `keep` accepts (HOMER reads each chromosome when it gets to it, so
    /// chromosomes a command skips are never read)
    pub fn open_only(directory: &str, keep: &dyn Fn(&str) -> bool) -> io::Result<TagLibrary> {
        let mut lib = TagLibrary::new(directory);
        let info = fs::read_to_string(lib.directory.join("tagInfo.txt")).map_err(|_| {
            io::Error::other(format!(
                "Could not open tag information file: {}/tagInfo.txt. Probably not a valid tag directory",
                directory
            ))
        })?;
        for raw in info.lines() {
            let line: Vec<&str> = raw.split('\t').collect();
            let first = line[0];
            let totals = |lib: &mut TagLibrary| {
                if line.len() > 2 {
                    if let Some(v) = scan_int(line[1]) {
                        lib.total_positions = v;
                    }
                    if let Some(v) = scan_float(line[2]) {
                        lib.total_tags = v;
                    }
                }
            };
            if let Some(g) = first.strip_prefix("genome=") {
                lib.genome = Some(g.to_string());
                totals(&mut lib);
            } else if first.starts_with("mC=true") {
                lib.mc = true;
            } else if first.starts_with("pairedEnd=true") {
                lib.paired_end = true;
            } else if let Some(n) = first.strip_prefix("name=") {
                lib.name = Some(n.to_string());
            } else if let Some(c) = first.strip_prefix("cmd=") {
                lib.cmd = Some(c.to_string());
            } else if first.starts_with("singleTagFile=true") {
                lib.single_file = true;
            } else if let Some(v) = first.strip_prefix("fragmentLengthEstimate=") {
                if v.starts_with("given") {
                    lib.set_frag_length(FRAGMENT_LEN_GIVEN);
                } else {
                    set_int(&mut lib.fragment_length_estimate, v);
                    lib.fragment_length_setting = lib.fragment_length_estimate;
                }
            } else if let Some(v) = first.strip_prefix("gsizeEstimate=") {
                if let Some(v) = scan_int(v) {
                    lib.gsize_estimate = v;
                }
            } else if let Some(v) = first.strip_prefix("peakSizeEstimate=") {
                set_int(&mut lib.peak_size_estimate, v);
            } else if let Some(v) = first.strip_prefix("averageTagLength=") {
                if let Some(v) = scan_float(v) {
                    lib.average_tag_length = v;
                }
            } else if let Some(v) = first.strip_prefix("averageTagsPerPosition=") {
                if let Some(v) = scan_float(v) {
                    lib.average_tags_per_position = v;
                }
            } else if first.starts_with("genome") && line.len() > 2 {
                totals(&mut lib);
            }
        }
        // paired-end (Hi-C) directories are read one read per line, at the
        // line's own end, as HOMER's getPeakTags does (setSingleRead)
        lib.paired_end = false;
        if lib.fragment_length_estimate < 0 || lib.fragment_length_estimate > 10000 {
            if lib.fragment_length_estimate == NULL_INT_VALUE {
                eprintln!(
                    "\tCouldn't figure fragment length (tagInfo.txt file parsing error) setting to 150"
                );
                lib.fragment_length_estimate = 150;
            } else if lib.fragment_length_setting == FRAGMENT_LEN_GIVEN {
                eprintln!("\tUsing actual fragment/read lengths");
            } else {
                eprintln!(
                    "!!! Do you mean for the fragment length estimate to be {}?? If not, set manually!!",
                    lib.fragment_length_estimate
                );
            }
        }
        lib.tbp = lib.total_tags / 2e9;
        let mut files: Vec<PathBuf> = Vec::new();
        if lib.single_file {
            files.push(lib.directory.join("genome.tags.tsv"));
        } else {
            for e in fs::read_dir(&lib.directory)? {
                let p = e?.path();
                if p.file_name().and_then(|n| n.to_str()).is_some_and(|n| {
                    n.len() >= 9 && n.ends_with(".tags.tsv") && keep(&n[..n.len() - 9])
                }) {
                    files.push(p);
                }
            }
        }
        for f in files {
            lib.load_tag_file(&f)?;
        }
        lib.sort_chrs();
        for c in lib.chrs.iter_mut() {
            if c.tags.windows(2).any(|w| w[1].p < w[0].p) {
                c.optimize(0.0, 0.0, false);
            } else {
                c.sum();
            }
        }
        if lib.single_file {
            // HOMER recounts from the file in this layout
            lib.total_tags = lib.chrs.iter().map(|c| c.total_tags).sum();
            lib.total_positions = lib.chrs.iter().map(|c| c.tags.len() as i64).sum();
            lib.gsize_estimate = lib.chrs.iter().map(|c| c.appearent_size).sum();
        }
        Ok(lib)
    }

    pub fn chr_index(&self, chr: &str) -> Option<usize> {
        self.by_name.get(chr).copied()
    }

    /// HOMER's `-rev`: every tag is moved to the other end of its read and
    /// the other strand, as HOMER does each time it reads a tag file.
    pub fn reverse_strands(&mut self) {
        for c in self.chrs.iter_mut() {
            for t in c.tags.iter_mut() {
                if t.d == 0 {
                    t.p += t.len;
                    t.d = 1;
                } else {
                    t.p -= t.len;
                    t.d = 0;
                }
                if t.p < 0 {
                    t.p = 0;
                }
                if t.p as i64 > c.appearent_size {
                    c.appearent_size = t.p as i64;
                }
            }
            if c.tags.windows(2).any(|w| w[1].p < w[0].p) {
                c.optimize(0.0, 0.0, false);
            } else {
                c.sum();
            }
        }
    }

    /// Read a tag file as it is (ChrTags::readTagFile); for per-chromosome
    /// files the chromosome is named by the file, as in HOMER.
    fn load_tag_file(&mut self, path: &Path) -> io::Result<()> {
        let data = fs::read(path)?;
        let file_chr = if self.single_file {
            None
        } else {
            let n = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            Some(n[..n.len() - 9].to_string())
        };
        let (mut pos, mut dir, mut value) = (0i32, 0i32, 0.0f32);
        let mut current: Option<(String, usize)> = None;
        if let Some(c) = &file_chr {
            current = Some((c.clone(), self.chr_mut(c)));
        }
        for raw in data.split(|&b| b == b'\n') {
            let mut it = raw.split(|&b| b == b'\t');
            let (Some(_), Some(chr), Some(p), Some(d), Some(v)) =
                (it.next(), it.next(), it.next(), it.next(), it.next())
            else {
                continue;
            };
            fn txt(b: &[u8]) -> &str {
                std::str::from_utf8(b).unwrap_or("")
            }
            set_int(&mut pos, txt(p));
            set_int(&mut dir, txt(d));
            if let Some(x) = scan_float(txt(v).trim_end_matches('\r')) {
                value = x as f32;
            }
            let mut len = -1i32;
            if let Some(l) = it.next() {
                set_int(&mut len, txt(l));
            }
            let ci = match (&file_chr, &current) {
                (Some(_), Some((_, ci))) => *ci,
                _ => {
                    let chr = txt(chr);
                    match &current {
                        Some((name, ci)) if name == chr => *ci,
                        _ => {
                            let ci = self.chr_mut(chr);
                            current = Some((chr.to_string(), ci));
                            ci
                        }
                    }
                }
            };
            let c = &mut self.chrs[ci];
            if pos as i64 > c.appearent_size {
                c.appearent_size = pos as i64;
            }
            c.tags.push(Tag {
                p: pos,
                len,
                v: value,
                d: dir as u8,
            });
        }
        Ok(())
    }
}

/// Plain, gzip, bzip2, zip or BAM input, decompressed by the same external
/// tools HOMER calls.
fn open_maybe_compressed(path: &str) -> io::Result<Box<dyn BufRead>> {
    let tool: Option<(&str, &[&str], &str)> = if path.ends_with(".gz") {
        Some(("gunzip", &["-c"], "a GNU zip file"))
    } else if path.ends_with(".bz2") {
        Some(("bunzip2", &["-c"], "a bz2 zip file"))
    } else if path.ends_with(".zip") {
        Some(("unzip", &["-p"], "a zip file"))
    } else if path.ends_with(".bam") {
        Some(("samtools", &["view", "-h"], "a bam file"))
    } else {
        None
    };
    match tool {
        None => Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            fs::File::open(path)?,
        ))),
        Some((prog, args, what)) => {
            eprintln!("\tTreating {} as {}", path, what);
            fs::metadata(path)?;
            let child = std::process::Command::new(prog)
                .args(args)
                .arg(path)
                .stdout(std::process::Stdio::piped())
                .spawn()
                .map_err(|e| {
                    io::Error::other(format!("could not run {} to read {}: {}", prog, path, e))
                })?;
            Ok(Box::new(BufReader::with_capacity(
                1 << 20,
                child.stdout.unwrap(),
            )))
        }
    }
}

fn usage() -> ! {
    eprintln!(
        "
\tUsage: homer-rs makeTagDirectory <directory> <alignment file 1> [file 2] ... [options]

\tCreates a tag directory from SAM, BAM (needs samtools), BED or bowtie
\talignment files (.gz, .bz2 and .zip are decompressed on the fly).

\tOptions:
\t\t-fragLength <#|given|pe>  fragment length (default: estimated from the data)
\t\t-format <sam|bed|bowtie>  input format (default: detected)
\t\t-flip                     flip the strand of every read
\t\t-totalReads <#|all|default>  total reads to record
\t\t-force5th                 use the 5th BED column as the read count
\t\t-d <tag dir> [tag dir 2] ...   add existing tag directories
\t\t-t <tag file> [tag file 2] ... add tag files
\t\t-single                   one tag file for all chromosomes
\t\t-tbp <#>                  maximum tags per position
\t\t-precision <1|2|3>        decimals kept for tag counts
\t\t-minlen <#> / -maxlen <#> read length limits
\t\t-unique / -keepOne / -keepAll   which alignments to keep (default: -unique)
\t\t-mapq <#>                 minimum MAPQ for -unique (default: 10; negative: use AS/XS)
\t\t-mis <#>                  maximum mismatches (from the MD:Z: field)
\t\t-sspe                     flip the strand of second reads
\t\t-read1 / -read2           keep only first or second reads of pairs
\t\t-omitSN                   skip reads with soft clipping or splicing
\t\t-name <text>              name for the experiment
\t\t-genome <genome FASTA> -checkGC   sequence composition of the reads
"
    );
    std::process::exit(1);
}

fn fail(msg: &str) -> ! {
    eprintln!("!!! {} !!!", msg);
    std::process::exit(1);
}

/// `homer-rs makeTagDirectory ...`
pub fn make_tag_directory(args: &[String]) {
    if args.is_empty() || args[0].starts_with('-') {
        if !args.is_empty() {
            eprintln!("\n!!!!!!!!!!!!\n\tNEED to specify directory with first argument!!!");
        }
        usage();
    }
    let directory = &args[0];
    let mut o = ParseOpts {
        mode: Mode::Unique,
        format: Format::Unknown,
        minmapq: 10.0,
        max_mismatches: -1,
        min_len: i32::MIN,
        max_len: i32::MAX,
        flip: false,
        sspe: false,
        pe_read: PeRead::Both,
        omit_soft: false,
        mc_context: Some("CG"),
    };
    let mut files: Vec<String> = Vec::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let mut tag_files: Vec<String> = Vec::new();
    let mut lib = TagLibrary::new(directory);
    let mut frag_length = FRAGMENT_LEN_AUTO;
    let mut tbp = 0.0f64;
    // HOMER: -1 default, -2 all, otherwise the given number
    let mut manual_total = -1.0f64;
    let mut genome: Option<String> = None;
    let mut check_gc = false;
    let mut norm_gc: Option<String> = None;
    let mut norm_oligo: Option<String> = None;
    let mut norm_length: Option<String> = None;
    let mut remove_spikes: Option<(i32, f64)> = None;
    let mut hic = crate::petags::HicOpts {
        remove_pe_bg: false,
        pe_bg_length: None,
        restriction_site: None,
        rs_mismatches: 0,
        restriction_mode: 4,
        mid_point: false,
        remove_self_ligation: false,
        remove_restriction_ends: false,
        restriction_site_length: None,
        remove_spikes: None,
    };
    let mut filter_reads: Option<(String, i32, bool)> = None;
    let (mut oligo_start, mut oligo_end) = (100i32, -100i32);
    let (mut min_norm_ratio, mut max_norm_ratio, mut max_norm_error) = (0.25f64, 2.0f64, 10.0f64);
    let mut mc_min_counts = 10.0f64;
    let mut freq_start = -50i32;
    let mut freq_end = 50i32;
    let mut i = 1;
    let next = |i: &mut usize| -> &str {
        *i += 1;
        args.get(*i).map(|s| s.as_str()).unwrap_or_else(|| usage())
    };
    while i < args.len() {
        let a = args[i].as_str();
        if !a.starts_with('-') {
            if a.contains(',') && !lib.paired_end {
                lib.paired_end = true;
                eprintln!("\tMaking paired end tag directory");
            }
            eprintln!("\tWill parse file: {}", a);
            files.push(a.to_string());
            i += 1;
            continue;
        }
        match a {
            "-keep" | "-keepOne" => o.mode = Mode::KeepOne,
            "-keepAll" => o.mode = Mode::KeepAll,
            "-unique" | "-forceBED" => o.mode = Mode::Unique,
            "-force5th" => o.mode = Mode::BedForce5th,
            "-read1" => o.pe_read = PeRead::First,
            "-read2" => o.pe_read = PeRead::Second,
            "-totalReads" => {
                let v = next(&mut i);
                manual_total = match v {
                    "all" => -2.0,
                    "default" => -1.0,
                    _ => scan_float(v).unwrap_or(-1.0),
                };
            }
            "-flip" => o.flip = true,
            "-rmsoft" | "-mask" | "-chrOnly" => {}
            "-omitSN" => o.omit_soft = true,
            "-single" => lib.single_file = true,
            "-sspe" => o.sspe = true,
            "-checkGC" => check_gc = true,
            "-normGC" => {
                norm_gc = Some(next(&mut i).to_string());
                check_gc = true;
                lib.precision = 3;
                eprintln!("\tTag value precision set to 3 for normalized tag data");
            }
            "-normLength" => {
                norm_length = Some(next(&mut i).to_string());
                lib.precision = 3;
                eprintln!("\tTag value precision set to 3 for normalized tag data");
            }
            "-filterReads" => {
                let site = next(&mut i).to_string();
                let offset = scan_int(next(&mut i)).unwrap_or(0) as i32;
                let keep = match next(&mut i) {
                    "remove" => false,
                    "keep" => true,
                    _ => {
                        eprintln!("!!! Using -filterReads wrong...");
                        std::process::exit(0);
                    }
                };
                eprintln!("\tFiltering reads based on {} ({})", site, offset);
                filter_reads = Some((site, offset, keep));
            }
            "-removeSpikes" => {
                let size = scan_int(next(&mut i)).unwrap_or(-1) as i32;
                let fold = scan_float(next(&mut i)).unwrap_or(-1.0);
                remove_spikes = Some((size, fold));
            }
            "-removePEbg" => hic.remove_pe_bg = true,
            "-PEbgLength" => hic.pe_bg_length = scan_int(next(&mut i)).map(|v| v as i32),
            "-restrictionSite" => {
                let site = next(&mut i).to_string();
                eprintln!("\tRestriction site set to {}", site);
                hic.restriction_site = Some(site);
            }
            "-rsmis" => hic.rs_mismatches = scan_int(next(&mut i)).unwrap_or(0) as i32,
            "-both" => hic.restriction_mode = 0,
            "-one" => hic.restriction_mode = 3,
            "-onlyOne" => hic.restriction_mode = 2,
            "-none" => hic.restriction_mode = 1,
            "-assignMidPoint" => hic.mid_point = true,
            "-removeSelfLigation" => hic.remove_self_ligation = true,
            "-removeRestrictionEnds" => hic.remove_restriction_ends = true,
            "-restrictionSiteLength" => {
                hic.restriction_site_length = scan_int(next(&mut i)).map(|v| v as i32)
            }
            "-illuminaPE" | "-bowtiePE" => {}
            "-oligoStart" => oligo_start = scan_int(next(&mut i)).unwrap_or(100) as i32,
            "-oligoEnd" => oligo_end = scan_int(next(&mut i)).unwrap_or(-100) as i32,
            "-normFixedOligo" => norm_oligo = Some(next(&mut i).to_string()),
            "-normOligo" => {
                eprintln!(
                    "!!! -normOligo is not available in homer-rs: HOMER hides this option (removed from its help) and its\n\
                     !!! oligo-profile normalization does not finish in practice (>10 min on 20,000 reads). Use\n\
                     !!! -normFixedOligo <oligo file|default> -oligoStart <#> -oligoEnd <#> instead."
                );
                std::process::exit(1);
            }
            "-minNormRatio" => min_norm_ratio = scan_float(next(&mut i)).unwrap_or(min_norm_ratio),
            "-maxNormRatio" => max_norm_ratio = scan_float(next(&mut i)).unwrap_or(max_norm_ratio),
            "-iterNorm" => {
                max_norm_error = scan_float(next(&mut i)).unwrap_or(max_norm_error);
                min_norm_ratio = 0.0;
                max_norm_ratio = 1.0;
            }
            "-freqStart" => freq_start = next(&mut i).parse().unwrap_or(-50),
            "-freqEnd" => freq_end = next(&mut i).parse().unwrap_or(50),
            "-genome" => genome = Some(next(&mut i).to_string()),
            "-mis" => o.max_mismatches = scan_int(next(&mut i)).unwrap_or(-1) as i32,
            "-mapq" => o.minmapq = scan_float(next(&mut i)).unwrap_or(10.0),
            "-minlen" => o.min_len = scan_int(next(&mut i)).unwrap_or(i32::MIN as i64) as i32,
            "-maxlen" => o.max_len = scan_int(next(&mut i)).unwrap_or(i32::MAX as i64) as i32,
            "-tbp" => tbp = scan_float(next(&mut i)).unwrap_or(0.0),
            "-name" => lib.name = Some(next(&mut i).to_string()),
            "-precision" => {
                let p = scan_int(next(&mut i)).unwrap_or(1);
                // HOMER prints one decimal for 1, two for 2, three otherwise
                lib.precision = match p {
                    1 => 1,
                    2 => 2,
                    _ => 3,
                };
                eprintln!("\tTag value precision set to {}", p);
            }
            "-len" | "-fragLength" => {
                let v = next(&mut i);
                frag_length = match v {
                    "given" => FRAGMENT_LEN_GIVEN,
                    "pe" | "PE" => FRAGMENT_LEN_PE,
                    _ => scan_int(v).map(|v| v as i32).unwrap_or(FRAGMENT_LEN_AUTO),
                };
            }
            "-format" => {
                o.format = match next(&mut i) {
                    "sam" => Format::Sam,
                    "HiCsummary" => Format::HicSummary,
                    "bed" => Format::Bed,
                    "bowtie" => Format::Bowtie,
                    f @ ("mCpGbed" | "mcpgbed" | "allC" | "allc" | "bismark") => {
                        lib.precision = 2;
                        lib.mc = true;
                        eprintln!("\tTag value precision set to 2 for mC data");
                        match f {
                            "mCpGbed" | "mcpgbed" => Format::McpgBed,
                            "bismark" => Format::Bismark,
                            _ => Format::AllC,
                        }
                    }
                    other => fail(&format!(
                        "-format {} is not supported (sam, bed, bowtie)",
                        other
                    )),
                };
            }
            "-minCounts" => mc_min_counts = scan_float(next(&mut i)).unwrap_or(mc_min_counts),
            "-mCcontext" => {
                o.mc_context = match next(&mut i) {
                    "CG" => Some("CG"),
                    "CHG" => Some("CHG"),
                    "CHH" => Some("CHH"),
                    "all" => None,
                    other => fail(&format!(
                        "{} not recognized for -mCcontext option!!!",
                        other
                    )),
                };
            }
            "-d" | "-t" => {
                while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                    i += 1;
                    if a == "-d" {
                        eprintln!("\tWill add tag directory: {}", args[i]);
                        tag_dirs.push(args[i].clone());
                    } else {
                        eprintln!("\tWill parse tag file: {}", args[i]);
                        tag_files.push(args[i].clone());
                    }
                }
            }
            other => {
                eprintln!("!!! Couldn't recognize: {} !!!", other);
                usage();
            }
        }
        i += 1;
    }
    if files.is_empty() && tag_dirs.is_empty() && tag_files.is_empty() {
        eprintln!("!!! No input files specified!!!");
        usage();
    }
    eprintln!();
    lib.set_frag_length(frag_length);
    lib.genome = genome.clone();
    lib.cmd = Some(format!("makeTagDirectory {}", args.join(" ")));

    // ---- TagLibrary::parseAlignmentFiles ----
    eprintln!(
        "\tCreating directory: {} and removing existing *.tags.tsv",
        directory
    );
    fs::create_dir_all(directory)
        .unwrap_or_else(|e| fail(&format!("Could not create {}: {}", directory, e)));
    if let Ok(rd) = fs::read_dir(directory) {
        for e in rd.flatten() {
            if e.file_name().to_string_lossy().ends_with(".tags.tsv") {
                let _ = fs::remove_file(e.path());
            }
        }
    }
    if (hic.restriction_site.is_some() || filter_reads.is_some()) && genome.is_none() {
        eprintln!("!!! Must specify genome to check for filter oligos or restriction sites");
        std::process::exit(1);
    }
    for f in &files {
        if lib.paired_end {
            eprintln!("\n\tReading paired end alignment files {}", f);
            let parts: Vec<&str> = f.split(',').collect();
            if parts.len() < 2 {
                eprintln!("!!! Missing comma between file names for Paired End data !!!");
                eprintln!("!!! {} !!!", f);
                std::process::exit(0);
            }
            for (k, part) in parts.iter().take(2).enumerate() {
                lib.pe_collect = k as u8 + 1;
                lib.read_alignment(part, &o)
                    .unwrap_or_else(|e| fail(&format!("Could not read {}: {}", part, e)));
            }
            lib.pe_collect = 0;
            lib.match_pairs();
        } else {
            eprintln!("\n\tReading alignment file {}", f);
            lib.read_alignment(f, &o)
                .unwrap_or_else(|e| fail(&format!("Could not read {}: {}", f, e)));
        }
    }
    for d in &tag_dirs {
        eprintln!("\tAdding tag directory {}", d);
        let mut tsv: Vec<PathBuf> = fs::read_dir(d)
            .unwrap_or_else(|e| fail(&format!("Could not open {}: {}", d, e)))
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.len() >= 9 && n.ends_with(".tags.tsv"))
            })
            .collect();
        tsv.sort();
        for f in tsv {
            lib.read_new_tag_file(&f, &o)
                .unwrap_or_else(|e| fail(&format!("Could not read {}: {}", f.display(), e)));
        }
    }
    for f in &tag_files {
        eprintln!("\tAdding tag file {}", f);
        lib.read_new_tag_file(Path::new(f), &o)
            .unwrap_or_else(|e| fail(&format!("Could not read {}: {}", f, e)));
    }
    if lib.total_tags < 1.0 {
        eprintln!("\t!!! Something is wrong - no reads were added to tag directory !!!");
        eprintln!("\t!!! Check your input files or the makeTagDirectory command options... !!!");
        std::process::exit(0);
    }
    let io_fail = |e: io::Error| -> ! { fail(&e.to_string()) };
    if lib.mc {
        lib.mc_min_counts = mc_min_counts;
    }
    if lib.paired_end {
        lib.pe_optimize_tag_files().unwrap_or_else(|e| io_fail(e));
    } else {
        lib.optimize_tag_files().unwrap_or_else(|e| io_fail(e));
    }
    if manual_total < -1.5 {
        lib.total_tags = lib.total_tags_multi_mappers;
        eprintln!("\t! Setting tag total to be equal to the total(including multimappers)");
    } else if manual_total > 0.0 {
        lib.total_tags = manual_total;
        eprintln!("\t! Setting tag total to be equal to {:.2}", lib.total_tags);
    }
    eprintln!("\tTotal Tags = {:.1}", lib.total_tags);
    eprintln!("\tTotal Positions = {}", lib.total_positions);
    if frag_length == FRAGMENT_LEN_PE {
        lib.set_frag_length(FRAGMENT_LEN_AUTO);
    }

    // ---- quality-control tables ----
    lib.tag_length_distribution().unwrap_or_else(|e| io_fail(e));
    let forced = frag_length != FRAGMENT_LEN_AUTO && frag_length != FRAGMENT_LEN_GIVEN;
    if forced {
        lib.set_frag_length(frag_length);
    }
    lib.tag_count_distribution().unwrap_or_else(|e| io_fail(e));
    if tbp > 0.0 && lib.paired_end {
        eprintln!("\tRestricting tags per bp...");
        lib.pe_restrict_tbp(tbp as f32)
            .unwrap_or_else(|e| io_fail(e));
    } else if tbp > 0.0 {
        eprintln!("\tRestricting tags per bp...");
        lib.total_tags = 0.0;
        lib.total_positions = 0;
        for c in lib.chrs.iter_mut() {
            c.adjust(tbp as f32, 0.0, 0);
            lib.total_tags += c.total_tags;
            lib.total_positions += c.tags.len() as i64;
        }
        lib.save().unwrap_or_else(|e| io_fail(e));
        for c in lib.chrs.iter_mut() {
            c.sum();
        }
    }
    if lib.paired_end {
        lib.pe_tag_distribution().unwrap_or_else(|e| io_fail(e));
    }
    lib.auto_correlate(4000, 1e9).unwrap_or_else(|e| io_fail(e));
    lib.pe_single_loaded = true;
    if forced {
        eprintln!("\tForcing fragment length = {}", frag_length);
        lib.set_frag_length(frag_length);
    }
    if let Some(file) = &norm_length {
        eprintln!("\tNormalizing read length distribution...");
        lib.normalize_length(file, min_norm_ratio, max_norm_ratio)
            .unwrap_or_else(|e| io_fail(e));
    }
    if norm_oligo.is_some() && oligo_start > oligo_end {
        eprintln!(
            "!!! Need to properly set -oligoStart <#> and -oligoEnd <#> to use -normFixedOligo <...>!!!"
        );
        std::process::exit(0);
    }
    if let (Some(g), true) = (&genome, check_gc || oligo_end >= oligo_start) {
        let current_estimate = lib.fragment_length_estimate;
        if lib.paired_end {
            // only half of the fragment is checked
            lib.set_frag_length(current_estimate / 2);
        }
        let profile = crate::gcbias::check_tag_seq_bias(
            &mut lib,
            g,
            freq_start,
            freq_end,
            oligo_start,
            oligo_end,
        )
        .unwrap_or_else(|e| io_fail(e));
        if let (Some(file), false) = (&norm_gc, lib.paired_end) {
            eprintln!("\tCorrecting GC bias...");
            let target = if file == "default" {
                lib.directory.join("genomeGCcontent.txt")
            } else {
                std::path::PathBuf::from(file)
            };
            crate::gcbias::normalize_gc(
                &mut lib,
                &profile,
                &target,
                min_norm_ratio,
                max_norm_ratio,
                0.025,
                max_norm_error,
            )
            .unwrap_or_else(|e| io_fail(e));
        }
        if let Some(file) = &norm_oligo {
            let table = if file != "default" {
                Some(crate::gcbias::OligoTable::read_file(file).unwrap_or_else(|e| io_fail(e)))
            } else {
                None
            };
            crate::gcbias::normalize_fixed_oligo(
                &mut lib,
                &profile,
                table.as_ref(),
                min_norm_ratio,
                max_norm_ratio,
            )
            .unwrap_or_else(|e| io_fail(e));
        }
        if lib.paired_end {
            lib.set_frag_length(current_estimate);
        }
    }
    if let (Some(g), Some((site, offset, keep))) = (&genome, &filter_reads) {
        lib.filter_reads(g, site, *offset, *keep)
            .unwrap_or_else(|e| io_fail(e));
    }
    let mut pe_update = false;
    if lib.paired_end && hic.remove_pe_bg {
        let len = hic
            .pe_bg_length
            .unwrap_or((1.5 * lib.fragment_length_estimate as f64) as i32);
        lib.pe_remove_background(len).unwrap_or_else(|e| io_fail(e));
        pe_update = true;
    }
    if let (true, Some(g), Some(_)) = (lib.paired_end, &genome, &hic.restriction_site) {
        let len = hic
            .restriction_site_length
            .unwrap_or((1.5 * lib.fragment_length_estimate as f64) as i32);
        lib.pe_restriction_sites(g, &hic, len)
            .unwrap_or_else(|e| io_fail(e));
        pe_update = true;
    }
    if let Some((size, fold)) = remove_spikes {
        if size > 0 {
            if lib.paired_end {
                // HOMER does not rewrite the tag files here, and later
                // steps read them again
                let kept: Vec<_> = lib
                    .chrs
                    .iter()
                    .map(|c| (c.pe.clone(), c.total_tags))
                    .collect();
                lib.pe_remove_spikes(size, fold)
                    .unwrap_or_else(|e| io_fail(e));
                for (c, (pe, total)) in lib.chrs.iter_mut().zip(kept) {
                    c.pe = pe;
                    c.total_tags = total;
                }
            } else {
                lib.remove_spikes(size, fold);
            }
            pe_update = true;
        }
    }
    if lib.paired_end && pe_update {
        lib.pe_tag_distribution().unwrap_or_else(|e| io_fail(e));
    }
    lib.print_tag_info().unwrap_or_else(|e| io_fail(e));
}
