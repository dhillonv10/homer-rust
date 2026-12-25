//! `homerTools`: HOMER's collection of sequence tools (homerTools.cpp).
//!
//! * `extract` (and `extract stats`): sequences of peaks/BED regions from a
//!   FASTA file or a directory of per-chromosome FASTA files
//!   (PeakLibrary::extractSequence, ChrPeaks::extractSequence)
//! * `freq`: position-dependent mono/dinucleotide frequencies and per
//!   sequence GC/CpG content (NucleotideFreq)
//! * `trim`, `barcodes`, `truseq`: FASTQ adapter/quality trimming and
//!   barcode splitting
//! * `cluster`: hierarchical clustering (TreeCluster, Clustering.cpp)
//! * `special uniqmap`: mappability files from getMappableRegions output
//! * `decontaminate` (TagLibrary::estimateContamination / decontaminate)
//!
//! The ports follow HOMER's C string handling closely (fixed fgets
//! buffers, NUL-terminated scratch strings), because several outputs depend
//! on its quirks. `matrix3D` (hidden in HOMER's usage, random and printing
//! debug output) is reported as unfinished.

use std::collections::HashMap;
use std::fs;
use std::io::{BufWriter, Write};
use std::process::exit;

pub(crate) const BUFFER: usize = 1_000_000;

/// The bytes of a file: memory-mapped when possible.
pub(crate) enum Data {
    Map(memmap2::Mmap),
    Vec(Vec<u8>),
}

impl std::ops::Deref for Data {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            Data::Map(m) => m,
            Data::Vec(v) => v,
        }
    }
}

pub(crate) fn read_data(path: &str) -> Option<Data> {
    let f = fs::File::open(path).ok()?;
    let len = f.metadata().ok()?.len();
    if len > 0 {
        // SAFETY: the file is only read; HOMER's inputs are not modified while
        // the command runs.
        if let Ok(m) = unsafe { memmap2::Mmap::map(&f) } {
            return Some(Data::Map(m));
        }
    }
    fs::read(path).ok().map(Data::Vec)
}

/// fgets(buf, size, fp) over an in-memory file.
pub(crate) struct CFile<'a> {
    pub data: &'a [u8],
    pub pos: usize,
}

impl<'a> CFile<'a> {
    pub fn new(data: &'a [u8]) -> CFile<'a> {
        CFile { data, pos: 0 }
    }
    /// The next line (with its newline), at most size-1 bytes.
    pub fn fgets(&mut self, size: usize) -> Option<&'a [u8]> {
        if self.pos >= self.data.len() {
            return None;
        }
        let end = (self.pos + size - 1).min(self.data.len());
        let stop = match memchr::memchr(b'\n', &self.data[self.pos..end]) {
            Some(i) => self.pos + i + 1,
            None => end,
        };
        let s = &self.data[self.pos..stop];
        self.pos = stop;
        Some(s)
    }
}

/// The text before the first NUL (C string view of a line).
fn cstr(b: &[u8]) -> &[u8] {
    match memchr::memchr(0, b) {
        Some(i) => &b[..i],
        None => b,
    }
}

/// HOMER's split(): tab-separated fields, each cut at a newline or carriage
/// return (which split() overwrites with NUL).
pub(crate) fn split_fields(line: &[u8]) -> Vec<&[u8]> {
    line.split(|&b| b == b'\t')
        .map(|f| {
            let e = f
                .iter()
                .position(|&b| b == b'\n' || b == b'\r' || b == 0)
                .unwrap_or(f.len());
            &f[..e]
        })
        .collect()
}

fn s(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// `%lf` (and `%.Nlf`) as glibc prints it.
fn lf(v: f64, prec: usize) -> String {
    crate::findpeaks::c_float(v, prec)
}

fn scan_i(s: &str, dst: &mut i32) {
    if let Some(v) = crate::tags::scan_int(s) {
        *dst = v as i32;
    }
}

fn scan_f(s: &str, dst: &mut f64) {
    if let Some(v) = crate::tags::scan_float(s) {
        *dst = v;
    }
}

/// HOMER's string hash (Hashtable::hashfunc).
pub(crate) fn homer_hash(s: &[u8]) -> u32 {
    let mut h: u32 = 5381;
    for &c in s {
        h = (h << 5)
            .wrapping_add(h.wrapping_mul(33))
            .wrapping_add(c as i8 as i32 as u32);
    }
    h
}

/// Keys in the order a HOMER hash table of `size` bins lists them (bin, then
/// insertion order).
pub(crate) fn hash_order<K: AsRef<[u8]>>(keys: &[K], size: u32) -> Vec<usize> {
    let bins: Vec<u32> = keys.iter().map(|k| homer_hash(k.as_ref()) % size).collect();
    let mut order: Vec<usize> = (0..keys.len()).collect();
    order.sort_by_key(|&i| bins[i]);
    order
}

fn usage_main() -> ! {
    eprint!(
        "\n\tUsage: homerTools <command> [--help | options]\n\
         \n\tCollection of tools for sequence manipulation\n\
         \n\tCommands: [type \"homerTools <command>\" to see individual command options]\n\
         \t\tbarcodes - separate FASTQ file by barcodes\n\
         \t\ttruseq - process truseq barcodes from unidentified indexes (illumina)\n\
         \t\ttrim - trim adapter sequences or fixed sizes from FASTQ files(also splits)\n\
         \t\tfreq - calculate position-dependent nucleotide/dinucleotide frequencies\n\
         \t\textract - extract specific sequences from FASTA file(s)\n\
         \t\tdecontaminate - remove bad tags from a contaminated tag directory\n\
         \t\tcluster - hierarchical clustering of a NxN distance matrix\n\
         \t\tspecial - specialized routines (i.e. only really useful for chuck)\n\
         \t\t\n"
    );
    exit(0);
}

/// `homer-rs homerTools <command> ...`; `args` follow "homerTools".
pub fn homer_tools_cmd(args: &[String]) {
    // argv as homerTools sees it: argv[0] = homerTools, argv[1] = command
    let mut argv: Vec<String> = vec!["homerTools".to_string()];
    argv.extend(args.iter().cloned());
    if argv.len() < 2 {
        usage_main();
    }
    match argv[1].as_str() {
        "barcodes" => barcodes_program(&argv, false),
        "trim" => trim_program(&argv),
        "truseq" => barcodes_program(&argv, true),
        "freq" => freq_program(&argv),
        "extract" => extract_program(&argv),
        "decontaminate" => crate::homertools2::decontaminate_program(&argv),
        "cluster" => crate::homertools2::cluster_program(&argv),
        "matrix3D" => {
            eprintln!(
                "\n\t!!! homerTools matrix3D is not supported: in HOMER it is an unfinished, hidden command\n\
                 \t(not listed in its usage) that starts from random coordinates and prints its\n\
                 \tdebugging output instead of a usable result. !!!\n"
            );
            exit(1);
        }
        "special" => crate::homertools2::special_program(&argv),
        "--help" => usage_main(),
        other => {
            eprintln!("!!! Could not recognize \"{}\" as a command !!!", other);
            usage_main();
        }
    }
}

//---------------------------- freq ---------------------------

const FMT_UNKNOWN: u8 = 0;
const FMT_FASTQ: u8 = 1;
const FMT_FASTA: u8 = 2;
const FMT_TSV: u8 = 3;

fn usage_freq() -> ! {
    eprint!(
        "\n\tUsage: homerTools freq [options] <sequence file>\n\
         \n\tOutputs nucleotide frequencies to stdout\n\
         \n\tOptions for command: freq\n\
         \t\t-format <tsv|fasta|fastq> (sequence file format, default: auto detect)\n\
         \t\t-offset <#> (offset of first base in output file, default: 0)\n\
         \t\t-maxlen <#> (Maximum length of sequences to consider, default: length of 1st seq)\n\
         \t\t-o <filename> (Output filename, default: output sent to stdout)\n\
         \t\t-gc <filename> (calculate CpG/GC content per sequence output to \"filename\")\n\
         \t\t\tOutputFormat: name<tab>CpG<tab>GC<tab>AG<tab>AC<tab>Length\n\
         \t\t\n"
    );
    exit(0);
}

/// determineSeqFileFormat
pub(crate) fn determine_seq_file_format(path: &str) -> u8 {
    let Some(data) = read_data(path) else {
        eprintln!("!!! Could not open sequence file {} !!!", path);
        return FMT_UNKNOWN;
    };
    let mut f = CFile::new(&data);
    if let Some(line) = f.fgets(BUFFER) {
        let line = cstr(line);
        match line.first() {
            Some(b'@') => return FMT_FASTQ,
            Some(b'>') => return FMT_FASTA,
            _ => {
                if line.contains(&b'\t') {
                    return FMT_TSV;
                }
            }
        }
    }
    FMT_UNKNOWN
}

fn mono(b: u8) -> i32 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => -1,
    }
}

/// NucleotideFreq as homerTools freq uses it.
struct NucFreq {
    length: i32,
    freq: Vec<[f64; 4]>,
    difreq: Vec<[f64; 16]>,
    totals: Vec<f64>,
    ditotals: Vec<f64>,
    init: bool,
    offset: i32,
    gc: Option<BufWriter<fs::File>>,
}

impl NucFreq {
    fn add_sequence(&mut self, name: &[u8], seq: &[u8]) {
        let seq = cstr(seq);
        let seq_len = seq.len() as i32;
        if !self.init {
            if self.length < 1 {
                self.length = seq_len;
                eprintln!(
                    "\t\tAuto detected maximum sequence length of {} bp",
                    self.length
                );
            }
            if self.length as usize > BUFFER {
                eprintln!("Exceeded maximum length of {}", BUFFER);
                exit(0);
            }
            let n = self.length.max(0) as usize;
            self.freq = vec![[0.0; 4]; n];
            self.difreq = vec![[0.0; 16]; n];
            self.totals = vec![0.0; n];
            self.ditotals = vec![0.0; n];
            self.init = true;
        }
        let cur_length = seq_len.min(self.length);
        let w = 1.0;
        let mut mono_s = [0.0f64; 4];
        let (mut n, mut nn, mut gc, mut ag, mut ac, mut cpg) = (0.0f64, 0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..seq.len() {
            let index = mono(seq[i]);
            if index < 0 {
                continue;
            }
            let inside = (i as i32) < cur_length;
            if inside {
                self.freq[i][index as usize] += w;
                self.totals[i] += w;
            }
            n += w;
            mono_s[index as usize] += w;
            if index == 1 || index == 2 {
                gc += w;
            }
            if index == 0 || index == 2 {
                ag += w;
            }
            if index == 0 || index == 1 {
                ac += w;
            }
            if i + 1 < seq.len() {
                let j = mono(seq[i + 1]);
                if j > -1 {
                    let di = (index * 4 + j) as usize;
                    if inside {
                        self.difreq[i][di] += w;
                        self.ditotals[i] += w;
                    }
                    nn += w;
                    if di == 6 {
                        cpg += 1.0;
                    }
                }
            }
        }
        if n > 0.0 {
            if nn < 0.01 {
                nn = 0.01;
            }
            cpg /= nn;
            gc /= n;
            ag /= n;
            ac /= n;
            if let Some(g) = self.gc.as_mut() {
                let _ = writeln!(
                    g,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    s(name),
                    lf(cpg, 6),
                    lf(gc, 6),
                    lf(ag, 6),
                    lf(ac, 6),
                    lf(n, 0)
                );
            }
        }
    }

    fn print(&self, out: &mut dyn Write) {
        let mut o = String::with_capacity(1 << 16);
        o.push_str("Offset\tA\tC\tG\tT\tA/T\tC/G\tA/G\tC/T\tAA\tAC\tAG\tAT\tCA\tCC\tCG\tCT\tGA\tGC\tGG\tGT\tTA\tTC\tTG\tTT\tN\tNN\n");
        if self.init {
            for i in 0..self.length.max(0) as usize {
                o.push_str(&(i as i32 + self.offset).to_string());
                let t = self.totals[i];
                for j in 0..4 {
                    if t < 0.001 {
                        o.push_str("\t0.0");
                    } else {
                        o.push('\t');
                        o.push_str(&lf(self.freq[i][j] / t, 6));
                    }
                }
                let d = &self.difreq[i];
                let dt = self.ditotals[i];
                if dt < 0.001 {
                    o.push_str("\t0.0\t0.0\t0.0\t0.0");
                } else {
                    let at = (d[0] + d[3] + d[12] + d[15]) / dt;
                    let cg = (d[5] + d[6] + d[9] + d[10]) / dt;
                    let ag = (d[0] + d[2] + d[8] + d[10]) / dt;
                    let ct = (d[5] + d[7] + d[13] + d[15]) / dt;
                    for v in [at, cg, ag, ct] {
                        o.push('\t');
                        o.push_str(&lf(v, 6));
                    }
                }
                for v in d.iter() {
                    if dt < 0.001 {
                        o.push_str("\t0.0");
                    } else {
                        o.push('\t');
                        o.push_str(&lf(v / dt, 6));
                    }
                }
                o.push('\t');
                o.push_str(&lf(t, 1));
                o.push('\t');
                o.push_str(&lf(dt, 1));
                o.push('\n');
                if o.len() > 1 << 15 {
                    let _ = out.write_all(o.as_bytes());
                    o.clear();
                }
            }
        }
        let _ = out.write_all(o.as_bytes());
    }
}

fn freq_program(argv: &[String]) {
    if argv.len() < 3 {
        usage_freq();
    }
    let mut output: Option<String> = None;
    let mut gc_file: Option<String> = None;
    let mut seq_file: Option<String> = None;
    let mut format = FMT_UNKNOWN;
    let mut max_length = -1;
    let mut offset = 0;
    eprintln!();
    let mut i = 2;
    let arg = |i: usize| argv.get(i).cloned().unwrap_or_default();
    while i < argv.len() {
        match argv[i].as_str() {
            "-offset" => {
                i += 1;
                scan_i(&arg(i), &mut offset);
            }
            "-maxlen" => {
                i += 1;
                scan_i(&arg(i), &mut max_length);
            }
            "-format" => {
                i += 1;
                format = match arg(i).as_str() {
                    "tsv" => FMT_TSV,
                    "fasta" | "fa" => FMT_FASTA,
                    "fastq" | "fq" => FMT_FASTQ,
                    other => {
                        eprintln!("!!! Could not recognize format: {} !!!", other);
                        usage_freq();
                    }
                };
            }
            "-o" => {
                i += 1;
                output = Some(arg(i));
            }
            "-gc" => {
                i += 1;
                gc_file = Some(arg(i));
            }
            other => {
                if let Some(f) = &seq_file {
                    eprintln!(
                        "!!! Error- multiple sequence files specified: {} & {}",
                        f, other
                    );
                    usage_freq();
                }
                seq_file = Some(other.to_string());
            }
        }
        i += 1;
    }
    let Some(seq_file) = seq_file else {
        eprintln!("!!! Could not open sequence file (none given) !!!");
        exit(0);
    };
    let auto = determine_seq_file_format(&seq_file);
    if format != FMT_UNKNOWN {
        if auto != format {
            eprintln!(
                "!!! Auto-check for your file format disagrees with your selected parameters"
            );
            eprintln!("!!! Check your file and your options! Continuing anyway...");
        }
    } else {
        format = auto;
    }

    let gc = gc_file.map(|g| match fs::File::create(&g) {
        Ok(f) => BufWriter::new(f),
        Err(_) => {
            eprintln!("!!! Couldn't open gc file for writing: {} !!!", g);
            exit(0);
        }
    });
    let mut nf = NucFreq {
        length: max_length,
        freq: Vec::new(),
        difreq: Vec::new(),
        totals: Vec::new(),
        ditotals: Vec::new(),
        init: false,
        offset,
        gc,
    };
    let Some(data) = read_data(&seq_file) else {
        eprintln!("!!!! Error: Could not open file {} !!!!", seq_file);
        exit(0);
    };
    let mut f = CFile::new(&data);
    let mut num_seq = 0;
    let mut last_num_seq = 0;
    let mut last_name: Vec<u8> = Vec::new();
    let mut last_seq: Vec<u8> = Vec::new();
    let mut have_pending = false; // name/seq pointers set (HOMER crashes otherwise)
    let mut seqmode = false;
    let mut last_line_plus = false;
    eprintln!("\tSequences processed:");
    while let Some(raw) = f.fgets(BUFFER) {
        if num_seq % 100000 == 0 && num_seq != last_num_seq {
            eprintln!("\t\t{}", num_seq);
            last_num_seq = num_seq;
        }
        let line = cstr(raw);
        match format {
            FMT_TSV => {
                let cols = split_fields(line);
                if cols.len() < 2 {
                    continue;
                }
                nf.add_sequence(cols[0], cols[1]);
                num_seq += 1;
            }
            FMT_FASTA | FMT_FASTQ => {
                let body = line.strip_suffix(b"\n").unwrap_or(line);
                let header = if format == FMT_FASTA {
                    body.first() == Some(&b'>')
                } else {
                    body.first() == Some(&b'@') && !last_line_plus
                };
                if header {
                    if format == FMT_FASTQ {
                        seqmode = true;
                    }
                    let next = &body[1..];
                    if !last_name.is_empty() {
                        nf.add_sequence(&last_name, &last_seq);
                        num_seq += 1;
                        have_pending = true;
                    }
                    last_name = next.to_vec();
                    last_seq.clear();
                } else if format == FMT_FASTQ && body.first() == Some(&b'+') {
                    seqmode = false;
                    last_line_plus = true;
                } else {
                    if format == FMT_FASTQ {
                        last_line_plus = false;
                        if seqmode {
                            last_seq.extend_from_slice(body);
                        }
                    } else {
                        last_seq.extend_from_slice(body);
                    }
                }
            }
            _ => {}
        }
    }
    if format == FMT_FASTA || format == FMT_FASTQ {
        num_seq += 1;
        // HOMER passes the last name/sequence buffers here; with fewer than
        // two records it passes NULL and crashes. homer-rs counts the record.
        if have_pending || !last_name.is_empty() {
            nf.add_sequence(&last_name, &last_seq);
        }
    }
    eprintln!("\t\t{} total", num_seq);
    if let Some(g) = nf.gc.as_mut() {
        let _ = g.flush();
    }
    match &output {
        Some(path) => match fs::File::create(path) {
            Ok(fh) => {
                let mut w = BufWriter::new(fh);
                nf.print(&mut w);
                let _ = w.flush();
            }
            Err(_) => {
                eprintln!("!!! Could not open {} for writing!!!", path);
                exit(0);
            }
        },
        None => {
            let so = std::io::stdout();
            let mut w = BufWriter::new(so.lock());
            nf.print(&mut w);
            let _ = w.flush();
        }
    }
    eprintln!();
}

//---------------------------- extract ---------------------------

const MAX_SEQ_EXTRACT_BUFFER: usize = 50_000_000;

fn usage_extract() -> ! {
    eprint!(
        "\n\tUsage: homerTools extract <peak file/BED file> <Directory of FASTA files> [options]\n\
         \n\tThe <Directory of FASTA files> can be a single FASTA file instead.\n\
         \tIf using a Directory, files should be named with chromosomes,\n\
         \t\ti.e. chr1.fa or chr1.fa.masked or genome.fa/genome.fa.masked\n\
         \t\tIf having trouble, place all FASTA entries in single file instead of a directory\n\
         \t\tFASTA format: >chrname ... (anything after whitespace will be ignored)\n\
         \tThis program will output sequences to stdout in tab-delimited format\n\
         \n\tOptions for command: extract\n\
         \t\t-fa (output sequences in FASTA format - default is tab-delimited format)\n\
         \t\t-mask (mask out lower case sequence from genome)\n\
         \n\tAlternate Usage: homerTools extract stats <Directory of FASTA files>\n\
         \t\tDisplays stats about the genome files (such as length)\n\
         \t\t\n"
    );
    exit(0);
}

/// SeqTag's cleanUpSeq: digits (conservation) kept, acgtn upper-cased,
/// anything else not ACGT becomes N.
pub(crate) fn clean_up_seq(seq: &mut [u8]) {
    for c in seq.iter_mut() {
        match *c {
            b'0'..=b'9' => {}
            b'a' => *c = b'A',
            b'c' => *c = b'C',
            b'g' => *c = b'G',
            b't' => *c = b'T',
            b'n' => *c = b'N',
            b'A' | b'C' | b'G' | b'T' => {}
            _ => *c = b'N',
        }
    }
}

/// SeqTag's revopp: reverse complement (non-ACGT become N); a sequence
/// starting with a digit (conservation) is only reversed.
pub(crate) fn revopp(seq: &mut [u8]) {
    if seq.first().is_some_and(|c| c.is_ascii_digit()) {
        seq.reverse();
        return;
    }
    let comp = |c: u8| match c {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    };
    seq.reverse();
    for c in seq.iter_mut() {
        *c = comp(*c);
    }
}

/// The name of a FASTA header line: from after '>' to the first byte below
/// 33 (signed char, so bytes >= 128 end it too).
fn header_name(line: &[u8]) -> &[u8] {
    let b = &line[1..];
    let e = b.iter().position(|&c| (c as i8) < 33).unwrap_or(b.len());
    &b[..e]
}

struct XPeak<'a> {
    name: &'a str,
    start: i64,
    end: i64,
    strand: u8,
}

/// Resolve `<genome>` as HomerConfig::getGenomeDirectory does: a configured
/// genome name, else an existing file or directory.
fn genome_directory(g: &str) -> Option<String> {
    if !std::path::Path::new(g).exists() {
        if let Some(p) = crate::homerdata::genome_package(g) {
            return Some(p.dir.to_string_lossy().into_owned());
        }
        eprintln!("!!! Could not find genome \"{}\" !!!", g);
        return None;
    }
    let md = fs::metadata(g).ok()?;
    if md.is_file() {
        eprintln!("\tCustom genome sequence file: {}", g);
    } else {
        eprintln!("\tCustom genome sequence directory: {}", g);
    }
    Some(g.to_string())
}

/// A genome given as a directory may hold one genome.fa(.masked) file.
fn single_genome_file(dir: &str, verb: &str) -> (bool, String) {
    let is_file = |p: &str| fs::metadata(p).map(|m| m.is_file()).unwrap_or(false);
    if is_file(dir) {
        eprintln!("\t{} sequences from file: {}", verb, dir);
        return (false, dir.to_string());
    }
    for alt in [
        format!("{}/genome.fa", dir),
        format!("{}/genome.fa.masked", dir),
    ] {
        if is_file(&alt) {
            eprintln!("\t{} sequences from file: {}", verb, alt);
            return (false, alt);
        }
    }
    eprintln!("\t{} sequences from directory: {}", verb, dir);
    (true, dir.to_string())
}

fn extract_program(argv: &[String]) {
    if argv.len() < 4 {
        usage_extract();
    }
    let posfile = &argv[2];
    let Some(genome_dir) = genome_directory(&argv[3]) else {
        eprintln!(
            "!!!Error: {} not a valid file, directory or homer configured genome",
            argv[3]
        );
        exit(0);
    };
    let stats = posfile == "stats";
    eprintln!();
    let (mut fasta, mut mask) = (false, false);
    for a in &argv[4..] {
        match a.as_str() {
            "-fa" => fasta = true,
            "-mask" => mask = true,
            _ => usage_extract(),
        }
    }
    let so = std::io::stdout();
    let mut out = BufWriter::with_capacity(1 << 20, so.lock());
    if stats {
        extract_stats(&genome_dir, &mut out);
    } else {
        let lib = crate::findpeaks::PeakLibrary::read_file(posfile);
        let mut chrs: HashMap<&str, Vec<XPeak>> = HashMap::new();
        for (sorted, _) in lib.chrs.values() {
            for &i in sorted {
                let p = &lib.peaks[i];
                chrs.entry(p.chr.as_str()).or_default().push(XPeak {
                    name: &p.name,
                    start: p.start as i64,
                    end: p.end as i64,
                    strand: p.strand,
                });
            }
        }
        extract_sequences(&genome_dir, &chrs, &mut out, fasta, mask);
    }
    let _ = out.flush();
    exit(0);
}

fn print_sequence_stats(out: &mut dyn Write, chr: &[u8], total: i64, n: i64, gc: i64) {
    let _ = out.write_all(chr);
    if total < 1 {
        let _ = writeln!(out, "\t{}\t0.00%\t0.00%", total);
    } else {
        let rn = n as f64 / total as f64;
        let rgc = gc as f64 / total as f64;
        let _ = writeln!(
            out,
            "\t{}\t{}%\t{}%",
            total,
            lf(rn * 100.0, 2),
            lf(rgc * 100.0, 2)
        );
    }
}

/// PeakLibrary::extractSequenceStats (`homerTools extract stats`)
fn extract_stats(genome: &str, out: &mut dyn Write) {
    let (dir_mode, genome) = single_genome_file(genome, "Checking");
    let mut files: Vec<String> = Vec::new();
    if dir_mode {
        let Ok(rd) = fs::read_dir(&genome) else {
            eprintln!("!!! Could not open directory {} !!!", genome);
            exit(0);
        };
        for e in rd.flatten() {
            let f = e.file_name().to_string_lossy().into_owned();
            let l = f.len();
            if (l > 3 && f.ends_with(".fa")) || (l > 10 && f.ends_with(".fa.masked")) {
                files.push(format!("{}/{}", genome, f));
            }
        }
    } else {
        files.push(genome.clone());
    }
    let (mut total_seq, mut total_n, mut total_gc) = (0i64, 0i64, 0i64);
    let _ = out.write_all(b"ChrName\tLength\tN%\tGC%\n");
    for file in &files {
        let Some(data) = read_data(file) else {
            eprintln!("\t!!Could not open sequence file: {}", genome);
            exit(0);
        };
        let mut f = CFile::new(&data);
        let mut last_chr: Vec<u8> = Vec::new();
        let (mut cs, mut cn, mut cg) = (0i64, 0i64, 0i64);
        while let Some(raw) = f.fgets(BUFFER) {
            let line = cstr(raw);
            // buffer[strlen(buffer)-1] = '\0'
            let line = &line[..line.len().saturating_sub(1)];
            if line.first() == Some(&b'>') {
                let cur = header_name(line);
                if cur != last_chr.as_slice() && !last_chr.is_empty() {
                    print_sequence_stats(out, &last_chr, cs, cn, cg);
                    cs = 0;
                    cn = 0;
                    cg = 0;
                }
                last_chr = cur.to_vec();
                continue;
            }
            for &c in line {
                match c {
                    b'N' | b'n' => {
                        total_n += 1;
                        cn += 1;
                    }
                    b'c' | b'C' | b'g' | b'G' => {
                        total_gc += 1;
                        cg += 1;
                    }
                    _ => {}
                }
                total_seq += 1;
                cs += 1;
            }
        }
        if !last_chr.is_empty() {
            print_sequence_stats(out, &last_chr, cs, cn, cg);
        }
    }
    print_sequence_stats(out, b"genome", total_seq, total_n, total_gc);
}

/// PeakLibrary::extractSequence
fn extract_sequences(
    genome: &str,
    chrs: &HashMap<&str, Vec<XPeak>>,
    out: &mut dyn Write,
    fasta: bool,
    mask: bool,
) {
    let (dir_mode, genome) = single_genome_file(genome, "Extracting");
    if dir_mode {
        let mut keys: Vec<&str> = chrs.keys().copied().collect();
        keys.sort_by(|a, b| crate::tags::chr_cmp(a, b));
        for chr in keys {
            let peaks = &chrs[chr];
            if peaks.is_empty() {
                continue;
            }
            let mut path = format!("{}/{}.fa", genome, chr);
            let mut data = read_data(&path);
            if data.is_none() {
                path.push_str(".masked");
                data = read_data(&path);
            }
            let Some(data) = data else {
                eprintln!("\t!!Could not open file for {} (.fa or .fa.masked)", chr);
                continue;
            };
            let mut f = CFile::new(&data);
            extract_chr(chr.as_bytes(), peaks, &mut f, out, fasta, mask);
        }
    } else {
        eprintln!("\tLooking for peak sequences in a single file ({})", genome);
        let Some(data) = read_data(&genome) else {
            eprintln!("\t!!Could not open sequence file: {}", genome);
            exit(0);
        };
        let mut f = CFile::new(&data);
        let mut last_chr: Vec<u8> = Vec::new();
        let mut last_pos = f.pos;
        while let Some(raw) = f.fgets(BUFFER) {
            if raw.first() == Some(&b'>') {
                let cur = header_name(cstr(raw)).to_vec();
                if cur != last_chr {
                    if let Some(peaks) = std::str::from_utf8(&cur).ok().and_then(|c| chrs.get(c)) {
                        if !peaks.is_empty() {
                            f.pos = last_pos;
                            extract_chr(&cur, peaks, &mut f, out, fasta, mask);
                        }
                    }
                    last_chr = cur;
                }
            }
            last_pos = f.pos;
        }
    }
}

/// One peak's sequence from the chromosome buffer (`buf` starts at
/// `cur_start`), as ChrPeaks::extractSequence builds it.
fn peak_seq(buf: &[u8], cur_start: i64, start0: i64, slen: i64) -> Vec<u8> {
    let mut s_index = start0 - cur_start;
    let mut seq: Vec<u8> = Vec::new();
    if s_index < 0 {
        seq.resize((-s_index) as usize, b'N');
        s_index = 0;
    }
    let len_cur = buf.len() as i64;
    let mut len2 = slen;
    if len_cur < s_index + slen {
        len2 = len_cur - (s_index + slen);
    }
    let mut j = s_index;
    while j < len2 + s_index {
        match buf.get(j as usize) {
            Some(&c) => seq.push(c),
            None => break,
        }
        j += 1;
    }
    if len_cur < s_index + slen {
        for _ in 0..(s_index + slen - len_cur) {
            seq.push(b'N');
        }
    }
    // the sequence is a C string from here on
    if let Some(z) = memchr::memchr(0, &seq) {
        seq.truncate(z);
    }
    seq
}

fn emit(out: &mut dyn Write, p: &XPeak, mut seq: Vec<u8>, fasta: bool) {
    clean_up_seq(&mut seq);
    if p.strand == 1 {
        revopp(&mut seq);
    }
    if fasta {
        let _ = out.write_all(b">");
        let _ = out.write_all(p.name.as_bytes());
        let _ = out.write_all(b"\n");
    } else {
        let _ = out.write_all(p.name.as_bytes());
        let _ = out.write_all(b"\t");
    }
    let _ = out.write_all(&seq);
    let _ = out.write_all(b"\n");
}

/// ChrPeaks::extractSequence: stream one chromosome (from its header line)
/// and print its peaks' sequences in the order they complete.
fn extract_chr(
    chr: &[u8],
    peaks: &[XPeak],
    f: &mut CFile,
    out: &mut dyn Write,
    fasta: bool,
    mask: bool,
) {
    let n = peaks.len();
    if n == 0 {
        return;
    }
    let mut finished = vec![false; n];
    let mut index = 0usize;
    let mut done = 0usize;
    let mut total_len: i64 = 0;
    let mut cur_start: i64 = 0;
    let mut buf1: Vec<u8> = Vec::new();
    let mut first_start = peaks[0].start - 1;
    let mut last_pos = f.pos;
    let mut line: Vec<u8> = Vec::new();
    while let Some(raw) = f.fgets(BUFFER) {
        let mut b = cstr(raw);
        if b.last() == Some(&b'\n') {
            b = &b[..b.len() - 1];
        } else if b.last() == Some(&b'\r') {
            b = &b[..b.len() - 1];
        }
        if b.first() == Some(&b'>') {
            let cur = header_name(b);
            if cur != chr {
                f.pos = last_pos;
                break;
            }
            index = 0;
            done = 0;
            total_len = 0;
            buf1.clear();
            cur_start = 0;
            first_start = peaks[index].start - 1;
            eprintln!(
                "\tExtracting {} sequences from {}",
                n,
                String::from_utf8_lossy(chr)
            );
            last_pos = f.pos;
            continue;
        }
        last_pos = f.pos;
        let l = b.len() as i64;
        total_len += l;
        let b: &[u8] = if mask {
            line.clear();
            line.extend(b.iter().map(|&c| if c > 95 && c < 128 { b'N' } else { c }));
            &line
        } else {
            b
        };
        for (i, p) in peaks.iter().enumerate().skip(index + 1) {
            if p.start - 1 < total_len {
                index = i;
            } else {
                break;
            }
        }
        if total_len < first_start {
            buf1.clear();
            cur_start = 0;
            continue;
        }
        if buf1.is_empty() {
            cur_start = total_len - l;
        }
        if (total_len - cur_start) as usize > MAX_SEQ_EXTRACT_BUFFER {
            eprintln!("ERROR: outstripped buffer!");
        }
        buf1.extend_from_slice(b);
        let mut i = done;
        while i <= index {
            if !finished[i] && peaks[i].end < total_len {
                let p = &peaks[i];
                let slen = p.end - (p.start - 1);
                let seq = peak_seq(&buf1, cur_start, p.start - 1, slen);
                finished[i] = true;
                emit(out, p, seq, fasta);
            }
            i += 1;
        }
        let mut chr_done = false;
        for i in done..n {
            if !finished[i] {
                done = i;
                first_start = peaks[i].start - 1;
                break;
            }
            if i == n - 1 {
                chr_done = true;
            }
        }
        if chr_done {
            break;
        }
        if buf1.len() > MAX_SEQ_EXTRACT_BUFFER - 2 * BUFFER {
            let from = (first_start - cur_start).max(0) as usize;
            buf1.drain(..from.min(buf1.len()));
            cur_start = first_start;
        }
    }
    // sequences running past the end of the chromosome
    for i in done..n {
        if finished[i] {
            continue;
        }
        let p = &peaks[i];
        if p.start - 1 >= total_len {
            break;
        }
        let slen = total_len - (p.start - 1);
        let seq = peak_seq(cstr(&buf1), cur_start, p.start - 1, slen);
        finished[i] = true;
        emit(out, p, seq, fasta);
    }
}

//------------------------------  trim -------------------------------------------------------------------

const TRIM_MAXREADLENGTH: i32 = 100000;

fn usage_trim() -> ! {
    eprint!(
        "\n\tUsage: homerTools trim [options] <fastq file1> [file2] ...\n\
         \n\tProbably best to use only on option at a time...\n\
         \n\tOptions for command: trim\n\
         \t\t-3 <#|[ACGT]> (trim # bp or adapter sequence from 3' end of sequences)\n\
         \t\t-5 <#|[ACGT]> (trim # bp or adapter sequence from 5' end of sequences)\n\
         \t\t\t-mis <#> (Maximum allowed mismatches in adapter sequence, default: 0)\n\
         \t\t\t-minMatchLength <#> (minimum adapter sequence at edge to match, default: half adapter length)\n\
         \t\t\t-matchStart <#> (don't start searching for adapter until this position, default: 0)\n\
         \t\t-q <#> (Trim sequences once quality dips below threshold, default: none [range:0-40])\n\
         \t\t\t-qstart <#> (don't check quality until sequences are at least this long, default: 10)\n\
         \t\t\t-qwindow <#> (size of moving average to check for quality dropoff, default: 5)\n\
         \t\t-len <#> (Keep first # bp of sequence - i.e. make them the same length)\n\
         \t\t-stats <filename> (Output trimming statistics to filename, default: sent to stdout)\n\
         \t\t-min <#> (Minimum size of trimmed sequence to keep, default: 1)\n\
         \t\t-max <#> (Maximum read length, default: {})\n\
         \t\t-suffix <filename suffix> (output is sent to InuptFileName.suffix, default: trimmed)\n\
         \t\t-lenSuffix <filename suffix> (length distribution is sent to InuptFileName.suffix, default: lengths)\n\
         \t\t-uniq (replace read names with unique IDs, for cases when there are problems with the names)\n\
         \t\t-pe (find look for 2nd mate pair file, matches _R1_ to _R2_ and _1.fastq to _2.fastq)\n\
         \t\t-explicitN (match Ns in adapter sequence directly to Ns in reads)\n\
         \n\tCommon Examples:\n\
         \t\tIllumina TruSeq:\n\
         \t\t\thomerTools trim -3 AGATCGGAAGAGCACACGTCT -mis 2 -minMatchLength 4 -min 20\n\
         \t\tIllumina small RNA adapter:\n\
         \t\t\thomerTools trim -3 TCGTATGCCGTCTTCTGCTTG -mis 2 -minMatchLength 4 -min 20\n\
         \t\tOther common adapters::\n\
         \t\t\thomerTools trim -3 TGGAATTCTCGGGTGCCAAG -mis 2 -minMatchLength 4 -min 20\n\
         \t\tTypical ATAC-seq 3' adapter sequence:\n\
         \t\t\thomerTools trim -3 CTGTCTCTTATACACATCTC -mis 2 -minMatchLength 4 -min 20\n\
         \t\tHiC trimming:\n\
         \t\t\tMboI:    homerTools trim -3 GATC -mis 0 -matchStart 20 -min 20\n\
         \t\t\tHindIII: homerTools trim -3 AAGCTAGCTT -mis 0 -matchStart 20 -min 20\n\
         \t\t\tNcoI:    homerTools trim -3 CCATGCATGG -mis 0 -matchStart 20 -min 20\n\
         \t\t\n",
        TRIM_MAXREADLENGTH
    );
    exit(0);
}

/// A C char buffer: strings are NUL-terminated, bytes after the NUL keep
/// whatever was there before.
struct CBuf(Vec<u8>);

impl CBuf {
    fn new() -> CBuf {
        CBuf(vec![0u8; BUFFER + 16])
    }
    fn ensure(&mut self, n: usize) {
        if self.0.len() < n + 1 {
            self.0.resize(n + 1, 0);
        }
    }
    fn strlen(&self, off: usize) -> usize {
        match memchr::memchr(0, &self.0[off..]) {
            Some(i) => i,
            None => self.0.len() - off,
        }
    }
    fn str(&self, off: usize) -> &[u8] {
        let l = self.strlen(off);
        &self.0[off..off + l]
    }
    fn set(&mut self, i: usize, c: u8) {
        self.ensure(i);
        self.0[i] = c;
    }
    fn strcpy(&mut self, src: &[u8]) {
        self.ensure(src.len());
        self.0[..src.len()].copy_from_slice(src);
        self.0[src.len()] = 0;
    }
    fn strcat(&mut self, src: &[u8]) {
        let l = self.strlen(0);
        self.ensure(l + src.len());
        self.0[l..l + src.len()].copy_from_slice(src);
        self.0[l + src.len()] = 0;
    }
    /// fgets into the buffer; returns strlen.
    fn load(&mut self, line: &[u8]) -> usize {
        self.strcpy(line);
        self.strlen(0)
    }
}

fn match_adapter_5prime(
    seq: &[u8],
    adapter: &[u8],
    max_mis: i32,
    min_match: i32,
    match_start: i32,
    explicit_n: bool,
) -> i32 {
    let seq_length = seq.len() as i32 - 1; // HOMER expects a trailing newline
    let al = adapter.len() as i32;
    let mut i = seq_length - 1;
    while i >= match_start {
        let mut ok = true;
        let mut mis = 0;
        let mut nmatch = 0;
        let mut j = al - 1;
        while j >= 0 {
            let ni = i - (al - 1) + j;
            if ni < 0 {
                break;
            }
            nmatch += 1;
            let (sc, ac) = (seq[ni as usize], adapter[j as usize]);
            j -= 1;
            if !explicit_n && (sc == b'N' || ac == b'N') {
                continue;
            }
            if sc != ac {
                mis += 1;
                if mis > max_mis {
                    ok = false;
                    break;
                }
            }
        }
        if nmatch < min_match {
            ok = false;
        }
        if ok {
            return i;
        }
        i -= 1;
    }
    -1
}

fn match_adapter_3prime(
    seq: &[u8],
    adapter: &[u8],
    max_mis: i32,
    min_match: i32,
    match_start: i32,
    explicit_n: bool,
) -> i32 {
    let seq_length = seq.len() as i32 - 1;
    let al = adapter.len() as i32;
    let mut i = match_start;
    while i < seq_length {
        let mut ok = true;
        let mut mis = 0;
        let mut nmatch = 0;
        for j in 0..al {
            if i + j >= seq_length {
                break;
            }
            nmatch += 1;
            let (sc, ac) = (seq[(i + j) as usize], adapter[j as usize]);
            if !explicit_n && (sc == b'N' || ac == b'N') {
                continue;
            }
            if sc != ac {
                mis += 1;
                if mis > max_mis {
                    ok = false;
                    break;
                }
            }
        }
        if nmatch < min_match {
            ok = false;
        }
        if ok {
            return i;
        }
        i += 1;
    }
    -1
}

/// seq[strlen-1] = 0; revopp(seq); seq[strlen-1] = 0 (HOMER's -revopp)
fn revopp_trim(b: &mut CBuf, off: usize, reverse_only: bool) {
    let l = b.strlen(off);
    if l > 0 {
        b.0[off + l - 1] = 0;
    } else if off > 0 {
        b.0[off - 1] = 0;
    }
    let l = b.strlen(off);
    let s = &mut b.0[off..off + l];
    if reverse_only {
        s.reverse();
    } else {
        revopp(s);
    }
    let l = b.strlen(off);
    if l > 0 {
        b.0[off + l - 1] = 0;
    } else if off > 0 {
        b.0[off - 1] = 0;
    }
}

fn open_input(path: &str) -> Option<Vec<u8>> {
    let cmd = if path.len() > 3 && path.ends_with(".gz") {
        Some(("zcat", vec![path]))
    } else if path.len() > 4 && path.ends_with(".bz2") {
        Some(("bunzip2", vec!["-c", path]))
    } else {
        None
    };
    match cmd {
        Some((c, a)) => {
            if !std::path::Path::new(path).exists() {
                return Some(Vec::new()); // popen succeeds; the command fails
            }
            std::process::Command::new(c)
                .args(a)
                .stderr(std::process::Stdio::inherit())
                .output()
                .ok()
                .map(|o| o.stdout)
        }
        None => fs::read(path).ok(),
    }
}

struct TrimOpts {
    p3len: i32,
    p5len: i32,
    p3len2: i32,
    p5len2: i32,
    match_start: i32,
    max_mis: i32,
    min_match: i32,
    split_pos: i32,
    min_keep: i32,
    qthresh: i32,
    qwindow: i32,
    qstart: i32,
    uniq: bool,
    find_pe: bool,
    explicit_n: bool,
    revopp: bool,
    max_read_length: i32,
    p3adapter: Option<Vec<u8>>,
    p5adapter: Option<Vec<u8>>,
    p3adapter2: Option<Vec<u8>>,
    p5adapter2: Option<Vec<u8>>,
    fixed_length: i32,
}

/// Quality-based trimming of a quality string at `q` (HOMER's moving window).
fn quality_trim(b: &mut CBuf, q: usize, o: &TrimOpts, cur_seq: &mut CBuf, cur_len: &mut i32) {
    if o.qthresh <= 0 {
        return;
    }
    let l = b.strlen(q) as i32;
    let mut total = 0i32;
    let mut n = 0i32;
    let qv = |b: &CBuf, i: i32| (b.0[q + i as usize] as i8) as i32 - 33;
    let mut i = o.qstart.max(0);
    while i < l {
        if i == o.qstart {
            let mut j = i;
            while j < i + o.qwindow {
                if j >= l {
                    break;
                }
                n += 1;
                total += qv(b, j);
                j += 1;
            }
        } else {
            total -= qv(b, i - 1);
            if i + o.qwindow < l {
                total += qv(b, i + o.qwindow);
            } else {
                n -= 1;
            }
        }
        if n > 0 && total / n < o.qthresh {
            b.0[q + i as usize] = 0;
            cur_seq.set(i as usize, 0);
            *cur_len = i - 1;
            break;
        }
        i += 1;
    }
}

fn trim_program(argv: &[String]) {
    if argv.len() < 3 {
        usage_trim();
    }
    let mut suffix: Option<String> = None;
    let mut len_suffix: Option<String> = None;
    let mut files: Vec<String> = Vec::new();
    let mut o = TrimOpts {
        p3len: -1,
        p5len: -1,
        p3len2: -1,
        p5len2: -1,
        match_start: 0,
        max_mis: 0,
        min_match: -1,
        split_pos: -1,
        min_keep: 1,
        qthresh: -1,
        qwindow: 5,
        qstart: 10,
        uniq: false,
        find_pe: false,
        explicit_n: false,
        revopp: false,
        max_read_length: TRIM_MAXREADLENGTH,
        p3adapter: None,
        p5adapter: None,
        p3adapter2: None,
        p5adapter2: None,
        fixed_length: -1,
    };
    let mut i = 2;
    let arg = |i: usize| argv.get(i).cloned().unwrap_or_default();
    while i < argv.len() {
        let a = argv[i].as_str();
        match a {
            "-len" => {
                i += 1;
                scan_i(&arg(i), &mut o.fixed_length);
                eprintln!(
                    "\tSequences will be output with a fixed length of {}",
                    o.fixed_length
                );
            }
            "-min" => {
                i += 1;
                scan_i(&arg(i), &mut o.min_keep);
                eprintln!("\tMinimum length of sequence to keep {}", o.min_keep);
            }
            "-keepMatchOnly" => {
                eprintln!("\tWill only keep sequences matching the sequence pattern")
            }
            "-revopp" => {
                o.revopp = true;
                eprintln!("\tReturning the reverse opposite of the read");
            }
            "-explicitN" => {
                o.explicit_n = true;
                eprintln!("\tTreating Ns as explicit bp");
            }
            "-q" => {
                i += 1;
                scan_i(&arg(i), &mut o.qthresh);
                eprintln!(
                    "\tWill trim reads once quality scores dip below {}",
                    o.qthresh
                );
            }
            "-qwindow" => {
                i += 1;
                scan_i(&arg(i), &mut o.qwindow);
                eprintln!(
                    "\tWill trim reads based on quality with a {} bp moving window",
                    o.qwindow
                );
            }
            "-qstart" => {
                i += 1;
                scan_i(&arg(i), &mut o.qstart);
                eprintln!(
                    "\tWill trim reads based on quality starting at position {}",
                    o.qstart
                );
            }
            "-split" => {
                i += 1;
                scan_i(&arg(i), &mut o.split_pos);
                eprintln!("\tSplitting reads at bp {}", o.split_pos);
            }
            "-pe" => {
                eprintln!("\tWill search for mate pair files that match for input files");
                o.find_pe = true;
            }
            "-uniq" => {
                eprintln!("\tWill replace read names with unique names");
                o.uniq = true;
            }
            "-minMatchLength" => {
                i += 1;
                scan_i(&arg(i), &mut o.min_match);
                eprintln!(
                    "\tMinimum number of matches to adapter sequence at the edge: {}",
                    o.min_match
                );
            }
            "-mis" => {
                i += 1;
                scan_i(&arg(i), &mut o.max_mis);
                eprintln!(
                    "\tMaximum number of mismatches in adapter sequence to consider {}",
                    o.max_mis
                );
            }
            "-max" => {
                i += 1;
                scan_i(&arg(i), &mut o.max_read_length);
                eprintln!("\tMaximum length of sequence to keep {}", o.max_read_length);
            }
            "-matchStart" => {
                i += 1;
                scan_i(&arg(i), &mut o.match_start);
            }
            "-suffix" => {
                i += 1;
                suffix = Some(arg(i));
                eprintln!(
                    "\tEach output file will be given the original filename with .{} as a suffix",
                    arg(i)
                );
            }
            "-lenSuffix" => {
                i += 1;
                len_suffix = Some(arg(i));
                eprintln!(
                    "\tRead length distribution files will be given the original filename with .{} as a suffix",
                    arg(i)
                );
            }
            "-stats" => {
                i += 1;
                eprintln!("\tTrimming stats will be sent to file: {}", arg(i));
            }
            "-3" | "-3r2" | "-5" | "-5r2" => {
                let what = match a {
                    "-3" => "\tSequences will be trimmed at 3' end",
                    "-3r2" => "\tSequences will be trimmed at 3' end of the 2nd read",
                    "-5" => "\tSequences will be trimmed at 5' end",
                    _ => "\tSequences will be trimmed at 5' end of the 2nd read",
                };
                eprint!("{}", what);
                i += 1;
                let v = arg(i);
                let (len, adapter) = match a {
                    "-3" => (&mut o.p3len, &mut o.p3adapter),
                    "-3r2" => (&mut o.p3len2, &mut o.p3adapter2),
                    "-5" => (&mut o.p5len, &mut o.p5adapter),
                    _ => (&mut o.p5len2, &mut o.p5adapter2),
                };
                if v.as_bytes().first().is_some_and(|c| c.is_ascii_digit()) {
                    scan_i(&v, len);
                    eprintln!(" by {} bp", *len);
                } else {
                    eprintln!(" with adapter: {}", v);
                    *adapter = Some(v.as_bytes().to_vec());
                    if o.min_match < 0 {
                        o.min_match = (v.len() / 2) as i32;
                    }
                }
            }
            _ if a.starts_with('-') => usage_trim(),
            _ => {
                eprintln!("\tWill parse file {}", a);
                files.push(a.to_string());
            }
        }
        i += 1;
    }
    if files.is_empty() {
        eprintln!("!!! No input files... Not much to do!!!");
        exit(0);
    }
    for f in &files {
        trim_file(f, &o, suffix.as_deref(), len_suffix.as_deref());
    }
    exit(0);
}

/// The 2nd mate file name -pe guesses from the first.
fn guess_mate(file1: &str) -> String {
    let mut b = file1.as_bytes().to_vec();
    let n = b.len() as i64 - 4;
    let mut j = 0i64;
    while j < n {
        let w = &b[j as usize..j as usize + 4];
        let ju = j as usize;
        if w == b"_R1." || w == b"_R1_" {
            b[ju + 2] = b'2';
            break;
        }
        if w == b"_R2." || w == b"_R2_" {
            b[ju + 2] = b'1';
            break;
        }
        if w == b"_1.f" {
            b[ju + 1] = b'2';
            break;
        }
        if w == b"_2.f" {
            b[ju + 1] = b'1';
            break;
        }
        j += 1;
    }
    s(&b)
}

fn create(path: &str) -> Option<BufWriter<fs::File>> {
    fs::File::create(path)
        .ok()
        .map(|f| BufWriter::with_capacity(1 << 20, f))
}

/// Process one sequence line of a read (or mate) in place: fixed trims,
/// adapters, -len, -split and -revopp; appends to `cur_seq` (`cur_seq2` for
/// the 2nd half of a split read). Returns (curLen, start, end).
#[allow(clippy::too_many_arguments)]
fn trim_seq_line(
    b: &mut CBuf,
    line_length: i32,
    o: &TrimOpts,
    p5len: i32,
    p3len: i32,
    p5adapter: Option<&[u8]>,
    p3adapter: Option<&[u8]>,
    gate_len: Option<i32>,
    cur_seq: &mut CBuf,
    cur_seq2: Option<&mut CBuf>,
    split: bool,
) -> (i32, i32, i32) {
    let mut seq = 0usize;
    let mut cur_len = line_length - 1;
    let mut start = 0i32;
    let mut end = cur_len;
    // the mate's 5' checks use read 1's length (HOMER)
    let gate = |cl: i32| gate_len.unwrap_or(cl);
    if p5len > 0 {
        if p5len >= gate(cur_len) {
            b.0[seq] = 0;
            cur_len = 0;
            start = 0;
            end = 0;
        } else {
            seq += p5len as usize;
            start = p5len;
            cur_len -= p5len;
        }
    }
    if p3len > 0 {
        if p3len >= cur_len {
            b.0[seq] = 0;
            cur_len = 0;
            start = 0;
            end = 0;
        } else {
            b.set(seq + (cur_len - p3len) as usize, 0);
            end = start + cur_len - p3len;
            cur_len -= p3len;
        }
    }
    if let Some(ad) = p5adapter {
        if gate(cur_len) > 0 {
            let off = match_adapter_5prime(
                b.str(seq),
                ad,
                o.max_mis,
                o.min_match,
                o.match_start,
                o.explicit_n,
            );
            if off >= 0 {
                seq += (off + 1) as usize;
                cur_len -= off + 1;
                start = off + 1;
                end = cur_len;
            }
        }
    }
    if let Some(ad) = p3adapter {
        if cur_len > 0 {
            let off = match_adapter_3prime(
                b.str(seq),
                ad,
                o.max_mis,
                o.min_match,
                o.match_start,
                o.explicit_n,
            );
            if off >= 0 {
                b.set(seq + off as usize, 0);
                cur_len = off;
                end = off;
            }
        }
    }
    if o.fixed_length > 0 && cur_len > o.fixed_length {
        b.set(seq + o.fixed_length as usize, 0);
        cur_len = o.fixed_length;
        end = start + o.fixed_length;
    }
    if split {
        let sp = o.split_pos as usize;
        if sp < b.strlen(seq) {
            let tmp = b.0[seq + sp];
            b.0[seq + sp] = 0;
            cur_seq.strcat(&b.str(seq).to_vec());
            b.0[seq + sp] = tmp;
            if o.revopp {
                let l = b.strlen(seq);
                b.0[seq + l - 1] = 0;
                let l2 = b.strlen(seq + sp);
                revopp(&mut b.0[seq + sp..seq + sp + l2]);
                b.0[seq + l - 1] = 0;
            }
            if let Some(c2) = cur_seq2 {
                c2.strcat(&b.str(seq + sp).to_vec());
            }
        } else {
            cur_seq.strcat(&b.str(seq).to_vec());
        }
    } else {
        if o.revopp {
            revopp_trim(b, seq, false);
        }
        cur_seq.strcat(&b.str(seq).to_vec());
    }
    (cur_len, start, end)
}

fn trim_file(spec: &str, o: &TrimOpts, suffix: Option<&str>, len_suffix: Option<&str>) {
    let (mut file1, mut file2) = (spec.to_string(), String::new());
    if let Some(c) = spec.find(',') {
        file1 = spec[..c].to_string();
        file2 = spec[c + 1..].to_string();
        eprintln!("\tDetected PE files: {}", file1);
        eprintln!("\t                   {}", file2);
    }
    if o.find_pe && file2.is_empty() {
        file2 = guess_mate(&file1);
        if fs::File::open(&file2).is_ok() {
            eprintln!("\tDetected PE files: {}", file1);
            eprintln!("\t                   {}", file2);
        } else {
            eprintln!("\tNo PE file detected for {}", file1);
            file2.clear();
        }
    }
    let Some(in1) = open_input(&file1) else {
        eprintln!("!!! Could not open input file: {} - skipping !!!", file1);
        return;
    };
    let in2 = if !file2.is_empty() {
        match open_input(&file2) {
            Some(d) => Some(d),
            None => {
                eprintln!(
                    "!!! Could not open 2nd read input file: {} - skipping !!!",
                    file2
                );
                return;
            }
        }
    } else {
        None
    };
    let split = o.split_pos > 0;
    let two = split || in2.is_some();
    let (mut name1, mut name2) = (format!("{}.", file1), format!("{}.", file2));
    match suffix {
        None => {
            name1.push_str("trimmed");
            name2.push_str("trimmed");
        }
        Some(sf) => {
            name1.push_str(sf);
            name2.push_str(sf);
            if split {
                name1.push('1');
                name2.push('2');
            }
        }
    }
    let Some(mut out1) = create(&name1) else {
        eprintln!("!!! Could not open output file: {} - skipping !!!", name1);
        return;
    };
    let mut out2 = None;
    if two {
        match create(&name2) {
            Some(w) => out2 = Some(w),
            None => {
                eprintln!("!!! Could not open output file: {} - skipping !!!", name2);
                return;
            }
        }
    }
    // length files: HOMER drops -lenSuffix from the first file's name
    let (mut lname1, mut lname2) = (format!("{}.", file1), format!("{}.", file1));
    match len_suffix {
        None => {
            lname1.push_str("lengths");
            lname2.push_str("lengths");
        }
        Some(ls) => lname2.push_str(ls),
    }
    let mut len1 = create(&lname1);
    if len1.is_none() {
        eprintln!(
            "!!! Could not open length distribution file: {} - skipping !!!",
            lname1
        );
    }
    let mut len2 = None;
    if two {
        len2 = create(&lname2);
        if len2.is_none() {
            eprintln!(
                "!!! Could not open length distribution file: {} - skipping !!!",
                lname2
            );
        }
    }

    let mut buf = CBuf::new();
    let mut buf2 = CBuf::new();
    let mut cur_seq = CBuf::new();
    let mut cur_seq2 = CBuf::new();
    let mut cur_qual = CBuf::new();
    let mut cur_qual2 = CBuf::new();
    let mut cur_header: Vec<u8> = Vec::new();
    let mut cur_header2: Vec<u8> = Vec::new();
    let mrl = o.max_read_length.max(0) as usize;
    let mut read_lengths = vec![0i32; mrl + 1];
    let mut read_lengths2 = vec![0i32; mrl + 1];
    let mut last_start = 0i64;
    let mut currentline = 0i64;
    let mut last_line_plus = false;
    let (mut start, mut end, mut start2, mut end2) =
        (0i32, 1_000_000_000i32, 0i32, 1_000_000_000i32);
    let (mut good_reads, mut total_reads) = (0i32, 0i32);
    let (mut cur_len, mut cur_len2) = (0i32, 0i32);
    let mut max_obs = 0i32;
    let mut fastq_flag = false;
    let mut f1 = CFile::new(&in1);
    let mut f2 = in2.as_deref().map(CFile::new);

    let count_len = |len: i32, rl: &mut Vec<i32>, max_obs: &mut i32| -> bool {
        if len >= o.min_keep && len < o.max_read_length {
            if *max_obs < len {
                *max_obs = len;
            }
            if len >= 0 {
                rl[len as usize] += 1;
            }
            true
        } else {
            rl[0] += 1;
            false
        }
    };
    let write_rec = |w: &mut BufWriter<fs::File>, h: &[u8], sq: &CBuf, q: &CBuf| {
        let _ = w.write_all(h);
        let _ = w.write_all(b"\n");
        let _ = w.write_all(sq.str(0));
        let _ = w.write_all(b"\n+\n");
        let _ = w.write_all(q.str(0));
        let _ = w.write_all(b"\n");
    };

    while let Some(l1) = f1.fgets(BUFFER) {
        currentline += 1;
        let line_length = buf.load(l1) as i32;
        let mut line_length2 = 0i32;
        if let Some(f2) = f2.as_mut() {
            match f2.fgets(BUFFER) {
                Some(l2) => line_length2 = buf2.load(l2) as i32,
                None => {
                    eprintln!(
                        "!!! Error - Mate pair file {} has less lines than file {}",
                        file2, file1
                    );
                    break;
                }
            }
        }
        if line_length <= 1 {
            last_line_plus = false;
            continue;
        }
        buf.0[(line_length - 1) as usize] = 0;
        if line_length2 > 0 {
            buf2.0[(line_length2 - 1) as usize] = 0;
        }
        let c0 = buf.0[0];
        if (c0 == b'@' && !last_line_plus) || (c0 == b'>' && !fastq_flag) {
            if c0 == b'@' && !last_line_plus {
                fastq_flag = true;
            }
            let good1 = count_len(cur_len, &mut read_lengths, &mut max_obs);
            let mut good2 = true;
            if line_length2 > 0 {
                if buf.0[0] != buf2.0[0] {
                    eprintln!(
                        "!!! Error, PE mate files are not in order:\n1: {}\n2: {}",
                        s(buf.str(0)),
                        s(buf2.str(0))
                    );
                    let _ = out1.flush();
                    if let Some(w) = out2.as_mut() {
                        let _ = w.flush();
                    }
                    exit(0);
                }
                good2 = count_len(cur_len2, &mut read_lengths2, &mut max_obs);
            }
            if good1 && good2 {
                write_rec(&mut out1, &cur_header, &cur_seq, &cur_qual);
                if line_length2 > 0 || split {
                    if let Some(w) = out2.as_mut() {
                        write_rec(w, &cur_header2, &cur_seq2, &cur_qual2);
                    }
                }
                good_reads += 1;
            }
            total_reads += 1;
            cur_seq.0[0] = 0;
            cur_seq2.0[0] = 0;
            cur_qual.0[0] = 0;
            cur_qual2.0[0] = 0;
            cur_header = buf.str(0).to_vec();
            if o.uniq {
                cur_header = format!("@Read{}", total_reads).into_bytes();
            }
            cur_header2.clear();
            if line_length2 > 0 {
                cur_header2 = buf2.str(0).to_vec();
                if o.uniq {
                    cur_header2 = format!("@Read{}", total_reads).into_bytes();
                }
            } else if split {
                cur_header2 = cur_header.clone();
            }
            last_start = currentline;
            last_line_plus = false;
            cur_len = 0;
            cur_len2 = 0;
        } else if c0 == b'+' && currentline - 2 == last_start {
            last_line_plus = true;
        } else {
            if currentline - 1 == last_start {
                let (cl, st, en) = trim_seq_line(
                    &mut buf,
                    line_length,
                    o,
                    o.p5len,
                    o.p3len,
                    o.p5adapter.as_deref(),
                    o.p3adapter.as_deref(),
                    None,
                    &mut cur_seq,
                    Some(&mut cur_seq2),
                    split,
                );
                cur_len = cl;
                start = st;
                end = en;
                if line_length2 > 0 {
                    let p5 = if o.p5len2 > 0 { o.p5len2 } else { o.p5len };
                    let p3 = if o.p3len2 > 0 { o.p3len2 } else { o.p3len };
                    let a5 = o.p5adapter2.as_deref().or(o.p5adapter.as_deref());
                    let a3 = o.p3adapter2.as_deref().or(o.p3adapter.as_deref());
                    let (cl, st, en) = trim_seq_line(
                        &mut buf2,
                        line_length2,
                        o,
                        if o.p5len > 0 || o.p5len2 > 0 { p5 } else { -1 },
                        if o.p3len > 0 || o.p3len2 > 0 { p3 } else { -1 },
                        a5,
                        a3,
                        Some(cur_len),
                        &mut cur_seq2,
                        None,
                        false,
                    );
                    cur_len2 = cl;
                    start2 = st;
                    end2 = en;
                }
            } else {
                // quality scores
                let mut q = 0usize;
                if end > line_length - 1 {
                    end = 0;
                } else {
                    q = start.max(0) as usize;
                }
                buf.set(q + end.max(0) as usize, 0);
                quality_trim(&mut buf, q, o, &mut cur_seq, &mut cur_len);
                if split {
                    let sp = o.split_pos as usize;
                    if sp < buf.strlen(q) {
                        let tmp = buf.0[q + sp];
                        buf.0[q + sp] = 0;
                        cur_qual.strcat(&buf.str(q).to_vec());
                        buf.0[q + sp] = tmp;
                        if o.revopp {
                            let l = buf.strlen(q);
                            buf.0[q + l - 1] = 0;
                            let l2 = buf.strlen(q + sp);
                            buf.0[q + sp..q + sp + l2].reverse();
                            buf.0[q + l - 1] = 0;
                        }
                        cur_qual2.strcat(&buf.str(q + sp).to_vec());
                    } else {
                        cur_qual.strcat(&buf.str(q).to_vec());
                    }
                } else {
                    if o.revopp {
                        revopp_trim(&mut buf, q, true);
                    }
                    cur_qual.strcat(&buf.str(q).to_vec());
                }
                if line_length2 > 0 {
                    let mut q = 0usize;
                    if end2 > line_length2 - 1 {
                        end2 = 0;
                    } else {
                        q = start2.max(0) as usize;
                    }
                    buf2.set(q + end2.max(0) as usize, 0);
                    quality_trim(&mut buf2, q, o, &mut cur_seq2, &mut cur_len2);
                    if o.revopp {
                        revopp_trim(&mut buf2, q, true);
                    }
                    cur_qual2.strcat(&buf2.str(q).to_vec());
                }
            }
            last_line_plus = false;
        }
    }
    if !last_line_plus || !fastq_flag {
        let good1 = count_len(cur_len, &mut read_lengths, &mut max_obs);
        let mut good2 = true;
        if f2.is_some() || split {
            good2 = count_len(cur_len2, &mut read_lengths2, &mut max_obs);
        }
        if good1 && good2 {
            good_reads += 1;
            write_rec(&mut out1, &cur_header, &cur_seq, &cur_qual);
            if f2.is_some() || split {
                if let Some(w) = out2.as_mut() {
                    write_rec(w, &cur_header2, &cur_seq2, &cur_qual2);
                }
            }
        }
    }
    let lens = |w: &mut BufWriter<fs::File>, rl: &[i32]| {
        let _ = w.write_all(b"Length\t# reads\tFraction\n");
        for i in 0..=max_obs.max(0) as usize {
            let ratio = rl.get(i).copied().unwrap_or(0) as f64 / total_reads as f64;
            let _ = writeln!(
                w,
                "{}\t{}\t{}%",
                i,
                rl.get(i).copied().unwrap_or(0),
                lf(ratio * 100.0, 6)
            );
        }
        let _ = w.flush();
    };
    if let Some(w) = len1.as_mut() {
        lens(w, &read_lengths);
    }
    if two {
        if let Some(w) = len2.as_mut() {
            lens(w, &read_lengths2);
        }
    }
    eprintln!("\tTrimmed output: {} of {} reads", good_reads, total_reads);
    let _ = out1.flush();
    if let Some(w) = out2.as_mut() {
        let _ = w.flush();
    }
}

//---------------------------- barcodes / truseq ----------------------------

const BARCODE_MINFREQ: f64 = 0.02;
const MAX_FREQ_TO_REPORT: usize = 30;

fn usage_barcodes(truseq: bool) -> ! {
    if truseq {
        eprint!(
            "\n\tUsage: homerTools truseq <fastq file1> [file2] ...\n\
             \n\tOptions for command: truseq\n"
        );
    } else {
        eprint!(
            "\n\tUsage: homerTools barcodes <# bp in barcode> [options] <fastq file1> [file2] ...\n\
             \n\t3rd argument must be the number bp in the barcode\n\
             \n\tOptions for command: barcode\n"
        );
    }
    eprint!(
        "\t\t-min <#> (Minimum frequency of barcodes to keep: default={:.3}\n\
         \t\t-freq <filename> (output file for barcode frequencies, default=file.freq.txt)\n\
         \t\t-qual <#> (Minimum quality score for barcode nucleotides, default=not used)\n\
         \t\t-qualBase <character> (Minimum quality character in FASTQ file, default=B)\n\
         \t\t\n",
        BARCODE_MINFREQ
    );
    exit(0);
}

/// getTruSeqBarcode: the bases after the last colon of the header (strncpy
/// over the previous barcode, which is not cleared beyond its first byte).
fn truseq_barcode(line: &[u8], barcode: &mut Vec<u8>) {
    let (mut last_colon, mut last_bp) = (0usize, 0usize);
    for (i, &c) in line.iter().enumerate() {
        if c == b':' {
            last_colon = i;
        } else if matches!(c, b'A' | b'C' | b'G' | b'T' | b'N') {
            last_bp = i;
        }
    }
    if last_bp as i64 - (last_colon as i64) < 1 {
        if barcode.is_empty() {
            barcode.push(0);
        }
        barcode[0] = 0;
    } else {
        let n = last_bp - last_colon;
        let src = &line[last_colon + 1..last_colon + 1 + n];
        if barcode.len() < n + 1 {
            barcode.resize(n + 1, 0);
        }
        barcode[..n].copy_from_slice(src);
    }
}

struct Barcodes {
    keys: Vec<Vec<u8>>,
    index: HashMap<Vec<u8>, usize>,
    totals: Vec<i64>,
    fps: Vec<Option<BufWriter<fs::File>>>,
}

impl Barcodes {
    /// processBarcode
    fn process(&mut self, barcode: &[u8], read: &[u8], prefix: &str, print: bool) -> i64 {
        let barcode = cstr(barcode);
        if barcode.is_empty() || read.is_empty() {
            return 0;
        }
        let k = match self.index.get(barcode) {
            Some(&k) => {
                self.totals[k] += 1;
                k
            }
            None => {
                let k = self.keys.len();
                self.keys.push(barcode.to_vec());
                self.index.insert(barcode.to_vec(), k);
                self.totals.push(1);
                let fp = if print {
                    create(&format!("{}.{}", prefix, s(barcode)))
                } else {
                    None
                };
                self.fps.push(fp);
                k
            }
        };
        if print {
            if let Some(w) = self.fps[k].as_mut() {
                let _ = w.write_all(read);
            }
        }
        1
    }
}

fn barcodes_program(argv: &[String], truseq: bool) {
    if (!truseq && argv.len() < 4) || (truseq && argv.len() < 3) {
        usage_barcodes(truseq);
    }
    let mut files: Vec<String> = Vec::new();
    let mut qual_threshold = -120i32;
    let mut qual_base = b'B';
    let print = !truseq;
    let mut barcode_size = 0i32;
    let mut min_pct = BARCODE_MINFREQ;
    let mut first = 2;
    if !truseq {
        scan_i(&argv[2], &mut barcode_size);
        if !(1..=100).contains(&barcode_size) {
            eprintln!(
                "!!! Barcode of size {} seems odd - make sure you use the program correctly!!!",
                barcode_size
            );
        } else {
            eprintln!("\tUsing barcode size of {} bp", barcode_size);
        }
        first = 3;
    }
    eprintln!(
        "\tDefault minimum barcode percentage is {}%",
        lf(min_pct * 100.0, 0)
    );
    let arg = |i: usize| argv.get(i).cloned().unwrap_or_default();
    let mut i = first;
    while i < argv.len() {
        match argv[i].as_str() {
            "-min" => {
                i += 1;
                scan_f(&arg(i), &mut min_pct);
                eprintln!(
                    "\tMinimum percentage for barcodes set at {}%",
                    lf(min_pct * 100.0, 2)
                );
            }
            "-freq" => {
                i += 1;
                eprintln!(
                    "\tBarcode frequencies will be recorded in *.{} files",
                    arg(i)
                );
            }
            "-qualBase" => {
                i += 1;
                if let Some(&c) = arg(i).as_bytes().first() {
                    qual_base = c;
                }
                if !truseq {
                    eprintln!(
                        "\tQuality base character set to {} ({})",
                        qual_base as char, qual_base as i8
                    );
                }
            }
            "-qual" if !truseq => {
                i += 1;
                scan_i(&arg(i), &mut qual_threshold);
                eprintln!("\tBarcode quality threshold set at {}", qual_threshold);
            }
            a if !truseq && a.starts_with('-') => usage_barcodes(false),
            a => {
                if !truseq {
                    eprintln!("\tWill parse file {}", a);
                }
                files.push(a.to_string());
            }
        }
        i += 1;
    }
    if files.is_empty() {
        eprintln!("!!! No input files... Not much to do!!!");
        exit(0);
    }
    for file in &files {
        let Ok(data) = fs::read(file) else {
            eprintln!("!!! Could not open {}", file);
            continue;
        };
        let prefix = file.as_str();
        let mut bc = Barcodes {
            keys: Vec::new(),
            index: HashMap::new(),
            totals: Vec::new(),
            fps: Vec::new(),
        };
        let mut total_reads = 0i64;
        let mut last_start = 0i64;
        let mut currentline = 0i64;
        let mut last_line_plus = false;
        let mut format = FMT_UNKNOWN;
        let mut min_q: i8 = 0;
        let mut current: Vec<u8> = Vec::new();
        let mut barcode: Vec<u8> = vec![0];
        let mut f = CFile::new(&data);
        while let Some(raw) = f.fgets(BUFFER) {
            currentline += 1;
            let line = cstr(raw);
            let ll = line.len();
            if ll > 1 {
                if format == FMT_UNKNOWN {
                    if line[0] == b'@' {
                        format = FMT_FASTQ;
                        eprintln!("\tFASTQ format detected");
                    } else if line[0] == b'>' {
                        format = FMT_FASTA;
                        eprintln!("\tFASTA format detected");
                    }
                }
                if (format == FMT_FASTQ && line[0] == b'@' && !last_line_plus)
                    || (format == FMT_FASTA && line[0] == b'>')
                {
                    if min_q as i32 >= qual_threshold {
                        total_reads += bc.process(&barcode, &current, prefix, print);
                    }
                    current = line.to_vec();
                    barcode[0] = 0;
                    last_start = currentline;
                    last_line_plus = false;
                    min_q = 127;
                    if truseq {
                        truseq_barcode(line, &mut barcode);
                    }
                } else if line[0] == b'+' && currentline - 2 == last_start {
                    last_line_plus = true;
                    current.extend_from_slice(line);
                } else if truseq {
                    last_line_plus = false;
                    current = line.to_vec();
                } else {
                    let bs = barcode_size.max(0) as usize;
                    if ll as i32 - 1 >= barcode_size {
                        current.extend_from_slice(&line[bs.min(ll)..]);
                    } else {
                        current.push(b'\n');
                    }
                    if currentline - 1 == last_start {
                        if ll as i32 - 1 >= barcode_size {
                            if barcode.len() < bs + 1 {
                                barcode.resize(bs + 1, 0);
                            }
                            barcode[..bs].copy_from_slice(&line[..bs]);
                        }
                    } else if (ll as i32 - 1) < barcode_size {
                        min_q = -1;
                    } else {
                        min_q = (line[0] as i8 as i32 - qual_base as i8 as i32) as i8;
                        for &c in line.iter().take(bs).skip(1) {
                            let v = c as i8 as i32 - qual_base as i8 as i32;
                            if v < min_q as i32 {
                                min_q = v as i8;
                            }
                        }
                    }
                    last_line_plus = false;
                }
            } else {
                last_line_plus = false;
                if currentline - 1 == last_start
                    || (currentline - 3 == last_start && last_line_plus)
                {
                    current.push(b'\n');
                }
            }
        }
        if (format == FMT_FASTQ && !last_line_plus || format == FMT_FASTA)
            && min_q as i32 >= qual_threshold
        {
            total_reads += bc.process(&barcode, &current, prefix, print);
        }
        let mut rows: Vec<(String, f64)> = Vec::new();
        let order = hash_order(&bc.keys, 100000);
        for &k in &order {
            if let Some(mut w) = bc.fps[k].take() {
                let _ = w.flush();
            }
        }
        for &k in &order {
            let t = bc.totals[k];
            let ratio = t as f64 / total_reads as f64;
            rows.push((
                format!("{}\t{}\t{}\n", s(&bc.keys[k]), t, lf(ratio, 6)),
                ratio,
            ));
            if ratio < min_pct {
                let _ = fs::remove_file(format!("{}.{}", prefix, s(&bc.keys[k])));
            }
        }
        rows.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let name = format!("{}.freq.txt", file);
        let Some(mut fw) = create(&name) else {
            eprintln!(
                "!!! Problem opening {} for writing (frequency file)!!!",
                name
            );
            exit(0);
        };
        let _ = writeln!(fw, "Barcode\tTotal Reads(of {})\tFrequency", total_reads);
        eprintln!("\tBarcode\tTotal Reads(of {})\tFrequency", total_reads);
        for (i, (r, _)) in rows.iter().enumerate() {
            let _ = fw.write_all(r.as_bytes());
            if !truseq || i < MAX_FREQ_TO_REPORT {
                eprint!("\t\t{}", r);
            }
        }
        let _ = fw.flush();
    }
}
