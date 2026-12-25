//! Small HOMER helper scripts (resizePosFile.pl, adjustPeakFile.pl,
//! getFocalPeaks.pl, getDistalPeaks.pl, tagDir2bed.pl, addData.pl,
//! mergeData.pl, getTopPeaks.pl, getPos.pl, addDataHeader.pl,
//! getChrLengths.pl, getRandomReads.pl, getPartOfPromoter.pl,
//! getGenesInCategory.pl).
//!
//! Each follows its Perl script line by line: same stdout, files and stderr
//! messages. Differences by design:
//! - getTopPeaks.pl sorts the keys of a hash, so peaks with equal scores come
//!   out in Perl's random hash order; here ties keep input order (the same set
//!   of lines, "tie-equivalent").
//! - getRandomReads.pl samples with rand(), so which reads are kept differs
//!   run to run in both programs (identical when every read is kept).
//! - Temporary files are named from rand() as in HOMER, so their names differ.
//! - Perl's own warnings (uninitialized values, substr outside of string) are
//!   not reproduced.

use crate::annotate::perl_fmt;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::process::{Command, Stdio, exit};

type Out = BufWriter<io::StdoutLock<'static>>;

fn stdout() -> Out {
    BufWriter::new(io::stdout().lock())
}

/// Lines of a file as Perl's `<IN>` gives them: each with its "\n" (the last
/// one may lack it). A file that can't be opened reads as empty.
fn raw_lines(path: &str) -> Vec<String> {
    let Ok(b) = std::fs::read(path) else {
        return Vec::new();
    };
    let s = String::from_utf8_lossy(&b);
    s.split_inclusive('\n').map(|l| l.to_string()).collect()
}

fn chomp(l: &str) -> &str {
    l.strip_suffix('\n').unwrap_or(l)
}

/// chomp; s/\r//g;
fn clean(l: &str) -> String {
    chomp(l).replace('\r', "")
}

/// Lines after chomp and s/\r//g.
fn lines(path: &str) -> Vec<String> {
    raw_lines(path).iter().map(|l| clean(l)).collect()
}

/// Perl's `split /\t/`: trailing empty fields dropped.
fn split_tab(s: &str) -> Vec<&str> {
    split_on(s, '\t')
}

fn split_on(s: &str, c: char) -> Vec<&str> {
    let mut v: Vec<&str> = s.split(c).collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

/// A string used as a number in Perl.
pub fn num(s: &str) -> f64 {
    let t = s.trim_start_matches([' ', '\t', '\n', '\r', '\x0c']);
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let rest = t[i..].to_ascii_lowercase();
    if rest.starts_with("inf") || rest.starts_with("nan") {
        let neg = t.starts_with('-');
        let v = if rest.starts_with("nan") {
            f64::NAN
        } else {
            f64::INFINITY
        };
        return if neg { -v } else { v };
    }
    let ds = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - ds;
    if i < b.len() && b[i] == b'.' {
        let j = i + 1;
        let mut k = j;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        nd += k - j;
        if nd > 0 {
            i = k;
        }
    }
    if nd == 0 {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut k = i + 1;
        if k < b.len() && (b[k] == b'+' || b[k] == b'-') {
            k += 1;
        }
        let e0 = k;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k > e0 {
            i = k;
        }
    }
    t[..i].parse().unwrap_or(0.0)
}

fn f(v: f64) -> String {
    perl_fmt(v)
}

fn get(v: &[&str], i: usize) -> String {
    v.get(i).map(|s| s.to_string()).unwrap_or_default()
}

/// Perl's rand(): one generator per process, seeded from the clock.
struct Rng(u64);
impl Rng {
    fn new() -> Rng {
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(1);
        Rng((t ^ ((std::process::id() as u64) << 32)) | 1)
    }
    fn next(&mut self) -> f64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A temporary file name as HOMER makes them: rand() . $suffix
fn rand_name(rng: &mut Rng, suffix: &str) -> String {
    format!("{}{}", f(rng.next()), suffix)
}

/// The *.tags.tsv files of a tag directory as `ls "$dir/"*.tags.tsv` lists
/// them (byte order, as in the C locale).
fn tag_files(dir: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .map(|e| e.file_name().to_string_lossy().to_string())
                .filter(|n| !n.starts_with('.') && n.ends_with(".tags.tsv"))
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    if names.is_empty() {
        eprintln!(
            "ls: cannot access '{}/*.tags.tsv': No such file or directory",
            dir
        );
    }
    names
        .into_iter()
        .map(|n| format!("{}/{}", dir, n))
        .collect()
}

fn self_exe() -> std::path::PathBuf {
    std::env::current_exe().unwrap_or_else(|_| "homer-rs".into())
}

/// Runs a homer-rs command with stdout sent to a file (stderr passes through),
/// as HOMER's `cmd > file` backticks do.
fn run_to_file(args: &[String], out: &str) {
    let Ok(file) = File::create(out) else {
        return;
    };
    let _ = Command::new(self_exe())
        .args(args)
        .stdout(Stdio::from(file))
        .stderr(Stdio::inherit())
        .status();
}

// ---------------------------------------------------------------- resizePosFile

pub fn resize_pos_file_cmd(args: &[String]) {
    if args.is_empty() {
        eprint!(
            "\n\tresizePosFile.pl <peak/position file> [options]\n\
\n\tOptions:\n\
\t\t2nd argument: # - new size of peaks\n\
\t\t3rd argument: # - adjust peak position\n\
\t\t4th argument: yes - for a header line\n\n"
        );
        return;
    }
    let mut size = args.get(1).cloned().unwrap_or("0".into());
    let mv = args.get(2).map(|s| num(s)).unwrap_or(0.0);
    let header = args.len() > 3;
    let mut relative = false;
    let mut sizev;
    if let Some(s) = size.strip_prefix('+') {
        relative = true;
        size = s.to_string();
        sizev = num(&size);
    } else if let Some(s) = size.strip_prefix('-') {
        relative = true;
        size = s.to_string();
        sizev = -num(&size);
    } else {
        sizev = num(&size);
    }
    if sizev == 0.0 {
        sizev = 0.0;
    }
    let half = sizev / 2.0;
    let mut removed = 0;
    let mut out = stdout();
    for (n, l) in lines(&args[0]).iter().enumerate() {
        if l.starts_with('#') {
            continue;
        }
        if n == 0 && header {
            let _ = writeln!(out, "{}", l);
            continue;
        }
        let line = split_tab(l);
        if line.len() < 5 {
            continue;
        }
        if line[2].is_empty() || !line[2].bytes().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let line: Vec<&str> = line.iter().map(|s| s.trim()).collect();
        let mut center = (num(line[2]) + num(line[3])) / 2.0;
        let og_half = num(line[3]) - center;
        let strand = if line[4] == "-" || line[4] == "1" {
            "-"
        } else {
            "+"
        };
        if strand == "-" {
            center -= mv;
        } else {
            center += mv;
        }
        let mut s = (center - half).floor();
        let mut e = (center + half).floor();
        if relative {
            s = center - og_half - half;
            e = center + og_half + half;
            if e < s {
                removed += 1;
                continue;
            }
        }
        let _ = write!(
            out,
            "{}\t{}\t{}\t{}\t{}",
            line[0],
            line[1],
            f(s),
            f(e),
            strand
        );
        for x in &line[5..] {
            let _ = write!(out, "\t{}", x);
        }
        let _ = writeln!(out);
    }
    let _ = out.flush();
    if removed > 0 {
        eprintln!(
            " {} peaks removed because there size was less than 0",
            removed
        );
    }
}

// ---------------------------------------------------------------- adjustPeakFile

fn adjust_usage() -> ! {
    eprint!(
        "\n\tadjustPeakFile.pl <peak/position file> [options]\n\
\n\tOptions:\n\
\t\t-size <#> (resize peak [around center] to this size, supports -size <#,#>)\n\
\t\t\t!!! warning: size is inclusive - i.e. 100 will be [-50,50] so 101 in length\n\
\t\t-rsize <#> (resize peak by this relative size, supports -size <#,#>)\n\
\t\t-move <#> (move peak [relative to strand], default: 0)\n\
\t\t-5p (recenter peak on 5' end of region)\n\
\t\t-3p (recenter peak on 3' end of region)\n\
\t\t-ends (get both 5' and 3' ends - 3' ends will be flipped)\n\
\t\t-flipStrand (change strand of peak)\n\
\t\t-min <#> (remove peaks smaller than #)\n\
\t\t-max <#> (remove peaks larger than #)\n\n"
    );
    exit(0);
}

/// checkPeakFile.pl: statistics on stderr only.
fn check_peak_file(path: &str) {
    let (mut total, mut redun, mut short, mut bad_num, mut bad_dir) = (0, 0, 0, 0, 0);
    let mut seen: HashSet<String> = HashSet::new();
    let coord = |s: &str| {
        !s.is_empty()
            && s.bytes()
                .all(|c| c.is_ascii_digit() || c == b'-' || c == b'.')
    };
    for l in lines(path) {
        if l.starts_with('#') {
            continue;
        }
        let line = split_tab(&l);
        total += 1;
        let id = get(&line, 0);
        if !seen.insert(id) {
            redun += 1;
        }
        if line.len() < 5 {
            short += 1;
            continue;
        }
        if !coord(line[2]) || !coord(line[3]) {
            bad_num += 1;
        }
        if !line[4].contains(['+', '-', '0', '1']) {
            bad_dir += 1;
        }
    }
    eprint!(
        "\n\tPeak File Statistics:\n\
\t\tTotal Peaks: {}\n\
\t\tRedundant Peak IDs: {}\n\
\t\tPeaks lacking information: {} (need at least 5 columns per peak)\n\
\t\tPeaks with misformatted coordinates: {} (should be integer)\n\
\t\tPeaks with misformatted strand: {} (should be either +/- or 0/1)\n\n",
        total, redun, short, bad_num, bad_dir
    );
    if total < 2 {
        eprint!(
            "\tOnly {} peaks found! If many more expected, maybe the file format is for Macs only\n\
\tTry running the command: changeNewLine.pl \"{}\"\n\n",
            total, path
        );
        return;
    }
    if redun > 0 {
        eprint!(
            "\tRedunant Peaks found: Remove or rename these or some programs may have trouble...\n\n"
        );
    } else {
        eprint!("\tPeak file looks good!\n\n");
    }
}

/// cleanUpPeakFile.pl: unique peak IDs.
fn clean_up_peak_file(path: &str, out: &str) {
    let Ok(file) = File::create(out) else {
        return;
    };
    let mut w = BufWriter::new(file);
    let mut ids: HashSet<String> = HashSet::new();
    let mut counts: HashMap<String, usize> = HashMap::new();
    let (mut dups, mut total) = (0, 0);
    for l in lines(path) {
        let line = split_tab(&l);
        let id = get(&line, 0);
        let mut nid = id.clone();
        if ids.contains(&id) {
            nid = format!("{}-Dup{}", id, counts.get(&id).copied().unwrap_or(0));
            dups += 1;
        }
        ids.insert(nid.clone());
        *counts.entry(id).or_insert(0) += 1;
        let _ = write!(w, "{}", nid);
        for x in line.iter().skip(1) {
            let _ = write!(w, "\t{}", x);
        }
        let _ = writeln!(w);
        total += 1;
    }
    let _ = w.flush();
    if dups > 0 {
        eprintln!("\t{} duplicate peak IDs out of {} total peaks", dups, total);
    }
}

pub fn adjust_peak_file_cmd(args: &[String]) {
    if args.is_empty() {
        adjust_usage();
    }
    let peak_file = args[0].clone();
    let mut size: Option<f64> = None; // None = 'given'
    let mut half = 0.0;
    let mut mv = 0.0;
    let (mut r_start, mut r_end) = (0.0, 0.0);
    let (mut header, mut flip, mut ends, mut p5, mut p3) = (false, false, false, false, false);
    let (mut min_size, mut max_size) = (-1.0, -1.0);
    let mut max_str = String::new();
    let mut min_str = String::new();
    let mut i = 1;
    let arg = |i: usize| args.get(i).cloned().unwrap_or_default();
    while i < args.len() {
        match args[i].as_str() {
            "-size" => {
                i += 1;
                let s = arg(i);
                if s == "given" {
                    size = None;
                    eprintln!("\tUsing actual sizes of regions");
                } else if s.contains(',') {
                    let a = split_on(&s, ',');
                    let (ss, se) = (get(&a, 0), get(&a, 1));
                    if num(&se) < num(&ss) {
                        eprintln!(
                            "!!! Size end must be less than the size start range in -size {},{}",
                            ss, se
                        );
                        exit(0);
                    }
                    mv = ((num(&ss) + num(&se)) / 2.0).floor();
                    let sz = (num(&se) - num(&ss)) + 1.0;
                    size = Some(sz);
                    half = ((sz - 1.0) / 2.0).floor();
                } else {
                    let sz = num(&s) + 1.0;
                    size = Some(sz);
                    half = ((sz - 1.0) / 2.0).floor();
                }
            }
            "-rsize" => {
                i += 1;
                let s = arg(i);
                if s == "given" {
                    eprintln!("\tUsing actual sizes of regions");
                } else if s.contains(',') {
                    let a = split_on(&s, ',');
                    r_start = num(&get(&a, 0));
                    r_end = num(&get(&a, 1));
                } else {
                    r_start = -num(&s) / 2.0;
                    r_end = num(&s) / 2.0;
                }
            }
            "-move" => {
                i += 1;
                mv = num(&arg(i));
            }
            "-flipStrand" => flip = true,
            "-ends" => ends = true,
            "-5p" => p5 = true,
            "-keepHeader" => header = true,
            "-min" => {
                i += 1;
                min_str = arg(i);
                min_size = num(&min_str);
            }
            "-max" => {
                i += 1;
                max_str = arg(i);
                max_size = num(&max_str);
            }
            "-3p" => p3 = true,
            s => {
                eprintln!("!!! \"{}\" not recognized!", s);
                adjust_usage();
            }
        }
        i += 1;
    }

    let mut rng = Rng::new();
    let r = f(rng.next());
    let clean_file = format!("{}.tmp", r);
    let tmp_file = format!("{}.2.tmp", r);
    run_to_file(
        &[
            "bed2pos.pl".into(),
            peak_file,
            "-check".into(),
            "-unique".into(),
        ],
        &tmp_file,
    );
    check_peak_file(&tmp_file);
    clean_up_peak_file(&tmp_file, &clean_file);

    let (mut removed, mut too_small, mut too_large) = (0, 0, 0);
    let mut out = stdout();
    let minus = |s: &str| s == "-" || s == "1";
    let print_peak = |out: &mut Out, id: &str, line: &[&str], s: f64, e: f64, strand: &str| {
        let _ = write!(out, "{}\t{}\t{}\t{}\t{}", id, line[1], f(s), f(e), strand);
        for x in &line[5..] {
            let _ = write!(out, "\t{}", x);
        }
        let _ = writeln!(out);
    };
    for (n, l) in lines(&clean_file).iter().enumerate() {
        if n == 0 && header {
            let _ = writeln!(out, "{}", l);
            continue;
        }
        if l.starts_with('#') {
            continue;
        }
        let line = split_tab(l);
        if line.len() < 5 {
            continue;
        }
        if line[2].is_empty() || !line[2].bytes().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let line: Vec<&str> = line.iter().map(|s| s.trim()).collect();
        let mut s = num(line[2]);
        let mut e = num(line[3]);
        let mut strand = line[4].to_string();
        if strand == "0" {
            strand = "+".into();
        } else if strand == "1" {
            strand = "-".into();
        }
        let peak_size = (e - s).abs();
        if min_size > -1.0 && peak_size < min_size {
            too_small += 1;
            continue;
        }
        if max_size > -1.0 && peak_size > max_size {
            too_large += 1;
            continue;
        }
        if p5 {
            let len = ((e - s) / 2.0).floor();
            let p = if minus(&strand) { e } else { s };
            s = p - len;
            e = p + len;
        }
        if p3 {
            let len = ((e - s) / 2.0).floor();
            let p = if minus(&strand) { s } else { e };
            s = p - len;
            e = p + len;
        }
        if minus(&strand) {
            s -= mv;
            e -= mv;
        } else {
            s += mv;
            e += mv;
        }
        let fp = (s + e) / 2.0;
        let mut center = fp.floor();
        if minus(&strand) && (fp - center).abs() > 0.25 {
            center += 1.0;
        }
        if let Some(sz) = size {
            s = center - half;
            e = s + sz - 1.0;
            if minus(&strand) {
                e = center + half;
                s = e - sz + 1.0;
            }
        }
        if strand == "+" || strand == "0" {
            s += r_start;
            e += r_end;
        } else if minus(&strand) {
            s -= r_end;
            e -= r_start;
        }
        if e < s {
            removed += 1;
            continue;
        }
        if flip {
            strand = if strand == "0" || strand == "+" {
                "-".into()
            } else {
                "+".into()
            };
        }
        if ends {
            let len = ((e - s) / 2.0).floor();
            let p = if minus(&strand) { e } else { s };
            print_peak(
                &mut out,
                &format!("{}-5p", line[0]),
                &line,
                p - len,
                p + len,
                &strand,
            );
            let p = if minus(&strand) { s } else { e };
            let st = if strand == "0" || strand == "+" {
                "-"
            } else {
                "+"
            };
            print_peak(
                &mut out,
                &format!("{}-3p", line[0]),
                &line,
                p - len,
                p + len,
                st,
            );
            continue;
        }
        print_peak(&mut out, line[0], &line, s, e, &strand);
    }
    let _ = out.flush();
    if removed > 0 {
        eprintln!(
            " {} peaks removed because there size was less than 0",
            removed
        );
    }
    if too_large > 0 {
        eprintln!(
            "\t{} peaks were removed because they were more than {}",
            too_large, max_str
        );
    }
    if too_small > 0 {
        eprintln!(
            "\t{} peaks were removed because they were less than {}",
            too_small, min_str
        );
    }
    let _ = std::fs::remove_file(&tmp_file);
    let _ = std::fs::remove_file(&clean_file);
}

// ---------------------------------------------------------------- getFocalPeaks

pub fn get_focal_peaks_cmd(args: &[String]) {
    let usage = || -> ! {
        eprint!(
            "\n\tUsage: getFocalPeaks.pl <peaks.centered.txt> [options]\n\
\n\tOptions:\n\
\t\t-min <#> (minimum focus ratio threshold, default: 0.75)\n\
\t\t-max <#> (maximum focus ratio threshold, default: none)\n\n"
        );
        exit(0);
    };
    if args.is_empty() {
        usage();
    }
    let (mut min_t, mut max_t) = (0.75, 1e20);
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "-min" => {
                i += 1;
                min_t = num(&get_s(args, i));
            }
            "-max" => {
                i += 1;
                max_t = num(&get_s(args, i));
            }
            _ => usage(),
        }
        i += 1;
    }
    let (mut total, mut good) = (0usize, 0usize);
    let mut out = stdout();
    for (n, raw) in raw_lines(&args[0]).iter().enumerate() {
        if raw.starts_with('#') {
            continue;
        }
        if n < 1 {
            let _ = out.write_all(raw.as_bytes());
            continue;
        }
        let og = clean(raw);
        let line = split_tab(&og);
        if line.len() < 7 {
            continue;
        }
        total += 1;
        let v = num(line[6]);
        if v <= min_t || v >= max_t {
            continue;
        }
        let _ = writeln!(out, "{}", og);
        good += 1;
    }
    let _ = out.flush();
    let pct = format!("{:.2}", 100.0 * good as f64 / total as f64);
    eprint!("\n\tGood: {}/{} ({}%)\n\n", good, total, pct);
}

fn get_s(args: &[String], i: usize) -> String {
    args.get(i).cloned().unwrap_or_default()
}

// ---------------------------------------------------------------- getDistalPeaks

/// parseGTF.pl <gtf> tts [-gtf] [-gid]: TTS regions (+/- 2000 bp) of each
/// transcript's exons, written to `out`.
fn parse_gtf_tts(gtf: &str, gid_flag: bool, out: &str) {
    eprint!("\tFeatures that will be considered:\n\t\texon\n\n");
    struct Row {
        g: String,
        t: String,
        c: String,
        s: f64,
        e: f64,
        score: String,
        d: String,
    }
    let mut rows: Vec<Row> = Vec::new();
    let mut gid_map: HashMap<String, String> = HashMap::new();
    for l in lines(gtf) {
        if l.starts_with('#') || l.starts_with("track") || l.starts_with("browser") {
            continue;
        }
        let line = split_tab(&l);
        if line.len() < 9 {
            continue;
        }
        let mut strand = line[6].to_string();
        if strand == "." {
            strand = "+".into();
        }
        if line[2] != "exon" {
            continue;
        }
        let (mut gid, mut tid, mut ty) = (String::new(), String::new(), String::new());
        for a in line[8].split(';') {
            let a = a.trim_start();
            let pair = split_on(a, ' ');
            if pair.len() < 2 {
                continue;
            }
            let v = pair[1].replace('"', "");
            match pair[0] {
                "gene_id" => gid = v,
                "transcript_id" => tid = v,
                "gene_type" | "gene_biotype" => ty = v,
                "transcript_type" | "transcript_biotype" if ty.is_empty() => ty = v,
                _ => {}
            }
        }
        if !gid.is_empty() && tid.is_empty() {
            tid = gid.clone();
        }
        if gid.is_empty() && !tid.is_empty() {
            gid = tid.clone();
        }
        gid_map.insert(tid.clone(), gid.clone());
        rows.push(Row {
            g: gid,
            t: tid,
            c: line[0].to_string(),
            s: num(line[3]),
            e: num(line[4]),
            score: line[5].to_string(),
            d: strand,
        });
    }
    eprintln!(
        "\t{} lines contained useful feature information",
        rows.len()
    );
    if rows.len() < 1000 {
        eprintln!(
            "\tThis seem very low - consider specifying specific features (i.e. 'exon', 'transcript', etc.) or use \"-keepAll\""
        );
    }
    rows.sort_by(|a, b| {
        a.c.cmp(&b.c)
            .then(a.g.cmp(&b.g))
            .then(a.t.cmp(&b.t))
            .then(a.s.partial_cmp(&b.s).unwrap_or(std::cmp::Ordering::Equal))
            .then(a.e.partial_cmp(&b.e).unwrap_or(std::cmp::Ordering::Equal))
    });
    struct G {
        c: String,
        d: String,
        v: String,
        s: f64,
        e: f64,
    }
    let mut genes: HashMap<String, G> = HashMap::new();
    let mut gnames: HashMap<String, usize> = HashMap::new();
    let mut cur = String::new();
    for r in &rows {
        let id = &r.t;
        if let Some(g) = genes.get(id) {
            if g.c == r.c && g.d != r.d {
                continue;
            }
        }
        if &cur != id {
            if let Some(old) = genes.remove(id) {
                let n = gnames.entry(id.clone()).or_insert(0);
                *n += 1;
                genes.insert(format!("{}-HOMER{}", id, n), old);
            } else {
                gnames.insert(id.clone(), 1);
            }
            genes.insert(
                id.clone(),
                G {
                    c: r.c.clone(),
                    d: r.d.clone(),
                    v: r.score.clone(),
                    s: r.s,
                    e: r.e,
                },
            );
        }
        let g = genes.get_mut(id).unwrap();
        if g.s > r.s {
            g.s = r.s;
        }
        if g.e < r.e {
            g.e = r.e;
        }
        cur = id.clone();
    }
    let mut keys: Vec<&String> = genes.keys().collect();
    keys.sort();
    let Ok(file) = File::create(out) else {
        return;
    };
    let mut w = BufWriter::new(file);
    for k in keys {
        let g = &genes[k];
        let tts = if g.d == "+" { g.e } else { g.s };
        let pid = if gid_flag {
            gid_map.get(k).cloned().unwrap_or_default()
        } else {
            k.clone()
        };
        let _ = writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}",
            pid,
            g.c,
            f(tts - 2000.0),
            f(tts + 2000.0),
            g.d,
            g.v
        );
    }
    let _ = w.flush();
}

pub fn get_distal_peaks_cmd(args: &[String]) {
    let mut distance = "3000".to_string();
    let min_tts = 10000.0;
    let usage = |d: &str| -> ! {
        eprint!(
            "\n\tUsage: ./getDistalPeaks.txt <peakfile> <genome> [options]\n\
\tOptions:\n\
\t\t-d <#> (Absolute Distance from TSS to keep, default: {})\n\
\t\t-prox (keep proximal peaks intead of distal peaks)\n\
\t\t-intergenic (keep only intergenic, distal peaks)\n\
\t\t-intragenic (keep only intragenic, distal peaks)\n\
\t\t-noTTS (Exclude peaks within 10000 bp of the Transcription termination site)\n\
\t\t-gtf <GTF file> (custom gene annotation file, -gff/-gff3 can work, but GTF is better)\n\
\t\t\t-gid (parse GTF file by gene_id instead of transcript_id)\n\
\t\t-p <peak/BED file> (regions centered on TSS to use to define proximal/distal peaks)\n\
\t\t-targets (output target genes instead of peaks)\n\n",
            d
        );
        exit(0);
    };
    if args.len() < 2 {
        usage(&distance);
    }
    let peak_file = args[0].clone();
    let genome = args[1].clone();
    let (mut prox, mut intergenic, mut intragenic, mut targets) = (false, false, false, false);
    let mut ann_flag = true;
    let mut tts_file: Option<String> = None;
    let mut gtf_file: Option<String> = None;
    let mut gtf_flag: Option<&str> = None;
    let mut gid = false;
    let mut tss_file: Option<String> = None;
    // HOMER's $homeDir ends in "/./", so its "$homeDir/data" reads ".//data"
    let home = "/home/user/reference/homer/./";
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "-prox" => prox = true,
            "-gff" | "-gff3" | "-gtf" => {
                gtf_flag = Some(match args[i].as_str() {
                    "-gff" => "-gff",
                    "-gff3" => "-gff3",
                    _ => "-gtf",
                });
                i += 1;
                gtf_file = Some(get_s(args, i));
            }
            "-p" => {
                i += 1;
                tss_file = Some(get_s(args, i));
            }
            "-gid" => gid = true,
            "-d" => {
                i += 1;
                distance = get_s(args, i);
            }
            "-intergenic" => {
                intergenic = true;
                ann_flag = false;
            }
            "-intragenic" => {
                intragenic = true;
                ann_flag = false;
            }
            "-noTTS" => tts_file = Some(format!("{}/data/genomes/{}/{}.tts", home, genome, genome)),
            "-targets" => targets = true,
            _ => usage(&distance),
        }
        i += 1;
    }
    eprintln!("\tDistal peaks defined as >{} from TSS", distance);
    let dist = num(&distance);
    let mut rng = Rng::new();
    let tmp = rand_name(&mut rng, ".tmp");
    let tmp2 = rand_name(&mut rng, ".2.tmp");
    if tts_file.is_some() {
        if let Some(g) = &gtf_file {
            // as HOMER, the parsed TTS file is left behind
            parse_gtf_tts(g, gid, &tmp2);
            tts_file = Some(tmp2.clone());
        }
    }
    let mut a: Vec<String> = vec!["annotatePeaks.pl".into(), peak_file, genome];
    if let Some(t) = &tss_file {
        a.push("-cTSS".into());
        a.push(t.clone());
    }
    if let Some(fl) = gtf_flag {
        a.push(fl.into());
    }
    if let Some(g) = &gtf_file {
        a.push(g.clone());
    }
    if gid {
        a.push("-gid".into());
    }
    if ann_flag {
        a.push("-noann".into());
    }
    if let Some(t) = &tts_file {
        a.push("-pdist".into());
        a.push("-p".into());
        a.push(t.clone());
    }
    run_to_file(&a, &tmp);
    let (mut total, mut good) = (0usize, 0usize);
    let mut out = stdout();
    let print6 = |out: &mut Out, line: &[&str]| {
        let _ = write!(out, "{}", get(line, 0));
        for i in 1..6 {
            let _ = write!(out, "\t{}", get(line, i));
        }
        let _ = writeln!(out);
    };
    for (c, raw) in raw_lines(&tmp).iter().enumerate() {
        let l = chomp(raw);
        let line = split_tab(l);
        if c == 0 {
            if !targets {
                print6(&mut out, &line);
            }
            continue;
        }
        total += 1;
        let d9 = get(&line, 9);
        if d9 == "NA" {
            continue;
        }
        let d = num(&d9).abs();
        if prox {
            if d >= dist {
                continue;
            }
        } else if d <= dist {
            continue;
        }
        let ann = get(&line, 7);
        if intergenic && ann != "Intergenic" {
            continue;
        }
        if intragenic && (ann == "Intergenic" || ann.starts_with("promoter")) {
            continue;
        }
        if tts_file.is_some() && line.len() > 19 && num(line[19]) < min_tts {
            continue;
        }
        if targets {
            let _ = writeln!(out, "{}", get(&line, 10));
        } else {
            print6(&mut out, &line);
        }
        good += 1;
    }
    let _ = out.flush();
    let _ = std::fs::remove_file(&tmp);
    let rate = format!("{:.4}", good as f64 / total as f64);
    let irate = 1.0 - num(&rate);
    eprintln!(
        "\tKept {} of {} ({}% / {}%)",
        good,
        total,
        f(num(&rate) * 100.0),
        f(irate * 100.0)
    );
}

// ---------------------------------------------------------------- tagDir2bed

pub fn tag_dir2bed_cmd(args: &[String]) {
    let usage = || -> ! {
        eprint!(
            "\n\tUsage: tagDir2bed.pl <tag directory> [options]\n\
\n\tOptions:\n\
\t\t-len <#> (read length to report, default: given sizes in tags.tsv file)\n\
\t\t-separate (report separate BED reads if there are multiple reads per position)\n\n"
        );
        exit(0);
    };
    if args.is_empty() {
        usage();
    }
    let mut set_len = -1.0;
    let mut sep = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "-len" => {
                i += 1;
                let s = get_s(args, i);
                set_len = num(&s);
                eprintln!("\tSetting read lengths to {}", s);
            }
            "-separate" => {
                sep = true;
                eprintln!(
                    "\tWill output separate reads if more than one tag is found per position"
                );
            }
            s => {
                eprintln!("What is {}??", s);
                usage();
            }
        }
        i += 1;
    }
    let mut count = 1usize;
    let mut out = stdout();
    for file in tag_files(&args[0]) {
        for l in lines(&file) {
            let line = split_tab(&l);
            let mut name = get(&line, 0);
            let chr = get(&line, 1);
            let pos = num(&get(&line, 2));
            let dir = num(&get(&line, 3));
            let vs = get(&line, 4);
            let vn = num(&vs);
            let mut len = 1.0;
            if line.len() > 5 && num(line[5]) > -1.0 {
                len = num(line[5]);
            }
            if set_len > -1.0 {
                len = set_len;
            }
            let v = if vn == vn.floor() { f(vn.floor()) } else { vs };
            let (start, d) = if dir == 1.0 {
                (pos - len, "-")
            } else {
                (pos - 1.0, "+")
            };
            let end = start + len;
            if name.is_empty() {
                name = format!("Tag{}", count);
                count += 1;
            }
            let (s, e) = (f(start), f(end));
            if sep {
                let mut j = 0.0;
                while j < vn {
                    let _ = writeln!(out, "{}\t{}\t{}\t{}-{}\t1\t{}", chr, s, e, name, j, d);
                    j += 1.0;
                }
            } else {
                let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}", chr, s, e, name, v, d);
            }
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- addData

pub fn add_data_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!("<file> <data file to add> [place holder value | '']");
        return;
    }
    let null = args.get(2).cloned().unwrap_or_default();
    let mut data: HashMap<String, Vec<String>> = HashMap::new();
    let mut total_col = 0;
    for l in lines(&args[1]) {
        let line = split_tab(&l);
        total_col = total_col.max(line.len());
        let name = get(&line, 0);
        data.insert(name, line.iter().skip(1).map(|s| s.to_string()).collect());
    }
    let mut out = stdout();
    for l in lines(&args[0]) {
        let line = split_tab(&l);
        let name = get(&line, 0);
        let _ = write!(out, "{}", name);
        for x in line.iter().skip(1) {
            let _ = write!(out, "\t{}", x);
        }
        let j = match data.get(&name) {
            Some(d) => {
                for x in d {
                    let _ = write!(out, "\t{}", x);
                }
                d.len()
            }
            None => 0,
        };
        for _ in j..total_col {
            let _ = write!(out, "\t{}", null);
        }
        let _ = writeln!(out);
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- addDataHeader

pub fn add_data_header_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!("<file> <data file to add> [place holder | '']");
        return;
    }
    let ph = args.get(2).cloned().unwrap_or_default();
    let mut head: Vec<String> = Vec::new();
    let mut data: HashMap<String, Vec<String>> = HashMap::new();
    for (n, l) in lines(&args[1]).iter().enumerate() {
        let line = split_tab(l);
        if n == 0 {
            head = line.iter().skip(1).map(|s| s.to_string()).collect();
            continue;
        }
        data.insert(
            get(&line, 0),
            line.iter().skip(1).map(|s| s.to_string()).collect(),
        );
    }
    let mut out = stdout();
    let mut num_before = 0;
    for (n, l) in lines(&args[0]).iter().enumerate() {
        let line = split_tab(l);
        if n == 0 {
            let _ = write!(out, "{}", get(&line, 0));
            num_before = line.len();
            for x in line.iter().skip(1) {
                let _ = write!(out, "\t{}", x);
            }
            for h in &head {
                let _ = write!(out, "\t{}", h);
            }
            let _ = writeln!(out);
            continue;
        }
        let name = get(&line, 0);
        let _ = write!(out, "{}", name);
        for x in line.iter().skip(1) {
            let _ = write!(out, "\t{}", x);
        }
        for _ in line.len()..num_before {
            let _ = write!(out, "\t{}", ph);
        }
        match data.get(&name) {
            Some(d) => {
                for x in d {
                    let _ = write!(out, "\t{}", x);
                }
            }
            None => {
                for _ in &head {
                    let _ = write!(out, "\t{}", ph);
                }
            }
        }
        let _ = writeln!(out);
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- mergeData

/// Perl's s/\.\d+?$//: strip a final ".digits".
fn strip_acc(s: &str) -> Option<String> {
    let t = s.trim_end_matches(|c: char| c.is_ascii_digit());
    if t.len() < s.len() && t.ends_with('.') {
        Some(t[..t.len() - 1].to_string())
    } else {
        None
    }
}

pub fn merge_data_cmd(args: &[String]) {
    if args.len() < 2 {
        eprint!(
            "\n\tUsage: mergeData.pl <file1> <file2> [# lines of HEADER] [-accVer]\n\
\n\tMust supply to file names on the command line: i.e. 'perl mergeData.pl file1 file2'\n\
\tThis program adds the contents the the 2nd file to that of the 1st\n\
\tAppend -accVer to ignore \".#\" at the end of identifiers\n\n"
        );
        return;
    }
    let header = args.get(2).map(|s| num(s)).unwrap_or(0.0);
    let acc = args.get(3).is_some_and(|s| s == "-accVer");
    if std::fs::metadata(&args[1]).is_err() || File::open(&args[1]).is_err() {
        eprintln!("Could not open {}", args[1]);
        exit(2);
    }
    let mut d2: HashMap<String, Vec<String>> = HashMap::new();
    let mut d2acc: HashMap<String, Vec<String>> = HashMap::new();
    let mut heads: Vec<String> = Vec::new();
    for (n, l) in lines(&args[1]).iter().enumerate() {
        let line = split_tab(l);
        if (n + 1) as f64 <= header {
            let mut h = String::new();
            for x in line.iter().skip(1) {
                h.push('\t');
                h.push_str(x);
            }
            heads.push(h);
            continue;
        }
        let id = get(&line, 0);
        let rest: Vec<String> = line.iter().skip(1).map(|s| s.to_string()).collect();
        if acc {
            let a = strip_acc(&id).unwrap_or_else(|| id.clone());
            d2acc.insert(a, rest.clone());
        }
        d2.insert(id, rest);
    }
    if File::open(&args[0]).is_err() {
        eprintln!("Could not open {}", args[0]);
        exit(2);
    }
    let mut out = stdout();
    for (n, l) in lines(&args[0]).iter().enumerate() {
        if (n + 1) as f64 <= header {
            let h = heads.get(n).map(|s| s.as_str()).unwrap_or("");
            let _ = writeln!(out, "{}{}", l, h);
            continue;
        }
        let line = split_tab(l);
        if line.is_empty() {
            continue;
        }
        let id = line[0];
        let mut found = d2.get(id);
        if found.is_none() && acc {
            // HOMER's `my $idAcc = s/\.\d+?$//;` keeps the match count
            let id_acc = if strip_acc(l).is_some() { "1" } else { "" };
            found = d2acc
                .get(id)
                .or_else(|| d2.get(id_acc))
                .or_else(|| d2acc.get(id_acc));
        }
        if let Some(f2) = found {
            let _ = write!(out, "{}", id);
            for x in &line[1..] {
                let _ = write!(out, "\t{}", x);
            }
            for x in f2 {
                let _ = write!(out, "\t{}", x);
            }
            let _ = writeln!(out);
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getTopPeaks

pub fn get_top_peaks_cmd(args: &[String]) {
    if args.len() < 2 {
        eprint!(
            "<peak file> <# of peaks> [# header]\n\
outputs to stdout - uses 6th column to find best peaks\n"
        );
        return;
    }
    let header = args.get(2).map(|s| num(s)).unwrap_or(0.0);
    let nmax = num(&args[1]);
    let mut out = stdout();
    let mut order: Vec<String> = Vec::new();
    let mut peaks: HashMap<String, (f64, String)> = HashMap::new();
    let score_re = |s: &str| {
        let t = s.trim_start_matches('-');
        !t.is_empty()
            && t.bytes()
                .all(|c| c.is_ascii_digit() || b".e+-".contains(&c))
    };
    for (n, l) in lines(&args[0]).iter().enumerate() {
        if (n + 1) as f64 <= header {
            let _ = writeln!(out, "{}", l);
            continue;
        }
        let line = split_tab(l);
        if line.first().is_some_and(|s| s.starts_with('#')) {
            continue;
        }
        if line.len() < 6 || !score_re(line[5]) {
            continue;
        }
        if !peaks.contains_key(line[0]) {
            order.push(line[0].to_string());
        }
        peaks.insert(line[0].to_string(), (num(line[5]), l.clone()));
    }
    // Perl sorts hash keys: ties come out in hash order; here input order
    order.sort_by(|a, b| {
        peaks[b]
            .0
            .partial_cmp(&peaks[a].0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    for (i, k) in order.iter().enumerate() {
        if i as f64 >= nmax {
            break;
        }
        let _ = writeln!(out, "{}", peaks[k].1);
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getPos

pub fn get_pos_cmd(args: &[String]) {
    if args.is_empty() {
        eprintln!("<group file> [1=get negatives]");
        return;
    }
    let neg = args.get(1).is_some_and(|s| num(s) == 1.0);
    let want = if neg { "0" } else { "1" };
    let mut out = stdout();
    for raw in raw_lines(&args[0]) {
        let l = clean(&raw);
        let line = split_tab(&l);
        if line.len() < 2 {
            continue;
        }
        if line[1] == want {
            let _ = out.write_all(raw.as_bytes());
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getChrLengths

pub fn get_chr_lengths_cmd(args: &[String]) {
    if args.is_empty() {
        eprint!(
            "\n\tusage: getChrLengths.pl <fasta file> [fasta file2] ...\n\
\tReturns the lengths of each sequence in the fasta files\n\n"
        );
        return;
    }
    let mut out = stdout();
    let _ = writeln!(out, "Chromosome\tLength(bp)");
    for path in args {
        let Ok(file) = File::open(path) else {
            continue;
        };
        let mut r = io::BufReader::with_capacity(1 << 20, file);
        let mut buf = Vec::new();
        let mut name: Vec<u8> = Vec::new();
        let mut len = 0usize;
        loop {
            buf.clear();
            match io::BufRead::read_until(&mut r, b'\n', &mut buf) {
                Ok(0) | Err(_) => break,
                _ => {}
            }
            if buf.last() == Some(&b'\n') {
                buf.pop();
            }
            if buf.first() == Some(&b'>') {
                if !name.is_empty() {
                    let _ = out.write_all(&name);
                    let _ = writeln!(out, "\t{}", len);
                }
                let h: Vec<u8> = buf[1..].iter().copied().filter(|&c| c != b'\r').collect();
                let end = h
                    .iter()
                    .position(|c| matches!(c, b' ' | b'\t' | b'\n' | b'\x0c' | b'\r' | b'\x0b'))
                    .unwrap_or(h.len());
                name = h[..end].to_vec();
                len = 0;
                continue;
            }
            len += buf.iter().filter(|&&c| c != b'\r').count();
        }
        if !name.is_empty() {
            let _ = out.write_all(&name);
            let _ = writeln!(out, "\t{}", len);
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getRandomReads

pub fn get_random_reads_cmd(args: &[String]) {
    if args.len() < 2 {
        eprint!(
            "\n\tUsage: getRandomReads.pl <tag directory> <# of reads>\n\
\tThis program will send new tag file to stdout.\n\
\tMake new directory with -t option\n\n"
        );
        return;
    }
    let dir = &args[0];
    let count = num(&args[1]);
    let mut total = String::new();
    let mut pe = false;
    for l in lines(&format!("{}/tagInfo.txt", dir)) {
        let line = split_tab(&l);
        let f0 = get(&line, 0);
        if f0.starts_with("genome") {
            total = get(&line, 2);
        }
        if f0 == "pairedEnd=true" {
            pe = true;
        }
    }
    let tot = num(&total);
    eprintln!("\tTotal Reads in {}: {}", dir, total);
    if count > tot {
        eprintln!("\tHold on bro: {} > {}", args[1], total);
        eprintln!("\tTry requesting less reads...");
        return;
    }
    if pe {
        eprintln!("\tSampling from a Paired-end directory...");
    }
    if tot < 1.0 {
        eprintln!("\ttotalReads = {}!! Something is probably wrong...", total);
        return;
    }
    let ratio = count / tot;
    let mut rng = Rng::new();
    let _ = rng.next();
    let mut out = stdout();
    for file in tag_files(dir) {
        eprintln!("\t\t{}", file);
        for raw in raw_lines(&file) {
            let l = chomp(&raw);
            let line = split_tab(l);
            let v = num(&get(&line, 4));
            if pe {
                let (a, b) = (get(&line, 1), get(&line, 6));
                if a < b {
                    continue;
                }
                if a == b && num(&get(&line, 2)) < num(&get(&line, 7)) {
                    continue;
                }
            }
            let mut j = 0.0;
            while j < v {
                j += 1.0;
                if rng.next() >= ratio {
                    continue;
                }
                let g = |i: usize| get(&line, i);
                if pe {
                    let _ = writeln!(
                        out,
                        "\t{}\t{}\t{}\t1\t{}\t{}\t{}\t{}\t{}",
                        g(1),
                        g(2),
                        g(3),
                        g(5),
                        g(6),
                        g(7),
                        g(8),
                        g(9)
                    );
                    let _ = writeln!(
                        out,
                        "\t{}\t{}\t{}\t1\t{}\t{}\t{}\t{}\t{}",
                        g(6),
                        g(7),
                        g(8),
                        g(9),
                        g(1),
                        g(2),
                        g(3),
                        g(5)
                    );
                } else {
                    let _ = write!(out, "\t{}\t{}\t{}\t1", g(1), g(2), g(3));
                    for x in line.iter().skip(5) {
                        let _ = write!(out, "\t{}", x);
                    }
                    let _ = writeln!(out);
                }
            }
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getPartOfPromoter

/// Perl's substr($s, $off, $len); None when outside of the string.
fn perl_substr(s: &str, off: i64, len: i64) -> Option<&str> {
    let n = s.len() as i64;
    let mut start = if off < 0 { n + off } else { off };
    let end = if len < 0 { n + len } else { start + len };
    if start > n || (start < 0 && end < 0) {
        return None;
    }
    start = start.max(0);
    let end = end.min(n).max(start);
    s.get(start as usize..end as usize)
}

pub fn get_part_of_promoter_cmd(args: &[String]) {
    if args.len() < 3 {
        eprintln!("<promoter file> <start> <end> <ref | -2000>");
        return;
    }
    let r = args.get(3).map(|s| num(s)).unwrap_or(-2000.0);
    if File::open(&args[0]).is_err() {
        eprintln!("Could not open sequence file {}", args[0]);
        exit(2);
    }
    let (a, b) = (num(&args[1]), num(&args[2]));
    let off = (a - r) as i64;
    let len = (b - a) as i64;
    let mut out = stdout();
    for raw in raw_lines(&args[0]) {
        let l = chomp(&raw);
        let line = split_tab(l);
        let seq = get(&line, 1);
        let s = perl_substr(&seq, off, len).unwrap_or("");
        let _ = writeln!(out, "{}\t{}", get(&line, 0), s);
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- getGenesInCategory

pub fn get_genes_in_category_cmd(args: &[String]) {
    if args.len() < 2 {
        eprintln!("<ontology.genes> <GO ID>");
        return;
    }
    let term = &args[1];
    let mut found = false;
    let mut out = stdout();
    for l in lines(&args[0]) {
        let line = split_tab(&l);
        if &get(&line, 0) != term && &get(&line, 1) != term {
            continue;
        }
        found = true;
        let ids = split_on(line.get(2).copied().unwrap_or(""), ',');
        let ids = if line.get(2).is_some_and(|s| s.is_empty()) {
            Vec::new()
        } else {
            ids
        };
        for id in &ids {
            let _ = writeln!(out, "{}", id);
        }
        let _ = out.flush();
        eprint!(
            "\n\tFound term {}/{} ({} gene ids)\n\n",
            get(&line, 0),
            get(&line, 1),
            ids.len()
        );
    }
    let _ = out.flush();
    if !found {
        eprint!("\n\t!!! Couldn't find term {} !!!\n\n", term);
    }
}

/// The commands of this module, by script name with or without ".pl".
pub fn lookup(name: &str) -> Option<fn(&[String])> {
    let n = name.strip_suffix(".pl").unwrap_or(name);
    Some(match n {
        "resizePosFile" => resize_pos_file_cmd,
        "adjustPeakFile" => adjust_peak_file_cmd,
        "getFocalPeaks" => get_focal_peaks_cmd,
        "getDistalPeaks" => get_distal_peaks_cmd,
        "tagDir2bed" => tag_dir2bed_cmd,
        "addData" => add_data_cmd,
        "mergeData" => merge_data_cmd,
        "getTopPeaks" => get_top_peaks_cmd,
        "getPos" => get_pos_cmd,
        "addDataHeader" => add_data_header_cmd,
        "getChrLengths" => get_chr_lengths_cmd,
        "getRandomReads" => get_random_reads_cmd,
        "getPartOfPromoter" => get_part_of_promoter_cmd,
        "getGenesInCategory" => get_genes_in_category_cmd,
        _ => return None,
    })
}
