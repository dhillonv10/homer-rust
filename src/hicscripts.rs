//! HOMER's Hi-C helper scripts: findHiCDomains.pl, annotateInteractions.pl,
//! merge2Dbed.pl, tagDir2HiCsummary.pl and getHiCcorrDiff.pl.
//!
//! Where the scripts run other HOMER programs (analyzeHiC, annotatePeaks.pl,
//! mergePeaks, bed2pos.pl) this runs homer-rs itself with the same
//! arguments. Programs outside HOMER (sort, juicer_tools, bgzip, tabix) are
//! run as the scripts run them.
//!
//! Differences from HOMER, all from Perl's randomised hash order (HOMER's own
//! output differs between runs in the same way, "tie-equivalent"):
//! - Chromosomes are visited in the order they are first read, where the
//!   scripts use hash order: the order of chromosome blocks in the output
//!   files and, with it, findHiCDomains' Boundary/Domain serial numbers.
//! - Rows the scripts print from a hash (merge2Dbed's merged features and
//!   overlap table, annotateInteractions' partner files, circos/-connect
//!   output and motif-direction table) come out in input order, and rows
//!   sorted with ties (annotateInteractions' interaction tables) keep input
//!   order among equal keys.
//! - The interaction endpoint files given to mergePeaks are written in input
//!   order, so the member lists of merged endpoint peaks (interactionPeaks,
//!   peaks.txt, hubs) and annotateInteractions' "Peak Links" list their
//!   members in another order.
//! - merge2Dbed sorts endpoints by start position; endpoints with the same
//!   start come in input order (HOMER: hash order), which can decide which
//!   feature of a merged pair lends it its extra columns.
//! - Temporary files are named from rand() as in HOMER, so their names (and
//!   mergePeaks' header line, which shows them) differ.
//! - The `sleep` pauses of the scripts (5 s after warnings, 2 s in
//!   getHiCcorrDiff.pl) are left out.

use crate::annotate::perl_fmt;
use crate::scripts::num;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::process::{Child, Command, Stdio, exit};

// ---------------------------------------------------------------- helpers

/// Lines of a file as Perl's `<IN>` gives them (with "\n").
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

fn lines(path: &str) -> Vec<String> {
    raw_lines(path).iter().map(|l| clean(l)).collect()
}

/// Perl's `split /\t/`: trailing empty fields dropped.
fn split_tab(s: &str) -> Vec<&str> {
    let mut v: Vec<&str> = s.split('\t').collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

fn get<'a>(v: &[&'a str], i: usize) -> &'a str {
    v.get(i).copied().unwrap_or("")
}

fn f(v: f64) -> String {
    perl_fmt(v)
}

fn floor2(a: f64, b: f64) -> f64 {
    ((a + b) / 2.0).floor()
}

/// Perl's rand() for temporary file names.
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
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn rand_str() -> String {
    f(Rng::new().next())
}

fn self_exe() -> std::path::PathBuf {
    std::env::current_exe().unwrap_or_else(|_| "homer-rs".into())
}

fn sargs(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

/// Where a child's output goes.
enum To<'a> {
    File(&'a str),
    Null,
    Inherit,
}

fn stdio(t: &To) -> Stdio {
    match t {
        To::File(p) => match File::create(p) {
            Ok(f) => Stdio::from(f),
            Err(_) => Stdio::null(),
        },
        To::Null => Stdio::null(),
        To::Inherit => Stdio::inherit(),
    }
}

/// Starts a homer-rs command (a HOMER program run from a script).
fn spawn_rs(args: &[String], out: To, err: To) -> Option<Child> {
    Command::new(self_exe())
        .args(args)
        .stdin(Stdio::null())
        .stdout(stdio(&out))
        .stderr(stdio(&err))
        .spawn()
        .ok()
}

/// Runs a homer-rs command and waits for it.
fn run_rs(args: &[String], out: To, err: To) {
    if let Some(mut c) = spawn_rs(args, out, err) {
        let _ = c.wait();
    }
}

/// Runs a shell command as Perl's backticks do: stdout captured, stderr passed on.
fn backtick(cmd: &str) -> String {
    Command::new("sh")
        .arg("-c")
        .arg(cmd)
        .stdin(Stdio::null())
        .stderr(Stdio::inherit())
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).to_string())
        .unwrap_or_default()
}

/// Runs jobs at most `max` at a time, as the scripts' fork()/wait() loops do.
struct Pool {
    max: usize,
    running: Vec<Child>,
}

impl Pool {
    fn new(max: f64) -> Pool {
        Pool {
            max: if max >= 1.0 { max as usize } else { 1 },
            running: Vec::new(),
        }
    }
    fn add(&mut self, c: Option<Child>) {
        if let Some(c) = c {
            self.running.push(c);
        }
        // HOMER: $cpus++ ... if ($cpus >= $maxCPUs) { wait(); $cpus--; }
        if self.running.len() >= self.max {
            self.wait_one();
        }
    }
    fn wait_one(&mut self) {
        loop {
            for i in 0..self.running.len() {
                if let Ok(Some(_)) = self.running[i].try_wait() {
                    self.running.remove(i);
                    return;
                }
            }
            if self.running.is_empty() {
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
    }
    fn finish(&mut self) {
        for c in self.running.iter_mut() {
            let _ = c.wait();
        }
        self.running.clear();
    }
}

/// `ls -1 "$dir"/*<suffix>` as a list of paths (C-locale order); prints ls's
/// complaint when nothing matches.
fn ls_glob(dir: &str, prefix: &str, suffix: &str, pattern: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .map(|e| e.file_name().to_string_lossy().to_string())
                .filter(|n| {
                    !n.starts_with('.')
                        && n.starts_with(prefix)
                        && n.ends_with(suffix)
                        && n.len() >= prefix.len() + suffix.len()
                })
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    if names.is_empty() {
        eprintln!(
            "ls: cannot access '{}/{}': No such file or directory",
            dir, pattern
        );
    }
    names
        .into_iter()
        .map(|n| format!("{}/{}", dir, n))
        .collect()
}

/// Chromosome names of a tag directory, as the scripts take them from
/// `ls -1 "$dir"/*.tags.tsv` (s/\.tags\.tsv//; s/^.*\///).
fn tag_chrs(dir: &str) -> Vec<String> {
    ls_glob(dir, "", ".tags.tsv", "*.tags.tsv")
        .iter()
        .map(|p| {
            let s = p.replacen(".tags.tsv", "", 1);
            match s.rfind('/') {
                Some(i) => s[i + 1..].to_string(),
                None => s,
            }
        })
        .collect()
}

fn create(path: &str) -> BufWriter<File> {
    match File::create(path) {
        Ok(f) => BufWriter::new(f),
        Err(_) => BufWriter::new(File::create("/dev/null").expect("/dev/null")),
    }
}

/// HomerConfig::getHiCBgRes: makes the background model for `res` with
/// `analyzeHiC -bgonly` when the directory has none.
fn get_hic_bg_res(dir: &str, res: &str, cpus: &str) {
    let mut have: Vec<String> = Vec::new();
    for p in ls_glob(dir, "HiCbackground_", "", "HiCbackground_*") {
        if let Some(i) = p.find("HiCbackground_") {
            let rest = &p[i + 14..];
            let d: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            if !d.is_empty() && rest[d.len()..].starts_with("_bp") && !have.contains(&d) {
                have.push(d);
            }
        }
    }
    if !have.iter().any(|h| h == res) {
        eprintln!(
            "\t! Background for resolution {} not found for Directory {}",
            res, dir
        );
        eprintln!("\t\tExisting Bg models:");
        for h in &have {
            eprintln!("\t\t\t{}", h);
        }
        eprintln!("\tWill create model for {} in 5 seconds...", res);
        run_rs(
            &sargs(&["analyzeHiC", dir, "-bgonly", "-res", res, "-cpu", cpus]),
            To::Null,
            To::Inherit,
        );
    }
}

// ---------------------------------------------------------------- findHiCDomains.pl

struct DiPoint {
    v: String,
    w: f64,
    wmax: f64,
    wmin: f64,
    pexp: f64,
    max: bool,
    min: bool,
}

/// A directionality-index track: chromosomes in first-read order, each with
/// its positions (bin midpoints) in numeric order.
struct DiData {
    chrs: Vec<String>,
    by_chr: HashMap<String, (Vec<f64>, Vec<DiPoint>)>,
}

impl DiData {
    fn read(file: &str) -> DiData {
        let mut chrs: Vec<String> = Vec::new();
        let mut tmp: HashMap<String, Vec<(f64, String)>> = HashMap::new();
        for l in lines(file) {
            if l.starts_with('#') || l.starts_with("track") {
                continue;
            }
            let line = split_tab(&l);
            let chr = get(&line, 0).to_string();
            let pos = floor2(num(get(&line, 1)), num(get(&line, 2)));
            let v = get(&line, 3).to_string();
            if !tmp.contains_key(&chr) {
                chrs.push(chr.clone());
            }
            tmp.entry(chr).or_default().push((pos, v));
        }
        let mut by_chr = HashMap::new();
        for (c, mut v) in tmp {
            // later entries for a position replace earlier ones
            let mut last: HashMap<u64, usize> = HashMap::new();
            for (i, (p, _)) in v.iter().enumerate() {
                last.insert(p.to_bits(), i);
            }
            let mut keep: Vec<(f64, String)> = v
                .drain(..)
                .enumerate()
                .filter(|(i, (p, _))| last[&p.to_bits()] == *i)
                .map(|(_, x)| x)
                .collect();
            keep.sort_by(|a, b| a.0.total_cmp(&b.0));
            let pos: Vec<f64> = keep.iter().map(|x| x.0).collect();
            let pts = keep
                .into_iter()
                .map(|(_, v)| DiPoint {
                    v,
                    w: 0.0,
                    wmax: 0.0,
                    wmin: 0.0,
                    pexp: 0.0,
                    max: false,
                    min: false,
                })
                .collect();
            by_chr.insert(c, (pos, pts));
        }
        DiData { chrs, by_chr }
    }
}

fn print_di_bedgraph(out: &mut impl Write, data: &DiData, smoothed: bool) {
    for c in &data.chrs {
        let (pos, pts) = &data.by_chr[c];
        for i in 1..pos.len().saturating_sub(1) {
            let s = floor2(pos[i], pos[i - 1]);
            let e = floor2(pos[i + 1], pos[i]);
            let v = if smoothed {
                f(pts[i].w)
            } else {
                pts[i].v.clone()
            };
            let _ = writeln!(out, "{}\t{}\t{}\t{}", c, f(s), f(e), v);
        }
    }
}

struct DomainOpts {
    res: String,
    super_res: String,
    domain_dist: String,
    min_dist: String,
    nolog: bool,
    std_filter: String,
    min_filter: String,
    cpus: String,
    window: String,
    min_bias: String,
    min_exp_bias: String,
    min_delta: String,
    min_length: String,
    max_error: String,
}

fn find_hic_domains_usage(o: &DomainOpts) -> ! {
    eprint!(
        "\n\tUsage findHiCDomains.pl <output prefix> <HiC directory> [options]\n\
\t -or- findHiCDomains.pl <output prefix> <directionality index bedgraph> [options]\n\
\t\t(Use the 2nd usage to change parameters for domain calls after running)\n\
\n\tDirectionality index calculation options (used to call domains):\n\
\t\t-res <#> (resolution in bp, default: {})\n\
\t\t-window <#> (window resolution in bp, i.e. superRes, default: {})\n\
\t\t-maxDist <#> (max distance from loci to check direction index, default: {})\n\
\t\t-minDist <#> (minimum distance from loci to check direction index, default: {})\n\
\t\t-log (score direction index with log ratios, default: use linear ratios)\n\
\t\t-std <#> (exclude regions with sequencing depth exceeding # std deviations, default: {})\n\
\t\t-min <#> (exclude regions with sequencing depth less than this fraction of mean, default: {})\n\
\t\t-cpu <#> (number of CPUs to use, default: 1)\n\
\n\tDomain calling options:\n\
\t\t-window <#> (smoothing window, removes noise in directionality index, default: {})\n\
\t\t-minIndex <#> (minimum index score to be considered for boundary (as zscore), default: {})\n\
\t\t-minExpIndex <#> (minimum index score to be considered for boundary (as zscore), default: {})\n\
\t\t-minDelta <#> (minimum change in dir-index between boundaries (as zscore), default: {})\n\
\t\t-minLength <#> (minimum domain length, default: {})\n\
\t\t-maxError <#> (maximum variation in directionality index within domain, default: {})\n\
\n\tOutput files:\n\
\t\t<prefix>.directionIndex.bedGraph - UCSC upload file showing directionality index\n\
\t\t<prefix>.smoothedIndex.bedGraph - UCSC upload file showing smoothed directionality index\n\
\t\t<prefix>.domains.bed - BED file showing domain calls\n\
\t\t<prefix>.innerDomains.bed - BED file showing strong inner domain calls\n\
\t\t<prefix>.boundaries.txt - peak file centered on boundaries facing domain interiors\n\
\n",
        o.res,
        o.super_res,
        o.domain_dist,
        o.min_dist,
        o.std_filter,
        o.min_filter,
        o.window,
        o.min_bias,
        o.min_exp_bias,
        o.min_delta,
        o.min_length,
        o.max_error
    );
    exit(0);
}

/// The `findHiCDomains.pl` command.
pub fn find_hic_domains_cmd(args: &[String]) {
    let mut o = DomainOpts {
        res: "5000".into(),
        super_res: "25000".into(),
        domain_dist: "1000000".into(),
        min_dist: "0".into(),
        nolog: true,
        std_filter: "8".into(),
        min_filter: "0.05".into(),
        cpus: "1".into(),
        window: "25000".into(),
        min_bias: "0.5".into(),
        min_exp_bias: "1e-05".into(),
        min_delta: "1".into(),
        min_length: "25000".into(),
        max_error: "0.25".into(),
    };
    if args.len() < 2 {
        find_hic_domains_usage(&o);
    }
    let prefix = args[0].clone();
    let directory = args[1].clone();
    let mut i = 2;
    let val = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    while i < args.len() {
        match args[i].as_str() {
            "-res" => o.res = val(&mut i),
            // -window is matched before the "-superRes || -window" test
            "-window" => o.window = val(&mut i),
            "-minDelta" => o.min_delta = val(&mut i),
            "-minIndex" => o.min_bias = val(&mut i),
            "-minExpIndex" => o.min_exp_bias = val(&mut i),
            "-maxError" => o.max_error = val(&mut i),
            "-superRes" => o.super_res = val(&mut i),
            "-minLength" => o.min_length = val(&mut i),
            "-log" => o.nolog = false,
            "-minDist" => o.min_dist = val(&mut i),
            "-domainDist" | "-maxDist" => o.domain_dist = val(&mut i),
            "-cpu" => o.cpus = val(&mut i),
            "-std" => o.std_filter = val(&mut i),
            "-min" => o.min_filter = val(&mut i),
            a => {
                eprintln!("!!! Didn't recognize option \"{}\"!!!!", a);
                find_hic_domains_usage(&o);
            }
        }
        i += 1;
    }
    if num(&o.res) > num(&o.super_res) {
        eprint!(
            "!!! Warning -superRes ({}) is smaller than -res ({})...\n\t\tPausing for 5s...",
            o.super_res, o.res
        );
    }
    eprintln!("\tOutput files will start with: {}", prefix);
    let mut out_file = format!("{}.directionIndex.bedGraph", prefix);
    let path = std::path::Path::new(&directory);
    let file_flag = if path.is_dir() {
        eprintln!("\tAnalyzing HiC directory: {}\n", directory);
        false
    } else if path.is_file() {
        eprintln!(
            "\tTreating {} as a Directionality Index bedGraph file...",
            directory
        );
        out_file = directory.clone();
        true
    } else {
        eprintln!("\tNot sure what the input is, giving up...");
        exit(0);
    };

    if !file_flag {
        let rand = rand_str();
        let chrs = tag_chrs(&directory);
        eprintln!("\tWill analyze chrs: {}", chrs.join(" "));
        let mut files = Vec::new();
        let mut pool = Pool::new(num(&o.cpus));
        for chr in &chrs {
            let tmp = format!("{}.directionBias.{}.tmp", rand, chr);
            files.push(tmp.clone());
            eprintln!("\tAnalyzing {} for directionality index...", chr);
            let mut a = sargs(&[
                "analyzeHiC",
                &directory,
                "-res",
                &o.res,
                "-window",
                &o.super_res,
                "-boundary",
                &o.domain_dist,
                "-maxDist",
                &o.domain_dist,
                "-minDist",
                &o.min_dist,
            ]);
            if o.nolog {
                a.push("-nolog".into());
            }
            a.extend(sargs(&[
                "-coverageNorm",
                "-nomatrix",
                "-chr",
                chr,
                "-std",
                &o.std_filter,
                "-min",
                &o.min_filter,
            ]));
            pool.add(spawn_rs(&a, To::File(&tmp), To::Null));
        }
        pool.finish();
        // readBedGraph of every chromosome file into one track
        let mut all = String::new();
        for file in &files {
            if let Ok(t) = std::fs::read_to_string(file) {
                all.push_str(&t);
                if !all.is_empty() && !all.ends_with('\n') {
                    all.push('\n');
                }
            }
            let _ = std::fs::remove_file(file);
        }
        let tmp_all = format!("{}.directionBias.all.tmp", rand);
        let _ = std::fs::write(&tmp_all, all);
        let data = DiData::read(&tmp_all);
        let _ = std::fs::remove_file(&tmp_all);
        let mut out = create(&out_file);
        let _ = writeln!(
            out,
            "track name=\"{} Hi-C TAD Directionality Index\" type=bedGraph visibility=full",
            directory
        );
        print_di_bedgraph(&mut out, &data, false);
        let _ = out.flush();
    }

    let mut data = DiData::read(&out_file);
    // getVariation
    let mut avg = 0.0;
    let mut n = 0usize;
    for c in &data.chrs {
        let (pos, pts) = &data.by_chr[c];
        for p in pts.iter().take(pos.len().saturating_sub(1)).skip(1) {
            avg += num(&p.v);
            n += 1;
        }
    }
    if n > 0 {
        avg /= n as f64;
    }
    let mut std = 0.0;
    for c in &data.chrs {
        let (pos, pts) = &data.by_chr[c];
        for p in pts.iter().take(pos.len().saturating_sub(1)).skip(1) {
            let v = num(&p.v);
            std += (avg - v) * (avg - v);
        }
    }
    if n > 0 {
        std /= n as f64;
    }
    let std = std.sqrt();
    eprintln!(
        "\tBasic Directionality Index Stats:\n\t\tAvg:{}\n\t\tSTD:{}",
        f(avg),
        f(std)
    );
    let min_bias = std * num(&o.min_bias);
    let min_exp_bias = std * num(&o.min_exp_bias);
    let min_delta = std * num(&o.min_delta);
    eprintln!(
        "\t\tMin directionality index for boundary set to {} (expanded set to {})",
        f(min_bias),
        f(min_exp_bias)
    );
    let mut inner = create(&format!("{}.innerDomains.bed", prefix));
    let _ = writeln!(
        inner,
        "track name=\"{} Hi-C Topological Inner Domains\" type=bed visibility=dense",
        directory
    );
    let mut exp = create(&format!("{}.domains.bed", prefix));
    let _ = writeln!(
        exp,
        "track name=\"{} Hi-C Topological Domains\" type=bed visibility=dense",
        directory
    );
    get_domains(
        &mut inner,
        &mut exp,
        &mut data,
        &o,
        &prefix,
        &directory,
        min_bias,
        min_exp_bias,
        min_delta,
    );
    let _ = inner.flush();
    let _ = exp.flush();
}

#[allow(clippy::too_many_arguments)]
fn get_domains(
    inner: &mut impl Write,
    exp: &mut impl Write,
    data: &mut DiData,
    o: &DomainOpts,
    prefix: &str,
    directory: &str,
    min_bias: f64,
    min_exp_bias: f64,
    min_delta: f64,
) {
    eprintln!("\tDomain Window: {}", o.window);
    let window = num(&o.window);
    let chrs = data.chrs.clone();
    for c in &chrs {
        let (pos, pts) = data.by_chr.get_mut(c).unwrap();
        let vals: Vec<f64> = pts.iter().map(|p| num(&p.v)).collect();
        let n = pos.len();
        for i in 0..n {
            let p = pos[i];
            let v = vals[i];
            let (mut avg, mut max, mut min) = (v, v, v);
            let (mut max_i, mut min_i) = (i, i);
            let mut cnt = 1.0;
            for j in (0..i).rev() {
                if p - pos[j] > window {
                    break;
                }
                cnt += 1.0;
                let v = vals[j];
                avg += v;
                if v > max {
                    max = v;
                    max_i = j;
                }
                if v < min {
                    min = v;
                    min_i = j;
                }
            }
            for j in i + 1..n {
                if pos[j] - p > window {
                    break;
                }
                cnt += 1.0;
                let v = vals[j];
                avg += v;
                if v > max {
                    max = v;
                    max_i = j;
                }
                if v < min {
                    min = v;
                    min_i = j;
                }
            }
            let mut pexp = p;
            if v > 0.0 {
                for j in (0..=i).rev() {
                    if vals[j] < min_exp_bias {
                        break;
                    }
                    pexp = pos[j];
                }
            } else {
                for j in i..n {
                    if vals[j] > -min_exp_bias {
                        break;
                    }
                    pexp = pos[j];
                }
            }
            avg /= cnt;
            pts[i].w = avg;
            pts[i].wmax = pos[max_i];
            pts[i].wmin = pos[min_i];
            pts[i].pexp = pexp;
        }
    }
    let mut out4 = create(&format!("{}.smoothedIndex.bedGraph", prefix));
    let _ = writeln!(
        out4,
        "track name=\"{} Hi-C Directionality Index ({} smoothed)\" type=bedGraph visibility=full",
        directory, o.window
    );
    print_di_bedgraph(&mut out4, data, true);
    let _ = out4.flush();

    let mut out3 = create(&format!("{}.boundaries.txt", prefix));
    let mut zz = 1;
    let mut index = 1;
    let hres = (num(&o.res) / 2.0).floor();
    let min_length = num(&o.min_length);
    let max_error = num(&o.max_error);
    for c in &chrs {
        let (pos, pts) = data.by_chr.get_mut(c).unwrap();
        let n = pos.len();
        let w: Vec<f64> = pts.iter().map(|p| p.w).collect();
        for i in 0..n {
            let v = w[i];
            if v.abs() > min_bias {
            } else {
                continue;
            }
            let (mut max, mut min) = (true, true);
            let mut bail = false;
            for j in (0..i).rev() {
                if pos[i] - pos[j] > window {
                    bail = true;
                }
                if bail && w[j] * v <= 0.0 {
                    break;
                }
                if w[j] > v {
                    max = false;
                }
                if w[j] < v {
                    min = false;
                }
                if !max && !min {
                    break;
                }
            }
            bail = false;
            for j in i + 1..n {
                if pos[j] - pos[i] > window {
                    bail = true;
                }
                if bail && w[j] * v <= 0.0 {
                    break;
                }
                if w[j] > v {
                    max = false;
                }
                if w[j] < v {
                    min = false;
                }
                if !max && !min {
                    break;
                }
            }
            if !max && !min {
                continue;
            }
            if i == 0 || i == n - 1 {
                continue;
            }
            if max {
                pts[i].max = true;
                let p = pts[i].wmax;
                let _ = writeln!(
                    out3,
                    "Boundary{}\t{}\t{}\t{}\t+\t{}",
                    zz,
                    c,
                    f(p - hres),
                    f(p + hres),
                    f(v)
                );
                zz += 1;
            }
            if min {
                pts[i].min = true;
                let p = pts[i].wmin;
                let _ = writeln!(
                    out3,
                    "Boundary{}\t{}\t{}\t{}\t-\t{}",
                    zz,
                    c,
                    f(p - hres),
                    f(p + hres),
                    f(v)
                );
                zz += 1;
            }
        }

        let check = |s: usize, e: usize| -> (bool, f64) {
            if s == e {
                return (false, 0.0);
            }
            let sv = w[s];
            let ev = w[e];
            let delta = sv - ev;
            let length = pos[e] - pos[s];
            if length < min_length {
                return (false, 0.0);
            }
            let mut error = 0.0;
            let mut nn = 0.0;
            for k in s + 1..e {
                let dist = pos[k] - pos[s];
                let expected = sv - delta * (dist / length);
                error += (expected - w[k]).abs();
                nn += 1.0;
            }
            if nn > 0.0 {
                error /= nn;
            }
            if delta > 0.0 {
                error /= delta;
            }
            let mut ok = true;
            if delta < min_delta {
                ok = false;
            }
            if error > max_error {
                ok = false;
            }
            (ok, error)
        };
        let idx_of = |p: f64| pos.iter().position(|&x| x == p);
        let print_domain = |out: &mut dyn Write, start: f64, end: f64, name: &str, is_exp: bool| {
            let (si, ei) = (idx_of(start), idx_of(end));
            let (s, e) = match (si, ei) {
                (Some(si), Some(ei)) => {
                    if is_exp {
                        (pts[si].pexp, pts[ei].pexp)
                    } else {
                        (pts[si].wmax, pts[ei].wmin)
                    }
                }
                _ => (0.0, 0.0),
            };
            if e - s < 100.0 {
                return;
            }
            let ss = e - s - 50.0;
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}\t1\t+\t{}\t{}\t150,150,150\t2\t50,50\t0,{}",
                c,
                f(s),
                f(e),
                name,
                f(s),
                f(e),
                f(ss)
            );
        };
        let mut cur_start = -1.0;
        let mut cur_start_i = 0usize;
        let mut cur_min = 0.0;
        let mut cur_min_pos = -1.0;
        let mut cur_min_i = 0usize;
        let mut cur_max = 0.0;
        let mut cur_max_pos = -1.0;
        let mut cur_max_i = 0usize;
        let mut last = "";
        for i in 0..n.saturating_sub(1) {
            let v = w[i];
            if pts[i].max {
                if last != "min" && cur_min_pos > 0.0 && cur_start > 0.0 {
                    let (ok, err) = check(cur_start_i, cur_min_i);
                    if ok {
                        let name = format!("Domain-{}-{}", index, f(err));
                        print_domain(inner, cur_start, cur_min_pos, &name, false);
                        print_domain(exp, cur_start, cur_min_pos, &name, true);
                        index += 1;
                    }
                }
                cur_start = pos[i];
                cur_start_i = i;
                cur_min = v;
                cur_min_pos = pos[i];
                cur_min_i = i;
                cur_max = v;
                cur_max_pos = pos[i];
                cur_max_i = i;
                last = "max";
            } else if pts[i].min {
                if last != "max" {
                    cur_start = cur_max_pos;
                    cur_start_i = cur_max_i;
                }
                if cur_start > 0.0 {
                    let (ok, err) = check(cur_start_i, i);
                    if ok {
                        let name = format!("Domain-{}-{}", index, f(err));
                        print_domain(inner, cur_start, pos[i], &name, false);
                        print_domain(exp, cur_start, pos[i], &name, true);
                        index += 1;
                    }
                }
                cur_start = pos[i];
                cur_start_i = i;
                cur_max = v;
                cur_max_pos = pos[i];
                cur_max_i = i;
                cur_min = v;
                cur_min_pos = pos[i];
                cur_min_i = i;
                last = "min";
            } else {
                if v < cur_min {
                    cur_min = v;
                    cur_min_pos = pos[i];
                    cur_min_i = i;
                }
                if v > cur_max {
                    cur_max = v;
                    cur_max_pos = pos[i];
                    cur_max_i = i;
                }
            }
        }
    }
    eprintln!("\tTotal Domains: {}", index);
    let _ = out3.flush();
}

// ---------------------------------------------------------------- merge2Dbed.pl

/// A Perl scalar read from a file: its text (as printed) and numeric value.
#[derive(Clone)]
struct Pv {
    n: f64,
    s: String,
}

impl Pv {
    fn from_str(s: &str) -> Pv {
        Pv {
            n: num(s),
            s: s.to_string(),
        }
    }
    fn from_num(n: f64) -> Pv {
        Pv { n, s: f(n) }
    }
}

#[derive(Clone)]
struct Int2d {
    c1: String,
    s1: Pv,
    e1: Pv,
    m1: f64,
    c2: String,
    s2: Pv,
    e2: Pv,
    m2: f64,
    other: Vec<String>,
    g: bool,
    p1: usize,
    p2: usize,
    membership: Vec<u8>,
}

struct Peak2d {
    c: String,
    s: Pv,
    e: Pv,
    /// the 2D feature's slot (file, chromosome, id)
    slot: usize,
    i: usize,
    g: bool,
}

fn merge2dbed_usage() -> ! {
    eprint!(
        "\n\tmerge2Dbed.pl [options] <2D BED file1> <2D BED file2> [2D BED file3]...\n\
\n\tOptions:\n\
\t\t-res <#> (maximum distance between endpoints to merge, default: 15000)\n\
\t\t\tUsually for loops -res should be set to the window/superRes size, for TADs 2x window/superRes\n\
\t\t-loop (treat 2D bed input files as loops, default)\n\
\t\t-tad (treat 2D bed input files as TADs)\n\
\t\t-prefix <filePrefix> (output venn diagram overlaps to separate files)\n\
\n"
    );
    exit(0);
}

fn open_or_die(file: &str) -> Vec<String> {
    if std::fs::metadata(file).is_err() || File::open(file).is_err() {
        eprintln!("Could not open file: {}", file);
        exit(2);
    }
    lines(file)
}

fn check_2d_bed(file: &str) -> i32 {
    let mut same = 0.0;
    let mut total = 0.0;
    for l in open_or_die(file) {
        let line = split_tab(&l);
        if get(&line, 0).starts_with('#') {
            continue;
        }
        if line.len() < 6 {
            continue;
        }
        if line[1] == line[4] && line[0] == line[3] && line[2] == line[5] {
            same += 1.0;
        }
        total += 1.0;
    }
    if total < 1.0 {
        return -1;
    }
    if same / total > 0.5 {
        return 1;
    }
    0
}

/// One feature slot ($bed[$file]->{$chr}->{$id}) holds the feature now there.
struct Merge2d {
    slots: Vec<Int2d>,
    /// per file: chromosomes in first-seen order with their slots
    files: Vec<Vec<(String, Vec<usize>)>>,
    peaks: Vec<Peak2d>,
    /// chromosomes of the endpoints in first-seen order, with their endpoints
    peak_chrs: Vec<(String, Vec<usize>)>,
    extra_header: String,
}

impl Merge2d {
    fn read(&mut self, file: &str, index: usize, nfiles: usize, tad: bool, min_res: f64) {
        self.extra_header.clear();
        let mut per_chr: Vec<(String, Vec<usize>)> = Vec::new();
        for (k, l) in open_or_die(file).iter().enumerate() {
            let line = split_tab(l);
            if k == 0 {
                for x in line.iter().skip(6) {
                    if get(&line, 0).starts_with('#') {
                        self.extra_header.push('\t');
                        self.extra_header.push_str(x);
                    } else {
                        self.extra_header.push_str("\tinfo");
                    }
                }
            }
            if l.starts_with('#') {
                continue;
            }
            let c1 = get(&line, 0).to_string();
            let mut s1 = Pv::from_str(get(&line, 1));
            let mut e1 = Pv::from_str(get(&line, 2));
            let m1 = floor2(s1.n, e1.n);
            let c2 = get(&line, 3).to_string();
            let mut s2 = Pv::from_str(get(&line, 4));
            let mut e2 = Pv::from_str(get(&line, 5));
            if c1 == c2 && s1.n > s2.n {
                std::mem::swap(&mut s1, &mut s2);
                std::mem::swap(&mut e1, &mut e2);
            }
            if tad {
                e1 = Pv::from_num(s1.n + min_res);
                s2 = Pv::from_num(e2.n - min_res);
            }
            let m2 = floor2(s2.n, e2.n);
            let other: Vec<String> = line.iter().skip(6).map(|s| s.to_string()).collect();
            let c = if c1.as_str() > c2.as_str() {
                c2.clone()
            } else {
                c1.clone()
            };
            let mut membership = vec![0u8; nfiles];
            membership[index] = 1;
            let slot = self.slots.len();
            let p1 = self.peaks.len();
            let p2 = p1 + 1;
            self.peaks.push(Peak2d {
                c: c1.clone(),
                s: s1.clone(),
                e: e1.clone(),
                slot,
                i: index,
                g: true,
            });
            self.peaks.push(Peak2d {
                c: c2.clone(),
                s: s2.clone(),
                e: e2.clone(),
                slot,
                i: index,
                g: true,
            });
            for (pc, p) in [(&c1, p1), (&c2, p2)] {
                match self.peak_chrs.iter_mut().find(|x| &x.0 == pc) {
                    Some(x) => x.1.push(p),
                    None => self.peak_chrs.push((pc.clone(), vec![p])),
                }
            }
            self.slots.push(Int2d {
                c1,
                s1,
                e1,
                m1,
                c2,
                s2,
                e2,
                m2,
                other,
                g: true,
                p1,
                p2,
                membership,
            });
            match per_chr.iter_mut().find(|x| x.0 == c) {
                Some(x) => x.1.push(slot),
                None => per_chr.push((c, vec![slot])),
            }
        }
        self.files.push(per_chr);
    }
}

fn overlaps(a: &Pv, b: &Pv, c: &Pv, d: &Pv, ma: f64, mb: f64, min_res: f64) -> bool {
    (a.n <= d.n && b.n >= c.n) || (ma - mb).abs() <= min_res
}

fn min_pv(a: &Pv, b: &Pv) -> Pv {
    if b.n < a.n { b.clone() } else { a.clone() }
}

fn max_pv(a: &Pv, b: &Pv) -> Pv {
    if b.n > a.n { b.clone() } else { a.clone() }
}

/// compareInts: the merged feature, if the two overlap.
fn compare_ints(i1: &Int2d, i2: &Int2d, min_res: f64) -> Option<Int2d> {
    let merged = |s1: Pv, e1: Pv, s2: Pv, e2: Pv| -> Int2d {
        let mut membership = i1.membership.clone();
        for (k, m) in membership.iter_mut().enumerate() {
            if i2.membership.get(k).copied().unwrap_or(0) > 0 {
                *m = 1;
            }
        }
        Int2d {
            c1: i1.c1.clone(),
            m1: floor2(s1.n, e1.n),
            s1,
            e1,
            c2: i1.c2.clone(),
            m2: floor2(s2.n, e2.n),
            s2,
            e2,
            other: i1.other.clone(),
            g: true,
            p1: i1.p1,
            p2: i1.p2,
            membership,
        }
    };
    if i1.c1 == i2.c1 {
        if i1.c2 != i2.c2 {
            return None;
        }
        if overlaps(&i1.s1, &i1.e1, &i2.s1, &i2.e1, i1.m1, i2.m1, min_res)
            && overlaps(&i1.s2, &i1.e2, &i2.s2, &i2.e2, i1.m2, i2.m2, min_res)
        {
            return Some(merged(
                min_pv(&i1.s1, &i2.s1),
                max_pv(&i1.e1, &i2.e1),
                min_pv(&i1.s2, &i2.s2),
                max_pv(&i1.e2, &i2.e2),
            ));
        }
        if overlaps(&i1.s1, &i1.e1, &i2.s2, &i2.e2, i1.m1, i2.m2, min_res)
            && overlaps(&i1.s2, &i1.e2, &i2.s1, &i2.e1, i1.m2, i2.m1, min_res)
            && i1.c1 == i1.c2
        {
            return Some(merged(
                min_pv(&i1.s1, &i2.s2),
                max_pv(&i1.e1, &i2.e2),
                min_pv(&i1.s2, &i2.s1),
                max_pv(&i1.e2, &i2.e1),
            ));
        }
        None
    } else if i1.c1 == i2.c2 {
        if i1.c2 != i2.c1 {
            return None;
        }
        if overlaps(&i1.s1, &i1.e1, &i2.s2, &i2.e2, i1.m1, i2.m2, min_res)
            && overlaps(&i1.s2, &i1.e2, &i2.s1, &i2.e1, i1.m2, i2.m1, min_res)
        {
            return Some(merged(
                min_pv(&i1.s1, &i2.s1),
                max_pv(&i1.e1, &i2.e1),
                min_pv(&i1.s2, &i2.s2),
                max_pv(&i1.e2, &i2.e2),
            ));
        }
        None
    } else {
        None
    }
}

/// The `merge2Dbed.pl` command.
pub fn merge2dbed_cmd(args: &[String]) {
    if args.len() < 2 {
        merge2dbed_usage();
    }
    let mut int_files: Vec<String> = Vec::new();
    let mut min_res_s = String::new();
    let mut tad_flag: i32 = -1;
    let mut prefix = String::new();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-dist" | "-res" | "-window" | "-superRes" => {
                i += 1;
                min_res_s = args.get(i).cloned().unwrap_or_default();
            }
            "-tad" | "-TAD" => tad_flag = 1,
            "-cp" | "-loop" | "-loops" => tad_flag = 0,
            "-commonOnly" => {}
            "-prefix" => {
                i += 1;
                prefix = args.get(i).cloned().unwrap_or_default();
            }
            _ if a.starts_with('-') => {
                eprintln!("!!! Error: {} not recognized!!!", a);
                merge2dbed_usage();
            }
            _ => int_files.push(a.to_string()),
        }
        i += 1;
    }
    let nfiles = int_files.len();
    if tad_flag == -1 {
        let mut n = 0;
        for file in &int_files {
            let v = check_2d_bed(file);
            if v < 0 {
                eprintln!("\tWarning: {} may not have any valid 2D entries...", file);
            } else if v == 1 {
                eprintln!("\tFile {} looks like a TAD 2D BED file", file);
                n += 1;
            } else {
                eprintln!("\tFile {} looks like a loop 2D BED file", file);
            }
        }
        if n > 0 {
            if n < nfiles {
                eprintln!(
                    "\t!!! Warning: only {} of {} look like TAD files",
                    n, nfiles
                );
            } else {
                eprintln!(
                    "\tTreating files as TAD 2D BED files ({} of {} look like TAD files)",
                    n, nfiles
                );
            }
            tad_flag = 1;
        } else {
            eprintln!("\tTreating files as loop 2D BED files");
            tad_flag = 0;
        }
    } else if tad_flag == 1 {
        eprintln!("\tTreating files as TAD 2D BED files (-tad)");
    } else {
        eprintln!("\tTreating files as loop 2D BED files (-loop)");
    }
    let tad = tad_flag == 1;
    if min_res_s.is_empty() {
        if tad {
            min_res_s = "30000".into();
            eprintln!(
                "\n\tMerging resolution set to {} (default for TAD files)",
                min_res_s
            );
        } else {
            min_res_s = "15000".into();
            eprintln!(
                "\n\tMerging resolution set to {} (default for loop files)",
                min_res_s
            );
        }
    } else {
        eprintln!("\n\tMerging resolution set to {} (user defined)", min_res_s);
    }
    eprintln!();
    let min_res = num(&min_res_s);

    let mut m = Merge2d {
        slots: Vec::new(),
        files: Vec::new(),
        peaks: Vec::new(),
        peak_chrs: Vec::new(),
        extra_header: String::new(),
    };
    for (k, file) in int_files.iter().enumerate() {
        m.read(file, k, nfiles, tad, min_res);
    }

    let peak_chrs = std::mem::take(&mut m.peak_chrs);
    for (c, ids) in &peak_chrs {
        let mut order = ids.clone();
        order.sort_by(|&a, &b| m.peaks[a].s.n.total_cmp(&m.peaks[b].s.n));
        for _z in 0..5 {
            let mut num_merge = 0;
            for ii in 0..order.len() {
                let pi = order[ii];
                let slot1 = m.peaks[pi].slot;
                let s1 = m.peaks[pi].s.n;
                let e1 = m.peaks[pi].e.n;
                let i1 = m.peaks[pi].i;
                if !m.peaks[pi].g {
                    continue;
                }
                let m1 = floor2(s1, e1);
                for &pj in order.iter().skip(ii + 1) {
                    let slot2 = m.peaks[pj].slot;
                    let s2 = m.peaks[pj].s.n;
                    let e2 = m.peaks[pj].e.n;
                    let i2 = m.peaks[pj].i;
                    let m2 = floor2(s2, e2);
                    if !m.peaks[pj].g {
                        continue;
                    }
                    if i1 == i2 {
                        continue;
                    }
                    let overlap = (m2 - m1).abs() < min_res;
                    if !overlap && s2 - e1 > min_res * 4.0 {
                        break;
                    }
                    if !overlap {
                        continue;
                    }
                    // the features are looked up under this chromosome
                    let in_chr = |slot: usize| {
                        let it = &m.slots[slot];
                        let key = if it.c1.as_str() > it.c2.as_str() {
                            &it.c2
                        } else {
                            &it.c1
                        };
                        key == c
                    };
                    if !in_chr(slot1) || !in_chr(slot2) {
                        continue;
                    }
                    let Some(int) = compare_ints(&m.slots[slot1], &m.slots[slot2], min_res) else {
                        continue;
                    };
                    num_merge += 1;
                    let (op1, op2) = (m.slots[slot1].p1, m.slots[slot1].p2);
                    let (q1, q2) = (m.slots[slot2].p1, m.slots[slot2].p2);
                    let (ns1, ne1, ns2, ne2) = (
                        int.s1.clone(),
                        int.e1.clone(),
                        int.s2.clone(),
                        int.e2.clone(),
                    );
                    m.slots[slot1] = int;
                    m.slots[slot2].g = false;
                    let set = |p: &mut Peak2d, g: bool, se: Option<(&Pv, &Pv)>| {
                        if &p.c != c {
                            return;
                        }
                        p.g = g;
                        if let Some((s, e)) = se {
                            p.s = s.clone();
                            p.e = e.clone();
                        }
                    };
                    set(&mut m.peaks[op1], true, None);
                    set(&mut m.peaks[op2], true, None);
                    set(&mut m.peaks[op1], true, Some((&ns1, &ne1)));
                    set(&mut m.peaks[op2], true, Some((&ns2, &ne2)));
                    set(&mut m.peaks[q1], false, None);
                    set(&mut m.peaks[q2], false, None);
                }
            }
            if num_merge == 0 {
                break;
            }
        }
    }

    let mut total = 0;
    let mut mem_order: Vec<String> = Vec::new();
    let mut sets: HashMap<String, Vec<usize>> = HashMap::new();
    for per_chr in &m.files {
        for (_, slots) in per_chr {
            for &s in slots {
                if m.slots[s].g {
                    let ms: String = m.slots[s]
                        .membership
                        .iter()
                        .map(|x| x.to_string())
                        .collect();
                    if !sets.contains_key(&ms) {
                        mem_order.push(ms.clone());
                    }
                    sets.entry(ms).or_default().push(s);
                    total += 1;
                }
            }
        }
    }
    let stdout = io::stdout();
    let mut so = BufWriter::new(stdout.lock());
    if prefix.is_empty() {
        let _ = writeln!(
            so,
            "#merged={} chr1\tstart1\tend1\tchr2\tstart2\tend2{}",
            total, m.extra_header
        );
    }
    eprintln!("\t{} total features after merging", total);
    let mut hdr = String::from("\nFeatures");
    for file in &int_files {
        hdr.push('\t');
        hdr.push_str(file);
    }
    eprintln!("{}\tName", hdr);
    for ms in &mem_order {
        let members = &sets[ms];
        let mut name = String::new();
        let mut fname = String::new();
        let mut line = members.len().to_string();
        let b = ms.as_bytes();
        for (k, file) in int_files.iter().enumerate() {
            if b.get(k) == Some(&b'1') {
                line.push_str("\tX");
                name.push('|');
                name.push_str(file);
                fname.push('_');
                fname.push_str(file);
            } else {
                line.push('\t');
            }
        }
        let name = name.strip_prefix('|').unwrap_or(&name);
        eprintln!("{}\t{}", line, name);
        let mut body = String::new();
        if !prefix.is_empty() {
            body.push_str(&format!(
                "#merged={} chr1\tstart1\tend1\tchr2\tstart2\tend2{}\n",
                members.len(),
                m.extra_header
            ));
        }
        for &s in members {
            let it = &m.slots[s];
            let (s1, mut e1, mut s2, e2) = (&it.s1.s, &it.e1.s, &it.s2.s, &it.e2.s);
            if tad {
                e1 = e2;
                s2 = s1;
            }
            body.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                it.c1, s1, e1, it.c2, s2, e2
            ));
            for o in &it.other {
                body.push('\t');
                body.push_str(o);
            }
            body.push('\n');
        }
        if prefix.is_empty() {
            let _ = so.write_all(body.as_bytes());
        } else {
            let out_file = format!("{}{}", prefix, fname).replace('/', "_");
            let mut fo = create(&out_file);
            let _ = fo.write_all(body.as_bytes());
            let _ = fo.flush();
        }
    }
    let _ = so.flush();
}

// ---------------------------------------------------------------- tagDir2HiCsummary.pl

fn tagdir2hicsummary_usage() -> ! {
    eprint!(
        "\n\tUsage: tagDir2hicFile.pl <tag directory> [options]\n\
\n\tBy default, this program will output a file in \"HiC summary\" format to stdout:\n\
\t\tid<tab>chr1<tab>pos1<tab>strand1<tab>chr2<tab>pos2<tab>strand2\n\
\n\tOptions below can be set to help output a *.hic file for use with juicebox/juicer\n\
\n\tOptions (most are for use with juicer):\n\
\t\t-juicer <filename.hic> (create *.hic file with juicer, \"-juicer auto\" places file in tagdir)\n\
\t\t-genome <genome> (genome is passed on to juicer_tools - if using a normal genome, i.e. hg38,\n\
\t\t\tmm10, etc. it's probably best to specify the genome code - if juicer_tools can recognize it.\n\
\t\t\tOtherwise specify the path to a chrom.sizes file instead of the genome code)\n\
\t\t-juicerExe <\"command to run juicer_tools\"> (executable for running juicer_tools,\n\
\t\t\tby default assumes \"juicer_tools\" is in the executable PATH)\n\
\t\t-juicerOpt <\"juicer options\"> (command line options to pass to juicer, use quotes \"...\")\n\
\t\t-p <#> (number of CPUs to use during sort command for juicer file creation, default: 1)\n\
\t\t-short <filename> (output read pairs in \"short format\" for processing with juicer,\n\
\t\t\tbut don't run juicer_tools. This file will not be sorted the way juicer wants it)\n\
\t\t-keepTmpFiles (don't delete temp files for sorting/juicer in case you need to troubleshoot)\n\
\n"
    );
    exit(0);
}

/// Splits the next line off `buf` (without "\n").
fn next_line<'a>(buf: &'a [u8], at: &mut usize) -> Option<&'a [u8]> {
    if *at >= buf.len() {
        return None;
    }
    let rest = &buf[*at..];
    let n = memchr::memchr(b'\n', rest).unwrap_or(rest.len());
    *at += n + 1;
    Some(&rest[..n])
}

/// The `tagDir2HiCsummary.pl` command.
pub fn tagdir2hicsummary_cmd(args: &[String]) {
    if args.is_empty() {
        tagdir2hicsummary_usage();
    }
    let tag_dir = args[0].clone();
    let mut tag_dir_name = tag_dir.trim_end_matches('/').to_string();
    if let Some(p) = tag_dir_name.rfind('/') {
        tag_dir_name = tag_dir_name[p + 1..].to_string();
    }
    let tag_dir_name: String = tag_dir_name
        .chars()
        .map(|c| if c.is_whitespace() { '-' } else { c })
        .collect();
    let mut max_cpus = "1".to_string();
    let mut juicer = false;
    let mut short_file = String::new();
    let mut juicer_exe = "juicer_tools".to_string();
    let mut juicer_opts = String::new();
    let mut juicer_genome = String::new();
    let mut hic_file = String::new();
    let mut keep = false;
    let mut i = 1;
    let val = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    while i < args.len() {
        match args[i].as_str() {
            "-len" => {
                let v = val(&mut i);
                eprintln!("\tSetting read lengths to {}", v);
            }
            "-separate" => {
                eprintln!("\tWill output separate reads if more than one tag is found per position")
            }
            "-short" => {
                juicer = true;
                short_file = val(&mut i);
                eprintln!(
                    "\tWill output reads in the juicer pre short format to file: {}",
                    short_file
                );
            }
            "-genome" => juicer_genome = val(&mut i),
            "-juicerOpt" => juicer_opts = val(&mut i),
            "-keepTmpFiles" => keep = true,
            "-juicer" => {
                hic_file = val(&mut i);
                if hic_file == "auto" {
                    hic_file = format!("{}/{}.hic", tag_dir, tag_dir_name);
                    eprintln!("\tWill use \"{}\" for hic output file", hic_file);
                }
                juicer = true;
                eprintln!("\tWill output a juicer hic file to {}", hic_file);
            }
            "-juicerExe" => {
                juicer_exe = val(&mut i);
                eprintln!("\tWill use \"{}\" to execute juicer.", juicer_exe);
            }
            "-p" | "-cpu" => max_cpus = val(&mut i),
            a => {
                eprintln!("What is {}??", a);
                tagdir2hicsummary_usage();
            }
        }
        i += 1;
    }
    if juicer && short_file.is_empty() && juicer_genome.is_empty() {
        eprintln!("!!! Error - you must specify a genome (-genome <...>) to work with juicer");
        tagdir2hicsummary_usage();
    }
    let rand = rand_str();
    let file = format!("{}.tmp", rand);
    let file2 = format!("{}.2.tmp", rand);
    // `ls "$dir/"*.tags.tsv`
    let files = ls_glob(&tag_dir, "", ".tags.tsv", "*.tags.tsv");
    let stdout = io::stdout();
    let mut out: Box<dyn Write> = if juicer {
        Box::new(create(&file))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, stdout.lock()))
    };
    let mut count: u64 = 1;
    for tf in &files {
        let Ok(buf) = std::fs::read(tf) else {
            continue;
        };
        let mut at = 0;
        while let Some(raw) = next_line(&buf, &mut at) {
            let owned;
            let l: &[u8] = if memchr::memchr(b'\r', raw).is_some() {
                owned = raw
                    .iter()
                    .copied()
                    .filter(|&c| c != b'\r')
                    .collect::<Vec<u8>>();
                &owned
            } else {
                raw
            };
            let mut fields: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
            while fields.last().is_some_and(|x| x.is_empty()) {
                fields.pop();
            }
            if fields.len() < 10 {
                continue;
            }
            let (chr, pos, dir) = (fields[1], fields[2], fields[3]);
            let (chr2, pos2, dir2) = (fields[6], fields[7], fields[8]);
            match chr.cmp(chr2) {
                std::cmp::Ordering::Greater => continue,
                std::cmp::Ordering::Equal => {
                    let s = |b: &[u8]| num(std::str::from_utf8(b).unwrap_or(""));
                    if s(pos) > s(pos2) {
                        continue;
                    }
                }
                _ => {}
            }
            if juicer {
                let _ = out.write_all(dir);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(chr);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(pos);
                let _ = out.write_all(b"\t0\t");
                let _ = out.write_all(dir2);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(chr2);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(pos2);
                let _ = out.write_all(b"\t1\n");
            } else {
                let strand = |d: &[u8]| {
                    if num(std::str::from_utf8(d).unwrap_or("")) == 1.0 {
                        b"-"
                    } else {
                        b"+"
                    }
                };
                let _ = write!(out, "ID{}\t", count);
                let _ = out.write_all(chr);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(pos);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(strand(dir));
                let _ = out.write_all(b"\t");
                let _ = out.write_all(chr2);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(pos2);
                let _ = out.write_all(b"\t");
                let _ = out.write_all(strand(dir2));
                let _ = out.write_all(b"\n");
            }
            count += 1;
        }
    }
    let _ = out.flush();
    drop(out);
    if !juicer {
        return;
    }
    if !short_file.is_empty() {
        if std::fs::rename(&file, &short_file).is_err() && std::fs::copy(&file, &short_file).is_ok()
        {
            let _ = std::fs::remove_file(&file);
        }
        eprintln!("\tConsider sorting file by chormosome interaction block to work with juicer...");
        eprintln!(
            "\t\ti.e. sort --parallel={} -k2,2d -k6,6d {} > output.txt",
            max_cpus, short_file
        );
        eprintln!("\tFinished.");
        exit(0);
    }
    eprintln!("\tSorting file by chormosome interaction block to work with juicer...");
    eprintln!(
        "\t\ti.e. sort --parallel={} -k2,2d -k6,6d -k3,3n -k7,7n {} > {}",
        max_cpus, file, file2
    );
    backtick(&format!(
        "sort --parallel={} -k2,2d -k6,6d -k3,3n -k7,7n \"{}\" > \"{}\"",
        max_cpus, file, file2
    ));
    eprintln!(
        "\tDone sorting, now creating *.hic file with {}:",
        juicer_exe
    );
    backtick(&format!(
        "{} pre {} -j {} \"{}\" \"{}\" \"{}\"",
        juicer_exe, juicer_opts, max_cpus, file2, hic_file, juicer_genome
    ));
    eprintln!("\tFinished.");
    if keep {
        eprintln!("\tIf everything worked fine, be sure to delete the following temporary files:");
        eprintln!("\t\trm \"{}\" \"{}\"", file, file2);
    } else {
        let _ = std::fs::remove_file(&file);
        let _ = std::fs::remove_file(&file2);
    }
}

// ---------------------------------------------------------------- getHiCcorrDiff.pl

fn corrdiff_usage(res: &str, super_res: &str, std_filter: &str, min_filter: &str) -> ! {
    eprint!(
        "\n\tUsage getHiCcorrDiff.pl <output prefix> <HiC directory1> <HiC directory2> [options]\n\
\n\tOptions:\n\
\t\t-res <#> (resolution in bp, default: {})\n\
\t\t-window <#> (window resolution in bp, i.e. window size, default: {})\n\
\t\t-corrDepth <#> (number of expected reads needed per data point when calculating correlation, default: 3)\n\
\t\t-std <#> (exclude regions with sequencing depth exceeding # std deviations, default: {})\n\
\t\t-min <#> (exclude regions with sequencing depth less than this fraction of mean, default: {})\n\
\t\t-maxDist <#> (maximum distance around regions to calculate similarity metrics, default: none)\n\
\t\t-cpu <#> (number of CPUs to use, default: 1)\n\
\n\tOutput files:\n\
\t\t<prefix>.corrDiff.txt - peak file containing correlation values for each region\n\
\t\t<prefix>.corrDiff.bedGraph - UCSC upload file showing correlation values across the genome\n\
\n",
        res, super_res, std_filter, min_filter
    );
    exit(0);
}

/// The `getHiCcorrDiff.pl` command.
pub fn get_hic_corr_diff_cmd(args: &[String]) {
    let mut min_filter = "0.05".to_string();
    let mut std_filter = "8".to_string();
    let mut res = "50000".to_string();
    let mut super_res = "100000".to_string();
    let mut max_dist: Option<String> = None;
    let mut corr_depth = "3".to_string();
    let mut max_cpus = "1".to_string();
    if args.len() < 3 {
        corrdiff_usage(&res, &super_res, &std_filter, &min_filter);
    }
    let prefix = args[0].clone();
    let dir1 = args[1].clone();
    let dir2 = args[2].clone();
    let mut i = 3;
    let val = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    while i < args.len() {
        match args[i].as_str() {
            "-res" => res = val(&mut i),
            "-superRes" | "-window" => super_res = val(&mut i),
            "-corrDepth" => corr_depth = val(&mut i),
            "-std" => std_filter = val(&mut i),
            "-min" => min_filter = val(&mut i),
            "-maxDist" => max_dist = Some(val(&mut i)),
            "-cpu" => max_cpus = val(&mut i),
            a => {
                eprintln!("!!! Didn't recognize option \"{}\"!!!!", a);
                corrdiff_usage(&res, &super_res, &std_filter, &min_filter);
            }
        }
        i += 1;
    }
    eprintln!("\tOutput files will start with: {}", prefix);
    eprintln!("\tAnalyzing HiC directories: {} vs {}\n", dir1, dir2);
    if num(&res) > num(&super_res) {
        eprint!(
            "!!! Warning -window ({}) is smaller than -res ({})...\n\t\tPausing for 5s...",
            super_res, res
        );
    }
    get_hic_bg_res(&dir1, &super_res, &max_cpus);
    get_hic_bg_res(&dir2, &super_res, &max_cpus);
    let rand = rand_str();
    eprint!("\n\tWill analyze chrs:");
    let chrs = tag_chrs(&dir1);
    for c in &chrs {
        eprint!(" {}", c);
    }
    eprintln!();
    let mut files: Vec<(String, String)> = Vec::new();
    let mut pool = Pool::new(num(&max_cpus));
    for chr in &chrs {
        let tmp = format!("{}.{}.tmp", rand, chr);
        files.push((chr.clone(), tmp.clone()));
        let mut a = sargs(&[
            "analyzeHiC",
            &dir1,
            "-ped",
            &dir2,
            "-res",
            &res,
            "-window",
            &super_res,
            "-distNorm",
            "-corr",
            "-nolog",
            "-corrDepth",
            &corr_depth,
            "-chr",
            chr,
            "-min",
            &min_filter,
            "-std",
            &std_filter,
        ]);
        if let Some(m) = &max_dist {
            a.push("-maxDist".into());
            a.push(m.clone());
        }
        pool.add(spawn_rs(&a, To::File(&tmp), To::Inherit));
    }
    pool.finish();
    struct R {
        id: String,
        c: String,
        s: f64,
        s_str: String,
        e: f64,
        v: String,
    }
    let mut results: Vec<R> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    let resn = num(&res);
    for (chr, file) in &files {
        let mut start_str = String::new();
        for l in lines(file) {
            let line = split_tab(&l);
            let id = get(&line, 0).to_string();
            let v = get(&line, 1).to_string();
            if num(&v) < -1.0 {
                continue;
            }
            // /^(.+?)\-(\d+)$/
            if let Some(p) = id.rfind('-') {
                let d = &id[p + 1..];
                if p > 0 && !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()) {
                    // the first '-' followed only by digits to the end
                    let mut q = p;
                    for (k, ch) in id.char_indices() {
                        if k > 0
                            && ch == '-'
                            && id[k + 1..].bytes().all(|b| b.is_ascii_digit())
                            && k + 1 < id.len()
                        {
                            q = k;
                            break;
                        }
                    }
                    start_str = id[q + 1..].to_string();
                }
            }
            let s = num(&start_str);
            let r = R {
                id: id.clone(),
                c: chr.clone(),
                s,
                s_str: start_str.clone(),
                e: s + resn,
                v,
            };
            match index.get(&id) {
                Some(&k) => results[k] = r,
                None => {
                    index.insert(id, results.len());
                    results.push(r);
                }
            }
        }
        let _ = std::fs::remove_file(file);
    }
    results.sort_by(|a, b| a.c.cmp(&b.c).then(a.s.total_cmp(&b.s)));
    let mut out = create(&format!("{}.corrDiff.bedGraph", prefix));
    let mut out2 = create(&format!("{}.corrDiff.txt", prefix));
    let _ = writeln!(
        out,
        "track name=\"{} Correlation difference ({} vs. {})\" type=bedGraph  yLineMark=\"0.0\" alwaysZero=on maxHeightPixels=100:75:11 visibility=full viewLimits=-1:1 autoScale=off",
        prefix, dir1, dir2
    );
    for k in 0..results.len().saturating_sub(1) {
        let r = &results[k];
        if r.c != results[k + 1].c {
            continue;
        }
        let _ = writeln!(out, "{}\t{}\t{}\t{}", r.c, r.s_str, f(r.e), r.v);
        let _ = writeln!(
            out2,
            "{}\t{}\t{}\t{}\t+\t{}",
            r.id,
            r.c,
            r.s_str,
            f(r.e),
            r.v
        );
    }
    let _ = out.flush();
    let _ = out2.flush();
}

// ---------------------------------------------------------------- chopify.pl

/// The `chopify.pl` command (annotateInteractions.pl runs it).
pub fn chopify_cmd(args: &[String]) {
    if args.len() < 2 {
        eprint!(
            "\n\tchopify.pl - chops peak file into several smaller peaks that tile the original regions\n\
\n\tUsage: chopify.pl <peak/BED file> <size # in bp>\n\n\tOutput peak file sent to stdout\n\n"
        );
        exit(0);
    }
    let res = num(&args[1]);
    let tmp = format!("{}.tmp", rand_str());
    run_rs(
        &sargs(&["bed2pos.pl", &args[0], "-check"]),
        To::File(&tmp),
        To::Inherit,
    );
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    for l in lines(&tmp) {
        let line = split_tab(&l);
        let s = Pv::from_str(get(&line, 2));
        let e = num(get(&line, 3));
        if e - s.n > res {
            let mut z = 1;
            let mut cur = s.clone();
            while cur.n < e {
                let e1 = cur.n + res;
                let _ = write!(
                    out,
                    "{}-chop{}\t{}\t{}\t{}\t{}",
                    get(&line, 0),
                    z,
                    get(&line, 1),
                    cur.s,
                    f(e1),
                    get(&line, 4)
                );
                for x in line.iter().skip(5) {
                    let _ = write!(out, "\t{}", x);
                }
                let _ = writeln!(out);
                z += 1;
                cur = Pv::from_num(cur.n + res);
            }
        } else {
            let _ = writeln!(out, "{}", l);
        }
    }
    let _ = out.flush();
    let _ = std::fs::remove_file(&tmp);
}

// ---------------------------------------------------------------- annotateRelativePosition.pl

struct RelEntry {
    id: String,
    p: f64,
    d: i32,
    s: f64,
    e: f64,
}

/// Reads one side of annotateRelativePosition.pl: per chromosome (first-seen
/// order), the entries of each direction class.
fn read_rel(arg: &str, dir_flag: f64) -> Vec<(String, [Vec<RelEntry>; 2])> {
    let (file, pos_flag, offset, mid) = match arg.find(',') {
        Some(k) => {
            let off = &arg[k + 1..];
            (&arg[..k], true, num(off), off.is_empty())
        }
        None => (arg, false, 0.0, false),
    };
    let mut out: Vec<(String, [Vec<RelEntry>; 2])> = Vec::new();
    let mut ids: Vec<HashMap<String, (usize, usize)>> = Vec::new();
    for l in lines(file) {
        if l.starts_with('#') {
            continue;
        }
        let line = split_tab(&l);
        let p0 = get(&line, 2);
        if p0.bytes().any(|b| !(b.is_ascii_digit() || b == b'-')) {
            continue;
        }
        let c = get(&line, 1).to_string();
        let id = get(&line, 0).to_string();
        let mut d = get(&line, 3);
        let (mut s_off, mut e_off) = (0.0, 0.0);
        let mut p = num(p0);
        let dd;
        if pos_flag {
            d = get(&line, 4);
            dd = if d == "-" || d == "1" { 1 } else { 0 };
            let (s, e) = (num(get(&line, 2)), num(get(&line, 3)));
            if mid {
                p = floor2(s, e);
                e_off = e - p;
                s_off = -e_off;
            } else {
                p = s - offset;
                s_off = s - p;
                e_off = e - p;
                if dd == 1 {
                    let tmp = -s_off;
                    s_off = -e_off;
                    e_off = tmp;
                    p = e + offset;
                }
            }
        } else {
            dd = if d == "-" || d == "1" { 1 } else { 0 };
        }
        let ci = match out.iter().position(|x| x.0 == c) {
            Some(k) => k,
            None => {
                out.push((c.clone(), [Vec::new(), Vec::new()]));
                ids.push(HashMap::new());
                out.len() - 1
            }
        };
        let cls = if dir_flag > 0.0 { dd as usize } else { 0 };
        let entry = RelEntry {
            id: id.clone(),
            p,
            d: dd,
            s: s_off,
            e: e_off,
        };
        // a repeated ID replaces the earlier entry
        match ids[ci].get(&id) {
            Some(&(k, at)) if k == cls => out[ci].1[cls][at] = entry,
            _ => {
                ids[ci].insert(id, (cls, out[ci].1[cls].len()));
                out[ci].1[cls].push(entry);
            }
        }
    }
    out
}

/// The `annotateRelativePosition.pl` command (annotateInteractions.pl runs it).
pub fn annotate_relative_position_cmd(args: &[String]) {
    if args.len() < 2 {
        eprint!(
            "\n\t<tag file 1> <tag file 2> [nostrand=0,same direction=1]\n\
\tIf position file, add \",\" and offset to center (i.e. pos.file,-2000)\n\
\tIf no offset is given (i.e. \"pos.file, \"), then the midpoint is used\n\n"
        );
        exit(0);
    }
    let dir_flag = args.get(2).map(|s| num(s)).unwrap_or(0.0);
    let query = read_rel(&args[0], dir_flag);
    let target = read_rel(&args[1], dir_flag);
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    for (c, qd) in &query {
        let Some((_, td)) = target.iter().find(|x| &x.0 == c) else {
            continue;
        };
        for d in 0..2 {
            let mut q: Vec<&RelEntry> = qd[d].iter().collect();
            if q.is_empty() {
                continue;
            }
            q.sort_by(|a, b| a.p.total_cmp(&b.p));
            let mut t: Vec<&RelEntry> = td[d].iter().collect();
            if t.is_empty() {
                continue;
            }
            t.sort_by(|a, b| a.p.total_cmp(&b.p));
            let nt = t.len();
            let mut t_index = 0usize;
            for qe in &q {
                let qpos = qe.p;
                let qdir = qe.d;
                let (mut low, mut high) = (qpos + qe.s, qpos + qe.e);
                if qdir == 1 {
                    low = qpos - qe.e;
                    high = qpos - qe.s;
                }
                let mut num_peaks = 0;
                let mut peak_pos: Vec<(f64, [i32; 2])> = Vec::new();
                let mut add = |off: f64, same: bool| {
                    let k = if same { 0 } else { 1 };
                    match peak_pos.iter_mut().find(|x| x.0 == off) {
                        Some(x) => x.1[k] += 1,
                        None => {
                            let mut z = [0, 0];
                            z[k] += 1;
                            peak_pos.push((off, z));
                        }
                    }
                };
                let mut reset = t_index;
                let mut best = t_index;
                let mut tpos = t[t_index].p;
                let mut tdir = t[t_index].d;
                let mut best_dist = (qpos - tpos).abs();
                while tpos < qpos {
                    best_dist = (qpos - tpos).abs();
                    best = t_index;
                    t_index += 1;
                    if tpos > low {
                        num_peaks += 1;
                        let mut off = tpos - qpos;
                        if qdir == 1 {
                            off = -off;
                        }
                        add(off, tdir == qdir);
                    } else {
                        reset += 1;
                    }
                    if t_index >= nt {
                        break;
                    }
                    tpos = t[t_index].p;
                    tdir = t[t_index].d;
                }
                if t_index < nt {
                    let dist = (qpos - tpos).abs();
                    if dist < best_dist {
                        best = t_index;
                    }
                    let mut k = t_index;
                    while k < nt {
                        let tp = t[k].p;
                        let tdd = t[k].d;
                        if tp < high {
                            num_peaks += 1;
                            let mut off = tp - qpos;
                            if qdir == 1 {
                                off = -off;
                            }
                            add(off, tdd == qdir);
                        } else {
                            break;
                        }
                        k += 1;
                    }
                }
                t_index = reset;
                if t_index > 0 {
                    t_index -= 1;
                }
                let bt = t[best];
                let mut dist = bt.p - qpos;
                if qdir == 1 {
                    dist = -dist;
                }
                let rel = if qdir == bt.d { '+' } else { '-' };
                let _ = write!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t",
                    qe.id,
                    bt.id,
                    f(dist),
                    bt.d,
                    num_peaks,
                    rel
                );
                peak_pos.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (k, (off, z)) in peak_pos.iter().enumerate() {
                    if k > 0 {
                        let _ = write!(out, ",");
                    }
                    let v1 = if z[0] < 1 {
                        "NA".to_string()
                    } else {
                        z[0].to_string()
                    };
                    let v2 = if z[1] < 1 {
                        "NA".to_string()
                    } else {
                        z[1].to_string()
                    };
                    let _ = write!(out, "{}={}|{}", f(*off), v1, v2);
                }
                let _ = writeln!(out);
            }
        }
    }
    let _ = out.flush();
}

// ---------------------------------------------------------------- annotateInteractions.pl

#[derive(Clone, Default)]
struct HicStat {
    v1: String,
    v2: String,
    v: String,
    z: String,
    lp: String,
    ex: String,
}

#[derive(Clone, Default)]
struct Inter {
    name: String,
    c1: String,
    s1: String,
    e1: String,
    d1: String,
    v1: String,
    c2: String,
    s2: String,
    e2: String,
    d2: String,
    v2: String,
    /// "interchromosomal" or the distance
    dist: String,
    v: String,
    ex: String,
    z: String,
    lp: String,
    th: String,
    og: String,
    hic: Vec<(String, HicStat)>,
    hub1: Option<String>,
    hub2: Option<String>,
    annstr1: Option<String>,
    annstr2: Option<String>,
    a1: Vec<usize>,
    a2: Vec<usize>,
    sets: Vec<String>,
    link_str: Option<String>,
    md1: Option<String>,
    md2: Option<String>,
}

/// A set of interactions ($interactions): indexes into the arena, in the
/// order they were read.
#[derive(Clone, Default)]
struct ISet {
    ids: Vec<usize>,
    by_name: HashMap<String, usize>,
}

impl ISet {
    fn push(&mut self, name: &str, k: usize) {
        if self.by_name.insert(name.to_string(), k).is_none() {
            self.ids.push(k);
        }
    }
    fn subset(&self, arena: &[Inter], keep: impl Fn(&Inter) -> bool) -> ISet {
        let mut s = ISet::default();
        for &k in &self.ids {
            if keep(&arena[k]) {
                s.push(&arena[k].name, k);
            }
        }
        s
    }
}

struct PeakEnr {
    name: String,
    sname: String,
    enrichment: String,
    log_ratio: String,
    t1: usize,
    t2: usize,
}

/// Statistics.pm's betacf/logbetai (Perl versions: 100 iterations).
fn betacf_pl(a: f64, b: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1.0e-30;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=100 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let mut aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 3.0e-7 {
            break;
        }
    }
    h
}

fn logbetai_pl(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 || x >= 1.0 {
        eprintln!(
            "variable x has invalid value in function logbetai (x={})",
            f(x)
        );
    }
    let g = crate::stats::gammln;
    let bt = g(a + b) - g(a) - g(b) + a * x.ln() + b * (1.0 - x).ln();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt + betacf_pl(a, b, x).ln() - a.ln()
    } else {
        (1.0 - bt.exp() * betacf_pl(b, a, 1.0 - x) / b).ln()
    }
}

/// Statistics::logbinomial / ilogbinomial; None is Perl's integer 0.
fn logbinomial_pl(n: f64, k: f64, r: f64, big_n: f64, inverse: bool) -> Option<f64> {
    let mut r = r;
    if r < 1.0 / big_n {
        r = 1.0 / big_n;
    }
    if r > (big_n - 1.0) / big_n {
        r = (big_n - 1.0) / big_n;
    }
    let (r, k) = if inverse { (1.0 - r, n - k) } else { (r, k) };
    if k == 0.0 {
        return None;
    }
    Some(logbetai_pl(k, n - k + 1.0, r))
}

/// checkInt: true when the text is not made of [-+\d.] only.
fn check_int(s: &str) -> bool {
    s.is_empty()
        || !s
            .bytes()
            .all(|b| b.is_ascii_digit() || b == b'-' || b == b'+' || b == b'.')
}

fn annotate_interactions_usage() -> ! {
    eprint!(
        "\n\tUsage: annotateInteractions.pl <interaction file> <genome version> <output directory>\n\
\t\t\t[additional options]\n\
\n\tGeneral Options:\n\
\t\t-res <#> (Resolution of analysis, default: auto detect)\n\
\t\t-hubCount <#> (Minimum number of interactions to define a hub, default: 5)\n\
\t\t-skipann (skip all endpoint annotations)\n\
\t\t-noann (skip detailed annotation of endpoints)\n\
\t\t-washu (create Wash U Epigenome Browser output files: outDirName.bed.gz and tbi)\n\
\t\t-cpu # (number of cores to use)\n\
\n\tFiltering Options:\n\
\t\t-minDist <#> (filter out interactions spaced less than # bp - set high for only interchr)\n\
\t\t-maxDist <#> (filter out interactions spaced more than # bp, will remove interchr)\n\
\t\t-pvalue <#> (filter out interactions with p-value greater than #)\n\
\t\t\t-dpvalue <#> (filter out interactions with p-value (vs bg) greater than #)\n\
\t\t-zscore <#> (filter out interactions with zscore less than #)\n\
\t\t\t-dzscore <#> (filter out interactions with zscore (vs bg) less than #)\n\
\t\t-filter <peakfile> (only look at interactions with endpoints in peakfile)\n\
\t\t\t-filter2 <peakfile2> (only look at interactions connecting -filter and -filter2 peak files)\n\
\t\t-ctcf <CTCF peakfile> <CTCF motif> (calculated directionality stats)\n\
\n\tEnrichment Options:\n\
\t\t-p <peak file 1> [peak file 2] ... (Check overlap with peak files)\n\
\n\tAssessing Interactions across Hi-C Experiments:\n\
\t\t-d <Hi-C TagDirectory> [2nd Hi-C TagDirectory] ...\n\
\n\tSpecial Operations:\n\
\t\t-circos (Convert interactions to circos interactions format - stdout)\n\
\t\t-i <interaction file2> [interaction file3] ... (Compare 1st file interactions to these)\n\
\t\t-connect <peakFile1> <peakFile2> (returns association table between sets of peaks)\n\
\t\t-pout (Convert interactions to a non-redundant peak file, sent to stdout)\n\
\n\tSpecifying Background (i.e. regions used to find interactions - default: whole genome)\n\
\t\t-gsize <#> (size of genome, default: 2e9)\n\
\t\t-pos chrN:XXX-YYY (specific, continuous region)\n\
\t\t-bgp <peak file> (peak file)\n\
\n"
    );
    exit(0);
}

/// annotateInteractions.pl's state (the script's globals).
struct Ai {
    arena: Vec<Inter>,
    genome: String,
    res: f64,
    /// $res as Perl would print it (the -res text while it holds that)
    res_text: String,
    halfres: f64,
    out_dir: String,
    interaction_file: String,
    interaction_header: String,
    num_lines: usize,
    min_dist: f64,
    max_dist: f64,
    pvalue: f64,
    zscore: f64,
    dpvalue: f64,
    dzscore: f64,
    bg_chr: String,
    bg_start: String,
    bg_end: String,
    rmpreprob: bool,
    peak_files: Vec<String>,
    hic_dirs: Vec<String>,
    gsize_opt: String,
    rand: String,
    tmp1: String,
    tmp2: String,
    tmp3: String,
    tmp4: String,
    tmp5: String,
    left: String,
    right: String,
    int_peak: String,
    bg_chopped: String,
    ann_options: String,
    exe: String,
}

impl Ai {
    /// Runs a command line as Perl's backticks do, with homer-rs standing for
    /// the HOMER programs; stdout is returned.
    fn bt(&self, cmd: &str) -> String {
        backtick(&cmd.replace("@RS@", &self.exe))
    }

    fn read_interactions(&mut self, file: &str, add: Option<(&ISet, &str)>) -> ISet {
        if let Some((_, dir)) = add {
            eprintln!("\tAdding interaction information for {}...\n", dir);
        }
        let Ok(_) = File::open(file) else {
            eprintln!("Could not open interaction file ({})!!!", file);
            exit(2);
        };
        let mut set = ISet::default();
        let mut uniq: HashMap<String, usize> = HashMap::new();
        let (mut total, mut n) = (0.0, 0.0);
        let mut total_ints = 0;
        let mut location_filtered = 0;
        let mut preprob = 0;
        for (count, og) in lines(file).into_iter().enumerate() {
            let count = count + 1;
            let line = split_tab(&og);
            let mut name = get(&line, 0).to_string();
            if let Some((ints, _)) = add {
                if !ints.by_name.contains_key(&name) {
                    continue;
                }
            }
            let chr1 = get(&line, 2).to_string();
            let (start1, end1) = (get(&line, 3), get(&line, 4));
            let mut strand1 = get(&line, 5).to_string();
            let v1 = get(&line, 6).to_string();
            let chr2 = get(&line, 8).to_string();
            let (start2, end2) = (get(&line, 9), get(&line, 10));
            let mut strand2 = get(&line, 11).to_string();
            let v2 = if line.len() > 12 {
                line[12].to_string()
            } else {
                "0".into()
            };
            let v = if line.len() > 14 {
                line[14].to_string()
            } else {
                "1".into()
            };
            let expected = if line.len() > 15 {
                line[15].to_string()
            } else {
                "1".into()
            };
            if count == 1 {
                self.num_lines = line.len();
                if check_int(start1) || check_int(end1) || check_int(start2) || check_int(end2) {
                    self.interaction_header = og.clone();
                    continue;
                } else {
                    self.interaction_header.clear();
                }
            }
            if !self.bg_chr.is_empty() {
                let (bs, be) = (num(&self.bg_start), num(&self.bg_end));
                if self.bg_chr != chr1
                    || self.bg_chr != chr2
                    || num(end1) < bs
                    || num(end2) < bs
                    || num(start1) > be
                    || num(start2) > be
                {
                    location_filtered += 1;
                    continue;
                }
            }
            if check_int(start1) || check_int(end1) || check_int(start2) || check_int(end2) {
                continue;
            }
            total += (num(end2) - num(start2)) + (num(end1) - num(start1));
            n += 2.0;
            for s in [&mut strand1, &mut strand2] {
                if s == "0" {
                    *s = "+".into();
                } else if s == "1" {
                    *s = "-".into();
                }
            }
            let m1 = floor2(num(start1), num(end1));
            let m2 = floor2(num(start2), num(end2));
            let dist = if chr1 == chr2 {
                let d = (m1 - m2).abs();
                if d < self.min_dist {
                    continue;
                }
                if self.max_dist > 0.0 && d > self.max_dist {
                    continue;
                }
                f(d)
            } else {
                if self.max_dist > 0.0 {
                    continue;
                }
                "interchromosomal".to_string()
            };
            if set.by_name.contains_key(&name) {
                let u = uniq.entry(name.clone()).or_insert(0);
                *u += 1;
                name = format!("{}-{}", name, u);
            }
            let zscore = if line.len() > 16 {
                line[16].to_string()
            } else {
                "0".into()
            };
            let logp = if line.len() > 17 {
                line[17].to_string()
            } else {
                "0".into()
            };
            let dlogp = if line.len() > 25 {
                line[25].to_string()
            } else {
                "NA".into()
            };
            let dzscore = if line.len() > 26 {
                line[26].to_string()
            } else {
                "NA".into()
            };
            let thickness = line.last().copied().unwrap_or("").to_string();
            if self.rmpreprob
                && ((chr1 == "chr7" && chr2 == "chr12") || (chr2 == "chr7" && chr1 == "chr12"))
            {
                preprob += 1;
                continue;
            }
            if let Some((ints, dir)) = add {
                let k = ints.by_name[&name];
                let st = HicStat {
                    v1,
                    v2,
                    v,
                    z: zscore,
                    lp: logp,
                    ex: expected,
                };
                let h = &mut self.arena[k].hic;
                match h.iter_mut().find(|x| x.0 == dir) {
                    Some(x) => x.1 = st,
                    None => h.push((dir.to_string(), st)),
                }
            } else {
                if logp != "NA" && num(&logp) > self.pvalue.ln() {
                    continue;
                }
                if zscore != "NA" && num(&zscore) < self.zscore {
                    continue;
                }
                if dlogp != "NA" && num(&dlogp) > self.dpvalue.ln() {
                    continue;
                }
                if dzscore != "NA" && num(&dzscore) < self.dzscore {
                    continue;
                }
                let it = Inter {
                    name: name.clone(),
                    c1: chr1,
                    s1: start1.to_string(),
                    e1: end1.to_string(),
                    d1: strand1,
                    v1,
                    c2: chr2,
                    s2: start2.to_string(),
                    e2: end2.to_string(),
                    d2: strand2,
                    v2,
                    dist,
                    v,
                    ex: expected,
                    z: zscore,
                    lp: logp,
                    th: thickness,
                    og: og.clone(),
                    ..Default::default()
                };
                let k = self.arena.len();
                self.arena.push(it);
                set.push(&name, k);
                total_ints += 1;
            }
        }
        if add.is_some() {
            return set;
        }
        if n > 0.0 {
            self.res = total / n;
            self.res_text = f(self.res);
        }
        if self.rmpreprob {
            eprintln!("\tpreproB interactions: {}", preprob);
        }
        if !self.bg_chr.is_empty() {
            eprintln!(
                "\t{} interactions filtered for not being within {}:{}-{}",
                location_filtered, self.bg_chr, self.bg_start, self.bg_end
            );
        }
        eprintln!(
            "\tFound {} (estimated resolution: {})",
            total_ints, self.res_text
        );
        set
    }

    /// annotateRelativePosition.pl of an endpoint file against the merged
    /// endpoint peaks: (query id, target id) pairs.
    fn rel_pairs(&self, a: &str, b: &str) -> Vec<(String, String, String)> {
        self.bt(&format!(
            "'@RS@' annotateRelativePosition.pl \"{}\", \"{}\", > \"{}\"",
            a, b, self.tmp3
        ));
        let v = lines(&self.tmp3)
            .iter()
            .map(|l| {
                let x = split_tab(l);
                (
                    get(&x, 0).to_string(),
                    get(&x, 1).to_string(),
                    get(&x, 2).to_string(),
                )
            })
            .collect();
        v
    }

    fn print_interaction_peaks(&mut self, set: &ISet) {
        let mut o1 = create(&self.left);
        let mut o2 = create(&self.right);
        for &k in &set.ids {
            let it = &self.arena[k];
            let _ = writeln!(
                o1,
                "{}\t{}\t{}\t{}\t{}",
                it.name, it.c1, it.s1, it.e1, it.d1
            );
            let _ = writeln!(
                o2,
                "{}\t{}\t{}\t{}\t{}",
                it.name, it.c2, it.s2, it.e2, it.d2
            );
        }
        let _ = o1.flush();
        let _ = o2.flush();
        drop(o1);
        drop(o2);
        self.bt(&format!(
            "'@RS@' mergePeaks -d {} \"{}\" \"{}\" > \"{}\" 2> /dev/null",
            self.res_text, self.left, self.right, self.int_peak
        ));
        let mut hubs: HashMap<String, String> = HashMap::new();
        for l in lines(&self.int_peak) {
            let line = split_tab(&l);
            let v = if line.len() > 7 {
                line[7].to_string()
            } else {
                "1".into()
            };
            hubs.insert(get(&line, 0).to_string(), v);
        }
        for side in 0..2 {
            let q = if side == 0 {
                self.left.clone()
            } else {
                self.right.clone()
            };
            let ip = self.int_peak.clone();
            for (qid, tid, _) in self.rel_pairs(&q, &ip) {
                let v = hubs.get(&tid).cloned().unwrap_or_else(|| "1".into());
                if let Some(&k) = set.by_name.get(&qid) {
                    if side == 0 {
                        self.arena[k].hub1 = Some(v);
                    } else {
                        self.arena[k].hub2 = Some(v);
                    }
                }
            }
        }
        let _ = std::fs::remove_file(&self.tmp3);
    }

    /// The first column of `<prefix>.coBoundBy1.txt` from mergePeaks -cobound 1.
    fn cobound(&self, d: &str, a: &str, b: &str, prefix: &str) -> Vec<Vec<String>> {
        self.bt(&format!(
            "'@RS@' mergePeaks -d {} -cobound 1 \"{}\" \"{}\" -prefix \"{}\" 2> /dev/null",
            d, a, b, prefix
        ));
        lines(&format!("{}.coBoundBy1.txt", prefix))
            .iter()
            .map(|l| split_tab(l).iter().map(|s| s.to_string()).collect())
            .collect()
    }

    fn filter_interactions(&mut self, set: &ISet, bg: &str) -> ISet {
        self.bt(&format!(
            "'@RS@' chopify.pl \"{}\" {} > \"{}\" 2> /dev/null",
            bg, self.res_text, self.bg_chopped
        ));
        let r = self.res_text.clone();
        let mut present: HashMap<String, i32> = HashMap::new();
        for l in self.cobound(&r, &self.left, &self.bg_chopped, &self.tmp2) {
            present.insert(l.first().cloned().unwrap_or_default(), 1);
        }
        for l in self.cobound(&r, &self.right, &self.bg_chopped, &self.tmp2) {
            *present
                .entry(l.first().cloned().unwrap_or_default())
                .or_insert(0) += 1;
        }
        let _ = std::fs::remove_file(format!("{}.coBoundBy0.txt", self.tmp2));
        let _ = std::fs::remove_file(format!("{}.coBoundBy1.txt", self.tmp2));
        let out = set.subset(&self.arena, |it| present.get(&it.name) == Some(&2));
        eprintln!("\tKept 0/0 that overlapped with peaks in {}", bg);
        out
    }

    fn filter_peak_interactions(&mut self, set: &ISet, f1: &str, f2: &str) -> ISet {
        let r = self.res_text.clone();
        // L1, L2, R1, R2
        let mut score: HashMap<String, [bool; 4]> = HashMap::new();
        let mark = |score: &mut HashMap<String, [bool; 4]>, rows: Vec<Vec<String>>, k: usize| {
            for l in rows {
                score
                    .entry(l.first().cloned().unwrap_or_default())
                    .or_default()[k] = true;
            }
        };
        let chop = |me: &Ai, file: &str| {
            me.bt(&format!(
                "'@RS@' chopify.pl \"{}\" {} > \"{}\" 2> /dev/null",
                file, r, me.tmp3
            ));
        };
        let rm = |me: &Ai| {
            let _ = std::fs::remove_file(format!("{}.coBoundBy0.txt", me.tmp2));
            let _ = std::fs::remove_file(format!("{}.coBoundBy1.txt", me.tmp2));
            let _ = std::fs::remove_file(&me.tmp3);
        };
        chop(self, f1);
        mark(
            &mut score,
            self.cobound(&r, &self.left, &self.tmp3, &self.tmp2),
            0,
        );
        mark(
            &mut score,
            self.cobound(&r, &self.right, &self.tmp3, &self.tmp2),
            2,
        );
        rm(self);
        if f2.is_empty() {
            for &k in &set.ids {
                let e = score.entry(self.arena[k].name.clone()).or_default();
                e[1] = true;
                e[3] = true;
            }
        } else {
            chop(self, f2);
            mark(
                &mut score,
                self.cobound(&r, &self.left, &self.tmp3, &self.tmp2),
                1,
            );
            mark(
                &mut score,
                self.cobound(&r, &self.right, &self.tmp3, &self.tmp2),
                3,
            );
            rm(self);
        }
        let out = set.subset(&self.arena, |it| {
            let s = score.get(&it.name).copied().unwrap_or_default();
            (s[0] && s[3]) || (s[1] && s[2])
        });
        let n = if f2.is_empty() { "genome" } else { f2 };
        eprintln!(
            "\tKept {}/{} that connect from {} to {}",
            out.ids.len(),
            set.ids.len(),
            f1,
            n
        );
        out
    }

    fn header_line(&self) -> String {
        if !self.interaction_header.is_empty() {
            return self.interaction_header.clone();
        }
        let mut s = String::from(
            "Interaction\tPeakID(1)\tchr(1)\tstart(1)\tend(1)\tstrand(1)\tTotal Reads(1)\tPeakID(2)\tchr(2)\tstart(2)\tend(2)\tstrand(2)\tTotal Reads(2)\tDistance\tInteraction Reads\tExpected Reads\tZ-score\tLogP\tFDR",
        );
        for _ in 17..self.num_lines {
            s.push_str("\tdata");
        }
        s
    }

    fn sorted(&self, set: &ISet) -> Vec<usize> {
        let mut v = set.ids.clone();
        v.sort_by(|&a, &b| {
            let (x, y) = (&self.arena[a], &self.arena[b]);
            num(&x.lp)
                .partial_cmp(&num(&y.lp))
                .unwrap_or(std::cmp::Ordering::Equal)
                .then(
                    num(&y.v)
                        .partial_cmp(&num(&x.v))
                        .unwrap_or(std::cmp::Ordering::Equal),
                )
        });
        v
    }

    fn hic_cols(&self, it: &Inter, dirs: &[String], out: &mut String) {
        for d in dirs {
            match it.hic.iter().find(|x| &x.0 == d) {
                Some((_, dd)) => {
                    let lr = ((0.5 + num(&dd.v)) / (num(&dd.ex) + 0.5)).ln() / 2f64.ln();
                    out.push_str(&format!(
                        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        dd.v1,
                        dd.v2,
                        dd.v,
                        dd.ex,
                        f(lr),
                        dd.z,
                        dd.lp
                    ));
                }
                None => out.push_str("\t\t\t\t\t\t"),
            }
        }
    }

    fn ucsc(it: &Inter) -> String {
        if it.c1 != it.c2 {
            format!(
                "{}:{}-{}|{}:{}-{}",
                it.c1, it.s1, it.e1, it.c2, it.s2, it.e2
            )
        } else {
            let mut low = &it.s1;
            if num(&it.s2) < num(low) {
                low = &it.s2;
            }
            let high = &it.e1;
            if num(&it.e2) > num(high) {
                low = &it.e2;
            }
            format!("{}:{}-{}", it.c1, low, high)
        }
    }

    fn print_interactions(&self, set: &ISet, file: &str, dirs: &[String]) {
        let mut s = self.header_line();
        for d in dirs {
            s.push_str(&format!(
                "\t{d} Total Reads(1)\t{d} Total Reads(2)\t{d} Interaction Reads\t{d} Expected Reads\t{d} Log2 Ratio\t{d} Z-score\t{d} LogP"
            ));
        }
        s.push_str("\tUCSC location\n");
        for k in self.sorted(set) {
            let it = &self.arena[k];
            s.push_str(&it.og);
            self.hic_cols(it, dirs, &mut s);
            s.push('\t');
            s.push_str(&Self::ucsc(it));
            s.push('\n');
        }
        let _ = std::fs::write(file, s);
    }

    fn print_interaction_annotation(&self, set: &ISet, dirs: &[String]) {
        let file = format!("{}/interactionAnnotation.txt", self.out_dir);
        let mut s = self.header_line();
        s.push_str("\tTotal Number of Significant Interactions at region(1)\tTotal Number of Significant Interactions at region(2)");
        s.push_str("\tAnnotation(1)\tDetailed Annotation(1)\tDistance to TSS(1)\tNearest PromoterID(1)\tGene Name(1)\tGene Alias(1)\tGene Description(1)");
        s.push_str("\tAnnotation(2)\tDetailed Annotation(2)\tDistance to TSS(2)\tNearest PromoterID(2)\tGene Name(2)\tGene Alias(2)\tGene Description(2)");
        if !self.peak_files.is_empty() {
            s.push_str("\tPeak Links");
        }
        for d in dirs {
            s.push_str(&format!(
                "\t{d} Total Reads(1)\t{d} Total Reads(2)\t{d} Interaction Reads\t{d} Expected Reads\t{d} Log2 Ratio\t{d} Z-score\t{d} LogP"
            ));
        }
        s.push_str("\tUCSC location\n");
        let na = "NA\tNA\tNA\tNA\tNA\tNA\tNA";
        for k in self.sorted(set) {
            let it = &self.arena[k];
            s.push_str(&it.og);
            s.push('\t');
            s.push_str(it.hub1.as_deref().unwrap_or("1"));
            s.push('\t');
            s.push_str(it.hub2.as_deref().unwrap_or("1"));
            s.push('\t');
            s.push_str(it.annstr1.as_deref().unwrap_or(na));
            s.push('\t');
            s.push_str(it.annstr2.as_deref().unwrap_or(na));
            if !self.peak_files.is_empty() {
                s.push('\t');
                s.push_str(it.link_str.as_deref().unwrap_or(""));
            }
            self.hic_cols(it, dirs, &mut s);
            s.push('\t');
            s.push_str(&Self::ucsc(it));
            s.push('\n');
        }
        let _ = std::fs::write(file, s);
    }

    fn print_interactions_bed(&self, set: &ISet, file: &str) {
        let mut s = format!("track name=\"{}\"\n", self.interaction_file);
        let clip = |x: &str| -> String {
            if num(x) < 0.0 {
                "0".into()
            } else {
                x.to_string()
            }
        };
        for k in self.sorted(set) {
            let it = &self.arena[k];
            let score = f(num(&it.lp) * -10.0);
            let (start, end, start2, end2) =
                (clip(&it.s1), clip(&it.e1), clip(&it.s2), clip(&it.e2));
            let (ns, ne, ns2, ne2) = (num(&start), num(&end), num(&start2), num(&end2));
            if it.c1 == it.c2 {
                if num(&it.s1) <= num(&it.s2) {
                    s.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0",
                        it.c1, start, end2, it.name, score, it.d1, start, start
                    ));
                    if num(&it.e1) < num(&it.s2) {
                        s.push_str(&format!(
                            "\t2\t{},{}\t0,{}\n",
                            f(ne - ns),
                            f(ne2 - ns2),
                            f(ns2 - ns)
                        ));
                    } else {
                        s.push_str(&format!("\t1\t{},\t0\n", f(ne2 - ns)));
                    }
                } else {
                    s.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0",
                        it.c1, start2, end, it.name, score, it.d2, start2, start2
                    ));
                    if num(&it.e2) < num(&it.s1) {
                        s.push_str(&format!(
                            "\t2\t{},{}\t0,{}\n",
                            f(ne2 - ns2),
                            f(ne - ns),
                            f(ns - ns2)
                        ));
                    } else {
                        s.push_str(&format!("\t1\t{},\t0\n", f(ne - ns2)));
                    }
                }
            } else {
                s.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0\t1\t{}\t0\n",
                    it.c1,
                    start,
                    end,
                    it.name,
                    score,
                    it.d1,
                    start,
                    start,
                    f(ne - ns)
                ));
                s.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0\t1\t{}\t0\n",
                    it.c2,
                    start2,
                    end2,
                    it.name,
                    score,
                    it.d2,
                    start2,
                    start2,
                    f(ne2 - ns2)
                ));
            }
        }
        let _ = std::fs::write(file, s);
    }

    fn make_peak_bedgraph(&self, set: &ISet, file: &str, track: &str, hub: f64) {
        let mut chrs: Vec<String> = Vec::new();
        let mut diff: HashMap<String, Vec<(String, f64)>> = HashMap::new();
        let mut last_pos: HashMap<String, f64> = HashMap::new();
        let add = |diff: &mut HashMap<String, Vec<(String, f64)>>, c: &str, p: &str, v: f64| {
            let e = diff.get_mut(c).unwrap();
            match e.iter_mut().find(|x| x.0 == p) {
                Some(x) => x.1 += v,
                None => e.push((p.to_string(), v)),
            }
        };
        for &k in &set.ids {
            let it = &self.arena[k];
            if !diff.contains_key(&it.c1) {
                diff.insert(it.c1.clone(), Vec::new());
                chrs.push(it.c1.clone());
                last_pos.insert(it.c1.clone(), 0.0);
            }
            add(&mut diff, &it.c1, &it.s1, 1.0);
            let lp = last_pos.get_mut(&it.c1).unwrap();
            if num(&it.s1) > *lp {
                *lp = num(&it.s1);
            }
            add(&mut diff, &it.c1, &it.e1, -1.0);
            if !diff.contains_key(&it.c2) {
                diff.insert(it.c2.clone(), Vec::new());
                chrs.push(it.c2.clone());
            }
            match last_pos.get_mut(&it.c2) {
                None => {
                    last_pos.insert(it.c2.clone(), num(&it.s2));
                }
                Some(lp) => {
                    if num(&it.s2) > *lp {
                        *lp = num(&it.s2);
                    }
                }
            }
            add(&mut diff, &it.c2, &it.s2, 1.0);
            add(&mut diff, &it.c2, &it.e2, -1.0);
        }
        let mut out = String::new();
        let mut peaks = String::new();
        out.push_str(&format!("track name=\"{}\" type=bedGraph\n", track));
        for c in &chrs {
            let mut pos = diff[c].clone();
            pos.sort_by(|a, b| num(&a.0).total_cmp(&num(&b.0)));
            let mut value = 0.0;
            let mut above = false;
            let mut max = 0.0;
            let mut st = String::new();
            let lastp = last_pos.get(c).copied().unwrap_or(0.0);
            for i in 0..pos.len().saturating_sub(1) {
                value += pos[i].1;
                if num(&pos[i].0) > lastp {
                    break;
                }
                out.push_str(&format!(
                    "{}\t{}\t{}\t{}\n",
                    c,
                    pos[i].0,
                    pos[i + 1].0,
                    f(value)
                ));
                if value > hub {
                    above = true;
                    if value > max {
                        max = value;
                        st = format!(
                            "{}-{}\t{}\t{}\t{}\t+\t{}\n",
                            c,
                            pos[i].0,
                            c,
                            pos[i].0,
                            pos[i + 1].0,
                            f(value)
                        );
                    }
                } else {
                    if above {
                        peaks.push_str(&st);
                    }
                    above = false;
                    max = 0.0;
                    st.clear();
                }
            }
        }
        let _ = std::fs::write(file, out);
        let _ = std::fs::write(format!("{}.peaks", file), peaks);
    }

    fn intersecting(&self, s1: &ISet, s2: &ISet, tol: f64) -> (ISet, usize) {
        let norm = |set: &ISet| -> Vec<(usize, String, f64, String, f64)> {
            let mut v: Vec<(usize, String, f64, String, f64)> = set
                .ids
                .iter()
                .map(|&k| {
                    let it = &self.arena[k];
                    let (mut c1, mut c2) = (it.c1.clone(), it.c2.clone());
                    let mut p1 = (num(&it.s1) + num(&it.e1)) / 2.0;
                    let mut p2 = (num(&it.s2) + num(&it.e2)) / 2.0;
                    if c1 > c2 || (c1 == c2 && p1 > p2) {
                        std::mem::swap(&mut c1, &mut c2);
                        std::mem::swap(&mut p1, &mut p2);
                    }
                    (k, c1, p1, c2, p2)
                })
                .collect();
            v.sort_by(|a, b| a.1.cmp(&b.1).then(a.2.total_cmp(&b.2)));
            v
        };
        let set1 = norm(s1);
        let set2 = norm(s2);
        let mut i2 = 0;
        let mut c1 = std::collections::HashSet::new();
        let mut c2 = std::collections::HashSet::new();
        for a in &set1 {
            while i2 < set2.len()
                && (set2[i2].1 < a.1 || (set2[i2].1 == a.1 && set2[i2].2 < a.2 - tol))
            {
                i2 += 1;
            }
            if i2 == set2.len() {
                break;
            }
            for b in &set2[i2..] {
                let d1 = (b.2 - a.2).abs();
                if b.1 != a.1 || d1 > tol {
                    break;
                }
                let d2 = (b.4 - a.4).abs();
                if b.3 == a.3 && d2 < tol {
                    c1.insert(a.0);
                    c2.insert(b.0);
                }
            }
        }
        let out = s1.subset(&self.arena, |it| {
            s1.by_name.get(&it.name).is_some_and(|k| c1.contains(k))
        });
        (out, c2.len())
    }
}

/// The `annotateInteractions.pl` command.
pub fn annotate_interactions_cmd(args: &[String]) {
    if args.len() < 3 {
        annotate_interactions_usage();
    }
    let rand = rand_str();
    let mut ai = Ai {
        arena: Vec::new(),
        genome: args[1].clone(),
        res: -1.0,
        res_text: String::new(),
        halfres: 0.0,
        out_dir: args[2].clone(),
        interaction_file: args[0].clone(),
        interaction_header: String::new(),
        num_lines: 0,
        min_dist: -1.0,
        max_dist: -1.0,
        pvalue: 1e10,
        zscore: -1e10,
        dpvalue: 1e10,
        dzscore: -1e10,
        bg_chr: String::new(),
        bg_start: "-1e10".into(),
        bg_end: "1e10".into(),
        rmpreprob: false,
        peak_files: Vec::new(),
        hic_dirs: Vec::new(),
        gsize_opt: String::new(),
        tmp1: format!("{}.1.tmp", rand),
        tmp2: format!("{}.2.tmp", rand),
        tmp3: format!("{}.3.tmp", rand),
        tmp4: format!("{}.4.tmp", rand),
        tmp5: format!("{}.5.tmp", rand),
        left: format!("{}.left.tmp", rand),
        right: format!("{}.right.tmp", rand),
        int_peak: format!("{}.intpeaks.tmp", rand),
        bg_chopped: format!("{}.bgChopped.tmp", rand),
        rand,
        ann_options: String::new(),
        exe: self_exe().to_string_lossy().to_string(),
    };
    let mut res_s = "-1".to_string();
    let mut ann_flag = true;
    let mut pout = false;
    let mut ctcf_peaks = String::new();
    let mut ctcf_motif = String::new();
    let mut num_cpus = "1".to_string();
    let mut washu = false;
    let mut hub_count = "5".to_string();
    let mut bgp = String::new();
    let mut circos = false;
    let mut gsize = "default".to_string();
    let mut filter1 = String::new();
    let mut filter2 = String::new();
    let mut max_dist_s = "-1".to_string();
    let mut min_dist_s = "-1".to_string();
    let mut pvalue_s = "1e10".to_string();
    let mut zscore_s = "-1e10".to_string();
    let mut connect: Option<(String, String)> = None;
    let mut int_files: Vec<String> = Vec::new();
    let mut i = 3;
    let val = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    'opts: while i < args.len() {
        match args[i].as_str() {
            "-res" => res_s = val(&mut i),
            "-noann" => ai.ann_options.push_str(" -noann "),
            "-skipann" => ann_flag = false,
            "-pout" => pout = true,
            "-ctcf" => {
                ctcf_peaks = val(&mut i);
                ctcf_motif = val(&mut i);
            }
            "-pvalue" => pvalue_s = val(&mut i),
            "-cpu" => num_cpus = val(&mut i),
            "-washu" => washu = true,
            "-dpvalue" => ai.dpvalue = num(&val(&mut i)),
            "-hubCount" => hub_count = val(&mut i),
            "-zscore" => zscore_s = val(&mut i),
            "-dzscore" => ai.dzscore = num(&val(&mut i)),
            "-cytoscape" => {}
            "-rmpreproB" => ai.rmpreprob = true,
            "-bgp" => bgp = val(&mut i),
            "-pos" => {
                // HomerConfig::parseUCSCStr
                let v = val(&mut i).replace(',', "");
                let (mut c, mut s, mut e) = (String::new(), String::new(), String::new());
                if let Some(k) = v.find(':') {
                    let rest = &v[k + 1..];
                    let d1: String = rest.chars().take_while(|ch| ch.is_ascii_digit()).collect();
                    let after = &rest[d1.len()..];
                    if !d1.is_empty() && after.starts_with('-') {
                        let d2: String = after[1..]
                            .chars()
                            .take_while(|ch| ch.is_ascii_digit())
                            .collect();
                        if !d2.is_empty() {
                            c = v[..k].to_string();
                            s = d1;
                            e = d2;
                        }
                    }
                }
                ai.bg_chr = c;
                ai.bg_start = s;
                ai.bg_end = e;
            }
            "-circos" => circos = true,
            "-gsize" => gsize = val(&mut i),
            "-filter" | "-filter1" => filter1 = val(&mut i),
            "-filter2" => filter2 = val(&mut i),
            "-maxDist" => max_dist_s = val(&mut i),
            "-minDist" => min_dist_s = val(&mut i),
            "-connect" => {
                let a = val(&mut i);
                let b = val(&mut i);
                connect = Some((a, b));
            }
            a @ ("-d" | "-p" | "-i") => {
                let a = a.to_string();
                loop {
                    i += 1;
                    let x = args.get(i).cloned().unwrap_or_default();
                    if x.starts_with('-') {
                        break;
                    }
                    match a.as_str() {
                        "-d" => ai.hic_dirs.push(x),
                        "-p" => ai.peak_files.push(x),
                        _ => int_files.push(x),
                    }
                    if i + 1 >= args.len() {
                        break 'opts;
                    }
                }
                i -= 1;
            }
            a => {
                eprintln!("!! What is \"{}\"??", a);
                annotate_interactions_usage();
            }
        }
        i += 1;
    }
    ai.min_dist = num(&min_dist_s);
    ai.max_dist = num(&max_dist_s);
    ai.pvalue = num(&pvalue_s);
    ai.zscore = num(&zscore_s);
    ai.res = num(&res_s);
    ai.res_text = res_s.clone();

    if washu {
        for (prog, _) in [("bgzip", 0), ("tabix", 1)] {
            if backtick(&format!("which {} 2> /dev/null", prog)).is_empty() {
                eprintln!(
                    "!!! Could not execute program {} needed for -washu option!!! ",
                    prog
                );
                eprintln!(
                    "!!! Please download and install it (google for 'bgzip tabix download')!!! "
                );
                if prog == "bgzip" {
                    eprintln!("!!! Also make sure the programs are included in your PATH !!!");
                } else {
                    eprintln!("!!! Also make sure the programs are included in your PATH !!! ");
                }
                exit(0);
            }
        }
    }
    let out_dir = ai.out_dir.clone();
    let mut ints_out = String::new();
    let mut ints_bed = String::new();
    let mut bedgraph = String::new();
    let mut washu_file = String::new();
    if !out_dir.is_empty() {
        let _ = std::fs::create_dir_all(&out_dir);
        ai.int_peak = format!("{}/interactionPeaks.txt", out_dir);
        ints_out = format!("{}/interactions.txt", out_dir);
        ints_bed = format!("{}/interactions.bed", out_dir);
        bedgraph = format!("{}/endpoint.bedGraph", out_dir);
        washu_file = format!("{}/{}.bed", out_dir, out_dir.replace('/', ""));
    }
    let trackname = format!("{} interaction endpoints", out_dir);

    let mut organism = "none".to_string();
    let genome = ai.genome.clone();
    if genome == "none" {
        eprintln!("\tNo genome selected (\"none\") - limits what you can do");
    } else if let Some(pkg) = crate::homerdata::genome_package(&genome) {
        organism = pkg.organism.clone();
    } else {
        let p = std::path::Path::new(&genome);
        if p.exists() {
            let name = if p.is_file() {
                match genome.rfind('/') {
                    Some(k) => genome[k + 1..].to_string(),
                    None => genome.clone(),
                }
            } else {
                let a = genome.trim_end_matches('/');
                match a.rfind('/') {
                    Some(k) => a[k + 1..].to_string(),
                    None => String::new(),
                }
            };
            eprintln!("\tUsing Custom Genome");
            ai.genome = name;
        } else {
            let home = std::env::var("HOMER").unwrap_or_default();
            eprintln!("\n!!!!Genome {} not found in {}/config.txt\n", genome, home);
            eprintln!(
                "\tTo check if is available, run \"perl {}/configureHomer.pl -list\"",
                home
            );
            eprintln!(
                "\tIf so, add it by typing \"perl {}/configureHomer.pl -install {}\"",
                home, genome
            );
            eprintln!();
            exit(0);
        }
    }
    // annotatePeaks.pl is given the genome as typed on the command line
    let genome_arg = genome.clone();
    eprintln!("\tInteraction file = {}", ai.interaction_file);
    eprintln!("\tGenome = {}", ai.genome);
    eprintln!("\tOrganism = {}", organism);

    let og_res = ai.res;
    let ifile = ai.interaction_file.clone();
    let mut ints = ai.read_interactions(&ifile, None);
    if og_res == -1.0 {
        eprintln!("\tResolution set to {}", ai.res_text);
    } else {
        eprintln!(
            "\tResolution set to {} (auto detect guesses {})",
            res_s, ai.res_text
        );
        ai.res = og_res;
        ai.res_text = res_s.clone();
    }
    let res_arg = |ai: &Ai| ai.res_text.clone();
    if !ai.hic_dirs.is_empty() {
        let mut options = String::new();
        if ai.max_dist > 0.0 {
            options.push_str(&format!(" -maxDist {}", max_dist_s));
        }
        if ai.min_dist > 0.0 {
            options.push_str(&format!(" -minDist {}", min_dist_s));
        }
        if ai.pvalue < 2.0 {
            options.push_str(&format!(" -pvalue {}", pvalue_s));
        }
        if ai.zscore > 0.0 {
            options.push_str(&format!(" -zscore {}", zscore_s));
        }
        let dirs = ai.hic_dirs.clone();
        let run = |ai: &Ai, dir: &str, r: &str| {
            ai.bt(&format!(
                "'@RS@' analyzeHiC \"{}\" -res {} -i \"{}\" -cpu {} {} -interactions \"{}\" > /dev/null",
                dir, r, ifile, num_cpus, options, ai.tmp1
            ));
        };
        let r = res_arg(&ai);
        run(&ai, &dirs[0], &r);
        let t1 = ai.tmp1.clone();
        ints = ai.read_interactions(&t1, None);
        if og_res != -1.0 {
            ai.res = og_res;
            ai.res_text = res_s.clone();
        }
        if dirs.len() > 1 {
            let cur = ints.clone();
            ai.read_interactions(&t1, Some((&cur, &dirs[0])));
            for d in dirs.iter().skip(1) {
                let r = res_arg(&ai);
                run(&ai, d, &r);
                ai.read_interactions(&t1, Some((&cur, d)));
            }
        }
        let _ = std::fs::remove_file(&t1);
    }
    ai.halfres = ai.res / 2.0;
    let tolerance = ai.halfres;
    let halfres_s = f(ai.halfres);

    ai.print_interaction_peaks(&ints);
    if !bgp.is_empty() {
        ints = ai.filter_interactions(&ints, &bgp);
        ai.print_interaction_peaks(&ints);
    }
    if !filter1.is_empty() {
        ints = ai.filter_peak_interactions(&ints, &filter1, &filter2);
        ai.print_interaction_peaks(&ints);
    }
    let _ = std::fs::copy(&ai.int_peak, format!("{}/peaks.txt", out_dir));

    if !int_files.is_empty() {
        let mut common = ints.clone();
        eprintln!("\n\tChecking for common Interactions:");
        for file in &int_files {
            let og = (ai.res, ai.res_text.clone());
            let inters = ai.read_interactions(file, None);
            (ai.res, ai.res_text) = og;
            let (c1set, c2) = ai.intersecting(&ints, &inters, tolerance);
            ai.print_interaction_annotation(&ints, &[]);
            eprintln!("\t\tPrimary set: {} of {}", c1set.ids.len(), ints.ids.len());
            eprintln!("\t\tSecndry set: {} of {}", c2, inters.ids.len());
            common = ai.intersecting(&common, &inters, tolerance).0;
        }
        ints = common;
    }

    if gsize == "default" {
        if !ai.bg_chr.is_empty() {
            let e = num(&ai.bg_end);
            gsize = f(e - e);
            ai.gsize_opt = format!("-gsize {}", gsize);
        } else if !bgp.is_empty() {
            ai.bt(&format!(
                "'@RS@' mergePeaks -d given {} -coverage \"{}\" > /dev/null 2> /dev/null",
                ai.bg_chopped, ai.tmp1
            ));
            // the line is not chomped: its last field keeps the newline
            for (k, l) in raw_lines(&ai.tmp1).iter().enumerate() {
                if k == 1 {
                    gsize = l.split('\t').nth(2).unwrap_or("").to_string();
                }
            }
            let _ = std::fs::remove_file(&ai.tmp1);
            ai.gsize_opt = format!("-gsize {}", gsize);
        }
    } else {
        ai.gsize_opt = format!("-gsize {}", gsize);
    }
    eprintln!("\tEffective genome size = {}", gsize);
    let dirs = ai.hic_dirs.clone();
    ai.print_interactions(&ints, &ints_out, &dirs);
    ai.print_interactions_bed(&ints, &ints_bed);
    if washu {
        create_washu(&ai, &ints, &washu_file);
    }
    ai.make_peak_bedgraph(&ints, &bedgraph, &trackname, num(&hub_count));
    let cleanup = |ai: &Ai| {
        let _ = std::fs::remove_file(&ai.left);
        let _ = std::fs::remove_file(&ai.right);
        let _ = std::fs::remove_file(&ai.int_peak);
    };
    if circos {
        let stdout = io::stdout();
        let mut o = BufWriter::new(stdout.lock());
        for &k in &ints.ids {
            let it = &ai.arena[k];
            let _ = writeln!(
                o,
                "{} {} {} {} thickness={}",
                it.name, it.c1, it.s1, it.e1, it.th
            );
            let _ = writeln!(
                o,
                "{} {} {} {} thickness={}",
                it.name, it.c2, it.s2, it.e2, it.th
            );
        }
        let _ = o.flush();
        cleanup(&ai);
        exit(0);
    }
    if let Some((p1, p2)) = &connect {
        connect_peaks(&ai, &ints, p1, p2);
        cleanup(&ai);
        exit(0);
    }
    if !out_dir.is_empty() {
        length_distribution(&ai, &ints);
    }
    if pout {
        let stdout = io::stdout();
        let mut o = stdout.lock();
        if let Ok(b) = std::fs::read(&ai.int_peak) {
            let _ = o.write_all(&b);
        }
        let _ = o.flush();
        cleanup(&ai);
        exit(0);
    }
    if num(&hub_count) > 0.0 && !out_dir.is_empty() {
        print_hubs(&ai, &hub_count);
    }
    if !ai.peak_files.is_empty() {
        peak_file_enrichment(&mut ai, &ints, &halfres_s);
    }
    if !ctcf_peaks.is_empty() && !ctcf_motif.is_empty() {
        motif_direction(
            &mut ai,
            &ints,
            &ctcf_peaks,
            &ctcf_motif,
            &genome_arg,
            &halfres_s,
        );
    }
    if ann_flag {
        eprintln!("\tAnnotating interaction endpoints...");
        for side in 0..2 {
            let pf = if side == 0 {
                ai.left.clone()
            } else {
                ai.right.clone()
            };
            ai.bt(&format!(
                "'@RS@' annotatePeaks.pl \"{}\" {} {} > {} 2> /dev/null",
                pf, genome_arg, ai.ann_options, ai.tmp3
            ));
            for (count, l) in lines(&ai.tmp3).iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let mut line: Vec<&str> = split_tab(l);
                while line.len() < 18 {
                    line.push("NA");
                }
                let annstr = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    line[7], line[8], line[9], line[10], line[15], line[16], line[17]
                );
                if let Some(&k) = ints.by_name.get(line[0]) {
                    if side == 0 {
                        ai.arena[k].annstr1 = Some(annstr);
                    } else {
                        ai.arena[k].annstr2 = Some(annstr);
                    }
                }
            }
        }
        let _ = std::fs::remove_file(&ai.tmp3);
        ai.print_interaction_annotation(&ints, &dirs);
    }
    cleanup(&ai);
}

fn create_washu(ai: &Ai, ints: &ISet, file: &str) {
    eprintln!("\tCreating WashU files...");
    let mut rows: Vec<(String, f64, String)> = Vec::new();
    for &k in &ints.ids {
        let it = &ai.arena[k];
        let wid1 = rows.len() + 1;
        let wid2 = wid1 + 1;
        rows.push((
            it.c1.clone(),
            num(&it.s1),
            format!(
                "{}\t{}\t{}\t{}:{}-{},{}\t{}\t.",
                it.c1, it.s1, it.e1, it.c2, it.s2, it.e2, it.lp, wid1
            ),
        ));
        rows.push((
            it.c2.clone(),
            num(&it.s2),
            format!(
                "{}\t{}\t{}\t{}:{}-{},{}\t{}\t.",
                it.c2, it.s2, it.e2, it.c1, it.s1, it.e1, it.lp, wid2
            ),
        ));
    }
    rows.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut s = String::new();
    for r in &rows {
        s.push_str(&r.2);
        s.push('\n');
    }
    let _ = std::fs::write(file, s);
    backtick(&format!("bgzip -f \"{}\"", file));
    backtick(&format!("tabix -f -p bed \"{}.gz\"", file));
    eprintln!("\t\tFile: {}.gz", file);
}

fn length_distribution(ai: &Ai, ints: &ISet) {
    let mut bins: HashMap<i64, usize> = HashMap::new();
    let mut inter = 0;
    let mut max = 0i64;
    for &k in &ints.ids {
        let d = &ai.arena[k].dist;
        if d == "interchromosomal" {
            inter += 1;
        } else {
            let index = (num(d) / ai.res + 0.5).floor() as i64;
            *bins.entry(index).or_insert(0) += 1;
            if max < index {
                max = index;
            }
        }
    }
    let mut s = String::from("Distance Between Interactions\tCount\n");
    s.push_str(&format!("Intchr\t{}\n", inter));
    for i in 0..=max {
        let v = ai.res * i as f64;
        s.push_str(&format!(
            "{}\t{}\n",
            f(v),
            bins.get(&i).copied().unwrap_or(0)
        ));
    }
    let _ = std::fs::write(format!("{}/lengthDist.txt", ai.out_dir), s);
}

fn print_hubs(ai: &Ai, hub_count: &str) {
    let hc = num(hub_count);
    let mut out = format!("#Hubs >= {} interactions\n", hub_count);
    let mut dist: Vec<(String, usize)> = Vec::new();
    let (mut total_hubs, mut total_peaks) = (0, 0);
    for raw in raw_lines(&ai.int_peak) {
        let l = clean(&raw);
        let line = split_tab(&l);
        if get(&line, 0).starts_with('#') {
            out.push_str(&raw);
            continue;
        }
        total_peaks += 1;
        if line.len() > 7 {
            match dist.iter_mut().find(|x| x.0 == line[7]) {
                Some(x) => x.1 += 1,
                None => dist.push((line[7].to_string(), 1)),
            }
            if num(line[7]) >= hc {
                out.push_str(&raw);
                total_hubs += 1;
            }
        }
    }
    let _ = std::fs::write(
        format!("{}/hubs.gt{}.interactons.txt", ai.out_dir, hub_count),
        out,
    );
    eprintln!(
        "\tHubs (>={} interactions): {}/{}",
        hub_count, total_hubs, total_peaks
    );
    dist.sort_by(|a, b| num(&a.0).total_cmp(&num(&b.0)));
    let mut s = String::from("Number of Interactions per Peak\tNumber of Peaks\n");
    for (k, v) in &dist {
        s.push_str(&format!("{}\t{}\n", k, v));
    }
    let _ = std::fs::write(format!("{}/hubs.distribution.txt", ai.out_dir), s);
}

fn short_name(name: &str) -> String {
    let mut n = name.replacen(".ann.txt", "", 1);
    // s/\.ann.txt//: "." of "ann.txt" matches any character
    if let Some(k) = name.find(".ann") {
        if name.len() >= k + 8 && &name[k + 5..k + 8] == "txt" {
            n = format!("{}{}", &name[..k], &name[k + 8..]);
        } else {
            n = name.to_string();
        }
    }
    let n = n.replacen("peaks.txt", "", 1);
    let n = n.replacen("regions.txt", "", 1);
    let n = n.strip_suffix(".txt").map(|s| s.to_string()).unwrap_or(n);
    let n = n.strip_suffix(".tsv").map(|s| s.to_string()).unwrap_or(n);
    // s/^.*\/(.*\/.*)$/$1/
    let n = {
        let slashes: Vec<usize> = n.match_indices('/').map(|(k, _)| k).collect();
        if slashes.len() >= 2 {
            n[slashes[slashes.len() - 2] + 1..].to_string()
        } else {
            n
        }
    };
    // s/\/+//
    match n.find('/') {
        Some(k) => {
            let e = n[k..].find(|c| c != '/').map(|x| k + x).unwrap_or(n.len());
            format!("{}{}", &n[..k], &n[e..])
        }
        None => n,
    }
}

fn peak_file_enrichment(ai: &mut Ai, ints: &ISet, halfres: &str) {
    let mut res_files = Vec::new();
    let res = ai.res_text.clone();
    for (i, pf) in ai.peak_files.iter().enumerate() {
        let tmp_peak = format!("{}.{}.peak.tmp", ai.rand, i);
        ai.bt(&format!(
            "'@RS@' chopify.pl \"{}\" {} > \"{}\" 2> /dev/null",
            pf,
            f(ai.res + 1.0),
            ai.tmp5
        ));
        ai.bt(&format!(
            "'@RS@' mergePeaks -d {} \"{}\" > \"{}\" 2> /dev/null",
            res, ai.tmp5, tmp_peak
        ));
        let _ = std::fs::remove_file(&ai.tmp5);
        res_files.push(tmp_peak);
    }
    let mut anns: Vec<PeakEnr> = Vec::new();
    let files = ai.peak_files.clone();
    for (i, pf) in files.iter().enumerate() {
        let sname = short_name(pf);
        let mut ann = PeakEnr {
            name: pf.clone(),
            sname: sname.clone(),
            enrichment: String::new(),
            log_ratio: String::new(),
            t1: 0,
            t2: 0,
        };
        let (t3, t4, t5) = (ai.tmp3.clone(), ai.tmp4.clone(), ai.tmp5.clone());
        let left_rows = ai.cobound(halfres, &ai.left, &res_files[i], &t3);
        let right_rows = ai.cobound(halfres, &ai.right, &res_files[i], &t4);
        ai.bt(&format!(
            "'@RS@' mergePeaks -d {} \"{}\" \"{}\" -matrix \"{}\" {} > /dev/null 2> /dev/null",
            halfres, ai.int_peak, res_files[i], t5, ai.gsize_opt
        ));
        for l in &left_rows {
            if let Some(&k) = ints
                .by_name
                .get(l.first().map(|s| s.as_str()).unwrap_or(""))
            {
                if !ai.arena[k].a1.contains(&i) {
                    ai.arena[k].a1.push(i);
                }
                ann.t1 += 1;
            }
        }
        for l in &right_rows {
            if let Some(&k) = ints
                .by_name
                .get(l.first().map(|s| s.as_str()).unwrap_or(""))
            {
                if !ai.arena[k].a2.contains(&i) {
                    ai.arena[k].a2.push(i);
                }
                ann.t2 += 1;
            }
        }
        if let Some(l) = lines(&format!("{}.logPvalue.matrix.txt", t5)).get(1) {
            let x = split_tab(l);
            ann.enrichment = get(&x, 2).to_string();
            eprintln!(
                "\t{} enrichment at interaction ends (logp): {}",
                ann.name, ann.enrichment
            );
        }
        if let Some(l) = lines(&format!("{}.logRatio.matrix.txt", t5)).get(1) {
            ann.log_ratio = get(&split_tab(l), 2).to_string();
        }
        backtick(&format!(
            "rm -f \"{}.coBoundBy\"* \"{}.coBoundBy\"* \"{}\"*",
            t3, t4, t5
        ));
        // printPeakInteractionPartners
        let outfile = format!("{}/{}.partners.txt", ai.out_dir, sname);
        let Ok(fh) = File::create(&outfile) else {
            eprintln!("!!! Could not open file {} for writing!!!", outfile);
            exit(2);
        };
        let mut o = BufWriter::new(fh);
        let _ = writeln!(
            o,
            "Interaction\tchr\tstart\tend\tstrand\tTotalReads\tDistance\tInteractions\tExpected Interactions\tZ-score\tLogP"
        );
        for &k in &ints.ids {
            let it = &ai.arena[k];
            let left = it.a1.contains(&i);
            let right = it.a2.contains(&i);
            if left == right {
                continue;
            }
            if right {
                let _ = write!(
                    o,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    it.name, it.c1, it.s1, it.e1, it.d1, it.v1
                );
            } else {
                let _ = write!(
                    o,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    it.name, it.c2, it.s2, it.e2, it.d2, it.v2
                );
            }
            let _ = writeln!(o, "\t{}\t{}\t{}\t{}\t{}", it.dist, it.v, it.ex, it.z, it.lp);
        }
        let _ = o.flush();
        anns.push(ann);
    }
    let mut total_ints = 0;
    for &k in &ints.ids {
        total_ints += 1;
        let it = &mut ai.arena[k];
        let mut sets: Vec<String> = Vec::new();
        for &a1 in &it.a1 {
            for &a2 in &it.a2 {
                let s = if a1 <= a2 {
                    format!("{}x{}", a1, a2)
                } else {
                    format!("{}x{}", a2, a1)
                };
                if !sets.contains(&s) {
                    sets.push(s);
                }
            }
        }
        let mut ls = String::new();
        for s in &sets {
            ls.push_str(s);
            ls.push(',');
        }
        it.link_str = Some(ls);
        it.sets = sets;
    }
    let od = &ai.out_dir;
    let mut net = String::new();
    let mut edge = String::from("InteractionLogP\n");
    let mut edge_ratio = String::from("InteractionRatio\n");
    let mut node_size = String::from("NodeSize\n");
    let mut node_logp = String::from("NodeEnrichment\n");
    let mut node_ratio = String::from("NodeRatio\n");
    let mut out = format!(
        "FeatureSetID\tFeature1\tFeature2\tInteractions({})\tInteractions Expected\tEnrichment Ratio (log2)\tEnrichment logP (+values NOT enriched)\tP-value (- values NOT enriched)\tTotal Feature 1\tTotal Feature 2\tFeature Overlap\tFeature 1 General Enrichment\tFeature 2 General Enrichment\tTotal Interactions\n",
        total_ints
    );
    let mut out2 = String::from(
        "Feature Name\tNumber of overlapping Features\tEnrichment Ratio (log2)\tEnrichment logP, +values NOT enriched)\tfile\n",
    );
    for i in 0..anns.len() {
        let a = &anns[i];
        let total1 = a.t1 + a.t2;
        out2.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\n",
            a.sname, total1, a.log_ratio, a.enrichment, a.name
        ));
        node_size.push_str(&format!("{} = {}\n", a.sname, total1));
        node_logp.push_str(&format!("{} = {}\n", a.sname, a.enrichment));
        node_ratio.push_str(&format!("{} = {}\n", a.sname, a.log_ratio));
        for j in i..anns.len() {
            let b = &anns[j];
            let id = format!("{}x{}", i, j);
            out.push_str(&format!("{}\t{}\t{}", id, a.sname, b.sname));
            let (mut x, mut n, mut overlap) = (0usize, 0usize, 0usize);
            for &k in &ints.ids {
                let it = &ai.arena[k];
                if it.a1.contains(&i) && it.a1.contains(&j) {
                    overlap += 1;
                }
                if it.a2.contains(&i) && it.a2.contains(&j) {
                    overlap += 1;
                }
                if it.sets.contains(&id) {
                    x += 1;
                }
                n += 1;
            }
            let nf = n as f64;
            let (a1t1, a1t2, a2t1, a2t2) = (a.t1 as f64, a.t2 as f64, b.t1 as f64, b.t2 as f64);
            let rate1 = (a1t1 + a1t2) / (2.0 * nf);
            let rate2 = (a2t1 + a2t2) / (2.0 * nf);
            let total2 = b.t1 + b.t2;
            let mut expected = rate1 * rate2 * nf;
            if i != j {
                let ov = overlap as f64;
                let over_rate = ov / (2.0 * nf);
                let r1 = (a1t1 + a1t2 - ov) / (2.0 * nf);
                let r2 = (a2t1 + a2t2 - ov) / (2.0 * nf);
                let e1 = over_rate * (over_rate + r1 + r2) * nf;
                let e2 = r1 * (over_rate + r2) * nf;
                let e3 = r2 * (over_rate + r1) * nf;
                expected = e1 + e2 + e3;
            }
            let xf = x as f64;
            let lb = logbinomial_pl(nf, xf, expected / nf, nf, false);
            let mut logp = lb.unwrap_or(0.0);
            let mut pvalue = logp.exp();
            let (logp_s, pvalue_s);
            if logp > 0.5f64.ln() {
                let ilb = logbinomial_pl(nf, xf, expected / nf, nf, true);
                logp = ilb.unwrap_or(0.0);
                pvalue = logp.exp();
                // Perl's integer 0 stays 0 when negated
                logp_s = if ilb.is_none() {
                    "0".to_string()
                } else {
                    f(-logp)
                };
                pvalue_s = f(-pvalue);
            } else {
                logp_s = if lb.is_none() {
                    "0".to_string()
                } else {
                    f(logp)
                };
                pvalue_s = f(pvalue);
            }
            let x1 = if xf == 0.0 { 1.0 } else { xf };
            let x2 = if expected == 0.0 { 1.0 } else { expected };
            let lratio = (x1 / x2).ln();
            out.push_str(&format!(
                "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                x,
                f(expected),
                f(lratio),
                logp_s,
                pvalue_s,
                total1,
                total2,
                overlap,
                a.enrichment,
                b.enrichment,
                n
            ));
            net.push_str(&format!("{}\tpp\t{}\n", a.sname, b.sname));
            edge.push_str(&format!("{} (pp) {} = {}\n", a.sname, b.sname, logp_s));
            edge_ratio.push_str(&format!("{} (pp) {} = {}\n", a.sname, b.sname, f(lratio)));
        }
    }
    let w = |name: &str, s: &str| {
        let _ = std::fs::write(format!("{}/{}", od, name), s);
    };
    w("cytoscape.network.sif.txt", &net);
    w("cytoscape.edge.logp.attributes.txt", &edge);
    w("cytoscape.edge.ratio.attributes.txt", &edge_ratio);
    w("cytoscape.node.size.txt", &node_size);
    w("cytoscape.node.logp.txt", &node_logp);
    w("cytoscape.node.ratio.txt", &node_ratio);
    w("pairwiseFeatureEnrichment.txt", &out);
    w("featureEnrichment.txt", &out2);
    for r in &res_files {
        let _ = std::fs::remove_file(r);
    }
}

fn motif_direction(
    ai: &mut Ai,
    ints: &ISet,
    peaks: &str,
    motif: &str,
    genome: &str,
    halfres: &str,
) {
    if !std::path::Path::new(motif).exists() {
        eprintln!("!! Error - could not find motif file {}", motif);
        return;
    }
    if std::path::Path::new(peaks).exists() {
        eprintln!(
            "\tUsing peak file {} for motif direction detection at 200 resolution",
            peaks
        );
        ai.bt(&format!(
            "'@RS@' annotatePeaks.pl \"{}\" {} -center \"{}\" -size 200 -mscore > \"{}\"",
            peaks, genome, motif, ai.tmp3
        ));
    } else {
        eprintln!(
            "\tCould not find peak file for motif direction - using interaction endpoints at {} resolution",
            ai.res_text
        );
        ai.bt(&format!(
            "'@RS@' annotatePeaks.pl \"{}\" {} -center \"{}\" -size {} -mscore > \"{}\"",
            ai.int_peak, genome, motif, ai.res_text, ai.tmp3
        ));
    }
    let mut direction: HashMap<String, String> = HashMap::new();
    for l in lines(&ai.tmp3) {
        let x = split_tab(&l);
        direction.insert(get(&x, 0).to_string(), get(&x, 4).to_string());
    }
    let (t3, t4, t5) = (ai.tmp3.clone(), ai.tmp4.clone(), ai.tmp5.clone());
    let left_rows = ai.cobound(halfres, &ai.left, &t3, &t4);
    let right_rows = ai.cobound(halfres, &ai.right, &t3, &t5);
    let _ = std::fs::remove_file(&t3);
    for (side, rows) in [(0, left_rows), (1, right_rows)] {
        for l in rows {
            let Some(&k) = ints
                .by_name
                .get(l.first().map(|s| s.as_str()).unwrap_or(""))
            else {
                continue;
            };
            let mut dir = String::new();
            for o in l.get(7).map(|s| s.as_str()).unwrap_or("").split(',') {
                if o.is_empty() {
                    continue;
                }
                if let Some(d) = direction.get(o) {
                    if dir.is_empty() {
                        dir = d.clone();
                    } else if &dir != d {
                        dir = "*".into();
                    }
                }
            }
            let it = &mut ai.arena[k];
            let slot = if side == 0 { &mut it.md1 } else { &mut it.md2 };
            if slot.is_none() {
                *slot = Some(dir);
            }
        }
    }
    for p in [&t4, &t5] {
        let _ = std::fs::remove_file(format!("{}.coBoundBy1.txt", p));
        let _ = std::fs::remove_file(format!("{}.coBoundBy0.txt", p));
    }
    let mut stats: Vec<(String, usize)> = Vec::new();
    let mut total = 0;
    for &k in &ints.ids {
        let it = &ai.arena[k];
        let code = format!(
            "{}{}",
            it.md1.as_deref().unwrap_or("."),
            it.md2.as_deref().unwrap_or(".")
        )
        .replace('0', "+")
        .replace('1', "-");
        match stats.iter_mut().find(|x| x.0 == code) {
            Some(x) => x.1 += 1,
            None => stats.push((code, 1)),
        }
        total += 1;
    }
    stats.sort_by(|a, b| b.1.cmp(&a.1));
    let mut s = String::from("Code (_='NA',*=bothdirections)\tFraction\tCount\n");
    eprintln!("Code (_='NA',*=bothdirections)\tFraction\tCount");
    for (c, n) in &stats {
        let r = *n as f64 / total as f64;
        let line = format!("{}\t{}\t{}\n", c, f(r), n);
        eprint!("{}", line);
        s.push_str(&line);
    }
    let _ = std::fs::write(format!("{}/motifDirection.txt", ai.out_dir), s);
}

fn connect_peaks(ai: &Ai, ints: &ISet, p1: &str, p2: &str) {
    if p1 == p2 {
        eprintln!("\tConnecting peaks to themselves");
    }
    // mapping: interaction -> left1, right1, left2, right2
    let mut order: Vec<String> = ints.ids.iter().map(|&k| ai.arena[k].name.clone()).collect();
    let mut mapping: HashMap<String, [Vec<String>; 4]> = HashMap::new();
    for n in &order {
        mapping.insert(n.clone(), Default::default());
    }
    let halfres = ai.halfres;
    for (slot, q, t) in [
        (0, &ai.left, p1),
        (2, &ai.left, p2),
        (1, &ai.right, p1),
        (3, &ai.right, p2),
    ] {
        ai.bt(&format!(
            "'@RS@' annotateRelativePosition.pl \"{},\" \"{},\" > \"{}\"",
            q, t, ai.tmp2
        ));
        for l in lines(&ai.tmp2) {
            let x = split_tab(&l);
            if num(get(&x, 2)).abs() < halfres {
                let id = get(&x, 0).to_string();
                if !mapping.contains_key(&id) {
                    order.push(id.clone());
                }
                let m = mapping.entry(id).or_default();
                let pid = get(&x, 1).to_string();
                if !m[slot].contains(&pid) {
                    m[slot].push(pid);
                }
            }
        }
    }
    let _ = std::fs::remove_file(&ai.tmp2);
    let stdout = io::stdout();
    let mut o = BufWriter::new(stdout.lock());
    for id in &order {
        let m = &mapping[id];
        let dist = ints
            .by_name
            .get(id)
            .map(|&k| ai.arena[k].dist.clone())
            .unwrap_or_default();
        for a in &m[0] {
            for b in &m[3] {
                let _ = writeln!(o, "{}\t{}\t{}", a, b, dist);
            }
        }
        for b in &m[2] {
            for a in &m[1] {
                let _ = writeln!(o, "{}\t{}\t{}", a, b, dist);
            }
        }
    }
    let _ = o.flush();
}

/// The commands of this module, by script name with or without ".pl".
pub fn lookup(name: &str) -> Option<fn(&[String])> {
    let n = name.strip_suffix(".pl").unwrap_or(name);
    Some(match n {
        "findHiCDomains" => find_hic_domains_cmd,
        "annotateInteractions" => annotate_interactions_cmd,
        "merge2Dbed" => merge2dbed_cmd,
        "tagDir2HiCsummary" => tagdir2hicsummary_cmd,
        "getHiCcorrDiff" => get_hic_corr_diff_cmd,
        "chopify" => chopify_cmd,
        "annotateRelativePosition" => annotate_relative_position_cmd,
        _ => return None,
    })
}
