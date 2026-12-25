//! HOMER's csRNA-seq / GRO-seq scripts: getTSSfromReads.pl, findcsRNATSS.pl
//! and annotateTranscripts.pl.
//!
//! Each follows its Perl script line by line. The HOMER programs they call
//! (findPeaks, annotatePeaks.pl, adjustPeakFile.pl, mergePeaks,
//! analyzeRepeats.pl) are homer-rs's own ports, run through
//! `std::env::current_exe()` with the same arguments and temporary files;
//! `parseGTF.pl`, `getPeakTags -center`, `homerTools extract`, `egrep`,
//! `makeMetaGeneProfile.pl` and `addGeneAnnotation.pl` are done in process.
//!
//! Differences by design:
//! - The scripts walk Perl hashes (`keys %h`), so HOMER's row order and the
//!   choice between tied candidates change from run to run. Here rows come
//!   out in a fixed order (chromosome/position for getTSSfromReads.pl, input
//!   order otherwise) and ties go to the first candidate in file order:
//!   - getTSSfromReads.pl numbers its TSS-<n> IDs in hash order and sums
//!     "TotalReads" in hash order (the last digits differ run to run);
//!   - findcsRNATSS.pl writes <prefix>.tss.txt / .alltss.txt in hash order;
//!   - annotateTranscripts.pl sorts transcripts and reference genes by start
//!     only, so between genes with the same start (isoforms) the nearest
//!     TSS, the best-overlapping gene (and with it the name, annotation and
//!     -HOMER<n> numbering), the order of the Overlap column and the row
//!     order all depend on hash order; the "Annotation Summary" on stderr
//!     is listed in hash order.
//! - Temporary files are named from rand() as in HOMER, so their names (and
//!   findcsRNATSS.pl's "Random number used") differ.
//! - Perl's own warnings (uninitialized values) are not reproduced, and the
//!   programs called write less progress chatter to stderr than HOMER's.
//! - The nearest-TSS columns of findcsRNATSS.pl come from annotatePeaks.pl,
//!   which picks among isoforms sharing a TSS in hash order too.
//! - HOMER bugs kept: getTSSfromReads.pl stops after writing the TSS list
//!   (-q does nothing, -p only adjusts the peak file to a rand() named file);
//!   annotateTranscripts.pl -d looks RPKMs up under the wrong IDs, so every
//!   RPKM is 0 and the default -min 0.01 leaves only the header.

use crate::annotate::perl_fmt;
use crate::scripts::num;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::process::{exit, Command, Stdio};

// ------------------------------------------------------------------ helpers

fn f(v: f64) -> String {
    perl_fmt(v)
}

/// Perl's `split /\t/`: trailing empty fields dropped.
fn psplit(s: &str, c: char) -> Vec<&str> {
    let mut v: Vec<&str> = s.split(c).collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

fn get<'a>(v: &[&'a str], i: usize) -> &'a str {
    v.get(i).copied().unwrap_or("")
}

/// Lines of a file after chomp (and s/\r//g when `cr`); unreadable files are
/// empty.
fn file_lines(path: &str, cr: bool) -> Vec<String> {
    let Ok(b) = fs::read(path) else {
        return Vec::new();
    };
    let s = String::from_utf8_lossy(&b);
    s.split_inclusive('\n')
        .map(|l| {
            let l = l.strip_suffix('\n').unwrap_or(l);
            if cr {
                l.replace('\r', "")
            } else {
                l.to_string()
            }
        })
        .collect()
}

/// Perl's rand(): seeded from the clock.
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

fn self_exe() -> std::path::PathBuf {
    std::env::current_exe().unwrap_or_else(|_| "homer-rs".into())
}

/// `homer-rs <args> > out` (stdout discarded when `out` is None, as Perl's
/// backticks do); stderr passes through.
fn run(args: &[String], out: Option<&str>) {
    let stdout = match out {
        Some(p) => match File::create(p) {
            Ok(f) => Stdio::from(f),
            Err(_) => return,
        },
        None => Stdio::null(),
    };
    let _ = Command::new(self_exe())
        .args(args)
        .stdout(stdout)
        .stderr(Stdio::inherit())
        .status();
}

/// As `run`, with stderr discarded too.
fn run_quiet(args: &[String], out: &str) {
    let Ok(file) = File::create(out) else {
        return;
    };
    let _ = Command::new(self_exe())
        .args(args)
        .stdout(Stdio::from(file))
        .stderr(Stdio::null())
        .status();
}

fn sv(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

fn rm(files: &[&str]) {
    for f in files {
        let _ = fs::remove_file(f);
    }
}

fn write_file(path: &str, text: &str) {
    if let Ok(mut f) = File::create(path) {
        let _ = f.write_all(text.as_bytes());
    }
}

fn copy(from: &str, to: &str) {
    let text = fs::read(from).unwrap_or_default();
    if let Ok(mut f) = File::create(to) {
        let _ = f.write_all(&text);
    }
}

/// HomerConfig::readTagInfo: (total tags, unique positions) as written.
fn read_tag_info(dir: &str) -> (String, String) {
    let file = format!("{}//tagInfo.txt", dir);
    let Ok(b) = fs::read(&file) else {
        eprintln!("Could not open {}", file);
        exit(2);
    };
    let text = String::from_utf8_lossy(&b);
    let mut p = String::from("0");
    let mut t = String::from("0");
    for (i, raw) in text.split_inclusive('\n').enumerate() {
        if i == 0 {
            continue;
        }
        let l = raw.strip_suffix('\n').unwrap_or(raw).replace('\r', "");
        let line = psplit(&l, '\t');
        if i == 1 || get(&line, 0) == "genome" {
            p = get(&line, 1).to_string();
            t = get(&line, 2).to_string();
        }
    }
    (t, p)
}

// ----------------------------------------------------------- getTSSfromReads

/// A value as Perl holds it: the text read from the file until arithmetic
/// turns it into a number.
#[derive(Clone)]
struct PVal {
    v: f64,
    text: Option<String>,
}

impl PVal {
    fn show(&self) -> String {
        match &self.text {
            Some(t) => t.clone(),
            None => f(self.v),
        }
    }
}

fn get_tss_usage() -> ! {
    let min_threshold = 7;
    let min_n = 1;
    eprint!("\n\tgetTSSfromReads.pl [options] -d <tagDir1> <tagDir2> ...\n");
    eprint!("\n\tIf no peak file is given, script will use each single nt position\n");
    eprint!("\n\tQuantification parameters:\n");
    eprint!(
        "\t\t-min <#> (minimum reads per 10^7 in at least one experiment, def: {})\n",
        min_threshold
    );
    eprint!(
        "\t\t\t-minRaw <#> (minimum raw read count in at least one experiment, def: uses -min)\n"
    );
    eprint!(
        "\t\t-minN <#> (minimum number of tagDirs containing the minimum number of reads per posiiton,def:{})\n",
        min_n
    );
    eprint!("\t\t-d <TagDir1> [TagDir2] ... (TSS/csRNA tag directories)\n");
    eprint!("\t\t-i <inputTagDir1> [inputTagDir2] ... (control directories - if the max from \n");
    eprint!(
        "\t\t\t\tany of these is higher than the max from the experiments, position is excluded\n"
    );
    eprint!("\t\t-chr <chr> (only find TSS positions on this chromosome)\n");
    eprint!("\n\n");
    exit(0);
}

/// The *.tags.tsv files of a tag directory as `ls $dir/*.tags.tsv` lists
/// them (C locale order).
fn tag_files(dir: &str) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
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

/// One tag file summed by chr/position/strand (`%data`), keys in first-seen
/// order; values stay text until summed.
fn read_tag_file(file: &str, total_reads: &mut f64) -> Vec<((String, String, String), PVal)> {
    let mut index: HashMap<(String, String, String), usize> = HashMap::new();
    let mut data: Vec<((String, String, String), PVal)> = Vec::new();
    for l in file_lines(file, false) {
        let line = psplit(&l, '\t');
        let key = (
            get(&line, 1).to_string(),
            get(&line, 2).to_string(),
            get(&line, 3).to_string(),
        );
        let vs = get(&line, 4);
        let v = num(vs);
        match index.get(&key) {
            Some(&i) => {
                let d = &mut data[i].1;
                d.v += v;
                d.text = None;
            }
            None => {
                index.insert(key.clone(), data.len());
                data.push((
                    key,
                    PVal {
                        v,
                        text: Some(vs.to_string()),
                    },
                ));
            }
        }
        *total_reads += v;
    }
    data
}

pub fn get_tss_from_reads_cmd(args: &[String]) {
    if args.is_empty() {
        get_tss_usage();
    }
    let mut size = "1".to_string();
    let mut prefix = "out".to_string();
    let mut min_threshold = "7".to_string();
    let mut min_raw_threshold = "-1".to_string();
    let mut min_n = "1".to_string();
    let mut peak_file = String::new();
    let mut quant_file = String::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let mut input_dirs: Vec<String> = Vec::new();
    let mut valid_chr = String::new();
    let mut i = 0;
    let arg = |i: usize| args.get(i).cloned().unwrap_or_default();
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-d" | "-dinput" | "-i" => {
                let mut j = i + 1;
                while j < args.len() {
                    if args[j].starts_with('-') {
                        break;
                    }
                    if a == "-d" {
                        tag_dirs.push(args[j].clone());
                        eprintln!("\tWill analyze TagDir: {}", args[j]);
                    } else {
                        input_dirs.push(args[j].clone());
                        eprintln!("\tWill analyze inputTagDir: {}", args[j]);
                    }
                    i = j;
                    j += 1;
                }
            }
            "-skipAfterQuant" | "-rlog" => {
                if a == "-rlog" {
                    eprintln!("\tWill analyze rlog values");
                }
            }
            "-minN" => {
                i += 1;
                min_n = arg(i);
            }
            "-chr" => {
                i += 1;
                valid_chr = arg(i);
                eprintln!("\tWill only search for sites on chromosome: {}", valid_chr);
            }
            "-o" => {
                i += 1;
                prefix = arg(i);
                eprintln!("\tOutput prefix set to \"{}\"", prefix);
            }
            "-p" => {
                i += 1;
                peak_file = arg(i);
                eprintln!("\tUsing peak file \"{}\"", peak_file);
            }
            "-q" => {
                i += 1;
                quant_file = arg(i);
                eprintln!("\tUsing quant file \"{}\"", quant_file);
            }
            "-size" => {
                i += 1;
                size = arg(i);
                eprintln!("\tSetting peak size to \"{}\"", size);
            }
            "-min" => {
                i += 1;
                min_threshold = arg(i);
                eprintln!(
                    "\tSetting minimum normalized read threshold to \"{}\"",
                    min_threshold
                );
            }
            "-minRaw" => {
                i += 1;
                min_raw_threshold = arg(i);
                min_threshold = min_raw_threshold.clone();
                eprintln!(
                    "\tSetting minimum raw read threshold to \"{}\"",
                    min_raw_threshold
                );
            }
            "-preMaxN" => {
                i += 1;
                eprintln!(
                    "\tWill limit analysis to the top {} peaks before normalization",
                    arg(i)
                );
            }
            "-cpu" => {
                i += 1;
                eprintln!("\tSetting maxCPUs to \"{}\"", arg(i));
            }
            "-pseudo" => {
                i += 1;
                eprintln!("\tSetting pseudo count to \"{}\"", arg(i));
            }
            "-strand" => {
                i += 1;
                eprintln!("\tSetting strand to \"{}\"", arg(i));
            }
            "-fragLength" => {
                i += 1;
                eprintln!("\tSetting fragLength to \"{}\"", arg(i));
            }
            "-bin" | "-binLocal" | "-maxDist" | "-maxDistLocal" => {
                i += 1;
            }
            _ => {
                eprintln!("!!! Error: \"{}\" not recognized", a);
                get_tss_usage();
            }
        }
        i += 1;
    }
    eprintln!("\tUsing threshold of {}", min_threshold);
    let mut rng = Rng::new();
    let rand = f(rng.next());
    if !quant_file.is_empty() {
        return;
    }
    if !peak_file.is_empty() {
        let tmp = format!("{}.peaks.tmp", rand);
        run(
            &sv(&["adjustPeakFile.pl", &peak_file, "-size", &size]),
            Some(&tmp),
        );
        return;
    }
    let raw_mode = num(&min_raw_threshold) >= 0.0;
    let min_t = num(&min_threshold);
    let mut total_reads = 0.0f64;
    let mut total_positions: u64 = 0;
    // chr/pos/strand -> (max value, number of directories)
    let mut tss_index: HashMap<(String, String, String), usize> = HashMap::new();
    let mut tss: Vec<((String, String, String), PVal, u64)> = Vec::new();
    for dir in &tag_dirs {
        let (total_tags, _) = read_tag_info(dir);
        let scale = 1e7 / num(&total_tags);
        eprintln!(
            "\tProcessing {} ({}, scaleFactor={})",
            dir,
            total_tags,
            f(scale)
        );
        for file in tag_files(dir) {
            let chr_from_file = file
                .rsplit('/')
                .next()
                .unwrap_or("")
                .replacen(".tags.tsv", "", 1);
            if !valid_chr.is_empty() && valid_chr != chr_from_file {
                continue;
            }
            eprintln!("\t\t{}", file);
            for (key, mut v) in read_tag_file(&file, &mut total_reads) {
                if !raw_mode {
                    v.v *= scale;
                    v.text = None;
                }
                if v.v < min_t {
                    continue;
                }
                let val = v.v;
                match tss_index.get(&key) {
                    None => {
                        tss_index.insert(key.clone(), tss.len());
                        tss.push((key, v, 1));
                        total_positions += 1;
                    }
                    Some(&k) => {
                        let e = &mut tss[k];
                        if v.v > e.1.v {
                            e.1 = v;
                        }
                        e.2 += 1;
                    }
                }
                total_reads += val;
            }
        }
        eprint!("\tFinished {}\n\n", dir);
    }
    let mut input_filtered = 0u64;
    for dir in &input_dirs {
        let (total_tags, _) = read_tag_info(dir);
        let scale = 1e7 / num(&total_tags);
        eprintln!(
            "\t(input) Processing {} ({}, scaleFactor={})",
            dir,
            total_tags,
            f(scale)
        );
        for file in tag_files(dir) {
            eprintln!("\t\t{}", file);
            for (key, mut v) in read_tag_file(&file, &mut total_reads) {
                let Some(&k) = tss_index.get(&key) else {
                    continue;
                };
                if !raw_mode {
                    v.v *= scale;
                }
                let e = &mut tss[k];
                if v.v > e.1.v {
                    if e.1.v > 0.0 {
                        input_filtered += 1;
                    }
                    e.1 = PVal {
                        v: -1.0,
                        text: None,
                    };
                }
            }
        }
        eprint!("\n\t(input) Finished {}\n", dir);
    }
    eprintln!(
        "\t{} of {} filtered by input overall",
        input_filtered, total_positions
    );
    let _ = File::create(format!("{}.positions.txt", prefix));
    // a fixed order in place of Perl's hash order
    let mut order: Vec<usize> = (0..tss.len()).collect();
    let pos_num: Vec<f64> = tss.iter().map(|t| num(&t.0 .1)).collect();
    order.sort_by(|&a, &b| {
        let (ka, kb) = (&tss[a].0, &tss[b].0);
        ka.0.cmp(&kb.0)
            .then(pos_num[a].total_cmp(&pos_num[b]))
            .then(ka.1.cmp(&kb.1))
            .then(ka.2.cmp(&kb.2))
    });
    let min_n_v = num(&min_n);
    let mut filtered_min_n = 0u64;
    let mut z = 1u64;
    let stdout = io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    for k in order {
        let ((chr, pos, strand), v, n) = &tss[k];
        if strand.contains('N') {
            continue;
        }
        if v.v < min_t {
            continue;
        }
        if (*n as f64) < min_n_v {
            filtered_min_n += 1;
            continue;
        }
        let _ = writeln!(
            out,
            "TSS-{}\t{}\t{}\t{}\t{}\t{}",
            z,
            chr,
            pos,
            pos,
            strand,
            v.show()
        );
        z += 1;
    }
    let _ = out.flush();
    z -= 1;
    eprintln!(
        "\tTotalTSS: {} (from {} total positions, {} filtered for not being present in {} samples)",
        z, total_positions, filtered_min_n, min_n
    );
    eprintln!("\tTotalReads: {}", f(total_reads));
}

// ------------------------------------------------------------ in-process HOMER tools

/// One transcript as parseGTF.pl builds it from exon lines.
struct GtfGene {
    c: String,
    d: String,
    score: String,
    s: i64,
    e: i64,
    exons: Vec<(i64, i64)>,
}

/// parseGTF.pl's `%genes`, keyed (and so ordered) by ID.
fn gtf_genes(gtf: &crate::annotate::Gtf) -> BTreeMap<String, GtfGene> {
    let mut genes: BTreeMap<String, GtfGene> = BTreeMap::new();
    let mut gnames: HashMap<String, u32> = HashMap::new();
    let mut cur: Option<&str> = None;
    for l in &gtf.lines {
        let id = l.t.as_str();
        if let Some(g) = genes.get(id) {
            if g.c == l.c && g.d != l.d {
                continue;
            }
        }
        let new_gene = || GtfGene {
            c: l.c.clone(),
            d: l.d.clone(),
            score: l.score.clone(),
            s: l.s,
            e: l.e,
            exons: Vec::new(),
        };
        if cur != Some(id) && !(cur.is_none() && id.is_empty()) {
            if let Some(old) = genes.remove(id) {
                let n = gnames.entry(id.to_string()).or_insert(1);
                *n += 1;
                genes.insert(format!("{}-HOMER{}", id, n), old);
            } else {
                gnames.insert(id.to_string(), 1);
            }
            genes.insert(id.to_string(), new_gene());
        }
        let g = genes.entry(id.to_string()).or_insert_with(new_gene);
        g.s = g.s.min(l.s);
        g.e = g.e.max(l.e);
        g.exons.push((l.s, l.e));
        cur = Some(id);
    }
    genes
}

/// `parseGTF.pl <gtf> tss|exons|rna > out`
fn parse_gtf(gtf_file: &str, mode: &str, out: &str) {
    eprint!("\tFeatures that will be considered:\n\t\texon\n\n");
    let gtf = match crate::annotate::read_gtf(gtf_file, false) {
        Ok(g) => g,
        Err(_) => {
            eprintln!("Could not open \"{}\"", gtf_file);
            write_file(out, "");
            return;
        }
    };
    let n = gtf.lines.len();
    eprintln!("\t{} lines contained useful feature information", n);
    if n < 1000 {
        eprintln!(
            "\tThis seem very low - consider specifying specific features (i.e. 'exon', 'transcript', etc.) or use \"-keepAll\""
        );
    }
    let mut s = String::new();
    if mode == "rna" {
        for l in crate::rnaquant::gtf_rna_lines(&gtf, false) {
            s.push_str(&l);
            s.push('\n');
        }
        write_file(out, &s);
        return;
    }
    let genes = gtf_genes(&gtf);
    if mode == "tss" {
        for (id, g) in &genes {
            let tss = if g.d == "-" { g.e } else { g.s };
            s.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\n",
                id,
                g.c,
                tss - 2000,
                tss + 2000,
                g.d,
                g.score
            ));
        }
    } else {
        // promoter and TTS names are taken first but never collide with exons
        let mut names: HashSet<String> = HashSet::new();
        let mut counts: HashMap<String, u32> = HashMap::new();
        for (id, g) in &genes {
            let n = g.exons.len();
            for (i, &(es, ee)) in g.exons.iter().enumerate() {
                let num = if g.d == "-" { n - i } else { i + 1 };
                let mut name = format!("exon ({}, exon {} of {})", id, num, n);
                if names.contains(&name) {
                    let c = counts.entry(name.clone()).or_insert(1);
                    *c += 1;
                    name = format!("{}-HOMER{}", name, c);
                } else {
                    names.insert(name.clone());
                }
                s.push_str(&format!("{}\t{}\t{}\t{}\t{}\tE\n", name, g.c, es, ee, g.d));
            }
        }
    }
    write_file(out, &s);
}

/// `egrep [-v] <pattern> in > out` for a fixed pattern.
fn egrep(pattern: &str, invert: bool, input: &str, out: &str) {
    let text = fs::read(input).unwrap_or_default();
    let text = String::from_utf8_lossy(&text);
    let mut s = String::new();
    for l in text.split_inclusive('\n') {
        let body = l.strip_suffix('\n').unwrap_or(l);
        if body.contains(pattern) != invert {
            s.push_str(body);
            s.push('\n');
        }
    }
    write_file(out, &s);
}

/// `getPeakTags <peaks> <dir> -center -fragLength <f> -start <a> -end <b>
/// -strand + -tagAdjust 0 > out`
fn get_peak_tags_center(peak_file: &str, dir: &str, frag: i32, start: i32, end: i32, out: &str) {
    use crate::findpeaks::{center_peak, PeakLibrary, TagSet, NULL_OFFSET};
    let mut peaks = PeakLibrary::read_file(peak_file);
    let Ok(mut tags) = TagSet::open(dir, false) else {
        eprintln!("!!! Could not open tag directory {}", dir);
        write_file(out, "");
        return;
    };
    tags.maxtbp = 0.0;
    tags.set_tag_adjust(0);
    tags.lib.fragment_length_estimate = frag;
    let peak_size = end - start;
    eprintln!(
        "\tCentering peaks of size {} using a fragment length of {}",
        peak_size, frag
    );
    let half = (peak_size as f64 / 2.0) as i32;
    if peak_size == 0 {
        peaks.set_tag_size_fixed(-half - frag, half + frag);
    } else {
        peaks.set_tag_size_ref_pos(NULL_OFFSET, -half - frag, half + frag);
    }
    let pt = peaks.peak_tags(&mut tags);
    for (p, t) in peaks.peaks.iter_mut().zip(&pt) {
        center_peak(p, t, frag, 0);
    }
    peaks.clamp_to_tags(&tags);
    let mut buf: Vec<u8> = Vec::new();
    let _ = peaks.print(&mut buf);
    if let Ok(mut f) = File::create(out) {
        let _ = f.write_all(&buf);
    }
}

/// `homerTools extract <peaks> <genome> > out`: "name\tsequence" lines,
/// uppercase, reverse complemented for "-" strand peaks.
fn homer_tools_extract(peak_file: &str, genome: &str, out: &str) {
    let path = std::path::Path::new(genome);
    let fasta = if path.is_file() {
        eprintln!("\tExtracting sequences from file: {}", genome);
        Some(genome.to_string())
    } else if path.join("genome.fa").is_file() {
        let g = format!("{}/genome.fa", genome);
        eprintln!("\tExtracting sequences from file: {}", g);
        Some(g)
    } else {
        eprintln!("\tExtracting sequences from directory: {}", genome);
        None
    };
    let peaks = crate::findpeaks::PeakLibrary::read_file(peak_file);
    let mut s = String::new();
    match fasta {
        Some(g) => {
            eprintln!("\tLooking for peak sequences in a single file ({})", g);
            let Ok(genome) = crate::genome::Genome::open(&g) else {
                eprintln!("\t!!Could not open sequence file: {}", g);
                write_file(out, "");
                return;
            };
            for ci in 0..genome.chroms.len() {
                let name = &genome.chroms[ci].name;
                let Some((idx, _)) = peaks.chrs.get(name) else {
                    continue;
                };
                if idx.is_empty() {
                    continue;
                }
                eprintln!("\tExtracting {} sequences from {}", idx.len(), name);
                let len = genome.chroms[ci].len as i64;
                for &pi in idx {
                    let p = &peaks.peaks[pi];
                    if (p.end as i64) >= len {
                        continue;
                    }
                    let raw = genome.fetch_raw(ci, p.start as i64 - 1, p.end as i64);
                    let mut seq: Vec<u8> = raw
                        .iter()
                        .map(|&b| match b {
                            b'0'..=b'9' => b,
                            b'a' | b'A' => b'A',
                            b'c' | b'C' => b'C',
                            b'g' | b'G' => b'G',
                            b't' | b'T' => b'T',
                            _ => b'N',
                        })
                        .collect();
                    if p.strand == 1 {
                        seq.reverse();
                        for b in seq.iter_mut() {
                            *b = match *b {
                                b'A' => b'T',
                                b'C' => b'G',
                                b'G' => b'C',
                                b'T' => b'A',
                                x => x,
                            };
                        }
                    }
                    s.push_str(&p.name);
                    s.push('\t');
                    s.push_str(&String::from_utf8_lossy(&seq));
                    s.push('\n');
                }
            }
        }
        None => {
            for chr in peaks.chr_names() {
                eprintln!("\t!!Could not open file for {} (.fa or .fa.masked)", chr);
            }
        }
    }
    write_file(out, &s);
}

/// `makeMetaGeneProfile.pl <peaks> none -size 5000 -bin 10 -min <min>
/// -gbin 100 <annotatePeaks options>` (the call findcsRNATSS.pl makes).
fn make_meta_gene_profile(peak_file: &str, min: &str, options: &[String], out: &str) {
    let size = 5000.0 * 2.0;
    let offset = 5000.0 * 2.0;
    let mut rng = Rng::new();
    let rand = f(rng.next());
    let t: Vec<String> = (1..=6).map(|k| format!("{}.{}.tmp", rand, k)).collect();
    run(
        &sv(&["adjustPeakFile.pl", peak_file, "-min", min]),
        Some(&t[0]),
    );
    run(&sv(&["adjustPeakFile.pl", &t[0], "-5p"]), Some(&t[1]));
    run(&sv(&["adjustPeakFile.pl", &t[0], "-3p"]), Some(&t[2]));
    let ann = |input: &str, extra: &[&str], to: &str| {
        let mut a = sv(&["annotatePeaks.pl", input, "none"]);
        a.extend(sv(extra));
        a.extend(options.iter().cloned());
        run(&a, Some(to));
    };
    let sz = f(size);
    ann(&t[0], &["-size", "given", "-hist", "100"], &t[3]);
    ann(&t[1], &["-size", &sz, "-hist", "10"], &t[4]);
    ann(&t[2], &["-size", &sz, "-hist", "10"], &t[5]);
    let mut s = String::new();
    for (c, l) in file_lines(&t[4], true).iter().enumerate() {
        if c == 0 {
            s.push_str(l);
            s.push('\n');
            continue;
        }
        let line = psplit(l, '\t');
        if num(get(&line, 0)) <= 0.0 {
            s.push_str(l);
            s.push('\n');
        } else {
            break;
        }
    }
    for (c, l) in file_lines(&t[3], true).iter().enumerate() {
        if c == 0 {
            continue;
        }
        let line = psplit(l, '\t');
        s.push_str(&f(num(get(&line, 0)) * offset));
        for x in line.iter().skip(1) {
            s.push('\t');
            s.push_str(x);
        }
        s.push('\n');
    }
    for (c, l) in file_lines(&t[5], true).iter().enumerate() {
        if c == 0 {
            continue;
        }
        let line = psplit(l, '\t');
        let v = num(get(&line, 0));
        if v <= 0.0 {
            continue;
        }
        s.push_str(&f(v + offset));
        for x in line.iter().skip(1) {
            s.push('\t');
            s.push_str(x);
        }
        s.push('\n');
    }
    write_file(out, &s);
    let refs: Vec<&str> = t.iter().map(|s| s.as_str()).collect();
    rm(&refs);
}

// -------------------------------------------------------------- findcsRNATSS

fn csrna_usage() -> ! {
    eprint!("\n\tThis program is a legacy placeholder - please use findcsRNATSR.pl instead\n\n");
    eprint!("\n\tfindcsRNATSS.pl <csRNA tag directory> [options]\n");
    eprint!("\n\tOptions:\n");
    eprint!("\t\t-o <prefix> \n");
    eprint!("\t\t-i <csRNA input tag directory> (*see note below)\n");
    eprint!("\t\t-rna <RNAseq tag directory> (*see note below)\n");
    eprint!("\t\t-genome <genome> (HOMER genome identifier or FASTA file)\n");
    eprint!("\t\t-gtf <gtf file> (gene annotation, by default will use genome annotation if available)\n");
    eprint!("\t\t\n");
    eprint!("\t\t-ntagThreshold <#> (minimum number of norm. tags per TSS cluster, default: 7)\n");
    eprint!(
        "\t\t-size <#> (size of regions to check for significant TSS clusters, default: 150)\n"
    );
    eprint!("\t\t-includeSingleExons (include single exon genes for TP/FP calculations, default: only use multiexon genes)\n");
    eprint!("\t\t-metagene (Include a metagene plot of read distributions)\n");
    eprint!("\t\t-cpu <#> (max CPUs to use)\n");
    eprint!("\n\t\tEnrichment threshold options:\n");
    eprint!("\t\t-maxInputLog2Fold <#> (maximum log2 fold enrichment vs. input or RNA, default: 30000000000)\n");
    eprint!("\t\t-maxRNALog2Fold <#> (maximum log2 fold enrichment vs. input or RNA, default: 30000000000)\n");
    eprint!("\t\t-minDistDiff <#> (minimum CDF difference to consider for TP/FP calculation, default: 0.15)\n");
    eprint!("\t\t-defaultLog2Fold <#> (if annotation-based TP/FP threshold calculation failes, default: 1)\n");
    eprint!("\t\t-pseudoCount <#> (number of normalizaed reads added to input/target read counts, default: 1.0)\n");
    eprint!("\t\t-ntagThreshold <#> (minimum number of norm. tags per TSS cluster, default: 7)\n");
    eprint!("\t\t-L <#> (local fold enrichment used for initial TSS identification, default: 2)\n");
    eprint!("\t\t-noFilterRNA (only use RNAseq for stability calculations, not for filtering putative TSS)\n");
    eprint!("\n\t\tRegion sizes:\n");
    eprint!(
        "\t\t-size <#> (size of regions to check for significant TSS clusters, default: 150)\n"
    );
    eprint!("\t\t-minDist <#> (minimum distance between adjacent TSS clusters, default: )\n");
    eprint!("\t\t-senseRegion <#>,<#> (Size of region to calculate RNA/input read density,default: -100,500)\n");
    eprint!("\t\t-antisenseRegion <#>,<#> (Size of region to calculate RNA/input read density,default: -500,100)\n");
    eprint!("\t\t-rnaRegion <#>,<#> (Size of region to calculate RNA coverage for FP identification,default: -150,-10)\n");
    eprint!("\n\t\tAnnotation options:\n");
    eprint!(
        "\t\t-stableThreshold <#> (minimum RNAseq read density for stable transcript, def: 2)\n"
    );
    eprint!(
        "\t\t-biThreshold <#> (minimum divergent csRNAseq signal for bi/divergent TSS, def: 2)\n"
    );
    eprint!("\t\t-dist <#> (minimum distance from annotated TSS to assign 'distal' annotation, def: 500)\n");
    eprint!(
        "\n\t* Tag Directories are assumed to represent the 5' ends of RNA in sense orientation\n"
    );
    eprint!("\n");
    exit(0);
}

/// One putative TSS cluster (`$data{$id}`); fields Perl never set read as "".
#[derive(Default, Clone)]
struct Cluster {
    s: String,
    cs: String,
    csin: String,
    rna: String,
    ann: String,
    anngene: String,
    closest_dist: String,
    closest_trans: String,
    closest_gene: String,
    closest_symbol: String,
    closest_type: String,
    p: f64,
    dist2donor: String,
    donor_seq: String,
    stablerna: String,
    stablernafold: String,
    fold_rna: String,
    fold_input: String,
    /// the folds as numbers (Perl compares the values, not their text)
    fold_rna_v: f64,
    fold_input_v: f64,
    revrna: String,
    revcs: String,
    revcsin: String,
    revfold: Option<String>,
}

/// `%data` with Perl's autovivification: unknown IDs get an empty record.
#[derive(Default)]
struct Clusters {
    recs: Vec<Cluster>,
    index: HashMap<String, usize>,
}

impl Clusters {
    fn get_mut(&mut self, id: &str) -> &mut Cluster {
        let i = match self.index.get(id) {
            Some(&i) => i,
            None => {
                self.index.insert(id.to_string(), self.recs.len());
                self.recs.push(Cluster::default());
                self.recs.len() - 1
            }
        };
        &mut self.recs[i]
    }
    fn exists(&self, id: &str) -> bool {
        self.index.contains_key(id)
    }
}

fn log2_ratio(a: &str, b: &str, pc: f64) -> f64 {
    ((num(a) + pc) / (num(b) + pc)).ln() / 2f64.ln()
}

/// The tag-directory columns of an `annotatePeaks.pl -d` row: (target,
/// input, rna) with "na" for directories not given.
fn ann_counts(line: &[&str], has_input: bool, has_rna: bool) -> (String, String, String) {
    let cs = get(line, 19).to_string();
    let mut csin = "na".to_string();
    let mut rna = "na".to_string();
    let mut col = 20;
    if has_input && line.len() > col {
        csin = line[col].to_string();
        col += 1;
    }
    if has_rna && line.len() > col {
        rna = line[col].to_string();
    }
    (cs, csin, rna)
}

/// Rows of an annotatePeaks.pl output (header skipped), split as Perl does.
fn ann_rows(path: &str) -> Vec<String> {
    let mut v = file_lines(path, true);
    if !v.is_empty() {
        v.remove(0);
    }
    v
}

pub fn find_csrna_tss_cmd(args: &[String]) {
    if args.is_empty() {
        csrna_usage();
    }
    let gtf_tss_size = 400;
    let mut max_rna_log2 = "30000000000".to_string();
    let mut max_input_log2 = "30000000000".to_string();
    let mut min_dist_diff = "0.15".to_string();
    let mut default_log2 = "1".to_string();
    let mut local_fold = "2".to_string();
    let mut tss_size = "150".to_string();
    let mut min_dist: Option<String> = None;
    let freq_size = "2000";
    let mut tag_threshold = "7".to_string();
    let min_cs_for_ratio = 7.0;
    let eps = 1e-7;
    let tbp_limit_meta = "3";
    let min_meta_size = "300";
    let sense_size_tss = "150";
    let mut sense_upstream_rna = "-150,-10".to_string();
    let mut sense_size_rna = "-100,500".to_string();
    let mut antisense_size = "-500,100".to_string();
    let mut meta_gene = false;
    let mut report_dist = "500".to_string();
    let mut report_stable = "2".to_string();
    let mut report_bi = "2".to_string();
    let mut prefix = "out".to_string();
    let tag_dir = args[0].clone();
    let mut input_dir = String::new();
    let mut rna_dir = String::new();
    let mut gtf_file = String::new();
    let mut genome = "none".to_string();
    let mut fisher = false;
    let mut include_single = false;
    let mut max_cpus = "3".to_string();
    let mut pseudo = "1".to_string();
    let mut cmd = String::from("findcsRNATSS.pl");
    for a in args {
        cmd.push(' ');
        cmd.push_str(a);
    }
    let mut i = 1;
    let arg = |i: usize| args.get(i).cloned().unwrap_or_default();
    while i < args.len() {
        let a = args[i].as_str();
        let takes = !matches!(
            a,
            "-metagene" | "-fisherExact" | "-includeSingleExons" | "-noFilterRNA"
        );
        let v = if takes { arg(i + 1) } else { String::new() };
        match a {
            "-i" => input_dir = v,
            "-rna" => rna_dir = v,
            "-o" | "-prefix" => prefix = v,
            "-gtf" => gtf_file = v,
            "-genome" => genome = v,
            "-metagene" => meta_gene = true,
            "-minDistDiff" => min_dist_diff = v,
            "-defaultLog2Fold" => default_log2 = v,
            "-maxRNALog2Fold" => max_rna_log2 = v,
            "-maxInputLog2Fold" => max_input_log2 = v,
            "-ntagThreshold" => tag_threshold = v,
            "-L" => local_fold = v,
            "-size" => tss_size = v,
            "-minDist" => min_dist = Some(v),
            "-rnaseqStrand" => {}
            "-senseRegion" => sense_size_rna = v,
            "-antisenseRegion" => antisense_size = v,
            "-rnaRegion" => sense_upstream_rna = v,
            "-fisherExact" => fisher = true,
            "-includeSingleExons" => include_single = true,
            "-cpu" => max_cpus = v,
            "-pseudoCount" => pseudo = v,
            // HOMER sets the flag back to 0: the option has no effect
            "-noFilterRNA" => {}
            "-stableThreshold" => report_stable = v,
            "-biThreshold" => report_bi = v,
            "-dist" => report_dist = v,
            _ => {
                eprint!("\nERROR: Could not recognize option: \"{}\"\n\n", a);
                csrna_usage();
            }
        }
        if takes {
            i += 1;
        }
        i += 1;
    }
    let pc = num(&pseudo);
    let has_input = !input_dir.is_empty();
    let has_rna = !rna_dir.is_empty();

    // HOMER genome packages
    let mut homer_rna = String::new();
    let mut homer_tss = String::new();
    let mut homer_exon = String::new();
    let mut genome_dir = String::new();
    if gtf_file.is_empty() && genome != "none" && !genome.is_empty() {
        if std::path::Path::new(&genome).is_file() {
        } else if let Some(pkg) = crate::homerdata::genome_package(&genome) {
            genome_dir = pkg.dir.to_string_lossy().to_string();
            let check = |p: std::path::PathBuf, msg: String| -> String {
                if p.is_file() {
                    p.to_string_lossy().to_string()
                } else {
                    eprintln!("{}", msg);
                    String::new()
                }
            };
            homer_rna = check(
                pkg.file("rna"),
                format!("\tError - can't find {}.rna file in {}", genome, genome_dir),
            );
            let ex = pkg.dir.join("annotations/basic/exons.ann.txt");
            homer_exon = check(
                ex.clone(),
                format!(
                    "\tError - can't find homer exon file: {}",
                    ex.to_string_lossy()
                ),
            );
            homer_tss = check(
                pkg.file("tss"),
                format!(
                    "\tError - can't find homer tss file: {}",
                    pkg.file("tss").to_string_lossy()
                ),
            );
        } else {
            eprintln!("\tWarrning - genome ({}) is not a valid file", genome);
        }
    }

    let mut rng = Rng::new();
    let rand = f(rng.next());
    let tmp = format!("{}.tmp", rand);
    let tmp2 = format!("{}.2.tmp", rand);
    let tmp3 = format!("{}.3.tmp", rand);
    let initial = format!("{}.tss.tmp", rand);
    let gtf_tss_file = format!("{}.gtfTSS.tmp", rand);
    let gtf_single = format!("{}.gtfSingleExon.tmp", rand);
    let gtf_1st = format!("{}.gtf1stExon.tmp", rand);
    let gtf_other = format!("{}.gtfOtherExons.tmp", rand);
    let divergent = format!("{}.divergentTSS.txt", rand);
    let antisense = format!("{}.antisenseTSS.txt", rand);
    let (mut tp_regions, mut fp_regions) = (String::new(), String::new());
    if !gtf_file.is_empty() || !homer_rna.is_empty() {
        tp_regions = format!("{}.tpRegions.txt", rand);
        fp_regions = format!("{}.fpRegions.txt", rand);
    }
    let mut dirs = vec![tag_dir.clone()];
    if has_input {
        dirs.push(input_dir.clone());
    }
    if has_rna {
        dirs.push(rna_dir.clone());
    }
    // annotatePeaks.pl <file> <genome> -strand + -fragLength 1 [extra] -d <dirs> -cpu N
    let quant = |file: &str, g: &str, extra: &[&str], out: &str| {
        let mut a = sv(&[
            "annotatePeaks.pl",
            file,
            g,
            "-strand",
            "+",
            "-fragLength",
            "1",
        ]);
        a.extend(sv(extra));
        a.push("-d".into());
        a.extend(dirs.iter().cloned());
        a.push("-cpu".into());
        a.push(max_cpus.clone());
        run(&a, Some(out));
    };

    // initial TSS clusters
    let mut fp_args = sv(&[
        "findPeaks",
        &tag_dir,
        "-style",
        "tss",
        "-L",
        &local_fold,
        "-size",
        &tss_size,
        "-ntagThreshold",
        &tag_threshold,
    ]);
    if let Some(d) = &min_dist {
        fp_args.push("-minDist".into());
        fp_args.push(d.clone());
    }
    run(&fp_args, Some(&initial));

    // annotation of the clusters
    let mut a = sv(&[
        "annotatePeaks.pl",
        &initial,
        &genome,
        "-strand",
        "+",
        "-fragLength",
        "1",
        "-cpu",
        &max_cpus,
    ]);
    if !gtf_file.is_empty() {
        a.push("-gtf".into());
        a.push(gtf_file.clone());
    }
    run(&a, Some(&tmp2));
    let mut data = Clusters::default();
    for l in ann_rows(&tmp2) {
        let line = psplit(&l, '\t');
        let id = get(&line, 0);
        let (chr, start, end, strand) =
            (get(&line, 1), get(&line, 2), get(&line, 3), get(&line, 4));
        let mid = ((num(start) + num(end)) / 2.0).floor();
        let print_id = format!("TSS-{}:{}-{},{}", chr, start, end, strand);
        let n = line.len();
        let pick = |k: usize, d: &str| -> String {
            if n > k {
                line[k].to_string()
            } else {
                d.to_string()
            }
        };
        let c = Cluster {
            s: format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                print_id,
                chr,
                start,
                end,
                strand,
                get(&line, 5),
                get(&line, 6)
            ),
            cs: "0".into(),
            csin: "0".into(),
            rna: "0".into(),
            ann: "other".into(),
            anngene: "na".into(),
            closest_dist: pick(9, "1000000"),
            closest_trans: pick(10, ""),
            closest_gene: pick(11, ""),
            closest_symbol: pick(15, ""),
            closest_type: pick(18, ""),
            p: mid,
            stablerna: "0".into(),
            fold_rna: "na".into(),
            fold_input: "na".into(),
            revrna: "na".into(),
            revcs: "na".into(),
            ..Default::default()
        };
        *data.get_mut(id) = c;
    }
    rm(&[&tmp2]);

    // reads in the clusters
    quant(&initial, &genome, &["-size", sense_size_tss], &tmp2);
    for l in ann_rows(&tmp2) {
        let line = psplit(&l, '\t');
        let id = get(&line, 0);
        if !data.exists(id) {
            eprintln!("!!! could not find {}", id);
            continue;
        }
        if line.len() < 20 {
            eprintln!("Warning... not enough columns in file");
            continue;
        }
        let (cs, csin, rna) = ann_counts(&line, has_input, has_rna);
        let d = data.get_mut(id);
        d.fold_input = "na".into();
        if csin != "na" {
            d.fold_input_v = log2_ratio(&cs, &csin, pc);
            d.fold_input = f(d.fold_input_v);
        }
        d.fold_rna = "na".into();
        if rna != "na" {
            d.fold_rna_v = log2_ratio(&cs, &rna, pc);
            d.fold_rna = f(d.fold_rna_v);
        }
        d.cs = cs;
        d.csin = csin;
        d.stablerna = rna.clone();
        d.rna = rna;
    }
    rm(&[&tmp2]);

    if !gtf_file.is_empty()
        || (!homer_tss.is_empty() && !homer_rna.is_empty() && !homer_exon.is_empty())
    {
        let adjust = |args: &[&str], out: &str| {
            let mut a = vec!["adjustPeakFile.pl".to_string()];
            a.extend(sv(args));
            run(&a, Some(out));
        };
        if !gtf_file.is_empty() {
            parse_gtf(&gtf_file, "tss", &tmp);
        } else {
            copy(&homer_tss, &tmp);
        }
        adjust(&[&tmp, "-size", &gtf_tss_size.to_string()], &gtf_tss_file);
        adjust(&[&gtf_tss_file, "-flipStrand"], &tmp);
        adjust(&[&tmp, "-size", "600"], &antisense);
        if !gtf_file.is_empty() {
            parse_gtf(&gtf_file, "exons", &tmp);
        } else {
            copy(&homer_exon, &tmp);
        }
        egrep("exon 1 of 1)", false, &tmp, &gtf_single);
        let g2 = format!("{}.grepinput2.txt", rand);
        egrep("exon 1 of 1)", true, &tmp, &g2);
        egrep("exon 1 of ", false, &g2, &gtf_1st);
        egrep("exon 1 of ", true, &g2, &gtf_other);
        rm(&[&g2]);
        let gts = gtf_tss_size.to_string();
        adjust(&[&gtf_1st, "-5p", "-size", &gts], &tp_regions);
        copy(&gtf_other, &fp_regions);
        if include_single {
            let t = format!("{}.single.tmp", rand);
            adjust(&[&gtf_single, "-5p", "-size", &gts], &t);
            let mut tp = fs::read(&tp_regions).unwrap_or_default();
            tp.extend(fs::read(&t).unwrap_or_default());
            let _ = fs::write(&tp_regions, tp);
            rm(&[&t]);
            let mut fp = fs::read(&fp_regions).unwrap_or_default();
            fp.extend(fs::read(&gtf_single).unwrap_or_default());
            let _ = fs::write(&fp_regions, fp);
        }
        adjust(&[&initial, "-flipStrand"], &tmp);
        adjust(&[&tmp, "-move", "200", "-size", "600"], &divergent);

        adjust(&[&gtf_1st, "-3p", "-size", "-2,6"], &tmp);
        if !genome_dir.is_empty() {
            homer_tools_extract(&tmp, &genome_dir, &tmp2);
        } else {
            homer_tools_extract(&tmp, &genome, &tmp2);
        }
        // first splice donors: (seq, chr, position, strand) by transcript
        let mut junc: HashMap<String, (String, Option<(String, String, String)>)> = HashMap::new();
        let first_exon_id = |id: &str| -> Option<String> {
            let rest = id
                .strip_prefix("exon (")
                .or_else(|| id.strip_prefix("non-coding ("))?;
            let k = rest.find(", exon 1 of")?;
            Some(rest[..k].to_string())
        };
        for l in file_lines(&tmp2, false) {
            let line = psplit(&l, '\t');
            if line.len() < 2 {
                continue;
            }
            if let Some(id) = first_exon_id(line[0]) {
                junc.insert(id, (line[1].to_string(), None));
            }
        }
        for l in file_lines(&gtf_1st, false) {
            let line = psplit(&l, '\t');
            if line.len() < 5 {
                continue;
            }
            if let Some(id) = first_exon_id(line[0]) {
                if let Some(j) = junc.get_mut(&id) {
                    let d = line[4];
                    let p = if d == "-" { line[2] } else { line[3] };
                    j.1 = Some((line[1].to_string(), p.to_string(), d.to_string()));
                }
            }
        }
        rm(&[&tmp, &tmp2]);

        run(
            &sv(&[
                "mergePeaks",
                "-strand",
                "-cobound",
                "1",
                "-prefix",
                &rand,
                &initial,
                &gtf_tss_file,
                &gtf_single,
                &gtf_1st,
                &gtf_other,
                &divergent,
                &antisense,
            ]),
            None,
        );
        let cob1 = format!("{}.coBoundBy1.txt", rand);
        if !std::path::Path::new(&cob1).exists() {
            eprint!("!!! Could not open {}", cob1);
        }
        for l in file_lines(&cob1, true) {
            if l.starts_with('#') {
                continue;
            }
            let line = psplit(&l, '\t');
            let id = get(&line, 0);
            if !data.exists(id) {
                continue;
            }
            let tss_pos = data.get_mut(id).p;
            let mut ov: Vec<String> = Vec::new();
            for k in 7..=12 {
                if k >= line.len() || line[k].is_empty() {
                    ov.push(String::new());
                    continue;
                }
                let a = psplit(line[k], ',');
                let mut x = a.first().copied().unwrap_or("").to_string();
                if let Some(p) = x.find('(') {
                    x = x[p + 1..].to_string();
                }
                if let Some(s) = x.strip_suffix(')') {
                    x = s.to_string();
                }
                ov.push(x);
            }
            let (ann, gene);
            let mut dist2donor = String::new();
            let mut donor_seq = String::new();
            if !ov[1].is_empty() {
                ann = "singleExon";
                gene = ov[1].clone();
            } else if !ov[0].is_empty() {
                ann = "tss";
                gene = ov[0].clone();
                if let Some((s, pos)) = junc.get(&gene) {
                    donor_seq = s.clone();
                    let (p, d) = match pos {
                        Some((_, p, d)) => (num(p), d.as_str()),
                        None => (0.0, ""),
                    };
                    dist2donor = if d == "-" {
                        f(tss_pos - p)
                    } else {
                        f(p - tss_pos)
                    };
                }
            } else if !ov[3].is_empty() {
                ann = if !ov[4].is_empty() {
                    "otherExonBidirectional"
                } else {
                    "otherExon"
                };
                gene = ov[3].clone();
            } else if !ov[2].is_empty() {
                ann = "firstExon";
                gene = ov[2].clone();
            } else if !ov[5].is_empty() {
                ann = "tssAntisense";
                gene = ov[5].clone();
            } else {
                ann = "other";
                gene = String::new();
            }
            let d = data.get_mut(id);
            d.ann = ann.into();
            d.anngene = gene;
            d.dist2donor = dist2donor;
            d.donor_seq = donor_seq;
        }
        if meta_gene {
            if gtf_file.is_empty() {
                copy(&homer_rna, &tmp);
            } else {
                parse_gtf(&gtf_file, "rna", &tmp);
            }
            let mut opts = sv(&["-pc", tbp_limit_meta, "-d", &tag_dir]);
            if has_input {
                opts.push(input_dir.clone());
            }
            if has_rna {
                opts.push(rna_dir.clone());
            }
            make_meta_gene_profile(
                &tmp,
                min_meta_size,
                &opts,
                &format!("{}.metagene.txt", prefix),
            );
            rm(&[&tmp]);
        }
        rm(&[
            &format!("{}.coBoundBy0.txt", rand),
            &cob1,
            &gtf_tss_file,
            &gtf_single,
            &gtf_1st,
            &gtf_other,
            &divergent,
            &antisense,
        ]);
    }

    let mut input_thresh = -1e10f64;
    let mut input_max_diff = -1e10f64;
    let mut rna_thresh = -1e10f64;
    let mut rna_max_diff = -1e10f64;
    let (mut num_tp_input, mut num_tp_rna, mut num_fp_input, mut num_fp_rna) = (0, 0, 0, 0);
    let min_dist_diff_v = num(&min_dist_diff);
    let mut input_thresh_s: Option<String> = None;
    let mut rna_thresh_s: Option<String> = None;
    if !fp_regions.is_empty() && !tp_regions.is_empty() {
        struct TpFp {
            cs: String,
            csin: String,
            rna: String,
            tp: bool,
        }
        let mut tpfp: HashMap<String, TpFp> = HashMap::new();
        let mut tpfp_order: Vec<String> = Vec::new();
        let half = (gtf_tss_size as f64 / 2.0).floor() as i32;
        get_peak_tags_center(&tp_regions, &tag_dir, 1, -half, half, &tmp);
        let _ = fs::rename(&tmp, &tp_regions);
        get_peak_tags_center(&fp_regions, &tag_dir, 1, -half, half, &tmp);
        let _ = fs::rename(&tmp, &fp_regions);
        run(
            &sv(&[
                "adjustPeakFile.pl",
                &initial,
                "-move",
                "-150",
                "-flipStrand",
            ]),
            Some(&tmp),
        );
        run(
            &sv(&[
                "mergePeaks",
                &fp_regions,
                &tp_regions,
                &tmp,
                "-cobound",
                "1",
                "-strand",
                "-d",
                &gtf_tss_size.to_string(),
                "-prefix",
                &rand,
            ]),
            None,
        );
        let mut num_initial_fp = 0;
        let mut num_initial_tp = 0;
        let cob0 = format!("{}.coBoundBy0.txt", rand);
        if !std::path::Path::new(&cob0).exists() {
            eprintln!("!! Warning: Couldn't open {}", cob0);
        }
        let mut put = |id: &str, tp: bool| {
            if !tpfp.contains_key(id) {
                tpfp_order.push(id.to_string());
            }
            tpfp.insert(
                id.to_string(),
                TpFp {
                    cs: "na".into(),
                    csin: "na".into(),
                    rna: "na".into(),
                    tp,
                },
            );
        };
        for l in file_lines(&cob0, true) {
            if l.starts_with('#') {
                continue;
            }
            let line = psplit(&l, '\t');
            num_initial_fp += 1;
            put(get(&line, 0), false);
        }
        if !std::path::Path::new(&tp_regions).exists() {
            eprintln!("!! Warning: Couldn't open tpRegions ({})", tp_regions);
        }
        for l in file_lines(&tp_regions, true) {
            if l.starts_with('#') {
                continue;
            }
            let line = psplit(&l, '\t');
            num_initial_tp += 1;
            put(get(&line, 0), true);
        }
        rm(&[&cob0, &format!("{}.coBoundBy1.txt", rand)]);
        let mut both = fs::read(&tp_regions).unwrap_or_default();
        both.extend(fs::read(&fp_regions).unwrap_or_default());
        let _ = fs::write(&tmp, both);
        quant(&tmp, "none", &["-size", sense_size_tss], &tmp2);
        for l in ann_rows(&tmp2) {
            let line = psplit(&l, '\t');
            let Some(t) = tpfp.get_mut(get(&line, 0)) else {
                continue;
            };
            if line.len() < 20 {
                eprintln!("Warning... not enough columns in file");
                continue;
            }
            let (cs, csin, rna) = ann_counts(&line, has_input, has_rna);
            t.cs = cs;
            t.csin = csin;
            t.rna = rna;
        }
        rm(&[&tmp2]);
        if has_rna {
            run(
                &sv(&["adjustPeakFile.pl", &tmp, "-size", &sense_upstream_rna]),
                Some(&tmp3),
            );
            quant(&tmp3, "none", &[], &tmp2);
            for l in ann_rows(&tmp2) {
                let line = psplit(&l, '\t');
                let Some(t) = tpfp.get_mut(get(&line, 0)) else {
                    continue;
                };
                if line.len() < 20 {
                    eprintln!("Warning... not enough columns in file");
                    continue;
                }
                t.rna = ann_counts(&line, has_input, has_rna).2;
            }
            rm(&[&tmp2, &tmp3]);
        }
        rm(&[&tmp, &fp_regions, &tp_regions]);

        // thresholds that best separate TSS (tp) from exon (fp) regions
        let threshold = |tss: &mut Vec<f64>,
                         exons: &mut Vec<f64>,
                         file: &str,
                         head: &str,
                         ge: bool|
         -> (f64, f64, f64) {
            tss.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
            exons.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
            let (nx, ny) = (tss.len(), exons.len());
            let mut j = 0usize;
            let mut max_diff = -1.0f64;
            let mut min_p = 1.0f64;
            let mut thresh = 0.0f64;
            let big_n = (nx + ny) as f64;
            let mut s = String::from(head);
            for i in 0..nx {
                if i + 1 < nx && tss[i] - tss[i + 1] < eps {
                    continue;
                }
                while j < ny
                    && (if ge {
                        exons[j] + eps >= tss[i]
                    } else {
                        exons[j] + eps > tss[i]
                    })
                {
                    j += 1;
                }
                let frac_x = (i + 1) as f64 / nx as f64;
                let frac_y = j as f64 / ny as f64;
                let diff = frac_x - frac_y;
                let mut p = "NA".to_string();
                if fisher {
                    let lp = crate::go::loghypergeo(
                        big_n,
                        nx as f64,
                        (i + 1 + j) as f64,
                        (i + 1) as f64,
                    );
                    p = f(lp);
                    if lp < min_p {
                        min_p = lp;
                        thresh = tss[i];
                    }
                } else if diff > max_diff {
                    max_diff = diff;
                    thresh = tss[i];
                }
                s.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\n",
                    f(tss[i]),
                    f(frac_x),
                    f(frac_y),
                    f(diff),
                    p
                ));
            }
            write_file(file, &s);
            (thresh, max_diff, min_p)
        };

        let mut tss: Vec<f64> = Vec::new();
        let mut exons: Vec<f64> = Vec::new();
        let mut total_tpfp = 0;
        for id in &tpfp_order {
            let t = &tpfp[id];
            total_tpfp += 1;
            if t.csin == "na" {
                continue;
            }
            let fold = log2_ratio(&t.cs, &t.csin, pc);
            if num(&t.cs) + num(&t.csin) < min_cs_for_ratio {
                continue;
            }
            if t.tp {
                tss.push(fold);
            } else {
                exons.push(fold);
            }
        }
        num_tp_input = tss.len();
        num_fp_input = exons.len();
        if tss.is_empty() || exons.is_empty() {
            if has_input {
                eprintln!(
                    "Warning - no TSS(true-positives) and/or Exons(false-positives) found (analysis of {}(csRNA) and {}(input))",
                    tag_dir, input_dir
                );
                eprintln!("\tTotal tpfpdata={}", total_tpfp);
                eprintln!("\ttp={} fp={}", num_initial_tp, num_initial_fp);
                eprintln!("\ttpregions = {}, {}", tp_regions, fp_regions);
            }
        } else {
            let (thresh, max_diff, min_p) = threshold(
                &mut tss,
                &mut exons,
                &format!("{}.inputDistribution.txt", prefix),
                "csRNA/input log2 ratio\tTSS CDF\tExon CDF\tDifference\tHGpvalue\n",
                false,
            );
            eprint!("\n\tMaxDiff(input) = {}\n", f(max_diff));
            if fisher {
                eprint!("\n\tMinP(input) = {}\n", f(min_p));
            }
            eprint!("\tThreshold(input) = {}\n\n", f(thresh));
            if max_diff < min_dist_diff_v {
                eprintln!("\tDifference in distributions is very small - be careful! (vs. input)");
            }
            input_thresh = thresh;
            input_max_diff = if fisher { min_p } else { max_diff };
        }
        if input_thresh > num(&max_input_log2) {
            eprintln!(
                "\t!!!Warning: Automatic Log2 Fold enrichment vs. input ({}) greater than max ({})",
                f(input_thresh),
                max_input_log2
            );
            eprintln!("\t\tSometimes this can happen if the data is very clean where most of the initial peaks are legit TSS");
            input_thresh = num(&max_input_log2);
            input_thresh_s = Some(max_input_log2.clone());
        }

        tss.clear();
        exons.clear();
        for id in &tpfp_order {
            let t = &tpfp[id];
            if t.rna == "na" {
                continue;
            }
            let fold = log2_ratio(&t.cs, &t.rna, pc);
            if num(&t.cs) + num(&t.rna) < min_cs_for_ratio {
                continue;
            }
            if t.tp {
                tss.push(fold);
            } else {
                exons.push(fold);
            }
        }
        num_tp_rna = tss.len();
        num_fp_rna = exons.len();
        if tss.is_empty() || exons.is_empty() {
            if has_rna {
                eprintln!(
                    "Warning - no TSS(true-positives) and/or Exons(false-positives) found (analysis of {}(csRNA) and {}(RNAseq))",
                    tag_dir, rna_dir
                );
            }
        } else {
            let (thresh, max_diff, min_p) = threshold(
                &mut tss,
                &mut exons,
                &format!("{}.rnaDistribution.txt", prefix),
                "csRNA/RNA log2 ratio\tTSS CDF\tExon CDF\tDifference\tHGpvalue\n",
                true,
            );
            eprint!("\n\tMaxDiff(rna) = {}\n", f(max_diff));
            if fisher {
                eprint!("\n\tMinPvalue(rna) = {}\n", f(min_p));
            }
            eprint!("\tThreshold(rna) = {}\n\n", f(thresh));
            if max_diff < min_dist_diff_v {
                eprintln!("\tDifference in distributions is very small - be careful! (vs. rna)");
            }
            rna_thresh = thresh;
            rna_max_diff = if fisher { min_p } else { max_diff };
        }
        if rna_thresh > num(&max_rna_log2) {
            eprintln!(
                "\t!!!Warning: Automatic Log2 Fold enrichment vs. rnaseq ({}) greater than max ({})",
                f(rna_thresh),
                max_rna_log2
            );
            eprintln!("\t\tSometimes this can happen if the data is very clean where most of the initial peaks are legit TSS");
            rna_thresh = num(&max_rna_log2);
            rna_thresh_s = Some(max_rna_log2.clone());
        }
    }
    if input_thresh < -1e9 && has_input {
        eprintln!("\tUsing the default input threshold ({})", default_log2);
        input_thresh = num(&default_log2);
        input_thresh_s = Some(default_log2.clone());
    }
    if rna_thresh < -1e9 && has_rna {
        eprintln!("\tUsing the default rnaseq threshold ({})", default_log2);
        rna_thresh = num(&default_log2);
        rna_thresh_s = Some(default_log2.clone());
    }
    // thresholds are printed as Perl holds them: set from an option, the text
    let input_thresh_s = input_thresh_s.unwrap_or_else(|| f(input_thresh));
    let rna_thresh_s = rna_thresh_s.unwrap_or_else(|| f(rna_thresh));

    if has_rna {
        run(
            &sv(&["adjustPeakFile.pl", &initial, "-size", &sense_upstream_rna]),
            Some(&tmp),
        );
        quant(&tmp, "none", &[], &tmp2);
        for l in ann_rows(&tmp2) {
            let line = psplit(&l, '\t');
            let id = get(&line, 0);
            if !data.exists(id) {
                continue;
            }
            if line.len() < 20 {
                eprintln!("Warning... not enough columns in file");
                continue;
            }
            let rna = ann_counts(&line, has_input, has_rna).2;
            let d = data.get_mut(id);
            d.fold_rna = "na".into();
            if rna != "na" {
                d.fold_rna_v = log2_ratio(&d.cs, &rna, pc);
                d.fold_rna = f(d.fold_rna_v);
            }
            d.rna = rna;
        }
        run(
            &sv(&["adjustPeakFile.pl", &initial, "-size", &sense_size_rna]),
            Some(&tmp),
        );
        quant(&tmp, "none", &[], &tmp2);
        for l in ann_rows(&tmp2) {
            let line = psplit(&l, '\t');
            let id = get(&line, 0);
            if line.len() < 20 {
                eprintln!("Warning... not enough columns in file");
                continue;
            }
            let (cs, _, rna) = ann_counts(&line, has_input, has_rna);
            let d = data.get_mut(id);
            d.stablernafold = f(log2_ratio(&rna, &cs, pc));
            d.stablerna = rna;
        }
        rm(&[&tmp, &tmp2]);
    }

    // antisense (divergent) signal
    run(
        &sv(&[
            "adjustPeakFile.pl",
            &initial,
            "-flipStrand",
            "-size",
            &antisense_size,
        ]),
        Some(&tmp),
    );
    quant(&tmp, "none", &[], &tmp2);
    for l in ann_rows(&tmp2) {
        let line = psplit(&l, '\t');
        let id = get(&line, 0);
        if line.len() < 20 {
            eprintln!("Warning... not enough columns in file");
            continue;
        }
        let (cs, csin, rna) = ann_counts(&line, has_input, has_rna);
        let d = data.get_mut(id);
        let og = d.cs.clone();
        d.revfold = Some(if og != "na" && cs != "na" {
            f(log2_ratio(&og, &cs, pc))
        } else {
            "na".into()
        });
        d.revcs = cs;
        d.revcsin = csin;
        d.revrna = rna;
    }
    rm(&[&tmp, &tmp2]);

    let mut header = String::from("#tssClusterID\tchr\tstart\tend\tstrand\tscore\tfocusRatio\tcsRNA\tcsRNAinput\tRNAseq\tannotation");
    header.push_str("\tgene associated with annotation\tLog2Ratio vs. Input\tLog2Ratio vs. RNAseq");
    header.push_str("\tstableRNA\tLog2Ratio vs. stableRNA");
    header.push_str("\trev-csRNA\trev-csRNAinput\trev-RNA\tBidirectionalRatio");
    header.push_str("\tClosest TSS Symbol\tClosest TSS distance\tClosest TSS transcript\tClosest TSS gene\tClosest TSS type");
    header.push_str("\tTSS status\tPromoter Proximal/Distal\tStable/Unstable\tBidirectional\tRegulatory Element Configuration");
    header.push_str("\tDistance to 1st Splice Donor\t1st Splice Donor Sequence\n");
    let mut tss_out = header.clone();
    let mut all_out = header;
    let (mut total, mut over_input, mut over_rna, mut over_both) = (0u64, 0u64, 0u64, 0u64);
    let (mut n_distal, mut n_stable, mut n_bi) = (0u64, 0u64, 0u64);
    let mut recodes: HashMap<String, u64> = HashMap::new();
    let dist_v = num(&report_dist);
    let stable_v = num(&report_stable);
    let bi_v = num(&report_bi);
    for d in &data.recs {
        total += 1;
        let mut good = true;
        let mut status = String::from("FP");
        if d.fold_input == "na" || d.fold_input_v > input_thresh {
            over_input += 1;
        } else {
            good = false;
            status.push_str("-overInput");
        }
        if d.fold_rna == "na" || d.fold_rna_v > rna_thresh {
            over_rna += 1;
        } else {
            good = false;
            status.push_str("-overRNA");
        }
        if good {
            over_both += 1;
            status = "valid".into();
        }
        let mut s = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            d.s,
            d.cs,
            d.csin,
            d.rna,
            d.ann,
            d.anngene,
            d.fold_input,
            d.fold_rna,
            d.stablerna,
            d.stablernafold
        );
        match &d.revfold {
            Some(rf) => s.push_str(&format!(
                "\t{}\t{}\t{}\t{}",
                d.revcs, d.revcsin, d.revrna, rf
            )),
            None => s.push_str("\tna\tna\tna\tna"),
        }
        s.push_str(&format!(
            "\t{}\t{}\t{}\t{}\t{}\t{}",
            d.closest_symbol,
            d.closest_dist,
            d.closest_gene,
            d.closest_trans,
            d.closest_type,
            status
        ));
        let prox = if d.closest_dist == "NA" || num(&d.closest_dist).abs() > dist_v {
            "distal"
        } else {
            "proximal"
        };
        let (stable, mut re) = if d.stablerna != "na" && num(&d.stablerna) > stable_v {
            ("stable", String::from("S"))
        } else {
            ("unstable", String::from("U"))
        };
        let bi = if d.revcs != "na" && num(&d.revcs) > bi_v {
            re.push(if d.revrna != "na" && num(&d.revrna) > stable_v {
                'S'
            } else {
                'U'
            });
            "bidirectional"
        } else {
            "unidirectional"
        };
        s.push_str(&format!(
            "\t{}\t{}\t{}\t{}\t{}\t{}\n",
            prox, stable, bi, re, d.dist2donor, d.donor_seq
        ));
        all_out.push_str(&s);
        if good {
            tss_out.push_str(&s);
            if prox == "distal" {
                n_distal += 1;
            }
            if stable == "stable" {
                n_stable += 1;
            }
            if bi == "bidirectional" {
                n_bi += 1;
            }
            *recodes.entry(re).or_insert(0) += 1;
        }
    }
    write_file(&format!("{}.tss.txt", prefix), &tss_out);
    write_file(&format!("{}.alltss.txt", prefix), &all_out);

    let mut st = String::new();
    st.push_str(&format!("cmd = {}\n\n", cmd));
    st.push_str(&format!(
        "Total csRNA reads: {} ({})\n",
        read_tag_info(&tag_dir).0,
        tag_dir
    ));
    if has_input {
        st.push_str(&format!(
            "Total input reads: {} ({})\n",
            read_tag_info(&input_dir).0,
            input_dir
        ));
    }
    if has_rna {
        st.push_str(&format!(
            "Total rna reads: {} ({})\n",
            read_tag_info(&rna_dir).0,
            rna_dir
        ));
    }
    let n_tss = over_both;
    st.push_str(&format!("\ntotal putative TSS clusters\t{}\n", total));
    st.push_str(&format!("Valid TSS clusters\t{}\n", n_tss));
    st.push_str(&format!("\ttotal over input\t{}\n", over_input));
    st.push_str(&format!("\ttotal over rna  \t{}\n", over_rna));
    st.push_str(&format!("\ttotal over both \t{}\n", over_both));
    let stats_file = format!("{}.stats.txt", prefix);
    if n_tss == 0 {
        // Perl dies dividing by zero, leaving what it had written
        write_file(&stats_file, &st);
        eprintln!(
            "Illegal division by zero at /home/user/reference/homer/bin/findcsRNATSS.pl line 1162."
        );
        rm(&[&initial]);
        exit(255);
    }
    let pct = |v: u64| format!("{:.2}", v as f64 / n_tss as f64 * 100.0);
    st.push_str(&format!(
        "\nFraction Promoter-Distal TSS clusters: {}%\n",
        pct(n_distal)
    ));
    st.push_str(&format!(
        "Fraction of stable transcript TSS clusters: {}%\n",
        pct(n_stable)
    ));
    st.push_str(&format!(
        "Fraction of bidirectional TSS clusters: {}%\n",
        pct(n_bi)
    ));
    st.push_str("Regulatory Element Configurations of each TSS cluster:\n");
    for code in ["SS", "SU", "S", "US", "UU", "U"] {
        let v = recodes.get(code).copied().unwrap_or(0);
        st.push_str(&format!("\t{}: {} ({}%)\n", code, v, pct(v)));
    }
    st.push_str("\nvs. Input (-i):\n");
    st.push_str(&format!("\tlog2 fold vs. input: {}\n", input_thresh_s));
    st.push_str(&format!(
        "\tMaximum CDF difference: {}\n",
        f(input_max_diff)
    ));
    st.push_str(&format!("\tTotal TP (tss) regions: {}\n", num_tp_input));
    st.push_str(&format!("\tTotal FP (exon) regions: {}\n", num_fp_input));
    st.push_str("\nvs. RNA-seq (-rna):\n");
    st.push_str(&format!("\tlog2 fold vs. rna: {}\n", rna_thresh_s));
    st.push_str(&format!("\tMaximum CDF difference: {}\n", f(rna_max_diff)));
    st.push_str(&format!("\tTotal TP (tss) regions: {}\n", num_tp_rna));
    st.push_str(&format!("\tTotal FP (exon) regions: {}\n", num_fp_rna));
    st.push_str(&format!(
        "Normalized tag threshold used for initial TSS cluster calls: {}\n",
        tag_threshold
    ));
    st.push_str(&format!(
        "\nRead threshold for input/RNA distribution: {}\n",
        f(min_cs_for_ratio)
    ));
    st.push_str("Thresholds for enrichment over input and rna determined by");
    st.push_str(if fisher {
        " fisher exact test\n"
    } else {
        " max CDF difference\n"
    });
    st.push_str(&format!("PseudoCount for fold change stats: {}\n", pseudo));
    st.push_str(&format!(
        "Size of TSS region for read counting: {}\n",
        sense_size_tss
    ));
    st.push_str(&format!(
        "Size of region to assess RNAseq contamiation: {}\n",
        sense_upstream_rna
    ));
    st.push_str(&format!(
        "Size of region to assess RNAseq stability: {}\n",
        sense_size_rna
    ));
    st.push_str(&format!(
        "Size of region to assess antisense levels: {}\n",
        antisense_size
    ));
    st.push_str(&format!(
        "Distance from annotated promoter considered distal: {}\n",
        report_dist
    ));
    st.push_str(&format!(
        "Normalized RNAseq signal to be considered stable: {}\n",
        report_stable
    ));
    st.push_str(&format!(
        "Normalized antisense signal to be considered bidirectional: {}\n",
        report_bi
    ));
    st.push_str(&format!("\nRandom number used: {}\n", rand));
    st.push('\n');
    write_file(&stats_file, &st);
    eprint!("{}", st);

    if !genome.is_empty() && genome != "none" {
        let fname = format!("{}.tss.txt", prefix);
        run_quiet(
            &sv(&[
                "annotatePeaks.pl",
                &fname,
                &genome,
                "-size",
                freq_size,
                "-hist",
                "1",
                "-di",
            ]),
            &format!("{}.freq.tsv", fname),
        );
    }
    rm(&[&initial]);
}

// ------------------------------------------------------- annotateTranscripts

/// A de novo transcript (`openPeakFile` record plus annotation).
struct Tr {
    s: String,
    e: String,
    d: String,
    tss: f64,
    len: f64,
    /// overlapping genes in first-assignment order (a Perl hash here)
    o: Vec<(String, f64)>,
    n: String,
    ndist: f64,
    gid: String,
    typ: Option<String>,
    rpkm: String,
    uniq: String,
}

impl Tr {
    fn set_overlap(&mut self, rid: &str, v: f64) {
        match self.o.iter_mut().find(|(k, _)| k == rid) {
            Some(x) => x.1 = v,
            None => self.o.push((rid.to_string(), v)),
        }
    }
    fn overlap(&self, rid: &str) -> f64 {
        self.o
            .iter()
            .find(|(k, _)| k == rid)
            .map(|x| x.1)
            .unwrap_or(0.0)
    }
}

/// One chromosome of `%peaks`: records in insertion order (deleted ones
/// become None) and the ID index.
struct ChrSet<T> {
    ids: Vec<String>,
    recs: Vec<Option<T>>,
    index: HashMap<String, usize>,
}

impl<T> Default for ChrSet<T> {
    fn default() -> Self {
        ChrSet {
            ids: Vec::new(),
            recs: Vec::new(),
            index: HashMap::new(),
        }
    }
}

impl<T> ChrSet<T> {
    fn live(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.recs.len()).filter(|&i| self.recs[i].is_some())
    }
}

/// A reference gene or repeat.
struct RefT {
    s: f64,
    e: f64,
    d: String,
    tss: f64,
    len: f64,
}

/// The fields openPeakFile keeps from a line: (id, chr, start, end, strand).
fn peak_file_rows(
    file: &str,
    mut want: impl FnMut(&str) -> bool,
    mut add: impl FnMut(&[&str], &str),
) {
    let Ok(b) = fs::read(file) else {
        return;
    };
    let text = String::from_utf8_lossy(&b);
    let ok = |x: &str| {
        !x.is_empty()
            && x.bytes()
                .all(|c| c.is_ascii_digit() || c == b'.' || c == b'-' || c == 0x1b || c == b'+')
    };
    for raw in text.split_inclusive('\n') {
        let raw = raw.strip_suffix('\n').unwrap_or(raw);
        let owned;
        let l = if raw.contains('\r') {
            owned = raw.replace('\r', "");
            owned.as_str()
        } else {
            raw
        };
        if l.trim_start().starts_with('#') {
            continue;
        }
        let line = psplit(l, '\t');
        if line.len() < 5 || !ok(line[2]) || !ok(line[3]) {
            continue;
        }
        if !want(line[1]) {
            continue;
        }
        let strand = match line[4] {
            "0" => "+",
            "1" => "-",
            x => x,
        };
        add(&line, strand);
    }
}

/// The unique key openPeakFile gives a repeated ID: id-1, id-1-2, ...
fn unique_tid<T>(set: &ChrSet<T>, id: &str) -> String {
    let mut tid = id.to_string();
    let mut count = 1;
    while set.index.contains_key(&tid) {
        tid.push_str(&format!("-{}", count));
        count += 1;
    }
    tid
}

fn open_denovo(file: &str) -> BTreeMap<String, ChrSet<Tr>> {
    let mut peaks: BTreeMap<String, ChrSet<Tr>> = BTreeMap::new();
    peak_file_rows(
        file,
        |_| true,
        |line, strand| {
            let set = peaks.entry(line[1].to_string()).or_default();
            let (s, e) = (num(line[2]), num(line[3]));
            let tss = if strand == "-" { e } else { s };
            let len = (e - s).max(1.0);
            let tid = unique_tid(set, line[0]);
            set.index.insert(tid.clone(), set.recs.len());
            set.ids.push(tid);
            set.recs.push(Some(Tr {
                s: line[2].to_string(),
                e: line[3].to_string(),
                d: strand.to_string(),
                tss,
                len,
                o: Vec::new(),
                n: String::new(),
                ndist: 1e10,
                gid: String::new(),
                typ: None,
                rpkm: "0".into(),
                uniq: "0".into(),
            }));
        },
    );
    peaks
}

/// Reference genes or repeats on the chromosomes in `chrs` (the others are
/// never looked at).
fn open_ref(file: &str, chrs: &HashSet<String>) -> HashMap<String, ChrSet<RefT>> {
    let mut peaks: HashMap<String, ChrSet<RefT>> = HashMap::new();
    peak_file_rows(
        file,
        |c| chrs.contains(c),
        |line, strand| {
            let set = peaks.entry(line[1].to_string()).or_default();
            let (s, e) = (num(line[2]), num(line[3]));
            let tss = if strand == "-" { e } else { s };
            let len = (e - s).max(1.0);
            let tid = unique_tid(set, line[0]);
            set.index.insert(tid.clone(), set.recs.len());
            set.ids.push(tid);
            set.recs.push(Some(RefT {
                s,
                e,
                d: strand.to_string(),
                tss,
                len,
            }));
        },
    );
    peaks
}

struct AtOpts {
    tss_distance: f64,
    repeat_check: f64,
    min_overlap: f64,
}

/// Indices of live records sorted by a numeric key (stable: ties keep
/// insertion order, where Perl uses hash order).
fn sorted_by<T>(set: &ChrSet<T>, key: impl Fn(&T) -> f64) -> Vec<usize> {
    let mut v: Vec<usize> = set.live().collect();
    v.sort_by(|&a, &b| {
        let (x, y) = (
            key(set.recs[a].as_ref().unwrap()),
            key(set.recs[b].as_ref().unwrap()),
        );
        x.partial_cmp(&y).unwrap_or(std::cmp::Ordering::Equal)
    });
    v
}

fn annotate_transcripts(
    denovo: &mut BTreeMap<String, ChrSet<Tr>>,
    refs: &HashMap<String, ChrSet<RefT>>,
    repeat: bool,
    o: &AtOpts,
) {
    let empty: ChrSet<RefT> = ChrSet::default();
    for (c, set) in denovo.iter_mut() {
        eprintln!("\t\t{}", c);
        let rset = refs.get(c).unwrap_or(&empty);
        let ids = sorted_by(set, |t| num(&t.s));
        let rids = sorted_by(rset, |r| r.s);
        let mut ref_index = 0usize;
        for &k in &ids {
            let t = set.recs[k].as_mut().unwrap();
            let mut start = num(&t.s);
            let mut end = num(&t.e);
            let strand = t.d.clone();
            let tss = t.tss;
            let len = t.len;
            if repeat {
                if strand == "+" {
                    if end - start > o.repeat_check {
                        end = start + o.repeat_check;
                    }
                } else if end - start > o.repeat_check {
                    start = end - o.repeat_check;
                }
            }
            let mut best = 0.0f64;
            let mut best_id: Option<usize> = None;
            let mut overlap_flag = false;
            let mut j = ref_index;
            while j < rids.len() {
                let ri = rids[j];
                let r = rset.recs[ri].as_ref().unwrap();
                let rid = &rset.ids[ri];
                let dist = (tss - r.tss).abs();
                if !repeat && dist < t.ndist {
                    t.ndist = dist;
                    t.n = rid.clone();
                }
                if r.s <= end && r.e >= start {
                    let ss = if r.s > start { r.s } else { start };
                    let ee = if r.e < end { r.e } else { end };
                    let mut ov = ee - ss;
                    if ov / r.len > o.min_overlap || ov / len > o.min_overlap {
                        if r.d != strand {
                            ov *= -1.0;
                        }
                        if ((ov > 0.0 || best > 0.0) && ov > best)
                            || (ov <= 0.0 && best <= 0.0 && ov < best)
                        {
                            if !repeat || ov > 0.0 {
                                best = ov;
                                best_id = Some(ri);
                            }
                        }
                        if !repeat {
                            t.set_overlap(rid, ov);
                        }
                    }
                    overlap_flag = true;
                } else {
                    if !overlap_flag && tss > r.tss && j == ref_index + 1 {
                        ref_index = j;
                    }
                    if t.ndist + tss + 100.0 < r.s {
                        break;
                    }
                }
                j += 1;
            }
            if let Some(bi) = best_id {
                let bid = &rset.ids[bi];
                if repeat {
                    if t.typ.as_deref() != Some("Gene") {
                        let mut name = bid.clone();
                        if let Some(p) = name.find("-HOMER") {
                            let digits = name[p + 6..]
                                .bytes()
                                .take_while(|c| c.is_ascii_digit())
                                .count();
                            if digits > 0 {
                                name.replace_range(p..p + 6 + digits, "");
                            }
                        }
                        let mut ty = format!("Repeat-{}", name);
                        if best < 0.0 {
                            ty.push_str("-antisense");
                        }
                        t.typ = Some(ty);
                    }
                } else {
                    t.gid = bid.clone();
                    t.typ = Some(if t.overlap(bid) < 0.0 {
                        "Gene-antisense".into()
                    } else {
                        "Gene".into()
                    });
                }
            } else if !repeat {
                t.gid = t.n.clone();
                if t.ndist < o.tss_distance {
                    let rd = rset
                        .index
                        .get(&t.n)
                        .and_then(|&i| rset.recs[i].as_ref())
                        .map(|r| r.d.as_str());
                    t.typ = Some(if rd != Some(t.d.as_str()) {
                        "Promoter-antisense".into()
                    } else {
                        "Promoter-sense".into()
                    });
                } else {
                    t.typ = Some("Enhancer".into());
                }
            }
        }
    }
}

fn merge_adjacent_transcripts(denovo: &mut BTreeMap<String, ChrSet<Tr>>, max_fold: f64) {
    let eps = 0.001;
    let mut total = 0;
    let mut merged = 0;
    for set in denovo.values_mut() {
        let mut gids: Vec<(String, Vec<usize>)> = Vec::new();
        let mut gindex: HashMap<String, usize> = HashMap::new();
        for k in set.live().collect::<Vec<_>>() {
            total += 1;
            let t = set.recs[k].as_ref().unwrap();
            if t.typ.as_deref() == Some("Gene") {
                let g = match gindex.get(&t.gid) {
                    Some(&g) => g,
                    None => {
                        gindex.insert(t.gid.clone(), gids.len());
                        gids.push((t.gid.clone(), Vec::new()));
                        gids.len() - 1
                    }
                };
                gids[g].1.push(k);
            }
        }
        for (_, mut ids) in gids {
            ids.sort_by(|&a, &b| {
                let (x, y) = (set.recs[a].as_ref().unwrap(), set.recs[b].as_ref().unwrap());
                x.d.cmp(&y.d).then(x.s.cmp(&y.s))
            });
            let mut last_good = 0usize;
            for i in 1..ids.len() {
                let (di, dl) = (
                    set.recs[ids[i]].as_ref().unwrap().d.clone(),
                    set.recs[ids[last_good]].as_ref().unwrap().d.clone(),
                );
                if di != dl {
                    last_good = i;
                    continue;
                }
                let rpkm = num(&set.recs[ids[i]].as_ref().unwrap().rpkm);
                let rpkm_last = num(&set.recs[ids[last_good]].as_ref().unwrap().rpkm);
                let fold = (rpkm + eps) / (rpkm_last + eps);
                if fold < max_fold && 1.0 / fold < max_fold {
                    let e = set.recs[ids[i]].as_ref().unwrap().e.clone();
                    set.recs[ids[last_good]].as_mut().unwrap().e = e;
                    set.recs[ids[i]] = None;
                    let id = set.ids[ids[i]].clone();
                    set.index.remove(&id);
                    merged += 1;
                } else {
                    last_good = i;
                }
            }
        }
    }
    eprintln!("\tMerged {} out of {} transcripts", merged, total);
}

struct Printer<'a> {
    min_rpkm: f64,
    min_rpkm_s: String,
    min_p: f64,
    genome: &'a str,
    strand: &'a str,
}

/// printTranscripts: the transcript table to `out` (stdout when None),
/// ucsc.txt with `ucsc`.
fn print_transcripts(
    denovo: &BTreeMap<String, ChrSet<Tr>>,
    org: &str,
    out: Option<&str>,
    ucsc: bool,
    pr: &Printer,
) {
    let mut empty_ann = "";
    let mut ann: HashMap<String, String> = HashMap::new();
    if !org.is_empty() && org != "null" {
        empty_ann = "\t\t\t\t";
        let mut gids: Vec<String> = Vec::new();
        for set in denovo.values() {
            for k in set.live() {
                gids.push(set.recs[k].as_ref().unwrap().gid.clone());
            }
        }
        for (_, id, d) in crate::rnaquant::add_gene_annotation(&gids, org) {
            let g = |k: usize| d.get(k).map(|s| s.as_str()).unwrap_or("");
            ann.insert(
                id,
                format!("\t{}\t{}\t{}\t{}\t{}", g(3), g(4), g(5), g(6), g(8)),
            );
        }
    }
    let mut s = String::new();
    let mut u = String::new();
    s.push_str("TranscriptID\tchr\tstart\tend\tstrand\tOriginalID\tAnnotatedID\tType");
    s.push_str("\tName\tAlias\tOrf\tDescription\tRefSeqType");
    s.push_str("\tOverlap\tAntisense\tClosest TSS\tRPKM\tUniq Reads\n");
    let (mut possible, mut passed) = (0u64, 0u64);
    let mut pie: Vec<(String, u64)> = Vec::new();
    let mut unique: HashMap<String, u64> = HashMap::new();
    for (c, set) in denovo {
        for k in sorted_by(set, |t| num(&t.s)) {
            possible += 1;
            let id = &set.ids[k];
            let t = set.recs[k].as_ref().unwrap();
            if num(&t.rpkm) < pr.min_rpkm || num(&t.uniq) < pr.min_p {
                continue;
            }
            passed += 1;
            let ty = t.typ.as_deref().unwrap_or("");
            let gid = &t.gid;
            let mut nid = match ty {
                "Gene" => gid.clone(),
                "Gene-antisense" => format!("{}-gene-antisense", gid),
                "Promoter-antisense" => format!("{}-promoter-antisense", gid),
                "Enhancer" => format!("{}-enhancer", gid),
                "other" => format!("{}-other", gid),
                _ => match ty.strip_prefix("Repeat-") {
                    Some(r) => format!("{}-repeat-{}", gid, r),
                    None => format!("{}-other", id),
                },
            };
            match unique.get_mut(&nid) {
                Some(n) => {
                    *n += 1;
                    nid = format!("{}-HOMER{}", nid, n);
                }
                None => {
                    unique.insert(nid.clone(), 1);
                }
            }
            s.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                nid, c, t.s, t.e, t.d, id, gid, ty
            ));
            let pie_type = match ty {
                "Gene" | "Gene-antisense" | "Promoter-antisense" | "Enhancer" => ty,
                _ => "other",
            };
            match pie.iter_mut().find(|(k, _)| k == pie_type) {
                Some(x) => x.1 += 1,
                None => pie.push((pie_type.to_string(), 1)),
            }
            s.push_str(ann.get(gid).map(|x| x.as_str()).unwrap_or(empty_ann));
            let mut ov: Vec<&(String, f64)> = t.o.iter().collect();
            ov.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
            let mut sense = String::new();
            let mut antisense = String::new();
            for (rid, v) in ov {
                let x = format!("{}({}),", rid, f(*v));
                if *v > 0.0 {
                    sense.push_str(&x);
                } else {
                    antisense.push_str(&x);
                }
            }
            s.push_str(&format!(
                "\t{}\t{}\t{}({})\t{}\t{}\n",
                sense,
                antisense,
                t.n,
                f(t.ndist),
                t.rpkm,
                t.uniq
            ));
            if ucsc {
                u.push_str(&format!(
                    "{}\t{}\t{}\t{}-{}\t1\t{}\n",
                    c, t.s, t.e, gid, ty, t.d
                ));
            }
        }
    }
    if pr.min_rpkm > 0.0 {
        eprintln!(
            "\t{} of {} passed RPKM threshold of {}",
            passed, possible, pr.min_rpkm_s
        );
    }
    if ucsc {
        write_file("ucsc.txt", &u);
    }
    match out {
        Some(p) => write_file(p, &s),
        None => {
            let mut o = io::stdout().lock();
            let _ = o.write_all(s.as_bytes());
            let _ = o.flush();
        }
    }
    eprint!("\n\tAnnotation Summary:\n");
    for (k, v) in &pie {
        eprintln!("\t{}\t{}", k, v);
    }
    eprintln!();
}

/// getRPKM: quantify the transcripts with analyzeRepeats.pl and store the
/// values of the rows whose ID and chromosome name a transcript.
fn get_rpkm(denovo: &mut BTreeMap<String, ChrSet<Tr>>, dir: &str, pc: u32, pr: &Printer) {
    eprintln!("\tQuantifying Transcript levels with data in \"{}\"", dir);
    let mut rng = Rng::new();
    let rand = f(rng.next());
    let tmp = format!("{}.tmp", rand);
    let tmp2 = format!("{}.2.tmp", rand);
    let open = Printer {
        min_rpkm: -1e10,
        min_rpkm_s: f(-1e10),
        min_p: -1e10,
        genome: pr.genome,
        strand: pr.strand,
    };
    print_transcripts(denovo, "null", Some(&tmp), false, &open);
    let mut a = sv(&[
        "analyzeRepeats.pl",
        &tmp,
        pr.genome,
        "-noCondensing",
        "-strand",
        pr.strand,
        "-d",
        dir,
    ]);
    if pc > 0 {
        a.extend(sv(&["-pc", &pc.to_string(), "-noadj"]));
    } else {
        a.push("-rpkm".into());
    }
    run(&a, Some(&tmp2));
    for l in file_lines(&tmp2, true) {
        let line = psplit(&l, '\t');
        let (id, chr) = (get(&line, 0), get(&line, 1));
        let Some(set) = denovo.get_mut(chr) else {
            continue;
        };
        let Some(&k) = set.index.get(id) else {
            continue;
        };
        let v = get(&line, 8).to_string();
        let t = set.recs[k].as_mut().unwrap();
        if pc > 0 {
            t.uniq = v;
        } else {
            t.rpkm = v;
        }
    }
    rm(&[&tmp, &tmp2]);
}

fn at_usage() -> ! {
    eprint!("\n\tProgram to annotate de novo transcripts from GRO-seq data\n");
    eprint!("\n\tUsage: annotateTranscripts.pl <transcript peak file> <genome> [options]\n");
    eprint!("\n\tOptions:\n");
    eprint!("\t\t-noRepeats (skip repeat annotation)\n");
    eprint!("\t\t-minOverlap <#> (Min fraction of overlap to assign transcript as genic, 0.1)\n");
    eprint!("\t\t-promoterSize <#> (to identify TSS antisense transcripts vs. enhancers, default: 500)\n");
    eprint!("\t\t-repeatSize <#> (size from beginning of transcript to use for repeat ann, default: 500)\n");
    eprint!("\t\t-d <tag directory> (to asses rpkm, merge fragments of same gene)\n");
    eprint!("\t\t\t-min <#> (minimum rpkm, default: 0.01)\n");
    eprint!("\t\t\t-minp <#> (minimum number of unique reads, default: 10)\n");
    eprint!("\t\t\t-strand <+|-|both> (strand to search for reads, default: +)\n");
    eprint!("\t\t\t-merge <#> (maximum fold difference for adjacent transcripts to be merged, e.g. 2)\n");
    eprint!("\n");
    exit(0);
}

pub fn annotate_transcripts_cmd(args: &[String]) {
    if args.len() < 2 {
        at_usage();
    }
    let denovo_file = args[0].clone();
    let mut genome = args[1].clone();
    let mut o = AtOpts {
        tss_distance: 500.0,
        repeat_check: 100.0,
        min_overlap: 0.1,
    };
    let mut no_repeats = false;
    let mut tag_dir = String::new();
    let mut max_fold = 0.0f64;
    let mut strand = "+".to_string();
    let mut min_rpkm_s = "0.01".to_string();
    let mut min_p_s = "10".to_string();
    let mut tss_file = String::new();
    let mut i = 2;
    let arg = |i: usize| args.get(i).cloned().unwrap_or_default();
    while i < args.len() {
        match args[i].as_str() {
            "-noRepeats" => no_repeats = true,
            "-promoterSize" => {
                i += 1;
                o.tss_distance = num(&arg(i));
            }
            "-repeatSize" => {
                i += 1;
                o.repeat_check = num(&arg(i));
            }
            "-minOverlap" => {
                i += 1;
                o.min_overlap = num(&arg(i));
            }
            "-d" => {
                i += 1;
                tag_dir = arg(i);
            }
            "-strand" => {
                i += 1;
                strand = arg(i);
            }
            "-min" => {
                i += 1;
                min_rpkm_s = arg(i);
            }
            "-minp" => {
                i += 1;
                min_p_s = arg(i);
            }
            "-tss" => {
                i += 1;
                tss_file = arg(i);
            }
            "-merge" => {
                i += 1;
                max_fold = num(&arg(i));
                eprintln!("\tmergeFold = {}", arg(i));
            }
            _ => at_usage(),
        }
        i += 1;
    }
    let (mut min_rpkm, mut min_p) = (num(&min_rpkm_s), num(&min_p_s));
    if tag_dir.is_empty() {
        min_rpkm = -1e10;
        min_p = -1e10;
        min_rpkm_s = f(min_rpkm);
    }
    let mut organism = "null".to_string();
    let (rna_file, repeat_file);
    match crate::homerdata::genome_package(&genome) {
        Some(pkg) => {
            organism = pkg.organism.clone();
            rna_file = pkg.file("rna").to_string_lossy().to_string();
            repeat_file = pkg.file("repeats").to_string_lossy().to_string();
        }
        None => {
            let p = std::path::Path::new(&genome);
            if !p.exists() {
                eprint!(
                    "\n!!!!Genome {} not found in /home/user/reference/homer/.//config.txt\n\n",
                    genome
                );
                eprint!("\tTo check if is available, run \"perl /home/user/reference/homer/.//configureHomer.pl -list\"\n");
                eprint!("\tIf so, add it by typing \"perl /home/user/reference/homer/.//configureHomer.pl -install {}\"\n", genome);
                eprintln!();
                exit(0);
            }
            let dir = genome.clone();
            let name = if p.is_file() {
                match dir.rfind('/') {
                    Some(k) => dir[k + 1..].to_string(),
                    None => dir.clone(),
                }
            } else {
                let a = dir.trim_end_matches('/');
                match a.rfind('/') {
                    Some(k) => a[k + 1..].to_string(),
                    None => String::new(),
                }
            };
            eprintln!("\tUsing Custom Genome");
            rna_file = format!("{}/{}.rna", dir, name);
            repeat_file = format!("{}/{}.repeats", dir, name);
            genome = name;
        }
    }
    let mut denovo = open_denovo(&denovo_file);
    if !tss_file.is_empty() {
        eprintln!("\tReassigning TSS within range of 1000...");
        let _ = open_denovo(&tss_file);
    }
    eprintln!("\tAnnotating transcripts to reference genes...");
    if !std::path::Path::new(&rna_file).exists() {
        eprintln!("!!!! Could not open refence RNA file \"{}\"", rna_file);
        exit(0);
    }
    let chrs: HashSet<String> = denovo.keys().cloned().collect();
    {
        let refs = open_ref(&rna_file, &chrs);
        annotate_transcripts(&mut denovo, &refs, false, &o);
    }
    let pr = Printer {
        min_rpkm,
        min_rpkm_s: min_rpkm_s.clone(),
        min_p,
        genome: &genome,
        strand: &strand,
    };
    if !tag_dir.is_empty() {
        if max_fold > 0.0 {
            get_rpkm(&mut denovo, &tag_dir, 0, &pr);
            merge_adjacent_transcripts(&mut denovo, max_fold);
        }
        get_rpkm(&mut denovo, &tag_dir, 0, &pr);
        if min_p > 0.0 {
            get_rpkm(&mut denovo, &tag_dir, 1, &pr);
        }
    }
    if !no_repeats {
        eprintln!("\tAnnotating non-gene transcripts to possibly repeats...");
        if !std::path::Path::new(&repeat_file).exists() {
            eprintln!(
                "!!!! Could not open repeat annotation file \"{}\"",
                repeat_file
            );
            exit(0);
        }
        let refs = open_ref(&repeat_file, &chrs);
        annotate_transcripts(&mut denovo, &refs, true, &o);
    }
    print_transcripts(&denovo, &organism, None, true, &pr);
}

/// The commands of this module, by script name with or without ".pl".
pub fn lookup(name: &str) -> Option<fn(&[String])> {
    let n = name.strip_suffix(".pl").unwrap_or(name);
    Some(match n {
        "getTSSfromReads" => get_tss_from_reads_cmd,
        "findcsRNATSS" => find_csrna_tss_cmd,
        "annotateTranscripts" => annotate_transcripts_cmd,
        _ => return None,
    })
}
