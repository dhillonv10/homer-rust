//! `mergePeaks`: merge nearby peaks of one file, merge and compare several
//! peak files, or count how many files co-bind a reference set
//! (HOMER's mergePeaks.cpp and the PeakLibrary routines behind it).

use crate::findpeaks::{Peak, PeakLibrary, STRAND_BOTH, c_float, table_order};
use crate::stats::factln;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};

const STRAND_SEPARATE: u8 = 3;
const HASH_TABLE: usize = 100_000;
const BIG_TABLE: usize = 10_000_000;

fn fact(n: u32) -> f64 {
    let n = n as i32;
    if n < 0 {
        // HOMER complains and carries on
        eprintln!("negative factorial");
        print!("1.0");
        return 0.0;
    }
    factln(n as i64)
}

fn bicoln(nn: u32, k: u32) -> f64 {
    fact(nn) - fact(k) - fact(nn.wrapping_sub(k))
}

fn loghypergeo(big_n: u32, n1: u32, n2: u32, n: u32) -> f64 {
    let min_index = n1.min(n2) as i32;
    let c3 = bicoln(big_n, n2);
    let mut total = 0.0;
    let mut i = n as i32;
    while i <= min_index {
        let p =
            (bicoln(big_n.wrapping_sub(n1), n2.wrapping_sub(i as u32)) + bicoln(n1, i as u32)) - c3;
        if i == n as i32 {
            total = p;
        } else {
            total += (1.0 + (p - total).exp()).ln();
        }
        i += 1;
    }
    total
}

fn iloghypergeo(big_n: u32, n1: u32, n2: u32, n: u32) -> f64 {
    let lower = (n1.wrapping_add(n2).wrapping_sub(big_n) as i32).max(0);
    let c3 = bicoln(big_n, n2);
    let mut total = 0.0;
    let mut i = n as i32;
    while i >= lower {
        let p =
            (bicoln(big_n.wrapping_sub(n1), n2.wrapping_sub(i as u32)) + bicoln(n1, i as u32)) - c3;
        if i == n as i32 {
            total = p;
        } else {
            total += (1.0 + (p - total).exp()).ln();
        }
        i -= 1;
    }
    total
}

fn set_peak_size(lib: &mut PeakLibrary, size: i32) {
    for p in lib.peaks.iter_mut() {
        let mid = (p.start + p.end) / 2;
        let half = size / 2;
        p.start = mid - half;
        p.end = mid + half;
    }
}

fn average_peak_size(lib: &PeakLibrary) -> i32 {
    let mut total = 0.0f64;
    for i in lib.keys() {
        total += ((lib.peaks[i].end - lib.peaks[i].start) + 1) as f64;
    }
    if !lib.peaks.is_empty() {
        total /= lib.peaks.len() as f64;
    }
    (total + 0.5) as i32
}

fn coverage(lib: &PeakLibrary) -> i64 {
    let mut bp = 0i64;
    for chr in lib.chr_names() {
        let idx = &lib.chrs[&chr].0;
        if idx.is_empty() {
            continue;
        }
        let (mut s, mut e) = (lib.peaks[idx[0]].start, lib.peaks[idx[0]].end);
        for &i in &idx[1..] {
            let p = &lib.peaks[i];
            if e < p.start {
                bp += (e - s) as i64;
                s = p.start;
                e = p.end;
            } else if e < p.end {
                e = p.end;
            }
        }
        bp += (e - s) as i64;
    }
    bp
}

/// PeakLibrary::getOverlappingPeaks: for each peak of `a` (in chromosome
/// order) the peaks of `b` it overlaps, and the total overlap in bp.
/// `same` says that the two are one library.
fn overlapping(
    a: &PeakLibrary,
    b: &PeakLibrary,
    same: bool,
    strand: u8,
    max_distance: i32,
) -> (Vec<(usize, Vec<usize>)>, i64) {
    let mut out = Vec::new();
    let mut overlap = 0i64;
    for chr in a.chr_names() {
        let Some(bl) = b.chrs.get(&chr) else {
            continue;
        };
        let pa = &a.chrs[&chr].0;
        let pb = &bl.0;
        let (mut done_pos, mut done_neg) = (0i32, 0i32);
        let mut set_index = 0usize;
        let safe = if max_distance < 1 { 1 } else { max_distance };
        for &i in pa {
            let p = &a.peaks[i];
            while set_index < pb.len() && b.peaks[pb[set_index]].end.wrapping_add(safe) < p.start {
                set_index += 1;
            }
            if set_index == pb.len() {
                break;
            }
            let mut found: Vec<usize> = Vec::new();
            let mut done = if strand != STRAND_BOTH && p.strand == 1 {
                done_neg
            } else {
                done_pos
            };
            for &j in &pb[set_index..] {
                let q = &b.peaks[j];
                if q.start.wrapping_sub(safe) > p.end {
                    break;
                }
                if strand != STRAND_BOTH && p.strand != q.strand {
                    continue;
                }
                let diff = (q.ref_pos - p.ref_pos).abs();
                let same_peak = same && i == j;
                let mut add = false;
                if max_distance > -1 {
                    add = diff < max_distance;
                } else {
                    let cend = q.end.min(p.end);
                    let cstart = q.start.max(p.start).max(done);
                    if (q.start >= p.start && q.start <= p.end)
                        || (q.end >= p.start && q.end <= p.end)
                        || (q.start <= p.start && q.end >= p.end)
                    {
                        if !same_peak && cend > done {
                            overlap += (cend - cstart + 1) as i64;
                            done = cend;
                        }
                        add = true;
                    }
                }
                if add {
                    found.push(j);
                }
            }
            if strand != STRAND_BOTH && p.strand == 1 {
                done_neg = p.end;
            } else {
                done_pos = p.end;
            }
            if !found.is_empty() {
                // PeakMapping::calculateCoverage sorts the list
                found.sort_by(|&x, &y| {
                    let (px, py) = (&b.peaks[x], &b.peaks[y]);
                    px.tag_start
                        .cmp(&py.tag_start)
                        .then(px.tag_end.cmp(&py.tag_end))
                        .then((px.strand as i8).cmp(&(py.strand as i8)))
                });
                out.push((i, found));
            }
        }
    }
    (out, overlap)
}

/// The order HOMER's hash table lists the mapping's source peaks in.
fn mapping_order(a: &PeakLibrary, mapping: &[(usize, Vec<usize>)]) -> Vec<usize> {
    table_order(
        mapping.iter().map(|m| a.peaks[m.0].name.as_str()),
        HASH_TABLE,
    )
}

/// ChrPeaks::mergeNearbyPeaks, quirks included.
fn merge_nearby(lib: &mut PeakLibrary, max_distance: i32, strand: u8) -> PeakLibrary {
    let mut merged = PeakLibrary::new(lib.peaks.len().max(1));
    for chr in lib.chr_names() {
        let idx = lib.chrs[&chr].0.clone();
        let n = idx.len();
        let mut mask = vec![false; n];
        let mut count = 1;
        let chr0 = lib.peaks[idx[0]].chr.clone();
        for i in 0..n {
            if mask[i] {
                continue;
            }
            let mut ptotal = 1;
            for j in 1..n {
                let (pi_strand, pi_end, pi_ref) = {
                    let p = &lib.peaks[idx[i]];
                    (p.strand, p.end, p.ref_pos)
                };
                let pj = &lib.peaks[idx[j]];
                if strand == STRAND_SEPARATE && pi_strand != pj.strand {
                    continue;
                }
                let (pj_start, pj_end, pj_ref) = (pj.start, pj.end, pj.ref_pos);
                if max_distance < 0 {
                    if pj_start <= pi_end {
                        if pj_end > pi_end {
                            lib.peaks[idx[i]].end = pj_end;
                        }
                        mask[j] = true;
                        ptotal += 1;
                    } else {
                        break;
                    }
                } else if ((pj_ref - pi_ref) as f64).abs() < max_distance as f64 {
                    if pj_end > pi_end {
                        lib.peaks[idx[i]].end = pj_end;
                    }
                    mask[j] = true;
                    ptotal += 1;
                } else if pj_start - pi_end > max_distance {
                    break;
                }
            }
            let p = &mut lib.peaks[idx[i]];
            p.ref_pos = (p.start + p.end) / 2;
            p.focus_ratio = ptotal as f32;
            if ptotal > 1 {
                p.name = format!("Merged-{}-{}", chr0, count);
                count += 1;
            }
            merged.add(p.fresh());
        }
    }
    merged.sort_chr();
    let n = lib.peaks.len();
    eprintln!(
        "\t{}% of {} peaks were within {} bp and merged",
        c_float((n as f64 - merged.len() as f64) / n as f64 * 100.0, 2),
        n,
        max_distance
    );
    merged
}

/// parseUCSCpositionStr: chrN:start-end, commas allowed.
fn parse_position(s: &str) -> (String, i32, i32) {
    let (chr, rest) = s.split_once(':').unwrap_or((s, ""));
    let rest: String = rest.chars().filter(|&c| c != ',').collect();
    let mut it = rest.splitn(3, '-');
    let start = it.next().and_then(crate::tags::scan_int).unwrap_or(-1) as i32;
    let end = it
        .next()
        .and_then(crate::tags::scan_int)
        .unwrap_or(1_000_000_000) as i32;
    (chr.to_string(), start, end)
}

fn usage() -> ! {
    eprintln!(
        "\n\tUsage: mergePeaks [options] <primary peak file> [additional peak/annotation files...]"
    );
    eprintln!(
        "\n\tMerges and/or compares peak/position files (peak files listed twice are only considered once)"
    );
    eprintln!("\n\tGeneral Options:");
    eprintln!("\t\t-strand (Only merge/consider peaks on the same strand, default: either strand)");
    eprintln!("\t\t-d <#|given> (Maximum distance between peak centers to merge, default: given)");
    eprintln!("\t\t\tUsing \"-d given\" looks for literal overlaps in peak regions");
    eprintln!("\t\t-file <filename> (file listing peak files to compare - for lots of peak files)");
    eprintln!("\t\t-gsize <#> (Genome size for significance calculations, default: 2e9)");
    eprintln!("\n\tMerging Peaks Options (default):");
    eprintln!("\t\t-prefix <filename> (Generates separate files for overlapping and unique peaks)");
    eprintln!("\t\t\tBy default all peaks are sent to stdout");
    eprintln!("\t\t-matrix <filename> (Generates files with pairwise comparison statistics)");
    eprintln!(
        "\t\t\tfilename.logPvalue.matrix.txt - ln p-values for overlap, +values for divergence"
    );
    eprintln!("\t\t\tfilename.logRatio.matrix.txt - ln ratio of observed/expected overlaps");
    eprintln!("\t\t\tfilename.count.matrix.txt - peak overlap counts");
    eprintln!("\t\t-venn <filename> (output venn diagram numbers to file, default: to stderr)");
    eprintln!("\t\t-code (report peak membership as binary instead of by file names)");
    eprintln!(
        "\n\tClassify peaks by how many are co-bound by other peak files vs. reference(1st file)"
    );
    eprintln!("\t\t-cobound <#> (Maximum number of co-bound peaks to consider)");
    eprintln!("\t\t\tWill output sets of peaks that are co-bound by various numbers of factors");
    eprintln!("\t\t\tto files coBoundBy0.txt, coBoundBy1.txt, coboundBy2.txt, ...");
    eprintln!("\t\t\tOr <prefix>.coBoundBy0.txt, <prefix>.coBoundBy1.txt, ...");
    eprintln!(
        "\t\t-matrix <filename> (generates similar files to above with pairwise overlap statistics)"
    );
    eprintln!("\n\tSingle peak file:");
    eprintln!(
        "\t\t(If a single peak file is given, peaks within the maximum distance will be merged)"
    );
    eprintln!("\t\t-filter chrN:XXX-YYY (only analyze peaks within range)");
    eprintln!(
        "\t\t-coverage <output file> (returns the total bp covered by each peak file - use \"-d given\""
    );
    eprintln!();
    std::process::exit(0);
}

struct Opts {
    files: Vec<String>,
    strand: u8,
    gsize: i64,
    prefix: Option<String>,
    venn: Option<String>,
    matrix: Option<String>,
    code: bool,
    cmd: String,
}

fn create(path: &str) -> io::BufWriter<std::fs::File> {
    match std::fs::File::create(path) {
        Ok(f) => io::BufWriter::new(f),
        Err(_) => {
            eprintln!("!!! Could not open file {} for writing", path);
            std::process::exit(0);
        }
    }
}

/// The `mergePeaks` command.
pub fn merge_peaks_cmd(args: &[String]) {
    if args.is_empty() {
        usage();
    }
    let mut o = Opts {
        files: Vec::new(),
        strand: STRAND_BOTH,
        gsize: 2_000_000_000,
        prefix: None,
        venn: None,
        matrix: None,
        code: false,
        cmd: format!("mergePeaks {}", args.join(" ")),
    };
    let mut filter: Option<(String, i32, i32)> = None;
    let mut filter_arg: Option<(usize, String)> = None;
    let mut coverage_file: Option<String> = None;
    let mut max_distance = 100i32;
    let mut max_cobound = 0i32;
    let mut given = true;
    let mut i = 0;
    let add_file = |files: &mut Vec<String>, f: &str| {
        if !files.iter().any(|x| x == f) {
            files.push(f.to_string());
        }
    };
    while i < args.len() {
        let a = args[i].as_str();
        if a.starts_with('-') {
            let mut val = || {
                i += 1;
                args.get(i).map(|s| s.as_str()).unwrap_or_else(|| usage())
            };
            match a {
                "-matrix" => o.matrix = Some(val().to_string()),
                "-prefix" => o.prefix = Some(val().to_string()),
                "-code" => o.code = true,
                "-coverage" => coverage_file = Some(val().to_string()),
                "-filter" => {
                    let v = val();
                    filter = Some(parse_position(v));
                    // HOMER cuts the argument at the colon while parsing it
                    filter_arg = Some((i, v.split(':').next().unwrap_or(v).to_string()));
                }
                "-venn" => o.venn = Some(val().to_string()),
                "-strand" => o.strand = STRAND_SEPARATE,
                "-gsize" => o.gsize = crate::tags::scan_int(val()).unwrap_or(o.gsize),
                "-cobound" => {
                    max_cobound = crate::tags::scan_int(val()).map(|v| v as i32).unwrap_or(0)
                }
                "-bp" => {}
                "-d" => {
                    let v = val();
                    if v == "given" {
                        given = true;
                    } else {
                        max_distance = crate::tags::scan_int(v)
                            .map(|v| v as i32)
                            .unwrap_or(max_distance)
                            .max(1);
                        given = false;
                    }
                }
                "-file" => {
                    let f = val();
                    let Ok(text) = std::fs::read_to_string(f) else {
                        eprintln!("!!! Can't open [-file] {}", f);
                        std::process::exit(0);
                    };
                    for line in text.lines() {
                        let line = line.trim_end();
                        if line.starts_with('#') || line.is_empty() {
                            continue;
                        }
                        add_file(&mut o.files, line);
                    }
                }
                _ => {
                    eprintln!("!!! Can't recognize \"{}\"", a);
                    usage();
                }
            }
        } else {
            add_file(&mut o.files, a);
        }
        i += 1;
    }
    if let Some((at, chr)) = filter_arg {
        let mut shown: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
        shown[at] = &chr;
        o.cmd = format!("mergePeaks {}", shown.join(" "));
    }
    if o.files.is_empty() {
        eprintln!("!!! Can't do much without a  peak file !!!");
        std::process::exit(0);
    }
    eprint!("\tMax distance to merge: ");
    if given {
        eprintln!("direct overlap required (-d given)");
        max_distance = -1;
    } else {
        eprintln!("{} bp", max_distance);
    }
    if max_cobound == 0 {
        if o.files.len() < 2 {
            eprintln!("\tMerging single peak file... ");
            let mut reference = PeakLibrary::read_file(&o.files[0]);
            reference.table = BIG_TABLE;
            let mut newpeaks = merge_nearby(&mut reference, max_distance, o.strand);
            if let Some((chr, start, end)) = &filter {
                let total = newpeaks.len();
                let mut kept = PeakLibrary::new(total.max(1));
                if let Some(list) = newpeaks.chrs.get(chr) {
                    for &k in &list.0 {
                        let p = &newpeaks.peaks[k];
                        if p.start < *end && p.end > *start {
                            kept.add(p.fresh());
                        }
                    }
                }
                kept.sort_chr();
                eprintln!(
                    "\t{}% of {} peaks were within {}:{}-{}",
                    c_float(kept.len() as f64 / total as f64 * 100.0, 2),
                    total,
                    chr,
                    start,
                    end
                );
                newpeaks = kept;
            }
            if let Some(cf) = &coverage_file {
                let total = coverage(&newpeaks);
                eprintln!("\tTotal coverage: {} bp", total);
                let text = format!(
                    "Peak file\tNumber of Peaks\tTotal Coverage(bp)\n{}\t{}\t{}\n",
                    o.files[0],
                    newpeaks.len(),
                    total
                );
                if std::fs::write(cf, text).is_err() {
                    eprintln!("!!! Couldn't open coverage file ({}) !!!", cf);
                }
            }
            let stdout = io::stdout();
            let mut out = io::BufWriter::new(stdout.lock());
            let _ = writeln!(out, "# cmd = {}", o.cmd);
            let _ = newpeaks.print(&mut out);
            let _ = out.flush();
        } else {
            eprintln!("\tMerging peaks... ");
            merge_files(&o, max_distance);
        }
    } else {
        if o.files.len() < 2 {
            eprintln!("!!! Can't look for co-bound peaks without 2 or more peak files !!!");
            std::process::exit(0);
        }
        eprintln!(
            "\tCalculating co-bound peaks relative to reference: {}",
            o.files[0]
        );
        cobound(&o, max_distance, max_cobound);
    }
}

/// One merged group: the member peaks of each file.
struct MergePeak {
    exps: Vec<Vec<usize>>,
}

impl MergePeak {
    fn add_all(&mut self, mp: &MergePeak) {
        for (i, theirs) in mp.exps.iter().enumerate() {
            for &p in theirs {
                if self.exps[i].contains(&p) {
                    // HOMER stops at the first repeat
                    break;
                }
                self.exps[i].push(p);
            }
        }
    }

    fn add(&mut self, file: usize, p: usize) {
        if !self.exps[file].contains(&p) {
            self.exps[file].push(p);
        }
    }
}

/// PeakLibrary::mergePeaks
fn merge_files(o: &Opts, max_distance: i32) {
    let n = o.files.len();
    let fixed = max_distance.max(0);
    let mut sets: Vec<PeakLibrary> = Vec::new();
    let mut avg = vec![0i32; n];
    let mut total_cov = vec![0i64; n];
    for (i, f) in o.files.iter().enumerate() {
        let mut lib = PeakLibrary::read_file(f);
        if max_distance >= 0 {
            set_peak_size(&mut lib, max_distance);
            avg[i] = max_distance;
        } else {
            avg[i] = average_peak_size(&lib);
        }
        total_cov[i] = coverage(&lib);
        sets.push(lib);
    }
    let mut mergemap: Vec<HashMap<usize, usize>> = vec![HashMap::new(); n];
    let mut merged: Vec<Option<MergePeak>> = Vec::new();
    let mut common = vec![vec![0i32; n]; n];
    let mut common_overlap = vec![vec![0i64; n]; n];
    for i in 0..n {
        for j in 0..n {
            eprintln!(
                "\tComparing {} ({} total) and {} ({} total)",
                o.files[i],
                sets[i].len(),
                o.files[j],
                sets[j].len()
            );
            let (mapping, overlap) = overlapping(&sets[i], &sets[j], i == j, o.strand, -1);
            common[i][j] = mapping.len() as i32;
            common_overlap[i][j] = overlap;
            for k in mapping_order(&sets[i], &mapping) {
                let (source, ref peaks) = mapping[k];
                let mut possible: Vec<usize> = Vec::new();
                if let Some(&m) = mergemap[i].get(&source) {
                    possible.push(m);
                }
                for p in peaks {
                    if let Some(&m) = mergemap[j].get(p) {
                        if !possible.contains(&m) {
                            possible.push(m);
                        }
                    }
                }
                let index = if possible.len() == 1 {
                    possible[0]
                } else {
                    let index = merged.len();
                    let mut group = MergePeak {
                        exps: vec![Vec::new(); n],
                    };
                    for &m in &possible {
                        let mp = merged[m].take().expect("merged group");
                        for (b, list) in mp.exps.iter().enumerate() {
                            for &p in list {
                                mergemap[b].insert(p, index);
                            }
                        }
                        group.add_all(&mp);
                    }
                    merged.push(Some(group));
                    index
                };
                let group = merged[index].as_mut().expect("merged group");
                group.add(i, source);
                mergemap[i].insert(source, index);
                for &p in peaks {
                    group.add(j, p);
                    mergemap[j].insert(p, index);
                }
            }
        }
    }

    // pairwise statistics
    let mut mats: Option<[String; 3]> = o.matrix.as_ref().map(|_| {
        let mut m = [
            format!(
                "natural log p-values for peak overlaps (+values for divergence), cmd = {}",
                o.cmd
            ),
            format!(
                "natural log ratios of observed/expected peak overlaps, cmd = {}",
                o.cmd
            ),
            format!("peak overlap totals, cmd = {}", o.cmd),
        ];
        for s in m.iter_mut() {
            for f in &o.files {
                let _ = write!(s, "\t{}", f);
            }
            s.push('\n');
        }
        m
    });
    for i in 0..n {
        let peaks_i = common[i][i];
        if let Some(m) = mats.as_mut() {
            for s in m.iter_mut() {
                s.push_str(&o.files[i]);
            }
        }
        for j in 0..n {
            let peaks_j = common[j][j];
            let mut total_common = common[i][j];
            let total_overlap = common_overlap[i][j];
            let (logr, logp);
            if fixed != 0 {
                let bins = o.gsize / fixed as i64;
                if i == j {
                    total_common = peaks_i - total_common;
                }
                let expected = ((peaks_i as f64 * peaks_j as f64) / bins as f64 + 0.5) as i32;
                logp = if total_common >= expected {
                    loghypergeo(
                        bins as u32,
                        peaks_i as u32,
                        peaks_j as u32,
                        total_common as u32,
                    )
                } else {
                    -iloghypergeo(
                        bins as u32,
                        peaks_i as u32,
                        peaks_j as u32,
                        total_common as u32,
                    )
                };
                logr = (total_common.max(1) as f64 / expected.max(1) as f64).ln();
            } else {
                let bin = avg[i].min(avg[j]).max(1) as i64;
                let bins = o.gsize / bin;
                let expected = (total_cov[i] as f64 * total_cov[j] as f64 / o.gsize as f64) as i64;
                logr = (total_overlap.max(1) as f64 / expected.max(1) as f64).ln();
                let (a, b, c) = (
                    (total_cov[i] / bin) as u32,
                    (total_cov[j] / bin) as u32,
                    (total_overlap / bin) as u32,
                );
                logp = if logr > 0.0 {
                    loghypergeo(bins as u32, a, b, c)
                } else {
                    -iloghypergeo(bins as u32, a, b, c)
                };
            }
            if let Some(m) = mats.as_mut() {
                let _ = write!(m[0], "\t{:.6}", logp);
                let _ = write!(m[1], "\t{:.6}", logr);
                let _ = write!(m[2], "\t{}", total_common);
            }
        }
        if let Some(m) = mats.as_mut() {
            for s in m.iter_mut() {
                s.push('\n');
            }
        }
    }
    if let (Some(m), Some(name)) = (&mats, &o.matrix) {
        for (s, ext) in m.iter().zip([
            ".logPvalue.matrix.txt",
            ".logRatio.matrix.txt",
            ".count.matrix.txt",
        ]) {
            let path = format!("{}{}", name, ext);
            if std::fs::write(&path, s).is_err() {
                eprintln!("!!! Could not open {} for writing!!!", path);
            }
        }
    }
    eprintln!();

    // combine each group into one peak and sort the groups by membership
    struct Combined {
        peak: Peak,
        members: Vec<Vec<usize>>,
    }
    let mut codes: Vec<String> = Vec::new();
    let mut groups: HashMap<String, Vec<Combined>> = HashMap::new();
    for mp in merged.into_iter().flatten() {
        let mut first: Option<Peak> = None;
        let mut position = 0i64;
        let mut v_total = 0.0f64;
        let mut count = 0i32;
        for (f, list) in mp.exps.iter().enumerate() {
            for &p in list {
                let q = &sets[f].peaks[p];
                let m = first.get_or_insert_with(|| q.clone());
                v_total += q.v as f64;
                position += q.start as i64 + q.end as i64;
                m.start = m.start.min(q.start);
                m.end = m.end.max(q.end);
                count += 1;
            }
        }
        let Some(mut peak) = first else { continue };
        position /= 2 * count as i64;
        peak.v = (v_total / count as f64) as f32;
        peak.focus_ratio = count as f32;
        peak.name = format!("Merged-{}-{}-{}", peak.chr, position, count);
        let code: String = mp
            .exps
            .iter()
            .map(|l| if l.is_empty() { '0' } else { '1' })
            .collect();
        if !groups.contains_key(&code) {
            codes.push(code.clone());
        }
        groups.entry(code).or_default().push(Combined {
            peak,
            members: mp.exps,
        });
    }

    let mut venn = String::new();
    if o.code {
        venn.push_str("Code");
    } else {
        venn.push_str(&o.files.join("\t"));
    }
    venn.push_str("\tTotal\tName\n");
    let mut header = format!(
        "#name (cmd = {})\tchr\tstart\tend\tstrand\tStat\tParent files\tTotal subpeaks",
        o.cmd
    );
    for f in &o.files {
        let _ = write!(header, "\t{}", f);
    }
    header.push('\n');
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    if o.prefix.is_none() {
        let _ = out.write_all(header.as_bytes());
    }
    for k in table_order(codes.iter().map(|c| c.as_str()), HASH_TABLE) {
        let code = &codes[k];
        let mut filename = String::new();
        let mut filestr = String::new();
        if let Some(p) = &o.prefix {
            filename.push_str(p);
            filename.push('_');
        }
        if o.code {
            venn.push_str(code);
            filename.push_str(code);
            filestr.push_str(code);
        } else {
            let mut total = 0;
            for (j, c) in code.chars().enumerate() {
                if j > 0 {
                    venn.push('\t');
                }
                if c == '1' {
                    total += 1;
                    venn.push('X');
                    if total > 1 {
                        filestr.push('|');
                        filename.push('_');
                    }
                    filename.push_str(&o.files[j].replace('/', "_"));
                    filestr.push_str(&o.files[j]);
                }
            }
        }
        let mut text = String::new();
        let list = &groups[code];
        for c in list {
            let p = &c.peak;
            let _ = write!(
                text,
                "{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{:.0}",
                p.name,
                p.chr,
                p.start,
                p.end,
                if p.strand == 0 { '+' } else { '-' },
                p.v,
                filestr,
                p.focus_ratio
            );
            for (f, members) in c.members.iter().enumerate() {
                text.push('\t');
                for (x, &m) in members.iter().enumerate() {
                    if x > 0 {
                        text.push(',');
                    }
                    text.push_str(&sets[f].peaks[m].name);
                }
            }
            text.push('\n');
        }
        if o.prefix.is_some() {
            let mut fp = create(&filename);
            let _ = fp.write_all(header.as_bytes());
            let _ = fp.write_all(text.as_bytes());
            let _ = fp.flush();
        } else {
            let _ = out.write_all(text.as_bytes());
        }
        let _ = writeln!(venn, "\t{}\t{}", list.len(), filestr);
    }
    let _ = out.flush();
    match &o.venn {
        Some(path) if std::fs::write(path, &venn).is_ok() => {}
        Some(path) => {
            eprintln!("!!! Couldn't open venn diagram output file: {} !!!", path);
            eprint!("{}", venn);
        }
        None => eprint!("{}", venn),
    }
}

/// PeakLibrary::getCoBoundPeaks
fn cobound(o: &Opts, max_distance: i32, max_cobound: i32) {
    let mut reference = PeakLibrary::read_file(&o.files[0]);
    reference.table = BIG_TABLE;
    let others = &o.files[1..];
    let keys = reference.keys();
    let mut order = keys.clone();
    {
        let peaks = &reference.peaks;
        order.sort_by(|&a, &b| {
            let (p, q) = (&peaks[a], &peaks[b]);
            crate::tags::chr_cmp(&p.chr, &q.chr)
                .then(p.tag_start.cmp(&q.tag_start))
                .then(p.tag_end.cmp(&q.tag_end))
                .then((p.strand as i8).cmp(&(q.strand as i8)))
        });
    }
    let og: Vec<(i32, i32)> = reference.peaks.iter().map(|p| (p.start, p.end)).collect();
    let mut co = vec![0i32; reference.peaks.len()];
    if max_distance > 0 {
        set_peak_size(&mut reference, max_distance);
    }
    let avg_size = average_peak_size(&reference);
    let total_coverage = coverage(&reference);
    let mut mats: Option<[String; 3]> = o.matrix.as_ref().map(|_| {
        [
            format!(
                "natural log p-values for peak overlaps (+values for divergence) (cmd = {})\tvs Reference Peaks\n",
                o.cmd
            ),
            format!(
                "natural log ratios of observed/expected peak overlaps (cmd = {})\tvs Reference Peaks\n",
                o.cmd
            ),
            format!("peak overlap totals (cmd = {})\tvs Reference Peaks\n", o.cmd),
        ]
    });
    let mut adjusted_total = reference.len() as i32;
    if max_distance > 0 {
        adjusted_total = overlapping(&reference, &reference, true, o.strand, -1)
            .0
            .len() as i32;
    }
    eprintln!("\n\tComparing peaks: (peakfile, overlapping peaks, logRatio(obs/expected), logP)");
    for f in others {
        let mut p = PeakLibrary::read_file(f);
        if max_distance > 0 {
            set_peak_size(&mut p, max_distance);
        }
        let cur_avg = average_peak_size(&p).max(1);
        let cur_coverage = coverage(&p);
        let mut adjusted_i = p.len() as i32;
        if max_distance > 0 {
            adjusted_i = overlapping(&p, &p, true, o.strand, -1).0.len() as i32;
        }
        let (mapping, total_overlap) = overlapping(&reference, &p, false, o.strand, -1);
        let total_common = mapping.len() as i32;
        let by_source: HashMap<usize, &Vec<usize>> = mapping.iter().map(|(s, l)| (*s, l)).collect();
        for &j in &order {
            let mut names = String::new();
            if let Some(list) = by_source.get(&j) {
                co[j] += 1;
                for (k, &m) in list.iter().enumerate() {
                    if k > 0 {
                        names.push(',');
                    }
                    names.push_str(&p.peaks[m].name);
                }
            }
            reference.peaks[j].add_data(&names);
        }
        let (logp, logr);
        if max_distance > 0 {
            let bins = o.gsize / (max_distance as i64 * 2);
            let expected = (adjusted_total as f64 * adjusted_i as f64 / bins as f64) as i64;
            logr = ((total_common as i64).max(1) as f64 / expected.max(1) as f64).ln();
            logp = if logr > 0.0 {
                loghypergeo(
                    bins as u32,
                    adjusted_total as u32,
                    adjusted_i as u32,
                    total_common as u32,
                )
            } else {
                -iloghypergeo(
                    bins as u32,
                    adjusted_total as u32,
                    adjusted_i as u32,
                    total_common as u32,
                )
            };
            eprintln!("\t**\t{}\t{}\t{:.2}\t{:.2}", f, total_common, logr, logp);
        } else {
            let bin = cur_avg.min(avg_size) as i64;
            let bins = o.gsize / bin;
            let expected = (total_coverage as f64 * cur_coverage as f64 / o.gsize as f64) as i64;
            logr = (total_overlap.max(1) as f64 / expected.max(1) as f64).ln();
            let (a, b, c) = (
                (total_coverage / bin) as u32,
                (cur_coverage / bin) as u32,
                (total_overlap / bin) as u32,
            );
            logp = if logr > 0.0 {
                loghypergeo(bins as u32, a, b, c)
            } else {
                -iloghypergeo(bins as u32, a, b, c)
            };
            eprintln!("\t\t{}\t{}\t{:.2}\t{:.2}", f, total_common, logr, logp);
        }
        if let Some(m) = mats.as_mut() {
            let _ = writeln!(m[0], "{}\t{:.6}", f, logp);
            let _ = writeln!(m[1], "{}\t{:.6}", f, logr);
            let _ = writeln!(m[2], "{}\t{}", f, total_common);
        }
    }
    if max_distance > 0 {
        eprintln!(
            "\n\t**\tPairwise stats are approx with fixed distance (-d {}) and -cobound #",
            max_distance
        );
        eprintln!(
            "\t\tThey get worse as the size increases and peaks from a single file start overlapping"
        );
        eprintln!("\t\tTo get accurate ones, adjust peak sizes first with adjustPeakFile.pl and");
        eprintln!(
            "\t\tthen rerun mergePeaks with the \"-d given\" option (only applies to -cobound #)"
        );
    }
    if let (Some(m), Some(name)) = (&mats, &o.matrix) {
        for (s, ext) in m
            .iter()
            .zip([".logPvalue.txt", ".logRatio.txt", ".count.txt"])
        {
            let path = format!("{}{}", name, ext);
            if std::fs::write(&path, s).is_err() {
                eprintln!("!!! Could not open {} for writing!!!", path);
            }
        }
    }
    eprintln!();
    for (p, &(s, e)) in reference.peaks.iter_mut().zip(&og) {
        p.start = s;
        p.end = e;
    }
    let mut header = format!(
        "#Name (cmd = {})\tchr\tstart\tend\tstrand\tstat\tstat2",
        o.cmd
    );
    for f in others {
        let _ = write!(header, "\t{}", f);
    }
    header.push('\n');
    let mut outs: Vec<String> = vec![header; max_cobound as usize + 1];
    let mut totals = vec![0i32; others.len() + 1];
    for &k in &keys {
        let c = co[k] as usize;
        totals[c] += 1;
        outs[c.min(max_cobound as usize)].push_str(&reference.peaks[k].line());
    }
    for (i, text) in outs.iter().enumerate() {
        let path = match &o.prefix {
            Some(p) => format!("{}.coBoundBy{}.txt", p, i),
            None => format!("coBoundBy{}.txt", i),
        };
        if std::fs::write(&path, text).is_err() {
            eprintln!("!!! Couldn't open {} for writing!!!!", path);
        }
    }
    for (i, t) in totals.iter().enumerate() {
        eprint!("\tCo-bound by {} peaks: {}", i, t);
        if i as i32 == max_cobound {
            eprint!(
                " (max: {} effective total)",
                totals[i..].iter().sum::<i32>()
            );
        }
        eprintln!();
    }
}
