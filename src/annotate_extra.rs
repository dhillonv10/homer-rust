//! Extra outputs of `annotatePeaks.pl`: the motif orientation table
//! (`-mlogic`), the motif co-occurrence matrices (`-matrix`) and Genome
//! Ontology enrichment (`-genomeOntology`, i.e. `GenomeOntology.pl` and the
//! `genomeOntology` program).

use crate::annotate::perl_fmt;
use crate::findpeaks::PeakLibrary;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;

/// A motif site as annotatePeaks.pl keeps it.
pub struct MSite {
    /// position of the site's first base relative to the region
    pub p: i64,
    pub len: i64,
    pub minus: bool,
    pub valid: bool,
}

pub struct PeakBrief<'a> {
    pub id: &'a str,
    pub chr: &'a str,
    pub start: &'a str,
    pub end: &'a str,
    pub minus: bool,
}

fn rev_opp_code(code: &str) -> String {
    code.bytes()
        .rev()
        .map(|c| {
            if c < 95 {
                (c + 32) as char
            } else {
                (c - 32) as char
            }
        })
        .collect()
}

/// calcMotifLogic: the order motif sites (by strand) appear in each peak.
/// HOMER lists the peaks, and the codes with equal counts, in Perl hash
/// order; here they come in input / first-seen order.
pub fn motif_logic(
    peaks: &[PeakBrief],
    names: &[String],
    sites: &[HashMap<String, Vec<MSite>>],
    strand: &str,
    file: &str,
) {
    let codes: Vec<char> = (0..names.len()).map(|i| (65 + i as u8) as char).collect();
    let rcodes: Vec<char> = (0..names.len()).map(|i| (97 + i as u8) as char).collect();
    for (i, n) in names.iter().enumerate() {
        eprintln!("\tCodes: {} {} {} {}", n, i, codes[i], rcodes[i]);
    }
    let mut code_counts: Vec<(String, usize)> = Vec::new();
    let mut code_ix: HashMap<String, usize> = HashMap::new();
    let mut p_codes: Vec<String> = Vec::new();
    let mut ass = String::new();
    for (pi, p) in peaks.iter().enumerate() {
        let mut hits: Vec<(i64, char)> = Vec::new();
        for (i, n) in names.iter().enumerate() {
            if let Some(list) = sites[pi].get(n) {
                for s in list.iter().filter(|s| s.valid) {
                    hits.push((s.p, if s.minus { rcodes[i] } else { codes[i] }));
                }
            }
        }
        hits.sort_by_key(|h| h.0);
        let code: String = hits.iter().map(|h| h.1).collect();
        let rv = rev_opp_code(&code);
        let used = if strand == "both" && code > rv {
            rv
        } else {
            code
        };
        match code_ix.get(&used) {
            Some(&k) => code_counts[k].1 += 1,
            None => {
                code_ix.insert(used.clone(), code_counts.len());
                code_counts.push((used.clone(), 1));
            }
        }
        let _ = writeln!(
            ass,
            "{}\t{}\t{}\t{}\t{}\t{}",
            p.id,
            p.chr,
            p.start,
            p.end,
            if p.minus { '-' } else { '+' },
            used
        );
        p_codes.push(used);
    }
    let subs: Vec<usize> = code_counts
        .iter()
        .map(|(code, _)| {
            let r = rev_opp_code(code);
            p_codes
                .iter()
                .filter(|c| c.contains(code.as_str()) || c.contains(r.as_str()))
                .count()
        })
        .collect();
    let total = peaks.len() as f64;
    let mut out = String::from("Motif Name\t+ strand code\t- strand code\n");
    for (i, n) in names.iter().enumerate() {
        let _ = writeln!(out, "{}\t{}\t{}", n, codes[i], rcodes[i]);
    }
    out.push_str("\n\n");
    out.push_str("CRM codes\t# of Peaks\t% of Peaks\t# of Peaks (exact)\t% of Peaks (exact)\n");
    let mut order: Vec<usize> = (0..code_counts.len()).collect();
    order.sort_by(|&a, &b| subs[b].cmp(&subs[a]));
    for k in order {
        let (code, n) = &code_counts[k];
        let _ = writeln!(
            out,
            "{}\t{}\t{:.3}\t{}\t{:.3}",
            if code.is_empty() { "None" } else { code },
            subs[k],
            subs[k] as f64 / total,
            n,
            *n as f64 / total
        );
    }
    out.push_str("\n\n");
    out.push_str("PeakID\tchr\tstart\tend\tstrand\tCRM code\n");
    out.push_str(&ass);
    let _ = fs::write(file, out);
}

// Statistics.pm (Perl) versions: real-valued arguments, 100 iterations.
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
            perl_fmt(x)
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

/// Statistics::logbinomial; None stands for Perl's integer 0.
fn logbinomial_pl(n: f64, k: f64, r: f64, big_n: f64) -> Option<f64> {
    let r = r.max(1.0 / big_n).min((big_n - 1.0) / big_n);
    if k == 0.0 {
        return None;
    }
    Some(logbetai_pl(k, n - k + 1.0, r))
}

fn ilogbinomial_pl(n: f64, k: f64, r: f64, big_n: f64) -> Option<f64> {
    let r = r.max(1.0 / big_n).min((big_n - 1.0) / big_n);
    let (r, k) = (1.0 - r, n - k);
    if k == 0.0 {
        return None;
    }
    Some(logbetai_pl(k, n - k + 1.0, r))
}

/// `-matrix <prefix>`: co-occurrence of every pair of motifs in the peaks.
pub fn motif_matrix(
    prefix: &str,
    names: &[String],
    sites: &[HashMap<String, Vec<MSite>>],
    avg_size: f64,
    min_dist: f64,
    max_dist: f64,
) {
    let num_peaks = sites.len() as f64;
    let mut stats = String::from(
        "Motif1:Motif2\tTotalPeaks\tPeaks with Motif2\tPeaks with Motif1\tPeaks with Both\tExpected Overlap\tObserved/Expected\tlogPvalue\n",
    );
    eprintln!("\tCalculating motif co-occurrence matrix");
    let nm = names.len();
    let mut logp_m = vec![vec![String::new(); nm]; nm];
    let mut ratio_m = vec![vec![String::new(); nm]; nm];
    let mut count_m = vec![vec![String::new(); nm]; nm];
    let mut num_sites: Vec<usize> = vec![0; nm];
    let mid = |s: &MSite| s.p + s.len.div_euclid(2);
    let count_sites = |list: &[MSite], cur: f64| -> usize {
        let narray = list.len();
        let mut nm = 1;
        let mut k = 0usize;
        while k + 1 < narray {
            let pos1 = mid(&list[k]);
            let mut z = k + 1;
            while z < narray && (((pos1 - mid(&list[z])).abs()) as f64) < cur {
                z += 1;
            }
            if z < narray {
                nm += 1;
                k = z;
            }
            k += 1;
        }
        nm
    };
    for i in 0..nm {
        for j in i..nm {
            let (mut n1, mut n2, mut n) = (0usize, 0usize, 0usize);
            let (mut nmotifs1, mut _nmotifs2) = (0usize, 0usize);
            let mut cur = min_dist;
            if i == j && cur < 4.0 {
                cur = 4.0;
            }
            for peak in sites {
                let l1 = peak.get(&names[i]);
                let l2 = peak.get(&names[j]);
                if let Some(l) = l1 {
                    n1 += 1;
                    nmotifs1 += count_sites(l, cur);
                }
                if let Some(l) = l2 {
                    n2 += 1;
                    _nmotifs2 += count_sites(l, cur);
                }
                if let (Some(a), Some(b)) = (l1, l2) {
                    let hit = a.iter().any(|m1| {
                        b.iter().any(|m2| {
                            let d = ((mid(m1) - mid(m2)).abs()) as f64;
                            d >= cur && d <= max_dist
                        })
                    });
                    if hit {
                        n += 1;
                    }
                }
            }
            let mut expected_overlap = n1 as f64 * n2 as f64 / num_peaks;
            if i == j {
                let avg_per_peak = nmotifs1 as f64 / num_peaks;
                let lb =
                    logbinomial_pl(avg_size, 2.0, avg_per_peak / avg_size, avg_size * num_peaks)
                        .unwrap_or(0.0);
                expected_overlap = lb.exp() * num_peaks;
            }
            let expected = expected_overlap;
            if expected_overlap < 0.5 {
                expected_overlap = 0.5;
            }
            let ratio = n as f64 / expected_overlap;
            let back = expected_overlap / num_peaks;
            let logp = if ratio >= 1.0 {
                logbinomial_pl(num_peaks, n as f64, back, num_peaks)
                    .map_or("0".to_string(), perl_fmt)
            } else {
                // -1 * (integer 0) is 0
                ilogbinomial_pl(num_peaks, n as f64, back, num_peaks)
                    .map_or("0".to_string(), |v| perl_fmt(-v))
            };
            let ratio_s = perl_fmt(ratio);
            logp_m[i][j] = logp.clone();
            logp_m[j][i] = logp.clone();
            ratio_m[i][j] = ratio_s.clone();
            ratio_m[j][i] = ratio_s.clone();
            count_m[i][j] = n.to_string();
            count_m[j][i] = n.to_string();
            num_sites[i] = n1;
            num_sites[j] = n2;
            let _ = writeln!(
                stats,
                "{}:{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                names[i],
                names[j],
                sites.len(),
                n1,
                n2,
                n,
                perl_fmt(expected),
                ratio_s,
                logp
            );
        }
    }
    let _ = fs::write(format!("{}.stats.txt", prefix), stats);
    let heads = [
        (
            "logPvalue",
            "values are natural log, + values for divergence",
            &logp_m,
        ),
        ("ratio", "observed/expected", &ratio_m),
        ("count", "Overlap Counts", &count_m),
    ];
    for (suffix, what, m) in heads {
        let mut out = format!("Motif Name (# sites) [{}]", what);
        for (k, n) in names.iter().enumerate() {
            let _ = write!(out, "\t{} ({})", n, num_sites[k]);
        }
        out.push('\n');
        for (i, n) in names.iter().enumerate() {
            let _ = write!(out, "{} ({})", n, num_sites[i]);
            for v in &m[i] {
                out.push('\t');
                out.push_str(v);
            }
            out.push('\n');
        }
        let _ = fs::write(format!("{}.{}.matrix.txt", prefix, suffix), out);
    }
}

// ---------------------------------------------------------------------
// Genome Ontology
// ---------------------------------------------------------------------

/// factlnD, which prints "1.0" to stdout for a negative argument (kept in
/// `junk`, as it lands in genomeOntology's output, after the average size).
fn factln_d(nn: i32, junk: &mut String) -> f64 {
    if nn < 0 {
        eprintln!("negative factorial");
        junk.push_str("1.0");
        return 0.0;
    }
    crate::stats::factln(nn as i64)
}

fn bicoln_d(nn: u32, k: u32, junk: &mut String) -> f64 {
    factln_d(nn as i32, junk) - factln_d(k as i32, junk) - factln_d(nn.wrapping_sub(k) as i32, junk)
}

fn loghypergeo_d(big_n: u32, n1: u32, n2: u32, n: u32, junk: &mut String) -> f64 {
    let min_index = n1.min(n2) as i32;
    let c3 = bicoln_d(big_n, n2, junk);
    let mut total = 0.0;
    let mut i = n as i32;
    while i <= min_index {
        let c1 = bicoln_d(n1, i as u32, junk);
        let c2 = bicoln_d(big_n.wrapping_sub(n1), n2.wrapping_sub(i as u32), junk);
        let p = (c2 + c1) - c3;
        if i == n as i32 {
            total = p;
        } else {
            total += (1.0 + (p - total).exp()).ln();
        }
        i += 1;
    }
    total
}

fn iloghypergeo_d(big_n: u32, n1: u32, n2: u32, n: u32, junk: &mut String) -> f64 {
    let lower = (n1.wrapping_add(n2).wrapping_sub(big_n) as i32).max(0);
    let c3 = bicoln_d(big_n, n2, junk);
    let mut total = 0.0;
    let mut i = n as i32;
    while i >= lower {
        let c1 = bicoln_d(n1, i as u32, junk);
        let c2 = bicoln_d(big_n.wrapping_sub(n1), n2.wrapping_sub(i as u32), junk);
        let p = (c2 + c1) - c3;
        if i == n as i32 {
            total = p;
        } else {
            total += (1.0 + (p - total).exp()).ln();
        }
        i -= 1;
    }
    total
}

/// PeakLibrary::calculateCoverage: bp covered by the merged peaks.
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

/// PeakLibrary::getOverlappingPeaks with `-d given` on both strands: the
/// number of peaks of `a` overlapping any of `b`, and the overlap in bp.
fn overlap_given(a: &PeakLibrary, b: &PeakLibrary) -> (usize, i64) {
    let mut common = 0usize;
    let mut overlap = 0i64;
    for chr in a.chr_names() {
        let Some(bl) = b.chrs.get(&chr) else {
            continue;
        };
        let pa = &a.chrs[&chr].0;
        let pb = &bl.0;
        let mut done_pos = 0i32;
        let mut set_index = 0usize;
        for &i in pa {
            let p = &a.peaks[i];
            while set_index < pb.len() && b.peaks[pb[set_index]].end.wrapping_add(1) < p.start {
                set_index += 1;
            }
            if set_index == pb.len() {
                break;
            }
            let mut found = false;
            let mut done = done_pos;
            for &j in &pb[set_index..] {
                let q = &b.peaks[j];
                if q.start.wrapping_sub(1) > p.end {
                    break;
                }
                let cend = q.end.min(p.end);
                let cstart = q.start.max(p.start).max(done);
                if (q.start >= p.start && q.start <= p.end)
                    || (q.end >= p.start && q.end <= p.end)
                    || (q.start <= p.start && q.end >= p.end)
                {
                    if cend > done {
                        overlap += (cend - cstart + 1) as i64;
                        done = cend;
                    }
                    found = true;
                }
            }
            done_pos = p.end;
            if found {
                common += 1;
            }
        }
    }
    (common, overlap)
}

/// `genomeOntology -d given -gsize <g> <ref> -file <list>`: overlap of the
/// reference regions with each annotation file. Rows in file order.
fn genome_ontology_table(
    refp: &PeakLibrary,
    files: &[String],
    gsize: i64,
) -> (String, Vec<String>) {
    let ref_cov = coverage(refp);
    let ref_n = refp.len() as i32;
    let ref_avg = if ref_n > 0 {
        (ref_cov / ref_n as i64) as i32
    } else {
        0
    };
    let header = format!(
        "PeakFile/Annotation\t#features[ref={}]\tCoverage(bp)[ref={}]\tAvgFeatureSize[ref={}]\tOverlap(#peaks)\tOverlap(bp)\tExpected Overlap(bp, gsize={})\tLog Ratio Enrichment\tLog P-value(+ underrepresented)\tP-value\n",
        ref_n,
        ref_cov,
        ref_avg,
        crate::findpeaks::fmt_e(gsize as f64, 2)
    );
    use rayon::prelude::*;
    let rows: Vec<String> = files
        .par_iter()
        .map(|f| {
            let p = PeakLibrary::read_file(f);
            let qn = p.len() as i32;
            let qcov = coverage(&p);
            let (common, total_overlap) = overlap_given(refp, &p);
            drop(p);
            if qn < 1 {
                return String::new();
            }
            let mut junk = String::new();
            let qavg = (qcov / qn as i64) as i32;
            let bin = ref_avg as i64;
            let bins = gsize / bin;
            let exp_overlap = (ref_cov as f64 * qcov as f64 / gsize as f64) as i64;
            let top = total_overlap.max(1);
            let bottom = exp_overlap.max(1);
            let logr = (top as f64 / bottom as f64).ln();
            let args = (
                bins as i32 as u32,
                (ref_cov / bin) as i32 as u32,
                (qcov / bin) as i32 as u32,
                (total_overlap / bin) as i32 as u32,
            );
            let (logp, pv) = if logr > 0.0 {
                let l = loghypergeo_d(args.0, args.1, args.2, args.3, &mut junk);
                (l, l.exp())
            } else {
                let l = -iloghypergeo_d(args.0, args.1, args.2, args.3, &mut junk);
                (l, (-l).exp())
            };
            format!(
                "{}\t{}\t{}\t{}{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\n",
                f,
                qn,
                qcov,
                qavg,
                junk,
                common,
                total_overlap,
                exp_overlap,
                logr,
                logp,
                crate::findpeaks::fmt_e(pv, 2)
            )
        })
        .collect();
    (header, rows.into_iter().filter(|r| !r.is_empty()).collect())
}

/// The location HOMER's config gives a genome package, as
/// HomerConfig builds it ("$homeDir/<location>").
fn genome_location(genome: &str) -> Option<String> {
    let home = crate::homerdata::homer_dir()?;
    let text = fs::read_to_string(home.join("config.txt")).ok()?;
    let mut section = "";
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        if !line.contains('\t') {
            section = line;
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if section == "GENOMES" && f.len() >= 5 && f[0] == genome {
            return Some(format!("{}/.//{}", home.to_string_lossy(), f[4]));
        }
    }
    None
}

/// `GenomeOntology.pl <peak file> <genome> <output directory>` as
/// annotatePeaks.pl runs it (default genome size, no control).
/// Annotation groups, and results with equal scores, come in name / file
/// order where HOMER's come in Perl hash order.
pub fn genome_ontology(pos_text: &str, pos_name: &str, genome: &str, out_dir: &str) {
    let Some(loc) = genome_location(genome) else {
        let home = crate::homerdata::homer_dir()
            .map_or(String::new(), |h| format!("{}/./", h.to_string_lossy()));
        eprintln!("!!!!Genome {} not found in {}/config.txt\n", genome, home);
        eprintln!(
            "\tTo check if is available, run \"perl {}/configureHomer.pl -list\"",
            home
        );
        eprintln!(
            "\tIf so, add it by typing \"perl {}/configureHomer.pl -install {}\"",
            home, genome
        );
        eprintln!();
        return;
    };
    let genome_dir = format!("{}/", loc);
    eprintln!("\tInput is a Peak file");
    let gsize: i64 = 2_000_000_000;
    let ann_dir = format!("{}annotations/", genome_dir);
    let mut dirs: Vec<String> = fs::read_dir(&ann_dir)
        .map(|r| {
            r.filter_map(|e| e.ok())
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    dirs.sort();
    if dirs.is_empty() {
        eprintln!("!!! Something could be wrong - didn't see any directories in the directory:");
        eprintln!("\t{}", ann_dir);
        return;
    }
    let _ = fs::create_dir_all(out_dir);
    let refp = PeakLibrary::from_text(pos_text);
    let mut html = format!(
        "<HTML><HEAD><TITLE>Genome Ontology Results for {0}</TITLE></HEAD><BODY>\n<H1>Genome Ontology Enrichment Results</H1>\n<p>Input file: {0} (peak file)\n</p>\n<p>Links to enrichment analysis for each set of annotations:</p>\n<UL>\n",
        pos_name
    );
    let mut header: Vec<String> = Vec::new();
    let (mut total_input, mut total_input_bp) = (String::new(), String::new());
    // (score, id, group, fields)
    let mut all: Vec<(f64, String, String, Vec<String>)> = Vec::new();
    let num_dirs = dirs.len();
    for (i, dname) in dirs.iter().enumerate() {
        let dir = format!("{}{}", ann_dir, dname);
        let mut files: Vec<String> = fs::read_dir(&dir)
            .map(|r| {
                r.filter_map(|e| e.ok())
                    .map(|e| e.file_name().to_string_lossy().into_owned())
                    .collect()
            })
            .unwrap_or_default();
        let count = files.len();
        if count < 1 {
            eprintln!(
                "\tAnalyzing {} of {} annotation sets ({} - {} total) Skipping...",
                i + 1,
                num_dirs,
                dname,
                count
            );
            continue;
        }
        eprintln!(
            "\tAnalyzing {} of {} annotation sets ({} - {} total)",
            i + 1,
            num_dirs,
            dname,
            count
        );
        files.sort();
        let paths: Vec<String> = files.iter().map(|f| format!("{}/{}", dir, f)).collect();
        let (head, rows) = genome_ontology_table(&refp, &paths, gsize);
        let mut out = format!("Name\t{}", head);
        let hl: Vec<&str> = head.split('\t').collect();
        let strip = |s: &str| -> (String, String) {
            match (s.find("[ref="), s.rfind(']')) {
                (Some(a), Some(b)) if b > a => (
                    format!("{}{}", &s[..a], &s[b + 1..]),
                    s[a + 5..b].to_string(),
                ),
                _ => (s.to_string(), String::new()),
            }
        };
        let mut hv: Vec<String> = hl.iter().map(|s| s.to_string()).collect();
        let (h1, t1) = strip(hl[1]);
        let (h2, t2) = strip(hl[2]);
        hv[1] = h1;
        hv[2] = h2;
        total_input = t1;
        total_input_bp = t2;
        if header.is_empty() {
            header = hv;
        }
        let mut results: Vec<(f64, String, String)> = Vec::new();
        for og in rows {
            let og = og.trim_end_matches('\n').to_string();
            let line: Vec<String> = og.split('\t').map(|s| s.to_string()).collect();
            let mut id = line[0].rsplit('/').next().unwrap_or("").to_string();
            if let Some(s) = id.strip_suffix(".ann.txt") {
                id = s.to_string();
            }
            let score = line.get(8).map_or(0.0, |s| crate::annotate::perl_num(s));
            results.retain(|r| r.1 != id);
            results.push((score, id.clone(), og.clone()));
            all.push((score, id, dname.clone(), line));
        }
        results.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        for (_, id, og) in &results {
            let _ = writeln!(out, "{}\t{}", id, og);
        }
        let _ = fs::write(format!("{}/{}.genomeOntology.txt", out_dir, dname), out);
        let _ = writeln!(
            html,
            "\t<LI>{0} - <A HREF=\"{0}.genomeOntology.txt\">{0}.genomeOntology.txt</A> ({1} total annotations)</LI>",
            dname, count
        );
    }
    html.push_str("</UL>\n");
    html.push_str("<BR/><H4>Ranked list of results: (Positive log P-values signify divergence - Stuff at the bottom may be significantly NOT associated)</H4>\n");
    let _ = writeln!(
        html,
        "<P>Total Input Regions ({}): {}, {} bp</P>",
        pos_name, total_input, total_input_bp
    );
    html.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\"><TR>\n");
    html.push_str("   <TD>P-value</TD><TD>Log P-value</TD>\n");
    html.push_str("<TD>Annotation</TD><TD>Ann Group</TD>");
    for h in header.iter().skip(1) {
        let _ = write!(html, "<TD>{}</TD>", h);
    }
    html.push_str("</TR>\n");
    all.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    for (_, id, gid, d) in &all {
        let log_p = d.get(8).cloned().unwrap_or_default();
        let p_s = d.get(9).cloned().unwrap_or_default();
        let p = crate::annotate::perl_num(&p_s);
        if p > 0.00001 {
            continue;
        }
        let p_out = if p < 1e-50 {
            let v = -crate::annotate::perl_num(&log_p).abs() / 2.303;
            format!("1e{}", perl_fmt(v.floor()))
        } else {
            p_s.clone()
        };
        let id = if id.len() > 100 {
            format!("{}...", &id[..100])
        } else {
            id.clone()
        };
        let _ = writeln!(html, "\t<TR><TD>{}</TD><TD>{}</TD>", p_out, log_p);
        let _ = writeln!(html, "<TD>{}</TD><TD>{}</TD>", id, gid);
        for f in d.iter().skip(1) {
            let _ = write!(html, "<TD>{}</TD>", f);
        }
        html.push_str("</TR>\n");
        html.push_str("\t</TR>");
    }
    html.push_str("</TABLE>\n");
    html.push_str("</BODY></HTML>\n");
    let _ = fs::write(format!("{}/GenomeOntology.html", out_dir), html);
}

/// A promoter set of config.txt's PROMOTERS section (`-TSS <set>`).
pub struct PromoterSet {
    /// `<directory>/<set>.pos`
    pub file: std::path::PathBuf,
    pub start: i64,
    pub end: i64,
}

pub fn promoter_set(name: &str) -> Option<PromoterSet> {
    let home = crate::homerdata::homer_dir()?;
    let text = std::fs::read_to_string(home.join("config.txt")).ok()?;
    let mut mode = "";
    for l in text.lines() {
        let l = l.replace('\r', "");
        let l = match l.find('#') {
            Some(i) => &l[..i],
            None => &l[..],
        };
        let l = l.trim_start();
        if l.is_empty() {
            continue;
        }
        for m in ["SOFTWARE", "ORGANISMS", "PROMOTERS", "GENOMES", "SETTINGS"] {
            if l.starts_with(m) {
                mode = m;
            }
        }
        let f: Vec<&str> = l.split('\t').collect();
        if mode != "PROMOTERS" || f.len() < 5 || f[0] != name {
            continue;
        }
        let params: Vec<&str> = f.get(5).map_or(Vec::new(), |p| p.split(',').collect());
        let num = |i: usize| {
            params
                .get(i)
                .map_or(0, |v| crate::annotate::perl_num(v) as i64)
        };
        let dir = format!("{}/{}", home.display(), f[4]);
        return Some(PromoterSet {
            file: std::path::PathBuf::from(format!("{}/{}.pos", dir, name)),
            start: num(3),
            end: num(4),
        });
    }
    None
}
