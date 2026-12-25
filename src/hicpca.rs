//! runHiCpca.pl (Hi-C compartments by principal component analysis of the
//! correlation matrix) and findHiCCompartments.pl (domains from PC1).
//!
//! The correlation matrices come from `homer-rs analyzeHiC -distNorm -corr`,
//! as HOMER's script gets them from analyzeHiC. HOMER hands each matrix to
//! R's princomp(); homer-rs computes the same components itself (the
//! leading eigenvectors of the correlation matrix, by Lanczos iteration),
//! or runs R exactly as HOMER does when given `-rpath`.
//!
//! `-cluster` ports the `homerTools cluster` (average-linkage clustering of
//! the correlation matrix, its .gtr round trip and `-gtr -thresh`) and
//! cluster2bed.pl steps HOMER runs per chromosome; HOMER's own bugs are kept
//! (see run_hic_pca_cmd). HOMER's undocumented subcompartment mode (`-sub`,
//! `-bedGraph`) is unfinished in v5.1 and is refused with an error.

use crate::annotate::perl_fmt;
use std::collections::HashMap;
use std::fs;
use std::io::{self, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::Mutex;

fn usage() -> ! {
    eprintln!(
        "\n\tUsage: homer-rs runHiCpca <output prefix> <HiC directory> [options]\n\
\n\tIf first argument is 'auto', pca file will be placed in tag directory\n\
\n\tOptions:\n\
\t\t-res <#> (resolution in bp, default: 50000)\n\
\t\t-window <#> (overlapping window resolution in bp, i.e. superRes, default: 100000)\n\
\t\t-active <K4me+ regions> (Regions to use to help decide sign on principal component [active=+])\n\
\t\t-inactive <K4me- regions> (Regions to use to help decide sign on principal component [inactive=-])\n\
\t\t\t-genome <genome> (If you don't have seed regions, this will use the TSS file as active seeds)\n\
\t\t-corrDepth <#> (number of expected reads needed per data point when calculating correlation, default: 3)\n\
\t\t-std <#> (exclude regions with sequencing depth exceeding # std deviations, default: 8)\n\
\t\t-min <#> (exclude regions with sequencing depth less than this fraction of mean, default: 0.05)\n\
\t\t-pc <#> (number of principal components to report, default: 1)\n\
\t\t-cpu <#> (number of CPUs to use, default: 1)\n\
\t\t-rpath <path to R> (compute the components with R's princomp(), as HOMER does;\n\
\t\t\tby default homer-rs computes them itself and needs no R)\n\
\t\t-customRegions <regions peak/BED file> (instead of analysis by chr, separate by these regions, i.e. arms)\n\
\n\tAlternate usage:\n\
\t\t-cluster <#> (cluster correlation matrix, define clusters using correlation threshold: i.e. 0.25)\n\
\t\t-minp <#> (minimum cluster size, as fraction of chromosome, default: 0.02)\n\
\t\t\t(as in HOMER, the domains are left in <random><chr>.cluster.txt files in the\n\
\t\t\tcurrent directory and <prefix>.cluster.bedGraph holds only its track line)\n\
\n\tOutput files:\n\
\t\t<prefix>.PC1.txt - peak file containing coordinates along the principal components\n\
\t\t<prefix>.PC1.bedGraph - UCSC upload file showing PC1 values across the genome\n\
\n\t(-sub/-bedGraph, HOMER's unfinished subcompartment analysis, are not available)\n"
    );
    std::process::exit(0);
}

/// Perl's numeric value of a string: its leading number, else 0.
fn pnum(s: &str) -> f64 {
    crate::tags::scan_float(s.trim()).unwrap_or(0.0)
}

/// Statistics::avevar's variance.
fn perl_var(d: &[f64]) -> f64 {
    let n = d.len();
    if n < 2 {
        return 0.0;
    }
    let ave = d.iter().sum::<f64>() / n as f64;
    if n < 3 {
        return ((d[0] - d[1]) / 2.0).abs();
    }
    let (mut ep, mut var) = (0.0, 0.0);
    for &x in d {
        let s = x - ave;
        ep += s;
        var += s * s;
    }
    (var - ep * ep / n as f64) / (n as f64 - 1.0)
}

/// One chromosome's correlation matrix, reduced as runHiCpca's reformatForR
/// does: rows (and the matching columns) without variance are dropped.
struct CorrInput {
    names: Vec<String>,
    values: Vec<Vec<f64>>,
    /// the text R would read
    r_text: String,
}

fn reformat(text: &str) -> CorrInput {
    let lines: Vec<Vec<&str>> = text
        .lines()
        .map(|l| l.trim_end_matches('\r').split('\t').collect())
        .collect();
    let mut good = vec![true];
    for l in lines.iter().skip(1) {
        let v: Vec<f64> = l.iter().skip(2).map(|s| pnum(s)).collect();
        good.push(perl_var(&v) >= 1e-20);
    }
    let mut r_text = String::new();
    let mut names = Vec::new();
    let mut values = Vec::new();
    for (c, l) in lines.iter().enumerate() {
        if !good[c] {
            continue;
        }
        let line = &l[1.min(l.len())..];
        if c > 0 {
            r_text += line.first().copied().unwrap_or("");
        }
        let mut row = Vec::new();
        for i in 1..good.len() {
            if good[i] {
                let s = line.get(i).copied().unwrap_or("");
                r_text.push('\t');
                r_text += s;
                if c > 0 {
                    row.push(pnum(s));
                }
            }
        }
        r_text.push('\n');
        if c > 0 {
            names.push(line.first().copied().unwrap_or("").to_string());
            values.push(row);
        }
    }
    CorrInput {
        names,
        values,
        r_text,
    }
}

/// Eigenvalues and vectors of a symmetric tridiagonal matrix (implicit QL,
/// tqli): `d` diagonal, `e` off-diagonal (e[0] unused). Returns the columns
/// of `z`, the eigenvectors.
fn tqli(d: &mut [f64], e: &mut [f64], z: &mut [Vec<f64>]) {
    let n = d.len();
    for i in 1..n {
        e[i - 1] = e[i];
    }
    if n > 0 {
        e[n - 1] = 0.0;
    }
    for l in 0..n {
        let mut iter = 0;
        loop {
            let mut m = l;
            while m + 1 < n {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 300 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r.abs() } else { -r.abs() });
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut i = m;
            let mut early = false;
            while i > l {
                i -= 1;
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    early = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for zk in z.iter_mut() {
                    let f2 = zk[i + 1];
                    zk[i + 1] = s * zk[i] + c * f2;
                    zk[i] = c * zk[i] - s * f2;
                }
            }
            if early {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
}

/// The `k` leading eigenpairs of the correlation matrix C = Z'Z/n of the
/// standardized data Z (n x p), by Lanczos iteration with full
/// reorthogonalization; C is never formed.
fn leading_eigen(z: &[Vec<f64>], p: usize, k: usize) -> Vec<(f64, Vec<f64>)> {
    let n = z.len();
    let matvec = |v: &[f64]| -> Vec<f64> {
        let zv: Vec<f64> = z
            .iter()
            .map(|row| row.iter().zip(v).map(|(a, b)| a * b).sum())
            .collect();
        let mut out = vec![0.0; p];
        for (row, &s) in z.iter().zip(&zv) {
            for (o, &a) in out.iter_mut().zip(row) {
                *o += a * s;
            }
        }
        for o in out.iter_mut() {
            *o /= n as f64;
        }
        out
    };
    let mut q: Vec<Vec<f64>> = Vec::new();
    let mut alpha: Vec<f64> = Vec::new();
    let mut beta: Vec<f64> = Vec::new();
    let mut v: Vec<f64> = (0..p).map(|i| 1.0 + (i % 7) as f64 * 0.01).collect();
    let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter_mut().for_each(|x| *x /= nv);
    let mut result = Vec::new();
    for m in 0..p {
        let mut w = matvec(&v);
        let a: f64 = w.iter().zip(&v).map(|(x, y)| x * y).sum();
        q.push(v.clone());
        alpha.push(a);
        // full reorthogonalization, twice
        for _ in 0..2 {
            for qi in &q {
                let c: f64 = w.iter().zip(qi).map(|(x, y)| x * y).sum();
                w.iter_mut().zip(qi).for_each(|(x, y)| *x -= c * y);
            }
        }
        let b = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        let size = m + 1;
        let check = size >= k && (size % 5 == 0 || b < 1e-12 || size == p);
        if check {
            let mut d = alpha.clone();
            let mut e = vec![0.0; size];
            e[1..size].copy_from_slice(&beta[..(size - 1)]);
            let mut s: Vec<Vec<f64>> = (0..size)
                .map(|i| (0..size).map(|j| (i == j) as u8 as f64).collect())
                .collect();
            tqli(&mut d, &mut e, &mut s);
            let mut idx: Vec<usize> = (0..size).collect();
            idx.sort_by(|&x, &y| d[y].partial_cmp(&d[x]).unwrap_or(std::cmp::Ordering::Equal));
            let top = d[idx[0]].abs().max(1e-300);
            let done = b < 1e-12
                || size == p
                || idx[..k]
                    .iter()
                    .all(|&c| (b * s[size - 1][c]).abs() <= 1e-14 * top);
            if done {
                for &c in &idx[..k.min(size)] {
                    let mut vec = vec![0.0; p];
                    for (row, qi) in q.iter().enumerate() {
                        let f = s[row][c];
                        vec.iter_mut().zip(qi).for_each(|(x, y)| *x += f * y);
                    }
                    let nrm = vec.iter().map(|x| x * x).sum::<f64>().sqrt();
                    vec.iter_mut().for_each(|x| *x /= nrm);
                    // a fixed sign: components sum to a positive number
                    if vec.iter().sum::<f64>() < 0.0 {
                        vec.iter_mut().for_each(|x| *x = -*x);
                    }
                    result.push((d[c], vec));
                }
                return result;
            }
        }
        if b < 1e-12 {
            break;
        }
        beta.push(b);
        v = w.iter().map(|x| x / b).collect();
    }
    result
}

/// princomp(data, cor=TRUE)$scores[, 1:k]
fn princomp_scores(x: &[Vec<f64>], k: usize) -> Vec<Vec<f64>> {
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let p = x[0].len();
    let mut cen = vec![0.0; p];
    for row in x {
        cen.iter_mut().zip(row).for_each(|(c, v)| *c += v);
    }
    cen.iter_mut().for_each(|c| *c /= n as f64);
    let mut sd = vec![0.0; p];
    for row in x {
        for j in 0..p {
            sd[j] += (row[j] - cen[j]) * (row[j] - cen[j]);
        }
    }
    sd.iter_mut().for_each(|s| *s = (*s / n as f64).sqrt());
    let z: Vec<Vec<f64>> = x
        .iter()
        .map(|row| {
            (0..p)
                .map(|j| {
                    if sd[j] > 0.0 {
                        (row[j] - cen[j]) / sd[j]
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect();
    let eig = leading_eigen(&z, p, k.min(p));
    z.iter()
        .map(|row| {
            eig.iter()
                .map(|(_, v)| row.iter().zip(v).map(|(a, b)| a * b).sum())
                .collect()
        })
        .collect()
}

/// R's write.table of the scores, as runHiCpca reads it back:
/// (region name, score strings).
fn r_scores(rpath: &str, input: &CorrInput, ncomp: usize, tag: &str) -> Vec<(String, Vec<String>)> {
    let data = format!("{}.PCA.data.txt", tag);
    let out = format!("{}.PCA.txt", tag);
    let _ = fs::write(&data, &input.r_text);
    let script = format!(
        "data <- as.matrix(read.table(\"{}\"))\npcdat = princomp(data,cor=TRUE)\nwrite.table(as.matrix(pcdat$scores[,1:{}]),file=\"{}\",sep=\"\\t\")\n",
        data, ncomp, out
    );
    let child = Command::new(rpath)
        .arg("--no-save")
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn();
    if let Ok(mut c) = child {
        if let Some(mut si) = c.stdin.take() {
            let _ = si.write_all(script.as_bytes());
        }
        let _ = c.wait();
    }
    let text = fs::read_to_string(&out).unwrap_or_default();
    let _ = fs::remove_file(&data);
    let _ = fs::remove_file(&out);
    text.lines()
        .skip(1)
        .map(|l| {
            let l = l.replace(['"', '\r'], "");
            let mut c = l.split('\t').map(|s| s.to_string());
            let id = c.next().unwrap_or_default();
            (id, c.collect())
        })
        .collect()
}

fn split_region(id: &str) -> (String, i64) {
    // /^(.+?)\-(\d+)$/
    if let Some(p) = id.rfind('-') {
        let (c, s) = (&id[..p], &id[p + 1..]);
        if !c.is_empty() && !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) {
            // the lazy match takes the first '-' followed only by digits
            let first = id
                .match_indices('-')
                .find(|(i, _)| {
                    *i > 0 && id[i + 1..].bytes().all(|b| b.is_ascii_digit()) && i + 1 < id.len()
                })
                .map(|(i, _)| i)
                .unwrap_or(p);
            return (
                id[..first].to_string(),
                id[first + 1..].parse().unwrap_or(0),
            );
        }
    }
    (String::new(), 0)
}

/// mergePeaks -d given <regions> <seeds> -cobound 1: the line count of
/// coBoundBy1.txt, as `wc -l` gives it.
fn cobound_lines(regions: &str, seeds: &str, prefix: &str) -> f64 {
    let exe = match std::env::current_exe() {
        Ok(e) => e,
        Err(_) => return 0.0,
    };
    let _ = Command::new(exe)
        .args([
            "mergePeaks",
            "-d",
            "given",
            regions,
            seeds,
            "-cobound",
            "1",
            "-prefix",
            prefix,
        ])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status();
    let f = format!("{}.coBoundBy1.txt", prefix);
    let n = fs::read(&f)
        .map(|b| b.iter().filter(|&&c| c == b'\n').count())
        .unwrap_or(0);
    let _ = fs::remove_file(&f);
    let _ = fs::remove_file(format!("{}.coBoundBy0.txt", prefix));
    n as f64
}

/// getDirectionAndStd: the factor PC1 is multiplied by, so that PC1 is
/// positive where the active seeds are and has unit spread.
fn direction(
    scores: &[(String, Vec<String>)],
    res: i64,
    active: &str,
    inactive: &str,
    tag: &str,
) -> f64 {
    if active.is_empty() && inactive.is_empty() {
        return 1.0;
    }
    let (mut pos, mut neg) = (String::new(), String::new());
    let (mut pos_total, mut neg_total) = (0.0, 0.0);
    let (mut std, mut std_n) = (0.0, 0.0);
    for (id, v) in scores {
        let s1 = v.first().map(|s| s.as_str()).unwrap_or("");
        let v1 = pnum(s1);
        std += v1 * v1;
        std_n += 1.0;
        let (chr, start) = split_region(id);
        let line = format!("{}\t{}\t{}\t{}\t+\t{}\n", id, chr, start, start + res, s1);
        if v1 > 0.0 {
            pos += &line;
            pos_total += 1.0;
        } else {
            neg += &line;
            neg_total += 1.0;
        }
    }
    let (pf, nf) = (format!("{}.pos.tmp", tag), format!("{}.neg.tmp", tag));
    let _ = fs::write(&pf, pos);
    let _ = fs::write(&nf, neg);
    if std_n > 0.0 {
        std = (std / std_n).sqrt();
    }
    let (mut pos_a, mut neg_a, mut pos_i, mut neg_i) = (1.0, 1.0, 1.0, 1.0);
    if !active.is_empty() {
        pos_a = cobound_lines(&pf, active, tag);
        neg_a = cobound_lines(&nf, active, tag);
    }
    if !inactive.is_empty() {
        pos_i = cobound_lines(&pf, inactive, tag);
        neg_i = cobound_lines(&nf, inactive, tag);
    }
    let _ = fs::remove_file(&pf);
    let _ = fs::remove_file(&nf);
    // (both seed sets empty returned above, so one branch always applies)
    let (dp, dn) = if !active.is_empty() && !inactive.is_empty() {
        ((1.0 + pos_a) / (1.0 + pos_i), (1.0 + neg_a) / (1.0 + neg_i))
    } else if !active.is_empty() {
        (
            (1.0 + pos_a) / (pos_total + 1.0),
            (1.0 + neg_a) / (neg_total + 1.0),
        )
    } else {
        (
            (1.0 + neg_i) / (neg_total + 1.0),
            (1.0 + pos_i) / (pos_total + 1.0),
        )
    };
    eprintln!("\tRatio of pos in active to inactive: {}", perl_fmt(dp));
    eprintln!("\tRatio of neg in active to inactive: {}", perl_fmt(dn));
    if std < 1e-20 {
        std = 1.0;
        eprintln!("!!! Something is wrong - std of PC1 values is very small (setting std=1)");
    }
    if dp > dn { 1.0 / std } else { -1.0 / std }
}

/// cluster2bedgraph.pl <file> <res> <name>
fn cluster2bedgraph(text: &str, res: i64, track: &str) -> String {
    let mut header: Vec<String> = Vec::new();
    let mut max: HashMap<String, i64> = HashMap::new();
    // HOMER keys the rows by their first value, so rows with the same
    // value keep only the last one
    let mut data: HashMap<String, (String, i64, Vec<String>)> = HashMap::new();
    for (k, raw) in text.lines().enumerate() {
        let l = raw.replace(['\r', '"'], "");
        let mut c: Vec<String> = l.split('\t').map(|s| s.to_string()).collect();
        if k == 0 {
            c.remove(0);
            header = c;
            continue;
        }
        let (chr, p) = split_region(&c[0]);
        let e = max.entry(chr.clone()).or_insert(p);
        if p > *e {
            *e = p;
        }
        c.remove(0);
        let key = c.first().cloned().unwrap_or_default();
        data.insert(key, (chr, p, c));
    }
    let mut regions: Vec<&(String, i64, Vec<String>)> = data.values().collect();
    regions.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out = String::new();
    for (i, name) in header.iter().enumerate() {
        out += &format!(
            "track name=\"{} {}\"  yLineMark=\"0.0\" alwaysZero=on maxHeightPixels=100:75:11 visibility=full viewLimits=-1:1 autoScale=on type=bedGraph\n",
            track, name
        );
        for (c, p, d) in &regions {
            if *p >= max[c] {
                continue;
            }
            out += &format!(
                "{}\t{}\t{}\t{}\n",
                c,
                p,
                p + res,
                d.get(i).map(|s| s.as_str()).unwrap_or("")
            );
        }
    }
    out
}

/// A small pseudo-random generator (splitmix64) for what HOMER draws from
/// Perl's rand(): the temporary-file prefix and cluster2bed.pl's colors.
struct Rng(u64);

impl Rng {
    fn seeded(salt: u64) -> Rng {
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(0);
        Rng(t
            ^ (std::process::id() as u64).rotate_left(32)
            ^ salt.wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// One node of homerTools' TreeCluster: children are leaf indices (>= 0)
/// or -(node index + 1).
#[derive(Clone, Copy, Default)]
struct TreeNode {
    left: i64,
    right: i64,
    distance: f64,
    weight: f64,
}

/// homerTools cluster -d <matrix> -annCols 2 -r: average-linkage
/// clustering of the (negated) correlation matrix, exactly as
/// TreeCluster::cluster() merges (slow, safe findMinimumPair). Returns the
/// row names and the tree.
fn tree_cluster(text: &str) -> (Vec<String>, Vec<TreeNode>) {
    let flt_max = f32::MAX as f64;
    let ann = 2usize;
    let mut n = 0usize;
    let mut m: Vec<f64> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for (k, raw) in text.split_inclusive('\n').enumerate() {
        let line: String = raw.chars().filter(|&c| c != '\n' && c != '\r').collect();
        let cols: Vec<&str> = line.split('\t').collect();
        if k == 0 {
            n = cols.len().saturating_sub(ann);
            m = vec![flt_max; n * n];
            continue;
        }
        if cols.len() < n + ann {
            eprintln!("Something is wrong with your distance matrix!!!");
            return (Vec::new(), Vec::new());
        }
        let index = k - 1;
        if index >= n {
            break;
        }
        names.push(cols[0].to_string());
        for (i, c) in cols.iter().enumerate().skip(ann).take(n) {
            if let Some(v) = crate::tags::scan_float(c) {
                m[index * n + i - ann] = v;
            }
        }
    }
    eprintln!("\tDistance matrix size = {}", n);
    if names.len() < n {
        names.resize(n, String::new());
    }
    // -r: high values are closer
    m.iter_mut().for_each(|v| *v = -*v);
    if n < 2 {
        return (names, Vec::new());
    }
    let mut clusters = vec![TreeNode::default(); n - 1];
    let mut mask = vec![0i64; n];
    let mut new_dist = vec![0.0f64; n];
    for i in 0..n - 1 {
        let (mut left, mut right, mut min) = (0usize, 0usize, flt_max);
        for a in 0..n {
            if mask[a] == 1 {
                continue;
            }
            let row = &m[a * n..(a + 1) * n];
            for b in a + 1..n {
                if mask[b] == 1 {
                    continue;
                }
                if row[b] < min {
                    left = a;
                    right = b;
                    min = row[b];
                }
            }
        }
        let mut node = TreeNode {
            left: left as i64,
            right: right as i64,
            distance: min,
            weight: 0.0,
        };
        let mut max_sub = min;
        let mut lw = 1.0;
        if mask[left] < 0 {
            node.left = mask[left];
            let c = &clusters[(-mask[left] - 1) as usize];
            lw = c.weight;
            if c.distance > max_sub {
                max_sub = c.distance;
            }
        }
        let mut rw = 1.0;
        if mask[right] < 0 {
            node.right = mask[right];
            let c = &clusters[(-mask[right] - 1) as usize];
            rw = c.weight;
            if c.distance > max_sub {
                max_sub = c.distance;
            }
        }
        node.distance = max_sub;
        node.weight = lw + rw;
        clusters[i] = node;
        for (j, nd) in new_dist.iter_mut().enumerate() {
            *nd = (m[left * n + j] * lw + m[right * n + j] * rw) / node.weight;
        }
        mask[left] = -(i as i64 + 1);
        mask[right] = 1;
        for (j, &nd) in new_dist.iter().enumerate() {
            m[left * n + j] = nd;
            m[j * n + left] = nd;
        }
    }
    (names, clusters)
}

/// Depth-first walk of the tree from the root, as TreeCluster::getOrder()
/// and getClusters() do: `step(node, None)` at every step of the walk and
/// `step(node, Some(leaf))` for every leaf, in order.
fn walk_tree(clusters: &[TreeNode], mut step: impl FnMut(usize, Option<usize>)) {
    if clusters.is_empty() {
        return;
    }
    let n = clusters.len() + 1;
    let root = n - 2;
    let mut last_tree = vec![0usize; n];
    let mut last_index = vec![0u8; n];
    let mut cur = root;
    while !(cur == root && last_index[root] == 2) {
        step(cur, None);
        if last_index[cur] < 2 {
            let c = if last_index[cur] == 0 {
                clusters[cur].left
            } else {
                clusters[cur].right
            };
            last_index[cur] += 1;
            if c >= 0 {
                step(cur, Some(c as usize));
            } else {
                let t = (-c - 1) as usize;
                last_tree[t] = cur;
                cur = t;
            }
        } else {
            cur = last_tree[cur];
        }
    }
}

/// homerTools cluster's .gtr/.cdt round trip followed by
/// `homerTools cluster -gtr <gtr> -thresh <t>`: each region (in tree order)
/// with its cluster number.
fn cluster_assignments(names: &[String], clusters: &[TreeNode], thresh: f64) -> Vec<(String, i64)> {
    if clusters.is_empty() {
        return Vec::new();
    }
    let n = clusters.len() + 1;
    // the cdt lists the leaves in tree order; -gtr renumbers them so
    let mut order = Vec::with_capacity(n);
    walk_tree(clusters, |_, l| order.extend(l));
    let mut pos = vec![0usize; n];
    for (p, &l) in order.iter().enumerate() {
        pos[l] = p;
    }
    // gtr distances are printed with %lf (never increasing) and read back
    let mut last = f32::MAX as f64;
    let tree: Vec<TreeNode> = clusters
        .iter()
        .map(|c| {
            let mut out = -c.distance;
            if out > last {
                out = last;
            }
            last = out;
            let d: f64 = format!("{:.6}", out).parse().unwrap_or(0.0);
            let child = |x: i64| if x < 0 { x } else { pos[x as usize] as i64 };
            TreeNode {
                left: child(c.left),
                right: child(c.right),
                distance: -d,
                weight: 0.0,
            }
        })
        .collect();
    eprintln!("\t\tMatrix Size: {}", n);
    let mut assignment = vec![0i64; n];
    let (mut number, mut current) = (1i64, -1i64);
    walk_tree(&tree, |t, l| match l {
        Some(l) => assignment[l] = current,
        None => {
            if tree[t].distance < thresh {
                if current < 0 {
                    current = number;
                    number += 1;
                }
            } else {
                current = -1;
            }
        }
    });
    eprintln!("\t{} Total clusters identified", number - 1);
    order
        .iter()
        .zip(&assignment)
        .map(|(&l, &a)| (names[l].clone(), a))
        .collect()
}

/// cluster2bed.pl <cluster file> -minp <p>: the clusters as a BED track
/// (colors are random, as in HOMER).
fn cluster2bed(rows: &[(String, i64)], name: &str, minp: f64, rng: &mut Rng) -> String {
    let mut out = format!("track name=\"{}\" itemRgb=\"On\"\n", name);
    let mut chrmax: HashMap<String, i64> = HashMap::new();
    let mut chr_pos: Vec<(String, Vec<i64>)> = Vec::new();
    let mut max = 0i64;
    let mut counts: HashMap<i64, f64> = HashMap::new();
    let mut parsed = Vec::with_capacity(rows.len());
    for (id, c) in rows {
        let (chr, p) = split_region(id);
        if p > max {
            max = p;
        }
        match chrmax.get_mut(&chr) {
            None => {
                chrmax.insert(chr.clone(), p);
                chr_pos.push((chr.clone(), vec![p]));
            }
            Some(e) => {
                if p > *e {
                    *e = p;
                }
                if let Some(v) = chr_pos.iter_mut().find(|x| x.0 == chr) {
                    v.1.push(p);
                }
            }
        }
        *counts.entry(*c).or_insert(0.0) += 1.0;
        parsed.push((chr, p, *c, id));
    }
    let total = rows.len() as f64;
    let mut diff = Vec::new();
    for (_, v) in &chr_pos {
        let mut v = v.clone();
        v.sort();
        for i in 1..v.len() {
            diff.push(v[i] - v[i - 1]);
        }
    }
    let res = if diff.is_empty() {
        eprintln!(
            "!!! Warning - no chromosome with more than one region - can't autodetect resolution"
        );
        0
    } else {
        let r = diff[diff.len() / 2];
        eprintln!("\tResulution autodetection = {}", r);
        r
    };
    let good = counts.values().filter(|&&v| v / total >= minp).count();
    eprintln!(
        "\t{} of {} clusters have more than {} of data",
        good,
        rows.len(),
        perl_fmt(minp)
    );
    let mut colors: HashMap<i64, String> = HashMap::new();
    for (chr, p, c, id) in parsed {
        if p == max {
            continue;
        }
        let p2 = p + res;
        if p2 > chrmax[&chr] {
            continue;
        }
        if counts[&c] / total < minp {
            continue;
        }
        let color = colors.entry(c).or_insert_with(|| {
            let mut f = || ((rng.next() * 255.0).floor() as i64).to_string();
            format!("{},{},{}", f(), f(), f())
        });
        out += &format!(
            "{}\t{}\t{}\t{}\t0\t+\t{}\t{}\t{}\n",
            chr, p, p2, id, p, p2, color
        );
    }
    out
}

/// HOMER passes a region to analyzeHiC with -pos when it looks like one.
fn is_region(s: &str) -> bool {
    // /\:[\d,]+\-[\d,]+/
    let b = s.as_bytes();
    (0..b.len()).any(|i| {
        if b[i] != b':' {
            return false;
        }
        let num = |mut j: usize| -> Option<usize> {
            let s0 = j;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            (j > s0).then_some(j)
        };
        match num(i + 1) {
            Some(j) if j < b.len() && b[j] == b'-' => num(j + 1).is_some(),
            _ => false,
        }
    })
}

pub fn run_hic_pca_cmd(args: &[String]) {
    if args.len() < 2 {
        usage();
    }
    let mut prefix = args[0].clone();
    let dir = args[1].clone();
    let (mut res, mut super_res) = (50000i64, 100000i64);
    let (mut std_filter, mut min_filter, mut corr_depth) =
        ("8".to_string(), "0.05".to_string(), "3".to_string());
    let (mut active, mut inactive, mut genome) = (String::new(), String::new(), String::new());
    let mut rpath: Option<String> = None;
    let (mut num_pc, mut cpus) = (1usize, 1usize);
    let (mut minp, mut cluster_flag, mut regions_file) =
        ("0.02".to_string(), String::new(), String::new());
    let mut sub: Option<&str> = None;
    let mut i = 2;
    while i < args.len() {
        let a = args[i].as_str();
        let v = args.get(i + 1).cloned().unwrap_or_default();
        match a {
            "-res" => res = pnum(&v) as i64,
            "-superRes" | "-window" | "-win" => super_res = pnum(&v) as i64,
            "-rpath" => rpath = Some(v),
            "-genome" => genome = v,
            "-active" => active = v,
            "-inactive" => inactive = v,
            "-corrDepth" => corr_depth = v,
            "-pc" => num_pc = (pnum(&v) as usize).max(1),
            "-cpu" => cpus = (pnum(&v) as usize).max(1),
            "-std" => std_filter = v,
            "-min" => min_filter = v,
            "-minp" => minp = v,
            "-cluster" => cluster_flag = v,
            "-customRegions" => regions_file = v,
            // only used by the subcompartment analysis
            "-subres" | "-subwindow" | "-subsuperRes" => {}
            "-sub" => {
                sub = Some(a);
                i -= 1;
            }
            "-bedGraph" => sub = Some(a),
            _ => usage(),
        }
        i += 2;
    }
    if let Some(a) = sub {
        // runHiCpca.pl's subcompartment step (-sub, or -bedGraph, which
        // implies it) is unfinished in HOMER v5.1: it reads PC1 values from
        // a hard-coded temporary file of the author's ("0.0380174397296322.2.tmp")
        // and from chromosome names the PCA step has already overwritten, so
        // it never finds a value and writes only the headers of
        // <prefix>.subPC1.txt and <prefix>.subPC1.bedGraph.
        eprintln!(
            "!!! {} (subcompartment analysis) is not available: it is unfinished in HOMER's runHiCpca.pl\n\t(v5.1 reads its PC1 values from a hard-coded temporary file and writes empty\n\t<prefix>.subPC1.txt/.subPC1.bedGraph files); run without -sub/-bedGraph",
            a
        );
        std::process::exit(1);
    }
    if super_res < res {
        eprintln!(
            "!!! Warning -window/-superRes ({}) is smaller than -res ({})...",
            super_res, res
        );
    }
    if let Some(r) = &rpath {
        let found = Command::new("which")
            .arg(r)
            .stdout(Stdio::null())
            .status()
            .map(|s| s.success())
            .unwrap_or(false);
        if !found {
            eprintln!("\n\t!!! Could not detect the program R in the executable path");
            eprintln!(
                "\t\tIf R is install, but not on the executable path, specify it's location with -rpath\n"
            );
            std::process::exit(1);
        }
    }
    let genome = genome
        .strip_suffix('r')
        .map(|s| s.to_string())
        .unwrap_or(genome);
    if genome == "none" {
        eprintln!("\tNo genome selected (\"none\") - ignored");
    } else if !genome.is_empty() && active.is_empty() && inactive.is_empty() {
        match crate::homerdata::genome_package(&genome) {
            Some(g) => {
                active = g.file("tss").to_string_lossy().into_owned();
                eprintln!(
                    "\tUsing TSS from {} to assign sign to active(+) vs. inactive(-) PC1 values",
                    genome
                );
            }
            None => eprintln!("\t\"{}\" not recognized - ignored", genome),
        }
    }
    if active.is_empty() && inactive.is_empty() {
        eprintln!(
            "\t!Warning: No seed regions used - sign on PC1 value may not be consistent across chromosomes..."
        );
    }
    let mut track = prefix.clone();
    if prefix == "auto" {
        let name = dir.trim_end_matches('/');
        let name = name.rsplit('/').next().unwrap_or(name);
        let r = format!("{}x{}", res, super_res).replace("000x", "x");
        let r = match r.strip_suffix("000") {
            Some(s) => format!("{}kb", s),
            None => r,
        };
        prefix = format!("{}/{}.{}", dir, name, r);
        track = prefix
            .trim_end_matches('/')
            .rsplit('/')
            .next()
            .unwrap_or("")
            .to_string();
    }
    if !cluster_flag.is_empty() {
        eprintln!(
            "\tClustering instead of using PCA analysis (correlation threshold= {})",
            cluster_flag
        );
    }
    let exe = std::env::current_exe().unwrap_or_else(|e| {
        eprintln!("{}", e);
        std::process::exit(1)
    });
    let chrs: Vec<String> = if !regions_file.is_empty() {
        // -customRegions: one analysis per region (bed2pos.pl -check -unique)
        let out = Command::new(&exe)
            .args(["bed2pos", &regions_file, "-check", "-unique"])
            .stderr(Stdio::inherit())
            .output()
            .map(|o| String::from_utf8_lossy(&o.stdout).into_owned())
            .unwrap_or_default();
        out.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let l = l.replace('\r', "");
                let c: Vec<&str> = l.split('\t').collect();
                let g = |i: usize| c.get(i).copied().unwrap_or("");
                format!("{}:{}-{}", g(1), g(2), g(3))
            })
            .collect()
    } else {
        eprintln!("\tBy default, analyzing PCA per chromosome...");
        let mut chrs: Vec<String> = fs::read_dir(&dir)
            .map(|rd| {
                rd.filter_map(|e| e.ok())
                    .filter_map(|e| e.file_name().into_string().ok())
                    .filter(|n| n.ends_with(".tags.tsv"))
                    .map(|n| n.replacen(".tags.tsv", "", 1))
                    .collect()
            })
            .unwrap_or_default();
        chrs.sort();
        chrs
    };
    eprintln!("\tWill analyze chrs: {}", chrs.join(" "));
    // HOMER's temporary files start with a Perl rand() value; the cluster
    // domains are left behind as <rand><chr>.cluster.txt
    let rand = perl_fmt(Rng::seeded(0).next());
    let cluster_thresh: f64 = perl_fmt(-pnum(&cluster_flag)).parse().unwrap_or(0.0);
    let minp_v = pnum(&minp);
    // HomerConfig::getHiCBgRes: make the background model once, first
    if !Path::new(&dir)
        .join(format!("HiCbackground_{}_bp.txt", super_res))
        .is_file()
    {
        eprintln!(
            "\t! Background for resolution {} not found for Directory {}",
            super_res, dir
        );
        let _ = Command::new(&exe)
            .args([
                "analyzeHiC",
                &dir,
                "-bgonly",
                "-res",
                &super_res.to_string(),
                "-cpu",
                &cpus.to_string(),
            ])
            .stdout(Stdio::null())
            .status();
    }
    let tag = format!("homer-rs.{}.pca", std::process::id());
    let ncomp = 1 + num_pc;
    let results: Mutex<Vec<Vec<(String, Vec<String>)>>> = Mutex::new(vec![Vec::new(); chrs.len()]);
    let next = Mutex::new(0usize);
    std::thread::scope(|sc| {
        for _ in 0..cpus.min(chrs.len().max(1)) {
            sc.spawn(|| {
                loop {
                    let k = {
                        let mut n = next.lock().unwrap();
                        *n += 1;
                        *n - 1
                    };
                    if k >= chrs.len() {
                        break;
                    }
                    let chr = &chrs[k];
                    let (pos_opt, pos_arg) = if is_region(chr) {
                        ("-pos", chr.clone())
                    } else {
                        ("-chr", chr.clone())
                    };
                    let out = Command::new(&exe)
                        .args([
                            "analyzeHiC",
                            &dir,
                            "-res",
                            &res.to_string(),
                            "-window",
                            &super_res.to_string(),
                            "-distNorm",
                            "-nolog",
                            "-corr",
                            "-corrDepth",
                            &corr_depth,
                            pos_opt,
                            &pos_arg,
                            "-std",
                            &std_filter,
                            "-min",
                            &min_filter,
                        ])
                        .stderr(Stdio::inherit())
                        .output();
                    let text = out
                        .map(|o| String::from_utf8_lossy(&o.stdout).into_owned())
                        .unwrap_or_default();
                    let input = reformat(&text);
                    let scores: Vec<(String, Vec<String>)> = match &rpath {
                        Some(r) => r_scores(r, &input, ncomp, &format!("{}.{}", tag, chr)),
                        None => princomp_scores(&input.values, ncomp)
                            .into_iter()
                            .zip(&input.names)
                            .map(|(s, n)| (n.clone(), s.iter().map(|&v| perl_fmt(v)).collect()))
                            .collect(),
                    };
                    results.lock().unwrap()[k] = scores;
                    if !cluster_flag.is_empty() {
                        let (names, tree) = tree_cluster(&text);
                        let rows = cluster_assignments(&names, &tree, cluster_thresh);
                        let mut rng = Rng::seeded(k as u64 + 1);
                        let bed = cluster2bed(
                            &rows,
                            &format!("Cluster Domains from {}{}.2.tmp", rand, chr),
                            minp_v,
                            &mut rng,
                        );
                        let _ = fs::write(format!("{}{}.cluster.txt", rand, chr), bed);
                    }
                }
            });
        }
    });
    let results = results.into_inner().unwrap();
    let run = || -> io::Result<()> {
        let mut eigen = String::from("#peakID\tchr\tstart\tend\tstrand\tPC1");
        let mut all = String::from("Cluster\tPC1");
        for i in 1..num_pc {
            eigen += &format!("\tPC{}", i + 1);
            all += &format!("\tPC{}", i + 1);
        }
        eigen.push('\n');
        all.push('\n');
        for (k, scores) in results.iter().enumerate() {
            let coeff = direction(
                scores,
                res,
                &active,
                &inactive,
                &format!("{}.{}", tag, chrs[k]),
            );
            for (id, v) in scores {
                let v1 = pnum(v.first().map(|s| s.as_str()).unwrap_or("")) * coeff;
                let v1s = perl_fmt(v1);
                let (chr, start) = split_region(id);
                eigen += &format!("{}\t{}\t{}\t{}\t+\t{}", id, chr, start, start + res, v1s);
                all += &format!("{}\t{}", id, v1s);
                for i in 1..num_pc {
                    let s = v.get(i).map(|s| s.as_str()).unwrap_or("");
                    eigen += &format!("\t{}", s);
                    all += &format!("\t{}", s);
                }
                eigen.push('\n');
                all.push('\n');
            }
        }
        fs::write(format!("{}.PC1.txt", prefix), eigen)?;
        fs::write(
            format!("{}.PC1.bedGraph", prefix),
            cluster2bedgraph(&all, res, &track),
        )?;
        if !cluster_flag.is_empty() {
            // HOMER means to gather the cluster domains here, but reads the
            // (already deleted) PCA files of chromosome names its PC1 loop has
            // overwritten, so the track is only its header line
            fs::write(
                format!("{}.cluster.bedGraph", prefix),
                format!("track name=\"Clusters for {}\" itemRgb=\"On\"\n", prefix),
            )?;
        }
        eprintln!("\n\tFinished PCA analysis\n");
        Ok(())
    };
    if let Err(e) = run() {
        eprintln!("{}", e);
        std::process::exit(1);
    }
}

struct Bin {
    s: i64,
    e: i64,
    v: f64,
    vs: String,
    ok: i32,
    f: i32,
}

fn read_pc_file(path: &str) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap_or_else(|_| {
        eprintln!("!!! Could not open {}", path);
        std::process::exit(1)
    });
    text.lines()
        .map(|l| l.replace('\r', ""))
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(|s| s.to_string()).collect())
        .collect()
}

/// findHiCCompartments.pl <PC1.txt> [options]: runs of bins with PC1 above
/// the threshold, as domains.
pub fn find_hic_compartments_cmd(args: &[String]) {
    if args.is_empty() {
        eprintln!(
            "\n\tUsage: homer-rs findHiCCompartments <PC1.txt file> [options]\n\
\n\tOptions:\n\
\t\t-opp (find inactive regions, below the threshold)\n\
\t\t-thresh <#> (threshold for active regions, default: 0)\n\
\t\t-min <#> (minimum size of regions, default: 100000)\n\
\t\t-bg <PC1.txt> (regions must also differ from this PC1 file)\n\
\t\t\t-diff <#> (difference threshold, default: 0.5)\n\
\t\t-corr <corrDiff file> (regions must have a correlation difference below)\n\
\t\t\t-corrDiff <#> (correlation threshold, default: 0.4)\n\
\t\t-peaks (print the bins, not domains)\n"
        );
        std::process::exit(0);
    }
    let (mut opp, mut thresh, mut min_size) = (false, 0.0f64, 100000.0f64);
    let (mut bg, mut corr) = (String::new(), String::new());
    let (mut peaks, mut bg_diff, mut corr_diff) = (false, 0.5f64, 0.4f64);
    let mut i = 1;
    while i < args.len() {
        let v = args.get(i + 1).cloned().unwrap_or_default();
        match args[i].as_str() {
            "-opp" => {
                opp = true;
                eprintln!("\tFinding opposite (inactive regions)");
                i -= 1;
            }
            "-thresh" => thresh = pnum(&v),
            "-min" => min_size = pnum(&v),
            "-bg" => bg = v,
            "-corr" => corr = v,
            "-peaks" => {
                peaks = true;
                i -= 1;
            }
            "-diff" => bg_diff = pnum(&v),
            "-corrDiff" => corr_diff = pnum(&v),
            _ => {
                eprintln!("!!! \"{}\" not recognized", args[i]);
                std::process::exit(1);
            }
        }
        i += 2;
    }
    let mut f_thresh = 1;
    // chromosome -> name -> bin, in first-seen order
    let mut chr_order: Vec<String> = Vec::new();
    let mut data: HashMap<String, HashMap<String, Bin>> = HashMap::new();
    for c in read_pc_file(&args[0]) {
        if c.len() < 5 {
            eprintln!("\t!!! Is this file a PC1.txt formatted peak file? (bedGraph won't work...)");
            continue;
        }
        let v = pnum(c.get(5).map(|s| s.as_str()).unwrap_or(""));
        let good = (v > thresh && !opp) || (v < thresh && opp);
        if !data.contains_key(&c[1]) {
            chr_order.push(c[1].clone());
        }
        data.entry(c[1].clone()).or_default().insert(
            c[0].clone(),
            Bin {
                s: pnum(&c[2]) as i64,
                e: pnum(&c[3]) as i64,
                v,
                vs: c.get(5).cloned().unwrap_or_default(),
                ok: good as i32,
                f: 1,
            },
        );
    }
    if !bg.is_empty() {
        f_thresh += 1;
        for c in read_pc_file(&bg) {
            if c.len() < 5 {
                eprintln!(
                    "\t!!! Is this file a PC1.txt formatted peak file? (bedGraph won't work...)"
                );
                continue;
            }
            let v = pnum(c.get(5).map(|s| s.as_str()).unwrap_or(""));
            if let Some(b) = data.get_mut(&c[1]).and_then(|m| m.get_mut(&c[0])) {
                if (b.v - v > bg_diff && !opp) || (v - b.v > bg_diff && opp) {
                    if b.ok > 0 {
                        b.ok = 1;
                    }
                } else {
                    b.ok = 0;
                }
                b.f += 1;
            }
        }
    }
    if !corr.is_empty() {
        f_thresh += 1;
        for c in read_pc_file(&corr) {
            if c.len() < 2 {
                continue;
            }
            let v = pnum(c.get(5).map(|s| s.as_str()).unwrap_or(""));
            if let Some(b) = data.get_mut(&c[1]).and_then(|m| m.get_mut(&c[0])) {
                if v < corr_diff {
                    if b.ok > 0 {
                        b.ok = 1;
                    }
                } else {
                    b.ok = 0;
                }
                b.f += 1;
            }
        }
    }
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    let sorted = |m: &HashMap<String, Bin>| -> Vec<(String, (i64, i64, f64, i32, i32, String))> {
        let mut v: Vec<(String, (i64, i64, f64, i32, i32, String))> = m
            .iter()
            .map(|(n, b)| (n.clone(), (b.s, b.e, b.v, b.ok, b.f, b.vs.clone())))
            .collect();
        v.sort_by(|a, b| a.1.0.cmp(&b.1.0).then(a.0.cmp(&b.0)));
        v
    };
    if peaks {
        eprintln!("\tPrinting peaks (not domains)...");
        for chr in &chr_order {
            for (name, (s, e, _, ok, f, vs)) in sorted(&data[chr]) {
                if ok == 1 && f >= f_thresh {
                    let _ = writeln!(out, "{}\t{}\t{}\t{}\t+\t{}\t{}", name, chr, s, e, vs, e - s);
                }
            }
        }
        return;
    }
    let mut id = 0;
    for chr in &chr_order {
        let (mut cs, mut ce, mut sig, mut n) = (-1i64, -1i64, 0.0f64, 0.0f64);
        let flush = |cs: i64,
                     ce: i64,
                     sig: f64,
                     n: f64,
                     id: &mut i32,
                     out: &mut io::BufWriter<io::StdoutLock>| {
            if cs >= 0 {
                let len = ce - cs;
                if len as f64 >= min_size {
                    *id += 1;
                    let _ = writeln!(
                        out,
                        "Domain-{}\t{}\t{}\t{}\t+\t{}\t{}",
                        id,
                        chr,
                        cs,
                        ce,
                        perl_fmt(sig / n),
                        len
                    );
                }
            }
        };
        for (_, (s, e, v, ok, f, _)) in sorted(&data[chr]) {
            if ok == 0 && f >= f_thresh {
                flush(cs, ce, sig, n, &mut id, &mut out);
                cs = -1;
                ce = -1;
                sig = 0.0;
                n = 0.0;
            } else if ok == 1 && f >= f_thresh {
                if cs < 0 {
                    cs = s;
                }
                ce = e;
                sig += v;
                n += 1.0;
            }
        }
        flush(cs, ce, sig, n, &mut id, &mut out);
    }
    let _ = out.flush();
    eprintln!("\tPrinted {} domains total\n", id);
}
