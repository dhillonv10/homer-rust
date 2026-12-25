//! findTADsAndLoops.pl find: TADs, loops, directionality and insulation
//! from analyzeHiC relative matrices (findTADsAndLoopsFromRelMatrix.cpp),
//! filtered by read coverage (filterTADsAndLoops.pl) and converted for
//! genome browsers (bed2DtoUCSCbed.pl).

use crate::findpeaks::ilog_cumulative_poisson;
use std::collections::HashMap;
use std::fs;
use std::io::{self, Write};
use std::process::{Command, Stdio};
use std::sync::Mutex;

const TAD_MAXIMUM_OVERLAP: f64 = 0.20;
const RELMATRIX_DI_PSEUDOCOUNT: f64 = 5.0;

fn usage() -> ! {
    eprintln!(
        "\n\tUsage: homer-rs findTADsAndLoops find <HiC TagDirectory> [options]\n\
\n\tFinds TADs and loops from a Hi-C tag directory (findTADsAndLoops.pl find)\n\
\n\tOptions:\n\
\t\t-o <prefix> (output prefix, default: <tagDir>/<tagDir name>)\n\
\t\t-res <#> (resolution, default: 3000)\n\
\t\t-window <#> (window size, default: 15000)\n\
\t\t-cpu <#> (number of chromosomes to process at once, default: 1)\n\
\t\t-chr <chr> (analyze this chromosome, can be given more than once)\n\
\t\t-maxDist <#> (maximum distance, default: 2000000)\n\
\t\t-minDist <#> (distance from the diagonal to start scoring, default: 25000)\n\
\t\t-balance | -nobalance | -override | -raw | -normTotal <#>\n\
\tTADs:\n\
\t\t-minTADsize <#> (default: 45000), -minTADscore <#> (default: 1.5)\n\
\t\t-sizeTADoptima <#> (default: 3x window), -keepOverlappingTADs\n\
\t\t-diDist <#> (default: 1000000), -insDist <#> (default: 150000)\n\
\tLoops:\n\
\t\t-foldLoopLocalBg <#> (default: 1.5), -foldLoopGlobalBg <#> (default: 2.0)\n\
\t\t-poissonLoopLocalBg <#> (default: 1e-2), -poissonLoopGlobalBg <#> (default: 1e-5)\n\
\t\t-minLoopReads <#>, -minLoopDist <#> (default: 3x window)\n\
\t\t-anchorSize <#> (default: window), -anchorLocalBgSize <#> (default: 5x window)\n\
\tFiltering:\n\
\t\t-skipFiltering, -keepUnfiltered, -genome <genome>, -p <bad regions file>\n\
\t\t-minCoverageTAD <#> (default: 0.25), -minCoverageAnchor <#> (default: 0.25)\n\
\t\t-d <tagDir> [tagDir] ..., -keep\n\
\n\thomer-rs findTADsAndLoops score -tad <tad.2D.bed> -loop <loop.2D.bed> -d <tagDir1> [tagDir2] ... [options]\n\
\t\tScores TAD inclusion ratios and loop interaction rates across Hi-C tag directories\n\
\t\t-o <prefix> (default: score), -res, -window, -cpu, -chr, -balance, -nobalance,\n\
\t\t-minDist, -maxDist, -anchorSize, -anchorLocalBgSize, -override, -keep\n\
\t\t-raw (report raw interaction counts), -normTotal <#> (normalize to this sequencing depth)\n"
    );
    std::process::exit(0);
}

fn scan_int(s: &str) -> i64 {
    let s = s.trim_start();
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    s[..i].parse().unwrap_or(0)
}

/// Perl's numeric value of a string: its leading number, else 0.
fn perl_num(s: &str) -> f64 {
    let s = s.trim_start();
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    while i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.') {
        i += 1;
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
    let mut end = i;
    while end > 0 {
        if let Ok(v) = s[..end].parse::<f64>() {
            return v;
        }
        end -= 1;
    }
    0.0
}

struct Tad {
    name_end: i32,
    start: i32,
    end: i32,
    ts: i32,
    te: i32,
    v: f32,
    priority: bool,
}

struct Loop {
    s1: i32,
    e1: i32,
    s2: i32,
    e2: i32,
    inner: f64,
    fscore: f64,
}

/// One chromosome's relative matrix (RelMatrix).
struct RelMatrix {
    m: Vec<Vec<f64>>,
    len: usize,
    size: usize,
    res: i32,
    chr: String,
    pos: Vec<i32>,
    offsets: Vec<i32>,
    mstats: Vec<f64>,
    m_threshold: Vec<f64>,
    min_dist_index: usize,
    max_dist_index: usize,
    domain_min_size_index: usize,
    window_size_index: usize,
    min_dist_int_index: usize,
    inner_int: i32,
    outer_int: i32,
}

#[derive(Clone)]
struct FindOpts {
    min_dist: i32,
    min_tad_size: i32,
    window_size: i32,
    remove_overlap: bool,
    threshold: f64,
    fold_local: f64,
    fold_global: f64,
    min_loop_score: f64,
    poisson_local: f64,
    poisson_global: f64,
    min_loop_dist: i32,
    di_size: i32,
    ins_size: i32,
    anchor: i32,
    anchor_bg: i32,
}

impl RelMatrix {
    fn read(text: &str) -> Option<RelMatrix> {
        let mut lines = text.lines();
        let head: Vec<&str> = lines.next()?.split('\t').collect();
        if head.len() < 4 {
            return None;
        }
        let size = (head.len() - 2) / 2 + 1;
        let zero = size + 1;
        let offsets: Vec<i32> = head[zero..].iter().map(|s| scan_int(s) as i32).collect();
        if offsets.len() < 2 {
            return None;
        }
        let res = offsets[1] - offsets[0];
        let mut m = Vec::new();
        let mut pos = Vec::new();
        let mut chr = String::new();
        for l in lines {
            let cols: Vec<&str> = l.split('\t').collect();
            let mut row = vec![0.0; size];
            for (k, c) in cols.iter().enumerate().skip(zero) {
                if k - zero < size {
                    row[k - zero] = c.trim().parse::<f64>().unwrap_or(0.0);
                }
            }
            m.push(row);
            let mut p = cols[0].split('-');
            let c = p.next().unwrap_or("");
            pos.push(scan_int(p.next().unwrap_or("0")) as i32);
            if chr.is_empty() {
                chr = c.to_string();
            }
        }
        let len = m.len();
        if len == 0 {
            return None;
        }
        eprintln!("\tres = {}\n\tsize = {}\n\tlen = {}", res, size, len);
        let mut r = RelMatrix {
            m,
            len,
            size,
            res,
            chr,
            pos,
            offsets,
            mstats: vec![],
            m_threshold: vec![],
            min_dist_index: 0,
            max_dist_index: 0,
            domain_min_size_index: 0,
            window_size_index: 0,
            min_dist_int_index: 6,
            inner_int: 0,
            outer_int: 3,
        };
        r.matrix_stats(1.0);
        Some(r)
    }

    fn matrix_stats(&mut self, poisson_global: f64) {
        self.mstats = (0..self.size)
            .map(|j| {
                let mut s = 0.0;
                for i in 0..self.len {
                    s += self.m[i][j];
                }
                s / self.len as f64
            })
            .collect();
        self.m_threshold = vec![0.0; self.size];
        if poisson_global < 1.0 {
            let logp = poisson_global.ln();
            for j in 0..self.size {
                for i in 0..1000000 {
                    if ilog_cumulative_poisson(i, self.mstats[j]) < logp {
                        self.m_threshold[j] = i as f64;
                        break;
                    }
                }
            }
        }
    }

    fn set_min_max(&mut self, o: &FindOpts) {
        let res = self.res;
        if o.min_loop_dist > -1 {
            self.min_dist_int_index = (o.min_loop_dist / res).max(0) as usize;
        }
        if o.anchor > -1 {
            self.inner_int = (o.anchor as f64 / 2.0 / res as f64).ceil() as i32;
        }
        if o.anchor_bg > -1 {
            self.outer_int = (o.anchor_bg as f64 / 2.0 / res as f64).ceil() as i32;
        }
        let window = if o.window_size < 0 {
            res * 5
        } else {
            o.window_size
        };
        let min_dist = if o.min_dist < 0 { res * 3 } else { o.min_dist };
        let mut domain = o.min_tad_size;
        if domain < -1 {
            domain = min_dist + o.window_size;
        }
        if domain < min_dist {
            domain = min_dist;
        }
        let (mut mdi, mut dmi, mut wi, mut xi) = (0usize, 0usize, 0usize, 0usize);
        let mut actual_max = 0;
        for (i, &off) in self.offsets.iter().enumerate() {
            if off < min_dist {
                mdi = i + 1;
            }
            if off < domain {
                dmi = i + 1;
            }
            if off < window {
                wi = i + 1;
            }
            // findTADsAndLoops.pl passes no -maxDist here: INT_MAX
            xi = i;
            actual_max = off;
        }
        self.min_dist_index = mdi.min(self.size - 1);
        self.domain_min_size_index = dmi;
        self.window_size_index = wi;
        self.max_dist_index = xi;
        eprintln!(
            "\tMin Distance Index: {} ({})\n\tMax Distance Index: {} ({})\n\tMin TAD Size Index: {} ({})\n\tOptima size Index:  {} ({})\n\tPseudoCount at minDist: {:.6} ({})\n\tMin Int Dist Index: {} ({})",
            mdi,
            min_dist,
            xi,
            actual_max,
            dmi,
            domain,
            wi,
            window,
            self.mstats[self.min_dist_index],
            mdi,
            self.min_dist_int_index,
            o.min_loop_dist
        );
    }

    /// calculateTriMatrix: 0 = TAD triangle, 1 = upstream, 2 = downstream.
    fn tri_matrix(&self, mode: u8) -> Vec<Vec<f64>> {
        let (len, size) = (self.len as isize, self.size);
        let (mn, mx) = (self.min_dist_index, self.max_dist_index);
        let dmin = self.domain_min_size_index as isize;
        let m = &self.m;
        let mut tri = vec![vec![0.0; size]; self.len];
        let mut col_sum = vec![0.0; size];
        let mut col_n = vec![0.0; size];
        match mode {
            0 => {
                for i in 0..len {
                    col_sum.iter_mut().for_each(|x| *x = 0.0);
                    col_n.iter_mut().for_each(|x| *x = 0.0);
                    for j in mn..mx {
                        let mut tri_avg = 0.0;
                        for k in mn..=j {
                            let ii = i + j as isize - k as isize;
                            if ii >= len {
                                continue;
                            }
                            col_sum[k] += m[ii as usize][k];
                            col_n[k] += 1.0;
                            tri_avg += col_sum[k] / col_n[k];
                        }
                        if i >= dmin {
                            tri[i as usize][j] = tri_avg;
                        }
                    }
                }
            }
            1 => {
                for i in 0..len {
                    col_sum.iter_mut().for_each(|x| *x = 0.0);
                    col_n.iter_mut().for_each(|x| *x = 0.0);
                    let mut tri_avg = 0.0;
                    for j in mn..mx {
                        for k in 0..j as isize {
                            let ii = i - 1 - k;
                            if ii >= len || ii <= 0 {
                                continue;
                            }
                            col_sum[j] += m[ii as usize][j];
                            col_n[j] += 1.0;
                        }
                        if col_n[j] > 0.0 {
                            tri_avg += col_sum[j] / col_n[j];
                        }
                        if i >= dmin {
                            tri[i as usize][j] = tri_avg;
                        }
                    }
                }
            }
            _ => {
                for i in 0..len + size as isize {
                    col_sum.iter_mut().for_each(|x| *x = 0.0);
                    col_n.iter_mut().for_each(|x| *x = 0.0);
                    let mut tri_avg = 0.0;
                    for j in mn..mx {
                        let ii = i - j as isize;
                        if ii >= len || ii < 0 {
                            continue;
                        }
                        for k in 0..j as isize {
                            let iii = ii + 1 + k;
                            if iii >= len || iii <= 0 {
                                continue;
                            }
                            col_sum[j] += m[iii as usize][j];
                            col_n[j] += 1.0;
                        }
                        if col_n[j] > 0.0 {
                            tri_avg += col_sum[j] / col_n[j];
                        }
                        if ii >= dmin {
                            tri[ii as usize][j] = tri_avg;
                        }
                    }
                }
            }
        }
        tri
    }

    fn score_triangle(&self, ti: i32, tj: i32, depth: i32) -> f64 {
        let len = self.len as i32;
        if ti + tj >= len || tj >= self.size as i32 {
            return 0.0;
        }
        let mut start = self.min_dist_index as i32;
        if tj - depth > start {
            start = tj - depth;
        }
        let m = &self.m;
        let mut tri_avg = 0.0;
        for j in start..=tj {
            let (mut s, mut n) = (0.0, 0.0);
            for k in 0..=(tj - j) {
                let ii = ti + k;
                if ii < 0 || ii >= len {
                    continue;
                }
                s += m[ii as usize][j as usize];
                n += 1.0;
            }
            if n > 0.0 {
                tri_avg += s / n;
            }
        }
        let (mut up, mut dn) = (0.0, 0.0);
        for j in start..=tj {
            let (mut su, mut nu, mut sd, mut nd) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..j {
                let iup = ti - k - 1;
                if iup >= 0 {
                    su += m[iup as usize][j as usize];
                    nu += 1.0;
                }
                let idn = ti - k + tj;
                if idn >= 0 && idn < len {
                    sd += m[idn as usize][j as usize];
                    nd += 1.0;
                }
            }
            if nu > 0.0 {
                up += su / nu;
            }
            if nd > 0.0 {
                dn += sd / nd;
            }
        }
        let mut den = (up + dn) / 2.0;
        if den < 1e-20 {
            den = 1.0;
        }
        let pc = self.mstats[start as usize];
        (tri_avg + pc) / (den + pc)
    }

    fn find_tads(&self, norm: &[Vec<f64>], thresh: f64, remove_overlap: bool) -> Vec<Tad> {
        let (len, size) = (self.len as i32, self.size);
        let w = self.window_size_index as i32;
        let mut tads: Vec<Tad> = Vec::new();
        for i in 0..self.len {
            for j in 0..size {
                let v = norm[i][j];
                if v < thresh {
                    continue;
                }
                let mut bad = false;
                'outer: for k in -w..w {
                    let x = i as i32 + k;
                    if x < 0 || x >= len {
                        continue;
                    }
                    for mm in -w..w {
                        let y = j as i32 + mm;
                        if y < self.min_dist_index as i32 || y > self.max_dist_index as i32 {
                            continue;
                        }
                        if norm[x as usize][y as usize] > v {
                            bad = true;
                            break 'outer;
                        }
                    }
                }
                if !bad && j >= self.domain_min_size_index && (i + j) < self.len {
                    let s = self.pos[i];
                    let e = s + self.offsets[j] + self.offsets[1] - 1;
                    tads.push(Tad {
                        name_end: e,
                        start: s,
                        end: e,
                        ts: i as i32,
                        te: j as i32,
                        v: v as f32,
                        priority: true,
                    });
                }
            }
        }
        // super/subdomain filtering, first by start, then by end
        let mut order: Vec<usize> = (0..tads.len()).collect();
        order.sort_by(|&a, &b| (tads[a].ts, tads[a].te).cmp(&(tads[b].ts, tads[b].te)));
        for pass in 0..2 {
            if pass == 1 {
                order.sort_by(|&a, &b| {
                    (tads[a].end, tads[a].start).cmp(&(tads[b].end, tads[b].start))
                });
            }
            let key = |t: &Tad| if pass == 0 { t.ts } else { t.ts + t.te };
            for oi in 0..order.len() {
                let p = order[oi];
                let mut set = Vec::new();
                for oj in (0..oi).rev() {
                    if key(&tads[p]) - key(&tads[order[oj]]) <= w {
                        set.push(order[oj]);
                    } else {
                        break;
                    }
                }
                for &q in &order[oi + 1..] {
                    if key(&tads[q]) - key(&tads[p]) <= w {
                        set.push(q);
                    } else {
                        break;
                    }
                }
                for q in set {
                    let diff = if pass == 0 {
                        tads[p].te - tads[q].te
                    } else {
                        tads[p].ts - tads[q].ts
                    };
                    let (pv, qv) = (tads[p].v, tads[q].v);
                    if diff < 0 {
                        let sub = self.score_triangle(tads[q].ts, tads[q].te, -diff);
                        if pv > qv {
                            if sub < thresh {
                                tads[q].priority = false;
                            }
                        } else if sub > pv as f64 {
                            tads[p].priority = false;
                        }
                    } else {
                        let sub = self.score_triangle(tads[p].ts, tads[p].te, diff);
                        if qv > pv {
                            if sub < thresh {
                                tads[p].priority = false;
                            }
                        } else if sub > qv as f64 {
                            tads[q].priority = false;
                        }
                    }
                }
            }
        }
        let mut kept: Vec<Tad> = Vec::new();
        for &i in &order {
            if tads[i].priority {
                let t = &tads[i];
                kept.push(Tad {
                    priority: true,
                    ..*t
                });
            }
        }
        eprintln!("\tFound {} total TADs", kept.len());
        if remove_overlap {
            eprintln!("\tRemoving Overlapping TADs");
            kept.sort_by(|a, b| (a.start, a.end).cmp(&(b.start, b.end)));
            for i in 0..kept.len() {
                let p1size = kept[i].end - kept[i].start;
                for j in i + 1..kept.len() {
                    let p2size = kept[j].end - kept[j].start;
                    if kept[i].end <= kept[j].start {
                        break;
                    }
                    let oend = kept[i].end.min(kept[j].end);
                    let osize = oend - kept[j].start;
                    let mut ratio = osize as f64 / p1size as f64;
                    if p2size < p1size {
                        ratio = osize as f64 / p2size as f64;
                    }
                    if kept[i].v < kept[j].v && ratio > TAD_MAXIMUM_OVERLAP {
                        kept[i].priority = false;
                        continue;
                    }
                    if kept[i].v >= kept[j].v && ratio > TAD_MAXIMUM_OVERLAP {
                        kept[j].priority = false;
                        continue;
                    }
                }
            }
            kept.retain(|t| t.priority);
            eprintln!(
                "\tFound {} total TADs after removing overlapping TADs",
                kept.len()
            );
        }
        // printBED2D order: score, then position
        kept.sort_by(|a, b| {
            b.v.partial_cmp(&a.v)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then(a.start.cmp(&b.start))
                .then(a.name_end.cmp(&b.name_end))
        });
        kept
    }

    fn first_index_beyond(&self, dist: i32) -> usize {
        self.offsets.iter().position(|&o| o > dist).unwrap_or(0)
    }

    fn directionality(&self, di_dist: i32) -> Vec<f64> {
        let max_index = self.first_index_beyond(di_dist);
        eprintln!("\tCalculating DI with distance of {}", di_dist);
        let mut di: Vec<f64> = (0..self.len)
            .map(|i| {
                let (mut up, mut down) = (RELMATRIX_DI_PSEUDOCOUNT, RELMATRIX_DI_PSEUDOCOUNT);
                for j in self.min_dist_index..max_index {
                    down += self.m[i][j];
                    if i >= j {
                        up += self.m[i - j][j];
                    }
                }
                down - up
            })
            .collect();
        let n = self.len as f64;
        let avg = di.iter().sum::<f64>() / n;
        let mut std = 0.0;
        for &d in &di {
            std += (avg - d) * (avg - d);
        }
        std = (std / n).sqrt();
        if std == 0.0 {
            std = 1.0;
        }
        for d in di.iter_mut() {
            *d = (*d - avg) / std;
        }
        di
    }

    fn insulation(&self, ins_dist: i32, tri: &[Vec<f64>], up: &[Vec<f64>]) -> Vec<f64> {
        let mi = self.first_index_beyond(ins_dist);
        eprintln!(
            "\tCalculating insulation ratio with a max distance of {}",
            ins_dist
        );
        (0..self.len)
            .map(|i| {
                if i < mi || i as isize > self.len as isize - mi as isize {
                    return 0.0;
                }
                let cross = up[i][mi];
                let us = tri[i - mi][mi];
                let ds = tri[i][mi];
                ((((us + ds) / 2.0) + 1.0) / (cross + 1.0)).ln() / 2f64.ln()
            })
            .collect()
    }

    fn bedgraph(&self, v: &[f64]) -> String {
        let mut s = String::new();
        for i in 0..self.len.saturating_sub(1) {
            s += &format!(
                "{}\t{}\t{}\t{:.6}\n",
                self.chr,
                self.pos[i],
                self.pos[i] + self.res,
                v[i]
            );
        }
        s
    }

    fn find_loops(&self, o: &FindOpts) -> Vec<Loop> {
        let (len, size) = (self.len as i32, self.size);
        let (inn, out) = (self.inner_int, self.outer_int);
        let maxd = self.max_dist_index as i32;
        let m = &self.m;
        let mut mm = vec![vec![0.0; size]; self.len];
        for i in 0..self.len {
            for j in self.min_dist_int_index..size {
                let v = m[i][j];
                if v < self.mstats[j] * o.fold_global || v < self.m_threshold[j] {
                    continue;
                }
                let (mut s, mut n) = (0.0, 0);
                for k in -inn..inn {
                    let x = i as i32 + k;
                    if x < 0 || x >= len {
                        continue;
                    }
                    for l in -inn..inn {
                        let y = j as i32 + l;
                        if y < 0 || y > maxd {
                            continue;
                        }
                        s += m[x as usize][y as usize];
                        n += 1;
                    }
                }
                if n > 0 {
                    s /= n as f64;
                }
                mm[i][j] = s;
            }
        }
        let mut loops = Vec::new();
        for i in 0..self.len {
            for j in self.min_dist_int_index..size {
                let v = mm[i][j];
                if v <= 1e-20
                    || v < o.min_loop_score
                    || v < self.mstats[j] * o.fold_global
                    || v < self.m_threshold[j]
                {
                    continue;
                }
                let mut bad = false;
                let (mut is, mut os, mut ino, mut ono) = (0.0, 0.0, 0, 0);
                'outer: for k in -out..out {
                    let x = i as i32 + k;
                    if x < 0 || x >= len {
                        continue;
                    }
                    for l in -out..out {
                        let y = j as i32 + l;
                        if y < 0 || y > maxd {
                            continue;
                        }
                        let (xu, yu) = (x as usize, y as usize);
                        if xu != i || yu != j {
                            let c = mm[xu][yu];
                            if c > v || (c == v && x + y >= (i + j) as i32) {
                                bad = true;
                                break 'outer;
                            }
                        }
                        if k < inn && k >= -inn && l < inn && l >= -inn {
                            is += m[xu][yu];
                            ino += 1;
                        } else {
                            os += m[xu][yu];
                            ono += 1;
                        }
                    }
                }
                if bad {
                    continue;
                }
                if ino > 0 {
                    is /= ino as f64;
                }
                if ono > 0 {
                    os /= ono as f64;
                }
                let pc = self.mstats[j];
                let fscore = (is + pc) / (os + pc);
                if fscore > o.fold_local {
                    if o.poisson_local < 1.0 {
                        let pp = ilog_cumulative_poisson(is as i32, os).exp();
                        if pp > o.poisson_local {
                            continue;
                        }
                    }
                    let s = self.pos[i];
                    let e = s + self.offsets[j];
                    loops.push(Loop {
                        s1: s,
                        e1: s + self.res,
                        s2: e,
                        e2: e + self.res,
                        inner: is,
                        fscore,
                    });
                }
            }
        }
        loops.sort_by(|a, b| {
            a.inner
                .partial_cmp(&b.inner)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        eprintln!("\tFound {} total loops", loops.len());
        loops
    }
}

struct ChrResult {
    tad: String,
    di: String,
    ins: String,
    loops: String,
}

/// findTADsAndLoopsFromRelMatrix find on one matrix.
fn find_chr(text: &str, o: &FindOpts) -> Option<ChrResult> {
    eprintln!(
        "\tThreshold for TAD calling (-minTADscore)   : {:.3}",
        o.threshold
    );
    let mut r = RelMatrix::read(text)?;
    r.set_min_max(o);
    let tri = r.tri_matrix(0);
    let up = r.tri_matrix(1);
    let dn = r.tri_matrix(2);
    let pc = r.mstats[r.min_dist_index];
    let norm: Vec<Vec<f64>> = (0..r.len)
        .map(|i| {
            (0..r.size)
                .map(|j| {
                    let avg = (up[i][j] + dn[i][j]) / 2.0;
                    if avg > 0.0 {
                        (tri[i][j] + pc) / (avg + pc)
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect();
    let tads = r.find_tads(&norm, o.threshold, o.remove_overlap);
    let mut tad = String::new();
    for t in &tads {
        tad += &format!(
            "{c}\t{}\t{}\t{c}\t{}\t{}\t255,255,0\t{:.3}\t{:.3}\n",
            t.start - 1,
            t.end - 1,
            t.start - 1,
            t.end - 1,
            t.v as f64,
            t.v as f64,
            c = r.chr
        );
    }
    let di_dist = if o.di_size > 0 { o.di_size } else { 1000000 };
    let di = r.directionality(di_dist);
    let di = r.bedgraph(&di);
    let ins_dist = if o.ins_size > 0 { o.ins_size } else { 200000 };
    let ins = r.insulation(ins_dist, &tri, &up);
    let ins = r.bedgraph(&ins);
    drop((tri, up, dn, norm));
    r.matrix_stats(o.poisson_global);
    let mut loops = String::new();
    for l in r.find_loops(o) {
        loops += &format!(
            "{c}\t{}\t{}\t{c}\t{}\t{}\t0,0,250\t{:.6}\t{:.6}\n",
            l.s1,
            l.e1,
            l.s2,
            l.e2,
            l.inner,
            l.fscore,
            c = r.chr
        );
    }
    Some(ChrResult {
        tad,
        di,
        ins,
        loops,
    })
}

/// bed2DtoUCSCbed.pl rows: comment lines and short lines are skipped.
fn bed2d_rows(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .map(|l| l.replace(['\r', '"'], ""))
        .filter(|l| !l.trim_start().starts_with('#'))
        .map(|l| l.split('\t').map(|s| s.to_string()).collect::<Vec<_>>())
        .filter(|c| c.len() >= 6)
        .collect()
}

fn span(c: &[String]) -> (i64, i64) {
    let (s1, e1, s2, e2) = (
        perl_num(&c[1]),
        perl_num(&c[2]),
        perl_num(&c[4]),
        perl_num(&c[5]),
    );
    let s = if s2 < s1 { &c[4] } else { &c[1] };
    let e = if e2 < e1 { &c[2] } else { &c[5] };
    (perl_num(s) as i64, perl_num(e) as i64)
}

fn bed2d_ucsc(text: &str, track: &str) -> String {
    let mut out = format!("track name=\"{}\" visibility=4\n", track);
    let color = "150,150,150";
    for c in bed2d_rows(text) {
        let (c1, s1, e1, c2, s2, e2) = (&c[0], &c[1], &c[2], &c[3], &c[4], &c[5]);
        let n = |s: &String| perl_num(s) as i64;
        if c1 == c2 && s1 == s2 && e1 == e2 {
            let d = n(e1) - n(s1) - 50;
            out += &format!(
                "{c1}\t{s1}\t{e1}\tTAD-{c1}:{s1}-{e1}\t1\t+\t{s1}\t{e1}\t{color}\t2\t50,50\t0,{d}\n"
            );
        } else if c1 != c2 {
            let d = n(e1) - n(s1) - 100;
            out += &format!(
                "{c1}\t{s1}\t{e1}\tInterchromosomal-Interaction->{c2}:{s2}-{e2}\t1\t+\t{s1}\t{e1}\t{color}\t1\t{d},\t0,\n"
            );
            let d = n(e2) - n(s2) - 100;
            out += &format!(
                "{c2}\t{s2}\t{e2}\tInterchromosomal-Interaction->{c1}:{s1}-{e1}\t1\t+\t{s2}\t{e2}\t{color}\t1\t{d},\t0,\n"
            );
        } else if perl_num(s1) < perl_num(s2) {
            let (d1, d2) = (n(e1) - n(s1), n(e2) - n(s2));
            let d = n(e2) - n(s1) - d2;
            out += &format!(
                "{c1}\t{s1}\t{e2}\tInteraction-{c1}:{s1}-{e2}\t1\t+\t{s1}\t{e2}\t{color}\t2\t{d1},{d2},\t0,{d},\n"
            );
        } else {
            let (d1, d2) = (n(e1) - n(s1), n(e2) - n(s2));
            let d = n(e1) - n(s2) - d1;
            out += &format!(
                "{c1}\t{s2}\t{e1}\tInteraction-{c1}:{s2}-{e1}\t1\t+\t{s2}\t{e1}\t{color}\t2\t{d2},{d1},\t0,{d},\n"
            );
        }
    }
    out
}

fn bed2d_peaks(text: &str) -> String {
    let mut out = String::new();
    for c in bed2d_rows(text) {
        if c[0] != c[3] {
            continue;
        }
        let (s, e) = span(&c);
        let v = c.get(7).map(|x| x.as_str()).unwrap_or("1");
        out += &format!("{}:{}-{}\t{}\t{}\t{}\t+\t{}", c[0], s, e, c[0], s, e, v);
        if let Some(v2) = c.get(8) {
            out += &format!("\t{}", v2);
        }
        out += &format!("\t{}\n", e - s);
    }
    out
}

fn bed2d_interactions(text: &str) -> String {
    let mut out = String::from(
        "#InteractionID\tPeakID(1)\tchr(1)\tstart(1)\tend(1)\tstrand(1)\tTotal Reads(1)\tPeakID(2)\tchr(2)\tstart(2)\tend(2)\tstrand(2)\tTotal Reads(2)\tDistance\tInteraction Reads\tExpected Reads\tZ-score\tLogP\tFDR\n",
    );
    for c in bed2d_rows(text) {
        let (s, e) = span(&c);
        let dist = if c[0] != c[3] { -1 } else { e - s };
        let total = c.get(7).map(|x| x.as_str()).unwrap_or("0");
        out += &format!(
            "{c1}:{s}-{e}\t{c1}:{}-{}\t{c1}\t{}\t{}\t+\t1\t{c1}:{}-{}\t{}\t{}\t{}\t+\t1\t{dist}\t{total}\t0\t0\t1\t1\n",
            c[1],
            c[2],
            c[1],
            c[2],
            c[4],
            c[5],
            c[3],
            c[4],
            c[5],
            c1 = c[0]
        );
    }
    out
}

struct Region {
    og: String,
    chr: String,
    s: i64,
    e: i64,
    ir: Option<f64>,
    bad: bool,
    cov: HashMap<&'static str, f64>,
}

fn read_2d_bed(text: &str, kind: &str) -> (Vec<String>, HashMap<String, Region>) {
    let mut ids = Vec::new();
    let mut map = HashMap::new();
    for raw in text.lines() {
        let l = raw.replace('\r', "");
        if l.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 6 {
            continue;
        }
        let id = format!("{}-{}:{}-{}", kind, c[0], c[1], c[5]);
        let s = perl_num(c[1]) as i64;
        let e = perl_num(c[5]) as i64;
        let ir = c.get(7).map(|x| perl_num(x));
        if !map.contains_key(&id) {
            ids.push(id.clone());
        }
        map.insert(
            id,
            Region {
                og: l.clone(),
                chr: c[0].to_string(),
                s,
                e,
                ir,
                bad: false,
                cov: HashMap::new(),
            },
        );
    }
    (ids, map)
}

struct FilterOpts {
    genome: String,
    bad_regions: String,
    min_cov_tad: f64,
    min_cov_anchor: f64,
}

/// filterTADsAndLoops.pl: drop TADs and loops with too little read coverage.
fn filter(
    tad_text: &str,
    loop_text: &str,
    tag_dir: &str,
    f: &FilterOpts,
    prefix: &str,
) -> io::Result<(String, String)> {
    let half = (15000f64 / 2.0).floor() as i64;
    let (tad_ids, mut tads) = read_2d_bed(tad_text, "tad");
    let (int_ids, mut ints) = read_2d_bed(loop_text, "int");
    let mut tmp = String::new();
    for id in &tad_ids {
        let t = &tads[id];
        let l = t.e - t.s;
        tmp += &format!("{id}-upstream\t{}\t{}\t{}\t+\n", t.chr, t.s - l / 2, t.s);
        tmp += &format!("{id}-tad\t{}\t{}\t{}\t+\n", t.chr, t.s, t.e);
        tmp += &format!("{id}-downstream\t{}\t{}\t{}\t+\n", t.chr, t.e, t.e + l / 2);
        tmp += &format!(
            "{id}-upBoundary\t{}\t{}\t{}\t+\n",
            t.chr,
            t.s - half,
            t.s + half
        );
        tmp += &format!(
            "{id}-downBoundary\t{}\t{}\t{}\t-\n",
            t.chr,
            t.e - half,
            t.e + half
        );
    }
    for id in &int_ids {
        let t = &ints[id];
        tmp += &format!(
            "{id}-upAnchor\t{}\t{}\t{}\t+\n",
            t.chr,
            t.s - half,
            t.s + half
        );
        tmp += &format!(
            "{id}-downAnchor\t{}\t{}\t{}\t-\n",
            t.chr,
            t.e - half,
            t.e + half
        );
    }
    let tmp_file = format!("{}.homer-rs.{}.filter.tmp", prefix, std::process::id());
    fs::write(&tmp_file, tmp)?;
    let mut args: Vec<String> = vec![
        "annotatePeaks".into(),
        tmp_file.clone(),
        f.genome.clone(),
        "-pcount".into(),
    ];
    if !f.bad_regions.is_empty() {
        args.push("-p".into());
        args.push(f.bad_regions.clone());
    }
    args.extend([
        "-d".into(),
        tag_dir.into(),
        "-fpkm".into(),
        "-cpu".into(),
        "1".into(),
    ]);
    let out = Command::new(std::env::current_exe()?)
        .args(&args)
        .stderr(Stdio::inherit())
        .output()?;
    let _ = fs::remove_file(&tmp_file);
    let text = String::from_utf8_lossy(&out.stdout);
    let cov_col = 19usize;
    let bad_col = if f.bad_regions.is_empty() {
        0
    } else {
        cov_col + 1
    };
    let (mut tad_sum, mut tad_n, mut int_sum, mut int_n) = (0.0, 0.0, 0.0, 0.0);
    const KINDS: [(&str, &str); 7] = [
        ("-upstream", "tad-up-fpkm"),
        ("-downstream", "tad-down-fpkm"),
        ("-tad", "tad-tad-fpkm"),
        ("-upBoundary", "tad-boundary"),
        ("-downBoundary", "tad-boundary"),
        ("-upAnchor", "int-up-fpkm"),
        ("-downAnchor", "int-dn-fpkm"),
    ];
    for raw in text.lines() {
        let l = raw.replace('\r', "");
        let c: Vec<&str> = l.split('\t').collect();
        let mut hit = None;
        for (pat, kind) in KINDS {
            if let Some(p) = c[0].rfind(pat) {
                if p >= 1 {
                    hit = Some((c[0][..p].to_string(), kind));
                    break;
                }
            }
        }
        let Some((id, kind)) = hit else { continue };
        if bad_col > 0 && c.len() > bad_col && perl_num(c[bad_col]) > 0.0 {
            if kind.starts_with("int") {
                if let Some(r) = ints.get_mut(&id) {
                    r.bad = true;
                }
            } else if kind == "tad-boundary" {
                if let Some(r) = tads.get_mut(&id) {
                    r.bad = true;
                }
            }
        }
        if kind == "tad-boundary" {
            continue;
        }
        let v = perl_num(c.get(cov_col).copied().unwrap_or(""));
        if kind.starts_with("tad") {
            if let Some(r) = tads.get_mut(&id) {
                r.cov.insert(kind, v);
                if kind == "tad-tad-fpkm" {
                    tad_sum += v;
                    tad_n += 1.0;
                }
            }
        } else if let Some(r) = ints.get_mut(&id) {
            r.cov.insert(kind, v);
            int_sum += v;
            int_n += 1.0;
        }
    }
    let tad_avg = if tad_n > 0.0 { tad_sum / tad_n } else { 0.0 };
    let int_avg = if int_n > 0.0 { int_sum / int_n } else { 0.0 };
    eprintln!(
        "\t[{}] Average TAD fpkm coverage = {} ({} regions total)",
        tag_dir, tad_avg, tad_n
    );
    eprintln!(
        "\t[{}] Average Loop anchor fpkm coverage = {} ({} regions total)",
        tag_dir, int_avg, int_n
    );
    let stats = |what: &str, good: usize, total: usize, bad: [(&str, usize); 3]| {
        let pct = |n: usize| {
            if total > 0 {
                100.0 * n as f64 / total as f64
            } else {
                0.0
            }
        };
        eprintln!(
            "\n\t{} Stats:\n\t\tGood = {}/{} ({:.3}%)",
            what,
            good,
            total,
            pct(good)
        );
        for (name, n) in bad {
            eprintln!("\t\tBad {} = {}/{} ({:.3}%)", name, n, total, pct(n));
        }
    };
    // a zero mean would make HOMER's Perl die on a division; such regions count as bad here
    let ratio = |a: f64, b: f64| if b == 0.0 { 0.0 } else { a / b };
    let mut tad_out = String::new();
    let (mut good, mut bad_region, mut bad_cov) = (0, 0, 0);
    for id in &tad_ids {
        let t = &tads[id];
        if t.bad {
            bad_region += 1;
            continue;
        }
        let ok = match (
            t.cov.get("tad-tad-fpkm"),
            t.cov.get("tad-up-fpkm"),
            t.cov.get("tad-down-fpkm"),
        ) {
            (Some(&tc), Some(&uc), Some(&dc)) => {
                !(ratio(tc, tad_avg) < f.min_cov_tad
                    || ratio(uc, tc) < f.min_cov_tad
                    || ratio(dc, tc) < f.min_cov_tad)
            }
            _ => false,
        };
        if !ok {
            bad_cov += 1;
            continue;
        }
        let _ = t.ir;
        tad_out += &t.og;
        tad_out.push('\n');
        good += 1;
    }
    stats(
        "TAD",
        good,
        tad_ids.len(),
        [("IR", 0), ("region", bad_region), ("coverage", bad_cov)],
    );
    let mut loop_out = String::new();
    let (mut good, mut bad_region, mut bad_cov) = (0, 0, 0);
    for id in &int_ids {
        let t = &ints[id];
        if t.bad {
            bad_region += 1;
            continue;
        }
        let ok = match (t.cov.get("int-up-fpkm"), t.cov.get("int-dn-fpkm")) {
            (Some(&u), Some(&d)) => {
                !(ratio(u, int_avg) < f.min_cov_anchor || ratio(d, int_avg) < f.min_cov_anchor)
            }
            _ => false,
        };
        if !ok {
            bad_cov += 1;
            continue;
        }
        loop_out += &t.og;
        loop_out.push('\n');
        good += 1;
    }
    stats(
        "Loop",
        good,
        int_ids.len(),
        [("IR", 0), ("region", bad_region), ("coverage", bad_cov)],
    );
    eprintln!();
    Ok((tad_out, loop_out))
}

pub fn find_tads_cmd(args: &[String]) {
    if !args.is_empty() && args[0] == "score" && args.len() >= 2 {
        score_cmd(args);
        return;
    }
    if args.len() < 2 || args[0] != "find" {
        usage();
    }
    let mut tag_dir = args[1].clone();
    let mut tag_dirs = vec![tag_dir.clone()];
    let (mut res, mut super_res, mut cpus) = (3000i32, 15000i32, 1usize);
    let mut prefix = String::new();
    let mut o = FindOpts {
        min_dist: 25000,
        min_tad_size: 45000,
        window_size: -1,
        remove_overlap: true,
        threshold: 1.5,
        fold_local: 1.5,
        fold_global: 2.0,
        min_loop_score: 0.0,
        poisson_local: 1e-2,
        poisson_global: 1e-5,
        min_loop_dist: -1,
        di_size: 1000000,
        ins_size: 150000,
        anchor: -1,
        anchor_bg: -1,
    };
    let mut max_dist = 2000000i32;
    let (mut balance, mut override_flag, mut raw) = (false, false, false);
    let mut norm_total = String::new();
    let mut chrs: Vec<String> = Vec::new();
    let (mut skip_filter, mut keep_unfiltered) = (false, false);
    let mut f = FilterOpts {
        genome: String::new(),
        bad_regions: String::new(),
        min_cov_tad: 0.25,
        min_cov_anchor: 0.25,
    };
    let mut i = 2;
    let num = |s: Option<&String>| s.map(|x| perl_num(x)).unwrap_or(0.0);
    while i < args.len() {
        let a = args[i].as_str();
        let next = args.get(i + 1);
        let mut take = true;
        match a {
            "-res" => res = num(next) as i32,
            "-superRes" | "-window" | "-win" => super_res = num(next) as i32,
            "-cpu" => cpus = (num(next) as usize).max(1),
            "-prefix" | "-o" => prefix = next.cloned().unwrap_or_default(),
            "-minTADsize" => o.min_tad_size = num(next) as i32,
            "-minTADscore" => o.threshold = num(next),
            "-diDist" => o.di_size = num(next) as i32,
            "-insDist" => o.ins_size = num(next) as i32,
            "-maxDist" => max_dist = num(next) as i32,
            "-minDist" => o.min_dist = num(next) as i32,
            "-chr" => chrs.push(next.cloned().unwrap_or_default()),
            "-minLoopReads" => o.min_loop_score = num(next),
            "-poissonLoopLocalBg" => o.poisson_local = num(next),
            "-poissonLoopGlobalBg" => o.poisson_global = num(next),
            "-minLoopDist" => o.min_loop_dist = num(next) as i32,
            "-anchorSize" => o.anchor = num(next) as i32,
            "-anchorLocalBgSize" => o.anchor_bg = num(next) as i32,
            "-foldLoopLocalBg" => o.fold_local = num(next),
            "-foldLoopGlobalBg" => o.fold_global = num(next),
            "-sizeTADoptima" => o.window_size = num(next) as i32,
            "-normTotal" => norm_total = next.cloned().unwrap_or_default(),
            "-p" => f.bad_regions = next.cloned().unwrap_or_default(),
            "-minCoverageTAD" => f.min_cov_tad = num(next),
            "-minCoverageAnchor" => f.min_cov_anchor = num(next),
            "-genome" => f.genome = next.cloned().unwrap_or_default(),
            _ => {
                take = false;
                match a {
                    "-balance" => balance = true,
                    "-nobalance" => balance = false,
                    "-keepOverlappingTADs" => o.remove_overlap = false,
                    "-keep" => {}
                    "-override" => override_flag = true,
                    "-keepUnfiltered" => keep_unfiltered = true,
                    "-raw" => raw = true,
                    "-skipFiltering" => skip_filter = true,
                    "-d" | "-badChr" => {
                        // HOMER's -badChr never passes the names on to the filter
                        let is_d = a == "-d";
                        while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                            i += 1;
                            if is_d {
                                tag_dirs.push(args[i].clone());
                            }
                        }
                    }
                    _ => {
                        eprintln!("!!! Error: \"{}\" not recognized!!!", a);
                        usage();
                    }
                }
            }
        }
        i += if take { 2 } else { 1 };
    }
    if tag_dir.is_empty() {
        tag_dir = tag_dirs[0].clone();
    }
    if prefix.is_empty() {
        let n = tag_dir.trim_end_matches('/');
        let n = n.rsplit('/').next().unwrap_or(n);
        prefix = format!("{}/{}", tag_dir, n);
    }
    eprintln!("\tOutput files will use prefix (-o): \"{}\"", prefix);
    if chrs.is_empty() {
        let mut names: Vec<String> = fs::read_dir(&tag_dir)
            .map(|rd| {
                rd.filter_map(|e| e.ok())
                    .filter_map(|e| e.file_name().into_string().ok())
                    .filter(|n| n.ends_with(".tags.tsv"))
                    .collect()
            })
            .unwrap_or_default();
        names.sort();
        chrs = names
            .iter()
            .map(|n| n.replacen(".tags.tsv", "", 1))
            .collect();
    }
    if o.anchor < 0 {
        o.anchor = super_res;
    }
    if o.anchor_bg < 0 {
        o.anchor_bg = super_res * 5;
    }
    if o.min_loop_dist < 0 {
        o.min_loop_dist = super_res * 3;
    }
    if o.window_size < 0 {
        o.window_size = super_res * 3;
    }
    eprintln!("\tWill analyze chrs: {}", chrs.join(" "));
    eprintln!("\tCreating relative matrix files...");
    let exe = match std::env::current_exe() {
        Ok(e) => e,
        Err(e) => {
            eprintln!("{}", e);
            std::process::exit(1);
        }
    };
    let results: Mutex<Vec<Option<ChrResult>>> =
        Mutex::new((0..chrs.len()).map(|_| None).collect());
    let next = Mutex::new(0usize);
    std::thread::scope(|sc| {
        for _ in 0..cpus.min(chrs.len().max(1)) {
            sc.spawn(|| {
                loop {
                    let k = {
                        let mut n = next.lock().unwrap();
                        let k = *n;
                        *n += 1;
                        k
                    };
                    if k >= chrs.len() {
                        break;
                    }
                    let mut a: Vec<String> = vec!["analyzeHiC".into(), tag_dir.clone()];
                    for s in [
                        "-res",
                        &res.to_string(),
                        "-window",
                        &super_res.to_string(),
                        "-maxDist",
                        &max_dist.to_string(),
                        "-chr",
                        &chrs[k],
                        "-std",
                        "8",
                        "-min",
                        "0.05",
                        "-relative",
                        "-normArea",
                        "given",
                    ] {
                        a.push(s.to_string());
                    }
                    if raw {
                        a.push("-raw".into());
                    } else {
                        a.extend(["-simpleNorm".into(), "-minExpect".into(), "1.0".into()]);
                    }
                    if balance {
                        a.push("-balance".into());
                    }
                    if override_flag {
                        a.push("-override".into());
                    }
                    a.push("-normTotal".into());
                    a.push(if norm_total.is_empty() {
                        "given".into()
                    } else {
                        norm_total.clone()
                    });
                    let text = Command::new(&exe)
                        .args(&a)
                        .stderr(Stdio::inherit())
                        .output()
                        .map(|out| String::from_utf8_lossy(&out.stdout).into_owned())
                        .unwrap_or_default();
                    let r = find_chr(&text, &o);
                    results.lock().unwrap()[k] = r;
                }
            });
        }
    });
    let results = results.into_inner().unwrap();
    let mut run = || -> io::Result<()> {
        let pre = format!("{}_2", prefix);
        let mut tad = String::from(
            "#TAD chr1\tstart1\tend1\tchr2\tstart2\tend2\tcolor\tInclusionRatio\tInclusionRatio\n",
        );
        let mut lp = String::from(
            "#Loop chr1\tstart1\tend1\tchr2\tstart2\tend2\tcolor\tLoopScore\tLocalFold\n",
        );
        let mut di = format!(
            "track name=\"{} DI ({})\" type=bedGraph visibility=2\n",
            prefix, tag_dir
        );
        let mut ins = format!(
            "track name=\"{} Insulation Ratio ({})\" type=bedGraph visibility=2\n",
            prefix, tag_dir
        );
        let (mut n_tad, mut n_loop) = (0usize, 0usize);
        for r in results.iter().flatten() {
            tad += &r.tad;
            lp += &r.loops;
            di += &r.di;
            ins += &r.ins;
            n_tad += r.tad.lines().count();
            n_loop += r.loops.lines().count();
        }
        fs::write(format!("{}.DI.bedGraph", prefix), &di)?;
        fs::write(format!("{}.Insulation.bedGraph", prefix), &ins)?;
        let (tad_final, loop_final) = if !skip_filter {
            eprintln!("\n\tFiltering TADs/Loops...\n");
            if f.genome.is_empty() {
                f.genome = "none".into();
            }
            let r = filter(&tad, &lp, &tag_dir, &f, &prefix)?;
            if keep_unfiltered {
                fs::write(format!("{}.unfiltered.loop.2D.bed", prefix), &lp)?;
                fs::write(format!("{}.unfiltered.tad.2D.bed", prefix), &tad)?;
            }
            n_tad = r.0.lines().count();
            n_loop = r.1.lines().count();
            r
        } else {
            let _ = &pre;
            (tad, lp)
        };
        let tad_name = format!("{}.tad.2D.bed", prefix);
        let loop_name = format!("{}.loop.2D.bed", prefix);
        fs::write(&tad_name, &tad_final)?;
        fs::write(&loop_name, &loop_final)?;
        let mut ucsc = fs::File::create(format!("{}.ucsc.bed", prefix))?;
        ucsc.write_all(bed2d_ucsc(&tad_final, &tad_name).as_bytes())?;
        ucsc.write_all(bed2d_ucsc(&loop_final, &loop_name).as_bytes())?;
        ucsc.write_all(di.as_bytes())?;
        ucsc.write_all(ins.as_bytes())?;
        fs::write(format!("{}.tad.peaks.txt", prefix), bed2d_peaks(&tad_final))?;
        fs::write(
            format!("{}.interactions.txt", prefix),
            bed2d_interactions(&loop_final),
        )?;
        eprintln!(
            "\n\n\tTotal TADs: {}\n\n\tTotal Loops : {}\n",
            n_tad, n_loop
        );
        Ok(())
    };
    if let Err(e) = run() {
        eprintln!("{}", e);
        std::process::exit(1);
    }
}

// ---------------------------------------------------------------------------
// findTADsAndLoops.pl score (findTADsAndLoopsFromRelMatrix score)

/// The leading part of `s` that C's sscanf("%f"/"%lf") would read, if any.
fn c_num_prefix(s: &str) -> Option<&str> {
    let s = s.trim_start();
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let ds = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - ds;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let fs = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        nd += i - fs;
    }
    if nd == 0 {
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
    Some(&s[..i])
}

fn c_f32(s: &str) -> Option<f32> {
    c_num_prefix(s).and_then(|p| p.parse::<f32>().ok())
}

fn c_f64(s: &str) -> Option<f64> {
    c_num_prefix(s).and_then(|p| p.parse::<f64>().ok())
}

/// sscanf("%d"): None when no integer is there.
fn c_int(s: &str) -> Option<i32> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        i += 1;
    }
    let ds = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == ds {
        return None;
    }
    t[..i].parse::<i64>().ok().map(|v| v as i32)
}

/// HOMER's checkInt: nonzero unless every character is '-' or a digit.
fn check_int(s: &str) -> bool {
    s.bytes().any(|c| c < 45 || c == 46 || c == 47 || c > 57)
}

/// HOMER's checkStrand.
fn check_strand(s: &str) -> i32 {
    match s {
        "0" | "+" | "." => 0,
        "1" | "-" => 1,
        _ => -1,
    }
}

/// HOMER's split(): tab separated, with '\n' and '\r' ending a column.
fn c_split(line: &str) -> Vec<&str> {
    line.split('\t')
        .map(|c| match c.find(['\n', '\r']) {
            Some(p) => &c[..p],
            None => c,
        })
        .collect()
}

/// Lines of a 2D BED that `grep -P "<chr>\t\d+\t\d+\t<chr>\t"` selects.
fn grep_chr_lines(text: &str, chr: &str) -> Vec<String> {
    let matches = |line: &str| -> bool {
        let b = line.as_bytes();
        let c = chr.as_bytes();
        let digits_tab = |mut i: usize| -> Option<usize> {
            let s = i;
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
            if i > s && i < b.len() && b[i] == b'\t' {
                Some(i + 1)
            } else {
                None
            }
        };
        for p in 0..b.len() {
            if !b[p..].starts_with(c) {
                continue;
            }
            let mut i = p + c.len();
            if i >= b.len() || b[i] != b'\t' {
                continue;
            }
            i += 1;
            let Some(i) = digits_tab(i) else { continue };
            let Some(i) = digits_tab(i) else { continue };
            if b[i..].starts_with(c) && b.get(i + c.len()) == Some(&b'\t') {
                return true;
            }
        }
        false
    };
    text.lines()
        .filter(|l| matches(l))
        .map(|l| l.to_string())
        .collect()
}

/// PeakLibrary::addPeak's duplicate-name handling (warnings go to stderr
/// once per process, then every 1000th).
struct PeakNames {
    names: Vec<String>,
    seen: std::collections::HashSet<String>,
    dups: HashMap<String, i32>,
}

impl PeakNames {
    fn new() -> PeakNames {
        PeakNames {
            names: Vec::new(),
            seen: std::collections::HashSet::new(),
            dups: HashMap::new(),
        }
    }
    fn add(&mut self, name: String, warned: &mut i32, err: &mut String) -> String {
        let n = if self.seen.contains(&name) {
            let c = self.dups.entry(name.clone()).or_insert(1);
            *c += 1;
            let newname = format!("{}--{}", name, c);
            if *warned == 0 {
                err.push_str(&format!(
                    "\tDuplicate peak name ({}) - this could potentially cause problems\n\t\tSometimes unavoidable for BED/2DBED formats\n\t\tNew name for this peak is {}\n",
                    name, newname
                ));
            } else if *warned % 1000 == 0 {
                err.push_str(&format!(
                    "\t\tWarning over {} peaks with duplicate names\n",
                    warned
                ));
            }
            *warned += 1;
            newname
        } else {
            name
        };
        self.seen.insert(n.clone());
        self.names.push(n.clone());
        n
    }
}

struct ScoreTad {
    name: String,
    chr: String,
    start: i32,
    end: i32,
    strand: i32,
    v: f32,
}

/// PeakLibrary(file, PEAK_READ_MODE_2DBED) + setDefaultPeakOrder.
fn read_score_tads(lines: &[String], warned: &mut i32, err: &mut String) -> Vec<ScoreTad> {
    let mut names = PeakNames::new();
    let mut tads: Vec<ScoreTad> = Vec::new();
    for l in lines {
        let line = c_split(l);
        let n = line.len();
        if n < 3 {
            continue;
        }
        if line[0].starts_with('#') {
            continue;
        }
        let c2 = line[2].as_bytes().first().copied().unwrap_or(0);
        if c2 != b'-' && !c2.is_ascii_digit() {
            continue;
        }
        let col1_not_num = check_int(line[1]);
        if check_int(line[2]) {
            continue;
        }
        let mut dir = -1;
        let bed;
        if n == 3 {
            if col1_not_num {
                continue;
            }
            bed = true;
        } else {
            let col3_not_num = check_int(line[3]);
            if col1_not_num && col3_not_num {
                continue;
            }
            if n == 4 {
                if col3_not_num {
                    bed = true;
                    let s3 = check_strand(line[3]);
                    if s3 != -1 {
                        dir = s3;
                    }
                } else {
                    bed = false;
                }
            } else {
                let s4 = check_strand(line[4]);
                let s3 = check_strand(line[3]);
                if s4 != -1 && !col3_not_num {
                    bed = false;
                    dir = s4;
                } else if col3_not_num {
                    bed = true;
                    if s3 != -1 {
                        dir = s3;
                    }
                    if n > 5 {
                        let s5 = check_strand(line[5]);
                        if s5 != -1 {
                            dir = s5;
                        }
                    }
                } else {
                    continue;
                }
            }
        }
        let (chr, start, end) = if bed {
            (
                line[0],
                c_int(line[1]).unwrap_or(-1).wrapping_add(1),
                c_int(line[2]).unwrap_or(-1),
            )
        } else {
            (
                line[1],
                c_int(line[2]).unwrap_or(-1),
                c_int(line[3]).unwrap_or(-1),
            )
        };
        if dir == -1 {
            dir = 0;
        }
        let v = if n > 7 {
            c_f32(line[7]).unwrap_or(0.0)
        } else {
            0.0
        };
        let name = names.add(format!("{}:{}-{}", chr, start, end), warned, err);
        tads.push(ScoreTad {
            name,
            chr: chr.to_string(),
            start,
            end,
            strand: dir,
            v,
        });
    }
    // setDefaultPeakOrder: hash table key order, then a stable sort
    let order =
        crate::findpeaks::table_order(tads.iter().map(|t| t.name.as_str()), lines.len() + 1000);
    let mut sorted: Vec<ScoreTad> = Vec::with_capacity(tads.len());
    let mut slots: Vec<Option<ScoreTad>> = tads.into_iter().map(Some).collect();
    for i in order {
        sorted.push(slots[i].take().unwrap());
    }
    sorted.sort_by(|a, b| {
        crate::tags::chr_cmp(&a.chr, &b.chr)
            .then(a.start.cmp(&b.start))
            .then(a.end.cmp(&b.end))
            .then(a.strand.cmp(&b.strand))
    });
    sorted
}

struct ScoreLoop {
    name: String,
    chr1: String,
    s1: i32,
    e1: i32,
    chr2: String,
    s2: i32,
    e2: i32,
    interactions: f64,
    expected: f64,
    idx1: usize,
    idx2: usize,
}

/// GenomeInteractionLibrary::read2dBED, in its final order.
fn read_score_loops(
    lines: &[String],
    file: &str,
    warned: &mut i32,
    err: &mut String,
) -> Vec<ScoreLoop> {
    let mut names = PeakNames::new();
    // anchors: (chr, start, end), in the order they were added
    let mut anchors: Vec<(String, i32, i32)> = Vec::new();
    let mut loops: Vec<ScoreLoop> = Vec::new();
    let (mut res_sum, mut res_n) = (0i64, 0i64);
    for l in lines {
        if l.starts_with('#') {
            continue;
        }
        let cols = c_split(l);
        if cols.len() < 6 {
            continue;
        }
        if check_int(cols[1]) || check_int(cols[2]) || check_int(cols[4]) || check_int(cols[5]) {
            continue;
        }
        let s1 = c_int(cols[1]).unwrap_or(-1);
        let e1 = c_int(cols[2]).unwrap_or(-1);
        names.add(format!("{}:{}-{}", cols[0], s1, e1), warned, err);
        anchors.push((cols[0].to_string(), s1, e1));
        res_sum += (e1 as i64) - (s1 as i64);
        res_n += 1;
        let s2 = c_int(cols[4]).unwrap_or(-1);
        let e2 = c_int(cols[5]).unwrap_or(-1);
        names.add(format!("{}:{}-{}", cols[3], s2, e2), warned, err);
        anchors.push((cols[3].to_string(), s2, e2));
        let interactions = if cols.len() > 7 {
            c_f64(cols[7]).unwrap_or(0.0)
        } else {
            0.0
        };
        let expected = if cols.len() > 8 {
            c_f64(cols[8]).unwrap_or(0.0)
        } else {
            0.0
        };
        res_sum += (e2 as i64) - (s2 as i64);
        res_n += 1;
        // HOMER sprintf()s the name over the buffer chr1 points into, which
        // leaves the chromosome out of it
        let name = if cols[0] != cols[3] {
            format!("int-{}:{}-{}:{}", cols[0], s1, cols[3], e2)
        } else if s2 < s1 {
            format!(":{}-{}", s2, e1)
        } else {
            format!(":{}-{}", s1, e2)
        };
        let k = loops.len();
        loops.push(ScoreLoop {
            name,
            chr1: cols[0].to_string(),
            s1,
            e1,
            chr2: cols[3].to_string(),
            s2,
            e2,
            interactions,
            expected,
            idx1: 2 * k,
            idx2: 2 * k + 1,
        });
    }
    // sortInteractionArray (logp is 0 for all): by interactions
    loops.sort_by(|a, b| {
        a.interactions
            .partial_cmp(&b.interactions)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    // peak indexes from setDefaultPeakOrder on the anchor library
    let mut order = crate::findpeaks::table_order(names.names.iter().map(|s| s.as_str()), 1000000);
    order.sort_by(|&a, &b| {
        let (x, y) = (&anchors[a], &anchors[b]);
        crate::tags::chr_cmp(&x.0, &y.0)
            .then(x.1.cmp(&y.1))
            .then(x.2.cmp(&y.2))
    });
    let mut index = vec![0usize; anchors.len()];
    for (i, &a) in order.iter().enumerate() {
        index[a] = i;
    }
    for g in loops.iter_mut() {
        g.idx1 = index[g.idx1];
        g.idx2 = index[g.idx2];
    }
    loops.sort_by(|a, b| a.idx1.cmp(&b.idx1).then(a.idx2.cmp(&b.idx2)));
    if res_n > 0 {
        res_sum /= res_n;
    }
    let res_est = (((res_sum as f64) + 50.0) / 100.0) as i32 * 100;
    err.push_str(&format!(
        "\tRead {} total interactions from file: {} (resolution estimate: {})\n",
        loops.len(),
        file,
        res_est
    ));
    loops
}

impl RelMatrix {
    /// RelMatrix::scoreInteraction: average of the anchor square.
    fn score_interaction(&self, i: i32, j: i32) -> f64 {
        let (o, inn) = (self.outer_int, self.inner_int);
        let (mut inner, mut n) = (0.0, 0i32);
        for k in -o..=o {
            let x = i + k;
            if x < 0 || x >= self.len as i32 {
                continue;
            }
            for mm in -o..=o {
                let y = j + mm;
                if y < 0 || y > self.max_dist_index as i32 {
                    continue;
                }
                if k <= inn && k >= -inn && mm <= inn && mm >= -inn {
                    inner += self.m[x as usize][y as usize];
                    n += 1;
                }
            }
        }
        if n > 0 {
            inner /= n as f64;
        }
        inner
    }
}

/// Perl's default stringification of a number.
fn perl_str(v: f64) -> String {
    if v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{}", v)
    }
}

/// Something that looks like Perl's rand() output.
fn perl_rand() -> String {
    use std::time::{SystemTime, UNIX_EPOCH};
    let mut x = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(1)
        ^ ((std::process::id() as u64) << 32);
    let mut s = String::from("0.");
    for _ in 0..14 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s.push((b'0' + (x % 10) as u8) as char);
    }
    s.push((b'1' + (x % 9) as u8) as char);
    s
}

struct ScoreChr {
    tads: String,
    loops: String,
    n_tads: usize,
    n_loops: usize,
}

/// One chromosome: findTADsAndLoopsFromRelMatrix score.
#[allow(clippy::too_many_arguments)]
fn score_chr(
    chr: &str,
    rand: &str,
    tad_text: Option<&str>,
    loop_text: Option<&str>,
    matrices: &[String],
    min_dist: &str,
    anchor: &str,
    anchor_bg: &str,
    keep: bool,
) -> ScoreChr {
    let mut warned = 0i32;
    let mut err = String::new();
    let tad_file = format!("{}.tadfile.{}", rand, chr);
    let loop_file = format!("{}.loopfile.{}", rand, chr);
    let tads = tad_text.map(|t| {
        let lines = grep_chr_lines(t, chr);
        let mut e = String::new();
        let tads = read_score_tads(&lines, &mut warned, &mut e);
        err.push_str(&e);
        err.push_str(&format!(
            "\tFound {} TAD regions in file {}\n",
            tads.len(),
            tad_file
        ));
        tads
    });
    let loops = loop_text.map(|t| {
        let lines = grep_chr_lines(t, chr);
        read_score_loops(&lines, &loop_file, &mut warned, &mut err)
    });
    eprint!("{}", err);
    let nm = matrices.len();
    let mut tad_scores = vec![vec![0.0f64; nm]; tads.as_ref().map_or(0, |t| t.len())];
    let mut loop_scores = vec![vec![0.0f64; nm]; loops.as_ref().map_or(0, |l| l.len())];
    let min_dist_v = c_int(min_dist).unwrap_or(-1);
    let anchor_v = c_int(anchor).unwrap_or(-1);
    let anchor_bg_v = c_int(anchor_bg).unwrap_or(-1);
    for (z, f) in matrices.iter().enumerate() {
        let text = match fs::read_to_string(f) {
            Ok(t) => t,
            Err(_) => {
                eprintln!("!!! Error - could not open relative matrix file: {}", f);
                break;
            }
        };
        if let Some(h) = text.lines().next() {
            let cols = c_split(h);
            let size = (cols.len() as i64 - 2) / 2 + 1;
            let zero = (size + 1).max(0) as usize;
            eprintln!(
                "\tCheck: ZeroCol = {}",
                cols.get(zero).copied().unwrap_or("")
            );
        }
        let Some(mut m) = RelMatrix::read(&text) else {
            continue;
        };
        let o = FindOpts {
            min_dist: min_dist_v,
            min_tad_size: 100000,
            window_size: -1,
            remove_overlap: false,
            threshold: 0.0,
            fold_local: 0.0,
            fold_global: 0.0,
            min_loop_score: 0.0,
            poisson_local: 1.0,
            poisson_global: 1.0,
            min_loop_dist: -1,
            di_size: 0,
            ins_size: 0,
            anchor: anchor_v,
            anchor_bg: anchor_bg_v,
        };
        eprintln!("-------");
        if anchor_v > -1 {
            let idx = (anchor_v as f64 / 2.0 / m.res as f64).ceil() as i32;
            eprintln!("\tInteraction Size set to {} (index={})", anchor_v, idx);
        }
        if anchor_bg_v > -1 {
            let idx = (anchor_bg_v as f64 / 2.0 / m.res as f64).ceil() as i32;
            eprintln!("\t-=--=-=-=-=-=-=-=-=-=-=-=-=");
            eprintln!("\tInteraction Size set to {} (index={})", anchor_bg_v, idx);
        }
        m.set_min_max(&o);
        eprintln!(
            "\tMin int reads at maxDist: {:.6}",
            m.m_threshold[m.size - 1]
        );
        eprintln!(
            "\touterIntSizeIndex={}\n\tinnerIntSizeIndex={}",
            m.outer_int, m.inner_int
        );
        let start_coord = m.pos[0];
        if let Some(tads) = &tads {
            for (i, t) in tads.iter().enumerate() {
                if t.chr != m.chr {
                    continue;
                }
                let ti = t.start.wrapping_sub(start_coord) / m.res;
                let tj = t.end.wrapping_sub(t.start) / m.res;
                tad_scores[i][z] = m.score_triangle(ti, tj, tj);
            }
        }
        if let Some(loops) = &loops {
            for (i, g) in loops.iter().enumerate() {
                if g.chr1 != m.chr || g.chr2 != m.chr {
                    continue;
                }
                let (mut ii, mut jj) = (
                    g.s1.wrapping_sub(start_coord) / m.res,
                    g.s2.wrapping_sub(g.s1) / m.res,
                );
                if g.s2 < g.s1 {
                    ii = g.s2.wrapping_sub(start_coord) / m.res;
                    jj = g.s1.wrapping_sub(g.s2) / m.res;
                }
                let mut s = 0.0;
                if jj < m.size as i32 && jj >= 0 && ii < m.len as i32 && ii > 0 {
                    s = m.score_interaction(ii, jj);
                }
                loop_scores[i][z] = s;
            }
        }
    }
    let mut out = ScoreChr {
        tads: String::new(),
        loops: String::new(),
        n_tads: 0,
        n_loops: 0,
    };
    use std::fmt::Write as _;
    if let Some(tads) = &tads {
        for (i, p) in tads.iter().enumerate() {
            let _ = write!(
                out.tads,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t255,255,0\t{}\t{}",
                p.name,
                p.chr,
                p.start,
                p.end,
                p.chr,
                p.start,
                p.end,
                crate::findpeaks::c_float(p.v as f64, 6),
                p.end.wrapping_sub(p.start)
            );
            for s in &tad_scores[i] {
                let _ = write!(out.tads, "\t{}", crate::findpeaks::c_float(*s, 6));
            }
            out.tads.push('\n');
        }
        out.n_tads = tads.len();
    }
    if let Some(loops) = &loops {
        for (i, g) in loops.iter().enumerate() {
            let _ = write!(
                out.loops,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t0,0,255\t{}\t{}",
                g.name,
                g.chr1,
                g.s1,
                g.e1,
                g.chr2,
                g.s2,
                g.e2,
                crate::findpeaks::c_float(g.interactions, 6),
                crate::findpeaks::c_float(g.expected, 6)
            );
            for s in &loop_scores[i] {
                let _ = write!(out.loops, "\t{}", crate::findpeaks::c_float(*s, 6));
            }
            out.loops.push('\n');
        }
        out.n_loops = loops.len();
    }
    if keep {
        let mut opt = String::new();
        if loop_text.is_some() {
            opt += &format!(" -loop {}", loop_file);
        }
        if tad_text.is_some() {
            opt += &format!(" -tad {}", tad_file);
        }
        let mstr: String = matrices.iter().map(|f| format!(" \"{}\"", f)).collect();
        opt += &format!(
            " -prefix {}.{}  -matrix {}  -minDist {}  -anchorSize {}  -anchorLocalBgSize {} ",
            rand, chr, mstr, min_dist, anchor, anchor_bg
        );
        eprintln!("findTADsAndLoopsFromRelMatrix score {}", opt);
    }
    for f in matrices {
        let _ = fs::remove_file(f);
    }
    out
}

/// findTADsAndLoops.pl score
fn score_cmd(args: &[String]) {
    let mut res = "3000".to_string();
    let mut super_res = "15000".to_string();
    let mut cpus = 1usize;
    let mut prefix = String::new();
    let mut max_dist = "2000000".to_string();
    let mut min_dist = "25000".to_string();
    let (mut balance, mut override_flag, mut raw, mut keep) = (false, false, false, false);
    let mut norm_total = String::new();
    let mut chrs: Vec<String> = Vec::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let (mut loop_file, mut tad_file) = (String::new(), String::new());
    let (mut anchor, mut anchor_bg) = (String::new(), String::new());
    let mut i = 1;
    while i < args.len() {
        let a = args[i].as_str();
        let next = || args.get(i + 1).cloned().unwrap_or_default();
        let mut take = true;
        match a {
            "-res" => res = next(),
            "-superRes" | "-window" | "-win" => super_res = next(),
            "-cpu" => cpus = (perl_num(&next()) as usize).max(1),
            "-prefix" | "-o" => prefix = next(),
            "-maxDist" => max_dist = next(),
            "-minDist" => min_dist = next(),
            "-chr" => chrs.push(next()),
            "-cp" | "-loop" | "-loops" => loop_file = next(),
            "-tad" | "-tads" | "-TAD" | "-TADs" => tad_file = next(),
            "-anchorSize" => anchor = next(),
            "-anchorLocalBgSize" => anchor_bg = next(),
            "-normTotal" => norm_total = next(),
            // find-mode options, accepted and ignored
            "-minTADsize"
            | "-minTADscore"
            | "-diDist"
            | "-insDist"
            | "-minLoopReads"
            | "-poissonLoopLocalBg"
            | "-poissonLoopGlobalBg"
            | "-minLoopDist"
            | "-foldLoopLocalBg"
            | "-foldLoopGlobalBg"
            | "-sizeTADoptima"
            | "-p"
            | "-minCoverageTAD"
            | "-minCoverageAnchor"
            | "-genome" => {}
            _ => {
                take = false;
                match a {
                    "-balance" => balance = true,
                    "-nobalance" => balance = false,
                    "-keep" => keep = true,
                    "-override" => override_flag = true,
                    "-keepOverlappingTADs" | "-keepUnfiltered" | "-skipFiltering" => {}
                    "-raw" => raw = true,
                    "-d" | "-badChr" => {
                        let is_d = a == "-d";
                        while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                            i += 1;
                            if is_d {
                                tag_dirs.push(args[i].clone());
                            }
                        }
                    }
                    _ => {
                        eprintln!("!!! Error: \"{}\" not recognized!!!", a);
                        usage();
                    }
                }
            }
        }
        i += if take { 2 } else { 1 };
    }
    if tag_dirs.is_empty() {
        eprintln!("Somethings wrong - no tag directories specified!!");
        std::process::exit(0);
    }
    let tag_dir = tag_dirs[0].clone();
    if prefix.is_empty() {
        prefix = "score".into();
    }
    eprintln!("\tOutput files will use prefix (-o): \"{}\"", prefix);
    if chrs.is_empty() {
        let mut names: Vec<String> = fs::read_dir(&tag_dir)
            .map(|rd| {
                rd.filter_map(|e| e.ok())
                    .filter_map(|e| e.file_name().into_string().ok())
                    .filter(|n| n.ends_with(".tags.tsv"))
                    .collect()
            })
            .unwrap_or_default();
        names.sort();
        chrs = names
            .iter()
            .map(|n| n.replacen(".tags.tsv", "", 1))
            .collect();
    }
    let read_bed = |f: &str| -> Option<String> {
        if f.is_empty() {
            return None;
        }
        Some(
            fs::read(f)
                .map(|b| String::from_utf8_lossy(&b).into_owned())
                .unwrap_or_default(),
        )
    };
    let loop_text = read_bed(&loop_file);
    let tad_text = read_bed(&tad_file);
    if loop_text.is_some() || tad_text.is_some() {
        // getChrsFrom2Dbed: columns 1 and 5 of each line
        let mut c = std::collections::HashSet::new();
        for t in [&loop_text, &tad_text].into_iter().flatten() {
            for l in t.lines() {
                let l = l.replace('\r', "");
                if l.starts_with('#') {
                    continue;
                }
                let f: Vec<&str> = l.split('\t').collect();
                c.insert(f.first().copied().unwrap_or("").to_string());
                c.insert(f.get(4).copied().unwrap_or("").to_string());
            }
        }
        chrs.retain(|x| c.contains(x));
    }
    let rand = perl_rand();
    if anchor.is_empty() {
        anchor = super_res.clone();
    }
    if anchor_bg.is_empty() {
        anchor_bg = perl_str(perl_num(&super_res) * 5.0);
    }
    eprintln!("\tWill analyze chrs: {}", chrs.join(" "));
    eprintln!("\tCreating relative matrix files...");
    let exe = match std::env::current_exe() {
        Ok(e) => e,
        Err(e) => {
            eprintln!("{}", e);
            std::process::exit(1);
        }
    };
    let mfile = |c: &str, z: usize| format!("{}.{}.{}.rmatrix.txt", rand, c, z);
    let jobs: Vec<(usize, usize)> = (0..chrs.len())
        .flat_map(|c| (0..tag_dirs.len()).map(move |z| (c, z)))
        .collect();
    let run_pool = |n: usize, f: &(dyn Fn(usize) + Sync)| {
        let next = Mutex::new(0usize);
        std::thread::scope(|sc| {
            for _ in 0..cpus.min(n.max(1)) {
                sc.spawn(|| {
                    loop {
                        let k = {
                            let mut g = next.lock().unwrap();
                            let k = *g;
                            *g += 1;
                            k
                        };
                        if k >= n {
                            break;
                        }
                        f(k);
                    }
                });
            }
        });
    };
    run_pool(jobs.len(), &|k| {
        let (c, z) = jobs[k];
        let chr = &chrs[c];
        let td = &tag_dirs[z];
        let mut a: Vec<String> = vec!["analyzeHiC".into(), td.clone()];
        let mut opt = format!(
            " -res {}  -window {}  -maxDist {}  -chr {}  -std 8  -min 0.05  -relative  -normArea given ",
            res, super_res, max_dist, chr
        );
        for s in [
            "-res",
            &res,
            "-window",
            &super_res,
            "-maxDist",
            &max_dist,
            "-chr",
            chr,
            "-std",
            "8",
            "-min",
            "0.05",
            "-relative",
            "-normArea",
            "given",
        ] {
            a.push(s.to_string());
        }
        if raw {
            a.push("-raw".into());
            opt += " -raw ";
        } else {
            a.extend(["-simpleNorm".into(), "-minExpect".into(), "1.0".into()]);
            opt += " -simpleNorm  -minExpect 1.0 ";
        }
        if balance {
            a.push("-balance".into());
            opt += " -balance ";
        } else {
            opt += " ";
        }
        if override_flag {
            a.push("-override".into());
            opt += " -override ";
        }
        a.push("-normTotal".into());
        if norm_total.is_empty() {
            a.push("given".into());
            opt += " -normTotal given ";
        } else {
            a.push(norm_total.clone());
            opt += &format!(" -normTotal {} ", norm_total);
        }
        let f = mfile(chr, z);
        if keep {
            eprintln!("analyzeHiC {} {} > {}", td, opt, f);
        }
        match fs::File::create(&f) {
            Ok(out) => {
                let _ = Command::new(&exe)
                    .args(&a)
                    .stdout(Stdio::from(out))
                    .stderr(Stdio::inherit())
                    .status();
            }
            Err(e) => eprintln!("{}: {}", f, e),
        }
    });
    eprintln!("\tProcessing matricies into TADs/Loops...");
    let results: Mutex<Vec<Option<ScoreChr>>> = Mutex::new((0..chrs.len()).map(|_| None).collect());
    run_pool(chrs.len(), &|k| {
        let chr = &chrs[k];
        let matrices: Vec<String> = (0..tag_dirs.len()).map(|z| mfile(chr, z)).collect();
        let r = score_chr(
            chr,
            &rand,
            tad_text.as_deref(),
            loop_text.as_deref(),
            &matrices,
            &min_dist,
            &anchor,
            &anchor_bg,
            keep,
        );
        results.lock().unwrap()[k] = Some(r);
    });
    let results = results.into_inner().unwrap();
    let (mut total_tads, mut total_loops) = (0usize, 0usize);
    let mut run = || -> io::Result<()> {
        if tad_text.is_some() {
            let mut out = String::from(
                "#TAD name\tchr1\tstart1\tend1\tchr2\tstart2\tend2\tcolor\tInclustionRatio(IR)\tLength",
            );
            for d in &tag_dirs {
                out += &format!("\t{} IR", d);
            }
            out.push('\n');
            for r in results.iter().flatten() {
                out += &r.tads;
                total_tads += r.n_tads;
            }
            fs::write(format!("{}.tad.scores.txt", prefix), out)?;
        }
        if loop_text.is_some() {
            let mut out = String::from(
                "#Loop name\tchr1\tstart1\tend1\tchr2\tstart2\tend2\tcolor\tScore\tlocalRatio",
            );
            for d in &tag_dirs {
                out += &format!("\t{} Score", d);
            }
            out.push('\n');
            for r in results.iter().flatten() {
                out += &r.loops;
                total_loops += r.n_loops;
            }
            fs::write(format!("{}.loop.scores.txt", prefix), out)?;
        }
        Ok(())
    };
    if let Err(e) = run() {
        eprintln!("{}", e);
        std::process::exit(1);
    }
    eprintln!(
        "\n\tFinished scoring TADs ({} total) and Loops ({} total)\n",
        total_tads, total_loops
    );
}
