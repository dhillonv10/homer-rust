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
\n\t(score mode is not available in homer-rs)\n"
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
                if ii >= len {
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
                if idn < len {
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
    if args.len() < 2 || args[0] != "find" {
        if !args.is_empty() && args[0] == "score" {
            eprintln!("!!! homer-rs findTADsAndLoops supports find mode only");
        }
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
