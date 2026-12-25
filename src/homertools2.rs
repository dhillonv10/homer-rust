//! `homerTools special uniqmap`, `homerTools cluster` (HOMER's TreeCluster,
//! Clustering.cpp) and `homerTools decontaminate`.

use crate::homertools::{BUFFER, CFile, hash_order, read_data, split_fields};
use std::collections::HashMap;
use std::fs;
use std::io::{BufWriter, Write};
use std::process::exit;

fn s(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn lf(v: f64) -> String {
    crate::findpeaks::c_float(v, 6)
}

//---------------------------- special ---------------------------

fn usage_special() -> ! {
    eprint!(
        "\n\tUsage: homerTools special <2nd command> ...\n\
         \n\tHighly specialized programs\n\
         \n\t2nd Commands:\n\
         \t\tuniqmap (parse Unique mappability files)\n\
         \t\t\n"
    );
    exit(0);
}

pub fn special_program(argv: &[String]) {
    if argv.len() < 3 {
        usage_special();
    }
    for a in &argv[2..] {
        if a == "uniqmap" {
            special_uniqmap(argv);
        } else {
            usage_special();
        }
    }
    exit(0);
}

struct UniqMapChr {
    p: Vec<u8>,
    n: Vec<u8>,
    num_mappable: i64,
}

/// `homerTools special uniqmap <dir> <getMappableRegions output>`:
/// UniqMapChrs bit files, one per chromosome and strand.
fn special_uniqmap(argv: &[String]) {
    if argv.len() < 5 {
        eprint!(
            "\n\tUsage: homerTools special uniqmap <uniqmap directory(output)> <uniq map file(input)>\n\
             \n\tOptions for command: special uniqmap\n\
             \t\tnone\n\
             \t\t\n"
        );
        exit(0);
    }
    let dir = &argv[3];
    let input = &argv[4];
    let _ = fs::create_dir_all(dir);
    let Some(data) = read_data(input) else {
        eprintln!("!! Could not open input file: {}", input);
        exit(0);
    };
    const INIT_SIZE: usize = 400_000_000;
    let init_bytes = INIT_SIZE / 8 + 1;
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut index: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut chrs: Vec<UniqMapChr> = Vec::new();
    let mut current: Option<(Vec<u8>, usize)> = None;
    let mut f = CFile::new(&data);
    while let Some(line) = f.fgets(BUFFER) {
        let cols = split_fields(line);
        if cols.len() < 3 {
            continue;
        }
        let chr = match cols[0].iter().position(|&c| c == b'.') {
            Some(i) => &cols[0][..i],
            None => cols[0],
        };
        let k = match &current {
            Some((c, k)) if c.as_slice() == chr => *k,
            _ => {
                let k = match index.get(chr) {
                    Some(&k) => k,
                    None => {
                        let k = chrs.len();
                        chrs.push(UniqMapChr {
                            p: vec![0u8; init_bytes],
                            n: vec![0u8; init_bytes],
                            num_mappable: 0,
                        });
                        names.push(chr.to_vec());
                        index.insert(chr.to_vec(), k);
                        k
                    }
                };
                current = Some((chr.to_vec(), k));
                k
            }
        };
        let mut pos = -1i32;
        let mut strand = -1i32;
        if let Some(v) = crate::tags::scan_int(&s(cols[1])) {
            pos = v as i32;
        }
        if let Some(v) = crate::tags::scan_int(&s(cols[2])) {
            strand = v as i32;
        }
        let pos = pos as u32 as usize;
        let byte = pos / 8;
        let bit = 1u8 << (pos % 8);
        let c = &mut chrs[k];
        let v = if strand == 0 { &mut c.p } else { &mut c.n };
        if byte >= v.len() {
            v.resize(byte + 1, 0);
        }
        if v[byte] & bit == 0 {
            c.num_mappable += 1;
        }
        v[byte] |= bit;
    }
    // the stats file is open (and its header written) before the bit files
    let stats_path = format!("{}/uniqMapStats.txt", dir);
    let mut stats = String::from("#Chr\tMappable bp (both strands)\tTotal bp (both strand)\n");
    let (mut gsize, mut mappability) = (0i64, 0i64);
    for &k in &hash_order(&names, 100000) {
        let c = &mut chrs[k];
        // optimizeSize: through the last byte set on either strand
        let max_index = c.p.len().max(c.n.len());
        let mut largest = 0usize;
        for i in (0..max_index).rev() {
            if c.p.get(i).copied().unwrap_or(0) != 0 || c.n.get(i).copied().unwrap_or(0) != 0 {
                largest = i + 1;
                break;
            }
        }
        let size = (largest * 8) as u32;
        let bytes = size as usize / 8 + 1;
        c.p.resize(bytes, 0);
        c.n.resize(bytes, 0);
        let name = s(&names[k]);
        let pfile = format!("{}/{}.p.uniqmap", dir, name);
        let nfile = format!("{}/{}.n.uniqmap", dir, name);
        eprintln!("\tSaving {} mapping data to {}/{}", name, pfile, nfile);
        let ratio = c.num_mappable as f64 / (size as f64 * 2.0);
        eprintln!(
            "\t\t{} of {} total positions are mappable ({}%)",
            c.num_mappable,
            size.wrapping_mul(2),
            crate::findpeaks::c_float(ratio * 100.0, 2)
        );
        for (path, v) in [(&pfile, &c.p), (&nfile, &c.n)] {
            let mut out = size.to_le_bytes().to_vec();
            out.extend_from_slice(v);
            if fs::write(path, out).is_err() {
                eprintln!("!!! Could not open {} for writing!!!", path);
                let _ = fs::write(&stats_path, &stats);
                exit(0);
            }
        }
        gsize += size as i64;
        mappability += c.num_mappable;
        stats.push_str(&format!(
            "{}\t{}\t{}\n",
            name, c.num_mappable as i32, size as i32
        ));
    }
    stats.push_str(&format!("genome\t{}\t{}\n", mappability, gsize));
    let _ = fs::write(&stats_path, stats);
    exit(0);
}

//---------------------------- cluster ---------------------------

const CLUSTER_DISTANCE_CORRELATION: i32 = 1;
const CLUSTER_DISTANCE_EUCLIDEAN: i32 = 2;
const CLUSTER_SUB_INIT: i32 = 7000;

fn usage_cluster() -> ! {
    eprint!(
        "\n\tUsage: homerTools cluster [options]\n\
         \n\tOptions for command: cluster\n\
         \t\t-d <distance matrix file> (tab delimited)\n\
         \t\t\t-annCols <#> (number of annotation columns at beginning, def: 1)\n\
         \t\t-i <raw data matrix file> (tab delimited, i.e. gene expression instead of dist matrix)\n\
         \t\t\t-dist <correlation|euclidian> (distance measure to analyze raw data matrix with, def: corr)\n\
         \t\t\t-sub <#> (cluster using subset, then adds the rest of the data back,def=7000)\n\
         \t\t-o <outputfile prefix> (prefix for output files, def: out)\n\
         \t\t-r (reverse distance metric = high values are \"closer\")\n\
         \n\tExtract Clusters from output gtr or atr format file:\n\
         \t\t-gtr <gtr file> (output from clustering - cdt must be present too)\n\
         \t\t-thresh <#> (threshold to define clusters)\n\
         \n\tScore regions against clusters (use either -gtr/-d to supply distance matrix):\n\
         \t\t-c <cluster file> [cluster file 2] ... (First column is region name)\n\
         \t\t\n"
    );
    exit(0);
}

#[derive(Clone, Copy, Default)]
struct Node {
    left: i32,
    right: i32,
    distance: f64,
    weight: f64,
}

unsafe extern "C" {
    fn rand() -> i32;
    fn srand(seed: u32);
}

/// HOMER's TreeCluster.
#[derive(Default)]
struct Tree {
    n: usize,
    matrix: Option<Vec<Vec<f64>>>,
    og_matrix: Option<Vec<Vec<f64>>>,
    names: Vec<String>,
    data: Vec<Vec<f64>>,
    exp_names: Vec<String>,
    num_exps: usize,
    clusters: Vec<Node>,
    mask: Vec<i32>,
    root: i32,
    reverse: bool,
    metric: i32,
    sub: bool,
    og_n: usize,
    og_data: Vec<Vec<f64>>,
    og_names: Vec<String>,
    sub2matrix: Vec<i32>,
    matrix2sub: Vec<i32>,
    data_cdt: bool,
}

fn scanf_lf(s: &[u8], dst: &mut f64) {
    if let Some(v) = crate::tags::scan_float(&String::from_utf8_lossy(s)) {
        *dst = v;
    }
}

fn read_lines(path: &str) -> Vec<Vec<u8>> {
    let Some(data) = read_data(path) else {
        eprintln!("!! Could not open input file: {}", path);
        exit(0);
    };
    let mut f = CFile::new(&data);
    let mut out = Vec::new();
    while let Some(l) = f.fgets(BUFFER) {
        out.push(l.to_vec());
    }
    out
}

fn correlation(a: &[f64], b: &[f64], n: usize) -> f64 {
    let (mut x1, mut x2, mut y1, mut y2, mut xy) = (0.0f64, 0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        x1 += a[i];
        y1 += b[i];
        x2 += a[i] * a[i];
        y2 += b[i] * b[i];
        xy += a[i] * b[i];
    }
    let nf = n as f64;
    let num = nf * xy - x1 * y1;
    let den = (nf * x2 - x1 * x1) * (nf * y2 - y1 * y1);
    if den <= 0.0 {
        return -2.0;
    }
    num / den.sqrt()
}

fn euclidean(a: &[f64], b: &[f64], n: usize) -> f64 {
    let mut x = 0.0;
    for i in 0..n {
        x += (a[i] - b[i]) * (a[i] - b[i]);
    }
    x.sqrt()
}

impl Tree {
    fn dist(&self, a: &[f64], b: &[f64]) -> f64 {
        match self.metric {
            CLUSTER_DISTANCE_CORRELATION => correlation(a, b, self.num_exps),
            CLUSTER_DISTANCE_EUCLIDEAN => euclidean(a, b, self.num_exps),
            _ => 0.0,
        }
    }

    fn read_dist_matrix(&mut self, file: &str, ann: usize) {
        let flt_max = f32::MAX as f64;
        let lines = read_lines(file);
        for (k, line) in lines.iter().enumerate() {
            let cols = split_fields(line);
            if k == 0 {
                self.n = cols.len().saturating_sub(ann);
                self.matrix = Some(vec![vec![flt_max; self.n]; self.n]);
                self.names = vec![String::new(); self.n];
                continue;
            }
            if cols.len() < self.n + ann {
                eprintln!("Something is wrong with your distance matrix!!!");
                exit(0);
            }
            let index = k - 1;
            if index >= self.n {
                continue;
            }
            self.names[index] = s(cols[0]);
            let m = self.matrix.as_mut().unwrap();
            for (i, c) in cols.iter().enumerate().skip(ann) {
                if i - ann < self.n {
                    scanf_lf(c, &mut m[index][i - ann]);
                }
            }
        }
        self.initialize_matrix();
    }

    fn read_data_matrix(&mut self, file: &str, ann: usize) {
        let lines = read_lines(file);
        self.n = lines.len().saturating_sub(1);
        self.data = Vec::with_capacity(self.n);
        self.names = Vec::with_capacity(self.n);
        for (k, line) in lines.iter().enumerate() {
            let cols = split_fields(line);
            if k == 0 {
                self.num_exps = cols.len().saturating_sub(ann);
                self.exp_names = cols.iter().skip(ann).map(|c| s(c)).collect();
                continue;
            }
            if cols.len() < self.num_exps + ann {
                eprintln!("Something is wrong with your raw data matrix file!!!");
                exit(0);
            }
            self.names.push(s(cols[0]));
            let mut row = vec![0.0f64; self.num_exps];
            for (i, c) in cols.iter().enumerate().skip(ann) {
                if i - ann < self.num_exps {
                    scanf_lf(c, &mut row[i - ann]);
                }
            }
            self.data.push(row);
        }
        eprintln!(
            "\tFinished reading data ({} rows by {} columns)",
            self.n, self.num_exps
        );
    }

    /// sampleDataMatrix: a random subset (srand(time), as HOMER)
    fn sample_data_matrix(&mut self, sub: i32) {
        if sub >= (self.n as f64 * 0.9) as i32 {
            eprintln!("!!! warning sampling level is > 90% of total data points (skipping...)");
            return;
        }
        self.sub = true;
        self.og_n = self.n;
        self.og_data = std::mem::take(&mut self.data);
        self.og_names = std::mem::take(&mut self.names);
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs())
            .unwrap_or(0);
        // SAFETY: plain libc PRNG calls
        unsafe { srand(t as u32) };
        self.sub2matrix = vec![-1; self.n];
        self.matrix2sub = vec![-1; self.og_n];
        let mut taken = vec![false; self.og_n];
        let mut count = 0usize;
        while (count as i32) < sub {
            // SAFETY: plain libc PRNG call
            let index = (unsafe { rand() } as usize) % self.n;
            if taken[index] {
                continue;
            }
            self.data.push(self.og_data[index].clone());
            self.names.push(self.og_names[index].clone());
            self.sub2matrix[count] = index as i32;
            self.matrix2sub[index] = count as i32;
            taken[index] = true;
            count += 1;
        }
        self.n = count;
    }

    fn calc_dist_matrix(&mut self, metric: i32) {
        self.metric = metric;
        eprintln!("\tCalculing distance matrix for {} data points", self.n);
        let n = self.n;
        let mut m = vec![vec![f32::MAX as f64; n]; n];
        if metric == CLUSTER_DISTANCE_CORRELATION {
            self.reverse = true;
        }
        for i in 0..n {
            for j in i..n {
                if metric == CLUSTER_DISTANCE_CORRELATION {
                    if i == j {
                        m[i][j] = 1.0;
                        continue;
                    }
                    let v = correlation(&self.data[i], &self.data[j], self.num_exps);
                    m[i][j] = v;
                    m[j][i] = v;
                } else if metric == CLUSTER_DISTANCE_EUCLIDEAN {
                    if i == j {
                        m[i][j] = 0.0;
                        continue;
                    }
                    let v = euclidean(&self.data[i], &self.data[j], self.num_exps);
                    m[i][j] = v;
                    m[j][i] = v;
                }
            }
        }
        self.matrix = Some(m);
        if self.reverse {
            self.invert();
        }
        self.initialize_matrix();
    }

    fn invert(&mut self) {
        if let Some(m) = self.matrix.as_mut() {
            for row in m.iter_mut() {
                for v in row.iter_mut() {
                    *v *= -1.0;
                }
            }
        }
    }

    fn initialize_matrix(&mut self) {
        eprintln!("\tDistance matrix size = {}", self.n);
        self.og_matrix = self.matrix.clone();
        self.clusters = vec![Node::default(); self.n.saturating_sub(1)];
        self.mask = vec![0; (self.n * 2).saturating_sub(1)];
    }

    fn cluster(&mut self) {
        let n = self.n;
        eprintln!("\tClustering progress:");
        eprint!(
            "\t|0%                                   50%                                  100%|\n\t"
        );
        let mut next_mark = 0.0;
        let step = 1.0 / 80.0;
        let flt_max = f32::MAX as f64;
        let m = self.matrix.as_mut().unwrap();
        let mask = &mut self.mask;
        let clusters = &mut self.clusters;
        let mut new_dist = vec![0.0f64; n];
        for i in 0..n.saturating_sub(1) {
            while i as f64 / (n as f64 - 1.0) >= next_mark {
                next_mark += step;
                eprint!("=");
            }
            // findMinimumPair
            let (mut left, mut right, mut min) = (0usize, 0usize, flt_max);
            for a in 0..n {
                if mask[a] == 1 {
                    continue;
                }
                let row = &m[a];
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
            let mut node = Node {
                left: left as i32,
                right: right as i32,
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
                *nd = (m[left][j] * lw + m[right][j] * rw) / node.weight;
            }
            mask[left] = -(i as i32 + 1);
            mask[right] = 1;
            for (j, &nd) in new_dist.iter().enumerate() {
                m[left][j] = nd;
                m[j][left] = nd;
            }
        }
        eprintln!();
        self.root = n as i32 - 2;
    }

    fn expand_clusters(&mut self) {
        self.root = self.n as i32 - 2;
        let og_n = self.og_n;
        let mut loc = vec![-1i32; og_n];
        let mut nc = vec![Node::default(); og_n.saturating_sub(1)];
        let mut min_d = f32::MAX as f64;
        for i in 0..self.n.saturating_sub(1) {
            nc[i] = self.clusters[i];
            if self.clusters[i].distance < min_d {
                min_d = self.clusters[i].distance;
            }
            if nc[i].left > -1 {
                let leaf = self.sub2matrix[nc[i].left as usize];
                nc[i].left = leaf;
                loc[leaf as usize] = i as i32;
            }
            if nc[i].right > -1 {
                let leaf = self.sub2matrix[nc[i].right as usize];
                nc[i].right = leaf;
                loc[leaf as usize] = i as i32;
            }
        }
        let mut cur = self.n - 1;
        eprintln!("\tCluster expansion progress:");
        eprint!(
            "\t|0%                                   50%                                  100%|\n\t"
        );
        let mut next_mark = 0.0;
        let step = 1.0 / 80.0;
        for i in 0..og_n {
            while i as f64 / og_n as f64 >= next_mark {
                next_mark += step;
                eprint!("=");
            }
            if self.matrix2sub[i] >= 0 {
                continue;
            }
            let mut best = f32::MAX as f64;
            let mut best_index = 0i32;
            for j in 0..self.n {
                let mut sc = self.dist(&self.og_data[i], &self.data[j]);
                if self.reverse {
                    sc *= -1.0;
                }
                if sc < best {
                    best = sc;
                    best_index = self.sub2matrix[j];
                }
            }
            let node = loc[best_index as usize] as usize;
            nc[cur].left = best_index;
            nc[cur].right = i as i32;
            if nc[node].left == best_index {
                nc[node].left = -(cur as i32 + 1);
            } else if nc[node].right == best_index {
                nc[node].right = -(cur as i32 + 1);
            } else {
                eprintln!("!!!! Something is wrong....");
            }
            nc[cur].distance = min_d;
            nc[cur].weight = nc[node].weight;
            loc[best_index as usize] = cur as i32;
            loc[i] = cur as i32;
            cur += 1;
        }
        eprintln!();
        self.clusters = nc;
        self.data = std::mem::take(&mut self.og_data);
        self.n = og_n;
        self.names = std::mem::take(&mut self.og_names);
    }

    /// getOrder / getClusters: depth-first walk from the root. `step(node,
    /// None)` runs at each step, `step(node, Some(leaf))` for each leaf.
    fn walk(&self, mut step: impl FnMut(usize, Option<usize>)) {
        if self.clusters.is_empty() || self.root < 0 {
            return;
        }
        let n = self.n.max(self.clusters.len() + 1);
        let root = self.root as usize;
        let mut last_tree = vec![0usize; n];
        let mut last_index = vec![0u8; n];
        let mut cur = root;
        while !(cur == root && last_index[root] == 2) {
            step(cur, None);
            if last_index[cur] < 2 {
                let c = if last_index[cur] == 0 {
                    self.clusters[cur].left
                } else {
                    self.clusters[cur].right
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

    fn print_cdt(&self, prefix: &str, matrix_flag: bool) {
        let mut order = Vec::with_capacity(self.n);
        self.walk(|_, l| order.extend(l));
        order.resize(self.n, 0);
        let mut cdt = String::from("GID\tNA\tNAME\tGWEIGHT");
        if matrix_flag {
            for &o in &order {
                cdt.push('\t');
                cdt.push_str(&self.names[o]);
            }
        } else {
            for e in &self.exp_names {
                cdt.push('\t');
                cdt.push_str(e);
            }
        }
        cdt.push_str("\nEWEIGHT\t\t\t");
        let cols = if matrix_flag { self.n } else { self.num_exps };
        for _ in 0..cols {
            cdt.push_str("\t1.0");
        }
        cdt.push('\n');
        let mut w = match fs::File::create(format!("{}.cdt", prefix)) {
            Ok(f) => BufWriter::new(f),
            Err(_) => exit(0),
        };
        let _ = w.write_all(cdt.as_bytes());
        for &oi in &order {
            let mut l = format!("GENE{}X\t{}\t{}\t1.0", oi, self.names[oi], self.names[oi]);
            if matrix_flag {
                for &oj in &order {
                    match &self.og_matrix {
                        Some(m) => {
                            l.push('\t');
                            l.push_str(&lf(m[oi][oj]));
                        }
                        None => l.push_str("\t0.0"),
                    }
                }
            } else {
                for j in 0..self.num_exps {
                    l.push('\t');
                    l.push_str(&lf(self.data[oi][j]));
                }
            }
            l.push('\n');
            let _ = w.write_all(l.as_bytes());
        }
        let _ = w.flush();
        let mut g = String::new();
        let mut last = f32::MAX as f64;
        let node_name = |x: i32| {
            if x < 0 {
                format!("NODE{}X", -x)
            } else {
                format!("GENE{}X", x)
            }
        };
        let line = |i: usize, g: &mut String, last: &mut f64| {
            let c = &self.clusters[i];
            let mut out = -c.distance;
            if out > *last {
                out = *last;
            }
            g.push_str(&format!(
                "NODE{}X\t{}\t{}\t{}\n",
                i + 1,
                node_name(c.left),
                node_name(c.right),
                lf(out)
            ));
            *last = out;
        };
        let top = self.n as i64 - 2;
        let mut i = top;
        while i > self.root as i64 {
            line(i as usize, &mut g, &mut last);
            i -= 1;
        }
        for i in 0..=self.root.max(-1) {
            line(i as usize, &mut g, &mut last);
        }
        let _ = fs::write(format!("{}.gtr", prefix), g);
    }

    fn load_gtr(&mut self, gtr: &str) {
        let gtr_lines = match read_data(gtr) {
            Some(d) => {
                let mut f = CFile::new(&d);
                let mut v = Vec::new();
                while let Some(l) = f.fgets(1_000_000) {
                    v.push(l.to_vec());
                }
                v
            }
            None => {
                eprintln!("!!!! Problem openning gtr file ({})", gtr);
                exit(0);
            }
        };
        let cdt_file = format!("{}cdt", &gtr[..gtr.len().saturating_sub(3)]);
        self.n = gtr_lines.len() + 1;
        eprintln!("\t\tMatrix Size: {}", self.n);
        self.names = vec![String::new(); self.n];
        let mut gene_index: HashMap<Vec<u8>, i32> = HashMap::new();
        let Some(cdt) = read_data(&cdt_file) else {
            eprintln!("\tCould not find cdt file - exiting");
            exit(0);
        };
        eprintln!("\tLoading cluster leaf names from cdt file");
        let mut f = CFile::new(&cdt);
        let mut k = 0usize;
        while let Some(l) = f.fgets(1_000_000) {
            k += 1;
            let cols = split_fields(l);
            if k == 1 {
                if cols.len() == self.n + 4 {
                    self.data_cdt = false;
                    self.matrix = Some(vec![vec![0.0; self.n]; self.n]);
                } else {
                    self.data_cdt = true;
                    self.num_exps = cols.len().saturating_sub(4);
                    self.data = vec![vec![0.0; self.num_exps]; self.n];
                }
            }
            if k < 3 {
                continue;
            }
            let r = k - 3;
            if r >= self.n {
                continue;
            }
            self.names[r] = s(cols.get(1).copied().unwrap_or(b""));
            gene_index.insert(cols[0].to_vec(), r as i32);
            for (i, c) in cols.iter().enumerate().skip(4) {
                if self.data_cdt {
                    if let Some(v) = self.data[r].get_mut(i - 4) {
                        scanf_lf(c, v);
                    }
                } else if let Some(v) = self.matrix.as_mut().unwrap()[r].get_mut(i - 4) {
                    scanf_lf(c, v);
                }
            }
        }
        eprintln!("\tNumber of data records = {}", self.n);
        self.clusters = vec![Node::default(); self.n - 1];
        eprintln!("\tLoading Tree from gtr file");
        let mut node_index: HashMap<Vec<u8>, i32> = HashMap::new();
        let mut d = 0.0f64;
        for (ln, l) in gtr_lines.iter().enumerate() {
            let cols = split_fields(l);
            if cols.len() < 4 {
                continue;
            }
            scanf_lf(cols[3], &mut d);
            self.clusters[ln].distance = -d;
            node_index.insert(cols[0].to_vec(), ln as i32);
            for side in 0..2 {
                let key = cols[1 + side];
                let v = match gene_index.get(key) {
                    Some(&g) => g,
                    None => match node_index.get(key) {
                        Some(&nd) => -(nd + 1),
                        None => {
                            eprintln!(
                                "!!! Error parsing {} node: {} (line:{})",
                                if side == 0 { "left" } else { "right" },
                                s(key),
                                ln + 1
                            );
                            exit(0);
                        }
                    },
                };
                if side == 0 {
                    self.clusters[ln].left = v;
                } else {
                    self.clusters[ln].right = v;
                }
            }
        }
        self.root = self.n as i32 - 2;
    }

    fn print_clusters(&self, out: &mut dyn Write, thresh: f64) {
        let mut assignment = vec![0i32; self.n];
        let (mut number, mut current) = (1i32, -1i32);
        self.walk(|t, l| match l {
            Some(l) => {
                if l < assignment.len() {
                    assignment[l] = current;
                }
            }
            None => {
                if self.clusters[t].distance < thresh {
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
        let mut o = String::new();
        for i in 0..self.n {
            o.push_str(&format!("{}\t{}\n", self.names[i], assignment[i]));
        }
        let _ = out.write_all(o.as_bytes());
    }

    fn score_cluster_files(&self, files: &[String], out: &mut dyn Write) {
        let mut region: HashMap<&str, usize> = HashMap::new();
        for (i, n) in self.names.iter().enumerate() {
            region.insert(n.as_str(), i);
        }
        let mut idx: Vec<Vec<usize>> = Vec::new();
        for f in files {
            let Some(d) = read_data(f) else {
                eprintln!("!!! Could not open {} for reading!!!", f);
                exit(0);
            };
            let mut cf = CFile::new(&d);
            let mut v = Vec::new();
            while let Some(l) = cf.fgets(1_000_000) {
                let cols = split_fields(l);
                if let Some(&i) = region.get(s(cols[0]).as_str()) {
                    v.push(i);
                }
                if v.len() >= self.n {
                    eprintln!(
                        "!!! Error - cluster size for file {} exceeds # of regions",
                        f
                    );
                    exit(1);
                }
            }
            eprintln!("\t{}: {} regions", f, v.len());
            idx.push(v);
        }
        let Some(m) = self.matrix.as_ref() else {
            eprintln!("!!! No distance matrix to score clusters with !!!");
            exit(1);
        };
        let mut o = String::from("Region Name");
        for f in files {
            o.push('\t');
            o.push_str(f);
        }
        o.push('\n');
        for i in 0..self.n {
            o.push_str(&self.names[i]);
            for v in &idx {
                let mut score = 0.0;
                let mut nn = 0.0;
                for &k in v {
                    score += m[i][k];
                    nn += 1.0;
                }
                if nn > 0.0 {
                    score /= nn;
                }
                o.push('\t');
                o.push_str(&lf(score));
            }
            o.push('\n');
        }
        let _ = out.write_all(o.as_bytes());
    }
}

pub fn cluster_program(argv: &[String]) {
    eprintln!();
    if argv.len() < 3 {
        usage_cluster();
    }
    let mut dist_file: Option<String> = None;
    let mut data_file: Option<String> = None;
    let mut prefix: Option<String> = None;
    let mut cluster_files: Vec<String> = Vec::new();
    let mut reverse = false;
    let mut ann = 1i32;
    let mut metric = CLUSTER_DISTANCE_CORRELATION;
    let mut matrix_out = true;
    let mut num_sub = CLUSTER_SUB_INIT;
    let mut gtr: Option<String> = None;
    let mut thresh = 0.0f64;
    let arg = |i: usize| argv.get(i).cloned().unwrap_or_default();
    let mut i = 2;
    while i < argv.len() {
        match argv[i].as_str() {
            "-d" => {
                i += 1;
                dist_file = Some(arg(i));
            }
            "-i" => {
                i += 1;
                data_file = Some(arg(i));
                matrix_out = false;
            }
            "-o" => {
                i += 1;
                prefix = Some(arg(i));
            }
            "-gtr" => {
                i += 1;
                gtr = Some(arg(i));
            }
            "-thresh" => {
                i += 1;
                if let Some(v) = crate::tags::scan_float(&arg(i)) {
                    thresh = v;
                }
            }
            "-annCols" => {
                i += 1;
                if let Some(v) = crate::tags::scan_int(&arg(i)) {
                    ann = v as i32;
                }
            }
            "-sub" => {
                i += 1;
                if let Some(v) = crate::tags::scan_int(&arg(i)) {
                    num_sub = v as i32;
                }
                matrix_out = false;
            }
            "-c" => {
                i += 1;
                while i < argv.len() && !argv[i].starts_with('-') {
                    cluster_files.push(argv[i].clone());
                    i += 1;
                }
                if i < argv.len() && argv[i].starts_with('-') {
                    i -= 1;
                }
            }
            "-dist" | "-distance" => {
                i += 1;
                metric = match arg(i).as_str() {
                    "corr" | "correlation" => CLUSTER_DISTANCE_CORRELATION,
                    "euclidean" => CLUSTER_DISTANCE_EUCLIDEAN,
                    other => {
                        eprintln!(
                            "!!! Error - {} not a proper option for \"-distance\"",
                            other
                        );
                        exit(0);
                    }
                };
            }
            "-r" => reverse = true,
            other => {
                eprintln!("!!! Invalid option: {}", other);
                usage_cluster();
            }
        }
        i += 1;
    }
    let ann = ann.max(0) as usize;
    let so = std::io::stdout();
    let mut out = BufWriter::new(so.lock());
    if let Some(g) = gtr {
        let mut t = Tree::default();
        t.load_gtr(&g);
        if cluster_files.is_empty() {
            t.print_clusters(&mut out, thresh);
        } else {
            t.score_cluster_files(&cluster_files, &mut out);
        }
        let _ = out.flush();
        exit(0);
    }
    let mut t = Tree {
        metric: CLUSTER_DISTANCE_CORRELATION,
        ..Default::default()
    };
    if let Some(f) = &data_file {
        t.read_data_matrix(f, ann);
        if t.n as i32 > num_sub {
            t.sample_data_matrix(num_sub);
        }
    }
    if let Some(f) = &dist_file {
        t.read_dist_matrix(f, ann);
    }
    if t.matrix.is_none() {
        t.calc_dist_matrix(metric);
    }
    if reverse {
        t.invert();
    }
    if !cluster_files.is_empty() {
        t.score_cluster_files(&cluster_files, &mut out);
    } else {
        if t.n < 2 {
            eprintln!("!!! Need at least two items to cluster !!!");
            exit(0);
        }
        t.cluster();
        if t.sub {
            t.expand_clusters();
        }
        t.print_cdt(prefix.as_deref().unwrap_or("out"), matrix_out);
    }
    let _ = out.flush();
    exit(0);
}

//---------------------------- decontaminate ---------------------------

pub fn decontaminate_program(argv: &[String]) {
    crate::decontam::decontaminate_program(argv);
}
