//! `analyzeRepeats.pl`: count reads in genes, exons or repeats and report an
//! expression table (HOMER's RNA-seq quantification). The Perl original
//! walks its hashes in an arbitrary order; here everything goes in input
//! order, so rows come out in a fixed order.

use crate::annotate::{Gtf, GtfFormat, gene_models, perl_fmt, perl_num, psplit, read_gtf_fmt};
use crate::findpeaks::{PeakLibrary, STRAND_BOTH, TagSet};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{self, Write};

fn usage() -> ! {
    eprintln!("\n\tUsage: analyzeRepeats.pl <input file> <genome> [options] ...");
    eprintln!("\n\tWhere <input file> can be one of:");
    eprintln!("\t\trna (quantify gene expression of RefSeq annotated genes)");
    eprintln!("\t\trepeats (just type \"repeats\" to load the default repeats for genome)");
    eprintln!("\t\t<gtf file> (quantify gene expression from GTF file)");
    eprintln!("\t\t<rmsk file> (UCSC formated repeatmasker file) or a directory of them");
    eprintln!("\t\t<transcript file> (Homer formatted peak/transcript file i.e. hg19.repeats)");
    eprintln!("\n\t<genome>: a genome package of the HOMER installation in $HOMER (gene and");
    eprintln!("\trepeat annotation, organism gene names), an organism name, or \"none\"");
    eprintln!("\n\tSpecifying distinct classes of repeats or filtering based on parameters:");
    eprintln!("\t\t-L1 <repeat name> (level one 'repeat name', i.e. AluSx3)");
    eprintln!("\t\t-L2 <repeat name> (level two 'repeat family', i.e. SINE)");
    eprintln!("\t\t-L3 <repeat name> (level three 'repeat class', i.e. Alu)");
    eprintln!("\t\t-maxdiv (max divergence, i.e. -div 0.10, default: 1.0)");
    eprintln!("\t\t-mindiv (min divergence, default: 0)");
    eprintln!("\t\t-minLength <#> (only return repeats at lest this length, default: 0)");
    eprintln!("\t\t-maxLength <#> (only return repeats less than this length, default: no max)");
    eprintln!("\t\t-minLengthP <#> (only return repeats at lest % of full length, default: 0%)");
    eprintln!(
        "\t\t-maxLengthP <#> (only return repeats less than % of full length, default: 100%)"
    );
    eprintln!(
        "\t\t-condenseL2, -condenseL3 (combine read counts for repeats for same L2 or L3 annotation)"
    );
    eprintln!("\t\t-rmsk (force filtering of repeats in case it thinks your file is for RNA)");
    eprintln!("\n\tAdjusting coordinates returned:");
    eprintln!("\t\t-5p (return peak files centered on 5' end of repeats)");
    eprintln!("\t\t-3p (return peak files centered on 3' end of repeats)");
    eprintln!("\t\t-og (return positions relative to full length repeats)");
    eprintln!("\n\tGTF file options if specifying a GTF file:");
    eprintln!(
        "\t\t-gff/-gff3 (for GFF or GFF3 formated files - ideally use a GTF formated file, default)"
    );
    eprintln!("\t\t-gid (use gene_id instead of transcript_id when parsing GTF file)");
    eprintln!("\n\tExpression/Read Coverage Reporting Options:");
    eprintln!(
        "\t\t-d <tag directory 1> [tag directory 2] ... (list of experiment directories to show"
    );
    eprintln!(
        "\t\t\ttag counts for) NOTE: -dfile <file> where file is a list of directories in first column"
    );
    eprintln!(
        "\t\t-count <genes|exons|introns|5utr|3utr|cds|pausing> (regions to count reads in, default: genes)"
    );
    eprintln!(
        "\t\t\tSpecify \"-pausingOptions\" to get more options for pausing analysis for GRO-Seq data"
    );
    eprintln!("\t\t-strand <+|-|both> (count tags on indicated strand, default: both)");
    eprintln!("\t\t-pc <#> or -tbp <#> (maximum tags to count per position, default: 0=no limit)");
    eprintln!("\t\t-log (output tag counts as randomized log2 values - for scatter plots)");
    eprintln!("\t\t-sqrt (output tag counts as randomized sqrt values - for scatter plots)");
    eprintln!(
        "\t\t-condenseGenes (Only report one transcript from each gene locus with highest expression)"
    );
    eprintln!(
        "\t\t-noCondensing (do not condense counts from entries will same ID, default: do condense)"
    );
    eprintln!("\t\t-noCondensingParts (i.e. report exons separately)");
    eprintln!("\t\t-min <#> (minimum expression value to print, default: none)");
    eprintln!("\n\tSimple Normalizations:");
    eprintln!("\t\t-raw or -noadj (Don't normalize, report raw counts)");
    eprintln!("\t\t-rpkm/-fpkm (Report results as fragments per kb per million mapped)");
    eprintln!("\t\t-tpm (Report transcripts per million)");
    eprintln!(
        "\t\t-rlog (variance stabilization with DESeq2's rlog; computed by homer-rs, R not needed)"
    );
    eprintln!(
        "\t\t-vst (variance stabilization with DESeq2's vst; computed by homer-rs, R not needed)"
    );
    eprintln!("\t\t-norm <#> (Normalize to total mapped tags: default 1e7)");
    eprintln!("\t\t-normMatrix <#> (Normalize to total tags in gene expression matrix: not used)");
    eprintln!("\t\t-quantile (quantile normalization on reported genes)");
    eprintln!("\n\tChecking read-through expression: (example: \"-upstream -1000 -L 2\")");
    eprintln!(
        "\t\t-upstream <#> (Distance upstream of each repeat to check for reads, default: 0 [off])"
    );
    eprintln!(
        "\t\t-downstream <#> (Distance downstream to each repeat to check for reads, default: 0 [off])"
    );
    eprintln!(
        "\t\t-L <#> (Only keep repeats with local enrichment greater than #, default: keep all)"
    );
    eprintln!("\n\tAnnotation:");
    eprintln!("\t\t-gwasCatalog <gwasCatalog.txt> (Find overlapping GWAS Catalog file from UCSC)");
    eprintln!();
    std::process::exit(0);
}

fn fail(msg: &str) -> ! {
    eprintln!("{}", msg);
    std::process::exit(0);
}

/// Perl's `/^[\d\.\-\e\+]+$/`: digits, dot, minus, plus (and ESC).
fn looks_numeric(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|c| c.is_ascii_digit() || matches!(c, b'.' | b'-' | b'+' | 0x1b))
}

/// The script's isNumber: `/^[-.\de\+]+$/`.
fn is_number(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|c| c.is_ascii_digit() || matches!(c, b'.' | b'-' | b'+' | b'e'))
}

#[derive(Clone)]
struct Rep {
    c: String,
    s: String,
    e: String,
    d: String,
    div: String,
    ogs: String,
    oge: String,
    len: f64,
    n: f64,
    nexons: f64,
    /// `-gwasCatalog`: the overlapping risk SNPs ("snp|trait,...")
    gwas: Option<String>,
}

/// A hash that remembers the order keys first went in.
#[derive(Default)]
struct Ordered {
    order: Vec<String>,
    live: HashMap<String, Rep>,
}

impl Ordered {
    fn insert(&mut self, k: &str, v: Rep) {
        if self.live.insert(k.to_string(), v).is_none() {
            self.order.push(k.to_string());
        }
    }
    fn keys(&self) -> Vec<String> {
        let mut seen: HashSet<&str> = HashSet::new();
        self.order
            .iter()
            .filter(|k| self.live.contains_key(*k) && seen.insert(k.as_str()))
            .cloned()
            .collect()
    }
}

struct Opts {
    level: [String; 3],
    max_div: f64,
    min_div: f64,
    min_len_p: f64,
    max_len_p: f64,
    min_len: f64,
    max_len: f64,
    p5: bool,
    p3: bool,
    og: bool,
    count: String,
    rmsk: bool,
    pause: [f64; 4],
}

struct Loader {
    tmp: Vec<String>,
    reps: Ordered,
    ids: HashMap<String, u32>,
    total: usize,
    kept: usize,
    in_memory: bool,
}

const HALF: f64 = 100.0;

impl Loader {
    fn put(&mut self, name: &str, r: Rep, code_start: &str, div: &str) {
        self.tmp.push(format!(
            "{}\t{}\t{}\t{}\t{}\tE:{}\t{}\t{}\t{}",
            name, r.c, r.s, r.e, r.d, code_start, div, r.ogs, r.oge
        ));
        if self.in_memory {
            self.reps.insert(name, r);
        }
    }

    fn unique(&mut self, name: &str) -> String {
        match self.ids.get_mut(name) {
            Some(n) => {
                let s = format!("{}-HOMER{}", name, n);
                *n += 1;
                s
            }
            None => {
                self.ids.insert(name.to_string(), 1);
                name.to_string()
            }
        }
    }

    /// readHomerRmsk: one line of a HOMER transcript/repeat file.
    fn homer_line(&mut self, raw: &str, o: &Opts) {
        if raw.trim_start().starts_with('#') {
            return;
        }
        let line = psplit(raw, '\t');
        if line.len() < 5 || !looks_numeric(line[2]) || !looks_numeric(line[3]) {
            return;
        }
        let mut rname: Vec<String> = psplit(line[0], '|').iter().map(|s| s.to_string()).collect();
        self.total += 1;
        if rname.len() > 2 {
            if let Some(i) = rname[2].find("-HOMER") {
                rname[2].truncate(i);
            }
            for k in 0..3 {
                if !o.level[k].is_empty() && o.level[k] != rname[k] {
                    return;
                }
            }
        }
        let mut div = "0".to_string();
        if line.len() > 6 {
            div = line[6].to_string();
            if o.rmsk && looks_numeric(&div) {
                let v = perl_num(&div);
                if v > o.max_div || v < o.min_div {
                    return;
                }
            }
        }
        let chr = line[1];
        let mut start = line[2].to_string();
        let mut end = line[3].to_string();
        let strand = match line[4] {
            "1" => "-",
            "0" => "+",
            s => s,
        };
        let mut og_start = start.clone();
        let mut og_end = end.clone();
        let mut og_len = perl_num(&og_end) - perl_num(&og_start);
        if line.len() > 8 && o.rmsk {
            og_start = line[7].to_string();
            og_end = line[8].to_string();
            if looks_numeric(&og_start) && looks_numeric(&og_end) {
                og_len = perl_num(&og_end) - perl_num(&og_start);
            }
        }
        if og_len < 1.0 {
            og_len = 1.0;
        }
        let length = perl_num(&end) - perl_num(&start);
        let frac = length / og_len;
        if o.rmsk && (frac < o.min_len_p || frac > o.max_len_p) {
            return;
        }
        if length < o.min_len || length > o.max_len {
            return;
        }
        if o.og {
            start = og_start.clone();
            end = og_end.clone();
        }
        if o.p5 || o.p3 {
            let mut p = if strand == "-" {
                perl_num(&end)
            } else {
                perl_num(&start)
            };
            if o.p3 {
                p = if strand == "-" {
                    perl_num(&start)
                } else {
                    perl_num(&end)
                };
            }
            start = perl_fmt(p - HALF);
            end = perl_fmt(p + HALF);
        }
        let name = self.unique(line[0]);
        self.kept += 1;
        let rep = |s: &str, e: &str, ogs: &str, oge: &str| Rep {
            c: chr.to_string(),
            s: s.to_string(),
            e: e.to_string(),
            d: strand.to_string(),
            div: div.clone(),
            ogs: ogs.to_string(),
            oge: oge.to_string(),
            len: perl_num(e) - perl_num(s),
            n: 1.0,
            nexons: 1.0,
            gwas: None,
        };
        if o.count != "genes" && o.count != "pausing" && line.len() > 5 {
            // getFeatureArray: features sorted by start, each ending where
            // the next begins
            let mut feats: Vec<(String, String)> = psplit(line[5], ',')
                .iter()
                .map(|f| {
                    let info = psplit(f, ':');
                    (
                        info.first().copied().unwrap_or("").to_string(),
                        info.get(1).copied().unwrap_or("").to_string(),
                    )
                })
                .collect();
            feats.sort_by(|a, b| {
                perl_num(&a.1)
                    .partial_cmp(&perl_num(&b.1))
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            let n = feats.len();
            let mut kept = 0;
            for i in 0..n {
                let name_f = feats[i].0.as_str();
                let keep = match o.count.as_str() {
                    "exons" => name_f.starts_with('E'),
                    "5utr" => name_f.contains("5UTR"),
                    "3utr" => name_f.contains("3UTR"),
                    "cds" => {
                        name_f.len() > 1
                            && name_f.starts_with('E')
                            && name_f[1..].bytes().all(|c| c.is_ascii_digit())
                    }
                    "introns" => name_f.starts_with('I'),
                    _ => false,
                };
                if !keep {
                    continue;
                }
                kept += 1;
                let s = feats[i].1.clone();
                let e = if i + 1 < n {
                    perl_fmt(perl_num(&feats[i + 1].1) - 1.0)
                } else {
                    end.clone()
                };
                let part = format!("{}--Part{}", name, kept);
                let r = rep(&s, &e, &start, &end);
                self.put(&part, r, &s, &div);
            }
        } else if o.count == "pausing" {
            let (st, en) = (perl_num(&start), perl_num(&end));
            let [pps, ppe, pbs, pbe] = o.pause;
            let (ps, pe, gs, ge, ogs, oge);
            if strand == "-" {
                pe = en - pps;
                ps = en - ppe;
                ge = en - pbs;
                gs = en - pbe;
                ogs = gs;
                oge = pe;
            } else {
                ps = st + pps;
                pe = st + ppe;
                gs = st + pbs;
                ge = st + pbe;
                ogs = ps;
                oge = ge;
            }
            let f = perl_fmt;
            let r1 = rep(&f(ps), &f(pe), &f(ogs), &f(oge));
            let r2 = rep(&f(gs), &f(ge), &f(ogs), &f(oge));
            self.put(&format!("{}--Part1", name), r1, &f(ps), &div);
            self.put(&format!("{}--Part2", name), r2, &f(gs), &div);
        } else {
            let r = rep(&start, &end, &og_start, &og_end);
            self.put(&name, r, &start, &div);
        }
    }

    /// readRMSKfile: one line of a UCSC rmsk table.
    fn rmsk_line(&mut self, raw: &str, o: &Opts) {
        if raw.trim_start().starts_with('#') {
            return;
        }
        self.total += 1;
        let line = psplit(raw, '\t');
        let col = |i: usize| line.get(i).copied().unwrap_or("");
        for k in 0..3 {
            if !o.level[k].is_empty() && o.level[k] != col(10 + k) {
                return;
            }
        }
        let div = perl_num(col(2)) / 1000.0;
        if div > o.max_div || div < o.min_div {
            return;
        }
        let mut start = perl_num(col(6)) + 1.0;
        let mut end = perl_num(col(7));
        let strand = col(9);
        let og_start = if strand == "-" {
            start + perl_num(col(13))
        } else {
            start - perl_num(col(13))
        };
        let og_end = end + perl_num(col(15));
        let mut og_len = og_end - og_start;
        if og_len < 1.0 {
            og_len = 1.0;
        }
        let frac = (end - start) / og_len;
        let length = end - start;
        if frac < o.min_len_p || frac > o.max_len_p || length < o.min_len || length > o.max_len {
            return;
        }
        if o.og {
            start = og_start;
            end = og_end;
        }
        if o.p5 || o.p3 {
            let mut p = if strand == "-" { end } else { start };
            if o.p3 {
                p = if strand == "-" { start } else { end };
            }
            start = p - HALF;
            end = p + HALF;
        }
        let name = self.unique(&format!("{}|{}|{}", col(10), col(11), col(12)));
        self.kept += 1;
        let div = perl_fmt(div);
        let r = Rep {
            c: col(5).to_string(),
            s: perl_fmt(start),
            e: perl_fmt(end),
            d: strand.to_string(),
            div: div.clone(),
            ogs: perl_fmt(og_start),
            oge: perl_fmt(og_end),
            len: end - start,
            n: 1.0,
            nexons: 1.0,
            gwas: None,
        };
        let s = r.s.clone();
        self.put(&name, r, &s, &div);
    }
}

/// checkFormat
fn check_format(text: &str) -> &'static str {
    let (mut homer, mut rmsk, mut gtf) = (0, 0, 0);
    for (count, l) in text.lines().enumerate() {
        let l = l.replace('\r', "");
        if !l.trim_start().starts_with('#') {
            let line = psplit(&l, '\t');
            if line.len() > 4 && line[1].starts_with("chr") {
                homer += 1;
            }
            if line.len() > 5 && line[5].starts_with("chr") {
                rmsk += 1;
            }
            if line.len() > 8 && line[8].contains("gene_id") {
                gtf += 1;
                break;
            }
        }
        if count + 1 > 20000 {
            break;
        }
    }
    if homer >= rmsk && homer >= gtf {
        "homerRmsk"
    } else if rmsk > homer && rmsk > gtf {
        "rmsk"
    } else {
        "gtf"
    }
}

/// `parseGTF.pl <file> rna`: one transcript per line with its exon and
/// intron starts.
pub(crate) fn gtf_rna_lines(gtf: &Gtf, gid: bool) -> Vec<String> {
    let genes = gene_models(gtf);
    let mut names: HashMap<String, u32> = HashMap::new();
    let mut out = Vec::new();
    for (id, g) in &genes {
        let print_id = if gid {
            gtf.gid_map.get(id).cloned().unwrap_or_default()
        } else {
            id.clone()
        };
        let name = match names.get_mut(&print_id) {
            Some(n) => {
                *n += 1;
                format!("{}-HOMER{}", print_id, n)
            }
            None => {
                names.insert(print_id.clone(), 1);
                print_id
            }
        };
        let mut l = format!("{}\t{}\t{}\t{}\t{}\t", name, g.c, g.s, g.e, g.d);
        let n = g.exons.len();
        let (ts, te) = (g.s, g.e);
        if g.d == "+" || g.d == "-" {
            let (utr_a, utr_b) = if g.d == "+" {
                ("5UTR", "3UTR")
            } else {
                ("3UTR", "5UTR")
            };
            for (i, &(s, e)) in g.exons.iter().enumerate() {
                let num = if g.d == "+" { i + 1 } else { n - i };
                if i > 0 {
                    l.push(',');
                }
                if s < ts {
                    let _ = write!(l, "E{}_{}:{}", num, utr_a, s);
                    if ts < e {
                        let _ = write!(l, ",E{}:{}", num, ts);
                        if te < e {
                            let _ = write!(l, ",E{}_{}:{}", num, utr_b, ts);
                        }
                    }
                } else if s < te {
                    let _ = write!(l, "E{}:{}", num, s);
                    if te < e {
                        let _ = write!(l, ",E{}_{}:{}", num, utr_b, ts);
                    }
                } else {
                    let _ = write!(l, "E{}_{}:{}", num, utr_b, s);
                }
                if i + 1 < n {
                    let _ = write!(l, ",I{}:{}", num, e);
                }
            }
        }
        out.push(l);
    }
    out
}

/// `bed2pos.pl`
fn bed_to_pos(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut id = 1;
    for l in text.lines() {
        let l = l.replace('\r', "");
        let line = psplit(&l, '\t');
        if line.len() < 3 {
            continue;
        }
        let first = line[0].trim_start();
        if first.starts_with("browser") || first.starts_with("track") || first.starts_with('#') {
            continue;
        }
        let mut name = id.to_string();
        let mut dir = "+";
        let mut v = "0".to_string();
        if line.len() > 3 {
            match line[3] {
                "-" => dir = "-",
                "+" | "." => dir = "+",
                n => name = n.to_string(),
            }
        } else {
            id += 1;
        }
        if line.len() > 4 && looks_numeric(line[4]) {
            v = line[4].to_string();
        }
        if line.len() > 5 {
            match line[5] {
                "+" | "." => dir = "+",
                "-" => dir = "-",
                _ => {}
            }
        }
        out.push(format!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            name,
            line[0],
            perl_fmt(perl_num(line[1]) + 1.0),
            line[2],
            dir,
            v
        ));
    }
    out
}

/// HomerConfig::readTagInfo: the total as the script shows and uses it.
fn read_tag_total(dir: &str, pc: &str) -> String {
    let path = format!("{}/tagInfo.txt", dir);
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|_| fail(&format!("Could not open {}", path)));
    let (mut p, mut t) = ("0".to_string(), "0".to_string());
    for (count, l) in text.lines().enumerate() {
        if count < 1 {
            continue;
        }
        let l = l.replace('\r', "");
        let line = psplit(&l, '\t');
        if count == 1 || line.first() == Some(&"genome") {
            p = line.get(1).copied().unwrap_or("").to_string();
            t = line.get(2).copied().unwrap_or("").to_string();
        }
    }
    let pcv = perl_num(pc);
    if pcv == 1.0 {
        t = p;
    } else if pcv > 1.0 {
        if let Ok(dist) = std::fs::read_to_string(format!("{}/tagCountDistribution.txt", dir)) {
            let mut total = 0.0;
            for (count, l) in dist.lines().enumerate() {
                if count == 0 {
                    continue;
                }
                let l = l.replace('\r', "");
                let line = psplit(&l, '\t');
                total += perl_num(line.get(1).copied().unwrap_or(""));
                if line.first() == Some(&pc) {
                    break;
                }
            }
            t = perl_fmt(perl_num(&t) * total);
        }
    }
    t
}

/// `getPeakTags <file> <dir> -fixed -count -strand .. -tagAdjust 0 -tbp ..`
/// as the script reads it back: counts to two decimals, by name.
fn count_reads(lines: &[String], dir: &str, strand: u8, tbp: f32) -> Vec<(String, f64)> {
    let mut text = lines.join("\n");
    text.push('\n');
    let mut peaks = PeakLibrary::from_text(&text);
    let mut tags = TagSet::open(dir, false).unwrap_or_else(|e| fail(&format!("!!! {}", e)));
    tags.maxtbp = tbp;
    tags.set_tag_adjust(0);
    peaks.set_tag_size_fixed(0, 0);
    let counts = peaks.count_tags(&mut tags, strand, None);
    peaks
        .peaks
        .iter()
        .zip(&counts.values)
        .map(|(p, v)| (p.name.clone(), format!("{:.2}", v).parse().unwrap_or(0.0)))
        .collect()
}

/// repositionFile: the region just upstream or downstream of each entry.
fn reposition(lines: &[String], upstream: f64, downstream: f64) -> Vec<String> {
    lines
        .iter()
        .map(|l| {
            let line = psplit(l, '\t');
            let (s0, e0) = (perl_num(line[2]), perl_num(line[3]));
            let minus = line[4] == "-";
            let (mut start, mut end) = (0.0, 0.0);
            if upstream != 0.0 {
                start = if minus { e0 } else { s0 };
                end = if minus {
                    start - upstream
                } else {
                    start + upstream
                };
            } else if downstream != 0.0 {
                start = if minus { s0 } else { e0 };
                end = if minus {
                    start - downstream
                } else {
                    start + downstream
                };
            }
            if start > end {
                std::mem::swap(&mut start, &mut end);
            }
            format!(
                "{}\t{}\t{}\t{}\t{}",
                line[0],
                line[1],
                perl_fmt(start),
                perl_fmt(end),
                line[4]
            )
        })
        .collect()
}

/// Statistics::quantileNorm over rows of samples.
fn quantile_norm(matrix: &mut [Vec<f64>]) {
    if matrix.is_empty() {
        return;
    }
    let ns = matrix[0].len();
    let ng = matrix.len();
    let desc = |a: &f64, b: &f64| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal);
    let mut sorted: Vec<Vec<f64>> = (0..ns)
        .map(|j| {
            let mut col: Vec<f64> = matrix.iter().map(|r| r[j]).collect();
            col.sort_by(desc);
            col
        })
        .collect();
    let model: Vec<f64> = (0..ng)
        .map(|i| sorted.iter().map(|c| c[i]).sum::<f64>() / ns as f64)
        .collect();
    for (j, _) in sorted.iter_mut().enumerate() {
        let mut genes: Vec<usize> = (0..ng).collect();
        genes.sort_by(|&a, &b| desc(&matrix[a][j], &matrix[b][j]));
        for (rank, &g) in genes.iter().enumerate() {
            matrix[g][j] = model[rank];
        }
    }
}

/// A small generator for the jitter of -log and -sqrt.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Strip `--Part<digits>` from the end; the digits if it was there.
fn strip_part(id: &str) -> (String, Option<String>) {
    if let Some(i) = id.rfind("--Part") {
        let tail = &id[i + 6..];
        if tail.bytes().all(|c| c.is_ascii_digit()) {
            return (id[..i].to_string(), Some(tail.to_string()));
        }
    }
    (id.to_string(), None)
}

fn strip_homer_end(id: &str) -> String {
    // s/\-HOMER\d*$//  (leftmost match)
    let mut from = 0;
    while let Some(i) = id[from..].find("-HOMER") {
        let at = from + i;
        if id[at + 6..].bytes().all(|c| c.is_ascii_digit()) {
            return id[..at].to_string();
        }
        from = at + 1;
    }
    id.to_string()
}

/// The `analyzeRepeats.pl` command.
/// The first `max` lines of a file, as `str::lines` splits them (a
/// missing file has none).
fn each_line(path: &str, max: usize, mut f: impl FnMut(&str)) {
    use std::io::BufRead;
    let Ok(file) = std::fs::File::open(path) else {
        return;
    };
    let mut rd = io::BufReader::with_capacity(1 << 20, file);
    let mut buf = Vec::new();
    let mut n = 0;
    while n < max {
        buf.clear();
        match rd.read_until(b'\n', &mut buf) {
            Ok(0) | Err(_) => break,
            Ok(_) => {}
        }
        if buf.last() == Some(&b'\n') {
            buf.pop();
            if buf.last() == Some(&b'\r') {
                buf.pop();
            }
        }
        f(&String::from_utf8_lossy(&buf));
        n += 1;
    }
}

/// A scratch file name in the working directory, as HOMER makes them.
fn scratch_name(tag: &str) -> String {
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    format!("{}.{}.{}.tmp", std::process::id(), t, tag)
}

/// annotateGWAS: each entry gets the risk SNPs ("snp|trait") of the
/// `mergePeaks -d given` group it falls in (homer-rs runs its own mergePeaks).
fn annotate_gwas(reps: &mut Ordered, catalog: &str) {
    eprintln!("\tChecking for GWAS risk SNP overlap");
    let bytes = std::fs::read(catalog).unwrap_or_default();
    let text = String::from_utf8_lossy(&bytes);
    let mut gwas: HashMap<String, String> = HashMap::new();
    let mut snp_file = String::new();
    for (n, l) in text.lines().enumerate() {
        let l = l.replace('\r', "");
        let line = psplit(&l, '\t');
        let col = |i: usize| line.get(i).copied().unwrap_or("");
        let id = format!("gwas{}", n + 1);
        let _ = writeln!(snp_file, "{}\t{}\t{}\t{}\t+", id, col(1), col(2), col(3));
        gwas.insert(id, format!("{}|{}", col(4), col(10)));
    }
    let mut rep_file = String::new();
    for k in reps.keys() {
        let r = &reps.live[&k];
        let _ = writeln!(rep_file, "{}\t{}\t{}\t{}\t{}", k, r.c, r.s, r.e, r.d);
    }
    let (f1, f2) = (scratch_name("2"), scratch_name("1"));
    let merged = (|| {
        std::fs::write(&f1, &rep_file).ok()?;
        std::fs::write(&f2, &snp_file).ok()?;
        let exe = std::env::current_exe().ok()?;
        std::process::Command::new(exe)
            .args(["mergePeaks", "-d", "given", &f1, &f2])
            .stderr(std::process::Stdio::null())
            .output()
            .ok()
    })();
    let _ = std::fs::remove_file(&f1);
    let _ = std::fs::remove_file(&f2);
    let Some(merged) = merged else { return };
    let text = String::from_utf8_lossy(&merged.stdout);
    for l in text.lines() {
        let l = l.replace('\r', "");
        let line = psplit(&l, '\t');
        if line.len() < 10 {
            continue;
        }
        let snps = psplit(line[9], ',');
        for pid in psplit(line[8], ',') {
            let Some(r) = reps.live.get_mut(pid) else {
                continue;
            };
            for sid in &snps {
                let Some(str) = gwas.get(*sid) else { continue };
                match &mut r.gwas {
                    None => r.gwas = Some(str.clone()),
                    Some(g) => {
                        g.push(',');
                        g.push_str(str);
                    }
                }
            }
        }
    }
}

/// removeAccVersion.pl on one ID.
fn remove_acc_version(id: &str) -> String {
    let b = id.as_bytes();
    let strip_ver = |s: &str| -> String {
        // s/\.\d+$//
        let t = s.trim_end_matches(|c: char| c.is_ascii_digit());
        if t.len() < s.len() && t.ends_with('.') {
            t[..t.len() - 1].to_string()
        } else {
            s.to_string()
        }
    };
    let ver_at = |k: usize| b.len() > k + 1 && b[k] == b'.' && b[k + 1].is_ascii_digit();
    // /^..\.\d+\.\d+$/ (or with three letters)
    let two_vers = |k: usize| {
        let rest = &id[k + 1..];
        match rest.split_once('.') {
            Some((a, c)) => {
                !a.is_empty()
                    && !c.is_empty()
                    && a.bytes().all(|x| x.is_ascii_digit())
                    && c.bytes().all(|x| x.is_ascii_digit())
            }
            None => false,
        }
    };
    if let Some(rest) = id.strip_prefix("transcript:") {
        let has_t = rest.as_bytes().windows(4).any(|w| {
            w[0] == b'_' && w[1] == b'T' && w[2].is_ascii_digit() && w[3].is_ascii_digit()
        });
        if has_t {
            let mut s = rest.strip_prefix("gene:").unwrap_or(rest).to_string();
            let sb = s.as_bytes();
            let n = sb.len();
            if n >= 4
                && sb[n - 4] == b'_'
                && sb[n - 3] == b'T'
                && sb[n - 2].is_ascii_digit()
                && sb[n - 1].is_ascii_digit()
            {
                s.truncate(n - 4);
            }
            return s;
        }
    }
    // Perl's `.` matches one character (not a newline)
    let char_end = |k: usize| id.char_indices().nth(k).map(|(i, _)| i);
    for k in [2usize, 3] {
        if let Some(at) = char_end(k) {
            if id[..at].chars().all(|c| c != '\n') && ver_at(at) {
                return if two_vers(at) {
                    strip_ver(id)
                } else {
                    id.to_string()
                };
            }
        }
    }
    strip_ver(id)
}

/// s/-HOMER\d+// (the first match)
fn strip_homer_first(id: &str) -> String {
    strip_first_tag(id, "-HOMER")
}

fn strip_first_tag(id: &str, tag: &str) -> String {
    let mut from = 0;
    while let Some(p) = id[from..].find(tag) {
        let at = from + p;
        let digits = id[at + tag.len()..]
            .bytes()
            .take_while(|c| c.is_ascii_digit())
            .count();
        if digits > 0 {
            let mut s = id.to_string();
            s.replace_range(at..at + tag.len() + digits, "");
            return s;
        }
        from = at + 1;
    }
    id.to_string()
}

/// `addGeneAnnotation.pl <ids> <organism> no` as printExpression reads it:
/// (gene ID, original ID, the gene's row of `<org>.description`) for each
/// ID that `<org>2gene.tsv` knows (convertIDs.pl / genericConvertIDs.pl).
pub(crate) fn add_gene_annotation(ids: &[String], org: &str) -> Vec<(String, String, Vec<String>)> {
    let Some(conv_file) = crate::homerdata::accession_file(&format!("{}2gene.tsv", org)) else {
        return Vec::new();
    };
    let Ok(conv_bytes) = std::fs::read(&conv_file) else {
        return Vec::new();
    };
    // the lookups: the version-less ID, and that without -Dup#/-HOMER#
    let mut lookups: Vec<(String, String, String)> = Vec::new();
    let mut wanted: HashSet<String> = HashSet::new();
    for id in ids {
        if id.is_empty() {
            continue;
        }
        let first = psplit(id, '\t').first().copied().unwrap_or("").to_string();
        let acc = remove_acc_version(&first);
        let acc = acc.trim_end().to_string();
        let nodup = strip_homer_first(&strip_first_tag(&acc, "-Dup"));
        wanted.insert(acc.clone());
        wanted.insert(nodup.clone());
        lookups.push((acc, nodup, id.clone()));
    }
    let mut conv: HashMap<String, String> = HashMap::new();
    for l in String::from_utf8_lossy(&conv_bytes).lines() {
        let mut f = l.split('\t');
        let (Some(a), Some(b)) = (f.next(), f.next()) else {
            continue;
        };
        let b = b.trim_end_matches('\r');
        let a = a.trim_end_matches('\r');
        if a.is_empty() || b.is_empty() || !wanted.contains(a) {
            continue;
        }
        conv.insert(a.to_string(), b.to_string());
    }
    drop(conv_bytes);
    let mut found: Vec<(String, String)> = Vec::new();
    let mut genes: HashSet<String> = HashSet::new();
    for (acc, nodup, id) in lookups {
        let Some(g) = conv.get(&acc).or_else(|| conv.get(&nodup)) else {
            continue;
        };
        genes.insert(g.clone());
        found.push((g.clone(), id));
    }
    let mut data: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(desc) = crate::homerdata::accession_file(&format!("{}.description", org))
        .and_then(|p| std::fs::read(p).ok())
    {
        for l in String::from_utf8_lossy(&desc).lines() {
            let l = l.replace('\r', "");
            let f = psplit(&l, '\t');
            if f.is_empty() || !genes.contains(f[0]) {
                continue;
            }
            data.insert(
                f[0].to_string(),
                f[1..].iter().map(|s| s.to_string()).collect(),
            );
        }
    }
    found
        .into_iter()
        .map(|(g, id)| {
            let d = data.get(&g).cloned().unwrap_or_default();
            (g, id, d)
        })
        .collect()
}

pub fn analyze_repeats_cmd(args: &[String]) {
    if args.len() < 2 {
        usage();
    }
    let mut o = Opts {
        level: [String::new(), String::new(), String::new()],
        max_div: 1e20,
        min_div: -1e20,
        min_len_p: -1e10,
        max_len_p: 1e10,
        min_len: -1e20,
        max_len: 1e20,
        p5: false,
        p3: false,
        og: false,
        count: "genes".into(),
        rmsk: false,
        pause: [-50.0, 200.0, 200.0, 5000.0],
    };
    let pause_pseudo = 0.005f64;
    let mut upstream = "0".to_string();
    let mut downstream = "0".to_string();
    let mut local_fold = 0.0f64;
    let mut condense = 1;
    let mut condense_genes = false;
    let mut condense_parts = true;
    let mut parts = false;
    let mut gid = false;
    let mut gtf_fmt = GtfFormat::Gtf;
    let mut gwas_catalog = String::new();
    let mut quantile = false;
    let (mut log_flag, mut sqrt_flag) = (false, false);
    let mut tbp = "0".to_string();
    let mut count_strand = "both".to_string();
    let mut chosen_format = String::new();
    let mut tag_dirs: Vec<String> = Vec::new();
    let (mut rpkm, mut tpm, mut no_norm) = (false, false, false);
    let mut adv_norm: Option<crate::deseq2::Method> = None;
    let mut norm_total = "10000000".to_string();
    let mut norm_matrix = "0".to_string();
    let mut min_exp = -1e20f64;
    let input = args[0].clone();
    let mut genome = args[1].clone();
    let cmd = format!("analyzeRepeats.pl {}", args.join(" "));
    let mut i = 2;
    while i < args.len() {
        let a = args[i].as_str();
        let mut val = || {
            i += 1;
            args.get(i).cloned().unwrap_or_else(|| usage())
        };
        match a {
            "-L1" => o.level[0] = val(),
            "-L2" => o.level[1] = val(),
            "-L3" => o.level[2] = val(),
            "-pausingOptions" => {
                eprintln!("\n\tPausing Options (use with \"-count pausing\"):");
                eprintln!(
                    "\t\t-pPromoterStart <#> (start of promoter region relative to TSS, default: -50)"
                );
                eprintln!(
                    "\t\t-pPromoterEnd <#> (end of promoter region relative to TSS, default: 200)"
                );
                eprintln!(
                    "\t\t-pBodyStart <#> (start of gene body region relative to TSS, default: 200)"
                );
                eprintln!(
                    "\t\t-pBodyEnd <#> (end of gene body region relative to TSS, default: 5000)"
                );
                eprintln!(
                    "\t\t-pPsuedoRatio <#> (Reads per bp [pseudo count] for ratio calculation, default: 0.005)"
                );
                std::process::exit(0);
            }
            "-gid" => gid = true,
            "-rlog" | "-vst" => {
                eprintln!("\tNormalizing with {} (DESeq2, computed by homer-rs)", a);
                no_norm = true;
                adv_norm = Some(if a == "-rlog" {
                    crate::deseq2::Method::Rlog
                } else {
                    crate::deseq2::Method::Vst
                });
            }
            "-gff" => gtf_fmt = GtfFormat::Gff,
            "-gff3" => gtf_fmt = GtfFormat::Gff3,
            "-gwasCatalog" => gwas_catalog = val(),
            "-5p" => o.p5 = true,
            "-3p" => o.p3 = true,
            "-og" => o.og = true,
            "-pPromoterStart" => o.pause[0] = perl_num(&val()),
            "-pPromoterEnd" => o.pause[1] = perl_num(&val()),
            "-pBodyStart" => o.pause[2] = perl_num(&val()),
            "-pBodyEnd" => o.pause[3] = perl_num(&val()),
            "-cpu" => {
                val();
            }
            "-rmsk" => o.rmsk = true,
            "-minLength" => o.min_len = perl_num(&val()),
            "-maxLength" => o.max_len = perl_num(&val()),
            "-minLengthP" => o.min_len_p = perl_num(&val()),
            "-maxLengthP" => o.max_len_p = perl_num(&val()),
            "-maxdiv" => o.max_div = perl_num(&val()),
            "-mindiv" => o.min_div = perl_num(&val()),
            "-condenseGenes" => condense_genes = true,
            "-quantile" => quantile = true,
            "-format" => chosen_format = val(),
            "-count" => {
                o.count = val();
                parts = match o.count.as_str() {
                    "genes" => false,
                    "exons" | "introns" | "3utr" | "5utr" | "cds" | "pausing" => true,
                    c => fail(&format!("!!! -count {} is not a valid option!", c)),
                };
            }
            "-upstream" => upstream = val(),
            "-downstream" => downstream = val(),
            "-noCondensing" => condense = 0,
            "-noCondensingParts" => condense_parts = false,
            "-condenseL1" => condense = 1,
            "-condenseL2" => condense = 2,
            "-condenseL3" => condense = 3,
            "-L" => local_fold = perl_num(&val()),
            "-rpkm" | "-fpkm" => {
                rpkm = true;
                norm_total = "1000000".into();
            }
            "-tpm" => {
                tpm = true;
                norm_total = "1000000".into();
            }
            "-norm" => norm_total = val(),
            "-normMatrix" => norm_matrix = val(),
            "-min" => min_exp = perl_num(&val()),
            "-noadj" | "-raw" => no_norm = true,
            "-log" | "-log2" => log_flag = true,
            "-sqrt" => sqrt_flag = true,
            "-tbp" | "-pc" => tbp = val(),
            "-strand" => {
                count_strand = val();
                if !matches!(count_strand.as_str(), "-" | "+" | "both") {
                    fail(&format!(
                        "!!! Invalid option for -strand <+|-|both>: \"{}\"",
                        count_strand
                    ));
                }
            }
            "-dfile" => {
                let f = val();
                eprintln!("\tAdding Tag Directories:");
                for l in std::fs::read_to_string(&f).unwrap_or_default().lines() {
                    let l = l.replace('\r', "");
                    let d = psplit(&l, '\t').first().copied().unwrap_or("").to_string();
                    eprintln!("\t\t{}", d);
                    tag_dirs.push(d);
                }
            }
            "-d" => {
                eprintln!("\tTag Directories:");
                while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                    i += 1;
                    tag_dirs.push(args[i].clone());
                    eprintln!("\t\t{}", args[i]);
                }
            }
            _ => {
                eprintln!("!!! Option \"{}\" not recognized...", a);
                usage();
            }
        }
        i += 1;
    }
    if genome.ends_with('\r') {
        genome.pop();
    }
    // the genome: an installed HOMER package, "none", or else an organism name
    let package = crate::homerdata::genome_package(&genome);
    let organism = match &package {
        Some(p) => p.organism.clone(),
        None if genome == "none" => "unknown".to_string(),
        None => {
            eprintln!("\tCan't find genome \"{}\"...", genome);
            eprintln!(
                "\t\tAssuming {} is the name of the orgaism (or use \"none\")",
                genome
            );
            std::mem::replace(&mut genome, "none".into())
        }
    };

    // ---- the annotation ----
    let mut inputs: Vec<String> = Vec::new();
    let meta = std::fs::metadata(&input);
    if meta.as_ref().map(|m| m.is_dir()).unwrap_or(false) {
        let mut names: Vec<String> = std::fs::read_dir(&input)
            .map(|d| {
                d.flatten()
                    .map(|e| e.file_name().to_string_lossy().to_string())
                    .filter(|n| n.contains("rmsk"))
                    .collect()
            })
            .unwrap_or_default();
        names.sort();
        inputs = names
            .into_iter()
            .map(|n| format!("{}/{}", input, n))
            .collect();
        o.rmsk = true;
    } else if meta.as_ref().map(|m| m.is_file()).unwrap_or(false) {
        inputs.push(input.clone());
    } else {
        let kind = if input == "repeat" {
            "repeats"
        } else {
            input.as_str()
        };
        if kind == "repeats" {
            o.rmsk = true;
        }
        if !matches!(kind, "repeats" | "rna" | "miRNA") {
            fail(&format!(
                "!!! What is input \"{}\"?? Not recognized...",
                input
            ));
        }
        // HOMER's packaged annotation: <genome dir>/<genome>.<rna|repeats|miRNA>
        let Some(p) = &package else {
            fail(
                "!!! Can't use \"repeats\", \"rna\", or \"miRNA\" as input file if you don't use a valid homer genome",
            )
        };
        let f = p.file(kind).to_string_lossy().into_owned();
        if !std::path::Path::new(&f).is_file() {
            eprintln!(
                "!!! Cannot find file \"{}\" - likely a configuration error",
                f
            );
        }
        inputs.push(f);
    }
    let mut ld = Loader {
        tmp: Vec::new(),
        reps: Ordered::default(),
        ids: HashMap::new(),
        total: 0,
        kept: 0,
        in_memory: !tag_dirs.is_empty() || !gwas_catalog.is_empty(),
    };
    let mut gtf_table: Option<Gtf> = None;
    for f in &inputs {
        // checkFormat looks at the first 20,000 lines; the big repeat
        // tables are then read line by line
        let mut head = String::new();
        each_line(f, 20001, |l| {
            head.push_str(l);
            head.push('\n');
        });
        let mut format = check_format(&head).to_string();
        drop(head);
        eprintln!("\tInput file format: {}", format);
        if !chosen_format.is_empty() {
            format = chosen_format.clone();
        }
        match format.as_str() {
            "bed" => {
                eprintln!("\tInitial format set to BED");
                let bytes = std::fs::read(f).unwrap_or_default();
                for l in bed_to_pos(&String::from_utf8_lossy(&bytes)) {
                    ld.homer_line(&l, &o);
                }
            }
            "gtf" => {
                let gtf =
                    read_gtf_fmt(f, gid, gtf_fmt).unwrap_or_else(|e| fail(&format!("!!! {}", e)));
                for l in gtf_rna_lines(&gtf, gid) {
                    ld.homer_line(&l, &o);
                }
                gtf_table = Some(gtf);
            }
            "rmsk" => each_line(f, usize::MAX, |l| ld.rmsk_line(l, &o)),
            "homerRmsk" => {
                if o.rmsk {
                    eprintln!("\t\tWill filter repeats based on parameters...");
                }
                each_line(f, usize::MAX, |l| ld.homer_line(l, &o));
            }
            _ => {}
        }
    }
    eprintln!(
        "\tFiltering based on repeat parameters: kept {} of {}",
        ld.kept, ld.total
    );
    let use_gwas = !gwas_catalog.is_empty();
    if use_gwas {
        annotate_gwas(&mut ld.reps, &gwas_catalog);
    }
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    if tag_dirs.is_empty() {
        let _ = writeln!(
            out,
            "RepeatID (cmd={})\tchr\tstart\tend\tstrand\tCode\tDivergence\tFullStart\tFullEnd{}",
            cmd,
            if use_gwas { "\tGWAS Risk SNPs" } else { "" }
        );
        for l in &ld.tmp {
            let l = l.replace('\r', "");
            if use_gwas {
                let name = psplit(&l, '\t').first().copied().unwrap_or("");
                let g = ld
                    .reps
                    .live
                    .get(name)
                    .and_then(|r| r.gwas.as_deref())
                    .unwrap_or("");
                let _ = writeln!(out, "{}\t{}", l, g);
            } else {
                let _ = writeln!(out, "{}", l);
            }
        }
        let _ = out.flush();
        return;
    }

    // ---- read counts ----
    let strand = match count_strand.as_str() {
        "+" => 0,
        "-" => 1,
        _ => STRAND_BOTH,
    };
    let tbp_v = perl_num(&tbp) as f32;
    let (up_v, down_v) = (perl_num(&upstream), perl_num(&downstream));
    let use_up = upstream != "0";
    let use_down = downstream != "0";
    let mut index_size = 1 + use_up as usize + use_down as usize;
    let up_lines = if use_up {
        reposition(&ld.tmp, up_v, 0.0)
    } else {
        Vec::new()
    };
    let down_lines = if use_down {
        reposition(&ld.tmp, 0.0, down_v)
    } else {
        Vec::new()
    };
    let mut reps = ld.reps;
    let mut exp: HashMap<String, Vec<f64>> = HashMap::new();
    let mut tag_totals: Vec<String> = Vec::new();
    let mut matrix_totals: Vec<f64> = Vec::new();
    let mut cur_index = 0usize;
    for dir in &tag_dirs {
        eprintln!("\tCalculating read coverage for {}", dir);
        tag_totals.push(read_tag_total(dir, &tbp));
        let mut mtotal = 0.0;
        for (name, v) in count_reads(&ld.tmp, dir, strand, tbp_v) {
            mtotal += v;
            exp.entry(name).or_default().push(v);
        }
        let local_index = cur_index;
        cur_index += 1;
        for (flag, lines, dist, what) in [
            (use_up, &up_lines, up_v, "upstream"),
            (use_down, &down_lines, down_v, "downstream"),
        ] {
            if !flag {
                continue;
            }
            eprintln!("\t\tChecking {} read coverage", what);
            let local_length = dist.abs();
            for (name, mut v) in count_reads(lines, dir, strand, tbp_v) {
                let Some(e) = exp.get_mut(&name) else {
                    eprintln!(
                        "!!! Something is wrong - can't find {} during {} calculation",
                        name, what
                    );
                    continue;
                };
                let len = reps.live.get(&name).map(|r| r.len).unwrap_or(0.0);
                let own = e.get(local_index).copied().unwrap_or(0.0);
                if v < 1.0 {
                    v = 1.0;
                }
                e.push((own / len) / (v / local_length));
            }
            cur_index += 1;
        }
        matrix_totals.push(mtotal);
    }
    let [pps, ppe, pbs, pbe] = o.pause;
    let (plen, glen) = (ppe - pps, pbe - pbs);
    let get = |exp: &HashMap<String, Vec<f64>>, k: &str, i: usize| {
        exp.get(k).and_then(|v| v.get(i)).copied().unwrap_or(0.0)
    };
    if o.count == "pausing" {
        let points = tag_dirs.len() * index_size;
        for oid in reps.keys() {
            let (id, part) = strip_part(&oid);
            if part.as_deref() != Some("1") {
                if part.is_none() {
                    eprintln!("Problem with IDs: '{}'", id);
                }
                continue;
            }
            let (k1, k2) = (format!("{}--Part1", id), format!("{}--Part2", id));
            let mut pausing = Vec::new();
            for i in 0..points {
                let cp = get(&exp, &k1, i);
                let cg = get(&exp, &k2, i);
                let ratio = ((cp / plen) + pause_pseudo) / ((cg / glen) + pause_pseudo);
                pausing.extend([ratio, cp, cg]);
            }
            let mut r = reps.live[&oid].clone();
            r.s = r.ogs.clone();
            r.e = r.oge.clone();
            reps.insert(&id, r);
            exp.insert(id, pausing);
            for k in [k1, k2] {
                reps.live.remove(&k);
                exp.remove(&k);
            }
        }
        index_size += 2;
    } else if parts && condense_parts {
        let points = tag_dirs.len() * index_size;
        for oid in reps.keys() {
            let (id, part) = strip_part(&oid);
            if part.is_none() {
                continue;
            }
            let old = reps.live.remove(&oid).expect("part");
            let old_exp = exp.remove(&oid).unwrap_or_default();
            if let Some(r) = reps.live.get_mut(&id) {
                r.nexons += old.nexons;
                r.len += old.len;
                r.div = perl_fmt(perl_num(&r.div) + perl_num(&old.div));
                let e = exp.entry(id).or_default();
                e.resize(points.max(e.len()), 0.0);
                for i in 0..points {
                    e[i] += old_exp.get(i).copied().unwrap_or(0.0);
                }
            } else {
                let mut r = old;
                r.s = r.ogs.clone();
                r.e = r.oge.clone();
                reps.insert(&id, r);
                exp.insert(id, old_exp);
            }
        }
        for r in reps.live.values_mut() {
            r.div = perl_fmt(perl_num(&r.div) / r.nexons);
        }
    }
    if condense > 0 {
        let points = tag_dirs.len() * index_size;
        for oid in reps.keys() {
            let mut id = strip_homer_end(&oid);
            if condense > 1 {
                // s/^.+?\|//
                if let Some(i) = id
                    .char_indices()
                    .skip(1)
                    .find(|&(_, c)| c == '|')
                    .map(|x| x.0)
                {
                    id = id[i + 1..].to_string();
                }
            }
            if condense == 2 {
                // s/\|.+?$//
                if let Some(i) = id.find('|').filter(|&i| i + 1 < id.len()) {
                    id.truncate(i);
                }
            }
            if oid == id {
                continue;
            }
            let old = reps.live.remove(&oid).expect("entry");
            let old_exp = exp.remove(&oid).unwrap_or_default();
            if let Some(r) = reps.live.get_mut(&id) {
                r.n += old.n;
                r.len += old.len;
                r.div = perl_fmt(perl_num(&r.div) + perl_num(&old.div));
                let e = exp.entry(id).or_default();
                e.resize(points.max(e.len()), 0.0);
                let (mut pre, mut new) = (0.0, 0.0);
                for i in 0..points {
                    let v = old_exp.get(i).copied().unwrap_or(0.0);
                    pre += e[i];
                    new += v;
                    e[i] += v;
                }
                if new > pre {
                    r.s = old.s;
                    r.e = old.e;
                    r.c = old.c;
                }
            } else {
                reps.insert(&id, old);
                exp.insert(id, old_exp);
            }
        }
        for (k, r) in reps.live.iter_mut() {
            r.len /= r.n;
            if is_number(&r.div) {
                r.div = perl_fmt(perl_num(&r.div) / r.n);
            }
            if o.count == "pausing" {
                if let Some(e) = exp.get_mut(k) {
                    let mut i = 0;
                    while i + 2 < e.len() && i < points {
                        e[i] =
                            ((e[i + 1] / plen) + pause_pseudo) / ((e[i + 2] / glen) + pause_pseudo);
                        i += 3;
                    }
                }
            }
        }
    }

    // ---- normalization ----
    let mut rng = Rng(std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(88172645463325252)
        | 1);
    let keys = reps.keys();
    let mut headers: Vec<String> = Vec::new();
    let nm = perl_num(&norm_matrix);
    for (i, dir) in tag_dirs.iter().enumerate() {
        let mut scale = 1.0;
        if !no_norm {
            eprintln!("\t\tNormalizing...");
            if nm > 0.0 {
                if matrix_totals[i] > 0.0 {
                    scale = nm / matrix_totals[i];
                } else {
                    eprintln!(
                        "!!! Warning: Total of {} reads found for {}",
                        perl_fmt(matrix_totals[i]),
                        dir
                    );
                }
            } else if perl_num(&tag_totals[i]) > 0.0 {
                scale = perl_num(&norm_total) / perl_num(&tag_totals[i]);
            } else {
                eprintln!(
                    "!!! Warning: Total of {} reads found for {}",
                    tag_totals[i], dir
                );
            }
        }
        let hname = if no_norm {
            format!("{} ({} total)", dir, tag_totals[i])
        } else if tpm {
            format!("{} TPM", dir)
        } else if rpkm {
            format!("{} FPKM", dir)
        } else if nm > 0.0 {
            format!(
                "{} reads normalized to {} per column ({:.2})",
                dir, norm_matrix, scale
            )
        } else {
            format!(
                "{} reads normalized to {} mapped reads ({:.2})",
                dir, norm_total, scale
            )
        };
        let indices: Vec<usize> = if o.count == "pausing" {
            vec![i * index_size + 1, i * index_size + 2]
        } else {
            vec![i * index_size]
        };
        for (z, &index) in indices.iter().enumerate() {
            let mut ttotal = 0.0;
            for k in &keys {
                let Some(e) = exp.get_mut(k) else {
                    eprintln!("missing {}...", k);
                    continue;
                };
                if e.len() <= index {
                    e.resize(index + 1, 0.0);
                }
                if no_norm {
                    continue;
                }
                let mut len = reps.live[k].len;
                if tpm {
                    if len < 1.0 {
                        eprintln!("Transcript {} has length less than 1!!!", k);
                    } else {
                        e[index] /= len;
                        ttotal += e[index];
                    }
                } else if rpkm {
                    e[index] *= scale;
                    if o.count == "pausing" {
                        len = if z == 0 { plen } else { glen };
                    }
                    if len < 1.0 {
                        eprintln!("Transcript {} has length less than 1!!!", k);
                    } else {
                        e[index] *= 1000.0 / len;
                    }
                } else {
                    e[index] *= scale;
                    if sqrt_flag {
                        e[index] += rng.next() * scale;
                    }
                    if log_flag {
                        e[index] += 1.0 + rng.next() * scale;
                    }
                }
            }
            for k in &keys {
                let Some(e) = exp.get_mut(k) else { continue };
                if tpm && ttotal > 0.0 {
                    e[index] *= 1e6 / ttotal;
                }
                if sqrt_flag {
                    e[index] = e[index].sqrt();
                }
                if log_flag {
                    e[index] = e[index].ln() / 2.0f64.ln();
                }
            }
        }
        if o.count == "pausing" {
            headers.push(format!("{} Pausing Ratio", dir));
            headers.push(format!(
                "{} Promoter Reads ({},{})",
                dir,
                perl_fmt(pps),
                perl_fmt(ppe)
            ));
            headers.push(format!(
                "{} GeneBody Reads ({},{})",
                dir,
                perl_fmt(pbs),
                perl_fmt(pbe)
            ));
        } else {
            headers.push(hname);
        }
        if use_up {
            headers.push(format!(
                "{} Readthrough Enrichment (vs. upstream {})",
                dir, upstream
            ));
        }
        if use_down {
            headers.push(format!(
                "{} Readthrough Enrichment (vs. downstream {})",
                dir, downstream
            ));
        }
    }
    eprintln!("\tPrinting output");

    // ---- annotation and gene-level choice ----
    let mut ann: HashMap<String, String> = HashMap::new();
    let mut map_order: Vec<String> = Vec::new();
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    let mut valid: HashSet<String> = HashSet::new();
    if let Some(gtf) = &gtf_table {
        for id in &gtf.table_ids {
            let r = &gtf.table[id];
            let typ = if r.gene_type.is_empty() {
                &r.gene_biotype
            } else {
                &r.gene_type
            };
            let s = format!(
                "{}|{}|{}|{}|{}",
                r.gene_name, r.transcript_name, r.gene_id, r.transcript_id, typ
            );
            ann.insert(id.clone(), s.clone());
            ann.insert(r.gene_id.clone(), s.clone());
            ann.insert(r.transcript_id.clone(), s);
            if !map.contains_key(&r.gene_id) {
                map_order.push(r.gene_id.clone());
            }
            map.entry(r.gene_id.clone()).or_default().push(id.clone());
        }
    }
    // HOMER, told the genome is "none", maps every ID to itself here, GTF
    // or not, so -condenseGenes keeps each transcript. (It reads the IDs
    // back from a file it has not flushed, so its last few KB of IDs are
    // missing there; homer-rs keeps them all.)
    if organism == "unknown" {
        for k in &keys {
            let id = strip_homer_first(k);
            if !map.contains_key(&id) {
                map_order.push(id.clone());
            }
            map.insert(id.clone(), vec![id]);
        }
    } else if organism != "unknown" && !organism.is_empty() && organism != "null" {
        // addGeneAnnotation.pl: the organism's gene table for IDs the GTF
        // did not annotate
        let ids: Vec<String> = keys.iter().map(|k| strip_homer_first(k)).collect();
        for (g, orig, d) in add_gene_annotation(&ids, &organism) {
            if ann.contains_key(&orig) {
                continue;
            }
            let mut line: Vec<&str> = vec![g.as_str(), orig.as_str()];
            line.extend(d.iter().map(|s| s.as_str()));
            while line.last().is_some_and(|s| s.is_empty()) {
                line.pop();
            }
            if line.len() < 10 || line[5].is_empty() {
                ann.insert(orig.clone(), String::new());
            } else {
                let a = format!(
                    "{}|{}|{}|{}|{}",
                    line[5],
                    line[6],
                    line[7],
                    line[8],
                    line.get(10).copied().unwrap_or("")
                );
                ann.insert(orig.clone(), a);
                if !map.contains_key(&g) {
                    map_order.push(g.clone());
                }
                map.entry(g.clone()).or_default().push(orig.clone());
            }
        }
    }
    if condense_genes {
        for g in &map_order {
            let mut best: Option<&String> = None;
            let mut best_exp = -1e20;
            for tid in &map[g] {
                let Some(e) = exp.get(tid) else { continue };
                let sum: f64 = e.iter().step_by(index_size).sum();
                if sum > best_exp {
                    best_exp = sum;
                    best = Some(tid);
                }
            }
            if let Some(b) = best {
                valid.insert(b.clone());
            }
        }
    }
    let shown: Vec<&String> = keys
        .iter()
        .filter(|k| exp.contains_key(*k) && (!condense_genes || valid.contains(*k)))
        .collect();
    if quantile {
        eprintln!("\tPerforming Quantile Normalization");
        let mut matrix: Vec<Vec<f64>> = shown
            .iter()
            .map(|k| exp[*k].iter().step_by(index_size).copied().collect())
            .collect();
        quantile_norm(&mut matrix);
        for (k, row) in shown.iter().zip(&matrix) {
            let e = exp.get_mut(*k).expect("row");
            for (j, v) in row.iter().enumerate() {
                e[j * index_size] = *v;
            }
        }
    } else if let Some(method) = adv_norm {
        // HOMER hands rounded counts to R/DESeq2 and reads its values back
        let ids: Vec<String> = shown.iter().map(|k| (*k).clone()).collect();
        let counts: Vec<Vec<f64>> = shown
            .iter()
            .map(|k| {
                exp[*k]
                    .iter()
                    .step_by(index_size)
                    .map(|v| (v + 0.5).floor())
                    .collect()
            })
            .collect();
        let name = if method == crate::deseq2::Method::Rlog {
            "rlog"
        } else {
            "vst"
        };
        eprintln!("\n\tPerforming variance stabalization ({})...\n", name);
        if headers.len() > 20 && method == crate::deseq2::Method::Rlog {
            eprintln!(
                "\t!!! Warning, number of samples = {} (>20). rlog transformation may take",
                headers.len()
            );
            eprintln!(
                "\t    a long time.  Consider using -vst option instead if you are in a hurry."
            );
        }
        match crate::deseq2::transform_or_r(&ids, &counts, method) {
            Some(rows) => {
                for (k, row) in shown.iter().zip(&rows) {
                    let e = exp.get_mut(*k).expect("row");
                    for (j, v) in row.iter().enumerate() {
                        e[j * index_size] = crate::annotate::perl_num(v);
                    }
                }
            }
            None => {
                eprintln!(
                    "!!!Error: Something probably went wrong with running rlog with R/DESeq2"
                );
                eprintln!(
                    "\tEither too few samples (2 is not enough) or R/DESeq2 is not installed right"
                );
            }
        }
    }

    // ---- the table ----
    let mut text = format!(
        "Transcript/RepeatID (cmd={})\tchr\tstart\tend\tstrand\tLength\tCopies\tAnnotation/Divergence",
        cmd
    );
    if use_gwas {
        text.push_str("\tGWAS Risk SNPs");
    }
    for h in &headers {
        let _ = write!(text, "\t{}", h);
    }
    text.push('\n');
    let mut passed = 0;
    for k in &shown {
        let e = &exp[*k];
        let mut good = false;
        let mut local_good = local_fold < 0.000001;
        let mut exp_str = String::new();
        let mut i = 0;
        while i < e.len() {
            let v = e[i];
            let _ = write!(exp_str, "\t{:.3}", v);
            if v >= min_exp {
                good = true;
            }
            for j in 1..index_size {
                let f = e.get(i + j).copied().unwrap_or(0.0);
                if f >= local_fold {
                    local_good = true;
                }
                let _ = write!(exp_str, "\t{:.3}", f);
            }
            i += index_size;
        }
        if !good || !local_good {
            continue;
        }
        passed += 1;
        let r = &reps.live[*k];
        let mut div = if is_number(&r.div) {
            format!("{:.3}", perl_num(&r.div))
        } else {
            r.div.clone()
        };
        if let Some(a) = ann.get(*k).filter(|a| !a.is_empty()) {
            div = a.clone();
        }
        if use_gwas {
            div.push('\t');
            div.push_str(r.gwas.as_deref().unwrap_or(""));
        }
        let _ = writeln!(
            text,
            "{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}{}",
            k,
            r.c,
            r.s,
            r.e,
            r.d,
            r.len,
            perl_fmt(r.n),
            div,
            exp_str
        );
    }
    let _ = out.write_all(text.as_bytes());
    let _ = out.flush();
    eprintln!(
        "\t\tPrinted {} of {} repeats (expression >= {})",
        passed,
        keys.len(),
        perl_fmt(min_exp)
    );
}
