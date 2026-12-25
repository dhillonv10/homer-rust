//! `findGO.pl`: gene ontology enrichment of a gene list against HOMER's
//! organism package (`data/GO`, `data/accession`, `data/promoters`), as
//! `annotatePeaks.pl -go <dir>` runs it on the genes nearest the peaks.

use crate::annotate::perl_fmt;
use crate::homerdata;
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

fn read_text(p: &Path) -> Option<String> {
    fs::read(p)
        .ok()
        .map(|b| String::from_utf8_lossy(&b).into_owned())
}

/// Perl's `split /\t/`: trailing empty fields are dropped.
fn psplit(s: &str) -> Vec<&str> {
    let mut v: Vec<&str> = s.split('\t').collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    v
}

/// removeAccVersion.pl on one identifier.
pub(crate) fn remove_acc_version(id: &str) -> String {
    let b = id.as_bytes();
    let digits_from = |i: usize| -> usize {
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        j
    };
    // strip a final ".<digits>"
    let strip = |s: &str| -> String {
        let sb = s.as_bytes();
        let mut i = sb.len();
        while i > 0 && sb[i - 1].is_ascii_digit() {
            i -= 1;
        }
        if i < sb.len() && i > 0 && sb[i - 1] == b'.' {
            s[..i - 1].to_string()
        } else {
            s.to_string()
        }
    };
    if let Some(rest) = id.strip_prefix("transcript:") {
        // /^transcript\:.*_T\d\d/
        let has = rest.as_bytes().windows(4).any(|w| {
            w[0] == b'_' && w[1] == b'T' && w[2].is_ascii_digit() && w[3].is_ascii_digit()
        });
        if has {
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
    let chars: Vec<char> = id.chars().collect();
    // /^..\.\d+/ and /^...\.\d+/ (a dot after two or three characters)
    let unigene = |k: usize| -> Option<bool> {
        if chars.len() <= k + 1 || chars[k] != '.' || chars[..k].contains(&'\n') {
            return None;
        }
        let off: usize = chars[..=k].iter().map(|c| c.len_utf8()).sum();
        let j = digits_from(off);
        if j == off {
            return None;
        }
        // /^..\.\d+\.\d+$/
        let full = j < b.len() && b[j] == b'.' && {
            let e = digits_from(j + 1);
            e > j + 1 && e == b.len()
        };
        Some(full)
    };
    if let Some(full) = unigene(2) {
        return if full { strip(id) } else { id.to_string() };
    }
    if let Some(full) = unigene(3) {
        return if full { strip(id) } else { id.to_string() };
    }
    strip(id)
}

/// Statistics.pm gammln / factln / bicoln / loghypergeo.
fn gammln(xx: f64) -> f64 {
    let cof = [
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5396239384953e-5,
    ];
    let mut y = xx;
    let x = xx;
    let mut tmp = x + 5.5;
    tmp -= (x + 0.5) * tmp.ln();
    let mut ser = 1.000000000190015;
    for c in cof {
        y += 1.0;
        ser += c / y;
    }
    -tmp + (2.5066282746310005 * ser / x).ln()
}

fn factln(n: f64) -> f64 {
    if n <= 1.0 { 0.0 } else { gammln(n + 1.0) }
}

fn bicoln(n: f64, k: f64) -> f64 {
    factln(n) - factln(k) - factln(n - k)
}

pub fn loghypergeo(big_n: f64, n1: f64, n2: f64, n: f64) -> f64 {
    let c3 = bicoln(big_n, n2);
    let mut p_total = 0.0;
    let aa = if n1 > n2 { n2 } else { n1 };
    let mut i = n;
    while i <= aa {
        let c1 = bicoln(n1, i);
        let c2 = bicoln(big_n - n1, n2 - i);
        let p = (c1 + c2) - c3;
        if i == n {
            p_total = p;
        } else {
            p_total += (1.0 + (p - p_total).exp()).ln();
        }
        i += 1.0;
    }
    p_total
}

struct Ontology {
    name: String,
    genes: String,
    output: String,
    desc: String,
    url: String,
    link_name: String,
}

/// findGOtxt.pl <genes file> <base> <list>: one result line per term.
fn find_go_txt(genes_file: &Path, base_ids: Option<&[String]>, list_ids: &[String]) -> String {
    let mut base: HashSet<String> = HashSet::new();
    let base_flag = base_ids.is_some();
    if let Some(b) = base_ids {
        base.extend(b.iter().cloned());
    }
    let mut list: HashSet<String> = HashSet::new();
    for id in list_ids {
        if base_flag && !base.contains(id) {
            continue;
        }
        list.insert(id.clone());
        base.insert(id.clone());
    }
    let Some(text) = read_text(genes_file) else {
        eprintln!("Could not open {}", genes_file.display());
        return String::new();
    };
    let mut nbase: HashSet<String> = HashSet::new();
    let mut nlist: HashSet<String> = HashSet::new();
    // term -> (name, n2, n, common genes)
    let mut order: Vec<String> = Vec::new();
    let mut terms: HashMap<String, (String, f64, f64, Vec<String>)> = HashMap::new();
    for l in text.lines() {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        if f.len() < 3 {
            continue;
        }
        let mut seen: HashSet<&str> = HashSet::new();
        let mut genes: Vec<&str> = Vec::new();
        for g in f[2].split(',') {
            if seen.insert(g) {
                genes.push(g);
            }
        }
        let (mut n2, mut n) = (0.0, 0.0);
        let mut common: Vec<String> = Vec::new();
        for g in genes {
            if base_flag {
                if !base.contains(g) {
                    continue;
                }
            } else {
                base.insert(g.to_string());
            }
            nbase.insert(g.to_string());
            n2 += 1.0;
            if list.contains(g) {
                n += 1.0;
                nlist.insert(g.to_string());
                common.push(g.to_string());
            }
        }
        if n2 == 0.0 {
            continue;
        }
        if !terms.contains_key(f[0]) {
            order.push(f[0].to_string());
        }
        terms.insert(f[0].to_string(), (f[1].to_string(), n2, n, common));
    }
    let big_n = nbase.len() as f64;
    let n1 = nlist.len() as f64;
    let mut rows: Vec<(f64, String)> = order
        .iter()
        .map(|go| {
            let (name, n2, n, common) = &terms[go];
            let logp = loghypergeo(big_n, n1, *n2, *n);
            let d = if n1 == 0.0 { 1.0 } else { n1 };
            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                go,
                name,
                perl_fmt(logp.exp()),
                perl_fmt(logp),
                perl_fmt(*n2),
                perl_fmt(*n),
                perl_fmt(n / d),
                perl_fmt(n1),
                perl_fmt(big_n),
                common.join(",")
            );
            (logp, line)
        })
        .collect();
    rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut out = String::from(
        "GO\tTerm\tP-value\tLogP\tNumber in Term\tNumber in common\tFraction of List\tTotal List\tTotal Genes\tCommon Gene IDs\n",
    );
    for (_, l) in rows {
        out.push_str(&l);
        out.push('\n');
    }
    out
}

struct Result {
    term: String,
    lp: f64,
    p: f64,
    n_term: String,
    common: String,
    total: String,
    pos: String,
    tree: String,
    genes: Vec<String>,
}

/// findGO.pl <ids> <organism> <output directory>
pub fn find_go(ids: &[String], org: &str, out_dir: &str) {
    find_go_bg(ids, None, org, out_dir)
}

/// findGO.pl <ids> <organism> <output directory> [-bg <background ids>]
pub fn find_go_bg(ids: &[String], bg_ids: Option<&[String]>, org: &str, out_dir: &str) {
    let Some(acc) = homerdata::data_path("accession") else {
        eprintln!("!!! HOMER's data directory is unknown (set HOMER) - skipping GO analysis");
        return;
    };
    let go_dir = homerdata::data_path("GO").unwrap();
    let promoter_dir = homerdata::data_path("promoters").unwrap();
    // convertIDs.pl <ids> <org> gene: accession -> Entrez gene (last entry wins)
    let mut conv: HashMap<String, String> = HashMap::new();
    let conv_file = acc.join(format!("{}2gene.tsv", org));
    match read_text(&conv_file) {
        Some(t) => {
            for l in t.lines() {
                let l = l.replace('\r', "");
                let f = psplit(&l);
                if f.len() <= 1 || f[1].is_empty() || f[0].is_empty() {
                    continue;
                }
                conv.insert(f[0].to_string(), f[1].to_string());
            }
        }
        None => {
            eprintln!(
                "could not find ID file for organism = {} ({} does not exist)",
                org,
                conv_file.display()
            );
        }
    }
    let convert = |ids: &[String]| -> Vec<String> {
        let mut fg: Vec<String> = Vec::new();
        for id in ids {
            if id.is_empty() {
                continue;
            }
            let id = remove_acc_version(id);
            let id = id.trim_end().to_string();
            let mut no_dup = id.clone();
            for tag in ["-Dup", "-HOMER"] {
                if let Some(i) = no_dup.find(tag) {
                    let rest = &no_dup[i + tag.len()..];
                    let d = rest.bytes().take_while(|c| c.is_ascii_digit()).count();
                    if d > 0 {
                        no_dup = format!("{}{}", &no_dup[..i], &rest[d..]);
                    }
                }
            }
            if let Some(g) = conv.get(&id).or_else(|| conv.get(&no_dup)) {
                fg.push(g.clone());
            }
        }
        fg
    };
    let fg = convert(ids);
    // -bg: convertIDs.pl <bg ids> <org> gene, instead of <org>.base.gene
    let bg: Option<Vec<String>> = bg_ids.map(|b| convert(b)).or_else(|| {
        read_text(&promoter_dir.join(format!("{}.base.gene", org))).map(|t| {
            t.lines()
                .map(|l| {
                    psplit(&l.replace('\r', ""))
                        .first()
                        .unwrap_or(&"")
                        .to_string()
                })
                .collect()
        })
    });
    let mut gene_names: HashMap<String, String> = HashMap::new();
    if let Some(t) = read_text(&acc.join(format!("{}.description", org))) {
        for l in t.lines() {
            let f = psplit(l);
            if f.is_empty() {
                continue;
            }
            let name = if f.len() < 5 || f[4] == "-" || f[4].is_empty() {
                f[0]
            } else {
                f[4]
            };
            gene_names.insert(f[0].to_string(), name.to_string());
        }
    }
    let mut ontologies: Vec<Ontology> = Vec::new();
    if let Some(t) = read_text(&go_dir.join("GO.txt")) {
        for l in t.lines() {
            let l = l.replace('\r', "");
            if l.starts_with('#') {
                continue;
            }
            let f = psplit(&l);
            let g = |i: usize| f.get(i).unwrap_or(&"").to_string();
            ontologies.push(Ontology {
                name: g(0),
                genes: g(1),
                output: g(2),
                desc: g(3),
                url: g(4),
                link_name: g(5),
            });
        }
    }
    let out = Path::new(out_dir);
    let _ = fs::create_dir_all(out);
    let texts: Vec<String> = {
        use rayon::prelude::*;
        ontologies
            .par_iter()
            .map(|o| {
                find_go_txt(
                    &go_dir.join(format!("{}.{}", org, o.genes)),
                    bg.as_deref(),
                    &fg,
                )
            })
            .collect()
    };
    let mut results: HashMap<String, Result> = HashMap::new();
    let mut result_order: Vec<String> = Vec::new();
    for (o, text) in ontologies.iter().zip(texts) {
        let mut file = String::from(
            "TermID\tTerm\tEnrichment\tlogP\tGenes in Term\tTarget Genes in Term\tFraction of Targets in Term\tTotal Target Genes\tTotal Genes\tEntrez Gene IDs\tGene Symbols\n",
        );
        for l in text.lines().skip(1) {
            let line = psplit(l);
            let g = |i: usize| line.get(i).unwrap_or(&"").to_string();
            let mut common: Vec<String> = Vec::new();
            if line.len() > 9 {
                for gid in line[9].split(',') {
                    common.push(
                        gene_names
                            .get(gid)
                            .cloned()
                            .unwrap_or_else(|| gid.to_string()),
                    );
                }
            }
            if !results.contains_key(&g(0)) {
                result_order.push(g(0));
            }
            results.insert(
                g(0),
                Result {
                    term: g(1),
                    lp: crate::annotate::perl_num(&g(3)),
                    p: crate::annotate::perl_num(&g(2)),
                    n_term: g(4),
                    common: g(5),
                    total: g(8),
                    pos: g(7),
                    tree: o.name.clone(),
                    genes: common.clone(),
                },
            );
            file.push_str(&line.join("\t"));
            if !common.is_empty() {
                file.push('\t');
                file.push_str(&common.join(","));
            }
            file.push('\n');
        }
        let _ = fs::write(out.join(&o.output), file);
    }
    let mut ids: Vec<&String> = result_order.iter().collect();
    ids.sort_by(|a, b| {
        results[*a]
            .lp
            .partial_cmp(&results[*b].lp)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut h = String::new();
    h.push_str("<HTML><HEAD><TITLE>Gene Ontology Results</TITLE></HEAD><BODY>\n");
    h.push_str("<H1>Gene Ontology Enrichment Results</H1>\n");
    h.push_str(
        "<A HREF=\"homerResults.html\">Homer <i>de novo</i> Motif Enrichment Results</A><BR/>\n",
    );
    h.push_str("<A HREF=\"knownResults.html\">Known Motif Enrichment Results</A><BR/>\n");
    h.push_str("<H4>Text file version of complete results (i.e. open with Excel)\n");
    h.push_str("<UL>\n");
    for o in &ontologies {
        let _ = write!(
            h,
            "<LI><A HREF=\"{}\">{}</A>: {} ",
            o.output, o.name, o.desc
        );
        let _ = writeln!(h, "(<A HREF=\"{}\">{}</A>)</LI>", o.url, o.link_name);
    }
    h.push_str("</UL>\n");
    h.push_str("<H2>Enriched Categories</H2>\n");
    h.push_str("<TABLE border=\"1\" cellpading=\"0\" cellspacing=\"0\">\n");
    h.push_str("<TR><TH>P-value</TH><TD>ln(P)</TD><TD>Term</TD><TD>GO Tree</TD><TD>GO ID</TD>");
    h.push_str(
        "<TD># of Genes in Term</TD><TD># of Target Genes in Term</TD><TD># of Total Genes</TD>",
    );
    h.push_str("<TD># of Target Genes</TD><TD>Common Genes</TD></TR>\n");
    for id in ids {
        let r = &results[id];
        let pvalue = crate::findpeaks::fmt_e(r.p, 3);
        if crate::annotate::perl_num(&pvalue) > 0.05 {
            break;
        }
        let _ = write!(
            h,
            "<TR><TD>{}</TD><TD>{:.2}</TD><TD>{}</TD><TD>{}</TD><TD>{}</TD>",
            pvalue, r.lp, r.term, r.tree, id
        );
        let _ = writeln!(
            h,
            "<TD>{}</TD><TD>{}</TD><TD>{}</TD><TD>{}</TD>",
            r.n_term, r.common, r.total, r.pos
        );
        let _ = writeln!(h, "<TD>{}</TD></TR>", r.genes.join(","));
    }
    h.push_str("</TABLE>\n");
    h.push_str("</BODY></HTML>\n");
    let _ = fs::write(out.join("geneOntology.html"), h);
}

/// `findGO.pl <target ids file> <organism> <output directory>`
pub fn find_go_cmd(args: &[String]) {
    if args.len() < 3 {
        eprintln!("\n\tUsage: findGO.pl <target ids file> <organism> <output directory>\n");
        std::process::exit(1);
    }
    let text = read_text(Path::new(&args[0])).unwrap_or_else(|| {
        eprintln!("Could not open {}", args[0]);
        std::process::exit(1);
    });
    let ids: Vec<String> = text
        .lines()
        .map(|l| {
            psplit(&l.replace('\r', ""))
                .first()
                .unwrap_or(&"")
                .to_string()
        })
        .collect();
    find_go(&ids, &args[1], &args[2]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accession_versions() {
        assert_eq!(remove_acc_version("NM_012123.1"), "NM_012123");
        assert_eq!(remove_acc_version("Hs.123.4"), "Hs.123");
        assert_eq!(remove_acc_version("Hs.123"), "Hs.123");
        assert_eq!(remove_acc_version("Mmu.55.2"), "Mmu.55");
        assert_eq!(remove_acc_version("ENSG000001.12"), "ENSG000001");
        assert_eq!(remove_acc_version("transcript:AT1G01010_T01"), "AT1G01010");
    }
}
