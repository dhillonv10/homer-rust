//! `findMotifs` (findMotifs.pl): motif enrichment in the promoters of a gene
//! list, using HOMER's packaged promoter sets (`data/promoters/<set>.*`,
//! listed in the PROMOTERS section of `config.txt`), or in FASTA files
//! (`findMotifs <targets.fa> fasta <out> -fasta <background.fa>`).
//!
//! HOMER runs a chain of helper scripts (convertIDs.pl, getPartOfPromoter.pl,
//! cleanUpSequences.pl, makeBinaryFile.pl, adjustRedunGroupFile.pl,
//! assignGeneWeights.pl, homer2 norm, findKnownMotifs.pl, homer2 denovo,
//! compareMotifs.pl, findGO.pl); each is reproduced here on in-memory line
//! lists, keeping the scripts' quirks, and the motif stages are those of
//! findMotifsGenome (`fmg::run_stages`).

use crate::seq::{SeqSet, Strand};
use crate::stats::Scoring;
use crate::{MOTIF_SETS, fail, fmg, go, homerdata, known, motif, pipeline, scan};
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

const RNA: &str = "\0rna";

fn usage() -> ! {
    eprintln!(
        "
	Program will find de novo and known motifs in a gene list

		Usage:  homer-rs findMotifs <input list> <promoter set> <output directory> [additional options]

		example: homer-rs findMotifs genelist.txt human motifResults/ -len 10
		FASTA example: homer-rs findMotifs targets.fa fasta motifResults/ -fasta background.fa

	Promoter sets are HOMER's (config.txt PROMOTERS section; set HOMER to the
	HOMER directory).

	Basic options:
		-len <#>[,<#>,<#>...] (motif length, default=8,10,12)
		-bg <background file> (ids to use as background, default: all genes)
		-start <#> (offset from TSS, default=-300) [max=based on Promoter Set]
		-end <#> (offset from TSS, default=50) [max=based on Promoter Set]
		-rna (output RNA motif logos and compare to RNA motif database, automatically sets -norevopp)
		-mask/-nomask (use/don't use repeatmasked files, default: -mask)
		-S <#> (Number of motifs to optimize, default: 25)
		-mis <#> (global optimization: searches for strings with # mismatches, default: 1)
		-noconvert (will not worry about converting input files into unigene ids)
		-norevopp (do not search the reverse strand for motifs)
		-nomotif (don't search for de novo motif enrichment)

	Scanning sequence for motifs
		-find <motif file> (This will cause the program to only scan for motifs)

	FASTA files: target sequences in place of <input list>, \"fasta\" as the promoter set
		-fasta <background fasta file> (or -fastaBg; without it the targets are scrambled)
		-chopify (chops up background regions to match size of target regions)

	Known Motif Options/Visualization:
		-mset <vertebrates|insects|worms|plants|yeast|all> (check against motif collects, default: auto)
		-basic (don't check de novo motifs for similarity to known motifs)
		-bits (scale sequence logos by information content, default: doesn't scale)
		-nocheck (don't check for similarity between novo motif motifs and known motifs)
		-mcheck <motif file> (known motifs to check against de novo motifs)
		-noknown (don't search for known motif enrichment, default: -known)
		-mknown <motif file> (known motifs to check for enrichment)
		-nofacts (omit humor)

	Advanced options:
		-b (use binomial distribution to calculate p-values, hypergeometric is default)
		-nogo (don't search for gene ontology enrichment)
		-noweight (no CG correction)
		-noredun (Don't remove predetermined redundant promoters/sequences)
		-g (input file is a group file, i.e. 1st column = id, 2nd = 0 or 1 [1=target,0=back])
		-cpg (use CpG% instead of GC% for sequence normalization)
		-rand (randomize labels for target and backgound sequences)
		-maskMotif <motif file 1> [motif file 2] ... (motifs to mask before motif finding)
		-opt <motif file 1> [motif file 2] ... (motifs to optimize/change length)
		-peaks (will produce peak file of promoters to use with findMotifsGenome.pl)
		-nowarn (no warnings)
		-keepFiles (don't delete temporary files)
		-dumpFasta (create target.fa and background.fa files)
		-min <#> (remove sequences shorter than #, default: 0)
		-max <#> (remove sequences longer than #, default: 1e10)
		-reuse (rerun homer using old seq files etc. with new options)
		-fdr <#> (Calculate empirical FDR for de novo discovery #=number of randomizations)
		-nlen <#> (length of lower-order oligos to normalize - general sequences, default: 3)
			-nmax <#> (Max normalization iterations, default: 160)
			-neutral (weight sequences to neutral frequencies, i.e. 25%, 6.25%, etc.)
		-p <#> (Number of processors to use, default: 1)
		-e <#> (Maximum expected motif instance per bp in random sequence, default: 0.01)
		-quickMask (skip full masking after finding motifs, similar to original homer)
		-minlp <#> (stop looking for motifs when seed logp score gets above #, default: -10)
"
    );
    std::process::exit(0);
}

/// Perl's `split /\t/`: trailing empty fields are dropped.
fn psplit(s: &str) -> Vec<&str> {
    let mut v: Vec<&str> = s.split('\t').collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    v
}

/// The lines of a file as Perl's `while (<IN>) { chomp; ... }` sees them.
fn lines_of(text: &str) -> Vec<String> {
    text.split_inclusive('\n')
        .map(|l| l.strip_suffix('\n').unwrap_or(l).to_string())
        .collect()
}

fn read_lines(path: &str) -> Option<Vec<String>> {
    fs::read(path)
        .ok()
        .map(|b| lines_of(&String::from_utf8_lossy(&b)))
}

fn join_lines(lines: &[String]) -> String {
    let mut s = String::with_capacity(lines.iter().map(|l| l.len() + 1).sum());
    for l in lines {
        s.push_str(l);
        s.push('\n');
    }
    s
}

/// Perl's numeric value of a string (leading number, else 0).
fn pnum(s: &str) -> f64 {
    motif::scan_f64(s.trim_start()).unwrap_or(0.0)
}

/// fasta2tab.pl
fn fasta2tab(text: &str) -> Vec<String> {
    let mut out = String::new();
    let mut count = 0usize;
    for raw in text.split_inclusive('\n') {
        let l = raw.strip_suffix('\n').unwrap_or(raw).replace('\r', "");
        if l.starts_with('#') || l.is_empty() {
            continue;
        }
        if let Some(p) = l.find('>') {
            if count > 0 {
                out.push('\n');
            }
            let mut n = if p == 0 {
                l[1..].to_string()
            } else {
                String::new()
            };
            n.truncate(n.trim_end().len());
            if n.is_empty() {
                n = format!("P{}", count);
            }
            out.push_str(&n);
            out.push('\t');
            count += 1;
        } else {
            out.push_str(&l);
        }
    }
    out.push('\n');
    eprintln!("\tFound {} sequences", count);
    lines_of(&out)
}

/// cleanUpSequences.pl [-min #] [-max #]
fn clean_up_sequences(lines: &[String], min: f64, max: f64) -> Vec<String> {
    let mut out = Vec::with_capacity(lines.len());
    let (mut bad, mut short, mut long, mut total) = (0, 0, 0, 0);
    for l in lines {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let len = f.get(1).map(|s| s.len()).unwrap_or(0) as f64;
        if len < min {
            short += 1;
            continue;
        }
        if len > max {
            long += 1;
            continue;
        }
        total += 1;
        let seq: Vec<u8> = f.get(1).map(|s| s.as_bytes()).unwrap_or(b"").to_vec();
        let mut was_bad = false;
        let seq: String = seq
            .iter()
            .map(|&c| match c {
                b'a' | b'A' => 'A',
                b'c' | b'C' => 'C',
                b'g' | b'G' => 'G',
                b't' | b'T' => 'T',
                b'n' | b'N' => 'N',
                _ => {
                    was_bad = true;
                    'N'
                }
            })
            .collect();
        if was_bad {
            bad += 1;
        }
        out.push(format!("{}\t{}", f.first().unwrap_or(&""), seq));
    }
    if bad > 0 {
        eprintln!(
            "\t!! {} of {} contained bad nucleotide characters [not ACGTN], replaced with N",
            bad, total
        );
    }
    if short > 0 {
        eprintln!("\t\t{} sequences < {} bp were removed", short, min);
    }
    if long > 0 {
        eprintln!("\t\t{} sequences > {} bp were removed", long, max);
    }
    out
}

/// cleanUpPeakFile.pl [prefix]: unique first-column IDs.
fn clean_up_peak_file(lines: &[String], prefix: &str) -> Vec<String> {
    let mut ids: HashSet<String> = HashSet::new();
    let mut counts: HashMap<String, usize> = HashMap::new();
    let mut out = Vec::with_capacity(lines.len());
    let mut dups = 0;
    for l in lines {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let id = format!("{}{}", prefix, f.first().unwrap_or(&""));
        let nid = if ids.contains(&id) {
            dups += 1;
            format!("{}-Dup{}", id, counts.get(&id).copied().unwrap_or(0))
        } else {
            id.clone()
        };
        ids.insert(nid.clone());
        *counts.entry(id).or_insert(0) += 1;
        let mut s = nid;
        for x in f.iter().skip(1) {
            s.push('\t');
            s.push_str(x);
        }
        out.push(s);
    }
    if dups > 0 {
        eprintln!(
            "\t{} duplicate peak IDs out of {} total peaks",
            dups,
            lines.len()
        );
    }
    out
}

/// chopUpBackground.pl <targets> <background>
fn chop_up_background(targets: &[String], bg: &[String]) -> Vec<String> {
    let (mut avg, mut n) = (0.0f64, 0usize);
    for l in targets {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        if f.len() < 2 || f[1].is_empty() {
            continue;
        }
        avg += f[1].len() as f64;
        n += 1;
    }
    if n < 1 {
        eprintln!("!!! No target sequences !!!");
        std::process::exit(0);
    }
    let avg = (avg / n as f64).floor() as usize;
    eprintln!("\tAverage target sequence length = {} bp", avg);
    let (mut old_n, mut out) = (0, Vec::new());
    for l in bg {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        if f.len() < 2 || f[1].is_empty() {
            continue;
        }
        old_n += 1;
        let x = f[1].len() as f64 / avg as f64;
        let mut i = 0usize;
        while (i as f64) < x - 0.5 {
            let s = f[1].get(i * avg..).unwrap_or("");
            let s = &s[..s.len().min(avg)];
            out.push(format!("{}-chopped{}\t{}", f[0], i + 1, s));
            i += 1;
        }
    }
    eprintln!(
        "\tCreated {} background sequences from {} (valid) original sequences",
        out.len(),
        old_n
    );
    out
}

/// makeBinaryFile.pl <base> <special>: every base ID once, 1 if listed in
/// `special`; listed IDs missing from the base are added as targets (HOMER
/// adds them in hash order, here in file order).
fn make_binary(base: &[String], special: &[String]) -> Vec<String> {
    let mut conv: HashMap<String, bool> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    for l in special {
        let l = l.replace('\r', "");
        let id = psplit(&l).first().unwrap_or(&"").to_string();
        if !conv.contains_key(&id) {
            order.push(id.clone());
        }
        conv.insert(id, true);
    }
    let mut done: HashSet<String> = HashSet::new();
    let mut out = Vec::new();
    for l in base {
        let l = l.replace('\r', "");
        let id = psplit(&l).first().unwrap_or(&"").to_string();
        if done.contains(&id) {
            continue;
        }
        match conv.get_mut(&id) {
            Some(v) => {
                out.push(format!("{}\t1", id));
                *v = false;
            }
            None => out.push(format!("{}\t0", id)),
        }
        done.insert(id);
    }
    for id in order {
        if conv[&id] {
            out.push(format!("{}\t1", id));
        }
    }
    out
}

/// adjustRedunGroupFile.pl <group> <redundant file>: keep one promoter of
/// each set of redundant promoters, targets first.
fn adjust_redun(group: &[String], redun_file: &Path) -> Vec<String> {
    let mut g: HashMap<String, f64> = HashMap::new();
    let mut gs: HashMap<String, String> = HashMap::new();
    let mut ord: HashMap<String, usize> = HashMap::new();
    let mut extra: HashMap<String, Vec<String>> = HashMap::new();
    let mut extra_flag = false;
    for (z, l) in group.iter().enumerate() {
        let f = psplit(l);
        let z = z + 1;
        if f.len() < 2 {
            let id = f.first().unwrap_or(&"").to_string();
            g.insert(id.clone(), 0.0);
            gs.insert(id.clone(), "0".to_string());
            ord.insert(id, 0);
            continue;
        }
        let gene = f[0].to_string();
        let v = pnum(f[1]);
        let upgrade = match g.get(&gene) {
            Some(&old) => old < v,
            None => true,
        };
        if upgrade {
            g.insert(gene.clone(), v);
            gs.insert(gene.clone(), f[1].to_string());
            ord.insert(gene.clone(), z);
            if f.len() > 2 {
                extra_flag = true;
                extra.insert(gene, f[2..].iter().map(|s| s.to_string()).collect());
            }
        }
    }
    let mut conv: HashMap<String, Vec<String>> = HashMap::new();
    if let Ok(b) = fs::read(redun_file) {
        for l in lines_of(&String::from_utf8_lossy(&b)) {
            let f = psplit(&l);
            if f.is_empty() {
                continue;
            }
            let genes = f
                .get(1)
                .map(|s| {
                    let mut v: Vec<String> = s.split(',').map(|x| x.to_string()).collect();
                    while v.last().map(|x| x.is_empty()).unwrap_or(false) {
                        v.pop();
                    }
                    v
                })
                .unwrap_or_default();
            conv.insert(f[0].to_string(), genes);
        }
    }
    let mut keys: Vec<&String> = g.keys().collect();
    keys.sort_by(|a, b| {
        g[*b]
            .partial_cmp(&g[*a])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(ord[*a].cmp(&ord[*b]))
            .then(a.cmp(b))
    });
    let mut taken: HashSet<&str> = HashSet::new();
    let mut out = Vec::new();
    for k in &keys {
        if taken.contains(k.as_str()) {
            continue;
        }
        if conv
            .get(*k)
            .map(|v| v.iter().any(|x| taken.contains(x.as_str())))
            .unwrap_or(false)
        {
            continue;
        }
        taken.insert(k.as_str());
        let mut s = format!("{}\t{}", k, gs[*k]);
        if extra_flag {
            if let Some(e) = extra.get(*k) {
                for x in e {
                    s.push('\t');
                    s.push_str(x);
                }
            }
        }
        out.push(s);
    }
    eprintln!("\t\tKept {} of {}", out.len(), keys.len());
    out
}

/// homerTools freq -gc + freq2group.pl <col>: GC (col 2) or CpG (col 1)
/// bin of every sequence.
fn gc_bins(seq_lines: &[String], cpg: bool) -> Vec<String> {
    let bins: &[f64] = if cpg {
        &pipeline::CPG_BINS
    } else {
        &pipeline::GC_BINS
    };
    let mut out = Vec::new();
    for l in seq_lines {
        let f = psplit(l);
        if f.len() < 2 {
            continue;
        }
        let s = crate::seq::encode(f[1]);
        let Some((gc, cg)) = pipeline::gc_cpg(&s) else {
            continue;
        };
        // homerTools prints the fractions with 6 decimals
        let v: f64 = format!("{:.6}", if cpg { cg } else { gc })
            .parse()
            .unwrap_or(0.0);
        let b = bins.iter().position(|&t| v < t).unwrap_or(bins.len());
        out.push(format!("{}\t{}", f[0], b));
    }
    out
}

/// assignGeneWeights.pl <group> <bins>: weight the background of each bin so
/// that its GC/CpG distribution matches the targets (output in bin order;
/// HOMER's is in hash order, which nothing downstream depends on).
fn assign_weights(group: &[String], bins: &[String]) -> Vec<String> {
    let mut gmap: HashMap<String, (f64, f64)> = HashMap::new();
    for l in group {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let id = f.first().unwrap_or(&"").to_string();
        let gv = pnum(f.get(1).unwrap_or(&""));
        let w = if f.len() > 2 { pnum(f[2]) } else { 1.0 };
        match gmap.get(&id) {
            Some(&(og, _)) if og >= gv => {}
            _ => {
                gmap.insert(id, (gv, w));
            }
        }
    }
    // bin -> members (first-seen order)
    let mut bin_members: HashMap<String, Vec<String>> = HashMap::new();
    let mut seen: HashMap<String, HashSet<String>> = HashMap::new();
    for l in bins {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let id = f.first().unwrap_or(&"").to_string();
        if !gmap.contains_key(&id) {
            continue;
        }
        let b = f.get(1).unwrap_or(&"").to_string();
        if seen.entry(b.clone()).or_default().insert(id.clone()) {
            bin_members.entry(b).or_default().push(id);
        }
    }
    let mut keys: Vec<&String> = bin_members.keys().collect();
    keys.sort_by(|a, b| {
        pnum(a)
            .partial_cmp(&pnum(b))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let totals = |b: &String| -> (f64, f64) {
        let (mut p, mut a) = (0.0, 0.0);
        for id in &bin_members[b] {
            let (g, w) = gmap[id];
            if g == 1.0 {
                p += w;
            }
            a += w;
        }
        (p, a)
    };
    let (mut num_genes, mut num_pos) = (0.0, 0.0);
    for b in &keys {
        let (p, a) = totals(b);
        if p >= 1.0 && a - p >= 1.0 {
            num_genes += a;
            num_pos += p;
        }
    }
    eprintln!("\tBin\t# Targets\t# Background\tBackground Weight");
    let mut out = Vec::new();
    for b in &keys {
        let (p, a) = totals(b);
        if !(p >= 1.0 && a - p >= 1.0) {
            continue;
        }
        let w = p / num_pos * (num_genes - num_pos) / (a - p);
        for id in &bin_members[*b] {
            let (g, gw) = gmap[id];
            if g == 1.0 {
                out.push(format!("{}\t1\t{:.5}", id, gw));
            } else {
                out.push(format!("{}\t0\t{:.5}", id, w * gw));
            }
        }
        eprintln!(
            "\t{}\t{}\t{}\t{:.3}",
            b,
            crate::results::perl_num(p),
            crate::results::perl_num(a - p),
            w
        );
    }
    out
}

/// randomizeGroupFile.pl: the same number of targets, drawn at random.
fn randomize_group(group: &[String], rng: &mut pipeline::Rng) -> Vec<String> {
    let mut ids: Vec<String> = Vec::new();
    let mut gmap: HashMap<String, String> = HashMap::new();
    for l in group {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let id = f.first().unwrap_or(&"").to_string();
        if !gmap.contains_key(&id) {
            ids.push(id.clone());
        }
        gmap.insert(id, f.get(1).unwrap_or(&"").to_string());
    }
    let p = gmap.values().filter(|v| pnum(v) == 1.0).count();
    rng.shuffle(&mut ids);
    ids.iter()
        .enumerate()
        .map(|(i, id)| format!("{}\t{}", id, if i < p { 1 } else { 0 }))
        .collect()
}

/// scrambleFasta.pl: five scrambled copies (bases drawn with replacement)
/// of every target sequence.
fn scramble_fasta(text: &str, rng: &mut pipeline::Rng) -> String {
    let mut out = String::new();
    let mut id = 1;
    for l in fasta2tab(text) {
        let f = psplit(&l);
        let seq = f.get(1).map(|s| s.as_bytes()).unwrap_or(b"");
        for _ in 0..5 {
            let s: String = (0..seq.len())
                .map(|_| seq[rng.below(seq.len() as u64) as usize] as char)
                .collect();
            out.push_str(&format!(">{}\n{}\n", id, s));
            id += 1;
        }
    }
    out
}

/// tab2fasta.pl
fn tab2fasta(lines: &[String]) -> String {
    let mut out = String::new();
    for l in lines {
        let l = l.replace('\r', "");
        let f = psplit(&l);
        let s = f.get(1).copied().unwrap_or("");
        if s.is_empty() {
            continue;
        }
        out.push('>');
        out.push_str(f[0]);
        out.push('\n');
        for c in s.as_bytes().chunks(100) {
            out.push_str(&String::from_utf8_lossy(c));
            out.push('\n');
        }
    }
    out
}

/// Strip the first `<tag>\d+` from an ID (genericConvertIDs.pl's
/// s/\-Dup\d+// and s/\-HOMER\d+//).
fn strip_tag(id: &str, tag: &str) -> String {
    let mut from = 0;
    while let Some(p) = id[from..].find(tag) {
        let i = from + p;
        let rest = &id[i + tag.len()..];
        let d = rest.bytes().take_while(|c| c.is_ascii_digit()).count();
        if d > 0 {
            return format!("{}{}", &id[..i], &rest[d..]);
        }
        from = i + 1;
    }
    id.to_string()
}

/// An `<org>2gene.tsv` conversion table: column 0 -> column `col`.
fn load_conv(org: &str, col: usize) -> Option<HashMap<String, String>> {
    let path = homerdata::data_path("accession")?.join(format!("{}2gene.tsv", org));
    let bytes = fs::read(&path).ok()?;
    let text = String::from_utf8_lossy(&bytes);
    let mut conv = HashMap::new();
    for l in text.split('\n') {
        let l = l.strip_suffix('\r').unwrap_or(l);
        let f = psplit(l);
        if f.len() <= col || f[col].is_empty() || f[0].is_empty() {
            continue;
        }
        conv.insert(f[0].to_string(), f[col].to_string());
    }
    Some(conv)
}

/// convertIDs.pl <lines> <org> <type> no <keep original> (removeAccVersion.pl
/// + genericConvertIDs.pl): lines whose first column cannot be converted are
/// dropped.
fn convert_ids(lines: &[String], conv: &HashMap<String, String>, keep: bool) -> Vec<String> {
    let mut out = Vec::new();
    for l in lines {
        let l = l.replace('\r', "");
        let mut f: Vec<String> = psplit(&l).iter().map(|s| s.to_string()).collect();
        if keep {
            // duplicateCol.pl
            if let Some(first) = f.first().cloned() {
                f.insert(1, first);
            }
        }
        if l.is_empty() || f.is_empty() {
            continue;
        }
        // removeAccVersion.pl, then genericConvertIDs.pl re-splits the line
        f[0] = go::remove_acc_version(&f[0]);
        let joined = f.join("\t");
        let f = psplit(&joined);
        if joined.is_empty() {
            continue;
        }
        let id = f[0].trim_end();
        let no_dup = strip_tag(&strip_tag(id, "-Dup"), "-HOMER");
        let c = match conv.get(id).or_else(|| conv.get(&no_dup)) {
            Some(c) => c,
            None => continue,
        };
        let mut s = c.clone();
        for x in f.iter().skip(1) {
            s.push('\t');
            s.push_str(x);
        }
        out.push(s);
    }
    out
}

struct Promoters {
    org: String,
    dir: PathBuf,
    idtype: String,
    start: f64,
    end: f64,
}

/// config.txt: the PROMOTERS entry `name`, and whether `org` is a known
/// organism with standard gene IDs.
fn load_config(name: &str) -> (Option<Promoters>, HashMap<String, Vec<String>>) {
    let mut prom = None;
    let mut orgs: HashMap<String, Vec<String>> = HashMap::new();
    let Some(home) = homerdata::homer_dir() else {
        return (None, orgs);
    };
    let text = fs::read(home.join("config.txt"))
        .map(|b| String::from_utf8_lossy(&b).to_string())
        .unwrap_or_default();
    let mut mode = "";
    for l in text.lines() {
        let mut l = l.replace('\r', "");
        if let Some(i) = l.find('#') {
            l.truncate(i);
        }
        let l = l.trim_start();
        if l.is_empty() {
            continue;
        }
        if let Some(m) = ["SOFTWARE", "ORGANISMS", "PROMOTERS", "GENOMES", "SETTINGS"]
            .iter()
            .find(|m| l.starts_with(*m))
        {
            mode = m;
            continue;
        }
        let f = psplit(l);
        if f.len() <= 4 {
            continue;
        }
        let params: Vec<String> = f
            .get(5)
            .map(|p| p.split(',').map(|s| s.to_string()).collect())
            .unwrap_or_default();
        let d = home.join(f[4]);
        if mode == "PROMOTERS" && f[0] == name {
            let g = |i: usize| params.get(i).cloned().unwrap_or_default();
            prom = Some(Promoters {
                org: g(0),
                dir: d,
                idtype: g(2),
                start: pnum(&g(3)),
                end: pnum(&g(4)),
            });
        } else if mode == "ORGANISMS" {
            orgs.insert(f[0].to_string(), params);
        }
    }
    (prom, orgs)
}

/// HomerConfig::checkMSet: the motif collection for `mset` (auto: the
/// organism's, from data/knownTFs/organism.table.txt).
fn check_mset(mset: &str, org: &str) -> String {
    let mut m = mset.to_string();
    if m == "auto" && !org.is_empty() && org != "null" {
        let table = homerdata::data_path("knownTFs")
            .and_then(|d| fs::read(d.join("organism.table.txt")).ok())
            .map(|b| String::from_utf8_lossy(&b).to_string())
            .unwrap_or_default();
        let mut found = None;
        for l in table.lines() {
            if l.starts_with('#') {
                continue;
            }
            let l = l.replace('\r', "");
            let f = psplit(&l);
            if f.len() > 1 && f[0] == org {
                found = Some(f[1].to_string());
            }
        }
        match found {
            Some(s) => {
                eprintln!(
                    "\tFound mset for \"{}\", will check against {} motifs",
                    org, s
                );
                m = s;
            }
            None => {
                eprintln!(
                    "\tCould not find mset for \"{}\", will check against all motifs",
                    org
                );
                m = "all".into();
            }
        }
    } else if m == "auto" {
        m = "all".into();
    }
    if !MOTIF_SETS.iter().any(|(n, _)| *n == m) {
        eprintln!(
            "\tWarning, couldn't find all.motifs for mset: \"{}\"\n\t\tUsing all motifs...",
            m
        );
        m = "all".into();
    }
    m
}

fn count_lines(path: &str) -> usize {
    match fs::read(path) {
        Ok(b) => {
            let n = b.iter().filter(|&&c| c == b'\n').count();
            n + (!b.is_empty() && *b.last().unwrap() != b'\n') as usize
        }
        Err(_) => fail(&format!("!!!!\nCould not open file {}\n!!!!", path)),
    }
}

fn first_col(lines: &[String]) -> Vec<String> {
    lines
        .iter()
        .map(|l| {
            psplit(&l.replace('\r', ""))
                .first()
                .unwrap_or(&"")
                .to_string()
        })
        .collect()
}

/// getPos.pl <group> [1]: the lines of group 1 (or 0).
fn get_pos(lines: &[String], negatives: bool) -> Vec<String> {
    let want = if negatives { "0" } else { "1" };
    lines
        .iter()
        .filter(|l| {
            let f = psplit(l);
            f.len() >= 2 && f[1] == want
        })
        .cloned()
        .collect()
}

/// A random temporary-file stem like Perl's rand() ("0.123456789012345").
fn tmp_id(rng: &mut pipeline::Rng) -> String {
    format!("0.{:015}", rng.below(1_000_000_000_000_000))
}

pub fn find_motifs_cmd(args: &[String]) {
    if args.len() < 3 {
        usage();
    }
    let start_time = std::time::Instant::now();
    let mut fg = args[0].clone();
    let promoters = args[1].clone();
    let out_dir = args[2].clone();
    let mut bg = String::new();
    let mut start: f64 = -300.0;
    let mut end: f64 = 50.0;
    let mut rand = false;
    let mut lens: Vec<usize> = Vec::new();
    let mut maxlen = 10.0;
    let mut use_gc = true;
    let mut noconv = false;
    let mut noweight = false;
    let mut redundant = 1.5;
    let mut nogo = false;
    let mut mask_files: Vec<String> = Vec::new();
    let mut opt_files: Vec<String> = Vec::new();
    let mut ontology: Vec<String> = Vec::new();
    let mut nomotif = false;
    let mut noknown = false;
    let mut group_flag = false;
    let mut norevopp = false;
    let mut float = false;
    let mut nomask = false;
    let mut mis = 1i32;
    let mut fasta = String::new();
    let mut num_s = 25usize;
    let mut reuse = false;
    let mut find = String::new();
    let mut binomial = false;
    let mut peaks = false;
    let mut mcheck = String::new();
    let mut mknown = String::new();
    let mut check = true;
    let mut nowarn = false;
    let mut keep_files = false;
    let mut nlen = 3usize;
    let mut expect = 0.0f64;
    let mut cpus = 1usize;
    let mut bits = false;
    let mut quick_mask = false;
    let mut rna_mode = false;
    let mut min_len = 0.0f64;
    let mut max_len = 1e10f64;
    let mut chopify = false;
    let mut basic = false;
    let mut fdr = 0usize;
    let mut nmax = 160usize;
    let mut neutral = false;
    let mut enhancers = String::new();
    let mut dump_fasta = false;
    let mut minlp = -10.0f64;
    let mut mset = "auto".to_string();
    let mut human_go = false;
    eprintln!("\nSelected Options:");
    eprintln!("\tInput file = {}", fg);
    eprintln!("\tPromoter Set = {}", promoters);
    eprintln!("\tOutput Directory = {}", out_dir);
    if promoters.contains("-mRNA") {
        eprintln!("\tRunning in mRNA mode (-norevopp -min 200 -max 10000 -noknown)");
        rna_mode = true;
        noknown = true;
        norevopp = true;
        min_len = 200.0;
        max_len = 10000.0;
    }
    let mut i = 3;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_default()
    };
    fn list(args: &[String], i: &mut usize, v: &mut Vec<String>) -> bool {
        // everything up to the next option; true if that reached the end
        loop {
            *i += 1;
            match args.get(*i) {
                Some(a) if !a.starts_with('-') => {
                    eprintln!("\t\t{}", a);
                    v.push(a.clone());
                    if *i >= args.len() - 1 {
                        return true;
                    }
                }
                _ => {
                    *i -= 1;
                    return false;
                }
            }
        }
    }
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-bg" => {
                bg = next(&mut i);
                eprintln!("\tbackground file: {}", bg);
            }
            "-len" => {
                let v = next(&mut i);
                lens = v
                    .split(',')
                    .filter(|s| !s.is_empty())
                    .map(|s| s.parse().unwrap_or_else(|_| fail("could not parse -len")))
                    .collect();
                maxlen = lens.iter().copied().max().unwrap_or(0) as f64;
                if lens.iter().any(|&l| !(2..=32).contains(&l)) {
                    fail("-len values must be between 2 and 32");
                }
            }
            "-enhancersOnly" | "-enhancers" => {
                if a == "-enhancers" {
                    enhancers = next(&mut i);
                    next(&mut i);
                }
            }
            "-neutral" => neutral = true,
            "-humanGO" => human_go = true,
            "-float" => float = true,
            "-minlp" => minlp = pnum(&next(&mut i)),
            "-mset" => mset = next(&mut i),
            "-seqlogo" => {
                eprintln!("\t-seqlogo: writing SVG logos (seqlogo/weblogo are not used)")
            }
            "-dumpFasta" => dump_fasta = true,
            "-nmax" => nmax = pnum(&next(&mut i)) as usize,
            // findMotifs.pl's -flip writes to an unnamed file and leaves the
            // group file as it was
            "-flip" => {}
            "-fdr" => {
                fdr = pnum(&next(&mut i)) as usize;
                eprintln!(
                    "\tWill randomize and repeat motif finding {} times to estimate FDR",
                    fdr
                );
            }
            "-g" => {
                group_flag = true;
                eprintln!("\t{} will be treated as a group file", fg);
            }
            "-basic" => basic = true,
            "-nofacts" => basic = false,
            "-keepFiles" => keep_files = true,
            "-chopify" => chopify = true,
            "-norevopp" => norevopp = true,
            "-depth" => {
                let v = next(&mut i);
                if !["low", "med", "high", "allnight"].contains(&v.as_str()) {
                    eprintln!("Don't understand {} as an optimization depth!", v);
                    std::process::exit(0);
                }
            }
            "-reuse" => reuse = true,
            "-rna" => {
                eprintln!("\tModifying analysis for RNA analysis");
                rna_mode = true;
                norevopp = true;
                noknown = true;
                mknown = RNA.into();
                mcheck = RNA.into();
            }
            "-opt" => {
                eprintln!("\tWill optimize motifs in the following files:");
                noknown = true;
                if list(args, &mut i, &mut opt_files) {
                    break;
                }
            }
            "-maskMotif" => {
                eprintln!("\tWill mask motifs in the following files:");
                if list(args, &mut i, &mut mask_files) {
                    break;
                }
            }
            "-ontology" => {
                if list(args, &mut i, &mut ontology) {
                    break;
                }
            }
            "-cpg" | "-CpG" => use_gc = false,
            "-noweight" => noweight = true,
            "-noredun" => redundant = 2.0,
            "-nomotif" => nomotif = true,
            "-peaks" => peaks = true,
            "-known" => noknown = false,
            "-noknown" => noknown = true,
            "-bits" => bits = true,
            "-homer1" => fail("-homer1 (the original homer program) is not supported by homer-rs"),
            "-homer2" => {}
            "-cache" | "-ps" => {
                next(&mut i);
            }
            "-quickMask" => quick_mask = true,
            "-p" | "-cpu" => {
                cpus = (pnum(&next(&mut i)) as usize).max(1);
            }
            // findMotifs.pl hands -olen to homer2 as "-o <#>", which the
            // output file option given after it overrides: no effect
            "-olen" => {
                next(&mut i);
            }
            "-nlen" => nlen = pnum(&next(&mut i)) as usize,
            "-e" => expect = pnum(&next(&mut i)),
            "-min" => min_len = pnum(&next(&mut i)),
            "-max" => max_len = pnum(&next(&mut i)),
            "-nowarn" => nowarn = true,
            "-rand" => rand = true,
            "-nogo" => nogo = true,
            "-mask" => nomask = false,
            "-nomask" => nomask = true,
            "-noconvert" => noconv = true,
            "-b" => binomial = true,
            "-mis" => mis = pnum(&next(&mut i)) as i32,
            "-S" => num_s = pnum(&next(&mut i)) as usize,
            "-fasta" | "-fastaBg" => fasta = next(&mut i),
            "-start" => start = pnum(&next(&mut i)),
            "-find" => find = next(&mut i),
            "-end" => end = pnum(&next(&mut i)),
            "-nocheck" => check = false,
            "-mknown" => mknown = next(&mut i),
            "-mcheck" => mcheck = next(&mut i),
            other => {
                eprintln!("!! {} is not recognized option!", other);
                usage();
            }
        }
        i += 1;
    }
    if !enhancers.is_empty() {
        fail("-enhancers is not supported by homer-rs findMotifs");
    }
    if human_go {
        fail(
            "-humanGO needs HOMER's homologene data (data/accession/homologene.data), which homer-rs does not use",
        );
    }
    if lens.is_empty() {
        lens = vec![8, 10, 12];
    }
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(cpus)
        .build_global();
    let strand = if norevopp { Strand::Pos } else { Strand::Both };
    let scoring = if binomial {
        Scoring::Binomial
    } else {
        Scoring::Hypergeometric
    };
    let mut rng = pipeline::Rng::new(0x5eed_f00d);
    let tmp = tmp_id(&mut rng);
    let out = PathBuf::from(&out_dir);
    let opath = |name: &str| out.join(name).to_string_lossy().to_string();
    let mut to_delete: Vec<String> = Vec::new();

    let num_lines = count_lines(&fg);
    if num_lines < 1 {
        eprintln!("There is no data in your input file ({})", fg);
        std::process::exit(0);
    }
    let _ = fs::create_dir_all(&out);

    let (prom, orgs) = load_config(&promoters);
    let fasta_mode_name = promoters == "FASTA" || promoters == "fasta";
    if fasta_mode_name {
        if fasta.is_empty() {
            if !find.is_empty() {
                fasta = "placeholder".into();
            } else {
                eprintln!("\n\t!Warning - no background FASTA file specified (Highly recommended)");
                eprintln!(
                    "\t!Your input sequences will be randomized to serve as a background instead.\n"
                );
                let text = fs::read(&fg)
                    .map(|b| String::from_utf8_lossy(&b).to_string())
                    .unwrap_or_default();
                let p = opath("scrambleBg.fasta");
                let _ = fs::write(&p, scramble_fasta(&text, &mut rng));
                fasta = p;
            }
        }
    } else if prom.is_none() && fasta.is_empty() {
        eprintln!("\n!!! {} not found in config.txt", promoters);
        eprintln!(
            "\tHOMER's promoter sets are found through the HOMER environment variable (the directory with config.txt)"
        );
        std::process::exit(0);
    }
    let org = prom
        .as_ref()
        .map(|p| p.org.clone())
        .unwrap_or_else(|| "null".into());
    let idtype = prom.as_ref().map(|p| p.idtype.clone()).unwrap_or_default();
    let seq_dir = prom.as_ref().map(|p| p.dir.clone()).unwrap_or_default();
    let max_tss = prom.as_ref().map(|p| p.end).unwrap_or(0.0);
    let prom_offset = prom.as_ref().map(|p| p.start).unwrap_or(0.0);
    let pfile = |suffix: &str| seq_dir.join(format!("{}.{}", promoters, suffix));
    let mut custom_go = true;
    if let Some(params) = orgs.get(&org) {
        custom_go = params.len() > 2 && params[2] == "custom";
    }
    if custom_go {
        eprintln!("\tUsing custom gene IDs for GO analysis");
    }
    let mset = check_mset(&mset, &org);

    let _ = fs::write(
        opath("motifFindingParameters.txt"),
        format!("cmd = homer-rs findMotifs {}\n", args.join(" ")),
    );

    let ug_fg = opath("targetIDs.ug.txt");
    let ug_bg = opath("backgroundIDs.ug.txt");
    let seq_file = opath("seq.tsv");
    let group_file = opath("group.ug.txt");
    let adj_file = opath("group.adj");
    let redun_file = opath(&format!("{}.redun.tmp", tmp));
    fn finish(files: &[String], keep_files: bool) -> ! {
        if !keep_files {
            for f in files {
                let _ = fs::remove_file(f);
            }
        }
        std::process::exit(0);
    }
    let clean_up_and_exit = |files: &[String]| finish(files, keep_files);

    if group_flag {
        let lines = read_lines(&fg).unwrap_or_default();
        let t = opath("targetIDs.group.txt");
        let _ = fs::write(&t, join_lines(&get_pos(&lines, false)));
        bg = fg.clone();
        fg = t;
    }
    let num_lines = count_lines(&fg);

    let mut fg_ids: Vec<String> = Vec::new();
    let mut seq_lines: Vec<String> = Vec::new();
    let mut group: Vec<String> = Vec::new();
    if !reuse && fasta.is_empty() {
        eprintln!("\n\tProgress: Step1 - Convert input file to {} IDs", idtype);
        let fl = read_lines(&fg).unwrap_or_default();
        let bl = if bg.is_empty() {
            None
        } else {
            Some(read_lines(&bg).unwrap_or_else(|| fail(&format!("Could not open {}", bg))))
        };
        let (ugf, ugb) = if noconv || idtype == "null" || idtype == "custom" {
            if noconv {
                eprintln!("\tskipping - file already converted");
            }
            (fl, bl)
        } else {
            let col = match idtype.as_str() {
                "unigene" => 2,
                "refseq" => 3,
                "ensembl" => 4,
                "orf" | "tair" => 5,
                "name" | "symbol" => 6,
                _ => 1,
            };
            let conv = load_conv(&org, col).unwrap_or_else(|| {
                fail(&format!(
                    "could not find ID file for organism = {} ({}2gene.tsv does not exist)",
                    org, org
                ))
            });
            (
                convert_ids(&fl, &conv, false),
                bl.map(|b| convert_ids(&b, &conv, false)),
            )
        };
        let _ = fs::write(&ug_fg, join_lines(&ugf));
        to_delete.push(ug_fg.clone());
        if let Some(b) = &ugb {
            let _ = fs::write(&ug_bg, join_lines(b));
            to_delete.push(ug_bg.clone());
        }
        let n = ugf.len();
        let pct = n as f64 / num_lines as f64;
        eprintln!(
            "\tPercentage of IDs converted into {}: {:.1}% ({} out of {})",
            idtype,
            pct * 100.0,
            n,
            num_lines
        );
        if pct < 0.05 {
            eprintln!("!!!! Homer converted less than 5% of the rows in your file.");
            eprintln!("!!!! Check to be sure the input file has valid gene identifiers");
            eprintln!("!!!! Check to be sure the input file has valid gene identifiers");
            if !nowarn {
                clean_up_and_exit(&to_delete);
            }
        }
        if peaks {
            let ids: HashSet<String> = first_col(&ugf).into_iter().collect();
            let pos = read_lines(&pfile("pos").to_string_lossy()).unwrap_or_default();
            let mut s = String::new();
            for l in pos {
                let l = l.replace('\r', "");
                let f = psplit(&l);
                if f.is_empty() || !ids.contains(f[0]) {
                    continue;
                }
                let g = |k: usize| f.get(k).copied().unwrap_or("");
                let (mut a, mut b) = (
                    pnum(g(2)) - prom_offset - 150.0,
                    pnum(g(2)) - prom_offset + 50.0,
                );
                if pnum(g(4)) == 1.0 {
                    a = pnum(g(3)) + prom_offset - 50.0;
                    b = pnum(g(3)) + prom_offset + 150.0;
                }
                s.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\n",
                    f[0],
                    g(1),
                    crate::results::perl_num(a),
                    crate::results::perl_num(b),
                    g(4),
                    g(5)
                ));
            }
            print!("{}", s);
            clean_up_and_exit(&to_delete);
        }
        eprintln!("\n\tProgress: Step2 - prepare sequence files");
        let start_file = pfile(if nomask { "seq" } else { "mask" });
        let raw = fs::read(&start_file).unwrap_or_else(|_| {
            fail(&format!(
                "Could not open sequence file {}",
                start_file.display()
            ))
        });
        let text = String::from_utf8_lossy(&raw);
        let lines = if !rna_mode {
            if start < -max_tss || start > max_tss {
                eprintln!(
                    "Sequence start = {} is out of range (+/-{})",
                    crate::results::perl_num(start),
                    crate::results::perl_num(max_tss)
                );
                std::process::exit(0);
            }
            if end < -max_tss || end > max_tss {
                eprintln!(
                    "Sequence end = {} is out of range (+/-{})",
                    crate::results::perl_num(end),
                    crate::results::perl_num(max_tss)
                );
                std::process::exit(0);
            }
            if end < start || end - start < maxlen {
                eprintln!("Start and End values are too close!");
                std::process::exit(0);
            }
            // getPartOfPromoter.pl <file> <start> <end> <offset>
            let off = (start - prom_offset) as i64;
            let len = (end - start) as i64;
            text.split_inclusive('\n')
                .map(|l| {
                    let l = l.strip_suffix('\n').unwrap_or(l);
                    let f = psplit(l);
                    let s = f.get(1).copied().unwrap_or("");
                    let o = off.max(0) as usize;
                    let part = if o <= s.len() {
                        let e = (o + len.max(0) as usize).min(s.len());
                        &s[o..e]
                    } else {
                        ""
                    };
                    format!("{}\t{}", f.first().unwrap_or(&""), part)
                })
                .collect::<Vec<_>>()
        } else {
            lines_of(&text)
        };
        drop(raw);
        seq_lines = clean_up_sequences(&lines, min_len, max_len);
        to_delete.push(seq_file.clone());
        fg_ids = first_col(&ugf);
        if find.is_empty() {
            eprintln!("\n\tProgress: Step3 - creating foreground/background file");
            group = match &ugb {
                Some(b) => make_binary(b, &ugf),
                None => {
                    let base = read_lines(&pfile("base").to_string_lossy()).unwrap_or_default();
                    make_binary(&base, &ugf)
                }
            };
            to_delete.push(group_file.clone());
        }
    } else if !fasta.is_empty() {
        eprintln!("\tParsing FASTA format files...");
        let text = fs::read(&fg)
            .map(|b| String::from_utf8_lossy(&b).to_string())
            .unwrap_or_default();
        let t2 = clean_up_sequences(&fasta2tab(&text), min_len, max_len);
        let t1 = clean_up_peak_file(&t2, "");
        if !find.is_empty() {
            let set = seqset_from(&t1, None);
            let mut motifs = motif::read_motif_file(&find)
                .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", find)));
            let packed = scan::Packed::new(&set.seqs);
            let res = known::find_sites(&set, &packed, &mut motifs, strand, None);
            print!(
                "FASTA ID\tOffset\tSequence\tMotif Name\tStrand\tMotifScore\n{}",
                res
            );
            // HOMER leaves its cleaned-up copy of the targets behind
            let _ = fs::write(opath(&format!("{}.seq2.tmp", tmp)), join_lines(&t2));
            std::process::exit(0);
        }
        let btext = fs::read(&fasta)
            .map(|b| String::from_utf8_lossy(&b).to_string())
            .unwrap_or_default();
        let mut b = fasta2tab(&btext);
        if chopify {
            b = chop_up_background(&t1, &b);
        }
        let b = clean_up_peak_file(&clean_up_sequences(&b, 0.0, 1e10), "BG");
        seq_lines = t1.clone();
        seq_lines.extend(b);
        group = make_binary(&seq_lines, &t1);
        to_delete.push(seq_file.clone());
        to_delete.push(group_file.clone());
    }

    if rand {
        eprintln!("Randomizing Group File!!");
        group = randomize_group(&group, &mut rng);
    }

    let mut adj: Vec<String> = Vec::new();
    if find.is_empty() && !reuse {
        eprintln!("\n\tProgress: Step4 - removing redundant promoters");
        let redun = if redundant > 1.99 {
            eprintln!("\tskipping...");
            group.clone()
        } else if !fasta.is_empty() {
            group.clone()
        } else {
            adjust_redun(&group, &pfile("redun"))
        };
        to_delete.push(redun_file.clone());
        if dump_fasta {
            eprintln!("\tDumping FASTA files of target and background sequences...");
            for (neg, name) in [(false, "target.fa"), (true, "background.fa")] {
                let ids: HashSet<String> = first_col(&get_pos(&redun, neg)).into_iter().collect();
                let keep: Vec<String> = seq_lines
                    .iter()
                    .filter(|l| ids.contains(psplit(l).first().copied().unwrap_or("")))
                    .cloned()
                    .collect();
                let _ = fs::write(opath(name), tab2fasta(&keep));
            }
        }
        eprintln!("\n\tProgress: Step5 - adjusting background sequences for GC/CpG content...");
        adj = if noweight {
            eprintln!("\tskipping...");
            redun.clone()
        } else if rna_mode {
            redun.clone()
        } else if fasta.is_empty() {
            let wf = pfile(if use_gc { "gcbins" } else { "cgbins" });
            let bins = read_lines(&wf.to_string_lossy()).unwrap_or_default();
            assign_weights(&redun, &bins)
        } else {
            assign_weights(&redun, &gc_bins(&seq_lines, !use_gc))
        };
        if keep_files {
            let _ = fs::write(&group_file, join_lines(&group));
            let _ = fs::write(&redun_file, join_lines(&redun));
        }
        to_delete.push(adj_file.clone());
    }

    if find.is_empty() {
        // the files homer2 reads
        if !reuse {
            let _ = fs::write(&seq_file, join_lines(&seq_lines));
            let _ = fs::write(&adj_file, join_lines(&adj));
        }
        let mut set = SeqSet::read(&seq_file, Some(&adj_file))
            .unwrap_or_else(|e| fail(&format!("Could not read {}: {}", seq_file, e)));
        drop(seq_lines);
        if !reuse && !noweight && nlen > 0 {
            eprintln!("\n\tNormalizing lower order oligos using homer2");
            let nout = opath("seq.autonorm.tsv");
            set.normalize(nlen, strand, Some(&nout), neutral, nmax)
                .unwrap_or_else(|e| fail(&e.to_string()));
            for q in set.seqs.iter_mut() {
                q.w = format!("{:.6}", q.w).parse().unwrap_or(q.w);
            }
            set.recount();
            let _ = fs::write(&adj_file, set.group_file());
        }
        eprintln!("\n\tProgress: Step6 - Gene Ontology Enrichment Analysis");
        if nogo || !fasta.is_empty() {
            eprintln!("\tSkipping...");
        } else if noconv || custom_go || !ontology.is_empty() {
            eprintln!(
                "\t!! GO analysis with custom gene IDs or ontologies is not supported by homer-rs; skipping"
            );
        } else {
            let ids = first_col(&read_lines(&fg).unwrap_or_default());
            let bg_ids = if bg.is_empty() {
                None
            } else {
                Some(first_col(&read_lines(&bg).unwrap_or_default()))
            };
            go::find_go_bg(&ids, bg_ids.as_deref(), &org, &out_dir);
        }
        if !mask_files.is_empty() {
            eprintln!("Masking given motifs...");
            let mut text = String::new();
            for f in &mask_files {
                if let Ok(b) = fs::read(f) {
                    text.push_str(&String::from_utf8_lossy(&b));
                }
            }
            let mut mm = motif::parse_motifs(&text);
            known::mask_sites(&mut set, &mut mm, strand);
            // homer2 mask writes the sequences in its internal order, the
            // reverse of the file's, and seq.tsv is replaced by that
            set.seqs.reverse();
            if keep_files {
                let mut s = String::new();
                for q in set.seqs.iter().rev() {
                    s.push_str(&format!("{}\t{}\n", q.name, q.to_ascii()));
                }
                let _ = fs::write(&seq_file, s);
            }
        }
        eprintln!("\n\tProgress: Step7 - Known motif enrichment");
        let do_known = !(noknown || reuse);
        if !do_known {
            eprintln!("\tSkipping...");
        }
        let motif_text = if !do_known {
            String::new()
        } else if mknown == RNA {
            include_str!("../data/knownTFs/known.rna.motifs").to_string()
        } else if !mknown.is_empty() {
            String::from_utf8_lossy(
                &fs::read(&mknown)
                    .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", mknown))),
            )
            .to_string()
        } else {
            MOTIF_SETS
                .iter()
                .find(|(n, _)| *n == mset)
                .map(|(_, t)| t.to_string())
                .unwrap_or_default()
        };
        eprintln!("\n\tProgress: Step8 - De novo motif finding (HOMER)");
        if nomotif {
            eprintln!("\tSkipping...");
        } else if !opt_files.is_empty() {
            // HOMER concatenates the -opt files into a temporary file that
            // it never removes
            let mut b: Vec<u8> = Vec::new();
            for f in &opt_files {
                b.extend(fs::read(f).unwrap_or_default());
            }
            let _ = fs::write(opath(&format!("{}.seq1.tmp", tmp)), b);
        }
        fmg::run_stages(
            &set,
            &out_dir,
            fmg::Stages {
                motifs: motif::parse_motifs(&motif_text),
                do_known,
                do_denovo: !nomotif,
                check,
                rna: rna_mode,
                float,
                known_bits: false,
                bits,
                basic,
                // findMotifs.pl passes compareMotifs.pl -rna without -norevopp
                compare_norevopp: false,
                mcheck: if mcheck.is_empty() {
                    None
                } else {
                    Some(mcheck.clone())
                },
                mset: mset.clone(),
                strand,
                scoring,
                lens,
                num_motifs: num_s,
                mismatches: mis,
                cpus,
                quick_mask,
                olen: 0,
                omax: 160,
                expect: (expect > 0.0).then_some(expect),
                minlp: Some(minlp),
                opt_files,
                oligo: false,
                fdr_runs: fdr,
                seed: 1,
                keep_files: false,
            },
            start_time,
        );
        eprintln!("\tJob finished\n");
    } else {
        // scan the target promoters
        let mut seen = HashSet::new();
        let ids: Vec<String> = fg_ids
            .into_iter()
            .filter(|x| seen.insert(x.clone()))
            .collect();
        let map: HashMap<String, (i32, f64)> = ids.iter().map(|x| (x.clone(), (1, 1.0))).collect();
        let set = seqset_from(&seq_lines, Some(&map));
        let mut motifs = motif::read_motif_file(&find)
            .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", find)));
        let packed = scan::Packed::new(&set.seqs);
        let res = known::find_sites(&set, &packed, &mut motifs, strand, Some(start as i32));
        let mut s = String::from(
            "GeneID\tPromoterID\tOffset\tSequence\tMotif Name\tStrand\tMotifScore\tUnigene\tRefseq\tEnsembl\tName\tAlias\tOrf\tChr\tDescription\tType\n",
        );
        let conv = load_conv(&org, 1).unwrap_or_default();
        let conv_lines = convert_ids(&lines_of(&res), &conv, true);
        // addData.pl <file> <org>.description
        let mut desc: HashMap<String, Vec<String>> = HashMap::new();
        if let Some(p) = homerdata::data_path("accession") {
            if let Ok(b) = fs::read(p.join(format!("{}.description", org))) {
                for l in lines_of(&String::from_utf8_lossy(&b)) {
                    let l = l.replace('\r', "");
                    let f = psplit(&l);
                    if f.is_empty() {
                        continue;
                    }
                    desc.insert(
                        f[0].to_string(),
                        f[1..].iter().map(|x| x.to_string()).collect(),
                    );
                }
            }
        }
        for l in conv_lines {
            let f = psplit(&l);
            let mut row: Vec<String> = f.iter().map(|x| x.to_string()).collect();
            if let Some(d) = f.first().and_then(|n| desc.get(*n)) {
                row.extend(d.iter().cloned());
            }
            let joined = row.join("\t");
            s.push_str(&psplit(&joined).join("\t"));
            s.push('\n');
        }
        print!("{}", s);
    }
    clean_up_and_exit(&to_delete);
}

/// homer2's reading of a seq file (name<TAB>sequence lines) with an
/// optional group map (sequences not in it are skipped).
fn seqset_from(lines: &[String], groups: Option<&HashMap<String, (i32, f64)>>) -> SeqSet {
    let mut seqs = Vec::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 2 {
            continue;
        }
        let (g, w) = match groups {
            Some(m) => match m.get(f[0]) {
                Some(v) => *v,
                None => continue,
            },
            None => (1, 1.0),
        };
        seqs.push(crate::seq::Seq {
            name: f[0].to_string(),
            s: crate::seq::encode(f[1]),
            g,
            w,
        });
    }
    SeqSet::from_seqs(seqs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(s: &[&str]) -> Vec<String> {
        s.iter().map(|x| x.to_string()).collect()
    }

    #[test]
    fn fasta_and_cleanup() {
        let t = fasta2tab("# c\n>a b \nACgt\nNN\n\n>\r\nrykA\n>a\nAC\n");
        assert_eq!(t, v(&["a b\tACgtNN", "P1\trykA", "a\tAC"]));
        let c = clean_up_sequences(&t, 3.0, 1e10);
        assert_eq!(c, v(&["a b\tACGTNN", "P1\tNNNA"]));
        let p = clean_up_peak_file(&v(&["a\tA", "a\tC", "a\tG", "b"]), "BG");
        assert_eq!(p, v(&["BGa\tA", "BGa-Dup1\tC", "BGa-Dup2\tG", "BGb"]));
    }

    #[test]
    fn binary_and_redundancy() {
        let g = make_binary(&v(&["x", "y", "x", "z"]), &v(&["z\t5", "q"]));
        assert_eq!(g, v(&["x\t0", "y\t0", "z\t1", "q\t1"]));
        assert_eq!(strip_tag("NM_1-HOMER2", "-HOMER"), "NM_1");
        assert_eq!(strip_tag("a-Dupx-Dup3b", "-Dup"), "a-Dupxb");
    }
}
