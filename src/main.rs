mod adjustp;
mod analyzehic;
mod annotate;
mod annotate_cov;
mod annotate_extra;
mod annotate_hist;
mod bigwig;
mod compare;
mod denovo;
mod deseq2;
mod diffexp;
mod diffpeaks;
mod edger;
mod findmotifs;
mod findpeaks;
mod fmg;
mod gcbias;
mod genome;
mod go;
mod groseq;
mod hicpca;
mod hicscripts;
mod homerdata;
mod known;
mod limma;
mod locfit;
mod makebigwig;
mod mergepeaks;
mod methylc;
mod motif;
mod peaks;
mod petags;
mod pipeline;
mod results;
mod rfmt;
mod rmath;
mod rnaquant;
mod scan;
mod scripts;
mod seq;
mod sparse;
mod stats;
mod tads;
mod tags;
mod tssscripts;
mod ucsc;
mod uniqmap;
mod decontam;
mod homertools;
mod homertools2;
mod mappable;

use seq::{SeqSet, Strand};
use stats::{Scorer, Scoring};
use std::fs;
use std::io::Write;
use std::process::exit;

fn usage() -> ! {
    eprintln!(
        "
\thomer-rs <command> [options]

\tCommands (options follow homer2):
\t\tknown  score known motifs for enrichment
\t\tfind   find instances of motifs
\t\tmask   replace motif instances in the sequences with N
\t\tnorm   autonormalize background sequence weights
\t\tdenovo discover motifs de novo (-len -S -mis -T -minlp -e)
\t\tcompareMotifs     de-duplicate motifs and match them to known motifs (HTML report)
\t\tfindMotifsGenome  full peak-to-motif pipeline (run without arguments for help)\n\t\tfindMotifs        motifs in promoters of a gene list or in FASTA files (findMotifs.pl)
\t\tmakeTagDirectory  build a tag directory from SAM/BED alignments
\t\tfindPeaks         call peaks, regions or TSS clusters from a tag directory
\t\tgetDifferentialPeaks  peaks with different read counts in two tag directories
\t\tmergePeaks        merge or compare peak files
\t\tanalyzeRepeats    quantify reads in genes (RNA-seq) or repeats
\t\tannotatePeaks     annotate peaks with genes, read counts, motifs; histograms
\t\tfindGO            gene ontology enrichment of a gene list (HOMER organism packages)
\t\tanalyzeHiC        Hi-C contact matrices and the background model
\t\tfindTADsAndLoops  TADs, loops, directionality and insulation from Hi-C
\t\trunHiCpca         Hi-C compartments: principal components of the correlation matrix
\t\tfindHiCCompartments  compartment domains from runHiCpca's PC1
\t\tfindHiCDomains / annotateInteractions / merge2Dbed / tagDir2HiCsummary / getHiCcorrDiff
\t\t                  HOMER's Hi-C helper scripts (with or without .pl)
\t\tmakeUCSCfile      bedGraph or bigWig browser tracks from a tag directory
\t\tmakeBigWig        bigWig tracks placed in a web directory (makeBigWig.pl)
\t\tbedGraphToBigWig  bedGraph to bigWig, as UCSC's tool
\t\tpos2bed / bed2pos convert between HOMER peak files and BED
\t\tresizePosFile     resize/move peaks (resizePosFile.pl)
\t\tadjustPeakFile    resize, move, recenter or filter peaks (adjustPeakFile.pl)
\t\tgetFocalPeaks     peaks above a focus ratio (getFocalPeaks.pl)
\t\tgetDistalPeaks    peaks distal (or proximal) to TSS (getDistalPeaks.pl)
\t\ttagDir2bed        tag directory to BED reads (tagDir2bed.pl)
\t\taddData           append columns from a second file by ID (addData.pl)
\t\tmergeData         join two files on their first column (mergeData.pl)
\t\tgetTopPeaks       top N peaks by score (getTopPeaks.pl)
\t\tgetPos            positive (or negative) IDs of a group file (getPos.pl)
\t\taddDataHeader     append columns with a header row by ID (addDataHeader.pl)
\t\tgetChrLengths     sequence lengths of FASTA files (getChrLengths.pl)
\t\tgetRandomReads    random subsample of a tag directory (getRandomReads.pl)
\t\tgetPartOfPromoter part of each promoter sequence (getPartOfPromoter.pl)
\t\tgetGenesInCategory  gene IDs of an ontology term (getGenesInCategory.pl)
\t\tadjustPvalueMatrix  Benjamini-Hochberg correction of a p-value matrix
\t\tgetDiffExpression   differential expression with DESeq2, edgeR or limma (no R needed)
\t\tgetDifferentialPeaksReplicates  differential peaks between replicate tag directories

\tInputs:
\t\t-s <seq file> -g <group file>   tab-delimited sequence and group files
\t\t-i <FASTA> -b <FASTA>           or target and background FASTA files
\t\t-m <motif file>

\tOptions:
\t\t-o <file>            output (default: stdout)
\t\t-mout <file>         write motifs with statistics (known)
\t\t-strand <+|-|both>   default: both
\t\t-stat <hypergeo|binomial|zscore>  default: binomial (zscore: denovo only)
\t\t-nlen <#> -nmax <#> -nout <file> -neutral   autonormalization
\t\t-opt                 optimize each motif's threshold (known)
\t\t-opt <motif file>    refine these motifs, resized to -len, instead of searching (denovo)
\t\t-oligos <file>       write each oligo's enrichment after the global search (denovo)
\t\t-rand                randomize target/background labels (denovo; differs run to run)
\t\t-maxBack <#>         max background fraction for -opt (default 0.5)
\t\t-offset <#>          position offset for find (default: midpoint)
\t\t-mscore              report each sequence's best motif score (find)
\t\t-siteReduce <#>      flag motifs sharing this fraction of sites with a better one (known)
\t\t-olen <#> -omax <#> -oout <file>   lower-order oligo normalization (denovo)
\t\t-quickMask / -nozoops / -blen <#>  faster de novo masking and its settings
\t\t-p <#>               threads (default: all cores)
"
    );
    exit(1);
}

fn fail(msg: &str) -> ! {
    eprintln!("!!! {} !!!", msg);
    exit(1);
}

#[derive(Default)]
struct Opts {
    seq_file: Option<String>,
    group_file: Option<String>,
    fasta: Option<String>,
    bg_fasta: Option<String>,
    motif_file: Option<String>,
    out: Option<String>,
    mout: Option<String>,
    nout: Option<String>,
    strand: Option<Strand>,
    scoring: Option<Scoring>,
    nlen: usize,
    nmax: Option<usize>,
    neutral: bool,
    opt: bool,
    max_back: Option<f64>,
    offset: Option<i32>,
    cpus: Option<usize>,
    odir: Option<String>,
    len: Option<usize>,
    mis: Option<i32>,
    num_motifs: Option<usize>,
    trials: Option<usize>,
    minlp: Option<f64>,
    expect: Option<f64>,
    mscore: bool,
    site_reduce: Option<f64>,
    olen: usize,
    omax: Option<usize>,
    oout: Option<String>,
    quick_mask: bool,
    nozoops: bool,
    blen: Option<i32>,
    /// denovo -opt <motif file>: optimize these motifs instead of searching
    opt_file: Option<String>,
    /// denovo -oligos <file>
    oligos: Option<String>,
    /// denovo -rand: shuffle target/background labels
    rand: bool,
}

fn parse(args: &[String], denovo: bool) -> Opts {
    let mut o = Opts::default();
    let mut i = 0;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_else(|| usage())
    };
    while i < args.len() {
        match args[i].as_str() {
            "-s" => o.seq_file = Some(next(&mut i)),
            "-g" => o.group_file = Some(next(&mut i)),
            "-i" => o.fasta = Some(next(&mut i)),
            "-b" => o.bg_fasta = Some(next(&mut i)),
            "-m" => o.motif_file = Some(next(&mut i)),
            "-o" => o.out = Some(next(&mut i)),
            "-mout" => o.mout = Some(next(&mut i)),
            "-odir" => o.odir = Some(next(&mut i)),
            "-nout" => o.nout = Some(next(&mut i)),
            "-p" => o.cpus = next(&mut i).parse().ok(),
            "-opt" if denovo => o.opt_file = Some(next(&mut i)),
            "-opt" => o.opt = true,
            "-oligos" if denovo => o.oligos = Some(next(&mut i)),
            "-rand" if denovo => o.rand = true,
            "-sites" if denovo => {
                // homer2 opens this file for predicted sites but never writes it
                let f = next(&mut i);
                if fs::write(&f, "").is_err() {
                    fail(&format!("Could not open {} for writing sites", f));
                }
            }
            "-speed" if denovo => {
                // accepted for compatibility; HOMER does not use the setting
                let v = next(&mut i);
                if v != "auto" && v != "constant" {
                    fail(&format!("option \"-speed {}\" not valid", v));
                }
            }
            "-neutral" => o.neutral = true,
            "-nlen" => o.nlen = next(&mut i).parse().unwrap_or(0),
            "-nmax" => o.nmax = next(&mut i).parse().ok(),
            "-maxBack" => o.max_back = next(&mut i).parse().ok(),
            "-offset" => o.offset = next(&mut i).parse().ok(),
            "-len" => o.len = next(&mut i).parse().ok(),
            "-mis" => o.mis = next(&mut i).parse().ok(),
            "-S" => o.num_motifs = next(&mut i).parse().ok(),
            "-T" => o.trials = next(&mut i).parse().ok(),
            "-minlp" => o.minlp = next(&mut i).parse().ok(),
            "-e" => o.expect = next(&mut i).parse().ok(),
            "-fullMask" => o.quick_mask = false,
            "-quickMask" => o.quick_mask = true,
            "-zoops" => o.nozoops = false,
            "-nozoops" => o.nozoops = true,
            "-mscore" => o.mscore = true,
            "-siteReduce" => o.site_reduce = next(&mut i).parse().ok(),
            "-olen" => o.olen = next(&mut i).parse().unwrap_or(0),
            "-omax" => o.omax = next(&mut i).parse().ok(),
            "-oout" => o.oout = Some(next(&mut i)),
            "-blen" => o.blen = next(&mut i).parse().ok(),
            "-tmp" => {
                // accepted for compatibility; no temporary file is written
                next(&mut i);
            }
            "-cache" => {
                // accepted for compatibility; no cache is needed
                next(&mut i);
            }
            "-stat" => {
                o.scoring = match next(&mut i).as_str() {
                    "hypergeo" => Some(Scoring::Hypergeometric),
                    "binomial" => Some(Scoring::Binomial),
                    "zscore" if denovo => Some(Scoring::Zscore),
                    other if denovo => fail(&format!("option \"-stat {}\" not valid", other)),
                    _ => o.scoring,
                }
            }
            "-strand" => {
                o.strand = Some(match next(&mut i).as_str() {
                    "+" => Strand::Pos,
                    "-" => Strand::Neg,
                    "both" => Strand::Both,
                    other => fail(&format!("Could not recognize -strand \"{}\"", other)),
                })
            }
            other => {
                eprintln!("!!! Unknown option: {} !!!", other);
                usage()
            }
        }
        i += 1;
    }
    o
}

fn write_out(path: &Option<String>, text: &str) {
    match path {
        Some(p) => {
            if fs::write(p, text).is_err() {
                fail(&format!("Could not open {} for writing output", p));
            }
        }
        None => {
            let stdout = std::io::stdout();
            let _ = stdout.lock().write_all(text.as_bytes());
        }
    }
}

const MOTIF_SETS: [(&str, &str); 6] = [
    ("all", include_str!("../data/knownTFs/all/known.motifs")),
    (
        "vertebrates",
        include_str!("../data/knownTFs/vertebrates/known.motifs"),
    ),
    (
        "insects",
        include_str!("../data/knownTFs/insects/known.motifs"),
    ),
    ("worms", include_str!("../data/knownTFs/worms/known.motifs")),
    (
        "plants",
        include_str!("../data/knownTFs/plants/known.motifs"),
    ),
    ("yeast", include_str!("../data/knownTFs/yeast/known.motifs")),
];

/// Libraries used to name de novo motifs (HOMER's <set>/all.motifs).
const CHECK_SETS: &[(&str, &str)] = &[
    ("all", include_str!("../data/knownTFs/all/all.motifs")),
    (
        "vertebrates",
        include_str!("../data/knownTFs/vertebrates/all.motifs"),
    ),
    (
        "insects",
        include_str!("../data/knownTFs/insects/all.motifs"),
    ),
    ("worms", include_str!("../data/knownTFs/worms/all.motifs")),
    ("plants", include_str!("../data/knownTFs/plants/all.motifs")),
    ("yeast", include_str!("../data/knownTFs/yeast/all.motifs")),
];

fn read_text(path: &str) -> String {
    String::from_utf8_lossy(
        &fs::read(path).unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", path))),
    )
    .to_string()
}

fn check_library(mcheck: &Option<String>, mset: &str) -> String {
    match mcheck {
        Some(path) => read_text(path),
        None => CHECK_SETS
            .iter()
            .find(|(name, _)| *name == mset)
            .map(|(_, text)| text.to_string())
            .unwrap_or_else(|| fail(&format!("unknown -mset \"{}\"", mset))),
    }
}

fn report(all_motifs: &str, library: &str, out_dir: &str, opt: &compare::Options) {
    let label = format!("{}/", out_dir);
    match compare::write_report(
        all_motifs,
        library,
        std::path::Path::new(out_dir),
        &label,
        opt,
    ) {
        Ok((n_in, kept)) => {
            eprintln!("\t{} reduced to {} motifs", n_in, kept.len());
            for (i, (_, pvalue, best)) in kept.iter().enumerate() {
                eprintln!(
                    "\t\t{} of {} ({}) similar to {}",
                    i + 1,
                    kept.len(),
                    pvalue,
                    best
                );
            }
        }
        Err(e) => fail(&format!("Could not write de novo report: {}", e)),
    }
}

/// `homer-rs compareMotifs <motif file> <output directory> [options]`
fn compare_motifs(args: &[String]) {
    if args.len() < 2 {
        eprintln!(
            "\n\thomer-rs compareMotifs <motifs file> <output directory> [-known <motif file>] [-mset <set>]\n\t\t[-reduceThresh <#>] [-matchThresh T<#>] [-norevopp] [-cpu <#>]\n"
        );
        exit(1);
    }
    let mut opt = compare::Options::default();
    let mut known: Option<String> = None;
    let mut mset = "all".to_string();
    let mut i = 2;
    while i < args.len() {
        let flag = args[i].clone();
        let mut next = || -> String {
            i += 1;
            args.get(i)
                .cloned()
                .unwrap_or_else(|| fail("missing option value"))
        };
        match flag.as_str() {
            "-known" => known = Some(next()),
            "-mset" => mset = next(),
            "-reduceThresh" => {
                opt.reduce_thresh = next()
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -reduceThresh"))
            }
            "-matchThresh" => {
                let v = next();
                opt.top_n = v
                    .strip_prefix('T')
                    .and_then(|n| n.parse().ok())
                    .unwrap_or_else(|| fail("-matchThresh must be T<#>"));
            }
            "-norevopp" => opt.norevopp = true,
            "-nofacts" => {}
            "-cpu" | "-p" => {
                let n: usize = next().parse().unwrap_or(1);
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n.max(1))
                    .build_global();
            }
            other => fail(&format!("Didn't recognize \"{}\"", other)),
        }
        i += 1;
    }
    eprintln!("\tDetermining similar motifs...");
    report(
        &read_text(&args[0]),
        &check_library(&known, &mset),
        &args[1],
        &opt,
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let Some(run) = args.get(1).and_then(|c| scripts::lookup(c)) {
        run(&args[2..]);
        return;
    }
    if let Some(run) = args.get(1).and_then(|c| hicscripts::lookup(c)) {
        run(&args[2..]);
        return;
    }
    if let Some(run) = args.get(1).and_then(|c| tssscripts::lookup(c)) {
        run(&args[2..]);
        return;
    }
    // commands with their own usage text print it when given no arguments
    const OWN_USAGE: &[&str] = &[
        "findMotifsGenome",
        "findMotifsGenome.pl",
        "analyzeRepeats",
        "analyzeRepeats.pl",
        "mergePeaks",
        "getDifferentialPeaks",
        "findPeaks",
        "analyzeHiC",
        "annotatePeaks",
        "annotatePeaks.pl",
        "findMotifs",
        "findMotifs.pl",
        "findGO",
        "findGO.pl",
        "findTADsAndLoops",
        "findTADsAndLoops.pl",
        "runHiCpca",
        "runHiCpca.pl",
        "findHiCCompartments",
        "findHiCCompartments.pl",
        "makeTagDirectory",
        "makeUCSCfile",
        "bedGraphToBigWig",
        "deseq2",
        "limma",
        "edger",
        "makeBigWig.pl",
        "makeBigWig",
        "pos2bed.pl",
        "pos2bed",
        "adjustPvalueMatrix.pl",
        "getDiffExpression.pl",
        "getDifferentialPeaksReplicates.pl",
        "getDifferentialPeaksReplicates",
        "getDiffExpression",
        "adjustPvalueMatrix",
        "bed2pos.pl",
        "bed2pos",
        "homerTools",
        "getMappableRegions",
    ];
    if args.len() < 2 || (args.len() < 3 && !OWN_USAGE.contains(&args[1].as_str())) {
        usage();
    }
    let cmd = args[1].as_str();
    if cmd == "findMotifsGenome" || cmd == "findMotifsGenome.pl" {
        fmg::find_motifs_genome(&args[2..]);
        return;
    }
    if cmd == "analyzeRepeats" || cmd == "analyzeRepeats.pl" {
        rnaquant::analyze_repeats_cmd(&args[2..]);
        return;
    }
    if cmd == "mergePeaks" {
        mergepeaks::merge_peaks_cmd(&args[2..]);
        return;
    }
    if cmd == "getDifferentialPeaks" {
        findpeaks::differential_peaks_cmd(&args[2..]);
        return;
    }
    if cmd == "findPeaks" {
        findpeaks::find_peaks_cmd(&args[2..]);
        return;
    }
    if cmd == "analyzeHiC" {
        if let Err(e) = analyzehic::main(&args[2..]) {
            eprintln!("{}", e);
            std::process::exit(1);
        }
        return;
    }
    if cmd == "annotatePeaks" || cmd == "annotatePeaks.pl" {
        annotate::annotate_peaks_cmd(&args[2..]);
        return;
    }
    if cmd == "runHiCpca" || cmd == "runHiCpca.pl" {
        hicpca::run_hic_pca_cmd(&args[2..]);
        return;
    }
    if cmd == "findHiCCompartments" || cmd == "findHiCCompartments.pl" {
        hicpca::find_hic_compartments_cmd(&args[2..]);
        return;
    }
    if cmd == "findTADsAndLoops" || cmd == "findTADsAndLoops.pl" {
        tads::find_tads_cmd(&args[2..]);
        return;
    }
    if cmd == "findMotifs" || cmd == "findMotifs.pl" {
        findmotifs::find_motifs_cmd(&args[2..]);
        return;
    }
    if cmd == "findGO" || cmd == "findGO.pl" {
        go::find_go_cmd(&args[2..]);
        return;
    }
    if cmd == "makeBigWig.pl" || cmd == "makeBigWig" {
        makebigwig::make_bigwig_cmd(&args[2..]);
        return;
    }
    if cmd == "deseq2" {
        deseq2::deseq2_cmd(&args[2..]);
        return;
    }
    if cmd == "limma" {
        limma::limma_cmd(&args[2..]);
        return;
    }
    if cmd == "edger" {
        edger::edger_cmd(&args[2..]);
        return;
    }
    if cmd == "bedGraphToBigWig" {
        bigwig::bedgraph_to_bigwig_cmd(&args[2..]);
        return;
    }
    if cmd == "makeUCSCfile" {
        ucsc::make_ucsc_file_cmd(&args[2..]);
        return;
    }
    if cmd == "getDifferentialPeaksReplicates" || cmd == "getDifferentialPeaksReplicates.pl" {
        diffpeaks::get_differential_peaks_replicates_cmd(&args[2..]);
        return;
    }
    if cmd == "getDiffExpression" || cmd == "getDiffExpression.pl" {
        diffexp::get_diff_expression_cmd(&args[2..]);
        return;
    }
    if cmd == "adjustPvalueMatrix" || cmd == "adjustPvalueMatrix.pl" {
        adjustp::adjust_pvalue_matrix_cmd(&args[2..]);
        return;
    }
    if cmd == "pos2bed" || cmd == "pos2bed.pl" {
        ucsc::pos2bed_cmd(&args[2..]);
        return;
    }
    if cmd == "bed2pos" || cmd == "bed2pos.pl" {
        ucsc::bed2pos_cmd(&args[2..]);
        return;
    }
    if cmd == "makeTagDirectory" {
        tags::make_tag_directory(&args[2..]);
        return;
    }
    if cmd == "homerTools" {
        homertools::homer_tools_cmd(&args[2..]);
        return;
    }
    if cmd == "getMappableRegions" {
        mappable::get_mappable_regions_cmd(&args[2..]);
        return;
    }
    if cmd == "compareMotifs" || cmd == "compareMotifs.pl" {
        compare_motifs(&args[2..]);
        return;
    }
    if !matches!(cmd, "known" | "find" | "norm" | "denovo" | "mask") {
        usage();
    }
    let o = parse(&args[2..], cmd == "denovo");
    if let Some(n) = o.cpus {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(n.max(1))
            .build_global();
    }
    let strand = o.strand.unwrap_or(Strand::Both);
    let find = cmd == "find" || cmd == "mask";

    eprintln!("\tReading input files...");
    let mut set = if let Some(s) = &o.seq_file {
        if !find && o.group_file.is_none() {
            fail("Need a group file for homer to do anything");
        }
        SeqSet::read(s, o.group_file.as_deref())
    } else if o.fasta.is_some() {
        if !find && o.bg_fasta.is_none() {
            fail("Need a background FASTA file for homer to do anything");
        }
        SeqSet::read_fasta(o.fasta.as_deref(), o.bg_fasta.as_deref())
    } else {
        fail("Need a sequence file for homer to do anything");
    }
    .unwrap_or_else(|e| fail(&format!("Could not read sequences: {}", e)));
    eprintln!("\t{} total sequences read", set.seqs.len());
    if o.rand && cmd == "denovo" {
        set.randomize_groups();
    }

    if o.nlen > 0 && !find {
        set.normalize(
            o.nlen,
            strand,
            o.nout.as_deref(),
            o.neutral,
            o.nmax.unwrap_or(160),
        )
        .unwrap_or_else(|e| fail(&e.to_string()));
    }
    if cmd == "norm" {
        write_out(&o.out, &set.group_file());
        return;
    }

    if cmd == "denovo" {
        let mut p = denovo::Params::new(o.len.unwrap_or(10));
        p.strand = strand;
        p.scoring = o.scoring.unwrap_or(Scoring::Binomial);
        p.cpus = o.cpus.unwrap_or(1);
        if let Some(v) = o.mis {
            p.mismatches = v;
        }
        if let Some(v) = o.num_motifs {
            p.num_motifs = v;
        }
        if let Some(v) = o.trials {
            p.trials = v;
        }
        if let Some(v) = o.minlp {
            p.min_seed_logp = v;
        }
        if let Some(v) = o.expect {
            p.max_expected_per_bp = v;
        }
        if let Some(v) = o.max_back {
            p.max_background_percent = v;
        }
        p.olen = o.olen;
        if let Some(v) = o.omax {
            p.omax = v;
        }
        p.oout = o.oout.clone();
        p.quick_mask = o.quick_mask;
        p.final_zoops = !o.nozoops;
        if let Some(v) = o.blen {
            p.blen = v;
        }
        p.oligos_out = o.oligos.clone();
        if let Some(path) = &o.opt_file {
            eprintln!("\tOptimizing given motifs...");
            let given = motif::read_motif_file(path)
                .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", path)));
            eprintln!("\t{} motifs loaded", given.len());
            p.optimize_given = Some(given);
        }
        let mut motifs = denovo::run(&set, &p);
        let mut text = String::new();
        for m in motifs.iter_mut() {
            m.print(&mut text);
        }
        write_out(&o.out, &text);
        return;
    }

    let motif_file = o
        .motif_file
        .clone()
        .unwrap_or_else(|| fail("Need a file of known motifs for homer to do anything"));
    let mut motifs = motif::read_motif_file(&motif_file)
        .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", motif_file)));
    eprintln!("\t{} motifs loaded", motifs.len());
    let packed = scan::Packed::new(&set.seqs);

    if cmd == "mask" {
        known::mask_sites(&mut set, &mut motifs, strand);
        write_out(&o.out, &set.seq_file());
        return;
    }
    if find && o.mscore {
        write_out(
            &o.out,
            &known::best_scores(&set, &mut motifs, strand, o.offset),
        );
        return;
    }
    if find {
        eprintln!("\tFinding instances of {} motif(s)", motifs.len());
        let text = known::find_sites(&set, &packed, &mut motifs, strand, o.offset);
        write_out(&o.out, &text);
        return;
    }

    let scorer = Scorer::new(
        o.scoring.unwrap_or(Scoring::Binomial),
        set.num_target,
        set.num_background,
    );
    let mut all_sites: Option<Vec<Vec<known::SeqSites>>> = None;
    if o.site_reduce.map_or(false, |t| t > 0.0) {
        // as in HOMER, this replaces enrichment scoring: p-values stay as
        // given in the motif file
        all_sites = Some(known::find_all(
            &set,
            &packed,
            &mut motifs,
            strand,
            o.offset,
        ));
    } else if o.opt {
        eprintln!("\tChecking enrichment of {} motif(s)", motifs.len());
        known::optimize(
            &set,
            &packed,
            &mut motifs,
            strand,
            None,
            &scorer,
            o.max_back.unwrap_or(known::MAX_BACKGROUND_PERCENT),
        );
    } else {
        eprintln!("\tChecking enrichment of {} motif(s)", motifs.len());
        known::enrichment(&set, &packed, &mut motifs, strand, &scorer);
    }
    if motifs.is_empty() {
        eprintln!("!!! No motifs to analyze !!!");
    } else {
        // stable sort by p-value, keeping each motif's sites with it
        let mut order: Vec<usize> = (0..motifs.len()).collect();
        order.sort_by(|&a, &b| {
            motifs[a]
                .logp
                .partial_cmp(&motifs[b].logp)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut slots: Vec<Option<motif::Motif>> = motifs.drain(..).map(Some).collect();
        motifs = order.iter().map(|&i| slots[i].take().unwrap()).collect();
        if let Some(sites) = all_sites.take() {
            let mut slots: Vec<Option<Vec<known::SeqSites>>> =
                sites.into_iter().map(Some).collect();
            all_sites = Some(order.iter().map(|&i| slots[i].take().unwrap()).collect());
        }
        write_out(
            &o.out,
            &known::enrichment_table(&motifs, set.num_target, set.num_background),
        );
    }
    if let (Some(sites), Some(t)) = (&all_sites, o.site_reduce) {
        known::mark_overlapping(&mut motifs, sites, t);
    }
    if let Some(dir) = &o.odir {
        let mut copy = motifs.clone();
        results::write_known_results(dir, &mut copy, 0.01).unwrap_or_else(|e| fail(&e.to_string()));
    }
    if let Some(path) = &o.mout {
        let mut text = String::new();
        for m in motifs.iter_mut() {
            m.print(&mut text);
        }
        let _ = fs::write(path, text);
    }
}
