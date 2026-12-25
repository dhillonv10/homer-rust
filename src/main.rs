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
mod findpeaks;
mod gcbias;
mod genome;
mod go;
mod groseq;
mod hicpca;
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
mod ucsc;
mod uniqmap;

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
\t\tfindMotifsGenome  full peak-to-motif pipeline (run without arguments for help)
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
\t\t-stat <hypergeo|binomial>  default: binomial
\t\t-nlen <#> -nmax <#> -nout <file> -neutral   autonormalization
\t\t-opt                 optimize each motif's threshold (known)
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
}

fn parse(args: &[String]) -> Opts {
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
            "-opt" => o.opt = true,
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

fn genome_usage() -> ! {
    eprintln!(
        "
	homer-rs findMotifsGenome <peak/BED file> <genome FASTA> <output directory> [options]

	Finds enriched motifs in genomic regions. The genome is a plain FASTA file
	(no preparsing step and no cache directory are needed).

	Options:
		-size <#|given|#,#>  region size around peak centers (default: 200)
		-bg <peak/BED file>  custom background regions (default: sampled from genome)
		-N <#>               total sequences incl. background (default: 100000 or 2x targets)
		-mknown <motif file> known motifs to test (default: built-in HOMER collection)
		-mcheck <motif file> known motifs used to name de novo motifs (default: built-in)
		-mset <all|vertebrates|insects|worms|plants|yeast>  built-in collection (default: all)
		-norevopp            only search the + strand
		-h                   use hypergeometric instead of binomial scoring
		-mask                treat lowercase (soft-masked) sequence as N
		-cpg                 match background on CpG content instead of GC content
		-nlen <#>            autonormalization k-mer length (default: 3, 0 disables)
		-nmax <#>            max autonormalization iterations (default: 160)
		-maxN <#>            max fraction of N per sequence (default: 0.7)
		-seed <#>            random seed for background selection (default: 1)
		-len <#,#,...>       de novo motif lengths (default: 8,10,12)
		-S <#>               de novo motifs to find per length (default: 25)
		-mis <#>             mismatches allowed in the global search (default: 2)
		-olen <#>            lower-order oligo normalization for de novo discovery
		-quickMask           skip full masking after each de novo motif (faster)
		-e <#>               max expected motif instances per bp in random sequence
		-nomotif / -noknown  skip de novo discovery / known motif enrichment
		-find <motif file>   only report where these motifs occur in the regions (stdout)
		-p <#>               threads (default: all cores)
		-dumpFasta           also write target.fa and background.fa
		-keepFiles           also write seq.tsv and group.adj (the homer2 inputs)
"
    );
    exit(1);
}

fn find_motifs_genome(args: &[String]) {
    if args.len() < 3 {
        genome_usage();
    }
    let start = std::time::Instant::now();
    let (peak_file, genome_file, out_dir) = (&args[0], &args[1], &args[2]);
    let mut cfg = pipeline::Config {
        size: peaks::Size::Fixed(200),
        num_seq: 100_000,
        max_n: 0.7,
        mask: false,
        use_cpg: false,
        seed: 1,
        bg_file: None,
        max_candidates: 4_000_000,
    };
    let mut mknown: Option<String> = None;
    let mut mcheck: Option<String> = None;
    let mut mset = "all".to_string();
    let mut strand = Strand::Both;
    let mut scoring = Scoring::Binomial;
    let mut nlen = 3usize;
    let mut nmax = 160usize;
    let mut dump_fasta = false;
    let mut keep_files = false;
    let mut find_file: Option<String> = None;
    let mut quick_mask = false;
    let mut olen = 0usize;
    let mut expect: Option<f64> = None;
    let mut lens: Vec<usize> = vec![8, 10, 12];
    let mut num_motifs = 25usize;
    let mut mismatches = 2i32;
    let mut cpus_given: Option<usize> = None;
    let mut do_known = true;
    let mut do_denovo = true;
    let mut i = 3;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_else(|| genome_usage())
    };
    while i < args.len() {
        match args[i].as_str() {
            "-size" => {
                let v = next(&mut i);
                cfg.size = if v == "given" {
                    peaks::Size::Given
                } else if let Some((a, b)) = v.split_once(',') {
                    match (a.parse(), b.parse()) {
                        (Ok(a), Ok(b)) => peaks::Size::Range(a, b),
                        _ => fail("could not parse -size"),
                    }
                } else {
                    peaks::Size::Fixed(v.parse().unwrap_or_else(|_| fail("could not parse -size")))
                };
            }
            "-bg" => cfg.bg_file = Some(next(&mut i)),
            "-N" => {
                cfg.num_seq = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -N"))
            }
            "-mknown" => mknown = Some(next(&mut i)),
            "-mcheck" => mcheck = Some(next(&mut i)),
            "-mset" => mset = next(&mut i),
            "-norevopp" => strand = Strand::Pos,
            "-h" => scoring = Scoring::Hypergeometric,
            "-mask" => cfg.mask = true,
            "-cpg" => cfg.use_cpg = true,
            "-gc" => cfg.use_cpg = false,
            "-nlen" => {
                nlen = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -nlen"))
            }
            "-nmax" => {
                nmax = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -nmax"))
            }
            "-maxN" => {
                cfg.max_n = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -maxN"))
            }
            "-seed" => {
                cfg.seed = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -seed"))
            }
            "-dumpFasta" => dump_fasta = true,
            "-keepFiles" => keep_files = true,
            "-find" => find_file = Some(next(&mut i)),
            "-quickMask" => quick_mask = true,
            "-olen" => {
                olen = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -olen"))
            }
            "-e" => {
                expect = Some(
                    next(&mut i)
                        .parse()
                        .unwrap_or_else(|_| fail("could not parse -e")),
                )
            }
            "-p" | "-cpu" => {
                let n: usize = next(&mut i).parse().unwrap_or(1);
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n.max(1))
                    .build_global();
                cpus_given = Some(n.max(1));
            }
            "-len" => {
                lens = next(&mut i)
                    .split(',')
                    .map(|v| v.parse().unwrap_or_else(|_| fail("could not parse -len")))
                    .collect();
                if lens.iter().any(|&l| l < 2 || l > 32) {
                    fail("-len values must be between 2 and 32");
                }
            }
            "-S" => {
                num_motifs = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -S"))
            }
            "-mis" => {
                mismatches = next(&mut i)
                    .parse()
                    .unwrap_or_else(|_| fail("could not parse -mis"))
            }
            "-nomotif" => do_denovo = false,
            "-noknown" => do_known = false,
            other => {
                eprintln!("!!! {} not recognized!!", other);
                genome_usage()
            }
        }
        i += 1;
    }

    if let Some(path) = &find_file {
        // report where the given motifs occur in the target regions
        let mut motifs = motif::read_motif_file(path)
            .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", path)));
        eprintln!("\tWill find motif(s) in {}", path);
        cfg.max_n = 10.0;
        let genome = genome::Genome::open(genome_file)
            .unwrap_or_else(|e| fail(&format!("Could not read genome: {}", e)));
        let set = pipeline::targets_only(&genome, peak_file, &cfg)
            .unwrap_or_else(|e| fail(&e.to_string()));
        let offset = match cfg.size {
            peaks::Size::Given => 0,
            peaks::Size::Fixed(n) => -n.div_euclid(2),
            peaks::Size::Range(a, b) => -(b - a).div_euclid(2),
        };
        let packed = scan::Packed::new(&set.seqs);
        let text = known::find_sites(&set, &packed, &mut motifs, strand, Some(offset as i32));
        print!(
            "PositionID\tOffset\tSequence\tMotif Name\tStrand\tMotifScore\n{}",
            text
        );
        return;
    }

    let motif_text = match &mknown {
        Some(path) => String::from_utf8_lossy(
            &fs::read(path)
                .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", path))),
        )
        .to_string(),
        None => MOTIF_SETS
            .iter()
            .find(|(name, _)| *name == mset)
            .map(|(_, text)| text.to_string())
            .unwrap_or_else(|| fail(&format!("unknown -mset \"{}\"", mset))),
    };
    let mut motifs = motif::parse_motifs(&motif_text);

    fs::create_dir_all(out_dir)
        .unwrap_or_else(|e| fail(&format!("Could not create {}: {}", out_dir, e)));
    let _ = fs::write(
        std::path::Path::new(out_dir).join("motifFindingParameters.txt"),
        format!("cmd = homer-rs findMotifsGenome {}\n", args.join(" ")),
    );

    eprintln!("\tPosition file = {}", peak_file);
    eprintln!("\tGenome = {}", genome_file);
    eprintln!("\tOutput Directory = {}", out_dir);
    let genome = genome::Genome::open(genome_file)
        .unwrap_or_else(|e| fail(&format!("Could not read genome: {}", e)));
    let t_genome = start.elapsed();
    let prepared =
        pipeline::prepare(&genome, peak_file, &cfg).unwrap_or_else(|e| fail(&e.to_string()));
    let mut set = prepared.set;
    eprintln!(
        "\t{} target and {} background sequences ({:.1}s)",
        prepared.num_targets,
        prepared.num_background,
        start.elapsed().as_secs_f64()
    );
    let _ = t_genome;
    if dump_fasta {
        for (g, name) in [(1, "target.fa"), (0, "background.fa")] {
            let mut text = String::new();
            for s in set.seqs.iter().rev().filter(|s| s.g == g) {
                text.push_str(&format!(">{}\n{}\n", s.name, s.to_ascii()));
            }
            let _ = fs::write(std::path::Path::new(out_dir).join(name), text);
        }
    }

    if nlen > 0 {
        eprintln!("\tNormalizing lower order oligos");
        let nout = std::path::Path::new(out_dir).join("seq.autonorm.tsv");
        set.normalize(nlen, strand, nout.to_str(), false, nmax)
            .unwrap_or_else(|e| fail(&e.to_string()));
        // HOMER passes the adjusted weights on through a text file with six
        // decimals; keep exactly those values.
        for q in set.seqs.iter_mut() {
            q.w = format!("{:.6}", q.w).parse().unwrap_or(q.w);
        }
        set.recount();
    }
    if keep_files {
        // the sequence and group files HOMER hands to homer2
        let (mut seq_text, mut group_text) = (String::new(), String::new());
        for s in set.seqs.iter().rev() {
            seq_text.push_str(&format!("{}\t{}\n", s.name, s.to_ascii()));
            group_text.push_str(&format!("{}\t{}\t{:.6}\n", s.name, s.g, s.w));
        }
        let dir = std::path::Path::new(out_dir);
        let _ = fs::write(dir.join("seq.tsv"), seq_text);
        let _ = fs::write(dir.join("group.adj"), group_text);
    }
    eprintln!(
        "\tFinished preparing sequences ({:.1}s)\n",
        start.elapsed().as_secs_f64()
    );

    let out = std::path::Path::new(out_dir);
    if do_known {
        eprintln!("\t----------------------------------------------------------");
        eprintln!("\tKnown motif enrichment");
        eprintln!("\tChecking enrichment of {} motif(s)", motifs.len());
        let packed = scan::Packed::new(&set.seqs);
        let scorer = Scorer::new(scoring, set.num_target, set.num_background);
        known::enrichment(&set, &packed, &mut motifs, strand, &scorer);
        known::sort_by_logp(&mut motifs);
        results::write_known_results(out_dir, &mut motifs, 0.01)
            .unwrap_or_else(|e| fail(&e.to_string()));
        eprintln!(
            "\tKnown motif results written to {}/knownResults.txt ({:.1}s)",
            out_dir,
            start.elapsed().as_secs_f64()
        );
    }

    if do_denovo {
        use rayon::prelude::*;
        eprintln!("\t----------------------------------------------------------");
        eprintln!(
            "\tDe novo motif finding (lengths {})",
            lens.iter()
                .map(|l| l.to_string())
                .collect::<Vec<_>>()
                .join(",")
        );
        let found: Vec<(usize, String, Vec<motif::Motif>)> = lens
            .par_iter()
            .map(|&len| {
                let mut p = denovo::Params::new(len);
                p.strand = strand;
                p.scoring = scoring;
                p.num_motifs = num_motifs;
                p.mismatches = mismatches;
                // HOMER's results depend on its -p setting; only follow that
                // when -p was given, so defaults do not vary between machines.
                p.cpus = cpus_given.unwrap_or(1);
                p.quick_mask = quick_mask;
                p.olen = olen;
                if let Some(e) = expect.filter(|&e| e > 0.0) {
                    p.max_expected_per_bp = e;
                }
                p.quiet = true;
                let mut found = denovo::run(&set, &p);
                let mut text = String::new();
                for m in found.iter_mut() {
                    m.print(&mut text);
                }
                (len, text, found)
            })
            .collect();
        let mut names: Vec<(String, &String)> = Vec::new();
        for (len, text, found) in &found {
            let _ = fs::write(out.join(format!("homerMotifs.motifs{}", len)), text);
            names.push((format!("homerMotifs.motifs{}", len), text));
            eprintln!("\n\tLength {}: {} motifs", len, found.len());
            for m in found.iter().take(5) {
                eprintln!(
                    "\t\t{}\tT:{:.1}({:.2}%),B:{:.1}({:.2}%),P:1e{}",
                    m.name,
                    m.num_target,
                    m.freq_target * 100.0,
                    m.num_background,
                    m.freq_background * 100.0,
                    (m.logp / 2.3026) as i32
                );
            }
        }
        // same order as HOMER's `cat homerMotifs.motifs*`
        names.sort();
        let all: String = names.iter().map(|(_, t)| t.as_str()).collect();
        let _ = fs::write(out.join("homerMotifs.all.motifs"), &all);
        eprintln!("\n\tChecking de novo motifs against known motifs...");
        let opt = compare::Options::default();
        report(&all, &check_library(&mcheck, &mset), out_dir, &opt);
        eprintln!(
            "\n\tDe novo motifs written to {}/homerMotifs.motifs* ({:.1}s)",
            out_dir,
            start.elapsed().as_secs_f64()
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let Some(run) = args.get(1).and_then(|c| scripts::lookup(c)) {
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
    ];
    if args.len() < 2 || (args.len() < 3 && !OWN_USAGE.contains(&args[1].as_str())) {
        usage();
    }
    let cmd = args[1].as_str();
    if cmd == "findMotifsGenome" || cmd == "findMotifsGenome.pl" {
        find_motifs_genome(&args[2..]);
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
    if cmd == "compareMotifs" || cmd == "compareMotifs.pl" {
        compare_motifs(&args[2..]);
        return;
    }
    if !matches!(cmd, "known" | "find" | "norm" | "denovo" | "mask") {
        usage();
    }
    let o = parse(&args[2..]);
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
