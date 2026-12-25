//! `findMotifsGenome`: the command-line front end of the peak-to-motif
//! pipeline (findMotifsGenome.pl). Background selection lives in
//! `pipeline`, motif finding in `known` / `denovo`, reports in `results` /
//! `compare`.

use crate::seq::{SeqSet, Strand};
use crate::stats::{Scorer, Scoring};
use crate::{
    MOTIF_SETS, compare, denovo, fail, genome, known, motif, peaks, pipeline, report, results, scan,
};
use std::fs;
use std::path::Path;

const RNA_KNOWN: &str = include_str!("../data/knownTFs/known.rna.motifs");
const RNA_CHECK: &str = include_str!("../data/knownTFs/all.rna.motifs");

fn genome_usage() -> ! {
    eprintln!(
        "
	homer-rs findMotifsGenome <peak/BED file> <genome FASTA> <output directory> [options]

	Finds enriched motifs in genomic regions. The genome is a plain FASTA file
	(no preparsing step and no cache directory are needed).

	Options:
		-size <#|given|#,#>  region size around peak centers (default: 200)
		-bg <peak/BED file>  custom background regions (default: sampled from genome)
		    -chopify             cut large background regions to the target size
		    -keepOverlappingBg   keep background regions that overlap targets
		-local <#>           background: # regions of the same size on each side of each peak
		-N <#>               total sequences incl. background (default: 100000 or 2x targets)
		-noweight            no GC/CpG matching of the background
		-mknown <motif file> known motifs to test (default: built-in HOMER collection)
		-mcheck <motif file> known motifs used to name de novo motifs (default: built-in)
		-mset <all|vertebrates|insects|worms|plants|yeast>  built-in collection (default: all)
		-rna                 RNA mode: + strand only, RNA motif libraries, U in logos
		-norevopp            only search the + strand
		-h                   use hypergeometric instead of binomial scoring
		-mask / -nomask      treat lowercase (soft-masked) sequence as N, or not
		-cpg / -gc           match background on CpG / GC content (default: GC)
		-nlen <#>            autonormalization k-mer length (default: 3, 0 disables)
		-nmax <#>            max autonormalization iterations (default: 160)
		-neutral             autonormalize to neutral oligo frequencies
		-maxN <#>            max fraction of N per sequence (default: 0.7)
		-seed <#>            random seed for background selection / -fdr / -rand (default: 1)
		-len <#,#,...>       de novo motif lengths (default: 8,10,12)
		-S <#>               de novo motifs to find per length (default: 25)
		-mis <#>             mismatches allowed in the global search (default: 2)
		-olen <#>            lower-order oligo normalization for de novo discovery
		-quickMask           skip full masking after each de novo motif (faster)
		-e <#>               max expected motif instances per bp in random sequence
		-minlp <#>           stop optimizing seeds less significant than this (default: -10)
		-opt <motif file(s)> refine these motifs instead of de novo search (implies -noknown)
		-maskMotif <file(s)> mask these motifs in the sequences first
		-fdr <#>             empirical FDR of de novo motifs from # label randomizations
		-float               optimize known motif thresholds
		-flip / -rand        swap / randomize target and background labels
		-oligo               also write oligo enrichment tables (oligos.<len>.txt)
		-nomotif / -noknown  skip de novo discovery / known motif enrichment
		-nocheck             do not compare de novo motifs with known motifs
		-basic / -bits / -nofacts   report options (as compareMotifs.pl)
		-find <motif file>   only report where these motifs occur in the regions (stdout)
		-p <#>               threads (default: all cores)
		-dumpFasta           also write target.fa and background.fa
		-keepFiles           also write seq.tsv and group.adj (the homer2 inputs)
"
    );
    std::process::exit(1);
}

/// Statistics::empiricalFDR2: FDR of each real p-value from the p-values
/// of `n` randomized runs.
fn empirical_fdr(real: &[f64], rand: &[f64], n: usize) -> Vec<f64> {
    let mut order: Vec<usize> = (0..real.len()).collect();
    // Perl's sort is a stable merge sort
    order.sort_by(|&a, &b| {
        real[a]
            .partial_cmp(&real[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut p = rand.to_vec();
    p.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut fdr = vec![1.0; real.len()];
    let mut pi = 0usize;
    let mut last = -1e10;
    for (i, &k) in order.iter().enumerate() {
        while pi < p.len() && p[pi] < real[k] {
            pi += 1;
        }
        let mut f = ((pi + 1) as f64 / n as f64) / (i + 1) as f64;
        if f < last {
            f = last;
        }
        if f > 1.0 {
            f = 1.0;
        }
        last = f;
        fdr[k] = f;
    }
    fdr
}

/// readPvalues: column 4 of each motif header.
fn read_pvalues(text: &str) -> Vec<f64> {
    text.lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split('\t')
                .nth(3)
                .and_then(motif::scan_f64)
                .unwrap_or(0.0)
        })
        .collect()
}

/// addFDR: append ",FDR:<value>" to the statistics column of each header.
fn add_fdr(text: &str, fdr: &[f64]) -> String {
    let mut out = String::with_capacity(text.len() + fdr.len() * 24);
    let mut idx = 0;
    for line in text.split_inclusive('\n') {
        if line.starts_with('>') {
            let body = line.trim_end_matches('\n');
            let mut cols: Vec<&str> = body.split('\t').collect();
            // Perl's split drops trailing empty fields
            while cols.len() > 1 && cols.last() == Some(&"") {
                cols.pop();
            }
            for (i, c) in cols.iter().enumerate() {
                if i > 0 {
                    out.push('\t');
                }
                out.push_str(c);
                if i == 5 {
                    out.push_str(",FDR:");
                    out.push_str(
                        &fdr.get(idx)
                            .map(|&f| results::perl_num(f))
                            .unwrap_or_default(),
                    );
                }
            }
            out.push('\n');
            idx += 1;
        } else {
            out.push_str(line);
        }
    }
    out
}

/// randomizeGroupFile.pl: the same number of targets, chosen at random;
/// every weight becomes 1.
fn randomize_labels(set: &SeqSet, rng: &mut pipeline::Rng) -> SeqSet {
    let n_targets = set.seqs.iter().filter(|s| s.g == 1).count();
    let mut idx: Vec<usize> = (0..set.seqs.len()).collect();
    rng.shuffle(&mut idx);
    let mut target = vec![false; set.seqs.len()];
    for &i in idx.iter().take(n_targets) {
        target[i] = true;
    }
    let mut out = SeqSet {
        seqs: set
            .seqs
            .iter()
            .zip(&target)
            .map(|(s, &t)| {
                let mut q = s.clone();
                q.g = t as i32;
                q.w = 1.0;
                q
            })
            .collect(),
        num_target: 0.0,
        num_background: 0.0,
    };
    out.recount();
    out
}

/// Arguments after an option that takes a list of files (-opt, -maskMotif):
/// everything up to the next argument that starts with '-'.
fn file_list(args: &[String], i: &mut usize) -> Vec<String> {
    let mut v = Vec::new();
    while *i + 1 < args.len() && !args[*i + 1].starts_with('-') {
        *i += 1;
        v.push(args[*i].clone());
    }
    v
}

fn cat_motif_files(files: &[String]) -> String {
    let mut text = String::new();
    for f in files {
        match fs::read(f) {
            Ok(b) => text.push_str(&String::from_utf8_lossy(&b)),
            Err(_) => eprintln!("\t!! Could not open motif file {}", f),
        }
    }
    text
}

pub fn find_motifs_genome(args: &[String]) {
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
        local: 0,
        chopify: false,
        keep_overlapping_bg: false,
        noweight: false,
        ref_ids: false,
    };
    // `None` = built-in set; "\0rna" = HOMER's RNA libraries
    let mut mknown: Option<String> = None;
    let mut mcheck: Option<String> = None;
    let mut mset = "all".to_string();
    let mut strand = Strand::Both;
    let mut scoring = Scoring::Binomial;
    let mut nlen = 3usize;
    let mut nmax = 160usize;
    let mut neutral = false;
    let mut dump_fasta = false;
    let mut keep_files = false;
    let mut find_file: Option<String> = None;
    let mut quick_mask = false;
    let mut olen = 0usize;
    let mut expect: Option<f64> = None;
    let mut minlp: Option<f64> = None;
    let mut lens: Vec<usize> = vec![8, 10, 12];
    let mut num_motifs = 25usize;
    let mut mismatches = 2i32;
    let mut cpus_given: Option<usize> = None;
    let mut do_known = true;
    let mut do_denovo = true;
    let mut check = true;
    let mut rna = false;
    let mut fdr_runs = 0usize;
    let mut opt_files: Vec<String> = Vec::new();
    let mut mask_files: Vec<String> = Vec::new();
    let mut float = false;
    let mut flip = false;
    let mut rand_labels = false;
    let mut oligo = false;
    let mut bits = false;
    let mut basic = false;
    let mut i = 3;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_else(|| genome_usage())
    };
    fn num<T: std::str::FromStr>(v: String, opt: &str) -> T {
        v.parse()
            .unwrap_or_else(|_| fail(&format!("could not parse {}", opt)))
    }
    if genome_file.ends_with('r') && !Path::new(genome_file).exists() {
        // HOMER's "<genome>r" means the repeat-masked genome
        cfg.mask = true;
    }
    let genome_file = if cfg.mask && !Path::new(genome_file).exists() {
        genome_file[..genome_file.len() - 1].to_string()
    } else {
        genome_file.to_string()
    };
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-size" => {
                let v = next(&mut i);
                cfg.size = if v == "given" {
                    peaks::Size::Given
                } else if let Some((a, b)) = v.split_once(',') {
                    match (a.parse(), b.parse()) {
                        (Ok(a), Ok(b)) if b > a => peaks::Size::Range(a, b),
                        (Ok(a), Ok(b)) => {
                            fail(&format!("not using -size correctly, {} > {}", a, b))
                        }
                        _ => fail("could not parse -size"),
                    }
                } else {
                    peaks::Size::Fixed(num(v, "-size"))
                };
            }
            "-bg" => cfg.bg_file = Some(next(&mut i)),
            "-chopify" => cfg.chopify = true,
            "-keepOverlappingBg" => cfg.keep_overlapping_bg = true,
            "-local" => cfg.local = num(next(&mut i), "-local"),
            "-noweight" => cfg.noweight = true,
            "-N" => cfg.num_seq = num(next(&mut i), "-N"),
            "-mknown" => mknown = Some(next(&mut i)),
            "-mcheck" => mcheck = Some(next(&mut i)),
            "-mset" => mset = next(&mut i),
            "-norevopp" => strand = Strand::Pos,
            "-rna" => {
                do_known = false;
                rna = true;
                strand = Strand::Pos;
                mknown = Some("\0rna".to_string());
                mcheck = Some("\0rna".to_string());
                eprintln!("\tOperating in RNA mode");
            }
            "-h" => scoring = Scoring::Hypergeometric,
            "-mask" => cfg.mask = true,
            "-nomask" => cfg.mask = false,
            "-cpg" => cfg.use_cpg = true,
            "-gc" => cfg.use_cpg = false,
            "-nlen" => nlen = num(next(&mut i), "-nlen"),
            "-nmax" => nmax = num(next(&mut i), "-nmax"),
            "-neutral" => neutral = true,
            "-maxN" => cfg.max_n = num(next(&mut i), "-maxN"),
            "-seed" => cfg.seed = num(next(&mut i), "-seed"),
            "-dumpFasta" => dump_fasta = true,
            "-keepFiles" => keep_files = true,
            "-find" => find_file = Some(next(&mut i)),
            "-quickMask" => quick_mask = true,
            "-olen" => olen = num(next(&mut i), "-olen"),
            "-e" => expect = Some(num(next(&mut i), "-e")),
            "-minlp" => minlp = Some(num(next(&mut i), "-minlp")),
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
                    .filter(|v| !v.is_empty())
                    .map(|v| v.parse().unwrap_or_else(|_| fail("could not parse -len")))
                    .collect();
                if lens.iter().any(|&l| !(2..=32).contains(&l)) {
                    fail("-len values must be between 2 and 32");
                }
            }
            "-S" => num_motifs = num(next(&mut i), "-S"),
            "-mis" => mismatches = num(next(&mut i), "-mis"),
            "-nomotif" => do_denovo = false,
            "-noknown" => do_known = false,
            "-known" => do_known = true,
            "-nocheck" => check = false,
            "-fdr" => {
                fdr_runs = num(next(&mut i), "-fdr");
                eprintln!(
                    "\tWill randomize and repeat motif finding {} times to estimate FDR",
                    fdr_runs
                );
            }
            "-opt" => {
                eprintln!("\tWill optimize motifs in the following files:");
                eprintln!("\t\tskipping known enrichment...");
                opt_files.extend(file_list(args, &mut i));
                do_known = false;
            }
            "-maskMotif" => mask_files.extend(file_list(args, &mut i)),
            "-float" => float = true,
            "-flip" => flip = true,
            "-rand" => rand_labels = true,
            "-oligo" => oligo = true,
            "-bits" => bits = true,
            "-basic" => basic = true,
            "-nofacts" => {}
            // settings of HOMER's preparsed-genome cache, its statistics
            // cache and the old homer1 program: nothing to do here
            "-cache" | "-pc" | "-preparsedDir" | "-depth" => {
                next(&mut i);
            }
            "-homer2" | "-noforce" | "-reuse" | "-preparse" | "-useOldBg" | "-genomeBg" => {}
            // only used by homer2's new background selection (-useNewBg)
            "-NN" | "-numBins" | "-nbins" | "-numSubBins" | "-nsubBins" | "-pkmer" | "-ikmer" => {
                next(&mut i);
            }
            "-allowTargetOverlaps" | "-allowBgOverlaps" => {}
            "-seqlogo" => {
                eprintln!("\t-seqlogo: writing SVG logos (seqlogo/weblogo are not used)");
            }
            "-redundant" => {
                let v: f64 = num(next(&mut i), "-redundant");
                if v <= 1.99 {
                    fail(
                        "-redundant needs BLAT (findRedundantBLAT.pl), which homer-rs does not run",
                    );
                }
            }
            "-useNewBg" | "-modelBg" | "-model" => fail(&format!(
                "{} (homer2 bg background selection) is not supported by homer-rs; the default background selection or -bg/-local can be used",
                a
            )),
            "-homer1" => fail("-homer1 (the original homer program) is not supported by homer-rs"),
            "-repeats" => {
                fail("-repeats needs HOMER's preparsed repeat files and is not supported")
            }
            "-tss" | "-cgtss" => fail(&format!(
                "{} is disabled in HOMER (no group file is produced) and not supported",
                a
            )),
            "-ref" => {
                cfg.ref_ids = true;
                cfg.bg_file = Some(next(&mut i));
            }
            other => {
                eprintln!("!!! {} not recognized!!", other);
                genome_usage()
            }
        }
        i += 1;
    }
    if mset == "auto" {
        mset = "all".to_string();
    }
    let genome_file = genome_file.as_str();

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

    let motif_text = match mknown.as_deref() {
        Some("\0rna") => RNA_KNOWN.to_string(),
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
    let motifs = motif::parse_motifs(&motif_text);

    fs::create_dir_all(out_dir)
        .unwrap_or_else(|e| fail(&format!("Could not create {}: {}", out_dir, e)));
    let _ = fs::write(
        Path::new(out_dir).join("motifFindingParameters.txt"),
        format!("cmd = homer-rs findMotifsGenome {}\n", args.join(" ")),
    );

    eprintln!("\tPosition file = {}", peak_file);
    eprintln!("\tGenome = {}", genome_file);
    eprintln!("\tOutput Directory = {}", out_dir);
    let genome = genome::Genome::open(genome_file)
        .unwrap_or_else(|e| fail(&format!("Could not read genome: {}", e)));
    let prepared =
        pipeline::prepare(&genome, peak_file, &cfg).unwrap_or_else(|e| fail(&e.to_string()));
    let mut set = prepared.set;
    eprintln!(
        "\t{} target and {} background sequences ({:.1}s)",
        prepared.num_targets,
        prepared.num_background,
        start.elapsed().as_secs_f64()
    );
    if dump_fasta {
        for (g, name) in [(1, "target.fa"), (0, "background.fa")] {
            let mut text = String::new();
            for s in set.seqs.iter().rev().filter(|s| s.g == g) {
                text.push_str(&format!(">{}\n{}\n", s.name, s.to_ascii()));
            }
            let _ = fs::write(Path::new(out_dir).join(name), text);
        }
    }

    let mut rng = pipeline::Rng::new(cfg.seed ^ 0x5eed_f00d);
    if rand_labels {
        eprintln!("\tRandomizing Target and Background sequences");
        set = randomize_labels(&set, &mut rng);
    }
    if nlen > 0 {
        eprintln!("\tNormalizing lower order oligos");
        let nout = Path::new(out_dir).join("seq.autonorm.tsv");
        set.normalize(nlen, strand, nout.to_str(), neutral, nmax)
            .unwrap_or_else(|e| fail(&e.to_string()));
        // HOMER passes the adjusted weights on through a text file with six
        // decimals; keep exactly those values.
        for q in set.seqs.iter_mut() {
            q.w = format!("{:.6}", q.w).parse().unwrap_or(q.w);
        }
        set.recount();
    }
    if !mask_files.is_empty() {
        eprintln!("\tMasking given motifs...");
        let mut mm = motif::parse_motifs(&cat_motif_files(&mask_files));
        known::mask_sites(&mut set, &mut mm, strand);
    }
    if flip {
        eprintln!("\tInverting target/background assignments");
        for s in set.seqs.iter_mut() {
            s.g = if s.g == 1 { 0 } else { 1 };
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
        let dir = Path::new(out_dir);
        let _ = fs::write(dir.join("seq.tsv"), seq_text);
        let _ = fs::write(dir.join("group.adj"), group_text);
    }
    eprintln!(
        "\tFinished preparing sequences ({:.1}s)\n",
        start.elapsed().as_secs_f64()
    );

    run_stages(
        &set,
        out_dir,
        Stages {
            motifs,
            do_known,
            do_denovo,
            check,
            rna,
            float,
            known_bits: bits && !float,
            bits,
            basic,
            compare_norevopp: rna,
            mcheck,
            mset,
            strand,
            scoring,
            lens,
            num_motifs,
            mismatches,
            cpus: cpus_given.unwrap_or(1),
            quick_mask,
            olen,
            omax: nmax,
            expect,
            minlp,
            opt_files,
            oligo,
            fdr_runs,
            seed: cfg.seed,
            keep_files,
        },
        start,
    );
}

/// The motif analysis stages shared by findMotifsGenome and findMotifs:
/// known motif enrichment (findKnownMotifs.pl), de novo discovery (homer2
/// denovo, with -fdr) and the comparison with known motifs (compareMotifs.pl).
pub struct Stages {
    /// known motifs to test
    pub motifs: Vec<motif::Motif>,
    pub do_known: bool,
    pub do_denovo: bool,
    pub check: bool,
    pub rna: bool,
    pub float: bool,
    /// information-content scaled logos in knownResults
    pub known_bits: bool,
    /// information-content scaled logos in homerResults
    pub bits: bool,
    pub basic: bool,
    /// compare de novo motifs with known motifs on the + strand only
    pub compare_norevopp: bool,
    /// `None` = built-in set of `mset`; "\0rna" = HOMER's RNA library
    pub mcheck: Option<String>,
    pub mset: String,
    pub strand: Strand,
    pub scoring: Scoring,
    pub lens: Vec<usize>,
    pub num_motifs: usize,
    pub mismatches: i32,
    pub cpus: usize,
    pub quick_mask: bool,
    pub olen: usize,
    pub omax: usize,
    pub expect: Option<f64>,
    pub minlp: Option<f64>,
    pub opt_files: Vec<String>,
    pub oligo: bool,
    pub fdr_runs: usize,
    pub seed: u64,
    /// write the -fdr randomization group files
    pub keep_files: bool,
}

pub fn run_stages(set: &SeqSet, out_dir: &str, st: Stages, start: std::time::Instant) {
    let Stages {
        mut motifs,
        do_known,
        do_denovo,
        check,
        rna,
        float,
        known_bits,
        bits,
        basic,
        compare_norevopp,
        mcheck,
        mset,
        strand,
        scoring,
        lens,
        num_motifs,
        mismatches,
        cpus,
        quick_mask,
        olen,
        omax,
        expect,
        minlp,
        opt_files,
        oligo,
        fdr_runs,
        seed,
        keep_files,
    } = st;
    let out = Path::new(out_dir);
    if do_known {
        eprintln!("\t----------------------------------------------------------");
        eprintln!("\tKnown motif enrichment");
        eprintln!("\tChecking enrichment of {} motif(s)", motifs.len());
        let packed = scan::Packed::new(&set.seqs);
        let scorer = Scorer::new(scoring, set.num_target, set.num_background);
        if float {
            known::optimize(
                &set,
                &packed,
                &mut motifs,
                strand,
                None,
                &scorer,
                known::MAX_BACKGROUND_PERCENT,
            );
        } else {
            known::enrichment(&set, &packed, &mut motifs, strand, &scorer);
        }
        known::sort_by_logp(&mut motifs);
        // -float replaces findKnownMotifs.pl's other options (-bits)
        results::LOGO_BITS.store(known_bits, std::sync::atomic::Ordering::Relaxed);
        results::write_known_results(out_dir, &mut motifs, 0.01)
            .unwrap_or_else(|e| fail(&e.to_string()));
        results::LOGO_BITS.store(false, std::sync::atomic::Ordering::Relaxed);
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
        let given: Option<Vec<motif::Motif>> = if opt_files.is_empty() {
            None
        } else {
            eprintln!("\tOptimizing/Changing length of given motifs...");
            Some(motif::parse_motifs(&cat_motif_files(&opt_files)))
        };
        let params = |len: usize, cpus: usize| {
            let mut p = denovo::Params::new(len);
            p.strand = strand;
            p.scoring = scoring;
            p.num_motifs = num_motifs;
            p.mismatches = mismatches;
            p.cpus = cpus;
            p.quick_mask = quick_mask;
            p.olen = olen;
            p.omax = omax;
            if let Some(e) = expect.filter(|&e| e > 0.0) {
                p.max_expected_per_bp = e;
            }
            if let Some(v) = minlp {
                p.min_seed_logp = v;
            }
            p.optimize_given = given.clone();
            p.quiet = true;
            p
        };
        // HOMER's results depend on its -p setting; only follow that when -p
        // was given, so defaults do not vary between machines.
        let fdr_from = std::env::var("HOMER_RS_FDR_FROM").ok();
        // one RNG stream per length and randomization, so threads do not
        // change the labels drawn
        let found: Vec<(usize, String, usize)> = lens
            .par_iter()
            .map(|&len| {
                let mut p = params(len, cpus);
                if oligo {
                    let path = out.join(format!("oligos.{}.txt", len));
                    p.oligos_out = Some(path.to_string_lossy().to_string());
                    if p.optimize_given.is_some() {
                        // HOMER's -oligos run opens the file but the -opt
                        // path never fills it
                        let _ = fs::write(&path, "");
                    }
                }
                let mut found = denovo::run(&set, &p);
                let mut text = String::new();
                for m in found.iter_mut() {
                    m.print(&mut text);
                }
                if fdr_runs > 0 {
                    let rdir = out.join("randomizations");
                    let _ = fs::create_dir_all(&rdir);
                    let mut rand_p: Vec<f64> = Vec::new();
                    for r in 0..fdr_runs {
                        let name = format!("homerMotifs.r{}.motifs{}", r, len);
                        let rtext = if let Some(dir) = &fdr_from {
                            // testing aid: take the randomized runs of
                            // another (e.g. HOMER's) analysis
                            String::from_utf8_lossy(
                                &fs::read(Path::new(dir).join(&name)).unwrap_or_default(),
                            )
                            .to_string()
                        } else {
                            let mut rng = pipeline::Rng::new(
                                seed.wrapping_mul(0x9E37_79B9)
                                    .wrapping_add((len as u64) << 32 | r as u64),
                            );
                            let rset = randomize_labels(&set, &mut rng);
                            if keep_files {
                                let mut g = String::new();
                                for s in rset.seqs.iter().rev() {
                                    g.push_str(&format!("{}\t{}\n", s.name, s.g));
                                }
                                let _ = fs::write(rdir.join(format!("rand{}.{}.group", r, len)), g);
                            }
                            // HOMER runs the randomizations without -p
                            let mut rp = params(len, 1);
                            rp.oligos_out = None;
                            let mut rm = denovo::run(&rset, &rp);
                            let mut t = String::new();
                            for m in rm.iter_mut() {
                                m.print(&mut t);
                            }
                            t
                        };
                        let _ = fs::write(rdir.join(&name), &rtext);
                        rand_p.extend(read_pvalues(&rtext));
                    }
                    let fdr = empirical_fdr(&read_pvalues(&text), &rand_p, fdr_runs);
                    text = add_fdr(&text, &fdr);
                }
                (len, text, found.len())
            })
            .collect();
        let mut names: Vec<(String, &String)> = Vec::new();
        for (len, text, n) in &found {
            let _ = fs::write(out.join(format!("homerMotifs.motifs{}", len)), text);
            names.push((format!("homerMotifs.motifs{}", len), text));
            eprintln!("\n\tLength {}: {} motifs", len, n);
            for l in text.lines().filter(|l| l.starts_with('>')).take(5) {
                let c: Vec<&str> = l.split('\t').collect();
                eprintln!(
                    "\t\t{}\t{}",
                    c.get(1).unwrap_or(&""),
                    c.get(5).unwrap_or(&"")
                );
            }
        }
        if check {
            // same order as HOMER's `cat homerMotifs.motifs*`
            names.sort();
            let all: String = names.iter().map(|(_, t)| t.as_str()).collect();
            let _ = fs::write(out.join("homerMotifs.all.motifs"), &all);
            eprintln!("\n\tChecking de novo motifs against known motifs...");
            let opt = compare::Options {
                norevopp: compare_norevopp,
                basic,
                ..Default::default()
            };
            let library = match mcheck.as_deref() {
                Some("\0rna") => RNA_CHECK.to_string(),
                _ => crate::check_library(&mcheck, &mset),
            };
            results::LOGO_BITS.store(bits, std::sync::atomic::Ordering::Relaxed);
            results::LOGO_RNA.store(rna, std::sync::atomic::Ordering::Relaxed);
            report(&all, &library, out_dir, &opt);
            results::LOGO_BITS.store(false, std::sync::atomic::Ordering::Relaxed);
            results::LOGO_RNA.store(false, std::sync::atomic::Ordering::Relaxed);
        }
        eprintln!(
            "\n\tDe novo motifs written to {}/homerMotifs.motifs* ({:.1}s)",
            out_dir,
            start.elapsed().as_secs_f64()
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fdr_like_perl() {
        // two real motifs, three random runs
        let f = empirical_fdr(&[-50.0, -10.0], &[-20.0, -5.0, -12.0, -1.0], 3);
        assert_eq!(results::perl_num(f[0]), "0.333333333333333");
        // -10: two random p-values below it -> (3/3)/2
        assert_eq!(results::perl_num(f[1]), "0.5");
        let t = add_fdr(
            ">A\tB\t1\t-50\t0\tT:1(1%),B:1(1%),P:1e-21\tX\n0.25\n",
            &f[..1],
        );
        assert_eq!(
            t,
            ">A\tB\t1\t-50\t0\tT:1(1%),B:1(1%),P:1e-21,FDR:0.333333333333333\tX\n0.25\n"
        );
    }
}
