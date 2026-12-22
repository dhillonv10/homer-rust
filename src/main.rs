mod known;
mod motif;
mod scan;
mod seq;
mod stats;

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
\t\tnorm   autonormalize background sequence weights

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
            "-nout" => o.nout = Some(next(&mut i)),
            "-p" => o.cpus = next(&mut i).parse().ok(),
            "-opt" => o.opt = true,
            "-neutral" => o.neutral = true,
            "-nlen" => o.nlen = next(&mut i).parse().unwrap_or(0),
            "-nmax" => o.nmax = next(&mut i).parse().ok(),
            "-maxBack" => o.max_back = next(&mut i).parse().ok(),
            "-offset" => o.offset = next(&mut i).parse().ok(),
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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        usage();
    }
    let cmd = args[1].as_str();
    if !matches!(cmd, "known" | "find" | "norm") {
        usage();
    }
    let o = parse(&args[2..]);
    if let Some(n) = o.cpus {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(n.max(1)).build_global();
    }
    let strand = o.strand.unwrap_or(Strand::Both);
    let find = cmd == "find";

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
        set.normalize(o.nlen, strand, o.nout.as_deref(), o.neutral, o.nmax.unwrap_or(160))
            .unwrap_or_else(|e| fail(&e.to_string()));
    }
    if cmd == "norm" {
        write_out(&o.out, &set.group_file());
        return;
    }

    let motif_file = o.motif_file.clone().unwrap_or_else(|| fail("Need a file of known motifs for homer to do anything"));
    let mut motifs = motif::read_motif_file(&motif_file)
        .unwrap_or_else(|_| fail(&format!("Couldn't open motif file: {}", motif_file)));
    eprintln!("\t{} motifs loaded", motifs.len());
    let packed = scan::Packed::new(&set.seqs);

    if find {
        eprintln!("\tFinding instances of {} motif(s)", motifs.len());
        let text = known::find_sites(&set, &packed, &mut motifs, strand, o.offset);
        write_out(&o.out, &text);
        return;
    }

    let scorer = Scorer::new(o.scoring.unwrap_or(Scoring::Binomial), set.num_target, set.num_background);
    eprintln!("\tChecking enrichment of {} motif(s)", motifs.len());
    if o.opt {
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
        known::enrichment(&set, &packed, &mut motifs, strand, &scorer);
    }
    if motifs.is_empty() {
        eprintln!("!!! No motifs to analyze !!!");
    } else {
        known::sort_by_logp(&mut motifs);
        write_out(&o.out, &known::enrichment_table(&motifs, set.num_target, set.num_background));
    }
    if let Some(path) = &o.mout {
        let mut text = String::new();
        for m in motifs.iter_mut() {
            m.print(&mut text);
        }
        let _ = fs::write(path, text);
    }
}
