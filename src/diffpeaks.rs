//! getDifferentialPeaksReplicates.pl: peaks differentially enriched between
//! replicate target and background (or input) tag directories. HOMER chains
//! makeTagDirectory, findPeaks or mergePeaks, annotatePeaks.pl -raw and
//! getDiffExpression.pl through the shell; homer-rs runs its own versions of
//! those commands in the same order, with the same temporary files in the
//! current directory.

use crate::annotate::{perl_fmt, perl_num};
use std::collections::BTreeSet;
use std::process::{Command, Stdio};

fn print_cmd(fold: &str, fdr: &str) -> ! {
    eprint!(
        "\n\tUsage: getDifferentialPeaksReplicates.pl [options] -t <IP tagdir1> [IP tagdir2] ...\n\
\t                                         -b <background tagdir1> [background tagdir2] ...\n\
\t                                         -i <Input tagdir1> [Input tagdir2] ...\n\
\t\tNote: if input is provided, peaks will be called.\n\
\n\tOptions:\n\
\t\t-f <#> (fold enrichment over bg, default: {fold})\n\
\t\t-q <#> (FDR over bg, default: {fdr})\n\
\t\t-fdr <#>, -F <#>, -L <#> (parameters for findPeaks)\n\
\t\t-genome <genome version> (genome version to use for annotation)\n\
\t\t-DESeq2 | -DESeq | -edgeR (differential stats algorithm, default: DESeq2)\n\
\t\t-balanced (normalize signal across peaks, default: normalize to read totals)\n\
\t\t-fragLength <#> (standardize estimated fragment length across analysis)\n\
\t\t-all (report all peaks, not just differentially regulated)\n\
\n\tPeak finding directives:\n\
\t\t-style <factor|histone|tsr> (findPeaks style to use for finding peaks)\n\
\t\t-use <peaks.txt|regions.txt|tsr.txt> (use existing peak files in tag directories)\n\
\t\t-p <peak file> (use specific peak file instead of tagDir/peaks.txt or finding new one)\n\
\t\tOther options will be passed to findPeaks\n\n"
    );
    std::process::exit(0);
}

/// run `homer-rs <cmd> args..`, stdout to `out` (or discarded); stderr shows
fn run(cmd: &str, args: &[String], out: Option<&str>) {
    let exe = std::env::current_exe().unwrap_or_else(|_| "homer-rs".into());
    let stdout = match out.and_then(|f| std::fs::File::create(f).ok()) {
        Some(f) => Stdio::from(f),
        None => Stdio::null(),
    };
    let _ = Command::new(exe)
        .arg(cmd)
        .args(args)
        .stdout(stdout)
        .status();
}

/// a shell word list as the shell would split HOMER's unquoted pieces
fn words(s: &str) -> Vec<String> {
    s.split_whitespace().map(String::from).collect()
}

pub fn get_differential_peaks_replicates_cmd(args: &[String]) {
    let mut fold = "2".to_string();
    let mut fdr = "0.05".to_string();
    let mut style = String::new();
    let (mut targets, mut background, mut inputs) = (Vec::new(), Vec::new(), Vec::new());
    let mut find_opts = String::new();
    let mut use_file = String::new();
    let mut given = String::new();
    let mut norm2total = "-norm2total".to_string();
    let mut diff_alg = "-DESeq2".to_string();
    let mut genome = "none".to_string();
    let mut ann_opts = String::new();
    let mut frag = String::new();
    let mut all = false;
    let mut og_cmd = String::from("getDifferentialPeaksReplicates.pl");
    for a in args {
        og_cmd.push(' ');
        og_cmd.push_str(a);
    }
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let list = |i: &mut usize, v: &mut Vec<String>| {
            *i += 1;
            while *i < args.len() {
                if args[*i].starts_with('-') {
                    *i -= 1;
                    break;
                }
                v.push(args[*i].clone());
                *i += 1;
            }
        };
        let val = |i: &mut usize| {
            *i += 1;
            args.get(*i).cloned().unwrap_or_default()
        };
        match a {
            "-t" => list(&mut i, &mut targets),
            "-i" => list(&mut i, &mut inputs),
            "-b" => list(&mut i, &mut background),
            "-f" => fold = val(&mut i),
            "-genome" => genome = val(&mut i),
            "-q" => fdr = val(&mut i),
            "-use" => {
                use_file = val(&mut i);
                if use_file == "tsr.txt" {
                    ann_opts.push_str(" -fragLength 1 -strand +");
                    if frag.is_empty() {
                        frag = " -fragLength 1".into();
                    }
                }
            }
            "-p" => given = val(&mut i),
            "-style" => {
                style = val(&mut i);
                if style == "tsr" {
                    ann_opts.push_str(" -fragLength 1 -strand +");
                    if frag.is_empty() {
                        frag = " -fragLength 1".into();
                    }
                }
            }
            "-edgeR" | "-DESeq2" | "-DESeq" => diff_alg = a.to_string(),
            "-fragLength" => frag = format!(" -fragLength {}", val(&mut i)),
            "-all" => all = true,
            "-balanced" => norm2total.clear(),
            "-h" | "--help" | "--" => print_cmd(&fold, &fdr),
            _ => {
                find_opts.push(' ');
                find_opts.push_str(a);
            }
        }
        i += 1;
    }
    let rand = format!("{}", crate::ucsc::rand_unit());
    let mut to_delete: BTreeSet<String> = BTreeSet::new();
    if diff_alg == "-edgeR" && !norm2total.is_empty() {
        eprintln!("!!! Error, -edgeR requires \"-balanced\" to work correctly!!!");
        std::process::exit(0);
    }
    let log2 = perl_num(&fold).ln() / 2f64.ln();
    if targets.is_empty() {
        eprintln!("!!! Error, need at least one target directory!!!");
        print_cmd(&fold, &fdr);
    }
    if inputs.len() + background.len() < 1 {
        eprintln!(
            "\t!!! Error: program requires either input or background experiments to perform differential calculations!"
        );
        std::process::exit(0);
    }
    let peak_file = if given.is_empty() {
        let p = format!("{}.peaks", rand);
        to_delete.insert(p.clone());
        p
    } else {
        given.clone()
    };
    if !find_opts.is_empty() {
        eprintln!(
            "\tUsing the following extra parameters for findPeaks:\n\t\t{}",
            find_opts
        );
    }
    eprintln!("\tStep1: Defining Putative Peak Set");
    if use_file.is_empty() && given.is_empty() {
        eprintln!("\t\tFinding peaks in merged meta-experiment from target tag directories");
        let target_dir = format!("{}.targetTagDir", rand);
        let mut a = vec![target_dir.clone(), "-d".into()];
        a.extend(targets.iter().cloned());
        a.extend(words(&frag));
        run("makeTagDirectory", &a, None);
        to_delete.insert(target_dir.clone());
        let input_dir = format!("{}.inputTagDir", rand);
        if style.is_empty() {
            style = "factor".into();
            eprintln!("\tUsing -style {}...", style);
        }
        let mut fa = vec![target_dir.clone(), "-style".into(), style.clone()];
        fa.extend(words(&frag));
        fa.extend(words(&find_opts));
        if !inputs.is_empty() {
            let mut a = vec![input_dir.clone(), "-d".into()];
            a.extend(inputs.iter().cloned());
            a.extend(words(&frag));
            run("makeTagDirectory", &a, None);
            to_delete.insert(input_dir.clone());
            fa.push("-i".into());
            fa.push(input_dir);
        }
        run("findPeaks", &fa, Some(&peak_file));
    } else if given.is_empty() && !use_file.is_empty() {
        let mut files = Vec::new();
        eprintln!("\t\tUsing existing peak files for features:");
        for d in targets.iter().chain(&inputs).chain(&background) {
            let p = format!("{}/{}", d, use_file);
            if std::path::Path::new(&p).exists() {
                eprintln!("\t\t\t{}", p);
                files.push(p);
            }
        }
        run("mergePeaks", &files, Some(&peak_file));
    }
    let raw_file = format!("{}.raw.txt", rand);
    let diff_file = format!("{}.diff.txt", rand);
    let mut up_file = format!("{}.Up_target_vs_bg.txt", rand);
    let mut down_file = format!("{}.Down_target_vs_bg.txt", rand);
    let mut bg_str: Vec<String> = background.iter().map(|_| "bg".to_string()).collect();
    let target_str: Vec<String> = targets.iter().map(|_| "target".to_string()).collect();
    if background.is_empty() {
        background = inputs.clone();
        bg_str = inputs.iter().map(|_| "input".to_string()).collect();
        up_file = format!("{}.Up_target_vs_input.txt", rand);
        down_file = format!("{}.Down_target_vs_input.txt", rand);
    }
    eprintln!("\n\tStep2: Quantifying reads across target/background/input tag directories\n");
    let mut a = vec![peak_file.clone(), genome.clone(), "-d".into()];
    a.extend(background.iter().cloned());
    a.extend(targets.iter().cloned());
    a.push("-raw".into());
    a.extend(words(&ann_opts));
    a.extend(words(&frag));
    run("annotatePeaks", &a, Some(&raw_file));
    eprintln!(
        "\n\tStep3: Calling R for differential enrichment statistics ({})\n",
        diff_alg
    );
    let mut a = vec![raw_file.clone()];
    a.extend(bg_str);
    a.extend(target_str);
    a.extend(words(&norm2total));
    a.push(diff_alg.clone());
    a.extend([
        "-fdr".to_string(),
        fdr.clone(),
        "-log2fold".into(),
        perl_fmt(log2),
        "-export".into(),
        rand.clone(),
    ]);
    run("getDiffExpression", &a, Some(&diff_file));
    for f in [&raw_file, &diff_file, &up_file, &down_file] {
        to_delete.insert(f.clone());
    }
    let ofile = if all { &diff_file } else { &up_file };
    let body = std::fs::read(ofile).unwrap_or_default();
    use std::io::Write;
    let mut out = std::io::stdout().lock();
    let _ = write!(out, "#cmd={}|", og_cmd);
    let _ = out.write_all(&body);
    let _ = out.flush();
    for f in &to_delete {
        if f == "/" {
            continue;
        }
        let p = std::path::Path::new(f);
        if p.is_dir() {
            let _ = std::fs::remove_dir_all(p);
        } else {
            let _ = std::fs::remove_file(p);
        }
    }
}
