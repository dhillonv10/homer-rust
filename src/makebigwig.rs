//! makeBigWig.pl: bigWig tracks from a tag directory, moved to a web
//! directory with a UCSC track line. HOMER's script runs makeUCSCfile, which
//! runs UCSC's bedGraphToBigWig; here both steps are homer-rs's own.

use std::io::Write;
use std::process::{Command, Stdio};

fn print_cmd(http: &str, www: &str) -> ! {
    eprint!(
        "\n\tScript for automating the process of creating bigWigs\n\
\n\tUsage: makeBigWig.pl <tag directory> <genome> [special options] [options]\n\
\n\tSpecial Options for bigWigs [choose one, don't combine]:\n\
\t\t-normal (ChIP-Seq style, default)\n\
\t\t-strand (Strand specific, for RNA-Seq and GRO-Seq)\n\
\t\t-dnase (Special options for Crawford-lab style DNase-Seq)\n\
\t\t-rna (Special options for RNAseq, -fragLength given -strand)\n\
\t\t-tss or -cage (Special options for CAGE/TSS-Seq)\n\
\t\t-cpg (Special options for mCpG/CpG)\n\
\n\tOther options:\n\
\t\tWhatever options you want to pass to makeUCSCfile\n\
\t\t!!Warning!!: do not try to specify \"-strand separate\" - use the special option above.\n\
\n\tFile options:\n\
\t\t-fsize <#> (Use to limit the size of the bigwig files)\n\
\t\t-chromSizes <chrom.size file> (specify the chromosome sizes, default: automatic)\n\
\t\t\t-forceSizeCalc (force the creation of a new chromsome size file)\n\
\t\t-url <URL> (URL directory -no filename- to tell UCSC where to look)\n\
\t\t-webdir <directory> (name of directory to place resulting bigWig file)\n\
\t\t-update or -force (overwrite bigwigs in the webDir directory, otherwise random numbers are\n\
\t\t\tadded to make the file unique.\n\
\n\tCurrent url target (-url):         {}\n\
\tCurrent web directory (-webDir):   {}\n\
\n\tYou're going to want to modify the $wwwDir and $httpDir variables at the top of\n\
\tthe makeBigWig.pl program file to accomidate your system so you don't have to\n\
\tspecify -url and -webdir all the time.\n\n",
        http, www
    );
    std::process::exit(0);
}

/// bigWigUrl / bigWigDir from HOMER's config.txt SETTINGS section
fn config_settings() -> (String, String) {
    let (mut http, mut www) = (String::new(), String::new());
    let Some(home) = crate::homerdata::homer_dir().map(|p| p.to_string_lossy().to_string()) else {
        return (http, www);
    };
    let Ok(text) = std::fs::read_to_string(format!("{}/config.txt", home)) else {
        return (http, www);
    };
    let mut section = String::new();
    for line in text.lines() {
        if let Some(s) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            section = s.to_string();
            continue;
        }
        if section != "SETTINGS" {
            continue;
        }
        let mut f = line.splitn(2, '=');
        match (f.next(), f.next()) {
            (Some("bigWigUrl"), Some(v)) => http = v.to_string(),
            (Some("bigWigDir"), Some(v)) => www = v.to_string(),
            _ => {}
        }
    }
    (http, www)
}

/// chrom.sizes from genome sequence (homerTools extract stats): FASTA files
/// in a directory, or one FASTA file.
fn chrom_sizes_from_genome(path: &str, out: &str) {
    let mut files: Vec<std::path::PathBuf> = Vec::new();
    let p = std::path::Path::new(path);
    if p.is_dir() {
        if let Ok(rd) = std::fs::read_dir(p) {
            for e in rd.flatten() {
                let n = e.file_name().to_string_lossy().to_string();
                if n.ends_with(".fa") || n.ends_with(".fasta") || n.ends_with(".fa.masked") {
                    files.push(e.path());
                }
            }
        }
        files.sort();
    } else {
        files.push(p.to_path_buf());
    }
    let mut sizes: Vec<(String, u64)> = Vec::new();
    for f in files {
        let Ok(data) = std::fs::read(&f) else {
            continue;
        };
        for line in data.split(|&b| b == b'\n') {
            if let Some(name) = line.strip_prefix(b">") {
                let name = String::from_utf8_lossy(name);
                let name = name.split_whitespace().next().unwrap_or("").to_string();
                sizes.push((name, 0));
            } else if let Some(last) = sizes.last_mut() {
                last.1 += line.iter().filter(|&&b| b != b'\r').count() as u64;
            }
        }
    }
    let mut o = String::new();
    for (n, s) in sizes {
        o.push_str(&format!("{}\t{}\n", n, s));
    }
    let _ = std::fs::write(out, o);
}

fn make_ucsc(dir: &str, fsize: &str, sizes: &str, opt: &[String]) -> String {
    let exe = std::env::current_exe().unwrap_or_else(|_| "homer-rs".into());
    let mut c = Command::new(exe);
    c.arg("makeUCSCfile")
        .arg(dir)
        .args(["-o", "auto", "-fsize", fsize, "-bigWig", sizes])
        .args(opt)
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit());
    match c.output() {
        Ok(o) => String::from_utf8_lossy(&o.stdout).to_string(),
        Err(e) => {
            eprintln!("!!! could not run makeUCSCfile: {}", e);
            String::new()
        }
    }
}

/// the first track line, pointed at the file under the url
fn track_line(stdout: &str, http: &str, file: &str) -> Option<String> {
    let line = stdout.split('\n').next()?;
    if stdout.is_empty() {
        return None;
    }
    let start = match line.find("bigDataUrl=") {
        Some(i) => &line[..i],
        None => line,
    };
    let end = match line.find("in)") {
        Some(i) => &line[i + 3..],
        None => line,
    };
    Some(format!("{}bigDataUrl={}{}{}\n", start, http, file, end))
}

fn mv(from: &str, to: &str) {
    if std::fs::rename(from, to).is_err() {
        if std::fs::copy(from, to).is_ok() {
            let _ = std::fs::remove_file(from);
        } else {
            eprintln!("mv: cannot move '{}' to '{}'", from, to);
        }
    }
}

pub fn make_bigwig_cmd(args: &[String]) {
    let (mut http, mut www) = config_settings();
    if args.len() < 2 {
        if args.len() == 1 {
            eprintln!("!! makeBigWig.pl now requires you enter the genome !!");
        }
        print_cmd(&http, &www);
    }
    let dir = args[0].trim_end_matches('/').to_string();
    let genome = args[1].clone();
    let mut update = false;
    let mut opt: Vec<String> = Vec::new();
    let mut strand = false;
    let mut cpg = false;
    let mut fsize = "1e20".to_string();
    let mut sizes_file = String::new();
    let mut force_calc = false;
    let mut i = 2;
    let words = |o: &mut Vec<String>, s: &str| o.extend(s.split_whitespace().map(String::from));
    while i < args.len() {
        let a = args[i].as_str();
        let mut next = || {
            i += 1;
            args.get(i).cloned().unwrap_or_default()
        };
        match a {
            "-strand" => strand = true,
            "-rna" => {
                strand = true;
                words(&mut opt, "-fragLength given");
            }
            "-dnase" => words(&mut opt, "-fragLength 80 -adjust -40"),
            "-cpg" => {
                cpg = true;
                words(&mut opt, "-fragLength 1 -normLength 0");
            }
            "-cage" | "-tss" => {
                strand = true;
                words(&mut opt, "-fragLength 1");
            }
            "-normal" => {}
            "-fsize" => fsize = next(),
            "-forceSizeCalc" => force_calc = true,
            "-chromSizes" => sizes_file = next(),
            "-update" | "-force" => update = true,
            "-webdir" => www = next(),
            "-url" => http = next(),
            "-help" | "--help" => print_cmd(&http, &www),
            _ => opt.push(a.to_string()),
        }
        i += 1;
    }
    if http.is_empty() {
        eprintln!("!!! \"-url\" must be set to something (can also modify config.txt file)");
        return;
    }
    if www.is_empty() {
        eprintln!("!!! \"-webdir\" must be set to something (can also modify config.txt file)");
        return;
    }
    let rand = format!("{}", (crate::ucsc::rand_unit() * 1e7) as i64);
    if sizes_file.is_empty() {
        let home = crate::homerdata::homer_dir()
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_default();
        sizes_file = format!("{}/data/genomes/{}/chrom.sizes", home, genome);
        let custom = std::path::Path::new(&genome).is_file();
        if custom {
            sizes_file = format!("{}.chrom.sizes", genome);
        }
        if !(std::path::Path::new(&sizes_file).exists() && !force_calc) {
            eprintln!("\t!! Could not find chromosome size file ({})", sizes_file);
            eprintln!("\t   Generating one from genome sequence files...");
            let src = if custom {
                genome.clone()
            } else {
                format!("{}/data/genomes/{}/", home, genome)
            };
            chrom_sizes_from_genome(&src, &sizes_file);
        }
    }
    let top = dir.rsplit('/').next().unwrap_or(&dir).to_string();
    let bw = format!("{}.ucsc.bigWig", top);
    let track_file = format!("{}/{}.ucsc.bigWig.track.txt", dir, top);
    let mut washu: Vec<String> = Vec::new();
    let mut tracks = String::new();
    let mut place = |name: &str, out: &str, tracks: &mut String, washu: &mut Vec<String>| {
        let mut target = format!("{}/{}", www, name);
        let mut track_name = name.to_string();
        if std::path::Path::new(&target).exists() && !update {
            eprintln!("Found file {} - adding random number ({})", target, rand);
            target = format!("{}.{}", target, rand);
            track_name = format!("{}.{}", name, rand);
        }
        if let Some(t) = track_line(out, &http, &track_name) {
            tracks.push_str(&t);
            washu.push(format!("{}{}", http, track_name));
        }
        mv(&format!("{}/{}", dir, bw), &target);
    };
    if !strand && !cpg {
        let out = make_ucsc(&dir, &fsize, &sizes_file, &opt);
        place(&bw, &out, &mut tracks, &mut washu);
    } else {
        for (style, sfx) in [
            (
                if cpg {
                    "-style unmethylated"
                } else {
                    "-strand +"
                },
                "pos",
            ),
            (
                if cpg {
                    "-style methylated"
                } else {
                    "-strand -"
                },
                "neg",
            ),
        ] {
            let mut o = opt.clone();
            words(&mut o, style);
            let out = make_ucsc(&dir, &fsize, &sizes_file, &o);
            place(
                &format!("{}{}.ucsc.bigWig", top, sfx),
                &out,
                &mut tracks,
                &mut washu,
            );
        }
    }
    match std::fs::File::create(&track_file) {
        Ok(mut f) => {
            let _ = f.write_all(tracks.as_bytes());
        }
        Err(e) => eprintln!("!!! could not write {}: {}", track_file, e),
    }
    eprintln!("\n\tIf you want to upload these tracks to the WashU Epigenome Browser, use:");
    for w in &washu {
        eprintln!("\t\t{}", w);
    }
    eprintln!();
}
