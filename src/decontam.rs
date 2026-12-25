//! `homerTools decontaminate` (TagLibrary::estimateContamination and
//! TagLibrary::decontaminate): estimate how much of a tag directory comes
//! from a contaminating experiment and remove that many reads near the
//! contaminant's reads.

use crate::findpeaks::{TagSet, c_float};
use crate::tags::{Tag, chr_cmp};
use std::fmt::Write as _;
use std::process::exit;

const TAGDIR_MIN_TAG_VALUE: f64 = 0.000001;

fn usage() -> ! {
    eprint!(
        "\n\tUsage: homerTools decontaminate <Contaminated Tag Directory>\n\
         \t\t\t\t<Contaminant(background) Tag Directory> [options]\n\
         \n\tRemoves reads from an experiment that contains reads originating from another.\n\
         \tEither specify the fraction of contaminated reads (-frac <#>), or the program\n\
         \twill attempt to estimate (only works for quanitatively different experiments)\n\
         \tCreates contaminationHistogram.txt and contaminationScatterPlot.txt in the\n\
         \toutput directory to help guage the extent of contamination when estimating.\n\
         \n\tTwo tag directories are required after \"homerTools decontaminate\":\n\
         \t\t<Contaminated Tag Directory> <Contaminant Tag Directory>\n\
         \t\tThe Contaminated Tag Directory will be modified (recommend to copy the original)\n\
         \n\tOptions for command: decontaminate\n\
         \t\t-frac <#> (Estimate fraction of sample that is contaminated, default: auto)\n\
         \t\t-estimateOnly (Only estimate the contamination, do not decontaminate)\n\
         \t\t-o <output tag directory> (default: overrites contaminated tag directory)\n\
         \t\t-size <#> (Peak size for estimating contamination/Max distance from contaminant\n\
         \t\t\treads to remove contaminated reads, default: 250)\n\
         \t\t-min <#> (Minimum tag count to consider when estimating contamination, default: 20)\n\
         \t\t\n"
    );
    exit(0);
}

fn open(dir: &str) -> TagSet {
    match TagSet::open(dir, false) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("{}", e);
            exit(0);
        }
    }
}

pub fn decontaminate_program(argv: &[String]) {
    if argv.len() < 4 {
        usage();
    }
    let exp_dir = argv[2].clone();
    let input_dir = argv[3].clone();
    let mut output: Option<String> = None;
    let mut fraction = -1.0f64;
    let mut min_threshold = 20.0f32;
    let mut estonly = false;
    let mut size = 250i32;
    eprintln!();
    let arg = |i: usize| argv.get(i).cloned().unwrap_or_default();
    let mut i = 4;
    while i < argv.len() {
        match argv[i].as_str() {
            "-frac" => {
                i += 1;
                if let Some(v) = crate::tags::scan_float(&arg(i)) {
                    fraction = v;
                }
            }
            "-o" => {
                i += 1;
                output = Some(arg(i));
            }
            "-estimateOnly" => estonly = true,
            "-min" => {
                i += 1;
                if let Some(v) = crate::tags::scan_float(&arg(i)) {
                    min_threshold = v as f32;
                }
            }
            "-size" => {
                i += 1;
                if let Some(v) = crate::tags::scan_int(&arg(i)) {
                    size = v as i32;
                }
            }
            _ => usage(),
        }
        i += 1;
    }
    eprintln!("\n\tContaminated Directory: {}", exp_dir);
    eprintln!("\tContaminant Directory:  {}", input_dir);
    eprintln!();
    let out_dir = match output {
        None => {
            if !estonly {
                eprintln!("\tWarning - this will overrite the data in {}", exp_dir);
                eprintln!("\tIt is recommended that you make a copy first");
                eprintln!("\tIf you wish to stop, hit CTRL+C NOW!!!");
                for i in (1..=5).rev() {
                    eprintln!("\t\t{}", i);
                    std::thread::sleep(std::time::Duration::from_secs(1));
                }
            }
            exp_dir.clone()
        }
        Some(o) => {
            eprintln!("\tOutput Directory:    {}", o);
            let _ = std::fs::create_dir_all(&o);
            let _ = std::process::Command::new("sh")
                .arg("-c")
                .arg(format!("cp \"{}\"/* \"{}\"/", exp_dir, o))
                .status();
            o
        }
    };
    let mut tags = open(&out_dir);
    let mut input = open(&input_dir);
    if fraction < 0.0 {
        eprintln!("\tEstimating fraction of reads in from contaminated experiement\n");
        fraction = estimate(&mut tags, &mut input, &out_dir, size, min_threshold);
        if estonly {
            exit(0);
        }
    } else {
        eprintln!(
            "\tFraction of reads in from contaminated experiement: {}% [user defined]",
            c_float(fraction * 100.0, 6)
        );
    }
    decontaminate(&mut tags, &mut input, fraction, size);
    eprintln!();
    exit(0);
}

/// TagLibrary::estimateContamination
fn estimate(tags: &mut TagSet, input: &mut TagSet, dir: &str, size: i32, min: f32) -> f64 {
    tags.set_tag_adjust(0);
    input.set_tag_adjust(0);
    let mut peaks = crate::findpeaks::contamination_peaks(input, dir, size, min);
    peaks.set_tag_size_fixed(0, 0);
    let tc = peaks.count_tags(tags, 0, None);
    let ic = peaks.count_tags(input, 0, None);
    let hist_inc = 0.1f64;
    let hist_max = 20.0f64;
    let hist_limit = (hist_max / hist_inc) as i32 * 2 + 1;
    let half = (hist_max / hist_inc) as i32;
    let mut hist = vec![0.0f64; hist_limit as usize];
    let mut shist = vec![0.0f64; hist_limit as usize];
    let mut sp = String::from(
        "RegionID\tchr\tstart\tend\tstrand\tContaminated (log2)\tContaminant (log2)\n",
    );
    let (t_total, i_total) = (tags.lib.total_tags, input.lib.total_tags);
    for &k in &tc.order {
        let (t, ic) = (tc.values[k], ic.values[k]);
        let p = &peaks.peaks[k];
        let ntc = t / t_total * 1e7;
        let nic = ic / i_total * 1e7;
        let log_t = (1.0 + ntc).ln() / 2.0f64.ln();
        let log_i = (1.0 + nic).ln() / 2.0f64.ln();
        if t > min as f64 / 1.0 {
            let diff = log_i - log_t;
            let mut index = (diff / hist_inc) as i32 + half;
            if index < 0 {
                index = 0;
            }
            if index >= hist_limit {
                index = hist_limit - 1;
            }
            hist[index as usize] += 1.0;
        }
        let _ = writeln!(
            sp,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            p.name,
            p.chr,
            p.start,
            p.end,
            if p.strand == 0 { '+' } else { '-' },
            c_float(log_t, 6),
            c_float(log_i, 6)
        );
    }
    let _ = std::fs::write(format!("{}/contaminationScatterPlot.txt", dir), sp);
    let mut h = format!(
        "Log Difference (contaminant/contaminated)\tContamination Estimate\tCount(min {})\tSmoothed\n",
        c_float(min as f64, 6)
    );
    let mut good = false;
    let hl = hist_limit as usize;
    for i in 0..hl {
        if hist[i] < 0.01 && !good {
            continue;
        }
        good = true;
        let value = (i as i32 - half) as f64 * hist_inc;
        let mut n = 1.0;
        shist[i] = hist[i];
        if i > 0 {
            shist[i] += hist[i - 1];
            n += 1.0;
        }
        if i + 1 < hl {
            shist[i] += hist[i + 1];
            n += 1.0;
        }
        shist[i] /= n;
        let mut f = 1.0 / 2.0f64.powf(value);
        if f > 1.0 {
            f = 1.0;
        }
        let _ = writeln!(
            h,
            "{}\t{}\t{}\t{}",
            c_float(value, 2),
            c_float(f, 3),
            c_float(hist[i], 1),
            c_float(shist[i], 1)
        );
    }
    let _ = std::fs::write(format!("{}/contaminationHistogram.txt", dir), h);
    let mut est = 0.0;
    let mut last = 0.0;
    let mut total = 0.0;
    for i in (0..hl).rev() {
        total += shist[i];
        if shist[i] < last && total > 10.0 {
            let value = (i as i32 - half) as f64 * hist_inc;
            est = 1.0 / 2.0f64.powf(value);
            break;
        }
        last = shist[i];
    }
    eprintln!(
        "\tContamination estimate: {} ({}%)",
        c_float(est, 3),
        c_float(est * 100.0, 1)
    );
    est
}

/// ChrTags::decontaminate: remove `fraction` of each contaminant read's
/// (normalized) count from the nearest same-strand reads within
/// `max_distance`.
fn decontaminate_chr(tags: &mut [Tag], input: &[Tag], max_distance: i32, fraction: f64, norm: f64) {
    let n = tags.len() as i64;
    if n == 0 {
        return;
    }
    let mut t_index = 0usize;
    for it in input {
        let (p, d, v) = (it.p, it.d, it.v);
        let mut bad = (v as f64 * norm * fraction) as f32;
        if bad as f64 <= TAGDIR_MIN_TAG_VALUE {
            continue;
        }
        while p > tags[t_index].p && (t_index as i64) < n - 1 {
            t_index += 1;
        }
        let mut down = t_index as i64 - 1;
        let mut up = t_index as i64;
        while bad as f64 > TAGDIR_MIN_TAG_VALUE {
            let mut dist_down = max_distance * 2;
            let mut dist_up = max_distance * 2;
            if down >= 0 && down < n {
                dist_down = p - tags[down as usize].p;
            }
            if up >= 0 && up < n {
                dist_up = tags[up as usize].p - p;
            }
            if dist_up <= dist_down {
                if dist_up > max_distance {
                    break;
                }
                let t = &mut tags[up as usize];
                up += 1;
                if t.d != d {
                    continue;
                }
                if t.v > bad {
                    t.v -= bad;
                    bad = 0.0;
                } else {
                    bad -= t.v;
                    t.v = 0.0;
                }
            } else {
                if dist_down > max_distance {
                    break;
                }
                let t = &mut tags[down as usize];
                down -= 1;
                if t.d != d {
                    continue;
                }
                if t.v > bad {
                    t.v -= bad;
                    bad = 0.0;
                } else {
                    bad -= t.v;
                    t.v = 0.0;
                }
            }
        }
    }
}

/// TagLibrary::decontaminate
fn decontaminate(tags: &mut TagSet, input: &mut TagSet, fraction: f64, max_distance: i32) {
    let norm = tags.lib.total_tags / input.lib.total_tags;
    eprintln!("\tDecontaminating...");
    let start = tags.lib.total_tags;
    let mut order: Vec<usize> = (0..tags.lib.chrs.len()).collect();
    order.sort_by(|&a, &b| chr_cmp(&tags.lib.chrs[a].name, &tags.lib.chrs[b].name));
    let precision = tags.lib.precision;
    for ci in order {
        let name = tags.lib.chrs[ci].name.clone();
        eprintln!("\t\t{}...", name);
        let mut t = tags.load(ci);
        if let Some(ii) = input.lib.chr_index(&name) {
            let bg = input.load(ii);
            decontaminate_chr(&mut t, &bg, max_distance, fraction, norm);
        }
        // ChrTags::print, read back by optimizeTagFiles
        for x in t.iter_mut() {
            x.v = crate::tags::through_file(x.v, precision);
        }
        tags.lib.chrs[ci].tags = t;
    }
    if let Err(e) = tags.lib.optimize_tag_files() {
        eprintln!("{}", e);
        exit(0);
    }
    if let Err(e) = tags.lib.print_tag_info() {
        eprintln!("{}", e);
    }
    let removed = start - tags.lib.total_tags;
    eprintln!(
        "\tRemoved {} tags ({}%)",
        c_float(removed, 1),
        c_float(removed / start * 100.0, 2)
    );
}
