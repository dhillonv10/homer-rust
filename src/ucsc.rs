//! makeUCSCfile (bedGraph tracks from a tag directory), and HOMER's
//! pos2bed.pl / bed2pos.pl converters.

use crate::annotate::{perl_fmt, perl_num};
use crate::findpeaks::{TAGADJUST_AUTO, fmt_e};
use crate::tags::{ChrTags, FRAGMENT_LEN_GIVEN, Tag, TagLibrary, cmp_tags};
use std::fs::File;
use std::io::{self, BufWriter, Write};

const STRAND_POSITIVE: u8 = 0;
const STRAND_NEGATIVE: u8 = 1;
const STRAND_BOTH: u8 = 2;
const STRAND_SEPARATE: u8 = 3;

const UCSC_CHIPSEQ: i32 = 0;
const UCSC_RNASEQ: i32 = 1;
const UCSC_METHYLATED_CPG: i32 = 2;
const UCSC_UNMETHYLATED_CPG: i32 = 3;
const UCSC_DNASE: i32 = 4;
const UCSC_TSS: i32 = 5;
const UCSC_DAMID: i32 = 6;

const COVERAGE_MIN_NORMLENGTH: i32 = 25;
const BYTES_PER_LINE: f64 = 6.1;

fn empty_tag() -> Tag {
    Tag {
        p: 0,
        len: -1,
        v: 0.0,
        d: 0,
    }
}

struct Opts {
    norm_length: f64,
    resolution: i32,
    neg: bool,
    style: i32,
    avg: bool,
    last_tag: bool,
    log: bool,
    subtract: bool,
    circos: Option<(String, i64, i64)>,
    /// -uniqmap <directory>: scale reads by the mappable fraction of their fragment
    uniqmap: Option<String>,
}

/// ChrTags::getCoverageTags: a step function of read coverage, as
/// (position, cumulative value) change points.
fn coverage_tags(
    tags_in: &[Tag],
    norm_factor: f64,
    strand: u8,
    set_frag_length: i32,
    o: &Opts,
    umc: Option<&crate::uniqmap::UniqMap>,
) -> Vec<Tag> {
    let n = tags_in.len();
    if n < 1 {
        return Vec::new();
    }
    let mut tags = tags_in.to_vec();
    let mut cov: Vec<Tag> = Vec::with_capacity(2 * n);
    let mut frag_length = set_frag_length;
    let half_frag_length = set_frag_length / 2;
    let total_mappable = set_frag_length as f64;
    let last_position = tags[n - 1].p;
    for t in tags.iter_mut() {
        if strand != STRAND_BOTH && t.d != strand {
            continue;
        }
        let padj = if t.d == STRAND_POSITIVE { -1 } else { 0 };
        if o.style == UCSC_UNMETHYLATED_CPG {
            t.v = (-1.0 * (1.0 - t.v as f64)) as f32;
        }
        t.v *= norm_factor as f32;
        if set_frag_length == FRAGMENT_LEN_GIVEN {
            frag_length = t.len;
        }
        if o.norm_length > 1e-10 {
            let l = frag_length.max(COVERAGE_MIN_NORMLENGTH);
            t.v = (t.v as f64 * (o.norm_length / l as f64)) as f32;
        }
        if let Some(u) = umc {
            let start = (t.p + padj - half_frag_length) as i64;
            let end = (t.p + padj + half_frag_length) as i64;
            let map = u.count_region(start, end, t.d) as f64;
            let mut frac = map / total_mappable;
            if frac < 0.10 {
                frac = 0.10;
            }
            t.v = (t.v as f64 / frac) as f32;
        }
        let mut a = Tag {
            p: t.p + padj,
            len: t.len,
            v: t.v,
            d: 0,
        };
        if o.last_tag && a.p > last_position {
            a.p = last_position;
        }
        let mut b = Tag {
            p: 0,
            len: t.len,
            v: 0.0,
            d: 0,
        };
        if set_frag_length == FRAGMENT_LEN_GIVEN {
            frag_length = b.len;
        }
        if t.d == 0 {
            b.p = t.p + padj + frag_length;
            b.v = -t.v;
        } else {
            b.p = t.p + padj - frag_length;
            if b.p < 0 {
                b.p = 1;
            }
            a.v = -t.v;
            b.v = t.v;
        }
        if o.last_tag && b.p > last_position {
            b.p = last_position;
        }
        cov.push(a);
        cov.push(b);
    }
    if cov.is_empty() {
        // HOMER still reports one (empty) position
        return vec![empty_tag()];
    }
    cov.sort_by(cmp_tags);
    let mut last = 0usize;
    for i in 1..cov.len() {
        if cov[i].p == cov[i - 1].p {
            let v = cov[i].v;
            cov[last].v += v;
        } else {
            last += 1;
            if last == i {
                continue;
            }
            cov[last] = cov[i];
        }
    }
    cov.truncate(last + 1);
    let mut total = 0.0f32;
    for t in cov.iter_mut() {
        total += t.v;
        t.v = total;
    }
    cov
}

/// ChrTags::getRatioTags, with HOMER's array size (coverage + input
/// positions) and so its empty trailing entries.
fn ratio_tags(cov: &[Tag], input: &[Tag], pseudo: f64, subtract: bool) -> Vec<Tag> {
    let mut out = vec![empty_tag(); cov.len() + input.len()];
    let f = |c: f64, i: f64| -> f32 {
        if subtract {
            ((c + pseudo) - (i + pseudo)) as f32
        } else {
            ((c + pseudo) / (i + pseudo)) as f32
        }
    };
    let mut ii = 0usize;
    let mut ri = 0usize;
    let mut cur = 0.0f64;
    let mut cur_in = 0.0f64;
    for c in cov {
        let cp = c.p;
        while ii < input.len() && input[ii].p < cp {
            cur_in = input[ii].v as f64;
            out[ri].p = input[ii].p;
            out[ri].d = 0;
            out[ri].v = f(cur, cur_in);
            ri += 1;
            ii += 1;
        }
        cur = c.v as f64;
        if ii < input.len() && cp == input[ii].p {
            cur_in = input[ii].v as f64;
            ii += 1;
        }
        out[ri].p = cp;
        out[ri].d = 0;
        out[ri].v = f(cur, cur_in);
        ri += 1;
    }
    if ii < input.len() {
        // HOMER reads input[ii] (not input[i]) on each pass
        for _ in ii..input.len() {
            cur_in = input[ii].v as f64;
            out[ri].p = input[ii].p;
            out[ri].d = 0;
            out[ri].v = f(cur, cur_in);
            ri += 1;
        }
    }
    out
}

fn in_circos(o: &Opts, start: i64, end: i64) -> bool {
    match &o.circos {
        Some((_, cs, ce)) => !(*ce < start || *cs > end),
        None => true,
    }
}

fn fmt2(v: f64) -> String {
    format!("{:.2}", v)
}

#[allow(clippy::too_many_arguments)]
fn chr_bedgraph(
    out: &mut dyn Write,
    ct: &ChrTags,
    tags: &[Tag],
    norm_factor: f64,
    strand: u8,
    frag_length: i32,
    mut reduction_ratio: f64,
    input: Option<&[Tag]>,
    pseudo: f64,
    input_norm_factor: f64,
    og_total: f64,
    adj_total: f64,
    o: &Opts,
) -> io::Result<()> {
    let chr = &ct.name;
    let umc = o.uniqmap.as_ref().map(|d| crate::uniqmap::UniqMap::load(d, chr));
    let mut cov = coverage_tags(tags, norm_factor, strand, frag_length, o, umc.as_ref());
    if let Some(inp) = input {
        let ci = coverage_tags(inp, input_norm_factor, strand, frag_length, o, umc.as_ref());
        cov = ratio_tags(&cov, &ci, pseudo, o.subtract);
    }
    let has_input = input.is_some();
    let np = cov.len();
    if reduction_ratio < 1.0 {
        let adjust = adj_total / og_total;
        reduction_ratio /= adjust;
    }
    let res = o.resolution as i64;
    let print = |out: &mut dyn Write, s: i64, e: i64, mut value: f64| -> io::Result<()> {
        if o.log {
            value = value.ln() / 2f64.ln();
        }
        if o.neg {
            value *= -1.0;
        }
        writeln!(out, "{}\t{}\t{}\t{}", chr, s, e, fmt2(value))
    };
    if reduction_ratio >= 1.0 {
        if o.resolution > 1 {
            if np == 0 {
                return Ok(());
            }
            let avg = o.avg;
            let mut cur = 0usize;
            let mut i = 0i64;
            let lastp = cov[np - 1].p as i64;
            while i < lastp {
                while cur < np && (cov[cur].p as i64) < i {
                    cur += 1;
                }
                if cur >= np {
                    break;
                }
                let mut next = cur;
                while next < np && (cov[next].p as i64) < i + res {
                    next += 1;
                }
                if next == np {
                    next = np - 1;
                }
                let mut value = 0.0f64;
                let mut n = 0.0f64;
                let mut skip = false;
                if cov[cur].p as i64 > i + res {
                    if cur == 0 {
                        skip = true;
                    } else if !avg {
                        if value < cov[cur - 1].v as f64 {
                            value = cov[cur - 1].v as f64;
                        }
                    } else {
                        n += res as f64;
                        value += res as f64 * cov[cur - 1].v as f64;
                    }
                } else {
                    if cur != 0 {
                        if !avg {
                            if value < cov[cur - 1].v as f64 {
                                value = cov[cur - 1].v as f64;
                            }
                        } else {
                            let d = (cov[cur].p as i64 - i) as f64;
                            value += cov[cur - 1].v as f64 * d;
                            n += d;
                        }
                    } else if avg {
                        let d = (cov[cur].p as i64 - i) as f64;
                        value += 0.0;
                        n += d;
                    }
                    for j in cur..next {
                        if cur == np - 1 {
                            break;
                        }
                        if !avg {
                            if value < cov[j].v as f64 {
                                value = cov[j].v as f64;
                            }
                        } else {
                            let mut d = (cov[j + 1].p - cov[j].p) as f64;
                            if cov[j + 1].p as i64 > i + res {
                                d = (i + res - cov[j].p as i64) as f64;
                            }
                            value += cov[j].v as f64 * d;
                            n += d;
                        }
                    }
                }
                if !skip {
                    if avg && n > 0.5 {
                        value /= n;
                    }
                    if (value > 0.05 || value < -0.05 || has_input) && in_circos(o, i, i + res) {
                        print(out, i, i + res, value)?;
                    }
                }
                i += res;
            }
        } else {
            for i in 0..np.saturating_sub(1) {
                let v = cov[i].v;
                // a float against the double 0.05, as in HOMER
                if v as f64 > 0.05 || (v as f64) < -0.05 {
                    let pp = cov[i].p.max(0);
                    if pp < cov[i + 1].p && in_circos(o, pp as i64, cov[i + 1].p as i64) {
                        print(out, pp as i64, cov[i + 1].p as i64, v as f64)?;
                    }
                }
            }
        }
    } else if np > 0 {
        // fewer, averaged segments to keep the file small
        let norm_adjust = norm_factor / reduction_ratio;
        let mut running = (cov[0].v as f64 / norm_adjust).abs();
        let mut last_value = 0i64;
        let mut last_position = cov[0].p;
        let mut last_index = 0usize;
        for i in 1..np {
            running += (((cov[i].v - cov[i - 1].v) as f64) / norm_factor * reduction_ratio).abs();
            if (running as i64) > last_value {
                if last_position != cov[i].p {
                    let mut start = cov[last_index].p;
                    let end = cov[i].p;
                    let mut sum = 0.0f32;
                    let mut range = 0.0f32;
                    for j in last_index..i {
                        let diff = (cov[j + 1].p - cov[j].p) as f32;
                        sum += diff * cov[j].v;
                        range += diff;
                    }
                    let mut avg_value = 0.0f32;
                    if range > 0.0 {
                        avg_value = sum / range;
                    }
                    if start < 1 {
                        start = 1;
                    }
                    if (avg_value as f64 > 0.05 || (avg_value as f64) < -0.05 || has_input)
                        && start < end
                        && in_circos(o, start as i64, end as i64)
                    {
                        if o.log {
                            avg_value = ((avg_value as f64).ln() / 2f64.ln()) as f32;
                        }
                        let v = if o.neg {
                            -1.0 * avg_value as f64
                        } else {
                            avg_value as f64
                        };
                        writeln!(out, "{}\t{}\t{}\t{}", chr, start, end, fmt2(v))?;
                    }
                    last_value = running as i64;
                    last_position = cov[i].p;
                    last_index = i;
                } else {
                    last_index = i;
                }
            }
        }
    }
    Ok(())
}

fn usage_ucsc() -> ! {
    eprint!(
        "\n\tUsage: makeUCSCfile <tag directory> [options]\n\
\n\tCreates a bedgraph file for visualization using the UCSC Genome Browser\n\
\n\tGeneral Options:\n\
\t\t-fsize <#> (Size of file, when gzipped, default: 1e10, i.e. no reduction)\n\
\t\t-strand <both|separate|+|-> (control if reads are separated by strand, default: both)\n\
\t\t-fragLength <# | auto | given> (Approximate fragment length, default: auto)\n\
\t\t-adjust <#> (Adjust edge of tag 3' by # bp, negative for 5', default: none[good for dnase])\n\
\t\t-tbp <#> (Maximum tags per bp to count, default: no limit)\n\
\t\t-mintbp <#> (Minimum tags per bp to count, default: no limit)\n\
\t\t-res <#> (Resolution, in bp, of file, default: 1)\n\
\t\t\t-avg (report average coverage if resolution is larger than 1bp, default: max is reported)\n\
\t\t-lastTag (To keep ucsc happy, last mapped tag is NOT extended by default\n\
\t\t\tUsing this option will allow extending of data past the last tag position)\n\
\t\t-norm <#> (Total number of tags to normalize experiment to, default: 1e7)\n\
\t\t-normLength <#> (Expected length of fragment to normalize to [0=off], default: 100)\n\
\t\t-noadj or -raw (Do not normalize tag counts)\n\
\t\t-neg (plot negative values, i.e. for - strand transcription)\n\
\t\t-color <(0-255),(0-255),(0-255)> (no spaces, rgb color for UCSC track, default: random)\n\
\t\t-i <input tag directory> (normalize bedGraph to input data)\n\
\t\t\t-pseudo <#> (Number of pseudo counts used to smooth out low coverage areas, default: 5)\n\
\t\t\t-log (report log2 ratio instead of linear ratio)\n\
\t\t\t-subtract (subtract input instead of taking the ratio between experiments, default: ratio)\n\
\t\t\t-inputtbp <#>, -inputFragLength <#>, -inputAdjust <#> can also be set\n\
\t\t-o <filename|auto> (send output to this file - will be gzipped, default: prints to stdout)\n\
\t\t\tauto: this will place an appropriately named file in the tag directory\n\
\t\t-name <...> (Name of UCSC track, default: auto generated)\n\
\t\t-style <option> (chipseq, rnaseq, tss, dnase, methylated, unmethylated, damid)\n\
\t\t-circos <chrN:XXX-YYY|genome> (output only a specific region for circos[no header])\n\
\t\t-skipChr <chrName> (Skip this chromosome when making bedGraph)\n\
\t\t-noheader (don't print track lines, useful when making bigWigs)\n\n"
    );
    std::process::exit(0);
}

fn c_int(s: &str) -> i32 {
    crate::tags::scan_int(s).unwrap_or(0) as i32
}
fn c_f64(s: &str) -> f64 {
    crate::tags::scan_float(s).unwrap_or(0.0)
}

/// parseUCSCpositionStr: chr:start-end
fn parse_position(s: &str) -> (String, i64, i64) {
    let (chr, rest) = s.split_once(':').unwrap_or((s, ""));
    let rest = rest.replace(',', "");
    let (a, b) = rest.split_once('-').unwrap_or((rest.as_str(), ""));
    (
        chr.to_string(),
        crate::tags::scan_int(a).unwrap_or(0),
        crate::tags::scan_int(b).unwrap_or(0),
    )
}

/// a number in [0,1) for Perl's rand(), seeded from the clock
pub fn rand_unit() -> f64 {
    let (a, b, c) = random_color();
    ((a as f64 * 256.0 + b as f64) * 256.0 + c as f64) / 16_777_216.0
}

fn random_color() -> (i32, i32, i32) {
    let mut x = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(1)
        | 1;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        ((x >> 11) % 256) as i32
    };
    (next(), next(), next())
}

fn lib_name(lib: &TagLibrary, dir: &str) -> String {
    if let Some(n) = &lib.name {
        return n.clone();
    }
    // TagLibrary::makeName: the last part of the directory path
    let cols: Vec<&str> = dir.split('/').collect();
    let mut n = cols[cols.len() - 1];
    if n.is_empty() && cols.len() > 1 {
        n = cols[cols.len() - 2];
    }
    n.to_string()
}

fn header(out: &mut dyn Write, name: &str, color: &str, style: i32) -> io::Result<()> {
    write!(
        out,
        "track type=bedGraph name=\"{}\" description=\"{}\" color={} \
visibility=full yLineOnOff=on autoScale=on yLineMark=\"0.0\" \
alwaysZero=on graphType=bar maxHeightPixels=128:75:11 ",
        name, name, color
    )?;
    if style == UCSC_METHYLATED_CPG || style == UCSC_UNMETHYLATED_CPG {
        writeln!(out, "windowingFunction=mean smoothingWindow=off")
    } else {
        writeln!(out, "windowingFunction=maximum smoothingWindow=off")
    }
}

pub fn make_ucsc_file_cmd(args: &[String]) {
    if args.is_empty() {
        usage_ucsc();
    }
    let directory = args[0].clone();
    if directory.starts_with('-') {
        eprintln!("!!! First argument should be a <tag directory>");
        usage_ucsc();
    }
    let mut input_dir: Option<String> = None;
    let mut name: Option<String> = None;
    let mut strand = STRAND_BOTH;
    let mut file_size = 1e10f64;
    let mut norm_tag_count = 1e7f64;
    let mut color: Option<String> = None;
    let mut pseudo = 5.0f64;
    let mut frag_length = TAGADJUST_AUTO;
    let mut input_frag_length = TAGADJUST_AUTO;
    let mut output: Option<String> = None;
    let mut skip_chr: Vec<String> = Vec::new();
    let mut tag_adjust = 0i32;
    let mut input_tag_adjust = 0i32;
    let mut no_header = false;
    let (mut tbp, mut mintbp, mut inputtbp, mut mininputtbp) = (0f64, 0f64, 0f64, 0f64);
    let mut circos_flag = false;
    let mut bigwig: Option<String> = None;
    let mut o = Opts {
        norm_length: 100.0,
        resolution: 1,
        neg: false,
        style: UCSC_CHIPSEQ,
        avg: false,
        last_tag: true,
        log: false,
        subtract: false,
        circos: None,
        uniqmap: None,
    };
    let mut i = 1;
    let next = |i: &mut usize| -> String {
        *i += 1;
        match args.get(*i) {
            Some(s) => s.clone(),
            None => {
                eprintln!("!!! Missing value for {}", args[*i - 1]);
                std::process::exit(1)
            }
        }
    };
    while i < args.len() {
        let a = args[i].as_str();
        if !a.starts_with('-') {
            i += 1;
            continue;
        }
        match a {
            "-fsize" => file_size = c_f64(&next(&mut i)),
            "-fragLength" | "-inputFragLength" => {
                let v = next(&mut i);
                let f = match v.as_str() {
                    "auto" => TAGADJUST_AUTO,
                    "given" => FRAGMENT_LEN_GIVEN,
                    _ => c_int(&v),
                };
                if a == "-fragLength" {
                    frag_length = f;
                } else {
                    input_frag_length = f;
                }
            }
            "-strand" => {
                let v = next(&mut i);
                strand = match v.as_str() {
                    "both" => STRAND_BOTH,
                    "separate" => STRAND_SEPARATE,
                    "+" => STRAND_POSITIVE,
                    "-" => STRAND_NEGATIVE,
                    _ => {
                        eprintln!("\t!!!! -strand {} is not an option", v);
                        usage_ucsc();
                    }
                };
            }
            "-skipChr" => {
                while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                    i += 1;
                    skip_chr.push(args[i].clone());
                }
            }
            "-log" | "-log2" => o.log = true,
            "-subtract" => o.subtract = true,
            "-noheader" => no_header = true,
            "-i" => {
                let v = next(&mut i);
                eprintln!("\tUsing {} as an input experiment", v);
                input_dir = Some(v);
            }
            "-o" => output = Some(next(&mut i)),
            "-normLength" => o.norm_length = c_f64(&next(&mut i)),
            "-mintbp" => mintbp = c_f64(&next(&mut i)),
            "-mininputtbp" => mininputtbp = c_f64(&next(&mut i)),
            "-avg" => o.avg = true,
            "-neg" => o.neg = true,
            "-uniqmap" => o.uniqmap = Some(next(&mut i)),
            "-circos" | "-circosChr" => {
                circos_flag = true;
                let v = next(&mut i);
                if v != "genome" {
                    let p = if a == "-circos" {
                        parse_position(&v)
                    } else {
                        (v.clone(), 1, 1_000_000_000)
                    };
                    eprintln!("\tExtracting data for {}:{}-{}", p.0, p.1, p.2);
                    o.circos = Some(p);
                }
            }
            "-noadj" | "-raw" => norm_tag_count = 0.0,
            "-style" => {
                let v = next(&mut i);
                match v.as_str() {
                    "unmethylated" | "methylated" => {
                        o.style = if v == "methylated" {
                            UCSC_METHYLATED_CPG
                        } else {
                            UCSC_UNMETHYLATED_CPG
                        };
                        frag_length = 1;
                        norm_tag_count = 0.0;
                        o.norm_length = 0.0;
                    }
                    "damid" => {
                        o.style = UCSC_DAMID;
                        frag_length = 2000;
                        tag_adjust = -1000;
                    }
                    "tss" => {
                        o.style = UCSC_TSS;
                        strand = STRAND_SEPARATE;
                        o.norm_length = 0.0;
                        frag_length = 1;
                    }
                    "dnase" => o.style = UCSC_DNASE,
                    "chipseq" => o.style = UCSC_CHIPSEQ,
                    "rnaseq" | "rna" => {
                        o.style = UCSC_RNASEQ;
                        strand = STRAND_SEPARATE;
                        frag_length = FRAGMENT_LEN_GIVEN;
                    }
                    _ => {
                        eprintln!("\t!!!! -style {} is not an option", v);
                        usage_ucsc();
                    }
                }
            }
            "-tbp" => tbp = c_f64(&next(&mut i)),
            "-inputtbp" => inputtbp = c_f64(&next(&mut i)),
            "-pseudo" => pseudo = c_f64(&next(&mut i)),
            "-lastTag" => o.last_tag = false,
            "-res" => o.resolution = c_int(&next(&mut i)),
            "-name" => name = Some(next(&mut i)),
            "-adjust" => tag_adjust = c_int(&next(&mut i)),
            "-inputAdjust" => input_tag_adjust = c_int(&next(&mut i)),
            "-norm" => norm_tag_count = c_f64(&next(&mut i)),
            "-bigWig" => {
                let f = next(&mut i);
                if std::fs::metadata(&f).is_err() {
                    eprintln!(
                        "\t!!!! Must specify a valid chromosme size file (see UCSC documentation) !!!!"
                    );
                    std::process::exit(0);
                }
                if file_size < 1e8 {
                    eprintln!("\tWhen using bigWig it's recommended that you set \"-fsize 1e20\"");
                }
                bigwig = Some(f);
            }
            "-color" => color = Some(next(&mut i)),
            _ => {
                eprintln!("!!! Error in cmd line: {}", a);
                usage_ucsc();
            }
        }
        i += 1;
    }

    if bigwig.is_some() && strand == STRAND_SEPARATE {
        eprintln!("!!! Error: Cannot use \"-bigWig\" and \"-strand separate\" in same command !!!");
        eprintln!(
            "!!! Must do each strand separately: i.e. \"-strand +\" and then \"-strand -\" !!!"
        );
        std::process::exit(0);
    }
    let wanted = |c: &str| {
        o.circos.as_ref().is_none_or(|(cc, _, _)| cc == c) && !skip_chr.iter().any(|s| s == c)
    };
    let open = |d: &str| -> TagLibrary {
        match TagLibrary::open_only(d, &wanted) {
            Ok(l) => l,
            Err(e) => {
                eprintln!("{}", e);
                std::process::exit(1)
            }
        }
    };
    let mut tags = open(&directory);
    if frag_length != TAGADJUST_AUTO {
        tags.set_frag_length(frag_length);
    }
    if o.style == UCSC_DNASE {
        tag_adjust = -(tags.fragment_length_estimate / 2);
    }
    if tags.fragment_length_estimate == FRAGMENT_LEN_GIVEN {
        eprintln!("\n\tVisualization fragment length = given");
    } else {
        eprintln!(
            "\n\tVisualization fragment length = {}",
            tags.fragment_length_estimate
        );
    }
    let mut input = None;
    if let Some(d) = &input_dir {
        let mut lib = open(d);
        if input_frag_length != TAGADJUST_AUTO {
            lib.set_frag_length(input_frag_length);
        }
        if o.style == UCSC_DNASE {
            input_tag_adjust = -(lib.fragment_length_estimate / 2);
        }
        if lib.fragment_length_estimate == FRAGMENT_LEN_GIVEN {
            eprintln!("\n\tVisualization of input fragment length = given");
        } else {
            eprintln!(
                "\n\tVisualization of input fragment length = {}",
                lib.fragment_length_estimate
            );
        }
        input = Some(lib);
    }

    let mut out_name: Option<String> = None;
    let mut out: Box<dyn Write> = match &output {
        None => Box::new(BufWriter::new(io::stdout().lock())),
        Some(f) => {
            let path = if f == "auto" {
                let p = format!(
                    "{}/{}.ucsc.{}",
                    directory,
                    lib_name(&tags, &directory),
                    if bigwig.is_some() {
                        "bigWig"
                    } else {
                        "bedGraph"
                    }
                );
                eprintln!("\tOutput file: {}", p);
                p
            } else {
                f.clone()
            };
            match File::create(&path) {
                Ok(fh) => {
                    out_name = Some(path);
                    Box::new(BufWriter::new(fh))
                }
                Err(_) => {
                    if f == "auto" {
                        eprintln!("!!! Could not open autofile {} for writing!!!", path);
                    } else {
                        eprintln!("!!! Could not open {} for writing!!!", path);
                    }
                    std::process::exit(1);
                }
            }
        }
    };

    // TagLibrary::printBedGraph
    let (c1, c2, c3) = if color.is_none() {
        random_color()
    } else {
        (0, 0, 0)
    };
    let mut cc = color
        .clone()
        .unwrap_or_else(|| format!("{},{},{}", c1, c2, c3));
    let ucscname = match &name {
        Some(n) => n.clone(),
        None => {
            let n = lib_name(&tags, &directory);
            let mut ratio = String::new();
            if let Some(d) = &input_dir {
                ratio = if o.log {
                    format!(" normalized to {} (log2)", d)
                } else {
                    format!(" normalized to {}", d)
                };
            }
            if o.style == UCSC_METHYLATED_CPG {
                format!(
                    "{} Methylated Cytosines Total Positions = {}{}",
                    n,
                    fmt_e(tags.total_positions as f64, 2),
                    ratio
                )
            } else if o.style == UCSC_UNMETHYLATED_CPG {
                format!(
                    "{} Unmethylated Cytosines Total Positions = {}{}",
                    n,
                    fmt_e(tags.total_positions as f64, 2),
                    ratio
                )
            } else {
                format!(
                    "{} Total Tags = {}, normalized to {}{}",
                    n,
                    fmt_e(tags.total_tags, 2),
                    fmt_e(norm_tag_count, 2),
                    ratio
                )
            }
        }
    };
    let mut reduction_ratio = 1.0f64;
    if file_size > 1.0 {
        let mut datapoints = file_size / 2.0 / BYTES_PER_LINE;
        if strand == STRAND_POSITIVE || strand == STRAND_NEGATIVE {
            datapoints /= 2.0;
        }
        reduction_ratio = datapoints / tags.total_positions as f64;
        if reduction_ratio < 1.0 {
            eprintln!("\tReduction Ratio set at {:.6}", reduction_ratio);
        } else {
            eprintln!("\tNo need to remove tags to get desired file size");
        }
    }
    let mut norm_factor = norm_tag_count / tags.total_tags;
    if norm_tag_count < 0.00001 {
        norm_factor = 1.0;
    }
    let mut input_norm_factor = 1.0;
    if let Some(inp) = &input {
        if inp.total_tags > 0.001 {
            input_norm_factor = norm_tag_count / inp.total_tags;
        }
        if norm_tag_count < 0.00001 {
            input_norm_factor = 1.0;
        }
        pseudo *= norm_factor.max(input_norm_factor);
    }
    let frag = tags.fragment_length_estimate;
    let mut order: Vec<usize> = (0..tags.chrs.len()).collect();
    order.sort_by(|&a, &b| {
        tags.chrs[a]
            .name
            .as_bytes()
            .cmp(tags.chrs[b].name.as_bytes())
    });

    let mut passes: Vec<(u8, String)> = Vec::new();
    if strand == STRAND_SEPARATE || strand == STRAND_POSITIVE {
        passes.push((STRAND_POSITIVE, format!("{} + strand", ucscname)));
    } else if strand == STRAND_BOTH {
        passes.push((STRAND_BOTH, ucscname.clone()));
    }
    if strand == STRAND_SEPARATE || strand == STRAND_NEGATIVE {
        passes.push((STRAND_NEGATIVE, format!("{} - strand", ucscname)));
    }
    let load = |c: &ChrTags, maxtbp: f64, mintbp: f64, adj: i32| -> (Vec<Tag>, f64) {
        let mut cc = c.clone();
        cc.pe.clear();
        cc.adjust(maxtbp as f32, mintbp as f32, adj);
        (cc.tags, cc.total_tags)
    };
    let run = |out: &mut dyn Write| -> io::Result<()> {
        for (pi, (cur_strand, track)) in passes.iter().enumerate() {
            if *cur_strand == STRAND_NEGATIVE && pi > 0 && color.is_none() {
                cc = format!("{},{},{}", c1 / 2, c2 / 2, c3 / 2);
            }
            if !circos_flag && !no_header {
                if bigwig.is_none() {
                    header(out, track, &cc, o.style)?;
                } else if output.is_some() {
                    // the track line for a bigWig goes to stdout
                    let mut so = io::stdout().lock();
                    write!(
                        so,
                        "track type=bigWig name=\"{}\" description=\"{}\" \
bigDataUrl=http://server/path/file(Needs to be filled in) color={} \
visibility=full yLineOnOff=on autoScale=on yLineMark=\"0.0\" \
alwaysZero=on graphType=bar maxHeightPixels=128:75:11 ",
                        track, track, cc
                    )?;
                    if o.style == UCSC_METHYLATED_CPG || o.style == UCSC_UNMETHYLATED_CPG {
                        writeln!(so, "windowingFunction=mean smoothingWindow=off")?;
                    } else {
                        writeln!(so, "windowingFunction=maximum smoothingWindow=off")?;
                    }
                }
            }
            for &ci in &order {
                let ct = &tags.chrs[ci];
                if let Some((cchr, _, _)) = &o.circos {
                    if &ct.name != cchr {
                        continue;
                    }
                }
                if skip_chr.iter().any(|s| s == &ct.name) {
                    continue;
                }
                if *cur_strand == STRAND_NEGATIVE {
                    eprintln!("\tGenerating reverse strand bedGraph for {}", ct.name);
                } else {
                    eprintln!("\tGenerating bedGraph for {}", ct.name);
                }
                let (t, adj_total) = load(ct, tbp, mintbp, tag_adjust);
                let inp = input.as_ref().and_then(|l| {
                    l.chr_index(&ct.name)
                        .map(|k| load(&l.chrs[k], inputtbp, mininputtbp, input_tag_adjust).0)
                });
                chr_bedgraph(
                    out,
                    ct,
                    &t,
                    norm_factor,
                    *cur_strand,
                    frag,
                    reduction_ratio,
                    inp.as_deref(),
                    pseudo,
                    input_norm_factor,
                    ct.total_tags,
                    adj_total,
                    &o,
                )?;
            }
        }
        Ok(())
    };
    let mut run = run;
    if let Err(e) = run(&mut *out).and_then(|_| out.flush()) {
        eprintln!("!!! Error writing output: {}", e);
        std::process::exit(1);
    }
    drop(out);
    if let (Some(p), Some(sizes_file)) = (&out_name, &bigwig) {
        eprintln!("\tCreating bigWig from bedGraph {}", p);
        // bedGraphToBigWig into <file>.tmp, then moved over the bedGraph
        let tmp = format!("{}.tmp", p);
        let made = crate::bigwig::read_chrom_sizes(sizes_file).and_then(|sizes| {
            crate::bigwig::bedgraph_to_bigwig(
                &crate::bigwig::Source::File(p),
                &sizes,
                crate::bigwig::WriteOpts::defaults(),
            )
        });
        match made {
            Ok(bw) => {
                if let Err(e) = std::fs::write(&tmp, bw).and_then(|_| std::fs::rename(&tmp, p)) {
                    eprintln!("!!! Could not write {}: {}", p, e);
                    std::process::exit(1);
                }
            }
            Err(e) => {
                // the bedGraph is left in place, as when HOMER's call fails
                eprintln!("{}", e);
                eprintln!("mv: cannot stat '{}': No such file or directory", tmp);
            }
        }
        return;
    }
    if let Some(p) = out_name {
        if !circos_flag {
            eprintln!("\tGzipping file {}", p);
            if let Err(e) = gzip_file(&p) {
                eprintln!("!!! Could not gzip {}: {}", p, e);
                std::process::exit(1);
            }
        }
    }
}

/// `gzip -f file`: writes file.gz and removes file.
fn gzip_file(path: &str) -> io::Result<()> {
    let data = std::fs::read(path)?;
    let gz = format!("{}.gz", path);
    let f = BufWriter::new(File::create(&gz)?);
    let mut enc = flate2::GzBuilder::new()
        .filename(
            std::path::Path::new(path)
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("")
                .as_bytes(),
        )
        .write(f, flate2::Compression::new(6));
    enc.write_all(&data)?;
    enc.finish()?.flush()?;
    std::fs::remove_file(path)
}

fn perl_split_tabs(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return Vec::new();
    }
    let mut v: Vec<&str> = line.split('\t').collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

/// Lines as Perl's `while (<IN>) { chomp; s/\r//g; ... }` sees them.
fn perl_lines(path: &str) -> Vec<String> {
    let data = match std::fs::read(path) {
        Ok(d) => d,
        Err(_) => return Vec::new(),
    };
    let s = String::from_utf8_lossy(&data);
    let mut out = Vec::new();
    for l in s.split_inclusive('\n') {
        let l = l.strip_suffix('\n').unwrap_or(l);
        out.push(l.replace('\r', ""));
    }
    out
}

/// Perl's `s/(\..*?)$//`: drop everything from the first '.'.
fn strip_extension(s: &str) -> String {
    match s.find('.') {
        Some(i) => s[..i].to_string(),
        None => s.to_string(),
    }
}

fn open_output(out: &str) -> Box<dyn Write> {
    if out.is_empty() {
        return Box::new(BufWriter::new(io::stdout().lock()));
    }
    eprintln!("\tOutput File: {}", out);
    match File::create(out) {
        Ok(f) => Box::new(BufWriter::new(f)),
        Err(_) => Box::new(io::sink()),
    }
}

pub fn pos2bed_cmd(args: &[String]) {
    if args.is_empty() {
        eprint!(
            "\n\tUsage: pos2bed.pl [options] <peak/pos file>\n\
\n\tThis will output a BED-format file to stdout\n\
\n\tOptions:\n\
\t\t-o <filename> (Output to file)\n\
\t\t-bed (Output to file with same name as input with *.bed extension)\n\
\t\t-track <name> (Include track line with name for uploading to UCSC Genome Browser)\n\
\t\t-5 (Set 5th column to the value 1 instead of value in 6th column of pos file)\n\
\t\t-float (Allow the 5th column to be a floating point number, default: integer)\n\
\t\t-color strand (color strands red and blue, will also add a track line to file)\n\n"
        );
        return;
    }
    let mut input = String::new();
    let mut output = String::new();
    let mut one = false;
    let mut track = String::new();
    let mut bed = false;
    let mut integer = true;
    let mut color_flag = false;
    let mut color_type = String::new();
    let mut i = 0;
    let arg = |i: usize| args.get(i).cloned().unwrap_or_default();
    while i < args.len() {
        match args[i].as_str() {
            "-o" => {
                i += 1;
                output = arg(i);
            }
            "-bed" => bed = true,
            "-track" => {
                i += 1;
                track = arg(i);
            }
            "-float" => integer = false,
            "-color" => {
                color_flag = true;
                i += 1;
                color_type = arg(i);
            }
            "-5" => one = true,
            s => input = s.to_string(),
        }
        i += 1;
    }
    if input.is_empty() {
        eprintln!("!!! Need to specify an input file!!!");
        return;
    }
    if bed {
        output = strip_extension(&input) + ".bed";
    }
    let mut out = open_output(&output);
    let mut w = || -> io::Result<usize> {
        if !track.is_empty() || color_flag {
            if track.is_empty() {
                track = input.clone();
            }
            write!(out, "track name=\"{}\"", track)?;
            if color_flag {
                write!(out, " itemRgb=\"On\"")?;
            }
            writeln!(out)?;
        }
        if std::fs::metadata(&input).is_err() {
            eprintln!("!!! Could not open input file: {}!!!!", input);
            std::process::exit(2);
        }
        let mut total = 0usize;
        for l in perl_lines(&input) {
            if l.starts_with('#') {
                writeln!(out, "{}", l)?;
                continue;
            }
            let line = perl_split_tabs(&l);
            if line.len() < 5 {
                continue;
            }
            if line[2]
                .chars()
                .next()
                .is_some_and(|c| !(c.is_ascii_digit() || c == '.' || c == '-'))
            {
                continue;
            }
            let chr = line[1];
            let mut start = perl_num(line[2]) - 1.0;
            let mut end = line[3].to_string();
            let mut v = if line.len() > 5 {
                line[5].to_string()
            } else {
                "0".to_string()
            };
            let dir = if line[4] == "1" || line[4] == "-" {
                '-'
            } else {
                '+'
            };
            if one {
                v = "1".into();
            }
            let numeric =
                !v.is_empty() && v.chars().all(|c| c.is_ascii_digit() || "e+-.".contains(c));
            if numeric {
                if integer {
                    v = perl_fmt((perl_num(&v) + 0.5).floor());
                }
            } else {
                v = "1".into();
            }
            if start < 0.0 {
                start = 0.0;
            }
            if perl_num(&end) < 0.0 {
                end = "0".into();
            }
            let start = perl_fmt(start);
            total += 1;
            write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}",
                chr, start, end, line[0], v, dir
            )?;
            if color_flag && color_type == "strand" {
                let c = if dir == '-' { "255,0,0" } else { "0,0,255" };
                write!(out, "\t{}\t{}\t{}", start, end, c)?;
            }
            writeln!(out)?;
        }
        out.flush()?;
        Ok(total)
    };
    match w() {
        Ok(total) => eprintln!("\n\tConverted {} peaks total\n", total),
        Err(e) => {
            eprintln!("!!! Error writing output: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn bed2pos_cmd(args: &[String]) {
    if args.is_empty() {
        eprint!(
            "\n\tUsage: bed2pos.pl [options] <BED file>\n\
\n\tThis outputs a position/peak file to stdout\n\
\n\tOptions:\n\
\t\t-check (Checks if the file is already peak/pos formatted)\n\
\t\t-unique (Make peaks names unique by adding numbers to replicate names)\n\
\t\t-o <filename> (Send output to this file, default: stdout)\n\
\t\t-pos (Send output to file with same name as input file with *.pos extension)\n\n"
        );
        return;
    }
    let mut check = false;
    let mut output = String::new();
    let mut ext = false;
    let mut input = String::new();
    let mut unique = false;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-check" => check = true,
            "-unique" => unique = true,
            "-o" => {
                i += 1;
                output = args.get(i).cloned().unwrap_or_default();
            }
            "-pos" => ext = true,
            s => input = s.to_string(),
        }
        i += 1;
    }
    if input.is_empty() {
        eprintln!("!!! Missing input BED file!!!");
        return;
    }
    if ext {
        output = strip_extension(&input) + ".pos";
    }
    let mut out = open_output(&output);
    if std::fs::metadata(&input).is_err() {
        eprintln!("!!! Could not open file {} !!!", input);
        std::process::exit(2);
    }
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit());
    let ws_prefix = |s: &str, p: &str| s.trim_start().starts_with(p);
    let mut names: std::collections::HashSet<String> = Default::default();
    let mut dup_count: std::collections::HashMap<String, i64> = Default::default();
    let (mut num_dup, mut bed_n, mut pos_n) = (0usize, 0usize, 0usize);
    let mut id = 1i64;
    let mut w = || -> io::Result<()> {
        for l in perl_lines(&input) {
            let line = perl_split_tabs(&l);
            if line.len() < 3 {
                continue;
            }
            if ws_prefix(line[0], "browser")
                || ws_prefix(line[0], "track")
                || ws_prefix(line[0], "#")
            {
                continue;
            }
            let mut pflag = false;
            let mut name = id.to_string();
            if check && line.len() > 4 {
                let d4 = line[4].len() == 1 && "01+,-.".contains(line[4]);
                if digits(line[2]) && digits(line[3]) && d4 {
                    pflag = true;
                    name = line[0].to_string();
                } else if digits(line[1]) && digits(line[2]) {
                    // a BED line
                } else {
                    continue;
                }
            }
            let mut fields = (
                String::new(),
                String::new(),
                String::new(),
                "+",
                "0".to_string(),
            );
            if !pflag {
                let chr = line[0].to_string();
                let start = perl_fmt(perl_num(line[1]) + 1.0);
                let end = line[2].to_string();
                let mut dir = "+";
                let mut v = "0".to_string();
                if line.len() > 3 {
                    match line[3] {
                        "-" => dir = "-",
                        "+" | "." => dir = "+",
                        s => name = s.to_string(),
                    }
                } else {
                    id += 1;
                }
                if line.len() > 4
                    && !line[4].is_empty()
                    && line[4]
                        .bytes()
                        .all(|c| c.is_ascii_digit() || b".-+\x1b".contains(&c))
                {
                    v = line[4].to_string();
                }
                if line.len() > 5 {
                    match line[5] {
                        "+" | "." => dir = "+",
                        "-" => dir = "-",
                        _ => {}
                    }
                }
                fields = (chr, start, end, dir, v);
            }
            if names.contains(&name) {
                num_dup += 1;
                let c = dup_count.entry(name.clone()).or_insert(1);
                *c += 1;
                let c = *c;
                if unique {
                    name = format!("{}-{}", name, c);
                    names.insert(name.clone());
                }
            } else {
                names.insert(name.clone());
            }
            if pflag {
                write!(out, "{}", name)?;
                for f in &line[1..] {
                    write!(out, "\t{}", f)?;
                }
                writeln!(out)?;
                pos_n += 1;
            } else {
                let (chr, start, end, dir, v) = &fields;
                writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}", name, chr, start, end, dir, v)?;
                bed_n += 1;
            }
        }
        out.flush()
    };
    if let Err(e) = w() {
        eprintln!("!!! Error writing output: {}", e);
        std::process::exit(1);
    }
    if check {
        eprintln!("\tPeak/BED file conversion summary:");
        eprintln!("\t\tBED/Header formatted lines: {}", bed_n);
        eprintln!("\t\tpeakfile formatted lines: {}", pos_n);
    }
    if unique {
        eprintln!("\t\tDuplicated Peak IDs: {}", num_dup);
    }
}
