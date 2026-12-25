//! Tag counting for `annotatePeaks` (HOMER's `getPeakTags`) and its
//! histogram mode (`-hist`).

use crate::findpeaks::{self, Peak, PeakLibrary, TagSet};
use crate::seq::Seq;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

/// A string as Perl uses it in arithmetic.
fn num(s: &str) -> f64 {
    let t = s.trim();
    let mut end = 0;
    for (i, _) in t.char_indices().chain(std::iter::once((t.len(), ' '))) {
        if t[..i].parse::<f64>().is_ok() {
            end = i;
        }
    }
    t[..end].parse().unwrap_or(0.0)
}

/// HomerConfig::readTagInfo: the total number of tags of a directory as
/// written in tagInfo.txt (text and value), allowing for `-pc`.
pub fn tag_total(dir: &str, pc: &str) -> (String, f64) {
    let path = format!("{}/tagInfo.txt", dir);
    let text = fs::read_to_string(&path).unwrap_or_else(|_| {
        eprintln!("Could not open {}", path);
        std::process::exit(1);
    });
    let mut p = String::from("0");
    let mut t = String::from("0");
    for (i, raw) in text.lines().enumerate() {
        if i == 0 {
            continue;
        }
        let l = raw.replace('\r', "");
        let line: Vec<&str> = l.split('\t').collect();
        if i == 1 || line[0] == "genome" {
            p = line.get(1).unwrap_or(&"").to_string();
            t = line.get(2).unwrap_or(&"").to_string();
        }
    }
    let pcv = num(pc);
    if pcv == 1.0 {
        let v = num(&p);
        return (p, v);
    }
    if pcv > 1.0 {
        if let Ok(dist) = fs::read_to_string(format!("{}/tagCountDistribution.txt", dir)) {
            let mut total = 0.0;
            for (i, raw) in dist.lines().enumerate() {
                if i == 0 {
                    continue;
                }
                let line: Vec<&str> = raw.trim_end_matches('\r').split('\t').collect();
                total += num(line.get(1).unwrap_or(&""));
                if line[0] == pc {
                    break;
                }
            }
            let v = num(&t) * total;
            return (crate::annotate::perl_fmt(v), v);
        }
    }
    let v = num(&t);
    (t, v)
}

pub fn direction(strand: &str) -> u8 {
    match strand {
        "+" => 0,
        "-" => 1,
        _ => findpeaks::STRAND_BOTH,
    }
}

pub fn configure(tags: &mut TagSet, frag_length: &str, pc: &str) {
    tags.maxtbp = num(pc) as f32;
    if frag_length == "auto" {
        tags.set_tag_adjust(findpeaks::TAGADJUST_AUTO);
    } else {
        tags.set_tag_adjust((num(frag_length) / 2.0).floor() as i32);
    }
}

pub fn make_peak(name: &str, chr: &str, s: i64, e: i64, strand: u8) -> Peak {
    let (s, e) = (s as i32, e as i32);
    Peak {
        name: name.to_string(),
        chr: chr.to_string(),
        ref_pos: ((s as i64 + e as i64) / 2) as i32,
        start: s,
        end: e,
        tag_start: s,
        tag_end: e,
        strand,
        v: 0.0,
        focus_ratio: 0.0,
        data: None,
        uniq_map: -1,
    }
}

/// `getPeakTags <peaks> <dir> -strand .. -tagAdjust .. -tbp .. (-fixed |
/// -start -half -end half)`: tags in each peak. Peaks that HOMER's peak
/// reader would skip get None.
pub fn count_in_peaks<'a>(
    tags: &mut TagSet,
    rows: impl Iterator<Item = (&'a str, &'a str, i64, i64, Option<u8>)>,
    frag_length: &str,
    strand: &str,
    pc: &str,
    half: Option<i32>,
    ratio: bool,
) -> Vec<Option<f64>> {
    configure(tags, frag_length, pc);
    let mut lib = PeakLibrary::new(1_000_000);
    let mut slot: Vec<Option<usize>> = Vec::new();
    // peaks on chromosomes without tags keep HOMER's initial 0
    let mut has_tags: Vec<bool> = Vec::new();
    for (name, chr, s, e, st) in rows {
        has_tags.push(tags.lib.chr_index(chr).is_some());
        match st {
            Some(st) => {
                slot.push(Some(lib.len()));
                lib.add(make_peak(name, chr, s, e, st));
            }
            None => slot.push(None),
        }
    }
    match half {
        None => lib.set_tag_size_fixed(0, 0),
        Some(h) => lib.set_tag_size_ref_pos(findpeaks::NULL_OFFSET, -h, h),
    }
    let counts = lib.count_tags(tags, direction(strand), None);
    slot.into_iter()
        .zip(has_tags)
        .map(|(s, on_chr)| {
            s.map(|i| {
                if !ratio || !on_chr {
                    counts.values[i]
                } else if counts.positions[i] > 0.0 {
                    // COUNT_MODE_RATIO: average value per tag position
                    counts.values[i] / counts.positions[i]
                } else {
                    f64::NAN
                }
            })
        })
        .collect()
}

pub struct HistRow<'a> {
    pub id: &'a str,
    pub chr: &'a str,
    pub s: i64,
    pub e: i64,
    pub lib_strand: Option<u8>,
}

pub struct HistInput<'a> {
    pub cmd: &'a str,
    pub rows: Vec<HistRow<'a>>,
    /// bins of the hash table HOMER keeps the peaks in (file lines + 1000)
    pub table: usize,
    pub given: bool,
    pub size: i64,
    pub half_size: i64,
    /// position of the region start relative to the reference point
    pub offset: i64,
    pub bin: i64,
    pub ghist: bool,
    pub tag_dirs: &'a [String],
    pub frag_length: &'a str,
    pub strand: &'a str,
    pub pc: &'a str,
    pub norm_value: &'a str,
    pub adjust: bool,
    pub motif_names: &'a [String],
    /// per row: motif name -> (position, length, minus strand)
    pub motif_sites: Vec<Vec<(&'a str, Vec<(i64, i64, bool)>)>>,
    pub seqs: Option<&'a [Seq]>,
    pub freq_offset: i64,
    /// -ratio: tag values are averaged instead of summed
    pub ratio: bool,
    /// -histNorm: per-region totals (at least this) normalize each region
    pub hist_norm: f64,
    pub revopp: bool,
    /// -cons: conservation strings in extraction order, and their offset
    pub cons: Option<(Vec<&'a [u8]>, i64)>,
    /// -di: dinucleotide frequencies too
    pub di: bool,
    /// -normLength
    pub norm_length: f64,
    /// -bedGraph / -wig files (true for wiggle), in that order
    pub cov_files: Vec<(&'a str, bool)>,
}

type Hist = BTreeMap<i64, f64>;

fn add(h: &mut Hist, k: i64, v: f64) {
    *h.entry(k).or_insert(0.0) += v;
}

/// `annotatePeaks.pl -hist <bin>`: average profiles of motif sites, tags
/// and nucleotide frequencies around the peaks (or, with `-ghist`, one row
/// per peak).
pub fn histogram(h: &HistInput) {
    let fmt = crate::annotate::perl_fmt;
    let bin = h.bin;
    let binf = bin as f64;
    let n_rows = h.rows.len();
    // bin of a position: per-bp bins, or a fraction of the region
    let bp_bin = |pos: f64| -> i64 { ((pos / binf + 0.5).floor() as i64) * bin };
    let frac_bin = |pos: f64, width: f64| -> i64 { (pos / width * binf).floor() as i64 };
    let (g_start, g_end, g_inc) = if h.given {
        (1, bin, 1)
    } else {
        let e = bp_bin(h.half_size as f64);
        (-e, e, bin)
    };

    let mut names: Vec<String> = Vec::new();
    let mut hists: Vec<Hist> = Vec::new();
    // ghist: per column group, per row, the cells of that row
    let mut ghist_cols: Vec<Vec<Option<String>>> = Vec::new();

    // ---- motifs ----
    for mname in h.motif_names {
        let mut p5 = Hist::new();
        let mut p3 = Hist::new();
        let mut total = Hist::new();
        let mut gcol: Vec<Option<String>> = Vec::with_capacity(n_rows);
        for (ri, r) in h.rows.iter().enumerate() {
            let width = (r.e - r.s) as f64;
            let mut peak_total = Hist::new();
            if let Some((_, list)) = h.motif_sites[ri].iter().find(|(k, _)| k == mname) {
                for &(p, len, minus) in list {
                    let mut pos = p;
                    if minus {
                        pos += len - 1;
                    }
                    let mid = if minus { pos - len / 2 } else { pos + len / 2 };
                    if h.given {
                        let mut v = 1.0;
                        if width > 0.0 {
                            v /= width / binf;
                        }
                        if pos >= 0 && pos as f64 <= width {
                            let b = frac_bin(pos as f64, width);
                            add(if minus { &mut p3 } else { &mut p5 }, b, v);
                        }
                        if mid >= 0 && mid as f64 <= width {
                            let b = frac_bin(mid as f64, width);
                            add(&mut total, b, v);
                            add(&mut peak_total, b, v);
                        }
                    } else {
                        add(
                            if minus { &mut p3 } else { &mut p5 },
                            bp_bin(pos as f64),
                            1.0,
                        );
                        let b = bp_bin(mid as f64);
                        add(&mut total, b, 1.0);
                        add(&mut peak_total, b, 1.0);
                    }
                }
            }
            if h.ghist {
                let mut s = String::new();
                let mut b = g_start;
                while b <= g_end {
                    s.push('\t');
                    s.push_str(&fmt(peak_total.get(&b).copied().unwrap_or(0.0)));
                    b += g_inc;
                }
                gcol.push(Some(s));
            }
        }
        names.push(format!("{} total sites", mname));
        names.push(format!("{} + sites", mname));
        names.push(format!("{} - sites", mname));
        hists.push(total);
        hists.push(p5);
        hists.push(p3);
        ghist_cols.push(gcol);
    }

    // ---- tag directories ----
    let mut sets: Vec<(TagSet, String, f64, f64)> = Vec::new();
    for dir in h.tag_dirs {
        let (_, total) = tag_total(dir, h.pc);
        let tags = TagSet::open(dir, false).unwrap_or_else(|e| {
            eprintln!("!!! Could not open tag directory {}: {}", dir, e);
            std::process::exit(1);
        });
        let frag = if h.frag_length == "auto" {
            tags.lib.fragment_length_estimate as f64
        } else {
            num(h.frag_length)
        };
        sets.push((tags, dir.clone(), total, frag));
    }
    let mut norm = num(h.norm_value);
    if h.adjust && norm < 1.0 && !sets.is_empty() {
        norm = sets.iter().map(|s| s.2).sum::<f64>() / sets.len() as f64;
    }
    let init2one = num(h.pc);
    let p5_on = h.strand != "-";
    let p3_on = h.strand != "+";
    for (tags, dir, total, frag) in sets.iter_mut() {
        let frag = *frag;
        let mut factor = 1.0;
        if h.adjust && *total >= 1.0 {
            // HOMER multiplies by the factor as printed with two decimals
            factor = format!("{:.2}", norm / *total).parse().unwrap();
        }
        let mut lib = PeakLibrary::new(h.table);
        let mut row_of: Vec<usize> = Vec::new();
        for (ri, r) in h.rows.iter().enumerate() {
            if let Some(st) = r.lib_strand {
                lib.add(make_peak(r.id, r.chr, r.s, r.e, st));
                row_of.push(ri);
            }
        }
        tags.maxtbp = 0.0;
        tags.set_tag_adjust(0);
        let (region_start, region_end) = if h.given {
            // getPeakTags -fixed widens each peak by twice the directory's
            // fragment length estimate (tags exactly at a start shared by
            // several peaks then reach all of them)
            let extra = (2.0 * (tags.lib.fragment_length_estimate as f64).abs()) as i32;
            lib.set_tag_size_fixed(-extra, extra);
            (0i64, 0i64)
        } else {
            let half_region = h.size.div_euclid(2) + bin * 2 + frag.abs() as i64;
            lib.set_tag_size_ref_pos(h.offset as i32, -half_region as i32, half_region as i32);
            (-half_region, half_region)
        };
        let per_peak = lib.peak_tags(tags);
        let norm_len = if h.ratio || h.norm_length <= 1e-10 {
            1.0
        } else {
            h.norm_length / frag
        };
        let mut p5 = Hist::new();
        let mut p3 = Hist::new();
        let mut diff = Hist::new();
        // positions added, for -ratio averages
        let mut p5n = Hist::new();
        let mut p3n = Hist::new();
        let mut diff_n = Hist::new();
        let mut gcol: Vec<Option<String>> = vec![None; n_rows];
        for pi in lib.keys() {
            let r = &h.rows[row_of[pi]];
            let width = (r.e - r.s) as f64;
            let end_pos = if h.given {
                (r.e - r.s) + region_end
            } else {
                region_end
            };
            // tags at each position, as "pos=plus|minus" pairs
            let list = &per_peak[pi];
            let mut groups: Vec<(i64, Option<f64>, Option<f64>)> = Vec::new();
            let mut j = 0;
            while j < list.len() {
                let p = list[j].p as i64;
                if p > end_pos {
                    break;
                }
                if p >= region_start {
                    let mut ps: Option<f32> = None;
                    let mut ns: Option<f32> = None;
                    let mut k = j;
                    loop {
                        let t = &list[k];
                        let slot = if t.d == 0 { &mut ps } else { &mut ns };
                        *slot = Some(slot.map_or(t.v, |x| x + t.v));
                        if k + 1 < list.len() && list[k + 1].p == list[k].p {
                            k += 1;
                        } else {
                            break;
                        }
                    }
                    j = k;
                    // values pass through text with one decimal
                    let rd = |x: f32| -> f64 { format!("{:.1}", x).parse().unwrap() };
                    groups.push((p, ps.map(rd), ns.map(rd)));
                }
                j += 1;
            }
            if groups.is_empty() {
                continue;
            }
            let prep = |v: Option<f64>, scale: bool| -> Option<f64> {
                v.map(|mut x| {
                    if init2one > 0.0 && x > init2one {
                        x = init2one;
                    }
                    if h.adjust && scale {
                        x *= factor;
                    }
                    x
                })
            };
            let (p5_total, p3_total, all_total) = if h.hist_norm > 0.0 {
                let (mut a5, mut a3, mut aa) = (0.0, 0.0, 0.0);
                for &(_, v5, v3) in &groups {
                    if !h.revopp {
                        a3 = 0.0;
                    }
                    if let (Some(v), true) = (prep(v5, true), p5_on) {
                        a5 += v;
                        aa += v;
                    }
                    if let (Some(v), true) = (prep(v3, true), p3_on) {
                        a3 += v;
                        aa += v;
                    }
                }
                let m = |x: f64| if x < h.hist_norm { h.hist_norm } else { x };
                (m(a5), m(a3), m(aa))
            } else {
                let t = if h.given { width / binf } else { 1.0 };
                (t, t, t)
            };
            let mut peak_map = Hist::new();
            let mut peak_map_n = Hist::new();
            for &(pos, v5, v3) in &groups {
                let (v5, v3) = (prep(v5, !h.ratio), prep(v3, !h.ratio));
                let posf = pos as f64;
                let b = if h.given {
                    frac_bin(posf, width)
                } else {
                    bp_bin(posf)
                };
                if let (Some(v), true) = (v5, p5_on) {
                    if h.ratio {
                        add(&mut p5, b, v);
                        add(&mut p5n, b, 1.0);
                    } else {
                        add(&mut p5, b, v / p5_total);
                    }
                    let end = posf + frag;
                    let end_bin = if h.given {
                        frac_bin(end, width) + 1
                    } else {
                        bp_bin(end) + bin
                    };
                    let c = if h.ratio {
                        v / norm_len
                    } else {
                        v / all_total * norm_len
                    };
                    add(&mut diff, b, c);
                    add(&mut diff, end_bin, -c);
                    add(&mut peak_map, b, c);
                    add(&mut peak_map, end_bin, -c);
                    add(&mut diff_n, b, 1.0);
                    add(&mut diff_n, end_bin, -1.0);
                    add(&mut peak_map_n, b, 1.0);
                    add(&mut peak_map_n, end_bin, -1.0);
                }
                if let (Some(v), true) = (v3, p3_on) {
                    if h.ratio {
                        add(&mut p3, b, v);
                        add(&mut p3n, b, 1.0);
                    } else {
                        add(&mut p3, b, v / p3_total);
                    }
                    let end = posf - frag;
                    let (start_bin, end_bin) = if h.given {
                        (frac_bin(end, width), b + 1)
                    } else {
                        (bp_bin(end), b + bin)
                    };
                    let c = if h.ratio {
                        v / norm_len
                    } else {
                        v / all_total * norm_len
                    };
                    add(&mut diff, start_bin, c);
                    add(&mut diff, end_bin, -c);
                    add(&mut peak_map, start_bin, c);
                    add(&mut peak_map, end_bin, -c);
                    add(&mut diff_n, start_bin, 1.0);
                    add(&mut diff_n, end_bin, -1.0);
                    add(&mut peak_map_n, start_bin, 1.0);
                    add(&mut peak_map_n, end_bin, -1.0);
                }
            }
            if h.ghist {
                let mut cov = Hist::new();
                let (mut value, mut nn) = (0.0, 0.0);
                for (&b, &d) in &peak_map {
                    value += d;
                    nn += peak_map_n.get(&b).copied().unwrap_or(0.0);
                    let mut v = value;
                    if h.ratio && nn > 0.0 {
                        v /= nn;
                    }
                    cov.insert(b, v);
                }
                let mut s = String::new();
                let mut last = 0.0;
                let mut b = g_start;
                while b <= g_end {
                    if let Some(&v) = cov.get(&b) {
                        last = v;
                    }
                    s.push('\t');
                    s.push_str(&fmt(last));
                    b += g_inc;
                }
                gcol[row_of[pi]] = Some(s);
            }
        }
        let mut coverage = Hist::new();
        if diff.len() > 1 {
            let mut cum = Hist::new();
            let (mut value, mut nn) = (0.0, 0.0);
            for (&b, &d) in &diff {
                value += d;
                nn += diff_n.get(&b).copied().unwrap_or(0.0);
                let mut v = value;
                if h.ratio && nn > 0.0 {
                    v /= nn;
                }
                cum.insert(b, v);
            }
            let (mut b, end, inc) = if h.given {
                (0, bin, 1)
            } else {
                (
                    *diff.keys().next().unwrap(),
                    *diff.keys().next_back().unwrap(),
                    bin,
                )
            };
            let mut last = 0.0;
            while b <= end {
                if let Some(&v) = cum.get(&b) {
                    last = v;
                }
                coverage.insert(b, if h.ratio { last } else { last * binf });
                b += inc;
            }
        }
        if h.ratio {
            for (b, v) in p5.iter_mut() {
                *v /= p5n[b];
            }
            for (b, v) in p3.iter_mut() {
                *v /= p3n[b];
            }
        }
        names.push(format!("{} Coverage", dir));
        names.push(format!("{} + Tags", dir));
        names.push(format!("{} - Tags", dir));
        hists.push(coverage);
        hists.push(p5);
        hists.push(p3);
        ghist_cols.push(gcol);
    }

    // ---- bedGraph / wiggle files ----
    for &(file, wig) in &h.cov_files {
        let mut lib = PeakLibrary::new(h.table);
        let mut row_of: Vec<usize> = Vec::new();
        for (ri, r) in h.rows.iter().enumerate() {
            if let Some(st) = r.lib_strand {
                lib.add(make_peak(r.id, r.chr, r.s, r.e, st));
                row_of.push(ri);
            }
        }
        let half_region = (h.size.div_euclid(2) + bin * 2) as i32;
        let cp = crate::annotate_cov::CovPeaks::new(
            lib,
            h.given,
            h.offset as i32,
            -half_region,
            half_region,
            0,
        );
        let wig_ratio = if h.given { 1.0 } else { binf };
        let mut p5 = Hist::new();
        let mut p3 = Hist::new();
        let mut diff = Hist::new();
        let mut p5n = Hist::new();
        let mut p3n = Hist::new();
        let mut diff_n = Hist::new();
        let mut gcol: Vec<Option<String>> = vec![None; n_rows];
        for (pi, links) in cp.links(file, wig) {
            let ri = row_of[pi];
            let r = &h.rows[ri];
            let width = (r.e - r.s) as f64;
            // the values pass through getPeakTags' text ("%.3lf")
            let vals: Vec<(f64, f64, f64)> = links
                .iter()
                .map(|l| {
                    let v: f64 = format!("{:.3}", l.v as f64).parse().unwrap();
                    (l.p as f64, (l.p + l.len) as f64, v)
                })
                .collect();
            let (mut all_total, mut p5_total, mut p3_total) = (1.0, 1.0, 1.0);
            if h.hist_norm > 0.0 {
                let (mut a, mut t5, mut t3) = (0.0, 0.0, 0.0);
                for &(p0, p1, v) in &vals {
                    a += v * (p1 - p0);
                    t5 += v;
                    t3 += v;
                }
                let m = |x: f64| if x < h.hist_norm { h.hist_norm } else { x };
                all_total = m(a);
                p5_total = m(t5);
                p3_total = m(t3);
            }
            let mut peak_map = Hist::new();
            let mut peak_map_n = Hist::new();
            for &(p0, p1, v) in &vals {
                let (bs, be) = if h.given {
                    (frac_bin(p0, width), frac_bin(p1, width))
                } else {
                    (bp_bin(p0), bp_bin(p1))
                };
                add(&mut p5, bs, v / p5_total);
                add(&mut p5n, bs, p5_total);
                add(&mut p3, be, v / p3_total);
                add(&mut p3n, be, p3_total);
                let c = v / all_total * wig_ratio;
                add(&mut diff, bs, c);
                add(&mut diff, be, -c);
                add(&mut peak_map, bs, c);
                add(&mut peak_map, be, -c);
                add(&mut diff_n, bs, 1.0);
                add(&mut diff_n, be, -1.0);
                add(&mut peak_map_n, bs, 1.0);
                add(&mut peak_map_n, be, -1.0);
            }
            if h.ghist {
                let mut cov = Hist::new();
                let (mut value, mut nn) = (0.0, 0.0);
                for (&b, &d) in &peak_map {
                    value += d;
                    nn += peak_map_n.get(&b).copied().unwrap_or(0.0);
                    let mut v = value;
                    if h.ratio && nn > 0.0 {
                        v /= nn;
                    }
                    cov.insert(b, v / binf);
                }
                let mut s = String::new();
                let mut last = 0.0;
                let mut b = g_start;
                while b <= g_end {
                    if let Some(&v) = cov.get(&b) {
                        last = v;
                    }
                    s.push('\t');
                    s.push_str(&fmt(last));
                    b += g_inc;
                }
                gcol[ri] = Some(s);
            }
        }
        let mut coverage = Hist::new();
        if diff.len() > 1 {
            let mut cum = Hist::new();
            let (mut value, mut nn) = (0.0, 0.0);
            for (&b, &d) in &diff {
                value += d;
                nn += diff_n.get(&b).copied().unwrap_or(0.0);
                let mut v = value;
                if h.ratio && nn > 0.0 {
                    v /= nn;
                }
                cum.insert(b, v);
            }
            let (mut b, end, inc) = if h.given {
                (0, bin, 1)
            } else {
                (
                    *diff.keys().next().unwrap(),
                    *diff.keys().next_back().unwrap(),
                    bin,
                )
            };
            let mut last = 0.0;
            while b <= end {
                if let Some(&v) = cum.get(&b) {
                    last = v;
                }
                coverage.insert(b, last);
                b += inc;
            }
        }
        if h.ratio {
            for (b, v) in p5.iter_mut() {
                *v /= p5n[b];
            }
            for (b, v) in p3.iter_mut() {
                *v /= p3n[b];
            }
        }
        names.push(format!("{} Coverage", file));
        names.push(format!("{} + Tags", file));
        names.push(format!("{} - Tags", file));
        hists.push(coverage);
        hists.push(p5);
        hists.push(p3);
        ghist_cols.push(gcol);
    }

    let mut out = String::new();
    if h.ghist {
        out.push_str("Gene");
        let mut empty = String::new();
        for g in 0..ghist_cols.len() {
            if h.given {
                for j in 1..=bin {
                    let _ = write!(out, "\t{:.1}%", j as f64 / binf * 100.0);
                    if g == 0 {
                        empty.push_str("\t0");
                    }
                }
            } else {
                let mut b = g_start;
                while b <= g_end {
                    let _ = write!(out, "\t{}", b);
                    if g == 0 {
                        empty.push_str("\t0");
                    }
                    b += bin;
                }
            }
        }
        out.push('\n');
        for (ri, r) in h.rows.iter().enumerate() {
            if !ghist_cols.iter().any(|c| c[ri].is_some()) {
                continue;
            }
            out.push_str(r.id);
            for c in &ghist_cols {
                out.push_str(c[ri].as_deref().unwrap_or(&empty));
            }
            out.push('\n');
        }
        print!("{}", out);
        return;
    }

    let total_bp = if h.ratio {
        1.0
    } else if h.given {
        n_rows as f64
    } else {
        binf * n_rows as f64
    };
    for hist in hists.iter_mut() {
        for v in hist.values_mut() {
            *v /= total_bp;
        }
    }

    // ---- nucleotide frequencies ----
    if let Some(seqs) = h.seqs {
        let length = if h.given {
            seqs.first().map_or(0, |s| s.s.len())
        } else {
            h.size as usize
        };
        let mut freq = vec![[0.0f64; 4]; length];
        let mut difreq = vec![[0.0f64; 16]; length];
        for s in seqs {
            let n = s.s.len();
            for (i, &c) in s.s.iter().take(length).enumerate() {
                if c < 4 {
                    freq[i][c as usize] += 1.0;
                    if i + 1 < n && s.s[i + 1] < 4 {
                        difreq[i][(c * 4 + s.s[i + 1]) as usize] += 1.0;
                    }
                }
            }
        }
        // homerTools freq columns: A C G T, A/T C/G A/G C/T, AA .. TT
        let limit = if h.di { 24 } else { 4 };
        let mut sums: Vec<Hist> = vec![Hist::new(); limit];
        let mut counts: BTreeMap<i64, f64> = BTreeMap::new();
        let six = |x: f64| -> f64 { format!("{:.6}", x).parse().unwrap() };
        for (i, f) in freq.iter().enumerate() {
            let tot: f64 = f.iter().sum();
            let d = &difreq[i];
            let ditot: f64 = d.iter().sum();
            let b = bp_bin((i as i64 + h.freq_offset) as f64);
            *counts.entry(b).or_insert(0.0) += 1.0;
            for (j, sum) in sums.iter_mut().enumerate() {
                let v: f64 = if j < 4 {
                    if tot < 0.001 { 0.0 } else { six(f[j] / tot) }
                } else if ditot < 0.001 {
                    0.0
                } else {
                    match j {
                        4 => six((d[0] + d[3] + d[12] + d[15]) / ditot),
                        5 => six((d[5] + d[6] + d[9] + d[10]) / ditot),
                        6 => six((d[0] + d[2] + d[8] + d[10]) / ditot),
                        7 => six((d[5] + d[7] + d[13] + d[15]) / ditot),
                        _ => six(d[j - 8] / ditot),
                    }
                };
                add(sum, b, v);
            }
        }
        const FREQ_NAMES: [&str; 24] = [
            "A", "C", "G", "T", "A/T", "C/G", "A/G", "C/T", "AA", "AC", "AG", "AT", "CA", "CC",
            "CG", "CT", "GA", "GC", "GG", "GT", "TA", "TC", "TG", "TT",
        ];
        for (j, mut s) in sums.into_iter().enumerate() {
            for (b, v) in s.iter_mut() {
                *v /= counts[b];
            }
            names.push(format!("{} frequency", FREQ_NAMES[j]));
            hists.push(s);
        }
    }

    // ---- conservation (conservationAverage.pl) ----
    if let Some((lines, off)) = &h.cons {
        let mut avg: Vec<f64> = Vec::new();
        for (k, c) in lines.iter().enumerate() {
            let v: Vec<f64> = c
                .iter()
                .map(|&b| if b.is_ascii_digit() { (b - b'0') as f64 } else { 0.0 } / 9.0)
                .collect();
            if k == 0 {
                avg = v;
            } else {
                for (i, x) in v.into_iter().enumerate() {
                    if i < avg.len() {
                        avg[i] += x;
                    } else {
                        avg.push(x);
                    }
                }
            }
        }
        let n = lines.len() as f64;
        let mut cons = Hist::new();
        let mut counts: BTreeMap<i64, f64> = BTreeMap::new();
        for (i, a) in avg.iter().enumerate() {
            let v = crate::annotate::perl_num(&fmt(a / n));
            let b = bp_bin((off + i as i64) as f64);
            add(&mut cons, b, v);
            *counts.entry(b).or_insert(0.0) += 1.0;
        }
        for (b, v) in cons.iter_mut() {
            *v /= counts[b];
        }
        names.push("Conservation".to_string());
        hists.push(cons);
    }

    let _ = write!(out, "Distance from Center (cmd={})", h.cmd);
    for n in &names {
        out.push('\t');
        out.push_str(n);
    }
    out.push('\n');
    let (mut i, end, inc) = if h.given {
        (0, bin - 1, 1)
    } else {
        let e = bp_bin(h.half_size as f64);
        (-e, e, bin)
    };
    while i <= end {
        if h.given {
            out.push_str(&fmt((i + 1) as f64 / binf));
        } else {
            let _ = write!(out, "{}", i);
        }
        for hist in &hists {
            out.push('\t');
            out.push_str(&fmt(hist.get(&i).copied().unwrap_or(0.0)));
        }
        out.push('\n');
        i += inc;
    }
    print!("{}", out);
}
