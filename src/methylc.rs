//! `findPeaks -style mC`: regions of low (or high) cytosine methylation
//! (HOMER's ChrTags::findmCPeaks). Tag values are methylation fractions.

use crate::tags::Tag;

#[derive(Clone, Default)]
struct Window {
    start: i32,
    end: i32,
    gstart: i32,
    gend: i32,
    num_c: i32,
    score: f64,
    avg: f64,
    avg_input: f64,
    std: f64,
}

pub struct McRegion {
    pub start: i32,
    pub end: i32,
    pub stat: f64,
    pub n: i32,
}

/// Regions on one chromosome. `methylated` looks for methylated instead of
/// unmethylated regions; with `input`, levels are compared with a second
/// sample at the same cytosines.
pub fn find_regions(
    chr: &str,
    tags: &[Tag],
    input: Option<&[Tag]>,
    peak_size: i32,
    methylated: bool,
    mut thresh: f64,
    min_c: i32,
) -> Vec<McRegion> {
    let mut out = Vec::new();
    if tags.is_empty() {
        return out;
    }
    let res_factor = 20;
    let last_p = tags[tags.len() - 1].p;
    let n_max = (last_p / peak_size * res_factor + 1).max(0) as usize;
    let step = (peak_size as f64 / res_factor as f64) as i32;
    if methylated || input.is_some() {
        thresh = -thresh;
    }
    let mut test: Vec<Window> = Vec::new();
    let mut values: Vec<f64> = Vec::new();
    let mut index = 0usize;
    let mut index_input = 0usize;
    for i in 0..n_max {
        let start = i as i32 * step;
        let end = start + peak_size;
        let mut tp = Window {
            start,
            end,
            gstart: end,
            gend: start,
            ..Default::default()
        };
        if let Some(inp) = input {
            while index_input < inp.len() && inp[index_input].p < start {
                index_input += 1;
            }
        }
        let mut cur_input = index_input;
        values.clear();
        let mut j = index;
        while j < tags.len() {
            let t = &tags[j];
            if t.p < start {
                if j == index {
                    index += 1;
                }
                j += 1;
                continue;
            }
            if t.p >= end {
                break;
            }
            if let Some(inp) = input {
                let mut good = false;
                let mut k = cur_input;
                while k < inp.len() {
                    if inp[k].p < t.p {
                        if k == cur_input {
                            cur_input += 1;
                        }
                        k += 1;
                        continue;
                    } else if t.p < inp[k].p {
                        break;
                    } else if t.d == inp[k].d {
                        good = true;
                        cur_input = k;
                        break;
                    }
                    k += 1;
                }
                if !good {
                    j += 1;
                    continue;
                }
            }
            tp.num_c += 1;
            tp.avg += t.v as f64;
            let mut score = t.v as f64;
            if methylated {
                score = -score;
            }
            values.push(t.v as f64);
            if let Some(inp) = input {
                tp.avg_input += inp[cur_input].v as f64;
                score = (t.v - inp[cur_input].v) as f64;
                if methylated {
                    score = -score;
                }
            }
            if score < thresh {
                if t.p < tp.gstart {
                    tp.gstart = t.p;
                }
                if t.p > tp.gend {
                    tp.gend = t.p;
                }
            }
            j += 1;
        }
        if tp.num_c > 0 {
            tp.avg /= tp.num_c as f64;
            tp.avg_input /= tp.num_c as f64;
        }
        tp.score = tp.avg - tp.avg_input;
        if tp.num_c >= min_c {
            for v in &values {
                tp.std += 2.0 * (tp.avg - v) * (tp.avg - v);
            }
            tp.std = (tp.std / tp.num_c as f64).sqrt();
            tp.score = match (methylated, input.is_some()) {
                (false, false) => tp.avg,
                (false, true) => tp.avg - tp.avg_input,
                (true, false) => -tp.avg,
                (true, true) => tp.avg_input - tp.avg,
            };
            test.push(tp);
        }
    }
    // progress line, as HOMER prints it
    {
        let mut sorted: Vec<&Window> = test.iter().collect();
        sorted.sort_by(|a, b| {
            a.score
                .partial_cmp(&b.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let n = sorted.len();
        let (mid4, mid6) = ((n as f64 * 0.4) as usize, (n as f64 * 0.6) as usize);
        let median = if n > 0 { sorted[n / 2].score } else { 0.0 };
        let mut avg_std: f64 = sorted[mid4..mid6].iter().map(|w| w.std).sum();
        if mid6 > mid4 {
            avg_std /= (mid6 - mid4) as f64;
        }
        eprint!(
            "\t\t{}\tmedian={:.6}\t+/- {:.6} (avg & stdev of median quintile)",
            chr, median, avg_std
        );
    }
    let (mut last_start, mut last_end, mut glast_start, mut glast_end) = (-1, -1, -1, -1);
    let mut last_n = 0;
    let mut last_score = 0.0f64;
    let mut bad_peak = true;
    let mut emit = |ls: &mut i32, le: &mut i32, gs: &mut i32, ge: &mut i32, score: f64, n: i32| {
        if *ls < 0 {
            *ls = 0;
        }
        if *gs < 0 {
            *gs = 0;
        }
        if *le > last_p {
            *le = last_p;
        }
        if *ge > last_p {
            *ge = last_p;
        }
        let mut stat = score / n as f64;
        if methylated {
            stat = -stat;
        }
        out.push(McRegion {
            start: *gs,
            end: *ge,
            stat,
            n,
        });
    };
    for w in &test {
        if w.score < thresh {
            if last_n > 0 && (last_end + 1 > w.start || !bad_peak) {
                last_end = w.end;
                glast_end = w.gend;
                last_n += 1;
                last_score += w.score;
            } else {
                if last_n > 0 {
                    emit(
                        &mut last_start,
                        &mut last_end,
                        &mut glast_start,
                        &mut glast_end,
                        last_score,
                        last_n,
                    );
                }
                last_n = 1;
                last_start = w.start;
                last_end = w.end;
                glast_start = w.gstart;
                glast_end = w.gend;
                last_score = w.score;
                bad_peak = false;
            }
        } else {
            bad_peak = true;
        }
    }
    if last_n != -1 && last_start != -1 {
        emit(
            &mut last_start,
            &mut last_end,
            &mut glast_start,
            &mut glast_end,
            last_score,
            last_n,
        );
    }
    eprintln!("\t{} regions", out.len());
    out
}
