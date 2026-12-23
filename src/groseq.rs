//! `findPeaks -style groseq`: de novo transcripts from nascent-RNA reads
//! (HOMER's ChrTags::findGroSeqTranscripts).

use crate::findpeaks::{Peak, PeakLibrary};
use crate::tags::Tag;
use crate::uniqmap::UniqMap;

pub struct GroParams {
    pub tss_size: i32,
    pub min_body_size: i32,
    pub threshold: f64,
    pub fold_start: f64,
    pub fold_body: f64,
    pub end_fold: f64,
    pub pseudo: f64,
    pub level_method: bool,
    pub frag_length: i32,
}

/// ChrTags::buildProfile with norm 1; one spare element at the end stands
/// in for the position HOMER reads just past its array.
fn build_profile(tags: &[Tag], strand: u8, fraglen: i32) -> (Vec<f32>, usize) {
    let max_position = (tags[tags.len() - 1].p + fraglen + 1000) as usize;
    let mut levels = vec![0f32; max_position + 1];
    for t in tags {
        if strand != 2 && strand != t.d {
            continue;
        }
        let v = (t.v as f64) as f32;
        if t.d == 0 {
            let mut j = t.p as i64;
            while j < t.p as i64 + fraglen as i64 {
                if j >= max_position as i64 {
                    break;
                }
                if j >= 0 {
                    levels[j as usize] += v;
                }
                j += 1;
            }
        } else {
            let mut j = t.p as i64;
            while j > t.p as i64 - fraglen as i64 {
                if j < 1 {
                    break;
                }
                if j < max_position as i64 {
                    levels[j as usize] += v;
                }
                j -= 1;
            }
        }
    }
    (levels, max_position)
}

/// UniqMapChrs::buildUniqMapProfile
fn uniq_profile(umc: &UniqMap, strand: u8, fraglen: i32, max_position: usize) -> Vec<f32> {
    let mut levels = vec![0f32; max_position];
    let mut total = 0f32;
    let array_len = umc.size as usize;
    let bit = |v: &[u8], i: usize| ((v[i / 8] >> (i % 8)) & 1) as i32;
    let fl = fraglen as usize;
    if strand == 2 || strand == 0 {
        total += fraglen as f32;
        let mut current = 0i32;
        for i in 0..max_position.saturating_sub(1) {
            if i >= array_len {
                break;
            }
            current += bit(&umc.p, i);
            if i > fl {
                current -= bit(&umc.p, i - fl);
            }
            if i + 1 < max_position {
                levels[i + 1] += current as f32;
            }
        }
    }
    if strand == 2 || strand == 1 {
        total += fraglen as f32;
        let mut current = 0f32;
        for i in (0..array_len).rev() {
            current += bit(&umc.n, i) as f32;
            if i + fl < array_len {
                current -= bit(&umc.n, i + fl) as f32;
            }
            if i >= max_position {
                continue;
            }
            if i + 1 < max_position {
                levels[i + 1] += current;
            }
        }
    }
    for l in levels.iter_mut().skip(array_len) {
        *l = 0.0;
    }
    for l in levels.iter_mut() {
        *l /= total;
    }
    levels
}

/// UniqMapChrs::adjustProfile
fn adjust_profile(profile: &mut [f32], umc: &[f32], strand: u8, frag: i32, max_position: usize) {
    let min_map_level = 1.0f32 / frag as f32;
    let mut historic_avg = 0f32;
    let mut historic_n = 0f32;
    for i in 1..max_position {
        let index = if strand == 1 { max_position - i - 1 } else { i };
        let maplevel = umc[index];
        if historic_n > 0.5 && (maplevel as f64) < 1.0 - min_map_level as f64 {
            profile[index] += (historic_avg / historic_n) * (1.0 - maplevel);
        }
        if i as i64 <= frag as i64 {
            historic_n += 1.0;
            historic_avg += profile[index];
        } else {
            historic_avg += profile[index];
            if strand == 1 {
                historic_avg -= profile[index + frag as usize];
            } else {
                historic_avg -= profile[index - frag as usize];
            }
        }
        if historic_avg < 0.0 {
            historic_avg = 0.0;
        }
    }
}

/// ChrTags::trimGroSeqTranscript
fn trim(profile: &[f32], t: &mut Peak, strand: u8, p: &GroParams) -> f64 {
    let mut sum = 0f64;
    let mut n = 0f64;
    let at = |i: i32| -> f64 {
        if i >= 0 && (i as usize) < profile.len() {
            profile[i as usize] as f64
        } else {
            0.0
        }
    };
    let mb = p.min_body_size;
    let init;
    if strand == 0 {
        let mut new_end = t.start;
        let mut i = t.start;
        while i < t.end {
            if i >= t.start + mb {
                break;
            }
            sum += at(i);
            if at(i) > 0.0 {
                new_end = i + p.frag_length;
            }
            n += 1.0;
            i += 1;
        }
        if n > 1.0 {
            init = sum / n;
        } else {
            t.end = new_end;
            t.focus_ratio = 0.0;
            return 0.0;
        }
        for i in t.start + mb..t.end {
            sum += at(i);
            sum -= at(i - mb);
            if sum / n > init / p.end_fold && at(i) > 0.0 {
                new_end = i + p.frag_length;
            }
        }
        t.end = new_end;
    } else {
        let mut new_start = t.end;
        let mut i = t.end;
        while i > t.start {
            if i <= t.end - mb {
                break;
            }
            sum += at(i);
            if at(i) > 0.0 {
                new_start = i - p.frag_length;
            }
            n += 1.0;
            i -= 1;
        }
        if n > 1.0 {
            init = sum / n;
        } else {
            t.start = new_start;
            t.focus_ratio = 0.0;
            return 0.0;
        }
        let mut i = t.end - mb;
        while i > t.start {
            sum += at(i);
            sum -= at(i + mb);
            if sum / n > init / p.end_fold && at(i) > 0.0 {
                new_start = i - p.frag_length;
            }
            i -= 1;
        }
        t.start = new_start;
    }
    t.focus_ratio = ((t.end - t.start) as f64) as f32;
    t.v = init as f32;
    init
}

fn new_peak(chr: &str, index: &mut i32, strand: u8, i: i32, v: f64) -> Peak {
    let name = format!("{}-{}-{}", chr, *index, strand);
    *index += 1;
    Peak {
        name,
        chr: chr.to_string(),
        ref_pos: i,
        start: i,
        end: i,
        tag_start: i,
        tag_end: i,
        strand,
        v: v as f32,
        focus_ratio: 0.0,
        data: None,
        uniq_map: 0,
    }
}

/// Transcripts of one chromosome on one strand (0 or 1; 2 = both).
pub fn find_transcripts(
    chr: &str,
    tags: &[Tag],
    umc: Option<&UniqMap>,
    strand: u8,
    p: &GroParams,
) -> PeakLibrary {
    let mut out = PeakLibrary::new(1_000_000);
    if tags.is_empty() {
        return out;
    }
    let initial_frag = p.min_body_size / 2;
    // HOMER takes the length from the second, shorter profile
    let (mut profile, _) = build_profile(tags, strand, initial_frag);
    let (ps, max_position) = build_profile(tags, strand, 1);
    if let Some(u) = umc {
        let up = uniq_profile(u, strand, initial_frag, max_position);
        adjust_profile(&mut profile, &up, strand, initial_frag, max_position);
    }
    let pseudo = p.pseudo;
    let (mut for_sum, mut back_sum, mut for_sum_s, mut back_sum_s) =
        (pseudo, pseudo, pseudo, pseudo);
    let min_level = pseudo;
    let min_level_start = if p.level_method {
        p.threshold * p.frag_length as f64 / p.min_body_size as f64
    } else {
        min_level
    };
    let mp = max_position as i64;
    let mb = p.min_body_size as i64;
    let ts = p.tss_size as i64;
    let pr = |i: i64| profile[i as usize] as f64;
    let prs = |i: i64| ps[i as usize] as f64;
    if strand == 0 {
        for i in 0..mb.min(mp) {
            for_sum += pr(i);
        }
        for i in 0..ts.min(mp) {
            for_sum_s += prs(i);
        }
    } else {
        let mut i = mp - 1;
        while i > mp - 1 - mb && i >= 0 {
            for_sum += pr(i);
            i -= 1;
        }
        let mut i = mp - 1;
        while i > mp - 1 - ts && i >= 0 {
            for_sum_s += prs(i);
            i -= 1;
        }
    }
    let mut trans: Option<Peak> = None;
    let mut index = 1;
    let finish = |mut t: Peak, i: i32, out: &mut PeakLibrary| {
        if strand == 0 {
            t.end = i;
        } else {
            t.start = i;
        }
        let density = trim(&ps, &mut t, strand, p);
        if density * (t.end - t.start) as f64 >= p.threshold {
            out.add(t);
        }
    };
    for x in 1..mp {
        let i = if strand == 1 { mp - x } else { x };
        let mut body_fold = 1.0f64;
        let mut tss_fold = 0.0f64;
        if strand == 0 {
            if i < mp - mb {
                for_sum += pr(i + mb - 1);
                for_sum -= pr(i - 1);
            }
            back_sum += pr(i);
            if i >= mb {
                back_sum -= pr(i - mb);
                if back_sum < pseudo {
                    back_sum = pseudo;
                }
                body_fold = for_sum / back_sum;
            }
            if i < mp - ts {
                for_sum_s += prs(i + ts - 1);
                for_sum_s -= prs(i - 1);
            }
            back_sum_s += prs(i);
            if i >= ts {
                back_sum_s -= prs(i - ts);
                if back_sum_s < pseudo {
                    back_sum_s = pseudo;
                }
                tss_fold = for_sum_s - back_sum_s;
            }
        } else {
            if i > mb {
                for_sum += pr(i - mb + 1);
                for_sum -= pr(i + 1);
            }
            back_sum += pr(i);
            if i <= mp - mb {
                back_sum -= pr(i + mb);
                if back_sum < pseudo {
                    back_sum = pseudo;
                }
                body_fold = for_sum / back_sum;
            }
            if i > ts {
                for_sum_s += prs(i - ts + 1);
                for_sum_s -= prs(i + 1);
            }
            back_sum_s += prs(i);
            if i <= mp - ts {
                back_sum_s -= prs(i + ts);
                if back_sum_s < pseudo {
                    back_sum_s = pseudo;
                }
                tss_fold = for_sum_s - back_sum_s;
            }
        }
        let level = pr(i);
        let ii = i as i32;
        if level > min_level {
            let go = if p.level_method {
                level > min_level_start
            } else {
                body_fold > p.fold_body && tss_fold > p.fold_start
            };
            if go {
                match &mut trans {
                    None => trans = Some(new_peak(chr, &mut index, strand, ii, tss_fold)),
                    Some(t)
                        if (strand == 0 && ii - t.start < p.min_body_size)
                            || (strand == 1 && t.end - ii < p.min_body_size) =>
                    {
                        if tss_fold > t.v as f64 {
                            if strand == 0 {
                                t.start = ii;
                            } else {
                                t.end = ii;
                            }
                            t.v = tss_fold as f32;
                        }
                    }
                    Some(_) if p.level_method => {}
                    Some(_) => {
                        finish(trans.take().unwrap(), ii, &mut out);
                        trans = Some(new_peak(chr, &mut index, strand, ii, tss_fold));
                    }
                }
            }
        } else if let Some(t) = trans.take() {
            finish(t, ii, &mut out);
        }
    }
    out
}
