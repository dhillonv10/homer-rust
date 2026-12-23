//! Peak / BED file parsing (the equivalent of bed2pos.pl -check,
//! cleanUpPeakFile.pl and resizePosFile.pl).

use std::collections::HashMap;
use std::io;

#[derive(Clone, Debug)]
pub struct Peak {
    pub name: String,
    pub chr: String,
    /// 1-based inclusive coordinates, as in HOMER peak files.
    pub start: i64,
    pub end: i64,
    pub minus: bool,
}

fn all_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// Parse a HOMER peak file or BED file (auto-detected per line).
pub fn read_peaks(path: &str, prefix: &str) -> io::Result<Vec<Peak>> {
    let bytes = std::fs::read(path)?;
    let text = String::from_utf8_lossy(&bytes);
    let mut peaks = Vec::new();
    let mut id = 1u64;
    for raw in text.lines() {
        let line = raw.replace('\r', "");
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 {
            continue;
        }
        let first = f[0].trim_start();
        if first.starts_with("browser") || first.starts_with("track") || first.starts_with('#') {
            continue;
        }
        let is_pos = f.len() > 4
            && all_digits(f[2])
            && all_digits(f[3])
            && matches!(f[4], "0" | "1" | "+" | "-" | ".");
        if is_pos {
            peaks.push(Peak {
                name: f[0].to_string(),
                chr: f[1].to_string(),
                start: f[2].parse().unwrap_or(0),
                end: f[3].parse().unwrap_or(0),
                minus: f[4] == "-" || f[4] == "1",
            });
            continue;
        }
        if !(all_digits(f[1]) && all_digits(f[2])) {
            continue;
        }
        let mut name = id.to_string();
        let mut minus = false;
        if f.len() > 3 {
            match f[3] {
                "-" => minus = true,
                "+" | "." => {}
                other => name = other.to_string(),
            }
        } else {
            id += 1;
        }
        if f.len() > 5 {
            match f[5] {
                "-" => minus = true,
                "+" | "." => minus = false,
                _ => {}
            }
        }
        peaks.push(Peak {
            name,
            chr: f[0].to_string(),
            start: f[1].parse::<i64>().unwrap_or(0) + 1,
            end: f[2].parse().unwrap_or(0),
            minus,
        });
    }
    // Make IDs unique the way cleanUpPeakFile.pl does.
    let mut seen: HashMap<String, u32> = HashMap::new();
    let mut dups = 0;
    for p in peaks.iter_mut() {
        let id = format!("{}{}", prefix, p.name);
        let count = seen.entry(id.clone()).or_insert(0);
        p.name = if *count > 0 {
            dups += 1;
            format!("{}-Dup{}", id, count)
        } else {
            id
        };
        *count += 1;
    }
    if dups > 0 {
        eprintln!(
            "\t{} duplicate peak IDs out of {} total peaks",
            dups,
            peaks.len()
        );
    }
    Ok(peaks)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Size {
    Given,
    Fixed(i64),
    /// Explicit offsets relative to the peak center (e.g. -size -100,50).
    Range(i64, i64),
}

/// Resize peaks around their centers (resizePosFile.pl semantics).
pub fn resize(peaks: &mut [Peak], size: Size) {
    for p in peaks.iter_mut() {
        let center = (p.start + p.end) as f64 / 2.0;
        match size {
            Size::Given => {}
            Size::Fixed(n) => {
                let half = n as f64 / 2.0;
                p.start = (center - half).floor() as i64;
                p.end = (center + half).floor() as i64;
            }
            Size::Range(a, b) => {
                // HOMER shifts the center by (a+b)/2 in the peak's direction
                // and uses a total size of b-a.
                let mv = ((a + b) as f64 / 2.0).floor();
                let n = (b - a) as f64;
                let c = if p.minus { center - mv } else { center + mv };
                p.start = (c - n / 2.0).floor() as i64;
                p.end = (c + n / 2.0).floor() as i64;
            }
        }
    }
}
