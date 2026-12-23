//! Random access to a genome FASTA file through a memory map.
//!
//! No preparsing or cache directory is needed: the file is indexed in one
//! pass (or from an existing `.fai`), after which any region is fetched with
//! simple offset arithmetic.

use crate::seq::N;
use memchr::memchr;
use memmap2::Mmap;
use std::collections::HashMap;
use std::fs::File;
use std::io;

pub struct Chrom {
    pub name: String,
    pub len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

pub struct Genome {
    map: Mmap,
    pub chroms: Vec<Chrom>,
    by_name: HashMap<String, usize>,
}

impl Genome {
    pub fn open(path: &str) -> io::Result<Self> {
        let file = File::open(path)?;
        // Safety: the map is read-only; the genome file must not be modified
        // while the program runs.
        let map = unsafe { Mmap::map(&file)? };
        let chroms = match read_fai(path, map.len() as u64) {
            Some(c) => c,
            None => build_index(&map)?,
        };
        if chroms.is_empty() {
            return Err(io::Error::other(format!(
                "no FASTA records found in {}",
                path
            )));
        }
        let by_name = chroms
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.clone(), i))
            .collect();
        Ok(Genome {
            map,
            chroms,
            by_name,
        })
    }

    /// Bases per FASTA line of a chromosome.
    pub fn line_bases(&self, chrom: usize) -> i64 {
        self.chroms[chrom].line_bases.max(1) as i64
    }

    pub fn chrom_index(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied()
    }

    /// Fetch bases [start, end) (0-based) as codes; positions outside the
    /// chromosome are returned as N. With `mask`, lowercase bases become N.
    pub fn fetch(&self, chrom: usize, start: i64, end: i64, mask: bool) -> Vec<u8> {
        let c = &self.chroms[chrom];
        let mut out = Vec::with_capacity((end - start).max(0) as usize);
        let mut p = start;
        while p < end && p < 0 {
            out.push(N);
            p += 1;
        }
        let stop = end.min(c.len as i64);
        while p < stop {
            let pu = p as u64;
            let line = pu / c.line_bases;
            let col = pu % c.line_bases;
            let off = (c.offset + line * c.line_bytes + col) as usize;
            let take = ((c.line_bases - col) as i64).min(stop - p) as usize;
            for &b in &self.map[off..off + take] {
                out.push(match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    b'a' if !mask => 0,
                    b'c' if !mask => 1,
                    b'g' if !mask => 2,
                    b't' if !mask => 3,
                    _ => N,
                });
            }
            p += take as i64;
        }
        while p < end {
            out.push(N);
            p += 1;
        }
        out
    }
}

fn read_fai(fasta: &str, file_len: u64) -> Option<Vec<Chrom>> {
    let fai = format!("{}.fai", fasta);
    let fai_meta = std::fs::metadata(&fai).ok()?;
    let fa_meta = std::fs::metadata(fasta).ok()?;
    if fai_meta.modified().ok()? < fa_meta.modified().ok()? {
        return None;
    }
    let text = std::fs::read_to_string(&fai).ok()?;
    let mut chroms = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            return None;
        }
        let c = Chrom {
            name: f[0].to_string(),
            len: f[1].parse().ok()?,
            offset: f[2].parse().ok()?,
            line_bases: f[3].parse().ok()?,
            line_bytes: f[4].parse().ok()?,
        };
        if c.line_bases == 0 || c.offset > file_len {
            return None;
        }
        chroms.push(c);
    }
    Some(chroms)
}

fn build_index(map: &[u8]) -> io::Result<Vec<Chrom>> {
    let mut chroms = Vec::new();
    let mut pos = 0usize;
    let n = map.len();
    while pos < n {
        if map[pos] != b'>' {
            // skip stray content before the first header
            pos = match memchr(b'\n', &map[pos..]) {
                Some(p) => pos + p + 1,
                None => n,
            };
            continue;
        }
        let header_end = memchr(b'\n', &map[pos..]).map(|p| pos + p).unwrap_or(n);
        let header = &map[pos + 1..header_end];
        let name_end = header.iter().position(|&b| b < 33).unwrap_or(header.len());
        let name = String::from_utf8_lossy(&header[..name_end]).to_string();
        let seq_start = (header_end + 1).min(n);
        // The next record starts at the next '>' at the beginning of a line.
        let mut rec_end = n;
        let mut search = seq_start;
        while let Some(p) = memchr(b'>', &map[search..]) {
            let at = search + p;
            if at == 0 || map[at - 1] == b'\n' {
                rec_end = at;
                break;
            }
            search = at + 1;
        }
        let body = &map[seq_start..rec_end];
        let (line_bases, line_bytes) = match memchr(b'\n', body) {
            Some(p) => {
                let cr = p > 0 && body[p - 1] == b'\r';
                ((p - cr as usize) as u64, (p + 1) as u64)
            }
            None => (body.len() as u64, body.len() as u64 + 1),
        };
        let mut len = 0u64;
        if line_bases > 0 {
            let full = body.len() as u64 / line_bytes;
            let rem = body.len() as u64 % line_bytes;
            let term = line_bytes - line_bases;
            len = full * line_bases + rem.min(line_bases);
            // Verify the layout really is uniform (required for random access).
            let lines_to_check = [1u64, full / 2, full.saturating_sub(1)];
            for &l in &lines_to_check {
                if l == 0 || l > full {
                    continue;
                }
                let e = (l * line_bytes - 1) as usize;
                if body[e] != b'\n' {
                    return Err(io::Error::other(format!(
                        "sequence {} does not use a fixed line width; re-wrap the FASTA (e.g. samtools faidx)",
                        name
                    )));
                }
            }
            if rem > line_bases {
                // trailing "\r" without "\n" on the last line
                len = full * line_bases + line_bases;
            }
            let _ = term;
        }
        chroms.push(Chrom {
            name,
            len,
            offset: seq_start as u64,
            line_bases: line_bases.max(1),
            line_bytes,
        });
        pos = rec_end;
    }
    Ok(chroms)
}
