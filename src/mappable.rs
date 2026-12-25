//! `getMappableRegions` (getMappableRegions.cpp): the k-mers of a genome
//! that occur exactly once over both strands, as "file<TAB>position<TAB>
//! strand" lines (input for `homerTools special uniqmap`).
//!
//! HOMER loads `<# seq at a time>` k-mers into a hash table, then scans all
//! files again counting matches, printing the unique ones in hash-table
//! order, and repeats until the genome is covered. homer-rs follows the
//! same rounds, line granularity and table order, so the output is the
//! same; each file's sequence is read once and kept in memory.

use crate::homertools::{CFile, homer_hash, read_data};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Write;

const MAXLINE: usize = 100000;
const MAXIMUM_ALLOWED: u32 = 1;

/// Hash of a k-mer key: HOMER's hash, mixed so the table spreads well.
#[derive(Default)]
struct KHasher(u64);

impl Hasher for KHasher {
    fn write(&mut self, bytes: &[u8]) {
        let h = homer_hash(bytes) as u64;
        self.0 = (self.0 ^ h).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
    fn write_usize(&mut self, n: usize) {
        self.0 = (self.0 ^ n as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
    }
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }
}

struct Oligo {
    seq: u32,
    file: u16,
    p: u32,
    d: u8,
    v: u32,
}

/// One input file as getMappableRegions reads it.
struct SeqFile {
    /// sequence lines, upper-cased (acgtn only), concatenated
    fwd: Vec<u8>,
    /// reverse complement of `fwd`
    rc: Vec<u8>,
    /// cumulative length after each sequence line
    line_ends: Vec<usize>,
    /// the last line read sets EOF itself (no trailing newline)
    eof_on_last: bool,
}

fn load(path: &str) -> Option<SeqFile> {
    let data = read_data(path)?;
    let mut f = CFile::new(&data);
    let mut fwd = Vec::new();
    let mut line_ends = Vec::new();
    let mut eof_on_last = false;
    while let Some(raw) = f.fgets(MAXLINE) {
        let mut l = raw;
        // fgets sets EOF while reading a last line that has no newline
        let hit_eof = l.last() != Some(&b'\n') && f.pos >= data.len();
        if l.last() == Some(&b'\n') {
            l = &l[..l.len() - 1];
        }
        if let Some(z) = memchr::memchr(0, l) {
            l = &l[..z];
        }
        if l.first() == Some(&b'>') {
            continue;
        }
        fwd.extend(l.iter().map(|&c| match c {
            b'a' => b'A',
            b'c' => b'C',
            b'g' => b'G',
            b't' => b'T',
            b'n' => b'N',
            c => c,
        }));
        line_ends.push(fwd.len());
        eof_on_last = hit_eof;
    }
    let rc: Vec<u8> = fwd
        .iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            c => c,
        })
        .collect();
    Some(SeqFile {
        fwd,
        rc,
        line_ends,
        eof_on_last,
    })
}

type Table<'a> = HashMap<&'a [u8], Oligo, BuildHasherDefault<KHasher>>;

pub fn get_mappable_regions_cmd(args: &[String]) {
    if args.len() < 3 {
        eprint!(
            "\n\tUsage: getMappableRegions <# seq at a time|100000000> <fragment length> <FASTA file1> [FASTA file2...]\n\
             \n\tWill return tag file of uniquely mappable positions to STDOUT\n\
             \n\tThis program can take a long time to finish, and uses a bunch of memory.\n\
             \tIt works (naively) by loading # sequences at a time into a hashtable, then\n\
             \tscreening the rest of the genome for matches (both strands).  But it works :)\n\
             \tFor Homer to use the output, use \"homerTools special uniqmap\".\n\n"
        );
        return;
    }
    let check_size = crate::tags::scan_int(&args[0]).unwrap_or(0) as i32;
    let k = crate::tags::scan_int(&args[1]).unwrap_or(0) as i32;
    // argv[3..] are the files (fileIndex counts from 3, as HOMER's argv)
    let names: Vec<&str> = args[2..].iter().map(|s| s.as_str()).collect();
    let files: Vec<Option<SeqFile>> = names.iter().map(|n| load(n)).collect();
    let table_size = check_size.wrapping_mul(2) as u32;
    if table_size == 0 || k < 1 {
        eprintln!("!!! getMappableRegions needs a positive # of sequences and fragment length !!!");
        std::process::exit(1);
    }
    let so = std::io::stdout();
    let mut out = std::io::BufWriter::with_capacity(1 << 20, so.lock());
    let mut cur_file = 0usize;
    let mut cur_position = 0i64;
    let mut finished = false;
    loop {
        let mut table: Table = HashMap::default();
        let mut seq = 0u32;
        eprintln!("\tReading Sequences to the HASHTABLE");
        let mut total = 0i64;
        let mut fi = cur_file;
        while fi < files.len() {
            let r = scan(
                &files,
                &names,
                fi,
                &mut cur_position,
                &mut total,
                check_size as i64,
                k as usize,
                Some((&mut table, &mut seq)),
            );
            if r.eof {
                cur_position = 0;
                if fi == files.len() - 1 {
                    finished = true;
                }
            }
            if r.broke {
                break;
            }
            fi += 1;
        }
        cur_file = fi;
        if cur_file >= files.len() && !finished {
            // HOMER loops forever when the last file cannot be read
            finished = true;
        }
        eprintln!("\tTotal of {} oligos read", total);

        eprintln!("\tChecking for Redundant Sequences");
        let mut ctotal = 0i64;
        for ci in 0..files.len() {
            let mut cpos = 0i64;
            check(
                &files,
                &names,
                ci,
                &mut cpos,
                &mut ctotal,
                k as usize,
                &mut table,
            );
        }
        eprintln!("\tTotal of {} oligos checked", ctotal);

        // reportUniqueSequences: hash-table order
        let mut keep: Vec<(u32, u32, &Oligo)> = table
            .iter()
            .filter(|(_, o)| o.v <= MAXIMUM_ALLOWED)
            .map(|(key, o)| (homer_hash(key) % table_size, o.seq, o))
            .collect();
        keep.sort_unstable_by_key(|&(b, s, _)| (b, s));
        for (_, _, o) in keep {
            let _ = writeln!(out, "{}\t{}\t{}", names[o.file as usize], o.p as i32, o.d);
        }
        if finished {
            break;
        }
    }
    let _ = out.flush();
}

struct ScanResult {
    broke: bool,
    eof: bool,
}

/// readSeq in READ_SEQ mode over one file.
#[allow(clippy::too_many_arguments)]
fn scan<'a>(
    files: &'a [Option<SeqFile>],
    names: &[&str],
    fi: usize,
    cur_position: &mut i64,
    total: &mut i64,
    check_size: i64,
    k: usize,
    mut table: Option<(&mut Table<'a>, &mut u32)>,
) -> ScanResult {
    eprintln!(
        "\tLooking through sequences from {} starting at {}",
        names[fi], *cur_position
    );
    let Some(sf) = files[fi].as_ref() else {
        eprintln!(
            "\t!!Could not open file for {} (.fa or .fa.masked)",
            names[fi]
        );
        return ScanResult {
            broke: false,
            eof: false,
        };
    };
    let len = sf.fwd.len();
    let ki = k as i64;
    let mut cur_pos = 0i64;
    let report = 10_000_000usize;
    let mut last_reported = 0usize;
    for (li, &total_len) in sf.line_ends.iter().enumerate() {
        if total_len > last_reported + report {
            last_reported += report;
            eprintln!("\t\t{}", last_reported);
        }
        let tl = total_len as i64;
        while cur_pos + ki < tl {
            if *cur_position > cur_pos {
                cur_pos = (*cur_position).min(tl - ki);
                continue;
            }
            let p = cur_pos as usize;
            if let Some((t, seq)) = table.as_mut() {
                let fk = &sf.fwd[p..p + k];
                t.entry(fk).or_insert_with(|| {
                    **seq += 1;
                    Oligo {
                        seq: **seq,
                        file: fi as u16,
                        p: (cur_pos + 1) as u32,
                        d: 0,
                        v: 0,
                    }
                });
                // HOMER's reverse-strand oligo is the reverse complement of
                // the k-mer one base further on
                let rs = len - (p + 1 + k);
                let rk = &sf.rc[rs..rs + k];
                t.entry(rk).or_insert_with(|| {
                    **seq += 1;
                    Oligo {
                        seq: **seq,
                        file: fi as u16,
                        p: (cur_pos + ki + 1) as u32,
                        d: 1,
                        v: 0,
                    }
                });
            }
            *total += 2;
            cur_pos += 1;
        }
        if *cur_position < cur_pos {
            *cur_position = cur_pos;
        }
        if *total > check_size {
            let last = li + 1 == sf.line_ends.len();
            return ScanResult {
                broke: true,
                eof: last && sf.eof_on_last,
            };
        }
    }
    ScanResult {
        broke: false,
        eof: true,
    }
}

/// readSeq in CHECK_SEQ mode over one file.
fn check(
    files: &[Option<SeqFile>],
    names: &[&str],
    fi: usize,
    cur_position: &mut i64,
    total: &mut i64,
    k: usize,
    table: &mut Table,
) {
    eprintln!(
        "\tLooking through sequences from {} starting at {}",
        names[fi], *cur_position
    );
    let Some(sf) = files[fi].as_ref() else {
        eprintln!(
            "\t!!Could not open file for {} (.fa or .fa.masked)",
            names[fi]
        );
        return;
    };
    let len = sf.fwd.len();
    let n_pos = sf.line_ends.last().copied().unwrap_or(0);
    // every position whose k-mer (and the next base) lies inside the file
    if n_pos > k {
        if !table.is_empty() {
            for p in 0..n_pos - k {
                if let Some(o) = table.get_mut(&sf.fwd[p..p + k]) {
                    o.v += 1;
                }
                let rs = len - (p + 1 + k);
                if let Some(o) = table.get_mut(&sf.rc[rs..rs + k]) {
                    o.v += 1;
                }
            }
        }
        *total += 2 * (n_pos - k) as i64;
    }
    *cur_position = 0;
}
