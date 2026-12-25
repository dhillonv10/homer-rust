//! bigWig writer: a port of UCSC's bedGraphToBigWig (kent src: bedGraphToBigWig.c,
//! bbiWrite.c, cirTree.c, bPlusTree.c), which HOMER's `makeUCSCfile -bigWig`
//! and makeBigWig.pl call as an external program. Uncompressed output (`-unc`)
//! is byte-identical to UCSC's; compressed blocks use a different zlib
//! encoder, so those files hold the same data in different bytes.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};

const BIGWIG_SIG: u32 = 0x888F_FC26;
const CIRTREE_SIG: u32 = 0x2468_ACE0;
const BPT_SIG: u32 = 0x78CA_8C91;
const BBI_VERSION: u16 = 4;
const MAX_ZOOM: usize = 10;
const RES_INCREMENT: u32 = 4;
const SUMMARY_ON_DISK: u64 = 32;

struct Out {
    b: Vec<u8>,
}

impl Out {
    fn pos(&self) -> u64 {
        self.b.len() as u64
    }
    fn u8(&mut self, v: u8) {
        self.b.push(v);
    }
    fn u16(&mut self, v: u16) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn u32(&mut self, v: u32) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn u64(&mut self, v: u64) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn f64(&mut self, v: f64) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn zeros(&mut self, n: usize) {
        self.b.resize(self.b.len() + n, 0);
    }
    fn block(&mut self, data: &[u8], compress: bool) {
        if compress {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::new(6));
            e.write_all(data).unwrap();
            self.b.extend_from_slice(&e.finish().unwrap());
        } else {
            self.b.extend_from_slice(data);
        }
    }
}

#[derive(Clone, Copy)]
struct Range {
    chrom: u32,
    start: u32,
    end: u32,
}

#[derive(Clone, Copy)]
struct Bounds {
    offset: u64,
    range: Range,
}

/// struct bbiSummary: values are kept as floats, as UCSC does.
#[derive(Clone, Copy)]
struct Summary {
    chrom: u32,
    start: u32,
    end: u32,
    valid: u32,
    min: f32,
    max: f32,
    sum: f32,
    sumsq: f32,
    offset: u64,
}

struct Item {
    chrom: u32,
    start: u32,
    end: u32,
    val: f32,
}

struct Usage {
    name: String,
    id: u32,
    size: u32,
    items: u32,
}

/// rTree node of cirTree.c
struct RTree {
    children: Vec<RTree>,
    sc: u32,
    sb: u32,
    ec: u32,
    eb: u32,
    sfo: u64,
    efo: u64,
}

fn expand(p: &mut RTree, sc: u32, sb: u32, ec: u32, eb: u32) {
    if sc < p.sc {
        p.sc = sc;
        p.sb = sb;
    } else if sc == p.sc && sb < p.sb {
        p.sb = sb;
    }
    if ec > p.ec {
        p.ec = ec;
        p.eb = eb;
    } else if ec == p.ec && eb > p.eb {
        p.eb = eb;
    }
}

fn rtree_from_array(
    block_size: u32,
    items: &[Bounds],
    end_file_offset: u64,
) -> Option<(RTree, usize)> {
    if items.is_empty() {
        return None;
    }
    let mut list: Vec<RTree> = Vec::new();
    let mut next_offset = items[0].offset;
    let mut i = 0usize;
    while i < items.len() {
        let k = items[i].range;
        let mut el = RTree {
            children: Vec::new(),
            sc: k.chrom,
            ec: k.chrom,
            sb: k.start,
            eb: k.end,
            sfo: next_offset,
            efo: 0,
        };
        let mut one = 1usize;
        let mut j = i + 1;
        while j < items.len() {
            next_offset = items[j].offset;
            if next_offset != el.sfo {
                break;
            }
            one += 1;
            j += 1;
        }
        if j == items.len() {
            next_offset = end_file_offset;
        }
        el.efo = next_offset;
        for item in &items[i + 1..i + one] {
            let k = item.range;
            expand(&mut el, k.chrom, k.start, k.chrom, k.end);
        }
        list.push(el);
        i += one;
    }
    let mut level_count = 1usize;
    let mut tree = list;
    while tree.len() > 1 || level_count < 2 {
        let mut parents: Vec<RTree> = Vec::new();
        let mut slots_used = block_size;
        for el in tree {
            if slots_used >= block_size {
                slots_used = 1;
                parents.push(RTree {
                    children: Vec::new(),
                    sc: el.sc,
                    sb: el.sb,
                    ec: el.ec,
                    eb: el.eb,
                    sfo: el.sfo,
                    efo: el.efo,
                });
            } else {
                slots_used += 1;
                let p = parents.last_mut().unwrap();
                expand(p, el.sc, el.sb, el.ec, el.eb);
            }
            parents.last_mut().unwrap().children.push(el);
        }
        tree = parents;
        level_count += 1;
    }
    Some((tree.pop().unwrap(), level_count))
}

fn level_sizes(nodes: &[RTree], sizes: &mut [u64], level: usize, max_level: usize) {
    for n in nodes {
        sizes[level] += 1;
        if level < max_level {
            level_sizes(&n.children, sizes, level + 1, max_level);
        }
    }
}

const INDEX_SLOT: usize = 24;
const LEAF_SLOT: usize = 32;

fn write_index_level(
    o: &mut Out,
    block_size: u32,
    child_node_size: u64,
    t: &RTree,
    cur: usize,
    dest: usize,
    mut offset: u64,
) -> u64 {
    if cur == dest {
        o.u8(0);
        o.u8(0);
        o.u16(t.children.len() as u16);
        for el in &t.children {
            o.u32(el.sc);
            o.u32(el.sb);
            o.u32(el.ec);
            o.u32(el.eb);
            o.u64(offset);
            offset += child_node_size;
        }
        for _ in t.children.len()..block_size as usize {
            o.zeros(INDEX_SLOT);
        }
    } else {
        for el in &t.children {
            offset = write_index_level(o, block_size, child_node_size, el, cur + 1, dest, offset);
        }
    }
    offset
}

fn write_leaves(o: &mut Out, pad: u32, t: &RTree, cur: usize, leaf: usize) {
    if cur == leaf {
        o.u8(1);
        o.u8(0);
        o.u16(t.children.len() as u16);
        for el in &t.children {
            o.u32(el.sc);
            o.u32(el.sb);
            o.u32(el.ec);
            o.u32(el.eb);
            o.u64(el.sfo);
            o.u64(el.efo - el.sfo);
        }
        // cirTree.c pads leaves with index-sized (24 byte) slots
        for _ in t.children.len()..pad as usize {
            o.zeros(INDEX_SLOT);
        }
    } else {
        for el in &t.children {
            write_leaves(o, pad, el, cur + 1, leaf);
        }
    }
}

/// cirTreeFileBulkIndexToOpenFile
fn cir_tree(
    o: &mut Out,
    items: &[Bounds],
    block_size: u32,
    items_per_slot: u32,
    end_file_offset: u64,
) {
    let tree = rtree_from_array(block_size, items, end_file_offset);
    o.u32(CIRTREE_SIG);
    o.u32(block_size);
    o.u64(items.len() as u64);
    match &tree {
        Some((t, _)) => {
            o.u32(t.sc);
            o.u32(t.sb);
            o.u32(t.ec);
            o.u32(t.eb);
        }
        None => o.zeros(16),
    }
    o.u64(end_file_offset);
    o.u32(items_per_slot);
    o.u32(0);
    if let Some((t, level_count)) = tree {
        let mut sizes = vec![0u64; level_count];
        level_sizes(std::slice::from_ref(&t), &mut sizes, 0, level_count - 1);
        let mut offsets = vec![0u64; level_count];
        let mut off = o.pos();
        let inode = 4 + INDEX_SLOT as u64 * block_size as u64;
        let lnode = 4 + LEAF_SLOT as u64 * block_size as u64;
        for i in 0..level_count {
            offsets[i] = off;
            off += sizes[i] * inode;
        }
        let final_level = level_count as i64 - 3;
        let mut i = 0i64;
        while i <= final_level {
            let child = if i == final_level { lnode } else { inode };
            write_index_level(
                o,
                block_size,
                child,
                &t,
                0,
                i as usize,
                offsets[i as usize + 1],
            );
            i += 1;
        }
        write_leaves(o, block_size, &t, 0, level_count - 2);
    }
}

/// bptFileBulkIndexToOpenFile for the chromosome names
fn bpt_chroms(o: &mut Out, chroms: &[(String, u32, u32)], block_size: u32) {
    let key_size = chroms.iter().map(|c| c.0.len()).max().unwrap_or(0);
    let val_size = 8usize;
    let n = chroms.len();
    o.u32(BPT_SIG);
    o.u32(block_size);
    o.u32(key_size as u32);
    o.u32(val_size as u32);
    o.u64(n as u64);
    o.u32(0);
    o.u32(0);
    let key = |o: &mut Out, s: &str| {
        o.b.extend_from_slice(s.as_bytes());
        o.zeros(key_size - s.len());
    };
    let mut levels = 1;
    let mut c = n;
    while c > block_size as usize {
        c = c.div_ceil(block_size as usize);
        levels += 1;
    }
    let mut index_offset = o.pos();
    for level in (1..levels).rev() {
        let slot_per = (block_size as usize).pow(level as u32);
        let node_per = slot_per * block_size as usize;
        let node_count = n.div_ceil(node_per);
        let index_block = 4 + block_size as u64 * (key_size as u64 + 8);
        let leaf_block = 4 + block_size as u64 * (key_size + val_size) as u64;
        let next_block = if level == 1 { leaf_block } else { index_block };
        let end_level = index_offset + node_count as u64 * index_block;
        let mut next_child = end_level;
        let mut i = 0;
        while i < n {
            let count = (n - i).div_ceil(slot_per).min(block_size as usize);
            o.u8(0);
            o.u8(0);
            o.u16(count as u16);
            let end = (i + node_per).min(n);
            let mut j = i;
            while j < end {
                key(o, &chroms[j].0);
                o.u64(next_child);
                next_child += next_block;
                j += slot_per;
            }
            for _ in count..block_size as usize {
                o.zeros(key_size + 8);
            }
            i += node_per;
        }
        index_offset = o.pos();
    }
    let mut i = 0;
    while i < n {
        let count = (n - i).min(block_size as usize);
        o.u8(1);
        o.u8(0);
        o.u16(count as u16);
        for c in &chroms[i..i + count] {
            key(o, &c.0);
            o.u32(c.1);
            o.u32(c.2);
        }
        for _ in count..block_size as usize {
            o.zeros(key_size + val_size);
        }
        i += count;
    }
}

fn summary_bytes(s: &Summary, buf: &mut Vec<u8>) {
    for v in [s.chrom, s.start, s.end, s.valid] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    for v in [s.min, s.max, s.sum, s.sumsq] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
}

/// bbiWriteSummaryAndIndex
fn write_summary_and_index(
    o: &mut Out,
    list: &mut [Summary],
    block_size: u32,
    items_per_slot: u32,
    compress: bool,
) -> u64 {
    o.u32(list.len() as u32);
    if compress {
        let mut k = 0;
        while k < list.len() {
            let n = (list.len() - k).min(items_per_slot as usize);
            let pos = o.pos();
            let mut buf = Vec::with_capacity(n * 32);
            for s in list[k..k + n].iter_mut() {
                summary_bytes(s, &mut buf);
                s.offset = pos;
            }
            o.block(&buf, true);
            k += n;
        }
    } else {
        for s in list.iter_mut() {
            s.offset = o.pos();
            let mut buf = Vec::with_capacity(32);
            summary_bytes(s, &mut buf);
            o.b.extend_from_slice(&buf);
        }
    }
    let index_offset = o.pos();
    let bounds: Vec<Bounds> = list
        .iter()
        .map(|s| Bounds {
            offset: s.offset,
            range: Range {
                chrom: s.chrom,
                start: s.start,
                end: s.end,
            },
        })
        .collect();
    cir_tree(o, &bounds, block_size, items_per_slot, index_offset);
    index_offset
}

fn simple_reduce(list: &[Summary], reduction: u32) -> Vec<Summary> {
    let mut out: Vec<Summary> = Vec::new();
    for s in list {
        match out.last_mut() {
            Some(n)
                if n.chrom == s.chrom && (s.end as u64) <= n.start as u64 + reduction as u64 =>
            {
                n.end = s.end;
                n.valid = n.valid.wrapping_add(s.valid);
                if n.min > s.min {
                    n.min = s.min;
                }
                if n.max < s.max {
                    n.max = s.max;
                }
                n.sum += s.sum;
                n.sumsq += s.sumsq;
            }
            _ => out.push(*s),
        }
    }
    out
}

#[derive(Clone, Copy, Default)]
pub struct WriteOpts {
    pub block_size: u32,
    pub items_per_slot: u32,
    pub compress: bool,
}

impl WriteOpts {
    pub fn defaults() -> WriteOpts {
        WriteOpts {
            block_size: 256,
            items_per_slot: 1024,
            compress: true,
        }
    }
}

/// Where the bedGraph is read from: UCSC's tool reads its file three times
/// (chromosome usage, data sections, zoom levels) and keeps no rows in memory.
pub enum Source<'a> {
    File(&'a str),
    Bytes(&'a [u8]),
}

impl Source<'_> {
    fn open(&self) -> Result<Box<dyn BufRead + '_>, String> {
        match self {
            Source::File(p) => {
                let f =
                    std::fs::File::open(p).map_err(|e| format!("Couldn't open {}: {}", p, e))?;
                Ok(Box::new(io::BufReader::with_capacity(1 << 20, f)))
            }
            Source::Bytes(b) => Ok(Box::new(*b)),
        }
    }
}

struct Row<'a> {
    chrom: &'a [u8],
    start: u32,
    end: u32,
    val: f32,
}

/// kent's lineFileChopNext: lines that are blank or start with '#' are
/// skipped, as are leading track and browser lines; words are split on white space.
fn scan_bedgraph(src: &Source, f: &mut dyn FnMut(Row) -> Result<(), String>) -> Result<(), String> {
    let mut r = src.open()?;
    let mut line: Vec<u8> = Vec::new();
    let mut ln = 0usize;
    let mut initial = true;
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line).map_err(|e| e.to_string())? == 0 {
            break;
        }
        ln += 1;
        let mut w = line
            .split(|b| b.is_ascii_whitespace())
            .filter(|x| !x.is_empty());
        let Some(chrom) = w.next() else { continue };
        if chrom[0] == b'#' {
            continue;
        }
        if initial && (chrom.starts_with(b"track") || chrom.starts_with(b"browser")) {
            continue;
        }
        initial = false;
        let (Some(a), Some(b), Some(v)) = (w.next(), w.next(), w.next()) else {
            return Err(format!("Expecting 4 words line {} of bedGraph", ln));
        };
        let num = |x: &[u8]| -> Result<u32, String> {
            let mut v: u64 = 0;
            let ok = x.len() <= 10
                && x.iter().all(|&c| {
                    v = v * 10 + (c.wrapping_sub(b'0')) as u64;
                    c.is_ascii_digit()
                })
                && v <= u32::MAX as u64;
            ok.then_some(v as u32).ok_or_else(|| {
                    format!(
                        "Expecting number field 2 or 3 line {}, got {}",
                        ln,
                        String::from_utf8_lossy(x)
                    )
                })
        };
        let val: f64 = std::str::from_utf8(v)
            .ok()
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| {
                format!(
                    "Expecting number field 4 line {}, got {}",
                    ln,
                    String::from_utf8_lossy(v)
                )
            })?;
        f(Row {
            chrom,
            start: num(a)?,
            end: num(b)?,
            val: val as f32,
        })?;
    }
    Ok(())
}

fn write_section(o: &mut Out, sec: &[Item], bounds: &mut Vec<Bounds>, compress: bool) -> usize {
    let n = sec.len();
    let chrom = sec[0].chrom;
    bounds.push(Bounds {
        offset: o.pos(),
        range: Range {
            chrom,
            start: sec[0].start,
            end: sec[n - 1].end,
        },
    });
    let mut s: Vec<u8> = Vec::with_capacity(24 + 12 * n);
    s.extend_from_slice(&chrom.to_le_bytes());
    s.extend_from_slice(&sec[0].start.to_le_bytes());
    s.extend_from_slice(&sec[n - 1].end.to_le_bytes());
    s.extend_from_slice(&0u32.to_le_bytes());
    s.extend_from_slice(&0u32.to_le_bytes());
    s.push(1); // bwgTypeBedGraph
    s.push(0);
    s.extend_from_slice(&(n as u16).to_le_bytes());
    for it in sec {
        s.extend_from_slice(&it.start.to_le_bytes());
        s.extend_from_slice(&it.end.to_le_bytes());
        s.extend_from_slice(&it.val.to_le_bytes());
    }
    o.block(&s, compress);
    s.len()
}

pub fn read_chrom_sizes(path: &str) -> Result<HashMap<String, u32>, String> {
    let text =
        std::fs::read_to_string(path).map_err(|e| format!("Couldn't open {}: {}", path, e))?;
    let mut m = HashMap::new();
    for line in text.lines() {
        let t = line.trim_start();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() < 2 {
            return Err(format!("Expecting 2 words in {}: {}", path, line));
        }
        m.insert(
            w[0].to_string(),
            w[1].parse::<u32>()
                .map_err(|_| format!("Bad size in {}: {}", path, line))?,
        );
    }
    Ok(m)
}

/// bedGraphToBigWig; returns the bigWig file's bytes.
pub fn bedgraph_to_bigwig(
    src: &Source,
    sizes: &HashMap<String, u32>,
    opt: WriteOpts,
) -> Result<Vec<u8>, String> {
    // pass 1: bbiChromUsageFromBedFile
    let mut usage: Vec<Usage> = Vec::new();
    let mut total_bases = 0u64;
    let mut n_items = 0u64;
    let mut last_start = -1i64;
    let mut last_end = 0u32;
    scan_bedgraph(src, &mut |r: Row| {
        let (start, end) = (r.start, r.end);
        if start > end {
            return Err(format!("end ({}) before start ({})", end, start));
        }
        total_bases += (end - start) as u64;
        if usage.last().is_none_or(|u| u.name.as_bytes() != r.chrom) {
            let chrom = String::from_utf8_lossy(r.chrom).to_string();
            if usage.iter().any(|u| u.name == chrom) {
                return Err(format!(
                    "Error: All data for each sequence needs to be sorted together. Found sequence named {} not in single block",
                    chrom
                ));
            }
            let size = *sizes
                .get(&chrom)
                .ok_or_else(|| format!("{} is not found in chromosome sizes file", chrom))?;
            usage.push(Usage {
                name: chrom,
                id: usage.len() as u32,
                size,
                items: 0,
            });
            last_start = -1;
        }
        let u = usage.last_mut().unwrap();
        if end > u.size {
            return Err(format!(
                "End coordinate {} bigger than {} size of {}",
                end, u.name, u.size
            ));
        }
        u.items += 1;
        if last_start >= 0 && (start as i64) < last_start {
            return Err("Error - bedGraph not sorted on start".into());
        }
        if last_start >= 0 && last_end > start {
            return Err(format!(
                "Error - overlapping regions in bedGraph at {}:{}",
                u.name, start
            ));
        }
        last_start = start as i64;
        last_end = end;
        n_items += 1;
        Ok(())
    })?;
    if n_items == 0 {
        return Err("bedGraph has no data".into());
    }
    let ave_size = total_bases as f64 / n_items as f64;
    // chromosome ids follow name order (bbiWriteChromInfo)
    let mut order: Vec<usize> = (0..usage.len()).collect();
    order.sort_by(|&a, &b| usage[a].name.as_bytes().cmp(usage[b].name.as_bytes()));
    let mut remap = vec![0u32; usage.len()];
    for (rank, &u) in order.iter().enumerate() {
        remap[u] = rank as u32;
    }
    for u in usage.iter_mut() {
        u.id = remap[u.id as usize];
    }

    let mut o = Out { b: Vec::new() };
    o.zeros(64);
    o.zeros(MAX_ZOOM * 24);
    let total_summary_offset = o.pos();
    o.zeros(40);
    let chrom_tree_offset = o.pos();
    let chroms: Vec<(String, u32, u32)> = order
        .iter()
        .map(|&u| (usage[u].name.clone(), usage[u].id, usage[u].size))
        .collect();
    bpt_chroms(&mut o, &chroms, opt.block_size.min(chroms.len() as u32));

    // bbiCalcResScalesAndSizes
    let mut res_scales = [0u32; MAX_ZOOM];
    let mut res_sizes = [0u32; MAX_ZOOM];
    let mut res_try_count = MAX_ZOOM;
    let mut res = (ave_size as i32).max(10);
    for t in 0..MAX_ZOOM {
        res_scales[t] = res as u32;
        if res > i32::MAX / RES_INCREMENT as i32 {
            res_try_count = t + 1;
            break;
        }
        res *= RES_INCREMENT as i32;
    }

    // writeSections
    let data_offset = o.pos();
    let section_count: u64 = usage
        .iter()
        .map(|u| u.items.div_ceil(opt.items_per_slot) as u64)
        .sum();
    o.u64(section_count);
    let mut bounds: Vec<Bounds> = Vec::with_capacity(section_count as usize);
    let mut max_section_size = 0usize;
    let mut res_ends = [0u32; MAX_ZOOM];
    let ips = opt.items_per_slot as usize;
    let mut sec: Vec<Item> = Vec::with_capacity(ips);
    let mut ui = 0usize; // usage index, in file order
    scan_bedgraph(src, &mut |r: Row| {
        if r.chrom != usage[ui].name.as_bytes() {
            ui += 1;
        }
        let it = Item {
            chrom: usage[ui].id,
            start: r.start,
            end: r.end,
            val: r.val,
        };
        if let Some(first) = sec.first() {
            let new_chrom = first.chrom != it.chrom;
            if new_chrom || sec.len() == ips {
                max_section_size =
                    max_section_size.max(write_section(&mut o, &sec, &mut bounds, opt.compress));
                sec.clear();
            }
            if new_chrom {
                res_ends = [0u32; MAX_ZOOM];
            }
        }
        for t in 0..res_try_count {
            let mut re = res_ends[t];
            if it.start >= re {
                res_sizes[t] += 1;
                re = it.start.wrapping_add(res_scales[t]);
                res_ends[t] = re;
            }
            while it.end > re {
                res_sizes[t] += 1;
                re = re.wrapping_add(res_scales[t]);
                res_ends[t] = re;
            }
        }
        sec.push(it);
        Ok(())
    })?;
    if !sec.is_empty() {
        max_section_size =
            max_section_size.max(write_section(&mut o, &sec, &mut bounds, opt.compress));
    }
    drop(sec);
    let index_offset = o.pos();
    cir_tree(&mut o, &bounds, opt.block_size, 1, index_offset);

    // bbiWriteZoomLevels
    let data_size = index_offset - data_offset;
    let max_reduced = data_size / 2;
    let (mut initial_reduction, mut initial_count) = (0u32, 0u32);
    for t in 0..res_try_count {
        let mut reduced = res_sizes[t] as u64 * SUMMARY_ON_DISK;
        if opt.compress {
            reduced /= 2;
        }
        if reduced <= max_reduced {
            initial_reduction = res_scales[t];
            initial_count = res_sizes[t];
            break;
        }
    }
    if initial_reduction == 0 {
        initial_reduction = res_scales[0];
        initial_count = res_sizes[0];
    }
    let mut zoom_amounts = [0u32; MAX_ZOOM];
    let mut zoom_data = [0u64; MAX_ZOOM];
    let mut zoom_index = [0u64; MAX_ZOOM];

    // bedGraphWriteReducedOnceReturnReducedTwice
    let double_reduction = initial_reduction.wrapping_mul(RES_INCREMENT);
    zoom_data[0] = o.pos();
    o.u32(initial_count);
    let mut total_valid = 0u64;
    let (mut tmin, mut tmax, mut tsum, mut tsumsq) = (0f64, 0f64, 0f64, 0f64);
    let mut twice: Vec<Summary> = Vec::new();
    let mut zbounds: Vec<Bounds> = Vec::with_capacity(initial_count as usize);
    let mut pending: Vec<u8> = Vec::new();
    let mut pending_n = 0u32;
    let mut slot_pos = o.pos();
    let mut emit = |o: &mut Out, s: &Summary, twice: &mut Vec<Summary>| {
        zbounds.push(Bounds {
            offset: slot_pos,
            range: Range {
                chrom: s.chrom,
                start: s.start,
                end: s.end,
            },
        });
        summary_bytes(s, &mut pending);
        pending_n += 1;
        if pending_n >= opt.items_per_slot {
            o.block(&pending, opt.compress);
            pending.clear();
            pending_n = 0;
            slot_pos = o.pos();
        }
        match twice.last_mut() {
            Some(t)
                if t.chrom == s.chrom
                    && (t.start as u64 + double_reduction as u64) >= s.end as u64 =>
            {
                t.end = s.end;
                t.valid = t.valid.wrapping_add(s.valid);
                if s.min < t.min {
                    t.min = s.min;
                }
                if s.max > t.max {
                    t.max = s.max;
                }
                t.sum += s.sum;
                t.sumsq += s.sumsq;
            }
            _ => twice.push(*s),
        }
    };
    let mut sum: Option<Summary> = None;
    let mut ui = 0usize; // index into usage (file order)
    let mut r = 0usize;
    let mut name_ui = 0usize;
    scan_bedgraph(src, &mut |row: Row| {
        if row.chrom != usage[name_ui].name.as_bytes() {
            name_ui += 1;
        }
        let it = Item {
            chrom: usage[name_ui].id,
            start: row.start,
            end: row.end,
            val: row.val,
        };
        let (start0, end, val) = (it.start, it.end, it.val);
        let mut start = start0;
        let mut size = end - start;
        let fsize = size as f32;
        if r == 0 {
            total_valid = size as u64;
            tmin = val as f64;
            tmax = val as f64;
            tsum = (val * fsize) as f64;
            tsumsq = (val * val * fsize) as f64;
        } else {
            total_valid += size as u64;
            if (val as f64) < tmin {
                tmin = val as f64;
            }
            if (val as f64) > tmax {
                tmax = val as f64;
            }
            tsum += (val * fsize) as f64;
            tsumsq += (val * val * fsize) as f64;
        }
        if usage[ui].id != it.chrom {
            ui += 1;
            if let Some(s) = sum.take() {
                emit(&mut o, &s, &mut twice);
            }
        } else if let Some(s) = sum {
            if s.end <= start {
                emit(&mut o, &s, &mut twice);
                sum = None;
            }
        }
        let csize = usage[ui].size;
        let s = sum.get_or_insert_with(|| Summary {
            chrom: it.chrom,
            start,
            end: (start.wrapping_add(initial_reduction)).min(csize),
            valid: 0,
            min: val,
            max: val,
            sum: 0.0,
            sumsq: 0.0,
            offset: 0,
        });
        while end > s.end {
            let overlap = end.min(s.end) as i64 - start.max(s.start) as i64;
            let overlap = overlap.max(0) as u32;
            s.valid = s.valid.wrapping_add(overlap);
            if s.min > val {
                s.min = val;
            }
            if s.max < val {
                s.max = val;
            }
            s.sum += val * overlap as f32;
            s.sumsq += val * val * overlap as f32;
            let done = *s;
            emit(&mut o, &done, &mut twice);
            size -= overlap;
            start = s.end;
            s.start = start;
            s.end = start.wrapping_add(initial_reduction).min(csize);
            s.min = val;
            s.max = val;
            s.sum = 0.0;
            s.sumsq = 0.0;
            s.valid = 0;
        }
        s.valid = s.valid.wrapping_add(size);
        if s.min > val {
            s.min = val;
        }
        if s.max < val {
            s.max = val;
        }
        s.sum += val * size as f32;
        s.sumsq += val * val * size as f32;
        r += 1;
        Ok(())
    })?;
    if let Some(s) = sum.take() {
        emit(&mut o, &s, &mut twice);
    }
    drop(emit);
    if pending_n > 0 {
        o.block(&pending, opt.compress);
    }
    if zbounds.len() != initial_count as usize {
        return Err(format!(
            "internal error: {} zoom summaries, expected {}",
            zbounds.len(),
            initial_count
        ));
    }
    zoom_index[0] = o.pos();
    let zi = zoom_index[0];
    cir_tree(&mut o, &zbounds, opt.block_size, opt.items_per_slot, zi);
    zoom_amounts[0] = initial_reduction;
    let mut zoom_levels = 1usize;
    let mut zoom_count = initial_count as usize;
    let mut reduction = initial_reduction.wrapping_mul(RES_INCREMENT);
    let mut rezoomed = twice;
    while zoom_levels < MAX_ZOOM {
        if rezoomed.len() >= zoom_count {
            break;
        }
        zoom_count = rezoomed.len();
        zoom_data[zoom_levels] = o.pos();
        zoom_index[zoom_levels] = write_summary_and_index(
            &mut o,
            &mut rezoomed,
            opt.block_size,
            opt.items_per_slot,
            opt.compress,
        );
        zoom_amounts[zoom_levels] = reduction;
        zoom_levels += 1;
        reduction = reduction.wrapping_mul(RES_INCREMENT);
        rezoomed = simple_reduce(&rezoomed, reduction);
    }
    let uncompress_buf = if opt.compress {
        (max_section_size as u32).max(opt.items_per_slot * SUMMARY_ON_DISK as u32)
    } else {
        0
    };

    // header
    let mut h = Out { b: Vec::new() };
    h.u32(BIGWIG_SIG);
    h.u16(BBI_VERSION);
    h.u16(zoom_levels as u16);
    h.u64(chrom_tree_offset);
    h.u64(data_offset);
    h.u64(index_offset);
    h.u16(0);
    h.u16(0);
    h.u64(0);
    h.u64(total_summary_offset);
    h.u32(uncompress_buf);
    h.u64(0);
    for i in 0..MAX_ZOOM {
        if i < zoom_levels {
            h.u32(zoom_amounts[i]);
            h.u32(0);
            h.u64(zoom_data[i]);
            h.u64(zoom_index[i]);
        } else {
            h.zeros(24);
        }
    }
    o.b[..h.b.len()].copy_from_slice(&h.b);
    let mut t = Out { b: Vec::new() };
    t.u64(total_valid);
    t.f64(tmin);
    t.f64(tmax);
    t.f64(tsum);
    t.f64(tsumsq);
    let p = total_summary_offset as usize;
    o.b[p..p + 40].copy_from_slice(&t.b);
    o.u32(BIGWIG_SIG);
    Ok(o.b)
}

/// `homer-rs bedGraphToBigWig in.bedGraph chrom.sizes out.bw`, as UCSC's tool.
pub fn bedgraph_to_bigwig_cmd(args: &[String]) {
    let mut opt = WriteOpts::defaults();
    let mut files: Vec<&str> = Vec::new();
    for a in args {
        if let Some(v) = a.strip_prefix("-blockSize=") {
            opt.block_size = v.parse().unwrap_or(256);
        } else if let Some(v) = a.strip_prefix("-itemsPerSlot=") {
            opt.items_per_slot = v.parse().unwrap_or(1024);
        } else if a == "-unc" {
            opt.compress = false;
        } else {
            files.push(a);
        }
    }
    if files.len() != 3 {
        eprintln!(
            "bedGraphToBigWig - Convert a bedGraph file to bigWig format.\n\
usage:\n   homer-rs bedGraphToBigWig in.bedGraph chrom.sizes out.bw\n\
options:\n   -blockSize=N - Number of items to bundle in r-tree.  Default 256\n\
   -itemsPerSlot=N - Number of data points bundled at lowest level. Default 1024\n\
   -unc - If set, do not use compression."
        );
        std::process::exit(255);
    }
    let run = || -> Result<(), String> {
        let sizes = read_chrom_sizes(files[1])?;
        let bw = bedgraph_to_bigwig(&Source::File(files[0]), &sizes, opt)?;
        std::fs::write(files[2], bw).map_err(|e| format!("{}: {}", files[2], e))
    };
    if let Err(e) = run() {
        eprintln!("{}", e);
        std::process::exit(255);
    }
}
