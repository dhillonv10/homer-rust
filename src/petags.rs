//! Paired-end (Hi-C) tag directories: pairing the reads of two alignment
//! files, the paired tag files, the distance distributions and the Hi-C
//! clean-up options of HOMER's makeTagDirectory.

use crate::genome::Genome;
use crate::tags::{TagLibrary, chr_cmp, through_file};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io::{self, Write};

/// One end of a pair together with where its mate is.
#[derive(Clone, Copy, Debug)]
pub struct PeTag {
    pub p1: i32,
    pub d1: u8,
    pub len1: i32,
    /// index into TagLibrary::pe_names
    pub chr2: u32,
    pub p2: i32,
    pub d2: u8,
    pub len2: i32,
    pub v: f32,
    /// marked for removal (HOMER sets chr1 to NULL)
    dead: bool,
}

/// A read from one of the two files, before pairing.
#[derive(Clone, Debug)]
pub struct PeRead {
    pub name: Box<str>,
    pub p: i32,
    pub d: u8,
    pub v: f32,
    pub len: i32,
}

const RESTRICTION_SITE_DISTRIBUTION_SCALE: i32 = 10;
const RESTRICTION_SITE_MIN_DISTANCE: i32 = 10;

/// Options of the Hi-C clean-up steps.
pub struct HicOpts {
    pub remove_pe_bg: bool,
    pub pe_bg_length: Option<i32>,
    pub restriction_site: Option<String>,
    pub rs_mismatches: i32,
    /// 0 both, 1 none, 2 only one, 3 one, 4 keep all
    pub restriction_mode: i32,
    pub mid_point: bool,
    pub remove_self_ligation: bool,
    pub remove_restriction_ends: bool,
    pub restriction_site_length: Option<i32>,
    pub remove_spikes: Option<(i32, f64)>,
}

/// cmpPETags: position and strand of this end, then the mate's chromosome
/// (plain string order), position and strand.
fn sort_first(tags: &mut [PeTag], names: &[String]) {
    tags.sort_by(|a, b| {
        a.p1.cmp(&b.p1)
            .then((a.d1 as i8).cmp(&(b.d1 as i8)))
            .then_with(|| {
                names[a.chr2 as usize]
                    .as_bytes()
                    .cmp(names[b.chr2 as usize].as_bytes())
            })
            .then(a.p2.cmp(&b.p2))
            .then(a.d2.cmp(&b.d2))
    });
}

/// cmp2ndPETags: by the mate (chromosomes in HOMER's chromosome order).
fn sort_second(tags: &mut [PeTag], names: &[String]) {
    tags.sort_by(|a, b| {
        chr_cmp(&names[a.chr2 as usize], &names[b.chr2 as usize])
            .then(a.p2.cmp(&b.p2))
            .then(a.d2.cmp(&b.d2))
    });
}

fn same_pair(a: &PeTag, b: &PeTag) -> bool {
    a.p1 == b.p1 && a.d1 == b.d1 && a.chr2 == b.chr2 && a.p2 == b.p2 && a.d2 == b.d2
}

impl TagLibrary {
    pub(crate) fn pe_name(&mut self, chr: &str) -> u32 {
        if let Some(&i) = self.pe_name_index.get(chr) {
            return i;
        }
        let i = self.pe_names.len() as u32;
        self.pe_names.push(chr.to_string());
        self.pe_name_index.insert(chr.to_string(), i);
        i
    }

    /// TagLibrary::addAlignedPETag
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_pe_pair(
        &mut self,
        c1: &str,
        p1: i32,
        d1: u8,
        len1: i32,
        c2: &str,
        p2: i32,
        d2: u8,
        len2: i32,
        v: f32,
    ) {
        let ci = self.chr_mut(c1);
        let chr2 = self.pe_name(c2);
        let v = through_file(v, self.precision);
        self.chrs[ci].pe.push(PeTag {
            p1,
            d1,
            len1,
            chr2,
            p2,
            d2,
            len2,
            v,
            dead: false,
        });
        self.total_tags += v as f64;
    }

    fn sorted_chrs(&self) -> Vec<usize> {
        let mut order: Vec<usize> = (0..self.chrs.len()).collect();
        order.sort_by(|&a, &b| chr_cmp(&self.chrs[a].name, &self.chrs[b].name));
        order
    }

    /// The pairing step of TagLibrary::readPEAlignment: every read of the
    /// second file is joined to the read of the same name in the first.
    pub(crate) fn match_pairs(&mut self) {
        eprintln!("\t\tMatching paired reads...");
        let order = self.sorted_chrs();
        let ids: Vec<u32> = (0..self.chrs.len())
            .map(|i| {
                let n = self.chrs[i].name.clone();
                self.pe_name(&n)
            })
            .collect();
        for &i in &order {
            eprintln!("\t\t\t{}", self.chrs[i].name);
            let r1 = std::mem::take(&mut self.chrs[i].r1);
            // a name seen twice keeps its last read
            let mut by_name: HashMap<&str, usize> = HashMap::with_capacity(r1.len());
            for (k, r) in r1.iter().enumerate() {
                by_name.insert(&r.name, k);
            }
            for &j in &order {
                let r2 = std::mem::take(&mut self.chrs[j].r2);
                for b in &r2 {
                    let Some(&k) = by_name.get(&*b.name) else {
                        continue;
                    };
                    let a = &r1[k];
                    self.chrs[i].pe.push(PeTag {
                        p1: a.p,
                        d1: a.d,
                        len1: a.len,
                        chr2: ids[j],
                        p2: b.p,
                        d2: b.d,
                        len2: b.len,
                        v: a.v,
                        dead: false,
                    });
                    self.chrs[j].pe.push(PeTag {
                        p1: b.p,
                        d1: b.d,
                        len1: b.len,
                        chr2: ids[i],
                        p2: a.p,
                        d2: a.d,
                        len2: a.len,
                        v: a.v,
                        dead: false,
                    });
                }
                self.chrs[j].r2 = r2;
            }
        }
        for c in self.chrs.iter_mut() {
            c.r2 = Vec::new();
        }
    }

    /// Sort one chromosome's pairs and add up identical ones
    /// (ChrTags::optimizePETags), dropping those marked dead.
    fn pe_merge(names: &[String], tags: &mut Vec<PeTag>) {
        tags.retain(|t| !t.dead);
        sort_first(tags, names);
        let mut last = 0usize;
        for i in 1..tags.len() {
            if same_pair(&tags[i], &tags[i - 1]) {
                tags[last].v += tags[i].v;
            } else {
                last += 1;
                if last != i {
                    tags[last] = tags[i];
                }
            }
        }
        if !tags.is_empty() {
            tags.truncate(last + 1);
        }
    }

    /// Write the paired tag files; values in memory become what a reader
    /// of the files sees, and each chromosome's single-read view is rebuilt.
    pub(crate) fn pe_save(&mut self) -> io::Result<()> {
        let precision = self.precision;
        for ci in 0..self.chrs.len() {
            let c = &self.chrs[ci];
            let mut buf = String::with_capacity(c.pe.len() * 48);
            for t in &c.pe {
                let _ = writeln!(
                    buf,
                    "\t{}\t{}\t{}\t{:.*}\t{}\t{}\t{}\t{}\t{}",
                    c.name,
                    t.p1,
                    t.d1,
                    precision,
                    t.v,
                    t.len1,
                    self.pe_names[t.chr2 as usize],
                    t.p2,
                    t.d2,
                    t.len2
                );
            }
            let path = self.tag_file(&c.name);
            let mut f = io::BufWriter::new(fs::File::create(&path).map_err(|e| {
                io::Error::other(format!(
                    "Could not open file {} for printing tags ({})",
                    path.display(),
                    e
                ))
            })?);
            f.write_all(buf.as_bytes())?;
            f.flush()?;
            let c = &mut self.chrs[ci];
            let mut total = 0.0f64;
            for t in c.pe.iter_mut() {
                t.v = through_file(t.v, precision);
                total += t.v as f64;
            }
            c.total_tags = total;
        }
        self.pe_single_view();
        Ok(())
    }

    /// What HOMER sees when it reads a paired tag file as single reads: the
    /// first end of every pair, sorted and merged.
    pub(crate) fn pe_single_view(&mut self) {
        for c in self.chrs.iter_mut() {
            c.tags =
                c.pe.iter()
                    .map(|t| crate::tags::Tag {
                        p: t.p1,
                        len: t.len1,
                        v: t.v,
                        d: t.d1,
                    })
                    .collect();
            let total = c.total_tags;
            c.optimize(0.0, 0.0, false);
            c.total_tags = total;
        }
    }

    /// TagLibrary::optimizeTagFiles for a paired-end directory.
    pub(crate) fn pe_optimize_tag_files(&mut self) -> io::Result<()> {
        eprintln!("\n\tOptimizing tag files...");
        self.sort_chrs();
        self.total_tags = 0.0;
        self.total_positions = 0;
        self.gsize_estimate = 0;
        let names = self.pe_names.clone();
        for c in self.chrs.iter_mut() {
            c.appearent_size = c.pe.iter().map(|t| t.p1 as i64).max().unwrap_or(0).max(0);
            Self::pe_merge(&names, &mut c.pe);
            c.total_tags = c.pe.iter().map(|t| t.v as f64).sum();
            self.total_tags += c.total_tags;
            self.total_positions += c.pe.len() as i64;
            self.gsize_estimate += c.appearent_size;
        }
        eprintln!("\tEstimated genome size = {}", self.gsize_estimate);
        if self.gsize_estimate > 1 {
            self.tbp = self.total_tags / self.gsize_estimate as f64;
            eprintln!("\tEstimated average read density = {:.6} per bp", self.tbp);
        }
        self.pe_save()
    }

    /// -tbp on a paired-end directory: cap the count of each pair.
    pub(crate) fn pe_restrict_tbp(&mut self, tbp: f32) -> io::Result<()> {
        self.total_tags = 0.0;
        self.total_positions = 0;
        for c in self.chrs.iter_mut() {
            let mut total = 0.0f64;
            for t in c.pe.iter_mut() {
                if t.v > tbp {
                    t.v = tbp;
                }
                if t.v < 0.0 {
                    t.v = 0.0;
                }
                total += t.v as f64;
            }
            c.total_tags = total;
            self.total_tags += total;
            self.total_positions += c.pe.len() as i64;
        }
        self.pe_save()
    }

    /// TagLibrary::getPETagDistribution: how far apart the two ends are.
    pub(crate) fn pe_tag_distribution(&mut self) -> io::Result<()> {
        self.pe_single_loaded = false;
        const WINDOW: usize = 20000;
        const LARGE_WINDOW: i64 = 300_000_000;
        const RESOLUTION: i64 = 1000;
        let half = (WINDOW / 2) as i64;
        let mut same = vec![0.0f64; WINDOW];
        let mut diff = vec![0.0f64; WINDOW];
        let large_len = (LARGE_WINDOW / RESOLUTION) as usize + 2;
        let mut large = vec![0.0f64; large_len];
        let mut large_n = vec![0.0f64; large_len];
        for ci in self.sorted_chrs() {
            let c = &self.chrs[ci];
            let own = self.pe_name_index.get(&c.name).copied();
            let chr_length = match (c.pe.first(), c.pe.last()) {
                (Some(a), Some(b)) => b.p1 as i64 - a.p1 as i64,
                _ => 0,
            };
            for t in &c.pe {
                let v = t.v as f64;
                if Some(t.chr2) != own {
                    large[large_len - 1] += v;
                    continue;
                }
                let d = t.p2 as i64 - t.p1 as i64;
                let bin = ((d as f64 / RESOLUTION as f64).abs() + 0.5) as i64;
                if bin > large_len as i64 - 2 {
                    large[large_len - 2] += v;
                } else {
                    large[bin as usize] += v;
                }
                if half - d < 0 || half - d >= WINDOW as i64 {
                    continue;
                }
                if half + d < 0 || half + d >= WINDOW as i64 {
                    continue;
                }
                let slot = if t.d1 == 0 { half + d } else { half - d } as usize;
                if t.d1 == t.d2 {
                    same[slot] += v;
                } else {
                    diff[slot] += v;
                }
            }
            let index_len = chr_length / RESOLUTION + 1;
            for j in 0..index_len {
                let z = (j as usize).min(large_len - 2);
                large_n[z] += (index_len - j) as f64;
            }
            large_n[large_len - 1] += index_len as f64;
        }
        let mut sum = 0.0;
        for i in 0..large_len {
            if large_n[i] > 0.0 {
                large[i] /= large_n[i];
            }
            sum += large[i];
        }
        for v in large.iter_mut() {
            *v /= sum;
        }
        self.inter_chr_interaction_fraction = large[large_len - 1];
        self.local_interaction_fraction = large[0];
        eprintln!(
            "\tLocal interaction fraction (< 1kb): {:.2}%",
            self.local_interaction_fraction * 100.0
        );
        eprintln!(
            "\tInterchromosomal interaction fraction: {:.2}%",
            self.inter_chr_interaction_fraction * 100.0
        );
        self.fragment_length_estimate = 0;
        self.peak_size_estimate = 0;
        let mut text =
            String::from("Local Distance in bp between PE tags\tSame Strand\tOpposite Strands\n");
        for i in 0..WINDOW {
            let _ = writeln!(text, "{}\t{:.6}\t{:.6}", i as i64 - half, same[i], diff[i]);
        }
        fs::write(self.directory.join("petag.LocalDistribution.txt"), text)?;
        let e = |v: f64| crate::findpeaks::fmt_e(v, 6);
        let mut text = format!(
            "Distance between PE tags\tFraction of total PE tags(Interchromosomal:{})\n",
            e(large[large_len - 1])
        );
        for i in 0..large_len - 1 {
            if i == large_len - 2 {
                text.push_str("More than ");
            }
            let _ = writeln!(text, "{}\t{}", i as i64 * RESOLUTION, e(large[i]));
        }
        fs::write(
            self.directory
                .join(format!("petag.FreqDistribution_{}.txt", RESOLUTION)),
            text,
        )
    }

    /// TagLibrary::removePETagBackground: drop pairs whose ends lie within
    /// twice `frag` of each other on the same chromosome.
    pub(crate) fn pe_remove_background(&mut self, frag: i32) -> io::Result<()> {
        self.pe_single_loaded = false;
        eprintln!("\tRemoving PE tags separated by less than {} bp...", frag);
        let old_positions = self.total_positions;
        let old_total = self.total_tags;
        self.total_positions = 0;
        self.total_tags = 0.0;
        let names = self.pe_names.clone();
        for ci in self.sorted_chrs() {
            let own = self.pe_name_index.get(&self.chrs[ci].name).copied();
            let c = &mut self.chrs[ci];
            for t in c.pe.iter_mut() {
                if Some(t.chr2) == own {
                    let d = t.p2 as i64 - t.p1 as i64;
                    if d > -2 * frag as i64 && d < 2 * frag as i64 {
                        t.dead = true;
                    }
                }
            }
            Self::pe_merge(&names, &mut c.pe);
            c.total_tags = c.pe.iter().map(|t| t.v as f64).sum();
            self.total_positions += c.pe.len() as i64;
            self.total_tags += c.total_tags;
        }
        eprintln!(
            "\tNew Total Positions: {} ({:.2}% kept)",
            self.total_positions,
            self.total_positions as f64 / old_positions as f64 * 100.0
        );
        eprintln!(
            "\tNew Total Tags: {:.1} ({:.2}% kept)",
            self.total_tags,
            self.total_tags / old_total * 100.0
        );
        self.pe_save()
    }

    /// TagLibrary::assignPETagsToRestrictionSites: keep, drop or move pairs
    /// by where their ends lie relative to the restriction sites.
    pub(crate) fn pe_restriction_sites(
        &mut self,
        genome_path: &str,
        o: &HicOpts,
        frag_length: i32,
    ) -> io::Result<()> {
        let site = o.restriction_site.as_deref().unwrap_or("");
        self.restriction_site = Some(site.to_string());
        let dist_length =
            (self.fragment_length_estimate * RESTRICTION_SITE_DISTRIBUTION_SCALE).max(0) as usize;
        let mut pos_strand = vec![0.0f64; dist_length];
        let mut neg_strand = vec![0.0f64; dist_length];
        eprintln!("\tDetermining {} locations genome wide...", site);
        let genome = Genome::open(genome_path)?;
        let order = self.sorted_chrs();
        // by pe_names index; element 0 of each list is the number of sites
        let mut sites: Vec<Option<Vec<i32>>> = vec![None; self.pe_names.len() + self.chrs.len()];
        let mut total_sites = 0i64;
        for &ci in &order {
            let name = self.chrs[ci].name.clone();
            let found = match genome.chrom_index(&name) {
                Some(gi) => {
                    let seq = genome.fetch(gi, 0, genome.chroms[gi].len as i64, false);
                    find_sites(&seq, site, o.rs_mismatches)
                }
                None => vec![0],
            };
            total_sites += found[0] as i64;
            eprintln!("\t\t{} = {}", name, found[0]);
            let id = self.pe_name(&name) as usize;
            if id >= sites.len() {
                sites.resize(id + 1, None);
            }
            sites[id] = Some(found);
        }
        eprintln!("\t\tTotal Genome-wide: {}", total_sites);
        let old_positions = self.total_positions;
        let old_total = self.total_tags;
        self.total_positions = 0;
        self.total_tags = 0.0;
        let names = self.pe_names.clone();
        let site_len = site.len() as i32;
        let pos_end_diff = site_len / 2 - 1;
        let neg_end_diff = if site_len % 2 == 0 {
            pos_end_diff + 1
        } else {
            pos_end_diff
        };
        let frag = frag_length;
        for &ci in &order {
            let own = self.pe_name_index[&self.chrs[ci].name];
            let c = &mut self.chrs[ci];
            let tags = &mut c.pe;
            sort_first(tags, &names);
            let empty = vec![0];
            let st: &Vec<i32> = sites[own as usize].as_ref().unwrap_or(&empty);
            let num_sites = st[0] as usize;
            let (mut num_self, mut num_ends) = (0.0f64, 0.0f64);
            // reads around the sites
            let dist_offset = (dist_length / 2) as i64;
            if dist_length > 0 {
                let mut min_index = 0usize;
                for i in 1..num_sites {
                    let pos = st[i] as i64 - dist_offset;
                    let mut j = min_index;
                    while j < tags.len() {
                        let p1 = tags[j].p1 as i64;
                        if p1 < pos {
                            min_index += 1;
                        } else if p1 >= pos + dist_length as i64 {
                            break;
                        } else if tags[j].d1 == 0 {
                            pos_strand[(p1 - pos) as usize] += tags[j].v as f64;
                        } else {
                            neg_strand[(p1 - pos) as usize] += tags[j].v as f64;
                        }
                        j += 1;
                    }
                }
            }
            // the site each end points at within `frag`; None when the end
            // sits exactly on a cut site that -removeRestrictionEnds drops
            let pick =
                |st: &[i32], n: usize, from: usize, p: i32, d: u8| -> Option<Option<usize>> {
                    let mut best = frag + 10;
                    let mut best_index = None;
                    for j in from..=n {
                        let mut diff = st[j] - p;
                        if diff > frag {
                            break;
                        }
                        if d == 1 {
                            diff = -diff;
                        }
                        if o.remove_restriction_ends
                            && ((d == 0 && diff == pos_end_diff)
                                || (d == 1 && diff == neg_end_diff))
                        {
                            return None;
                        }
                        if diff < 0 || diff > frag || diff < RESTRICTION_SITE_MIN_DISTANCE {
                            continue;
                        }
                        if diff < best {
                            best = diff;
                            best_index = Some(j);
                        }
                    }
                    Some(best_index)
                };
            let mid = |st: &[i32], n: usize, b: usize, p: i32, d: u8| -> i32 {
                if d == 0 {
                    if b > 1 { -(st[b] + st[b - 1]) / 2 } else { -p }
                } else if (b as i64) < n as i64 - 1 {
                    -(st[b] + st[b + 1]) / 2
                } else {
                    -p
                }
            };
            let mut site_index = 1usize;
            for t in tags.iter_mut() {
                if t.dead {
                    continue;
                }
                let p1 = t.p1;
                while site_index <= num_sites && st[site_index] < p1 - frag {
                    site_index += 1;
                }
                if site_index > num_sites {
                    break;
                }
                if p1 < st[site_index] - frag {
                    continue;
                }
                match pick(st, num_sites, site_index, p1, t.d1) {
                    None => {
                        t.dead = true;
                        num_ends += t.v as f64;
                    }
                    Some(None) => {}
                    Some(Some(b)) => {
                        if o.mid_point {
                            t.p1 = mid(st, num_sites, b, p1, t.d1);
                        } else {
                            t.p1 = -p1;
                            if o.remove_self_ligation && t.chr2 == own {
                                if t.d1 == 0 && t.d2 == 1 {
                                    if t.p2 > st[b - 1] && t.p2 - st[b - 1] < frag {
                                        num_self += t.v as f64;
                                        t.dead = true;
                                    }
                                } else if t.d1 == 1
                                    && t.d2 == 0
                                    && (b as i64) < num_sites as i64 - 1
                                    && t.p2 < st[b + 1]
                                    && st[b + 1] - t.p2 < frag
                                {
                                    num_self += t.v as f64;
                                    t.dead = true;
                                }
                            }
                        }
                    }
                }
            }
            // the mates
            sort_second(tags, &names);
            let mut cur: Option<u32> = None;
            let mut st2: &Vec<i32> = &empty;
            let mut n2 = 0usize;
            let mut site_index = 1usize;
            let mut i = 0usize;
            while i < tags.len() {
                if tags[i].dead {
                    i += 1;
                    continue;
                }
                if cur != Some(tags[i].chr2) {
                    cur = Some(tags[i].chr2);
                    st2 = sites
                        .get(tags[i].chr2 as usize)
                        .and_then(|s| s.as_ref())
                        .unwrap_or(&empty);
                    n2 = st2[0] as usize;
                    site_index = 1;
                }
                let p2 = tags[i].p2;
                while site_index <= n2 && st2[site_index] < p2 - frag {
                    site_index += 1;
                }
                if site_index > n2 {
                    // HOMER skips to the next chromosome and then one more
                    while i < tags.len() && Some(tags[i].chr2) == cur {
                        i += 1;
                    }
                    i += 1;
                    continue;
                }
                if p2 < st2[site_index] - frag {
                    i += 1;
                    continue;
                }
                let t = &mut tags[i];
                match pick(st2, n2, site_index, p2, t.d2) {
                    None => {
                        t.dead = true;
                        num_ends += t.v as f64;
                    }
                    Some(None) => {}
                    Some(Some(b)) => {
                        t.p2 = if o.mid_point {
                            mid(st2, n2, b, p2, t.d2)
                        } else {
                            -p2
                        };
                    }
                }
                i += 1;
            }
            for t in tags.iter_mut() {
                if t.dead {
                    continue;
                }
                let mut s = 0;
                if t.p1 < 0 {
                    s += 1;
                    t.p1 = -t.p1;
                }
                if t.p2 < 0 {
                    s += 1;
                    t.p2 = -t.p2;
                }
                if o.mid_point && o.remove_self_ligation && t.p1 == t.p2 && t.chr2 == own {
                    t.dead = true;
                    num_self = 0.0;
                    continue;
                }
                let drop = match o.restriction_mode {
                    0 => s < 2,
                    1 => s > 0,
                    2 => s != 1,
                    3 => s < 1,
                    _ => false,
                };
                if drop {
                    t.dead = true;
                }
            }
            let old = c.total_tags;
            Self::pe_merge(&names, tags);
            // HOMER counts the tags before adding identical pairs together
            c.total_tags = tags.iter().map(|t| t.v as f64).sum();
            let mut line = format!(
                "\t\t\tKept {:.2}% of interactions from {}",
                100.0 * c.total_tags / old,
                c.name
            );
            if o.remove_self_ligation {
                let _ = write!(line, " ({:.2}% self-ligations)", num_self / old * 100.0);
            }
            if o.remove_restriction_ends {
                let _ = write!(line, " ({:.2}% fragment ends)", num_ends / old * 100.0);
            }
            eprintln!("{}", line);
            self.total_positions += tags.len() as i64;
            self.total_tags += c.total_tags;
        }
        eprintln!(
            "\tNew Total Positions: {} ({:.2}% of original)",
            self.total_positions,
            self.total_positions as f64 / old_positions as f64 * 100.0
        );
        eprintln!(
            "\tNew Total Tags: {:.1} ({:.2}% of original)",
            self.total_tags,
            self.total_tags / old_total * 100.0
        );
        let mut text = format!(
            "Distance from {} site\tReads + strand\tReads - strand\n",
            site
        );
        for i in 0..dist_length {
            let _ = writeln!(
                text,
                "{}\t{:.6}\t{:.6}",
                i as i64 - (dist_length / 2) as i64,
                pos_strand[i],
                neg_strand[i]
            );
        }
        fs::write(
            self.directory.join(format!(
                "petagRestrictionDistribution.{}.mis{}.txt",
                site, o.rs_mismatches
            )),
            text,
        )?;
        self.pe_save()
    }

    /// TagLibrary::removeTagSpikes on a paired-end directory.
    pub(crate) fn pe_remove_spikes(&mut self, size: i32, fold: f64) -> io::Result<()> {
        eprintln!(
            "\tRemoving tags spikes ({} bp regions with >{:.1}x tags than average)...",
            size, fold
        );
        let order = self.sorted_chrs();
        let old_positions = self.total_positions;
        let old_total = self.total_tags;
        let size = size as i64;
        let mut windows: Vec<Vec<f32>> = vec![Vec::new(); self.chrs.len()];
        let (mut sum, mut n) = (0.0f64, 0usize);
        for &ci in &order {
            let c = &self.chrs[ci];
            let appearent = c.pe.iter().map(|t| t.p1 as i64).max().unwrap_or(0).max(0);
            let mut index = 0;
            let mut i = 0i64;
            while i < appearent {
                let mut local = 0.0f64;
                while index < c.pe.len() && (c.pe[index].p1 as i64) < i + size {
                    if c.pe[index].p1 as i64 >= i {
                        local += c.pe[index].v as f64;
                    }
                    index += 1;
                }
                sum += local;
                windows[ci].push(local as f32);
                i += size;
            }
            n += windows[ci].len();
        }
        let avg = if n > 0 { sum / n as f64 } else { 0.0 };
        eprintln!("\t\tAverage tags per {} bp is {:.1}", size, avg);
        // spikes as (chromosome, start, end), in HOMER's peak order
        let mut bad: Vec<(usize, i64, i64)> = Vec::new();
        for &ci in &order {
            for (k, &v) in windows[ci].iter().enumerate() {
                if v as f64 > avg * fold {
                    bad.push((ci, k as i64 * size, (k as i64 + 1) * size));
                }
            }
        }
        eprintln!(
            "\t\t{} of {} regions exceeded tag coverage limit ({:.1}%)",
            bad.len(),
            n,
            100.0 * bad.len() as f64 / n as f64
        );
        let names = self.pe_names.clone();
        let chr_names: Vec<String> = self.chrs.iter().map(|c| c.name.clone()).collect();
        self.total_positions = 0;
        self.total_tags = 0.0;
        for &ci in &order {
            let c = &mut self.chrs[ci];
            let mine: Vec<(i64, i64)> = bad
                .iter()
                .filter(|b| b.0 == ci)
                .map(|b| (b.1, b.2))
                .collect();
            if mine.is_empty() {
                // HOMER leaves a chromosome without spikes alone
                self.total_positions += c.pe.len() as i64;
                self.total_tags += c.total_tags;
                continue;
            }
            let mut k = 0usize;
            c.pe.retain(|t| {
                let p = t.p1 as i64;
                while p > mine[k].1 && k + 1 < mine.len() {
                    k += 1;
                }
                !mine[k..].iter().take_while(|r| p >= r.0).any(|r| p <= r.1)
            });
            sort_second(&mut c.pe, &names);
            let mut k = 0usize;
            let last = bad.len() - 1;
            c.pe.retain(|t| {
                let chr2 = &names[t.chr2 as usize];
                while chr_cmp(chr2, &chr_names[bad[k].0]) == std::cmp::Ordering::Less {
                    k += 1;
                    if k > last {
                        k = last;
                        break;
                    }
                }
                if chr2 != &chr_names[bad[k].0] {
                    return true;
                }
                let p = t.p2 as i64;
                while p > bad[k].2 {
                    k += 1;
                    if k > last {
                        k = last;
                        break;
                    }
                }
                !bad[k..].iter().take_while(|r| p >= r.1).any(|r| p <= r.2)
            });
            c.total_tags = c.pe.iter().map(|t| t.v as f64).sum();
            self.total_positions += c.pe.len() as i64;
            self.total_tags += c.total_tags;
        }
        eprintln!(
            "\t\tNew Total Positions: {} ({:.2}% kept)",
            self.total_positions,
            self.total_positions as f64 / old_positions as f64 * 100.0
        );
        eprintln!(
            "\t\tNew Total Tags: {:.1} ({:.2}% kept)",
            self.total_tags,
            self.total_tags / old_total * 100.0
        );
        Ok(())
    }
}

/// ChrTags::findRestrictionSites: the middle of every match of `site` or
/// its reverse complement; element 0 is the number of sites.
fn find_sites(seq: &[u8], site: &str, max_mismatches: i32) -> Vec<i32> {
    let code = |b: u8| match b {
        b'A' => 0u8,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => 4,
        _ => 254,
    };
    let fwd: Vec<u8> = site.bytes().map(code).collect();
    let rev: Vec<u8> = fwd
        .iter()
        .rev()
        .map(|&c| if c < 4 { 3 - c } else { c })
        .collect();
    let wild: Vec<bool> = site.bytes().map(|b| b == b'N').collect();
    let n = fwd.len();
    let half = (n / 2) as i32;
    let threshold = n as i32 - max_mismatches;
    let mut out = vec![0i32];
    if seq.len() <= n {
        return out;
    }
    let hit = |w: &[u8], pat: &[u8]| -> bool {
        let mut score = n as i32;
        for j in 0..n {
            if w[j] != pat[j] && !wild[j] {
                score -= 1;
                if score < threshold {
                    return false;
                }
            }
        }
        true
    };
    for i in 0..seq.len() - n {
        let w = &seq[i..i + n];
        if hit(w, &fwd) || hit(w, &rev) {
            out.push(i as i32 + half);
        }
    }
    out[0] = out.len() as i32 - 1;
    out
}
