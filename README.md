# homer-rs

A Rust reimplementation of the motif-finding half of [HOMER](http://homer.ucsd.edu/homer/)
(`findMotifsGenome.pl`, `homer2`, `compareMotifs.pl`): known-motif enrichment,
de novo motif discovery and the HTML reports, in a single binary.

It is built to give **the same answers as HOMER, much faster**, and to remove
the setup HOMER needs (Perl, a configured genome package, a preparsed-genome
cache directory).

```bash
homer-rs findMotifsGenome peaks.bed hg38.fa out/ -size 200
```

## Status

| HOMER | homer-rs | Output compared with HOMER v5.1 |
|---|---|---|
| `homer2 known` | `homer-rs known` | byte-identical |
| `homer2 find` | `homer-rs find` | byte-identical |
| `homer2 norm` | `homer-rs norm` | byte-identical |
| `homer2 denovo` | `homer-rs denovo` | byte-identical (lengths 8, 10, 12) |
| `compareMotifs.pl` | `homer-rs compareMotifs` | identical files (HOMER adds a random quote to each page) |
| `findKnownMotifs.pl` | part of `known -odir` / the pipeline | `knownResults.txt`, motif files and logos byte-identical |
| `findMotifsGenome.pl` | `homer-rs findMotifsGenome` | same statistics; background regions are drawn differently (see below) |

"Byte-identical" was checked by running both programs on the same sequence and
group files from a 41,952-peak CTCF ChIP-seq dataset (100,000 sequences
including background) and comparing the output files with `cmp`.

Not implemented: `homer2` options `-mask`, `-mscore`, `-siteReduce`, `-olen`,
`-quickMask`, `-zscore`; `findMotifsGenome.pl` options for RNA, HiC-style
normalization and FDR randomization; everything in HOMER outside motif
finding (peak calling, annotation, tag directories).

## Speed

41,952 CTCF ChIP-seq peaks against hg38, default settings (1,049 known
motifs, de novo lengths 8/10/12, 25 motifs each), 4 threads on a 4-core
2.1 GHz Xeon VM:

| | HOMER v5.1 | homer-rs | Wall-clock | CPU time |
|---|---|---|---|---|
| Full run (`-size given -p 4`) | 61 min 19 s (143 CPU-min) | 1 min 17 s (4.2 CPU-min) | 48x | 34x |
| Known motifs only (`-nomotif`) | 21 min 30 s (62 CPU-min) | 17 s (1.0 CPU-min) | 74x | 61x |

The HOMER wall-clock numbers were measured while other jobs shared the
machine, so they are inflated; the CPU-time column is the fairer comparison.
With perfect 4-thread scaling HOMER could not have finished the full run in
under 36 minutes, i.e. the wall-clock gain is at least about 28x. HOMER's
full-run time includes its one-off genome preparse (about 2 minutes).

Inside the homer-rs full run: reading the genome and preparing sequences 9 s,
known motifs 10 s, de novo discovery 57 s (length 12 dominates), report under
1 s.

## Usage

### Full pipeline

```bash
homer-rs findMotifsGenome <peaks or BED> <genome.fa> <output dir> [options]
```

The genome is an ordinary FASTA file (an existing `.fai` index is used if
present; otherwise the file is indexed in memory in a few seconds). Common
options: `-size <#|given>`, `-bg <background peaks>`, `-len 8,10,12`, `-S 25`,
`-mset vertebrates`, `-mknown <motifs>`, `-nomotif`, `-noknown`, `-mask`,
`-cpg`, `-p <threads>`, `-seed <#>`. Run the command without arguments for the
full list.

Output files have HOMER's names and formats: `knownResults.txt`,
`knownResults.html`, `knownResults/`, `homerMotifs.motifs<len>`,
`homerMotifs.all.motifs`, `homerResults.html`, `homerResults/`,
`nonRedundant.motifs`.

### Individual steps (homer2-compatible)

```bash
homer-rs known  -s seq.tsv -g group.tsv -m known.motifs > enrichment.txt
homer-rs denovo -s seq.tsv -g group.tsv -len 10 -p 4 -o found.motifs
homer-rs find   -s seq.tsv -m found.motifs > sites.txt
homer-rs norm   -s seq.tsv -g group.tsv -nlen 3 > group.adj
homer-rs compareMotifs found.motifs out/
```

`-i targets.fa -b background.fa` can replace `-s`/`-g`.

## Differences from HOMER

* **Background selection.** HOMER preparses the genome into a cache of
  fixed-size regions and samples background from it. homer-rs samples random
  non-overlapping regions directly from the FASTA with a seeded generator
  (`-seed`, default 1), then applies HOMER's GC-content binning, quota and
  weighting rules. Results are reproducible run to run, but the background set
  is not the one HOMER would pick, so p-values differ slightly from HOMER's
  (as they do between two HOMER runs with different caches).
* **Threads and de novo results.** HOMER rounds its number of trial matrices
  to a multiple of `-p`, so its de novo motifs depend on the thread count.
  `homer-rs denovo -p N` reproduces that. `findMotifsGenome` only does so when
  `-p` is given; by default it uses all cores with HOMER's single-thread
  settings, so results do not vary between machines.
* **A HOMER quirk kept on purpose.** When masking a found motif, HOMER's oligo
  tree clears the wrong branch pointer as nodes empty out, which drops some
  unrelated oligos from later rounds. This changes which motifs are reported,
  so homer-rs reproduces it to stay identical.
* **Memory.** De novo discovery at length 12 uses about 1 GB for its lookup
  tables. Lengths above 12 fall back to HOMER's slower per-oligo search.

## How it is fast

* Motif scanning scores four bases per table lookup and uses an 8-mer
  prefilter; only windows near the cutoff are re-scored in HOMER's exact
  floating-point order.
* The de novo seed search computes the mismatch neighbourhood of every oligo
  in one cache-blocked dynamic-programming pass instead of walking a tree per
  oligo, with an exact fallback wherever rounding could change a count.
* Genome access is a memory-mapped FASTA; there is no preparse step and no
  temporary files.
* Everything is multi-threaded with rayon.

## Building

```bash
cargo build --release
```

The binary is `target/release/homer-rs`. HOMER's known-motif collections are
compiled in.

```bash
cargo test --release
```

## License and credit

GPL-3.0, the same license as HOMER. The algorithms, statistics, file formats
and the bundled motif collections (`data/knownTFs`) come from HOMER by
Christopher Benner and colleagues; if you use this tool, cite HOMER:

> Heinz S, Benner C, Spann N, et al. Simple combinations of lineage-determining
> transcription factors prime cis-regulatory elements required for macrophage
> and B cell identities. *Mol Cell* 2010;38(4):576-589.
