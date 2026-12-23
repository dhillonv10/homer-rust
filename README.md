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
| `homer2 known` (incl. `-opt`, `-siteReduce`, `-mout`) | `homer-rs known` | byte-identical |
| `homer2 find` (incl. `-mscore`) | `homer-rs find` | byte-identical |
| `homer2 mask` | `homer-rs mask` | byte-identical |
| `homer2 norm` | `homer-rs norm` | byte-identical |
| `homer2 denovo` (incl. `-olen`, `-quickMask`, `-nozoops`, `-mis`, `-strand`) | `homer-rs denovo` | byte-identical (lengths 8 to 20) |
| `compareMotifs.pl` | `homer-rs compareMotifs` | identical files (HOMER adds a random quote to each page) |
| `findKnownMotifs.pl` | part of `known -odir` / the pipeline | `knownResults.txt`, motif files and logos byte-identical |
| `findMotifsGenome.pl -bg <regions>` | `homer-rs findMotifsGenome -bg` | every output file byte-identical |
| `findMotifsGenome.pl -find` | `homer-rs findMotifsGenome -find` | byte-identical |
| `findMotifsGenome.pl` (background from the genome) | `homer-rs findMotifsGenome` | identical target sequences and GC/CpG bins; background regions are drawn differently (see below) |

How this was checked:

* **homer2 level.** Both programs were run on the same sequence and group
  files from a 41,952-peak CTCF ChIP-seq dataset (100,000 sequences including
  background, and 5,000- and 20,000-sequence subsets for the slow settings) and
  the outputs compared with `cmp`: 26 option combinations covering every
  option in the table, plus FASTA input (`-i`/`-b`).
* **Pipeline level.** With a custom background (`-bg`) HOMER's pipeline has no
  random step, so whole runs can be compared. 3,000 target and 9,060
  background regions against hg38 with `-size 200`, `-size given`,
  `-size -150,50 -mask`, `-size 100 -cpg` and
  `-quickMask -olen 2 -e 0.02 -norevopp -h`: the sequence file, the weights,
  `knownResults.txt`, the de novo motif files and all per-motif files are
  byte-identical to HOMER's in every run.
* **Genome background.** HOMER samples background from a cache it builds with
  a random generator, so runs cannot be identical. The target sequences and
  the per-bin target counts are identical, and the enrichment statistics agree
  within sampling noise.

Not implemented: `homer2 denovo -zscore` and `-opt <seed motifs>`;
`findMotifsGenome.pl` options for RNA, local background (`-local`), HiC-style
normalization and FDR randomization (`-fdr`). The rest of HOMER (tag
directories, peak calling with `findPeaks`, `annotatePeaks.pl`) is not part of
this project.

## Speed

41,952 CTCF ChIP-seq peaks against hg38, default settings (1,049 known
motifs, de novo lengths 8/10/12, 25 motifs each), 4 threads on a 4-core
2.1 GHz Xeon VM:

| | HOMER v5.1 | homer-rs | Wall-clock | CPU time |
|---|---|---|---|---|
| Full run (`-size given -p 4`) | 61 min 19 s (143 CPU-min) | 1 min 4 s (3.6 CPU-min) | 58x | 39x |
| Known motifs only (`-nomotif`) | 21 min 30 s (62 CPU-min) | 12 s (0.65 CPU-min) | 112x | 95x |

The HOMER wall-clock numbers were measured while other jobs shared the
machine, so they are inflated; the CPU-time column is the fairer comparison.
With perfect 4-thread scaling HOMER could not have finished the full run in
under 36 minutes, i.e. the wall-clock gain is at least about 34x. HOMER's
full-run time includes its one-off genome preparse (about 2 minutes).

Most of the homer-rs full run is de novo discovery at length 12.

De novo discovery alone on the same 100,000 sequences (`-S 25 -p 4`), by motif
length:

| Length | Time | Peak memory |
|---|---|---|
| 8 | 4 s | 0.18 GB |
| 10 | 8 s | 0.33 GB |
| 12 | 55 s | 0.57 GB |
| 14 | 2 min 26 s | 1.2 GB |
| 16 | 5 min 16 s | 1.7 GB |

Lengths 8, 10 and 12 are byte-identical to HOMER's output on this dataset.
For comparison, on a 20,000-sequence subset (`-S 10`) HOMER takes 4 min 30 s
at length 14 and 8 min 27 s at length 16; homer-rs gives the same files in
under 30 s and about 1 minute.

## Usage

### Full pipeline

```bash
homer-rs findMotifsGenome <peaks or BED> <genome.fa> <output dir> [options]
```

The genome is an ordinary FASTA file (an existing `.fai` index is used if
present; otherwise the file is indexed in memory in a few seconds). Common
options: `-size <#|given|#,#>`, `-bg <background peaks>`, `-len 8,10,12`,
`-S 25`, `-mset vertebrates`, `-mknown <motifs>`, `-nomotif`, `-noknown`,
`-mask`, `-cpg`, `-olen <#>`, `-quickMask`, `-find <motifs>`, `-keepFiles`,
`-p <threads>`, `-seed <#>`. Run the command without arguments for the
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
homer-rs mask   -s seq.tsv -m found.motifs > masked.tsv
homer-rs compareMotifs found.motifs out/
```

`-i targets.fa -b background.fa` can replace `-s`/`-g`.

## Differences from HOMER

* **Background selection (without `-bg`).** HOMER preparses the genome into a cache of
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
* **Long motifs.** Memory grows with the number of distinct oligos in the
  data rather than with 4^length (see the table above). From length 14 up,
  most of the time goes into matrix optimization rather than the seed search.
  With more than 3 mismatches (`-mis 4` or higher) the seed search falls back
  to HOMER's per-oligo method.

## How it is fast

* Motif scanning scores four bases per table lookup and uses an 8-mer
  prefilter; only windows near the cutoff are re-scored in HOMER's exact
  floating-point order.
* The de novo seed search does not walk a tree per oligo. Up to length 11 it
  computes the mismatch neighbourhood of every possible oligo in one
  cache-blocked dynamic-programming pass; for longer motifs it uses sorted
  lookup tables (one per block of positions, so every neighbour within the
  allowed mismatches is found by exact lookup). Both have an exact fallback
  wherever rounding could change a count.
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
