# Measurements

Timings of HOMER v5.1 and homer-rs on the same inputs and options, taken on a
4-core 2.1 GHz Xeon VM with 16 GB of memory. Each run is one process tree;
`wall_s` is elapsed time and `peak_rss_mb` the largest resident size of the
process and its children.

* `runs.csv` - one row per run and tool, 255 option sets: 55
  `makeTagDirectory` (plain, methylation, GC/oligo/length normalization, read
  filters, Hi-C), 41 `findPeaks`, 68 `annotatePeaks`, 20 `analyzeRepeats`,
  34 `analyzeHiC`, 10 `findTADsAndLoops`, 5 `runHiCpca`, 8 `getDifferentialPeaks` and 14 `mergePeaks`. The inputs
  are simulated against hg38: 1 M single-end reads for the factor, input and
  histone experiments, 1 M paired-end reads, 1 M Hi-C read pairs, GRO-seq,
  RNA-seq and methylation data, and 27,116 peaks with the hg38 RefSeq GTF.
  For every run the homer-rs output was compared with HOMER's.
* `summary.csv` - the motif-finding runs (41,952 CTCF peaks against hg38).
* `plot.py` - draws `time.svg`, `runs.svg` and `memory.svg` from the two
  tables. Standard library only: `python3 bench/plot.py`.
