# homer-rs

A Rust reimplementation of [HOMER](http://homer.ucsd.edu/homer/), the
ChIP-seq and motif analysis suite, in a single binary: tag directories
(`makeTagDirectory`), peak calling (`findPeaks`), peak annotation
(`annotatePeaks.pl`), peak comparison (`mergePeaks`, `getDifferentialPeaks`),
RNA-seq quantification (`analyzeRepeats.pl`), gene ontology (`findGO.pl`),
Hi-C contact matrices (`analyzeHiC`), TADs and loops
(`findTADsAndLoops.pl`), compartments (`runHiCpca.pl`,
`findHiCCompartments.pl`), browser tracks (`makeUCSCfile`, `makeBigWig.pl`,
bigWig files without UCSC's tools) and motif finding
(`findMotifsGenome.pl`, `homer2`, `compareMotifs.pl`).

It is built to give **the same answers as HOMER, much faster**, and to remove
the setup HOMER needs (Perl, a configured genome package, a preparsed-genome
cache directory). Genomes are plain FASTA files and annotations are plain GTF
files; an existing HOMER installation's genome and organism packages can be
used as well (`HOMER=<install dir>`).

![Wall time, HOMER against homer-rs](bench/time.svg)

```bash
homer-rs makeTagDirectory chip/ chip.sam
homer-rs findPeaks chip/ -style factor -i input/ -o peaks.txt
homer-rs annotatePeaks peaks.txt hg38.fa -gtf genes.gtf -d chip/ > annotated.txt
homer-rs findMotifsGenome peaks.txt hg38.fa motifs/ -size 200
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
| `findMotifsGenome.pl -local`, `-fdr`, `-rna`, `-chopify`, `-ref`, `-maskMotif`, `-opt`, `-oligo`, `-float`, `-flip`, `-rand`, `-known`, `-basic`, `-bits`, `-nofacts` and others | `homer-rs findMotifsGenome` | byte-identical (13 option sets); `-fdr` and `-rand` draw random labels as HOMER does from a clock-seeded generator, so the test feeds HOMER's own randomized runs in and checks the FDR calculation and report exactly, and checks each of homer-rs's own randomized runs against `homer2` on the same labels |
| `homer2 denovo -stat zscore`, `-opt <seed motifs>`, `-oligos`, `-rand`, `-speed` | `homer-rs denovo` | byte-identical (6 option sets) |
| `findMotifs.pl`, FASTA mode and promoter mode (gene lists against HOMER's promoter sets, with ID conversion and `findGO.pl`), with every option but those listed below | `homer-rs findMotifs` | byte-identical output directories (29 cases); GO tables compared with rows and gene lists sorted, as HOMER prints them in Perl hash order; random backgrounds compared by file set and motif counts |
| `findMotifsGenome.pl` (background from the genome) | `homer-rs findMotifsGenome` | identical target sequences and GC/CpG bins; background regions are drawn differently (see below) |
| `makeTagDirectory` (SAM, BED; incl. `-genome -checkGC`) | `homer-rs makeTagDirectory` | every file in the tag directory byte-identical (18 option sets) |
| `makeTagDirectory -format allC\|bismark\|mCpGbed` (DNA methylation) | `homer-rs makeTagDirectory` | every file byte-identical (5 option sets) |
| `makeTagDirectory -normGC`, `-normFixedOligo`, `-oligoStart/-oligoEnd`, `-normLength`, `-filterReads`, `-removeSpikes` | `homer-rs makeTagDirectory` | every file byte-identical (19 option sets) |
| `makeTagDirectory` Hi-C directories (paired reads, `-format HiCsummary`, `-tbp`, `-removePEbg`, `-removeSpikes`, `-restrictionSite` with `-both/-one/-onlyOne/-none`, `-removeSelfLigation`, `-removeRestrictionEnds`, `-assignMidPoint`) | `homer-rs makeTagDirectory` | every file byte-identical (13 option sets) |
| `findPeaks` (`factor`, `histone`, `super`, `dnase`, `atac`, `tss`, `clip`, `damid`, `-nfr`, `-region`, `-inputPeaks`, `-excludePeaks`, `-uniqmap`) | `homer-rs findPeaks` | peak files byte-identical (31 option sets) |
| `findPeaks -style groseq` (transcripts, `-gtf`) | `homer-rs findPeaks` | transcript and GTF files byte-identical (6 option sets) |
| `findPeaks -style mC` (methylated / unmethylated regions) | `homer-rs findPeaks` | region files byte-identical (7 option sets) |
| `getDifferentialPeaks` | `homer-rs getDifferentialPeaks` | byte-identical (8 option sets) |
| `mergePeaks` (merging, Venn and matrix files, `-cobound`) | `homer-rs mergePeaks` | every output file byte-identical (14 option sets) |
| `analyzeRepeats.pl` (genes, exons, introns, repeats, pausing; raw, normalized, FPKM, TPM, quantile, DESeq2 `-vst` and `-rlog`) | `homer-rs analyzeRepeats` | same tables in a fixed row order (22 option sets; see below) |
| `analyzeRepeats.pl` with GFF/GFF3 input, `-gwasCatalog`, HOMER's packaged `rna`, `repeats` and `miRNA` annotations, gene annotation from HOMER's organism files, `-dfile`, `-mindiv`, `-maxLength`, `-condenseL1`, `-norm`, `-count 3utr`/`5utr` and the rest | `homer-rs analyzeRepeats` | same tables up to Perl hash-order ties (37 option sets) |
| `annotatePeaks.pl` (genes and annotation from a GTF, `-d`, `-m`, `-CpG`, `-annStats`) | `homer-rs annotatePeaks` | every row identical or equivalent (see below), statistics files byte-identical (20 option sets) |
| `annotatePeaks.pl` with an installed genome's own annotation (no `-gtf`), `-cTSS` custom TSS files, `-gff` and `-gff3` annotation | `homer-rs annotatePeaks` | every row identical, or an equally near transcript where HOMER's choice varies between its own runs; `-annStats` files byte-identical (16 option sets) |
| `annotatePeaks.pl` bedGraph and wiggle input, `-nuc`/`-di`, `-genomeOntology`, motif files (`-mbed`, `-mpeak`, `-mfasta`, `-matrix`, `-mlogic`), `-fm`/`-rm`, `-i`, `-local`, `-normLength`, `tss`/`tts`/`rna` peak modes, `-TSS`, `-map`, `-ann` | `homer-rs annotatePeaks` | histogram and motif files byte-identical, tables identical up to HOMER's hash-order ties (23 option sets) |
| `annotatePeaks.pl -hist` / `-ghist` | `homer-rs annotatePeaks -hist` | byte-identical (9 option sets) |
| `annotatePeaks.pl` with HOMER's genome and organism packages (`hg38`, `-organism`) | `HOMER=<dir> homer-rs annotatePeaks` | same as with a GTF (5 option sets) |
| `annotatePeaks.pl -center`, `-p`, `-ratio`/`-mC`, `-histNorm`, `-vcf`, `-cons` | `homer-rs annotatePeaks` | same as above (36 option sets) |
| `annotatePeaks.pl -vst`, `-rlog` (R and DESeq2 in HOMER) | `homer-rs annotatePeaks -vst/-rlog` | same rows; values within 1e-13 of the 15-digit numbers R prints (2 option sets, 27,116 peaks) |
| `annotatePeaks.pl -go`, `findGO.pl` | `homer-rs annotatePeaks -go`, `homer-rs findGO` | identical enrichment tables (3 option sets; gene lists compared as sets, see below) |
| `analyzeHiC` (`-res`, `-window`, `-raw`, coverage normalization, `-distNorm`, `-balance`, `-corr`, `-corrDepth`, `-expected`, `-relative`, `-logp`, `-maxDist`, `-chr/-pos/-chr2/-pos2`) | `homer-rs analyzeHiC` | matrices and background model files byte-identical (27 option sets, each with the model built and read back) |
| `analyzeHiC -interactions` (with `-pvalue`, `-zscore`, `-minDist`, `-maxDist`, `-center`, `-nomatrix`) | `homer-rs analyzeHiC -interactions` | significant interaction files byte-identical (7 option sets) |
| `analyzeHiC` peak files and other modes (`-p`, `-p2`, `-vsGenome`, `-chopify`, `-pout`, `-ped` background experiment, `-compactionStats`, `-circos` files, `-washu`, `-ifc`, `-loci`, `-boundary`, `-4C`, `-i`, `-zscoreNorm`, `-balanceNorm`, `-rawAndExpected`, `-createModel`; `-res site` and `-cluster` crash in HOMER and homer-rs reproduces the messages) | `homer-rs analyzeHiC` | every output file, stdout and stderr byte-identical (37 option sets) |
| `findTADsAndLoops.pl find` (`-res`, `-window`, `-chr`, `-maxDist`, `-minDist`, `-raw`, `-balance`, TAD, loop and filter options, `-p`, `-skipFiltering`, `-keepUnfiltered`) | `homer-rs findTADsAndLoops find` | all seven output files identical (TADs, loops, DI and insulation tracks, UCSC file, peak and interaction files; 10 option sets, up to 787 loops) |
| `findTADsAndLoops.pl score` (`-tad`, `-loop`, several `-d`, `-raw`, `-normTotal`, `-balance`, `-anchorSize`, `-anchorLocalBgSize`, `-minDist`/`-maxDist`, `-chr`, `-cpu`, `-keep`) | `homer-rs findTADsAndLoops score` | TAD and loop score files identical (10 option sets) |
| `findHiCDomains.pl`, `annotateInteractions.pl`, `merge2Dbed.pl`, `tagDir2HiCsummary.pl`, `getHiCcorrDiff.pl` (every option) | `homer-rs <script>` | byte-identical (45 cases), except where HOMER's own output changes between runs: hash-ordered rows are sorted, serial numbers and nearest-gene names masked, and merge2Dbed's tie cases compared against HOMER's script with its hash-order line made deterministic |
| `runHiCpca.pl` (`-res`, `-window`, `-genome`, `-active`, `-inactive`, `-pc`, `-corrDepth`, `-std`, `-min`, `-cpu`, `auto` prefix) | `homer-rs runHiCpca` | with `-rpath R`: `.PC1.txt`, `.PC1.bedGraph` and the background model byte-identical; with its own PCA (no R needed): every value within 1e-9 of HOMER's, same sign where the seed regions decide it (5 option sets) |
| `runHiCpca.pl -cluster`, `-minp`, `-customRegions` (HOMER's `homerTools cluster` and `cluster2bed.pl` in-process) | `homer-rs runHiCpca` | with `-rpath R`: every output file byte-identical, cluster colours (random in HOMER) compared by grouping (8 option sets) |
| `findHiCCompartments.pl` (`-opp`, `-thresh`, `-min`, `-bg`/`-diff`, `-peaks`) | `homer-rs findHiCCompartments` | same domains (6 option sets; domain numbers follow chromosome order, see below) |
| `makeUCSCfile` (`-res`, `-avg`, `-fsize`, `-strand`, `-style`, input tracks with `-i`, `-log`, `-subtract`, `-pseudo`; `-norm`, `-tbp`, `-adjust`, `-fragLength`, `-neg`, `-lastTag`, `-circos`, `-skipChr`, `-o auto`, the undocumented `-uniqmap <directory>`) | `homer-rs makeUCSCfile` | byte-identical, gzipped output included (30 option sets; the random track color is set with `-color` for the comparison) |
| `makeUCSCfile -bigWig`, `makeBigWig.pl` (`-strand`, `-rna`, `-dnase`, `-cpg`, `-update`, `-fsize`) | `homer-rs makeUCSCfile -bigWig`, `homer-rs makeBigWig` | same intervals and values as HOMER with UCSC's tool (read back with `bigWigToBedGraph` and `bigWigInfo`); track lines and track files byte-identical (11 option sets) |
| `homerTools extract`, `freq`, `trim`, `barcodes`, `truseq`, `cluster`, `special uniqmap`, `decontaminate` (every option) | `homer-rs homerTools <command>` | every output file byte-identical (49 cases) |
| `getMappableRegions` | `homer-rs getMappableRegions` | byte-identical (5 cases, k = 20 to 50, genome slices up to 3 Mb) |
| `getTSSfromReads.pl`, `findcsRNATSS.pl`, `annotateTranscripts.pl` (every option) | `homer-rs <script>` | identical up to HOMER's own run-to-run differences (hash-ordered IDs and rows, a choice among isoforms with the same TSS); each case was also run through HOMER twice to confirm the comparison is as strict as HOMER against itself (23 cases) |
| DESeq2 `vst` and `rlog` (R, for `analyzeRepeats.pl -vst/-rlog`) | `homer-rs analyzeRepeats -vst/-rlog`, `homer-rs deseq2` | vst within 1e-9 and rlog within 1e-8 of R and DESeq2 1.42, and the same refusals (16 simulated count tables); `analyzeRepeats -vst/-rlog` tables identical to HOMER's; `annotatePeaks -vst/-rlog` within 1e-13 of HOMER's printed R values over 27,116 peaks |
| UCSC `bedGraphToBigWig` (which HOMER needs on the path) | `homer-rs bedGraphToBigWig` | byte-identical with `-unc`, up to a 26 MB whole-genome file; compressed files hold the same data, zoom levels and summaries with different zlib bytes (15 option sets) |
| `pos2bed.pl`, `bed2pos.pl` | `homer-rs pos2bed`, `homer-rs bed2pos` | byte-identical (13 option sets) |
| `getDiffExpression.pl` (DESeq2, edgeR, limma; `-batch`, `-AvsA`, `-export`, `-norm2total`, `-simpleNorm`/`-rlog`/`-vst`/`-raw`, `-normOnly`, `-pc1` stitching, `-tad`/`-loop` input) | `homer-rs getDiffExpression` | same rows and text; edgeR/limma numbers within 1e-9 and DESeq2 within 1e-5 of HOMER (31 option sets; HOMER itself varies up to 6e-6 between identical DESeq2 runs, since R gets the rows in Perl hash order) |
| `getDifferentialPeaksReplicates.pl` | `homer-rs getDifferentialPeaksReplicates` | same peaks and values as above (14 option sets) |
| `adjustPvalueMatrix.pl` | `homer-rs adjustPvalueMatrix` | byte-identical, R's `p.adjust` and `-homer` (13 option sets) |
| `resizePosFile.pl`, `adjustPeakFile.pl`, `getFocalPeaks.pl`, `getDistalPeaks.pl`, `tagDir2bed.pl`, `addData.pl`, `mergeData.pl`, `getTopPeaks.pl`, `getPos.pl`, `addDataHeader.pl`, `getChrLengths.pl`, `getRandomReads.pl`, `getPartOfPromoter.pl`, `getGenesInCategory.pl` | `homer-rs <script>` (with or without `.pl`) | byte-identical (91 option sets); ties in HOMER's hash order compared sorted; `getRandomReads` subsamples with its own generator |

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

* **Tag directories and peaks.** There was no real sequencing data to hand,
  so reads were simulated against hg38: a 1-million-read transcription factor
  experiment, a matching input, a broad histone-style experiment and a
  paired-end set. HOMER and homer-rs were run with the same options and the
  outputs compared with `cmp`/`diff -r`: every `makeTagDirectory` run in the
  table above (33 files each with `-checkGC`) and every `findPeaks` run is
  identical.
* **GRO-seq and methylation.** 3.2 million simulated GRO-seq reads over
  transcribed regions with promoter pausing, and simulated cytosine reports
  (about 3 million CpGs in two samples, with unmethylated islands) in allC,
  Bismark and mCpG BED form. Transcripts, methylation tag directories and
  region calls are byte-identical to HOMER's.
* **Peak comparison.** `getDifferentialPeaks` and `mergePeaks` were run on the
  peak files and tag directories above; all outputs, including the Venn,
  matrix and co-bound files, are byte-identical.
* **RNA quantification.** Reads simulated from the exons of 6,947 RefSeq
  transcripts (three samples, 0.7 to 1.1 million reads each) and a simulated
  repeat annotation in HOMER and UCSC rmsk form. `analyzeRepeats.pl` walks
  Perl hashes, so HOMER's row order changes from run to run, and so do three
  things it decides by that order: which transcript stands for a gene when
  several tie, the coordinates shown for entries condensed from many copies,
  and the values tied genes get under `-quantile`. Everything else, every
  count and normalized value, is identical in all 20 runs. With the genome
  given as `none`, HOMER's `-condenseGenes` keeps a run-dependent subset of
  transcripts (it reads a temporary file before it is flushed); homer-rs
  condenses by the GTF's gene IDs instead.
* **Tag directory normalization.** Oligo, GC and read-length normalization,
  read filters and spike removal on the simulated ChIP-seq, input and
  paired-end reads against hg38 (19 option sets), plus 13 Hi-C directories
  from 1 million simulated read pairs with HindIII sites. All files in each
  directory are identical to HOMER's. One more oligo case (14-mers,
  `-oligoStart -6 -oligoEnd 7`) could not be checked: HOMER ran out of memory
  at 12 GB.
* **Hi-C matrices.** `analyzeHiC` on two of those Hi-C directories, at 10 kb
  to 1 Mb resolution, genome-wide and for single chromosomes, regions and
  pairs of chromosomes. In every case the matrix is byte-identical, and so is
  the background model file `-distNorm` writes
  (`HiCbackground_<res>_bp.txt`). The matrix computed from the saved model on
  a second run is identical too.
* **TADs and loops.** `findTADsAndLoops.pl find` on the same Hi-C directory,
  at 3 kb to 50 kb resolution, with HOMER's default TAD, loop and coverage
  filters and with each of them changed. All seven output files have the same
  lines as HOMER's. HOMER writes the filtered TADs and loops in Perl hash
  order, which changes from run to run, so the files are compared sorted.
* **Compartments.** `runHiCpca.pl` at 50 kb to 250 kb, without seed regions,
  with the hg38 TSS (`-genome hg38`), with `-active`, `-inactive` or both, and
  with two components. HOMER computes the components with R's `princomp`;
  homer-rs, given `-rpath R`, does the same and writes byte-identical files.
  Without R it computes them itself: the values agree with R's to within
  3e-15 of the largest value (the check allows 1e-9). `findHiCCompartments.pl`
  on HOMER's PC1 files gives the same domains.
* **Annotation.** 27,116 peaks annotated against the hg38 RefSeq GTF, 29
  option sets, then 41 more for the options above (HOMER's hg38 and human
  organism packages, motif centering, peak files, methylation ratios, a
  simulated VCF and simulated conservation scores, as HOMER's conservation
  files are not distributed for hg38). Histograms, read counts, motif columns, CpG/GC content and the
  `-annStats` tables are identical. HOMER's own output is not fully
  reproducible here: it iterates over Perl hashes, so two HOMER runs on the
  same input differed in 11,879 of 27,116 rows. The rows differ in three
  places only: the order of peaks with equal scores, which gene is reported
  when several transcription start sites share a position, and which
  transcript of a gene supplies its ID. A checker that treats those three as
  equivalent finds no other difference in any run. homer-rs resolves all
  three the same way every time.
* **Gene ontology.** The gene lists `-go` passes on depend on that same
  nearest-gene tie, so HOMER's `findGO.pl` was run on the gene list homer-rs
  chose and the two output directories compared: every enrichment row,
  p-value and file is identical. HOMER prints the genes behind each term in
  hash order, so those lists are compared as sets.

Not implemented:

* Motifs: `findMotifsGenome.pl -useNewBg`/`-modelBg` (homer2's newer background
  selection), `-redundant` below 2 (needs BLAT), `-repeats`, `-homer1`, `-tss`/`-cgtss`
  (HOMER writes no group file), and `homer2 bg`; each stops with a clear message.
* `homerTools matrix3D` (unfinished in HOMER: it prints random debug values) stops
  with a clear message. `homerTools cluster -sub` samples rows with C's `rand()`
  seeded from the clock, as HOMER does, so its output is random. `homerTools freq`
  on a FASTA/FASTQ file with a single sequence crashes in HOMER; homer-rs
  reports that sequence.
* `findMotifs.pl`: `-enhancers`/`-enhancersOnly`, `-humanGO` (needs HomoloGene data), `-homer1`;
  GO with custom IDs or `-ontology`. Each stops with a clear message.
* `makeTagDirectory`: the undocumented `-normOligo <#>` (removed from HOMER's
  help text, and in HOMER it did not finish within 10 minutes on 20,000 reads;
  homer-rs stops with a clear message; `-normFixedOligo` is implemented). BAM input works as in HOMER,
  through `samtools` on the PATH.
* `analyzeRepeats.pl`: `-log`/`-sqrt` values are random in HOMER (the other
  columns are compared); packaged annotations were tested for hg38 only, the one
  genome installed.
* `annotatePeaks.pl`: `-nfr` (HOMER reads outside its array there), `-gene` and `-list` (HOMER's ID conversion),
  `-gwasCatalog`, `-se`, liftOver comparisons (`-cmpGenome`), `-log`/`-sqrt` (HOMER adds random noise);
  each stops with a clear message.
* Hi-C: `analyzeHiC -quickModel`, `-iraw`/`-irawtags`, `-hist`, `-randomize`
  (they stop with a clear message); `runHiCpca.pl -sub`/`-bedGraph`, an undocumented
  subcompartment mode that is unfinished in HOMER (it writes headers only); homer-rs stops with a clear message.
* R is still needed for two things: `getDiffExpression.pl -DESeq`, the original DESeq
  package (DESeq2, edgeR and limma all run in Rust), and the rare rows where DESeq2's
  rlog falls back to R's `optim`; homer-rs runs R for those, and says so.
  `-useR` runs HOMER's own R scripts for any method.
* Other outside programs, as in HOMER: `samtools` for BAM input, `circos` for
  `analyzeHiC -circos` (homer-rs writes the data files), `bgzip`/`tabix` for
  `-washu`, juicer_tools for `tagDir2HiCsummary.pl -juicer`.
* `annotateInteractions.pl -pos` without `-gsize` hands `mergePeaks` a genome size
  of 0, where HOMER's `mergePeaks -matrix` statistics differ from homer-rs's;
  give `-gsize`.
* Where HOMER's output depends on Perl hash order or on a clock-seeded random
  number, homer-rs gives one fixed answer and the tests accept any answer HOMER
  itself gives (the comparisons are described with each suite above).

## Ported to Rust

HOMER hands parts of its work to R, Perl scripts and other programs that
must be installed and on the path. homer-rs does that work itself, in one
process. Where HOMER calls R, the R route stays available as a fallback.

| HOMER piece | Language or program in HOMER | In homer-rs | Checked against HOMER |
|---|---|---|---|
| `analyzeRepeats.pl -vst`, `-rlog`; `annotatePeaks.pl -vst`, `-rlog`; `getDiffExpression.pl` (DESeq2) | R with DESeq2 (`vst`, `rlog`, `DESeq`, `results`) | size factors, gene-wise and MAP dispersions, parametric and local (locfit) trends, GLM fits with the L-BFGS-B fallback, Cook's outlier replacement, Wald test, independent filtering, vst and rlog with or without the design; R only for rlog's rare `optim` fallback | within 1e-9 / 1e-8 of R; tables identical to HOMER's |
| `runHiCpca.pl` principal components | R (`princomp`) | Lanczos PCA on the correlation matrix; `-rpath R` keeps R | every value within 1e-9; byte-identical with `-rpath R` |
| `makeUCSCfile -bigWig`, `makeBigWig.pl` | UCSC `bedGraphToBigWig` (C binary) | bigWig writer (B+ tree, R-tree index, zoom levels) | byte-identical uncompressed; same data compressed |
| `makeBigWig.pl` | Perl | `homer-rs makeBigWig` | track files byte-identical |
| `makeUCSCfile` gzipped output | `gzip` program | built-in gzip | identical after decompression |
| `pos2bed.pl`, `bed2pos.pl` | Perl | `homer-rs pos2bed`, `homer-rs bed2pos` | byte-identical |
| `getDiffExpression.pl -edgeR` | R with edgeR (TMM, `estimateDisp`, `exactTest`, `glmQLFit`/`glmQLFTest`, `topTags`) | `src/edger.rs`; `homer-rs edger counts groups` | byte-identical to R on all 25 test tables |
| `getDiffExpression.pl -limma` | R with limma (`lmFit`, `eBayes`, `topTable`) | `src/limma.rs`; `homer-rs limma data groups` | byte-identical on 8 of 9 tables; the 3-coefficient F test within 1.1e-14 |
| `getDiffExpression.pl` | Perl writing R scripts for DESeq2 (`DESeq`, `results`, `rlog`/`vst` with `blind=FALSE`), edgeR, limma | `src/diffexp.rs` on the ports above; `-useR` runs HOMER's R scripts instead, `-showR` prints them | see above |
| `getDifferentialPeaksReplicates.pl` | Perl calling makeTagDirectory, findPeaks or mergePeaks, annotatePeaks.pl, getDiffExpression.pl | one homer-rs pipeline | see above |
| `adjustPvalueMatrix.pl` | R (`p.adjust`, BH) and Perl | BH correction with R's number formatting | byte-identical |
| 14 helper scripts (`resizePosFile.pl`, `mergeData.pl`, `getDistalPeaks.pl`, ...) | Perl, some calling `bed2pos.pl`, `parseGTF.pl`, `annotatePeaks.pl` | built-in commands | byte-identical |
| `findMotifsGenome.pl`, `findKnownMotifs.pl`, `compareMotifs.pl` | Perl driving `homer2` | one process | byte-identical (see above) |
| `annotatePeaks.pl`, `analyzeRepeats.pl`, `findGO.pl` | Perl driving C++ helpers through temporary files | one process | see the status table |
| `findTADsAndLoops.pl`, `runHiCpca.pl`, `findHiCCompartments.pl` | Perl driving `analyzeHiC` and `annotatePeaks.pl` | one process | see the status table |
| Genome preparsing for `findMotifsGenome.pl` | `homerTools`, cache files on disk | memory-mapped FASTA | identical target sequences |
| `findMotifs.pl` | Perl driving `homer2`, `convertIDs.pl`, `getPartOfPromoter.pl`, `cleanUpSequences.pl`, `findGO.pl` and others | one process | byte-identical output directories (29 cases) |
| `findHiCDomains.pl`, `annotateInteractions.pl`, `merge2Dbed.pl`, `tagDir2HiCsummary.pl`, `getHiCcorrDiff.pl` | Perl driving `analyzeHiC`, `mergePeaks`, `annotatePeaks.pl`, `chopify.pl`, `annotateRelativePosition.pl` | built-in commands | see the status table (45 cases) |
| `getTSSfromReads.pl`, `findcsRNATSS.pl`, `annotateTranscripts.pl` | Perl driving `findPeaks`, `annotatePeaks.pl`, `mergePeaks`, `analyzeRepeats.pl`, `parseGTF.pl`, `homerTools` | built-in commands | see the status table (23 cases) |
| `annotatePeaks.pl -genomeOntology`, `-nuc`/`-di` | Perl (`GenomeOntology.pl`) and `homerTools freq` | built in | see the status table |
| `runHiCpca.pl -cluster` | `homerTools cluster` and `cluster2bed.pl` | built in | byte-identical, cluster colours (random in HOMER) compared by grouping |
| `analyzeRepeats.pl` gene annotation, `-gwasCatalog` | Perl (`addGeneAnnotation.pl`) and `mergePeaks` | built in | see the status table |

DESeq2 switches to a local regression (`locfit`) when its parametric
dispersion trend does not fit. homer-rs has its own port of that locfit fit
(adaptive tree, local quadratic, Hermite interpolation; predictions
bit-identical to R's on the test sets) and of vst's numerical integral for
that case. R is still used for one case no test reaches: rlog rows where
DESeq2 falls back to `optim`.
The plan for the rest (DESeq2's tests, edgeR and limma; the
remaining Perl scripts) is in [`tests/parity/PLAN.md`](tests/parity/PLAN.md), and the
audit of every external call HOMER makes is in
[`tests/parity/AUDIT.md`](tests/parity/AUDIT.md).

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

The other `findMotifsGenome` options (local background, `-fdr`, RNA mode and
the rest, 12 option sets on 800 peaks) take HOMER 8 min in total and homer-rs
22 s (21x); `homer2 denovo -stat zscore` and `-opt` (6 option sets) take 38 s
and 9.4 s. `findMotifs.pl` (28 option sets in FASTA and promoter mode) takes
HOMER 7 min 47 s and homer-rs 68 s (6.9x). The slowest of those, `-opt` with hypergeometric scoring, gains least
(7.1 s against 5.7 to 7.3 s over repeated runs).

### Tag directories, peaks, annotation and Hi-C

Every test run was timed for both programs on the same VM (4 threads where
the program uses them). Totals over the option sets:

| | Runs | HOMER v5.1 | homer-rs | Faster by |
|---|---|---|---|---|
| `makeTagDirectory` (incl. methylation, length, filters, spikes) | 29 | 5 min 7 s | 84 s | 3.7x |
| `makeTagDirectory -normGC` | 6 | 7 min 7 s | 1 min 47 s | 4.0x |
| `makeTagDirectory` oligo normalization | 6 | 2 h 7 min | 7 min 0 s | 18.2x |
| `makeTagDirectory` Hi-C | 13 | 4 min 5 s | 48 s | 5.1x |
| `findPeaks` | 38 | 3 min 18 s | 42 s | 4.7x |
| `findPeaks -style groseq` | 3 | 4 min 14 s | 1 min 33 s | 2.7x |
| `annotatePeaks.pl` | 109 | 37 min | 5 min 41 s | 6.4x |
| `analyzeRepeats.pl` | 59 | 7 min 9 s | 78 s | 5.5x |
| `analyzeHiC` | 63 | 1 min 43 s | 23 s | 4.5x |
| `analyzeHiC -distNorm` (background model) | 8 | 26 s | 4.6 s | 5.7x |
| `findTADsAndLoops.pl find` | 10 | 38 s | 14 s | 2.7x |
| `findTADsAndLoops.pl score` | 10 | 37 s | 15 s | 2.5x |
| 5 Hi-C scripts (`findHiCDomains.pl`, `annotateInteractions.pl`, ...) | 32 | 4 min 1 s | 60 s | 4.0x |
| `runHiCpca.pl` (HOMER's built-in pauses left out) | 13 | 2 min 10 s | 55 s | 2.4x |
| `getDifferentialPeaks` | 8 | 11 s | 4.0 s | 2.7x |
| `mergePeaks` | 14 | 6.8 s | 2.3 s | 2.9x |
| `makeUCSCfile` (bedGraph and bigWig) | 34 | 66 s | 46 s | 1.4x |
| bedGraph to bigWig (against UCSC's C program) | 14 | 17 s | 12 s | 1.4x |
| `makeBigWig.pl` | 5 | 28 s | 19 s | 1.5x |
| DESeq2 `vst` (against R; simulated count tables) | 28 | 3 min 42 s | 1.6 s | 139x |
| DESeq2 `rlog` (against R; simulated count tables) | 17 | 2 min 30 s | 5.5 s | 27x |
| DESeq2 test, `DESeq` + `results` (against R; simulated count tables) | 12 | 1 min 56 s | 4.7 s | 25x |
| edgeR (against R; simulated count tables) | 25 | 24 s | 1.8 s | 13.4x |
| limma (against R; simulated tables) | 9 | 3.6 s | 0.3 s | 10.6x |
| `getDiffExpression.pl` | 31 | 3 min 8 s | 5.1 s | 37x |
| `getDifferentialPeaksReplicates.pl` | 14 | 7 min 32 s | 58 s | 7.9x |
| `adjustPvalueMatrix.pl` | 13 | 1.8 s | 0.1 s | 14.1x |
| 14 helper scripts | 91 | 1 min 33 s | 17 s | 5.3x |
| `homerTools` (`extract`, `freq`, `trim`, `cluster`, `decontaminate`, ...) | 49 | 47 s | 17 s | 2.7x |
| `getMappableRegions` | 5 | 38 s | 11 s | 3.5x |
| `getTSSfromReads.pl`, `findcsRNATSS.pl`, `annotateTranscripts.pl` | 16 | 10 min 29 s | 1 min 52 s | 5.6x |

The largest single gain is oligo normalization over 12-mers
(`-oligoStart -5 -oligoEnd 6`): HOMER takes 78 minutes, homer-rs 4.6 minutes.
The test inputs are small (1 million reads, 1 million Hi-C read pairs), so
start-up costs weigh on the short runs. Of the 701 runs that take HOMER more
than 0.1 s, homer-rs is faster on 697; the other 4 are within timing
noise of HOMER (three `makeUCSCfile` runs that write 100-140 MB of bedGraph,
where repeated runs swing by 40% either way, and one `tagDir2bed` tie).
130 edge-case runs take both programs less than 0.1 s. Each run is timed once.

Annotating 27,116 peaks with genes, genomic annotation and two tag
directories takes HOMER 1 min 59 s and homer-rs 11 s.

![Wall time of every test run](bench/runs.svg)

![Peak memory](bench/memory.svg)

homer-rs uses less memory except in the runs that scan motifs in peaks.

The measurements behind the figures are in [`bench/`](bench/): one row per
run in `runs.csv`, redrawn with `python3 bench/plot.py`.

## Usage

### Tag directories

```bash
homer-rs makeTagDirectory <tag directory> <alignments.sam|.bed> [more files] [options]
```

Options follow HOMER: `-format sam|bed|allC|bismark|mCpGbed`, `-keepOne`, `-keepAll`, `-mapq <#>`,
`-tbp <#>`, `-fragLength <#|given|pe>`, `-flip`, `-sspe`, `-read1`/`-read2`,
`-single`, `-totalReads <#|all>`, `-d <tag directories>` (combine), and
`-genome <genome.fa> -checkGC` for the sequence-bias tables.

Normalization and filters (with `-genome`): `-normGC <file|default>`,
`-normFixedOligo <file|default>` with `-oligoStart`/`-oligoEnd`,
`-normLength <file>`, `-minNormRatio`, `-maxNormRatio`, `-iterNorm`,
`-filterReads <seq> <offset> <keep|remove>`, `-removeSpikes <size> <fold>`.

Hi-C: give both read files as `r1.sam,r2.sam` (or `-format HiCsummary`).
Options: `-tbp`, `-removePEbg`, `-PEbgLength`, `-restrictionSite <seq>` with
`-both|-one|-onlyOne|-none`, `-rsmis`, `-restrictionSiteLength`,
`-removeSelfLigation`, `-removeRestrictionEnds`, `-assignMidPoint`.

### Peaks

```bash
homer-rs findPeaks <tag directory> -style <factor|histone|super|dnase|atac|tss|clip|damid> \
    [-i <input tag directory>] -o peaks.txt
```

The filtering options are HOMER's (`-size`, `-minDist`, `-F`, `-L`, `-C`,
`-fdr`, `-poisson`, `-tbp`, `-region`, `-nfr`, `-center`, `-strand separate`,
`-typical <file>` for super-enhancers ...).

GRO-seq transcripts: `-style groseq` (with `-tssSize`, `-minBodySize`,
`-maxBodySize`, `-tssFold`, `-bodyFold`, `-endFold`, `-pseudoCount`,
`-method fold|level`, `-uniqmap <directory>`, `-gtf <file>`). Methylation:
`-style mC` on a tag directory made with `-format allC|bismark|mCpGbed`
(`-methylC`, `-unmethylC`, `-mCthresh`, `-expectmC`, `-minNumC`). Also
`-inputPeaks <file>` to score given regions and `-excludePeaks <file>`.

### Comparing peaks

```bash
homer-rs mergePeaks a.peaks b.peaks c.peaks [-d <#|given>] [-venn venn.txt] [-matrix prefix] [-prefix out] > merged.txt
homer-rs mergePeaks ref.peaks other1.peaks other2.peaks -cobound 2
homer-rs getDifferentialPeaks peaks.txt treated/ control/ [-F 4] [-P 0.0001] [-same|-rev] [-size <#>] > diff.txt
```

### RNA-seq quantification

```bash
homer-rs analyzeRepeats genes.gtf none -count exons -condenseGenes -tpm -d rna1/ rna2/ > expression.txt
homer-rs analyzeRepeats repeats.txt none -condenseL2 -raw -d rna1/ rna2/ > repeat_families.txt
homer-rs analyzeRepeats genes.gtf none -count exons -vst -d rna1/ rna2/ rna3/ > vst.txt   # no R needed
homer-rs deseq2 rlog counts.txt > rlog.txt    # DESeq2's rlog on a count table (ids, then one column per sample)
homer-rs deseq2 test counts.txt groups.txt > res.txt   # DESeq() + results(), as R's write.table prints it
homer-rs getDiffExpression raw.txt a a b b > diff.txt   # HOMER's getDiffExpression.pl, no R needed
homer-rs adjustPvalueMatrix pvalues.txt -logp > fdr.txt   # BH-corrected matrix, no R needed
```

Counting: `-count genes|exons|introns|cds|pausing`, `-strand +|-|both`,
`-pc <#>`. Values: `-raw`, `-norm <#>`, `-rpkm`, `-tpm`, `-quantile`, `-log`,
`-sqrt`, and DESeq2's `-vst` and `-rlog` (computed by homer-rs; see
[Ported to Rust](#ported-to-rust)). Rows: `-condenseGenes`, `-noCondensing`, `-noCondensingParts`,
`-gid`, `-min <#>`, `-upstream`/`-downstream`/`-L` for read-through.

### Annotation

```bash
homer-rs annotatePeaks <peaks or BED> <genome.fa|none> -gtf genes.gtf \
    [-d <tag directories>] [-m <motifs>] [-size <#|given|#,#>] > annotated.txt
homer-rs annotatePeaks peaks.txt hg38.fa -size 1000 -hist 10 -d chip/ input/ > histogram.txt
```

Also `-annStats <file>`, `-gid`, `-noann`, `-nogene`, `-CpG`, `-norm`, `-raw`,
`-fpkm`, `-strand`, `-pc`, `-nmotifs`, `-mdist`, `-mscore`, `-ghist`,
`-center <motif>` (`-multi`, `-mirror`), `-p <peak files>` (`-pdist`,
`-pdist2`, `-pcount`), `-ratio`/`-mC`, `-histNorm <#>`, `-vcf <file>`
(`-individuals`, `-editDistance`), `-cons`, `-go <output dir>`.

With an existing HOMER installation, its packages can be used the way
`annotatePeaks.pl` uses them:

```bash
HOMER=/path/to/homer homer-rs annotatePeaks peaks.txt hg38 -go go_out/ > annotated.txt
HOMER=/path/to/homer homer-rs findGO genes.txt human go_out/
```

The genome name (`hg38`) then selects HOMER's sequence, gene annotation and
organism files; `-cons` reads the package's conservation files.

### Hi-C

```bash
homer-rs analyzeHiC hic/ -res 100000 > matrix.txt                       # coverage normalized
homer-rs analyzeHiC hic/ -res 1000000 -raw > raw.txt
homer-rs analyzeHiC hic/ -res 100000 -distNorm -chr chr19 > obs_exp.txt # builds HiCbackground_100000_bp.txt
homer-rs analyzeHiC hic/ -res 250000 -distNorm -corr -chr chr19 > corr.txt
homer-rs analyzeHiC hic/ -res 25000 -window 50000 -maxDist 2000000 -relative -chr chr19 > band.txt
homer-rs analyzeHiC hic/ -res 100000 -interactions significant.txt -nomatrix
homer-rs analyzeHiC hic/ -res 100000 -window 200000 -distNorm -interactions significant.txt -chr chr19 > obs_exp.txt
homer-rs findTADsAndLoops find hic/ -res 25000 -window 50000 -cpu 4 -o tads   # tads.tad.2D.bed, tads.loop.2D.bed, ...
homer-rs runHiCpca pca hic/ -res 50000 -window 100000 -genome hg38 -cpu 4        # pca.PC1.txt, pca.PC1.bedGraph
homer-rs findHiCCompartments pca.PC1.txt > active_compartments.txt
homer-rs findHiCCompartments pca.PC1.txt -opp > inactive_compartments.txt
```

`findTADsAndLoops` writes the same files as HOMER's script
(`.tad.2D.bed`, `.loop.2D.bed`, `.DI.bedGraph`, `.Insulation.bedGraph`,
`.ucsc.bed`, `.tad.peaks.txt`, `.interactions.txt`) and takes its options,
except `score` mode. It builds each chromosome's matrix with
`homer-rs analyzeHiC -relative` and filters by coverage with
`homer-rs annotatePeaks`, the way the Perl script calls HOMER's programs.
`annotatePeaks` and the other read counters accept Hi-C directories, counting
one read per line as HOMER does.

`runHiCpca` needs no R: it finds the leading principal components of each
chromosome's correlation matrix itself (Lanczos iteration on the matrix of
standardized correlations, which is what R's `princomp(cor=TRUE)` decomposes).
Give `-rpath R` (or the path to R) to have R compute them, exactly as HOMER's
script does. `-genome` uses the TSS file of the HOMER genome package (set
`HOMER`) to choose the sign of PC1.

Other options as in HOMER: `-pos`, `-chr2`, `-pos2`, `-balance`,
`-expected`, `-log`/`-nolog`, `-simpleNorm`, `-normTotal`, `-normArea`,
`-std`, `-min`, `-minExpect`, `-force`, `-bgonly`, `-cpu`.

### Browser tracks

```bash
homer-rs makeUCSCfile chip/ -o auto                     # chip/chip.ucsc.bedGraph.gz
homer-rs makeUCSCfile chip/ -i input/ -res 50 -avg > ratio.bedGraph
homer-rs makeUCSCfile gro/ -strand separate -style tss -o gro.bedGraph
homer-rs makeUCSCfile chip/ -fsize 1e20 -bigWig hg38.chrom.sizes -o chip.bw > track.txt
homer-rs makeBigWig chip/ hg38 -url http://server/bw/ -webdir /var/www/bw
homer-rs bedGraphToBigWig in.bedGraph hg38.chrom.sizes out.bw   # as UCSC's tool, incl. -unc
homer-rs pos2bed peaks.txt -o peaks.bed
homer-rs bed2pos peaks.bed -o peaks.txt
```

`makeUCSCfile` takes HOMER's options, including `-style` presets and input
normalization. `-bigWig` and `makeBigWig` need no UCSC program on the path:
homer-rs writes the bigWig itself, in the format UCSC's `bedGraphToBigWig`
writes (its `-blockSize`, `-itemsPerSlot` and `-unc` options are taken too).
`makeBigWig` finds `chrom.sizes` in the HOMER genome package (set `HOMER`),
or makes one from a FASTA file given as the genome.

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
* **Annotation is reproducible.** Where HOMER's `annotatePeaks.pl` output
  depends on Perl's hash order (see the checks above), homer-rs keeps input
  order for peaks with equal scores, takes the first gene ID in sorted order
  at a shared start site, and the last transcript of a gene in GTF order.
* **Gene models.** HOMER reads gene models from its own genome packages;
  homer-rs takes them from `-gtf`, or from those packages when `HOMER` points
  to an installation. Without either, the gene columns are `NA`.
* **A HOMER crash avoided.** HOMER's `analyzeHiC -distNorm -interactions
  <file> -nomatrix` log-transforms a matrix it did not make and crashes before
  the interaction file is fully written. homer-rs writes the whole file; the
  part HOMER manages to write is identical to it.
* **TAD and loop file order.** HOMER's filter step writes the kept TADs and
  loops in Perl hash order, which differs from run to run. homer-rs keeps
  them by chromosome, then by score. As in HOMER, `-badChr` drops no
  chromosomes: the script never passes the names on to its filter.
* **The sign of PC1 without seeds.** An eigenvector's sign is arbitrary. When
  no seed regions decide it (no `-genome`, `-active` or `-inactive`, or seeds
  that overlap both signs equally), HOMER keeps whatever sign R's LAPACK
  returns, and its script warns that the sign may not be consistent across
  chromosomes. homer-rs's own PCA then makes the components sum to a positive
  number. `-rpath R` gives HOMER's signs.
* **Compartment numbering.** `findHiCCompartments.pl` numbers domains
  (`Domain-1`, ...) in Perl hash order of the chromosomes, which changes from
  run to run; homer-rs goes through the chromosomes in file order.
* **No pauses.** HOMER's `runHiCpca.pl` sleeps 5 s before making a missing
  background model and 5 s when no seed regions are given; homer-rs does not
  (the speed table leaves HOMER's pauses out).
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
* Peak annotation is one process that reads the GTF once, where
  `annotatePeaks.pl` chains a dozen Perl and C++ programs through temporary
  files.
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
