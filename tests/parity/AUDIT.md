# Where HOMER v5.1 hands work to other programs

The search covered every `bin/*.pl`, `bin/*.pm` and `configureHomer.pl` for
backticks, `system`, `exec`, `qx`, piped `open`, `R --no-save` and
`library(`, and `cpp/*.cpp` for `system(` and `popen(`. HOMER's Perl scripts
call out with backticks. R is always run as `R --no-save < script.R`, with a
script the Perl code writes.

homer-rs does all of this in its own process. The plan
([PLAN.md](PLAN.md), Phase 2) lists what is left.

## R

| HOMER command | R packages and functions | Triggered by | homer-rs |
|---|---|---|---|
| getDiffExpression.pl | DESeq2: DESeqDataSetFromMatrix, DESeq, or estimateDispersions + nbinomWaldTest when tag-directory size factors are used | default, `-DESeq2` | planned (P2) |
| getDiffExpression.pl | edgeR: calcNormFactors, estimateDisp, exactTest/topTags; glmQLFit/glmQLFTest with `-batch` | `-edgeR` | planned (P2) |
| getDiffExpression.pl | limma: lmFit, eBayes, topTable | `-limma` | planned (P2) |
| getDiffExpression.pl | DESeq (version 1): nbinomTest, fitNbinomGLMs | `-DESeq` | planned (P2) |
| getDiffExpression.pl, annotatePeaks.pl, analyzeRepeats.pl | DESeq2 rlog and vst | `-rlog`, `-vst` | planned (P2) |
| getDifferentialPeaksReplicates.pl | through getDiffExpression.pl | always | planned (P2) |
| adjustPvalueMatrix.pl | p.adjust (BH) | always | planned (P2) |
| runHiCpca.pl | princomp(cor=TRUE) | always | **done**: own PCA; R only with `-rpath R` |
| pacifierHomer2.pl | p.adjust, wilcox.test | always | not planned (niche) |

## Other HOMER programs and scripts

HOMER's pipelines are chains of Perl scripts and C++ programs:
- findMotifsGenome.pl calls homerTools, homer2, mergePeaks and about 20 helper scripts.
- annotatePeaks.pl calls getPeakTags, homer2, homerTools, mergePeaks, parseGTF.pl and others.
- findTADsAndLoops.pl calls analyzeHiC and findTADsAndLoopsFromRelMatrix.

homer-rs runs each of these chains inside one program. The ported commands are listed in the README.

## Non-HOMER programs

| Program | Used by | homer-rs |
|---|---|---|
| gzip | makeUCSCfile `-o` | **done**: gzip in Rust (flate2) |
| gunzip, bunzip2, unzip | makeTagDirectory compressed input | through the same programs, as in HOMER |
| samtools view | makeTagDirectory BAM input | through samtools, as in HOMER |
| bedGraphToBigWig | makeUCSCfile `-bigWig`, makeBigWig.pl, makeMultiWigHub.pl | planned (P1, bigWig writer in Rust) |
| sort, head, tail | analyzeHiC `-compactionStats`; Hi-C conversion scripts | planned with those options |
| circos | analyzeHiC `-circos` (draws the figure) | data files only (P3) |
| seqlogo (weblogo) | compareMotifs.pl and findKnownMotifs.pl `-seqlogo` | not planned; homer-rs draws its own logos |
| blat | findMotifsGenome `-redundant`, removeRedundantPeaks.pl `-blat` | not planned |
| liftOver | convertCoordinates.pl, annotatePeaks `-cmpGenome`/`-cmpLiftover` | not planned |
| bgzip, tabix, juicer_tools, bedToBigBed, igvtools | WashU, .hic, bigBed and IGV export scripts | not planned |
| bowtie2, STAR, bwa, hisat2, fastp | map-fastq.pl (an aligner wrapper) | out of scope: homer-rs starts from alignments |
| wget, make | configureHomer.pl (installer) | out of scope: homer-rs reads FASTA and GTF files |

## Hidden or dead code in HOMER

These are not in HOMER's help text, or are unreachable. They are left out:
- annotatePeaks `-blastn`.
- getGWASoverlap `-LDlink`.
- runHiCpca `-sub`.
- makeUCSCfile `-uniqmap`.
- makeTagDirectory `-normOligo`.
- the unused conda call in createHomer2EnrichmentTable.pl.
- `cpp/rwrappers.cpp`.
- `cpp/parseMAFalignments.cpp`.
