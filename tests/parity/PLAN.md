# Plan to finish homer-rs (Dec 24, 2026 - Jan 2, 2027)

A scheduled check-in wakes the working session every 2 hours. Each time it:
1. restarts `refq.sh` if HOMER reference runs are unfinished and not running,
2. runs `checkall.sh quick` (full `checkall.sh` once a day) and reads `status.txt`,
3. works on the first unchecked item below, and pushes to `main` only work
   that matches HOMER with all suites passing,
4. appends a line to `heartbeat.log` and ticks items here.

## Day 1 - finish makeTagDirectory
- [x] -normGC, -normFixedOligo, -oligoStart/-oligoEnd, -normLength, -filterReads, -removeSpikes
- [x] Hi-C directories: r1,r2 pairing, HiCsummary, -tbp, -removePEbg, spikes (7 cases match)
- [x] remaining normalization cases o4, o6, l0-l2, f1-f2, s1-s2 match HOMER (o5, 14-mers: HOMER runs out of memory)
- [x] Hi-C restriction sites (-restrictionSite, -both/-one/-onlyOne/-none, -assignMidPoint, -removeSelfLigation, -removeRestrictionEnds, -checkGC): h6-h13 match
- [x] README: status table, usage, timings for the new options

## Day 2 - annotatePeaks options
- [x] -center <motif> (with -multi, -mirror): 6 cases match
- [x] -p peak files (with -pdist, -pdist2, -pcount, -strand): 6 cases match
- [x] -ratio (-mC) and -histNorm, table and histogram modes: 9 cases match
- [x] -vcf (with -individuals, -editDistance): 5 cases match
- [x] -cons (peak average, histogram, motif sites) with simulated conservation files: 5 cases match
- [x] -go and findGO (HOMER's human organism and promoter packages): 3 + 1 cases match
- [x] genome packages (HOMER=<install dir>): TSS, basic/full annotation, organism gene info, -organism: 5 cases match
- [x] README and bench figures (230 runs; every run faster than HOMER)

## Day 3 - Hi-C analysis
- [x] analyzeHiC: matrices (-res, -window, -raw, coverage norm, -distNorm, -balance, -corr, -expected, -log/-nolog, -chr/-pos/-chr2/-pos2), background model built and read back: 20 cases x 2 runs match
- [x] analyzeHiC -relative, -maxDist, -logp, -interactions (-pvalue, -zscore, -minDist, -center, -nomatrix, overlap removal): 11 more cases match (HOMER crashes on -distNorm -interactions -nomatrix; homer-rs writes the full file)
- [x] findTADsAndLoops.pl (findTADsAndLoopsFromRelMatrix + filterTADsAndLoops.pl): TAD and loop calls from -relative matrices
- [x] runHiCpca.pl / findHiCCompartments.pl (runHiCpca needs R: install r-base to get a reference)
- [x] final README pass, figures, honest list of what is and is not covered

## Phase 2 (Dec 25 - Jan 4) - every HOMER feature in Rust, no R, Perl or external programs
Rules: every R method HOMER calls is done in Rust and checked against R on
simulated data within a stated tolerance; `-rpath R` stays as a fallback that
reproduces HOMER's bytes. External programs (gzip, bedGraphToBigWig, sort,
samtools for BAM) are replaced in Rust where homer-rs needs them. Order is by
value: what public pipelines use first (nf-core, Snakemake wrappers), then
everything that needs R, then documented options, then the rest of HOMER's
user-facing scripts from the audit (tests/parity/AUDIT.md).

### P1 - pipeline gap
- [x] makeUCSCfile (bedGraph; strands, -res/-avg, -i ratio/-log/-subtract, styles, -fsize reduction, -circos, -o/auto gzip in Rust): 26 cases byte-identical
- [x] pos2bed.pl / bed2pos.pl: 13 cases byte-identical
- [x] makeUCSCfile -bigWig, makeBigWig.pl: bigWig writer in Rust (no bedGraphToBigWig): bedGraphToBigWig 15 cases (byte-identical with -unc), -bigWig 6, makeBigWig 7

### P2 - R methods in Rust (the biggest win)
- [x] DESeq2 size factors, dispersions, parametric trend, vst and rlog: analyzeRepeats -rlog/-vst (16 simulated tables within 1e-9/1e-8 of R; 2 analyzeRepeats cases identical to HOMER)
- [x] DESeq2's local-regression trend (locfit port, src/locfit.rs; bit-identical predictions) and vst's integral for fitType local; c2/c6/c7 and t7 Vvst no longer call R
- [x] annotatePeaks -rlog/-vst: 27,116 peaks x 3 directories, within 1e-13 of HOMER's R values
- [x] getDiffExpression.pl with DESeq2 (default): t18 D1-D12
- [x] edgeR (exactTest, estimateDisp, glmQLFit) and limma (lmFit/eBayes/topTable) engines: t15, 33/34 byte-identical to R, 1 within 1.1e-14
- [x] getDiffExpression.pl wrapper: t18 31/31 (src/diffexp.rs)
- [x] getDifferentialPeaksReplicates.pl: t19 14/14 (src/diffpeaks.rs)
- [x] adjustPvalueMatrix.pl (BH): 13 option sets byte-identical, R path and -homer

### P3 - documented options of ported commands
- [x] findTADsAndLoops.pl score: t10/tad/score 10/10 identical
- [x] annotatePeaks: bedGraph/wiggle input, -mbed, -di/-nuc, -genomeOntology and other options: t5/xcmp 23/23 (-nfr, -gene, -gwasCatalog, -se, liftOver, -log/-sqrt refused with a message)
- [x] analyzeHiC: -p, -res site, -compactionStats, -ped, -circos (data files) and more: t10/xcmp 37/37
- [x] runHiCpca -customRegions, -cluster (homerTools cluster, cluster2bed.pl): t11/xcmp 10/10 (-sub unfinished in HOMER: clear error)
- [x] findMotifsGenome -local, -fdr, RNA mode (no HiC-style normalization exists in HOMER) and other options: t9/xcmp 20/20
- [x] homer2 denovo -zscore, -opt <seed motifs>: t9/xcmp
- [x] analyzeRepeats: GFF input, -gwasCatalog, HOMER's packaged rna/repeats annotations: t7/xcmp 37/37

### P4 - other user-facing HOMER scripts (from the audit, by use)
- [x] findMotifs.pl (promoter/FASTA motif finding): t21 29/29
- [x] getDistalPeaks.pl, getFocalPeaks.pl, adjustPeakFile.pl, resizePosFile.pl, mergeData/addData helpers (+ getTopPeaks, getPos, addDataHeader, getChrLengths, getRandomReads, getPartOfPromoter, getGenesInCategory, tagDir2bed): t16, 88/88
- [x] annotatePeaks: installed-genome annotation (no -gtf), -cTSS, -gff/-gff3: t5/gacmp 16/16; t16 dp11-dp13 re-enabled (91/91)
- [x] Hi-C scripts: findHiCDomains.pl, annotateInteractions.pl, merge2Dbed.pl, tagDir2HiCsummary.pl, getHiCcorrDiff.pl: t20 45/45
- [x] getTSSfromReads.pl, findcsRNATSS.pl, annotateTranscripts.pl: t22 23/23
- [x] homerTools extract/freq/trim/barcodes/truseq/cluster/special/decontaminate, getMappableRegions: t23 54/54

### P5 - left out on purpose, and wrap-up
- [x] makeTagDirectory -normOligo, runHiCpca -sub, makeUCSCfile -uniqmap (hidden or unfinished in HOMER): -normOligo clear error (HOMER does not finish in 10 min on 20k reads), README note; -uniqmap works in HOMER and is ported: t12 UM1-UM4 (ucmp 30/30); runHiCpca -sub: clear error (see P3)
- [x] README "Ported to Rust" table, figures, honest list of what is not ported; DESeq2 debug aids removed

The check-in stops itself when every item is done or after Jan 4, whichever is first (extended from Jan 1 to Jan 4).
