# Plan to finish homer-rs (Dec 24 - Dec 27, 2026)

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

The check-in stops itself when every item is done or on Dec 27, whichever is first.
