#!/bin/bash
# analyzeRepeats.pl: homer-rs against HOMER. HOMER's row order follows Perl's
# hash order, so acheck.py compares the tables allowing for exactly that.
cd /home/user/reference/data/t7; export PATH=$PATH:/home/user/reference/homer/bin
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0; mkdir -p ar
T=/home/user/reference/data/tm2.py
a(){ mode=$1; n=$2; shift 2
  [ -f ar/h.$n.txt ] || STATS=ar/stats.csv python3 $T "analyzeRepeats,$n,homer" ar/h.$n.txt ar/h.$n.log analyzeRepeats.pl "$@"
  STATS=ar/stats.csv python3 $T "analyzeRepeats,$n,homer-rs" ar/r.$n.txt ar/r.$n.log $R analyzeRepeats.pl "$@"
  base=""; [ $mode = q ] && base=ar/h.$QBASE.txt
  if python3 acheck.py $mode ar/h.$n.txt ar/r.$n.txt $base > /dev/null; then ok=$((ok+1)); echo "ok   $n ($(wc -l < ar/h.$n.txt) lines, check $mode)"; else bad=$((bad+1)); echo "FAIL $n h=$(wc -l < ar/h.$n.txt) r=$(wc -l < ar/r.$n.txt)"; fi; }
a x G1 genes.gtf none -d h.a h.b h.c
a g G3 genes.gtf hg38 -count exons -condenseGenes -tpm -d h.a h.b h.c
a x G4 genes.gtf hg38 -count exons -raw -strand + -d h.a h.b
a x G5 genes.gtf none -count introns -norm 1e6 -strand - -pc 1 -d h.a
a c G6 genes.gtf hg38 -gid -count exons -raw -d h.a h.b h.c
a x G7 genes.gtf none -count exons -noCondensingParts -min 5 -d h.a
a x G13 genes.gtf hg38 -count exons -d h.a h.b h.c
QBASE=G13
a q G8 genes.gtf hg38 -count exons -quantile -d h.a h.b h.c
a x G9 genes.gtf none -count pausing -strand + -d h.a h.b
a x G10 genes.gtf none -upstream -1000 -downstream 1000 -L 2 -d h.a
a x G11 genes.gtf none
a x G12 genes.gtf hg38 -count cds -normMatrix 1e6 -pc 3 -d h.a h.b
a c P1 repeats.txt none -d h.a h.b
a c P2 repeats.txt none -condenseL2 -rpkm -d h.a h.b
a c P3 repeats.txt none -condenseL3 -raw -L2 SINE -d h.a
a x P4 repeats.txt none -noCondensing -rmsk -maxdiv 0.1 -minLength 300 -d h.a
a x P5 repeats.txt none -L1 AluY -5p
a x P6 repeats.txt none -og -rmsk -minLengthP 0.8 -L3 L1
a c U1 rmsk.txt none -format rmsk -d h.a h.b
a x U2 rmsk.txt none -format rmsk -L2 LINE -3p
# DESeq2 transformations (HOMER runs R; homer-rs its own port, R only for
# DESeq2's local-regression trend)
a x Vvst genes.gtf hg38 -count exons -vst -d h.a h.b h.c
a x Vrlog genes.gtf hg38 -count exons -rlog -d h.a h.b h.c
echo "passed $ok, failed $bad"
