#!/bin/bash
# mergePeaks: homer-rs against HOMER
cd /home/user/reference/data/t4; export PATH=$PATH:/home/user/reference/homer/bin
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0; rm -rf mg/r mg/hh; mkdir -p mg/h mg/r
T=/home/user/reference/data/tm2.py
# each case runs in its own directory so side files can be compared too
m(){ n=$1; shift
  if [ ! -f mg/h/$n/done ]; then mkdir -p mg/h/$n; (cd mg/h/$n; STATS=../../stats.csv python3 $T "mergePeaks,$n,homer" out.txt log.txt mergePeaks "$@"; touch done); fi
  mkdir -p mg/r/$n; (cd mg/r/$n; STATS=../../stats.csv python3 $T "mergePeaks,$n,homer-rs" out.txt log.txt $R mergePeaks "$@"; touch done)
  grep -v "^\s*Comparing\|negative factorial" mg/h/$n/log.txt > mg/h/$n/venn.err; grep -v "^\s*Comparing\|negative factorial" mg/r/$n/log.txt > mg/r/$n/venn.err
  if diff -rq -x log.txt mg/h/$n mg/r/$n > mg/r/$n.diff 2>&1; then ok=$((ok+1)); echo "ok   $n ($(cat mg/h/$n/*.txt | wc -l) lines, $(ls mg/h/$n | wc -l) files)"; else bad=$((bad+1)); echo "FAIL $n $(head -3 mg/r/$n.diff)"; fi; }
P=/home/user/reference/data/t4
A=$P/pk/h.A.txt; B=$P/pk/h.B.txt; C=$P/pk/h.C.txt; D=$P/pk/h.D.txt
m S1 $A
m S2 $A -d 500
m S3 $C -d 2000 -strand
m S4 $A -d given -filter chr19:1,000,000-30,000,000 -coverage cov.txt
m S5 $P/excl.bed -d 100000 -coverage cov.txt
m M1 $A $B
m M2 $A $B $C -d 300 -matrix mat -venn venn.txt
m M3 $A $B $C $D -prefix pre -code -matrix mat
m M4 $A $C $P/excl.bed -strand -gsize 3e8 -prefix pp -venn v.txt
m M5 $A $B $C $D $P/excl2.bed -d given -matrix mat
m M6 $A $A $B -d 50
m C1 $A $B $C -cobound 1
m C2 $A $B $C $D -cobound 2 -d 200 -prefix cb -matrix mat
m C3 $C $A $P/excl.bed -cobound 5 -strand -matrix mm
echo "passed $ok, failed $bad"
