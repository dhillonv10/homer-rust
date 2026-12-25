#!/bin/bash
# annotatePeaks.pl -vst / -rlog: HOMER (R + DESeq2) against homer-rs's own
# DESeq2 port. HOMER prints R's 15-digit values, so numbers are compared
# within 1e-9 (vst) and 1e-8 (rlog); everything else must be identical.
cd /home/user/reference/data/t5; export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}; T=/home/user/reference/data/tm2.py
export STATS=/home/user/reference/data/t5/dq/stats.csv
mkdir -p dq; ok=0; bad=0
for m in vst rlog; do
  A="peaks.txt ../hg38.fa -nogene -size 1000 -d ../t4/h.chip ../t4/h.input ../t4/h.histone -$m"
  [ -s dq/h.$m.txt ] && grep -q "annotatePeaks,Q$m,homer," $STATS 2>/dev/null || python3 $T "annotatePeaks,Q$m,homer" dq/h.$m.txt dq/h.$m.log annotatePeaks.pl $A > /dev/null
  python3 $T "annotatePeaks,Q$m,homer-rs" dq/r.$m.txt dq/r.$m.log $RS annotatePeaks $A > /dev/null
  if r=$(python3 dqcmp.py dq/h.$m.txt dq/r.$m.txt $([ $m = rlog ] && echo 1e-8 || echo 1e-9)) && ! grep -q "running R" dq/r.$m.log; then ok=$((ok+1)); echo "ok   Q$m $r"; else bad=$((bad+1)); echo "FAIL Q$m $r"; fi
done
echo "passed $ok, failed $bad"
