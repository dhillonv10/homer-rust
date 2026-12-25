#!/bin/bash
# getDifferentialPeaks: homer-rs against HOMER
cd /home/user/reference/data/t4; export PATH=$PATH:/home/user/reference/homer/bin
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0; mkdir -p df
T=/home/user/reference/data/tm2.py
d(){ n=$1; shift
  [ -f df/h.$n.txt ] || STATS=df/stats.csv python3 $T "getDifferentialPeaks,$n,homer" df/h.$n.txt df/h.$n.log getDifferentialPeaks "$@"
  STATS=df/stats.csv python3 $T "getDifferentialPeaks,$n,homer-rs" df/r.$n.txt df/r.$n.log $R getDifferentialPeaks "$@"
  if cmp -s df/h.$n.txt df/r.$n.txt; then ok=$((ok+1)); echo "ok   $n ($(grep -vc '^#' df/h.$n.txt))"; else bad=$((bad+1)); echo "FAIL $n h=$(grep -vc '^#' df/h.$n.txt) r=$(grep -vc '^#' df/r.$n.txt) $(diff df/h.$n.txt df/r.$n.txt | head -4)"; fi; }
P=$(ls pk/h.A*.txt | head -1)
d D1 $P h.chip h.input
d D2 $P h.chip h.input -size 200 -F 2 -P 0.01
d D3 $P h.chip h.histone -same
d D4 $P h.chip h.histone -rev -F 1.5 -P 0.05
d D5 $P h.chip h.input -strand + -tagAdjust 0 -tagAdjustBg 30 -tbp 1 -tbpBg 2
d D6 excl.bed h.histone h.chip -size 1000 -F 0 -strand -
d D7 $P h.chip h.pe -size given -P 1
d D8 $P h.histone h.chip -rev -size 500
echo "passed $ok, failed $bad"
