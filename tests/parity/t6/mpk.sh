#!/bin/bash
# findPeaks -style mC: homer-rs against HOMER
cd /home/user/reference/data/t6; export PATH=$PATH:/home/user/reference/homer/bin
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0; mkdir -p pk
g(){ n=$1; shift
  [ -f pk/h.$n.txt ] || findPeaks "$@" -o pk/h.$n.txt > pk/h.$n.log 2>&1
  $R findPeaks "$@" -o pk/r.$n.txt > pk/r.$n.log 2>&1
  sed -i "s#pk/r\.$n\.#pk/h.$n.#g" pk/r.$n.txt
  if cmp -s pk/h.$n.txt pk/r.$n.txt; then ok=$((ok+1)); echo "ok   $n ($(grep -vc '^#' pk/h.$n.txt))"; else bad=$((bad+1)); echo "FAIL $n h=$(grep -vc '^#' pk/h.$n.txt) r=$(grep -vc '^#' pk/r.$n.txt) $(diff pk/h.$n.txt pk/r.$n.txt | head -4)"; fi; }
g M1 h.mA -style mC
g M2 h.mB -style mC -methylC
g M3 h.mB -style mC -i h.mA
g M4 h.mB -style mC -methylC -i h.mA -size 300 -minNumC 4
g M5 h.mD -style mC -mCthresh 0.3 -size 1000
g M6 h.mC -style mC -expectmC 0.5 -unmethylC
g M7 h.mA -style mC -methylC -i h.mB -size 400
echo "passed $ok, failed $bad"
