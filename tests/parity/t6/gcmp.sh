#!/bin/bash
# findPeaks -style groseq: homer-rs against HOMER
cd /home/user/reference/data/t6; export PATH=$PATH:/home/user/reference/homer/bin
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0; mkdir -p pk
g(){ n=$1; shift
  [ -f pk/h.$n.txt ] || findPeaks "$@" -o pk/h.$n.txt -gtf pk/h.$n.gtf > pk/h.$n.log 2>&1
  $R findPeaks "$@" -o pk/r.$n.txt -gtf pk/r.$n.gtf > pk/r.$n.log 2>&1
  sed -i "s#pk/r\.$n\.#pk/h.$n.#g" pk/r.$n.txt
  if cmp -s pk/h.$n.txt pk/r.$n.txt && cmp -s pk/h.$n.gtf pk/r.$n.gtf; then ok=$((ok+1)); echo "ok   $n ($(grep -vc '^#' pk/h.$n.txt))"; else bad=$((bad+1)); echo "FAIL $n h=$(grep -vc '^#' pk/h.$n.txt) r=$(grep -vc '^#' pk/r.$n.txt) $(diff pk/h.$n.txt pk/r.$n.txt | head -4)"; fi; }
g A h.gro -style groseq
g B h.gro -style groseq -uniqmap ../umap
g C h.gro -style groseq -tssSize 150 -minBodySize 600 -tssFold 3 -bodyFold 3 -endFold 5 -pseudoCount 1 -fragLength 100
g D h.gro -style groseq -method level -tagThreshold 10
g E h.gro -style groseq -strand both -tagThreshold 0.5 -confPvalue 1e-4
g F h.gro -style groseq -rev -tbp 1
echo "passed $ok, failed $bad"
