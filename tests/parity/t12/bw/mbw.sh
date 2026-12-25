#!/bin/bash
# makeUCSCfile -bigWig: HOMER (with UCSC's bedGraphToBigWig on the PATH) vs homer-rs
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin:/home/user/reference/ucsc
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
U=/home/user/reference/ucsc
export STATS=${STATS:-/home/user/reference/data/t12/stats.csv}
C=../../../t4/h.chip
pass=0; fail=0
while read -r id args; do
  [ -z "$id" ] && continue
  ok=1
  for w in h r; do rm -rf $w$id; mkdir $w$id; [[ " $args " == *" pe "* ]] && cp -r ../../t4/h.pe $w$id/pe; done
  (cd h$id && python3 /home/user/reference/data/tm2.py "ucscbw $id homer" out.txt log makeUCSCfile ${args//TAGS/$C} > /dev/null)
  (cd r$id && python3 /home/user/reference/data/tm2.py "ucscbw $id homer-rs" out.txt log $RS makeUCSCfile ${args//TAGS/$C} > /dev/null)
  # cases X5/X6 are refused by HOMER; every other case must produce output
  if [[ $id != X5 && $id != X6 ]] && [ ! -s h$id/out.txt ] && [ -z "$(cd h$id && find . -name '*.bw' -o -name '*.bigWig')" ]; then
    ok=0; echo "  $id: HOMER produced nothing ($(tail -1 h$id/log))"
  fi
  cmp -s h$id/out.txt r$id/out.txt || { ok=0; echo "  $id stdout differs"; }
  for f in $(cd h$id && find . -name '*.bw' -o -name '*.bigWig' | sort); do
    cmp -s <($U/bigWigToBedGraph h$id/$f /dev/stdout) <($U/bigWigToBedGraph r$id/$f /dev/stdout) || { ok=0; echo "  $id data differs: $f"; }
    cmp -s <($U/bigWigInfo -zooms h$id/$f | grep -v "Size\|^\s") <($U/bigWigInfo -zooms r$id/$f | grep -v "Size\|^\s") || { ok=0; echo "  $id info differs: $f"; }
  done
  if [ $ok = 1 ]; then echo "ok   $id"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < mcases.txt
echo "passed $pass, failed $fail"
