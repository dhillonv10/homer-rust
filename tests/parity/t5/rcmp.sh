#!/bin/bash
# Run homer-rs annotatePeaks on every case and compare with HOMER's output.
cd /home/user/reference/data/t5
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
: > stats.rs.csv
pass=0; fail=0
while read -r id rest; do
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  [ -f h.$id.txt ] || continue
  a=${rest//X./h.}
  for f in h.$id.stats; do [ -f $f ] && cp $f keep.$f; done
  STATS=stats.rs.csv python3 ../tm2.py $id r.$id.txt r.$id.log $R annotatePeaks $a > /dev/null
  ok=1
  if [ -f keep.h.$id.stats ]; then
    mv h.$id.stats r.$id.stats; mv keep.h.$id.stats h.$id.stats
    cmp -s h.$id.stats r.$id.stats || { ok=0; echo "  $id: stats differ"; }
  fi
  if [[ "$rest" == *"-hist"* ]]; then
    cmp -s h.$id.txt r.$id.txt || ok=0
    res="byte-identical"
  elif [[ "$rest" == *"-gtf"* ]]; then
    res=$(python3 cmp.py h.$id.txt r.$id.txt h.tss.txt refGene.gtf $( [[ "$rest" == *"-gid"* ]] && echo gid))
    [[ "$res" == *REAL* || "$res" == *header* || "$res" == *idset* ]] && ok=0
  else
    if cmp -s h.$id.txt r.$id.txt; then res="byte-identical"
    elif cmp -s <(sort h.$id.txt) <(sort r.$id.txt); then res="identical rows (tie order)"
    else ok=0; res="DIFF $(diff <(sort h.$id.txt) <(sort r.$id.txt) | grep -c '^<') rows"; fi
  fi
  if [ $ok = 1 ]; then pass=$((pass+1)); echo "ok   $id  $res"; else fail=$((fail+1)); echo "FAIL $id  $res"; fi
done < cases.txt
echo "passed $pass, failed $fail"
