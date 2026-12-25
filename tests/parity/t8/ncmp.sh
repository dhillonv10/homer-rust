#!/bin/bash
# compare homer-rs GC / oligo normalization against HOMER (h.*)
cd /home/user/reference/data/t8
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
ok=0; bad=0
while read -r n args; do rm -rf r.$n
  STATS=stats.csv python3 ../tm2.py "makeTagDirectory,$n,homer-rs" /dev/null r.$n.log $R makeTagDirectory r.$n $args
  sed -i "s/^cmd=makeTagDirectory r\./cmd=makeTagDirectory h./" r.$n/tagInfo.txt 2>/dev/null
  if diff -rq h.$n r.$n > r.$n.diff 2>&1; then ok=$((ok+1)); echo "ok   $n ($(ls h.$n | wc -l) files)"; else bad=$((bad+1)); echo "FAIL $n: $(head -3 r.$n.diff | tr '\n' ' ')"; fi
done < ${1:-cases.txt}
echo "passed $ok, failed $bad"
