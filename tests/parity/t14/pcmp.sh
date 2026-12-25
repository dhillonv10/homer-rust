#!/bin/bash
# adjustPvalueMatrix.pl (R's p.adjust, or -homer) against homer-rs; outputs must be identical
cd /home/user/reference/data/t14; export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}; T=/home/user/reference/data/tm2.py
export STATS=/home/user/reference/data/t14/stats.csv
mkdir -p out; ok=0; bad=0
while read c a; do
  [ -z "$c" ] && continue
  [ -s out/h.$c.txt ] && grep -q "^adjustPvalueMatrix,$c,homer," $STATS 2>/dev/null || python3 $T "adjustPvalueMatrix,$c,homer" out/h.$c.txt out/h.$c.log adjustPvalueMatrix.pl $a > /dev/null
  python3 $T "adjustPvalueMatrix,$c,homer-rs" out/r.$c.txt out/r.$c.log $RS adjustPvalueMatrix $a > /dev/null
  if [ -s out/h.$c.txt ] && cmp -s out/h.$c.txt out/r.$c.txt && diff -q <(grep -v "^$" out/h.$c.log | grep -v "isn.t numeric\|^rm: cannot remove\|R version\|^>\|^\[\|Copyright\|Platform\|^R \|Type \|free software\|redistribute\|Natural language\|contributors\|citation\|demo()\|help\|q()\|collaborative" ) out/r.$c.log >/dev/null; then ok=$((ok+1)); else bad=$((bad+1)); echo "FAIL $c $a"; fi
done < cases.txt
echo "passed $ok, failed $bad"
