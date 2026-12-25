#!/bin/bash
# annotatePeaks -center / -multi: homer-rs against HOMER (row order is Perl hash order, so rows are sorted)
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t5; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
while read -r id rest; do
  [ -f h.$id.ok ] || { STATS=stats.homer.csv python3 ../tm2.py $id h.$id.txt h.$id.log annotatePeaks.pl $rest && touch h.$id.ok; }
  STATS=stats.rs3.csv python3 ../tm2.py $id r.$id.txt r.$id.log $R annotatePeaks $rest > /dev/null
  if { [[ "$rest" != *-hist* ]] && cmp -s <(sort h.$id.txt) <(sort r.$id.txt); } || cmp -s h.$id.txt r.$id.txt && true; then ok=$((ok+1)); echo "ok   $id ($(wc -l < h.$id.txt) rows)"
  else bad=$((bad+1)); echo "FAIL $id h=$(wc -l < h.$id.txt) r=$(wc -l < r.$id.txt) $(diff <(sort h.$id.txt) <(sort r.$id.txt) | head -3 | tr '\n' ' ')"; fi
done < ${1:-cases5.txt}
echo "passed $ok, failed $bad"
