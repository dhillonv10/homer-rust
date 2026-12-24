#!/bin/bash
# annotatePeaks with HOMER's installed genome/organism packages
export PATH=/home/user/reference/homer/bin:$PATH HOMER=/home/user/reference/homer
cd /home/user/reference/data/t5; R=/home/user/homer-rs/target/release/homer-rs; ok=0; bad=0
while read -r id rest; do
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  h=${rest//X./h.}; r=${rest//X./r.}
  [ -f h.$id.ok ] || { STATS=stats.homer.csv python3 ../tm2.py $id h.$id.txt h.$id.log annotatePeaks.pl $h && touch h.$id.ok; }
  STATS=stats.rs7.csv python3 ../tm2.py $id r.$id.txt r.$id.log $R annotatePeaks $r > /dev/null
  if [[ "$rest" == *-gtf* ]]; then
    res=$(python3 cmp.py h.$id.txt r.$id.txt h.tss.txt refGene.gtf)
    [[ "$res" == *REAL* || "$res" == *header* || "$res" == *idset* ]] || res="ok $res"
  else res=$(python3 cmp7.py h.$id.txt r.$id.txt); fi
  [ -f h.$id.stats ] && { cmp -s h.$id.stats r.$id.stats || res="$res; stats differ"; }
  if [[ "$res" == ok* ]]; then ok=$((ok+1)); echo "ok   $id $res"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < cases7.txt
echo "passed $ok, failed $bad"
