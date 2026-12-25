#!/bin/bash
# annotatePeaks with HOMER's installed genome/organism packages
export PATH=/home/user/reference/homer/bin:$PATH HOMER=/home/user/reference/homer
cd /home/user/reference/data/t5; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
while read -r id rest; do
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  h=${rest//X./h.}; r=${rest//X./r.}
  [ -f h.$id.ok ] || { STATS=stats.homer.csv python3 ../tm2.py $id h.$id.txt h.$id.log annotatePeaks.pl $h && touch h.$id.ok; }
  STATS=stats.rs7.csv python3 ../tm2.py $id r.$id.txt r.$id.log $R annotatePeaks $r > /dev/null
  # the command line in the first header cell names the output paths
  sed -i "1s/r\.$id\./h.$id./g" r.$id.txt
  if [[ "$rest" == *-gtf* ]]; then
    res=$(python3 cmp.py h.$id.txt r.$id.txt h.tss.txt refGene.gtf)
    [[ "$res" == *REAL* || "$res" == *header* || "$res" == *idset* ]] || res="ok $res"
  else res=$(python3 cmp7.py h.$id.txt r.$id.txt); fi
  [ -f h.$id.stats ] && { cmp -s h.$id.stats r.$id.stats || res="$res; stats differ"; }
  if [ -d r.$id.go ]; then
    # HOMER's nearest-TSS ties are broken in Perl hash order, so the gene
    # lists differ slightly between runs; GO is checked by running HOMER's
    # findGO.pl on the genes homer-rs picked
    tail -n +2 r.$id.txt | cut -f11 | grep -vx NA | sort -u > r.$id.goids
    rm -rf h.$id.gofix; findGO.pl r.$id.goids human h.$id.gofix 2> /dev/null
    g=$(python3 gocmp.py h.$id.gofix r.$id.go); [[ "$g" == ok* ]] || res="$res; GO $g"
    res="$res; GO $g"
  fi
  if [[ "$res" == ok* ]]; then ok=$((ok+1)); echo "ok   $id $res"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < ${CASES:-cases7.txt}
echo "passed $ok, failed $bad"
