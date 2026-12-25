#!/bin/bash
# HOMER reference runs for the findMotifsGenome / homer2 option cases (t9/xcases.txt)
export PATH=$PATH:/home/user/reference/homer/bin HOMER=${HOMER:-/home/user/reference/homer}
cd /home/user/reference/data/t9/x
T=tg.txt; GEN=../../hg38.fa; B=../../t3/bg.txt; BB=bigbg.txt; M3=../../t1/m3.motifs; M40=../../t1/m40.motifs
S=../../t1/seq.tsv; GR=../../t1/g5k.adj
only=${1:-}
while read -r n tool args; do
  [ -n "$only" ] && [[ "$n" != $only ]] && continue
  [ -f h.$n.ok ] && [ -z "$only" ] && continue
  t=$T; [[ " $args " == *" -ref "* ]] && t=ids.txt  # -ref: the targets are a list of IDs
  rm -rf h.$n h.$n.oligos h.$n.ok; a=$(eval echo "${args//OUT/h.$n}")
  if [ $tool = homer2 ]; then
    STATS=../stats.x.csv python3 ../../tm2.py "homer2,$n,homer" /dev/null h.$n.log homer2 $a -s $S -g $GR -o h.$n
  else
    STATS=../stats.x.csv python3 ../../tm2.py "findMotifsGenome,$n,homer" /dev/null h.$n.log findMotifsGenome.pl $t $GEN h.$n $a
  fi
  [ -s h.$n ] && touch h.$n.ok
done < ../xcases.txt
echo done
