#!/bin/bash
# HOMER reference directories for GC / oligo normalization
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t9
while read -r n args; do rm -rf h.$n
  STATS=stats.csv python3 ../tm2.py "makeTagDirectory,$n,homer" /dev/null h.$n.log makeTagDirectory h.$n $args
done < ${1:-cases.txt}
echo done > href.done
