#!/bin/bash
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t5
while [ ! -f h.done ]; do sleep 5; done
while read -r id rest; do
  a=${rest//X./h.}
  STATS=stats.homer.csv python3 ../tm2.py $id h.$id.txt h.$id.log annotatePeaks.pl $a
done < cases2.txt
cat cases2.txt >> cases.txt
echo done > h2.done
