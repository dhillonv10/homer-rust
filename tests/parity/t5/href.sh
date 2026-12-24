#!/bin/bash
# HOMER reference runs for annotatePeaks; timings go to stats.homer.csv
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t5
: > stats.homer.csv
while read -r id rest; do
  a=${rest//X./h.}
  STATS=stats.homer.csv python3 ../tm2.py $id h.$id.txt h.$id.log annotatePeaks.pl $a
done < cases.txt
echo done > h.done
