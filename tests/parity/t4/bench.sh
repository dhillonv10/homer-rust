#!/bin/bash
# Time HOMER and homer-rs on every makeTagDirectory and findPeaks test case.
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t4
R=/home/user/homer-rs/target/release/homer-rs
: > bench.csv
grep "^mk " href.sh | while read -r _ n args; do
  rm -rf tm.h tm.r
  STATS=bench.csv python3 ../tm2.py "makeTagDirectory,$n,homer" /dev/null /dev/null makeTagDirectory tm.h $args
  STATS=bench.csv python3 ../tm2.py "makeTagDirectory,$n,homer-rs" /dev/null /dev/null $R makeTagDirectory tm.r $args
done
rm -rf tm.h tm.r
grep "^fp " hpk.sh | while read -r _ n args; do
  a=${args//pk\/h./pk\/tm.}
  STATS=bench.csv python3 ../tm2.py "findPeaks,$n,homer" /dev/null /dev/null findPeaks $a -o tm.out
  STATS=bench.csv python3 ../tm2.py "findPeaks,$n,homer-rs" /dev/null /dev/null $R findPeaks $a -o tm.out
done
rm -f tm.out pk/tm.*
echo done > bench.done
