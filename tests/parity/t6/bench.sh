#!/bin/bash
# Time HOMER and homer-rs on the newer findPeaks and makeTagDirectory cases:
# input/exclude peaks and mappability (t4), GRO-seq and methylation (t6).
export PATH=$PATH:/home/user/reference/homer/bin
R=/home/user/homer-rs/target/release/homer-rs; T=/home/user/reference/data/tm2.py
S=/home/user/reference/data/t6/bench2.csv; : > $S
t(){ cmd=$1; n=$2; shift 2
  STATS=$S python3 $T "$cmd,$n,homer" /dev/null /dev/null $cmd "$@"
  STATS=$S python3 $T "$cmd,$n,homer-rs" /dev/null /dev/null $R $cmd "$@"; }
cd /home/user/reference/data/t4
grep -E "^want [XU][0-9] && fp " pkcmp.sh | while read -r _ _ _ _ n args; do t findPeaks $n $args -o tm.out; done
cd /home/user/reference/data/t6
grep -E "^g [ABCM][0-9]? " gcmp.sh mpk.sh | sed 's/^[a-z.]*:g //' | while read -r n args; do t findPeaks $n-$(echo $args | grep -q groseq && echo gro || echo mC) $args -o tm.out; done
grep -E "^m m[A-E] " mcmp.sh | while read -r _ n args; do rm -rf tm.dir; t makeTagDirectory $n tm.dir $args; done
rm -rf tm.dir tm.out ../t4/tm.out tm.gtf
echo done > bench2.done
