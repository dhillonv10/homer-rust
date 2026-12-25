#!/bin/bash
# makeBigWig.pl (HOMER, with UCSC's bedGraphToBigWig) vs homer-rs makeBigWig
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin:/home/user/reference/ucsc
export HOMER=/home/user/reference/homer
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
U=/home/user/reference/ucsc
export STATS=${STATS:-/home/user/reference/data/t12/stats.csv}
declare -A SRC=([chip]=../../t4/h.chip [gro]=../../t6/h.gro [mA]=../../t6/h.mA)
pass=0; fail=0
while read -r id d args; do
  [ -z "$id" ] && continue
  ok=1
  pre=0; [[ " $args " == *" PRE"* ]] && { pre=1; args=${args/ PRE/}; }
  for w in h r; do
    rm -rf $w$id; mkdir -p $w$id/www; cp -r ${SRC[$d]} $w$id/$d
    [ $pre = 1 ] && echo old > $w$id/www/$d.ucsc.bigWig
  done
  (cd h$id && python3 /home/user/reference/data/tm2.py "makebigwig $id homer" out.txt log makeBigWig.pl $d hg38 $args > /dev/null)
  (cd r$id && python3 /home/user/reference/data/tm2.py "makebigwig $id homer-rs" out.txt log $RS makeBigWig $d hg38 $args > /dev/null)
  cmp -s h$id/out.txt r$id/out.txt || { ok=0; echo "  $id stdout differs"; }
  # stderr: the script's own messages (makeUCSCfile progress lines aside)
  diff <(grep -v "^\s*Generating\|^\s*Creating\|^\s*Output\|^\s*Tag\|^\s*Total\|^\s*When\|^\s*Fragment\|^\s*Peak\|^\s*Library\|^$" h$id/log) \
       <(grep -v "^\s*Generating\|^\s*Creating\|^\s*Output\|^\s*Tag\|^\s*Total\|^\s*When\|^\s*Fragment\|^\s*Peak\|^\s*Library\|^$" r$id/log) > /dev/null || { ok=0; echo "  $id stderr differs"; }
  diff <(cd h$id && find . -type f | sort) <(cd r$id && find . -type f | sort) > /dev/null || { ok=0; echo "  $id file lists differ"; diff <(cd h$id && find . -type f | sort) <(cd r$id && find . -type f | sort) | head -5; }
  for f in $(cd h$id && find . -name '*.track.txt'); do cmp -s h$id/$f r$id/$f || { ok=0; echo "  $id $f differs"; }; done
  for f in $(cd h$id && find www -name '*bigWig*'); do
    if [ "$(head -c 3 h$id/$f)" = "old" ]; then cmp -s h$id/$f r$id/$f || { ok=0; echo "  $id $f differs"; }; continue; fi
    cmp -s <($U/bigWigToBedGraph h$id/$f /dev/stdout) <($U/bigWigToBedGraph r$id/$f /dev/stdout) || { ok=0; echo "  $id data differs: $f"; }
  done
  [ $id = B1 ] && [ -z "$(ls h$id/www)" ] && { ok=0; echo "  $id: HOMER made no bigWig"; }
  if [ $ok = 1 ]; then echo "ok   $id"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < mkcases.txt
echo "passed $pass, failed $fail"
