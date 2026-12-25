#!/bin/bash
# getDifferentialPeaksReplicates.pl against homer-rs: stdout by pcmp.py
# (DESeq2 tolerance as in t18), the script's own stderr lines identical
# (the commands it runs print their own; those are checked in their suites).
cd /home/user/reference/data/t19; export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}; T=/home/user/reference/data/tm2.py
export STATS=/home/user/reference/data/t19/stats.csv
ok=0; bad=0
own() { grep "^	Step\|^		Finding\|^	Using -style\|^	Using the following\|^		 \|^			\|^!!!\|^	!!!\|^		Using existing" "$1"; }
while read c a; do
  [ -z "$c" ] && continue; [ -n "$1" ] && [[ "$c" != $1* ]] && continue
  a=$(echo "$a" | sed -E 's#(^| )((chip|input|histone)[12])#\1../../../\2#g')
  mkdir -p out/$c/h out/$c/r
  if ! [ -s out/$c/h/stdout -o -s out/$c/h/stderr ] || [ "$(cat out/$c/args 2>/dev/null)" != "$a" ] || ! grep -q "^getDifferentialPeaksReplicates,$c,homer," $STATS 2>/dev/null; then
    rm -rf out/$c/h/*; (cd out/$c/h && python3 $T "getDifferentialPeaksReplicates,$c,homer" stdout stderr getDifferentialPeaksReplicates.pl $a > /dev/null); echo "$a" > out/$c/args
  fi
  rm -rf out/$c/r/*; (cd out/$c/r && python3 $T "getDifferentialPeaksReplicates,$c,homer-rs" stdout stderr $RS getDifferentialPeaksReplicates $a > /dev/null)
  why=""; r=""
  if [ -s out/$c/h/stdout ]; then r=$(python3 pcmp.py out/$c/h/stdout out/$c/r/stdout 1e-5) || why="stdout: $r"
  else [ -s out/$c/h/stderr ] || why="HOMER wrote nothing"; cmp -s out/$c/h/stdout out/$c/r/stdout || why="stdout"; fi
  diff -q <(own out/$c/h/stderr) <(own out/$c/r/stderr) > /dev/null || why="$why stderr"
  [ "$(ls out/$c/h | wc -l)" = "$(ls out/$c/r | wc -l)" ] || why="$why leftover files"
  if [ -z "$why" ]; then ok=$((ok+1)); echo "ok   $c $r"; else bad=$((bad+1)); echo "FAIL $c $why"; fi
done < cases.txt
echo "passed $ok, failed $bad"
