#!/bin/bash
# homerTools (extract, freq, trim, barcodes, truseq, cluster, special uniqmap,
# decontaminate) and getMappableRegions: HOMER (hw/<id>) vs homer-rs (rw/<id>).
# cases.txt: <id> <program> <args>; program is homerTools or getMappableRegions.
# Each case runs in its own directory holding a copy of in/ (outputs written next
# to inputs land there); stdout goes to out.txt. Every file HOMER leaves in the
# case directory is compared byte for byte with homer-rs's (in/ inputs excluded).
# Timings: tm2.py -> stats.csv as "homerTools <sub>,<id>,homer|homer-rs" or
# "getMappableRegions,<id>,...". usage: cmp.sh [case ids]
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin HOMER=/home/user/reference/homer
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-$PWD/stats.csv}
T=$PWD; only=" $* "; pass=0; fail=0
[ -s in/r1.fastq ] || python3 gen.py
[ -s in/r1g.fastq.gz ] || gzip -nc in/r1.fastq > in/r1g.fastq.gz
setup() { rm -rf $1; mkdir -p $1; cp -r in $1/in; ln -s $T/big/*.fa $1/; }
while read -r id prog args; do
  [ -z "$id" ] || [[ $id == \#* ]] && continue
  [ "$only" != "  " ] && [[ ! "$only" =~ " $id " ]] && continue
  if [ $prog = homerTools ]; then label="homerTools ${args%% *}"; else label=$prog; fi
  a=${args//@T/$T}
  if ! { [ -f hw/$id/ok ] && [ "$(cat hw/$id/ok)" = "$a" ]; }; then
    setup hw/$id
    (cd hw/$id && python3 $T/../tm2.py "$label,$id,homer" out.txt log $prog $a > /dev/null)
    echo "$a" > hw/$id/ok
  fi
  setup rw/$id
  (cd rw/$id && python3 $T/../tm2.py "$label,$id,homer-rs" out.txt log $RS $prog $a > /dev/null)
  files=$(cd hw/$id && find . -type f ! -name log ! -name ok | sort)
  ok=1; nonempty=0; msg=""
  for f in $files; do
    if [[ $f == ./in/* ]] && cmp -s hw/$id/$f in/${f#./in/}; then continue; fi
    [ -s hw/$id/$f ] && nonempty=1
    cmp -s hw/$id/$f rw/$id/$f || { ok=0; msg="$msg ${f#./}"; }
  done
  extra=$(cd rw/$id && find . -type f ! -name log | sort | while read -r f; do
    [[ $f == ./in/* ]] && [ -e "$T/in/${f#./in/}" ] && continue; echo "$f"; done | comm -13 <(echo "$files") -)
  [ -n "$extra" ] && { ok=0; msg="$msg extra:$(echo $extra)"; }
  if [ $nonempty = 0 ]; then echo "FAIL $id HOMER produced no output"; fail=$((fail+1))
  elif [ $ok = 1 ]; then echo "ok   $id ($(wc -l < hw/$id/out.txt) lines)"; pass=$((pass+1))
  else echo "FAIL $id differs:$msg"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
