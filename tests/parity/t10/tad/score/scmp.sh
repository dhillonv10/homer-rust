#!/bin/bash
# findTADsAndLoops score: HOMER (hw/<id>) vs homer-rs (rw/<id>); every output file is
# compared byte for byte. stderr is compared after masking the per-run random temp-file
# prefix and the progress dots of analyzeHiC's "Calculating PE Tag Coverage:" line
# (HOMER prints one per chromosome in the tag directory); with -cpu > 1 the child
# processes' stderr interleaves, so it is compared as a multiset of non-space characters (dots dropped).
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t10/tad/score/stats.csv}
norm() { sed -E 's/0\.[0-9]{6,}\./RAND./g; s/Coverage:\.+/Coverage:./' "$1"; }
chars() { norm "$1" | tr -d '.[:space:]' | fold -w1 | sort | uniq -c; }
pass=0; fail=0
while read -r id args; do
  [ -z "$id" ] && continue
  if [ ! -f hw/$id/ok ]; then
    rm -rf hw/$id; mkdir -p hw/$id
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "findTADsAndLoops score,$id,homer" /dev/null log findTADsAndLoops.pl score $args >> ../../stats.out) && touch hw/$id/ok
  fi
  rm -rf rw/$id; mkdir -p rw/$id
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "findTADsAndLoops score,$id,homer-rs" /dev/null log $RS findTADsAndLoops score $args >> ../../stats.out)
  ok=1
  outs=$(cd hw/$id && ls | grep -v '^log$' | grep -v '^ok$')
  [ -n "$outs" ] || { ok=0; echo "  $id: HOMER produced no output"; }
  for f in $outs; do
    n=$(grep -vc '^#' hw/$id/$f)
    [ "$n" -gt 0 ] || { ok=0; echo "  $id: HOMER $f is empty"; }
    cmp -s hw/$id/$f rw/$id/$f || { ok=0; echo "  $id differs: $f"; }
  done
  [ "$(cd hw/$id && ls | grep -vc '^ok$')" = "$(cd rw/$id && ls | wc -l)" ] || { ok=0; echo "  $id file sets differ"; }
  if [[ " $args " == *" -cpu "* && ! " $args " == *" -cpu 1 "* ]]; then
    cmp -s <(chars hw/$id/log) <(chars rw/$id/log) || { ok=0; echo "  $id stderr differs (characters)"; }
  else
    cmp -s <(norm hw/$id/log) <(norm rw/$id/log) || { ok=0; echo "  $id stderr differs"; }
  fi
  sizes=$(cd hw/$id && for f in $outs; do echo -n "$f:$(grep -vc '^#' $f) "; done)
  if [ $ok = 1 ]; then echo "ok   $id ($sizes)"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
