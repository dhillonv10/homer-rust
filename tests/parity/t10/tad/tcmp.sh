#!/bin/bash
# findTADsAndLoops find: HOMER (hw/<id>) vs homer-rs (rw/<id>); outputs compared sorted,
# since filterTADsAndLoops.pl writes in Perl hash order
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t10/tad/stats.csv}
pass=0; fail=0
while read -r id args; do
  [ -z "$id" ] && continue
  if [ ! -f hw/$id/ok ]; then
    rm -rf hw/$id; mkdir -p hw/$id
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "tad $id homer" /dev/null log findTADsAndLoops.pl find ../../hic $args -o o >> ../../stats.out) && touch hw/$id/ok
  fi
  rm -rf rw/$id; mkdir -p rw/$id
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "tad $id homer-rs" /dev/null log $RS findTADsAndLoops find ../../hic $args -o o >> ../../stats.out)
  ok=1
  for f in $(cd hw/$id && ls o.*); do
    cmp -s <(sort hw/$id/$f) <(sort rw/$id/$f) || { ok=0; echo "  $id differs: $f"; }
  done
  [ "$(cd hw/$id && ls o.* | wc -l)" = "$(cd rw/$id && ls o.* | wc -l)" ] || { ok=0; echo "  $id file sets differ"; }
  n=$(sort -u hw/$id/o.tad.2D.bed | grep -vc '^#'); l=$(grep -vc '^#' hw/$id/o.loop.2D.bed)
  if [ $ok = 1 ]; then echo "ok   $id ($n TADs, $l loops)"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
