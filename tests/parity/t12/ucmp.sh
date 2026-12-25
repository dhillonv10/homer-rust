#!/bin/bash
# makeUCSCfile: HOMER (hw/<id>) vs homer-rs (rw/<id>). Output compared byte for
# byte; gzipped files are compared decompressed. Without -color HOMER picks a
# random track color, so the color= field is masked in those cases.
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t12/stats.csv}
pass=0; fail=0
mask() { sed 's/ color=[0-9,]* / color=X /' "$1"; }
while read -r id args; do
  [ -z "$id" ] && continue
  if [ ! -f hw/$id/ok ]; then
    rm -rf hw/$id; mkdir -p hw/$id
    [[ " $args " == *" pe "* ]] && cp -r ../t4/h.pe hw/$id/pe
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "ucsc $id homer" out.txt log makeUCSCfile $args >> ../../stats.out) && touch hw/$id/ok
  fi
  rm -rf rw/$id; mkdir -p rw/$id
  [[ " $args " == *" pe "* ]] && cp -r ../t4/h.pe rw/$id/pe
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "ucsc $id homer-rs" out.txt log $RS makeUCSCfile $args >> ../../stats.out)
  ok=1
  for f in $(cd hw/$id && find . -name '*.gz' -o -name out.txt | sort); do
    a=hw/$id/$f; b=rw/$id/$f
    if [[ $f == *.gz ]]; then
      zcat hw/$id/$f > hw/$id/unzipped.tmp; zcat rw/$id/$f > rw/$id/unzipped.tmp 2>/dev/null
      a=hw/$id/unzipped.tmp; b=rw/$id/unzipped.tmp
    fi
    if [[ " $args " == *" -color "* ]]; then cmp -s $a $b || { ok=0; echo "  $id differs: $f"; }
    else cmp -s <(mask $a) <(mask $b) || { ok=0; echo "  $id differs: $f"; }; fi
    rm -f hw/$id/unzipped.tmp rw/$id/unzipped.tmp
  done
  n=$(cat hw/$id/out.txt | wc -l)
  if [ $ok = 1 ]; then echo "ok   $id ($n lines)"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
