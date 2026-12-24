#!/bin/bash
# analyzeHiC against HOMER: every case runs in its own copy of the tag
# directory (links to the tag files), so each one builds its background
# model; then once more in the same directory, reading the saved model.
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t10; R=/home/user/homer-rs/target/release/homer-rs; ok=0; bad=0
prep() { rm -rf $1; mkdir -p $1; for f in $2/*; do ln -s $PWD/$f $1/; done; }
while read -r id dir args; do
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  if [ ! -f h.$id.ok ]; then
    prep hw/$id/$dir $dir; ( cd hw/$id && STATS=../../stats.homer.csv python3 ../../../tm2.py $id ../../h.$id.txt ../../h.$id.log analyzeHiC $dir $args > /dev/null
      analyzeHiC $dir $args > ../../h.$id.2.txt 2> /dev/null ) && touch h.$id.ok
  fi
  prep rw/$id/$dir $dir
  ( cd rw/$id && STATS=../../stats.rs.csv python3 ../../../tm2.py $id ../../r.$id.txt ../../r.$id.log $R analyzeHiC $dir $args > /dev/null
    $R analyzeHiC $dir $args > ../../r.$id.2.txt 2> /dev/null )
  res=""
  cmp -s h.$id.txt r.$id.txt || res="matrix differs ($(python3 mcmp.py h.$id.txt r.$id.txt | tail -1))"
  cmp -s h.$id.2.txt r.$id.2.txt || res="$res; matrix from saved model differs"
  for m in hw/$id/$dir/HiCbackground_*; do
    [ -f "$m" ] && { cmp -s $m rw/$id/$dir/$(basename $m) || res="$res; model differs"; }
  done
  if [ -z "$res" ]; then ok=$((ok+1)); echo "ok   $id"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < ${CASES:-cases.txt}
echo "passed $ok, failed $bad"
