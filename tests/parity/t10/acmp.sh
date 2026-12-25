#!/bin/bash
# analyzeHiC against HOMER: every case runs in its own copy of the tag
# directory (links to the tag files), so each one builds its background
# model; then once more in the same directory, reading the saved model.
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t10; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
prep() { rm -rf $1; mkdir -p $1; for f in $2/*; do ln -s $PWD/$f $1/; done; }
while read -r id dir args; do
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  if [ ! -f h.$id.ok ]; then
    ha=${args//INT/..\/..\/h.$id.int.txt}
    prep hw/$id/$dir $dir; ( cd hw/$id && STATS=../../stats.homer.csv python3 ../../../tm2.py $id ../../h.$id.txt ../../h.$id.log analyzeHiC $dir $ha > /dev/null
      analyzeHiC $dir ${ha//h.$id.int/h.$id.2.int} > ../../h.$id.2.txt 2> /dev/null ) && touch h.$id.ok
  fi
  prep rw/$id/$dir $dir
  ra=${args//INT/..\/..\/r.$id.int.txt}
  ( cd rw/$id && STATS=../../stats.rs.csv python3 ../../../tm2.py $id ../../r.$id.txt ../../r.$id.log $R analyzeHiC $dir $ra > /dev/null
    $R analyzeHiC $dir ${ra//r.$id.int/r.$id.2.int} > ../../r.$id.2.txt 2> /dev/null )
  res=""
  cmp -s h.$id.txt r.$id.txt || res="matrix differs ($(python3 mcmp.py h.$id.txt r.$id.txt | tail -1))"
  cmp -s h.$id.2.txt r.$id.2.txt || res="$res; matrix from saved model differs"
  for x in int 2.int; do
    [ -f h.$id.$x.txt ] && { cmp -s h.$id.$x.txt r.$id.$x.txt || res="$res; interactions ($x) differ"; }
  done
  for m in hw/$id/$dir/HiCbackground_*; do
    [ -f "$m" ] && { cmp -s $m rw/$id/$dir/$(basename $m) || res="$res; model differs"; }
  done
  if [ -z "$res" ]; then ok=$((ok+1)); echo "ok   $id"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < ${CASES:-cases.txt}
echo "passed $ok, failed $bad"
