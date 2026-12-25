#!/bin/bash
# runHiCpca: HOMER (hw/<id>, R princomp) vs homer-rs with -rpath R (rw/<id>,
# byte-identical) and with its own PCA (nw/<id>, values within 1e-9)
cd "$(dirname "$0")"
export HOMER=/home/user/reference/homer
export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
H=/home/user/reference/data/t10/hic
export STATS=${STATS:-/home/user/reference/data/t11/stats.csv}
pass=0; fail=0
fresh(){ rm -rf $1; mkdir -p $1/hic; ln -s $H/*.tags.tsv $H/tagInfo.txt $1/hic/; }
while read -r id pre args; do
  [ -z "$id" ] && continue
  seeded=0; case "$args" in *-active*|*-inactive*|*-genome*) seeded=1;; esac
  if [ ! -f hw/$id/ok ]; then
    fresh hw/$id
    (cd hw/$id && python3 ../../../tm2.py "pca $id homer" /dev/null log runHiCpca.pl $pre hic $args >> ../../stats.out) && touch hw/$id/ok
  fi
  fresh rw/$id; fresh nw/$id
  (cd rw/$id && python3 ../../../tm2.py "pca $id homer-rs-R" /dev/null log $RS runHiCpca $pre hic $args -rpath R >> ../../stats.out)
  (cd nw/$id && python3 ../../../tm2.py "pca $id homer-rs" /dev/null log $RS runHiCpca $pre hic $args >> ../../stats.out)
  ok=1
  files=$(cd hw/$id && ls *.PC1.* hic/*.PC1.* hic/HiCbackground_* 2>/dev/null)
  [ -n "$files" ] || { ok=0; echo "  $id: HOMER wrote nothing"; }
  for f in $files; do
    cmp -s hw/$id/$f rw/$id/$f || { ok=0; echo "  $id R mode differs: $f"; }
    case $f in *HiCbackground*) cmp -s hw/$id/$f nw/$id/$f || { ok=0; echo "  $id model differs: $f"; };;
      *) python3 numcmp.py hw/$id/$f nw/$id/$f hw/$id/log || { ok=0; echo "  $id built-in PCA differs: $f"; };; esac
  done
  if [ $ok = 1 ]; then echo "ok   $id"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
# findHiCCompartments on HOMER's PC1 files; HOMER numbers domains in Perl
# hash order of the chromosomes, so the Domain-N column is left out
while read -r id src args; do
  [ -z "$id" ] && continue
  f=$(ls hw/$src/*.PC1.txt hw/$src/hic/*.PC1.txt 2>/dev/null | head -1)
  a=${args//BG/$(ls hw/P3/*.PC1.txt | head -1)}
  findHiCCompartments.pl $f $a > hw/c.$id.txt 2>/dev/null
  $RS findHiCCompartments $f $a > rw/c.$id.txt 2>/dev/null
  if cmp -s <(cut -f2- hw/c.$id.txt | sort) <(cut -f2- rw/c.$id.txt | sort) && \
     cmp -s <(cut -f1 hw/c.$id.txt | sed 's/-[0-9]*$//' | sort) <(cut -f1 rw/c.$id.txt | sed 's/-[0-9]*$//' | sort); then
    echo "ok   $id ($(wc -l < hw/c.$id.txt) lines)"; pass=$((pass+1))
  else echo "FAIL $id"; fail=$((fail+1)); fi
done < ccases.txt
echo "passed $pass, failed $fail"
