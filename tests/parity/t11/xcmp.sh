#!/bin/bash
# runHiCpca options beyond pcmp.sh (-customRegions, -cluster/-minp, -sub):
# HOMER (x/hw/<id>) vs homer-rs (x/rw/<id>, with -rpath R so the PCA is
# byte-identical). Each case runs in its own directory with links to the tag
# files (the background model is built there). Every file HOMER writes is
# compared byte for byte, except that
#  - HOMER names its leftover -cluster domain files <Perl rand()><chr>.cluster.txt
#    and names that temporary in their track line: the random prefix is
#    replaced by RAND in names and contents;
#  - cluster2bed.pl colors each cluster at random: colors are replaced by the
#    order in which they first appear.
# Cases marked "err" (HOMER's unfinished -sub) expect homer-rs to refuse the
# option with an error (non-zero exit, "not available" message) and write no
# subPC1 files; HOMER's own output is kept for reference.
# Arguments: REG = x/regions.txt (peak file), REGB = x/regions.bed (BED).
# Usage: xcmp.sh [case ids...]
cd "$(dirname "$0")"
export HOMER=/home/user/reference/homer
export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t11/stats.x.csv}
T=/home/user/reference/data/t10
pass=0; fail=0
fresh(){ rm -rf $1; mkdir -p $1/$2; ln -s $T/$2/*.tags.tsv $T/$2/tagInfo.txt $(ls $T/$2/HiCbackground_* 2>/dev/null) $1/$2/; }
sub(){ local a=$1; a=${a//REGB/../../regions.bed}; a=${a//REG/../../regions.txt}; echo "$a"; }
# normalized copy of a case directory's files: <name>\t<md5> per file
norm(){ (cd $1 && for f in $(find . -type f ! -name log ! -name out ! -name ok | sort); do
  g=$(echo "$f" | sed -E 's#^\./0\.[0-9]+(e-[0-9]+)?#./RAND#')
  printf '%s\t' "$g"
  case "$f" in *.cluster.txt) sed -E 's/from 0\.[0-9]+(e-[0-9]+)?/from RAND/' "$f" | python3 -c '
import sys
m={}
for l in sys.stdin:
    c=l.rstrip("\n").split("\t")
    if len(c)==9: c[8]=str(m.setdefault(c[8],len(m)))
    print("\t".join(c))' | md5sum | cut -d" " -f1;;
  *) md5sum < "$f" | cut -d" " -f1;; esac
done | sort); }
while read -r id kind dirn pre args; do
  [ -z "$id" ] && continue
  case "$id" in \#*) continue;; esac
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  a=$(sub "$args")
  if [ ! -f x/hw/$id/ok ]; then
    fresh x/hw/$id $dirn
    (cd x/hw/$id && python3 ../../../../tm2.py "runHiCpca,$id,homer" out log runHiCpca.pl $pre $dirn $a > /dev/null) && touch x/hw/$id/ok
  fi
  fresh x/rw/$id $dirn
  rr=""; [ $kind = err ] || rr="-rpath R"
  (cd x/rw/$id && python3 ../../../../tm2.py "runHiCpca,$id,homer-rs" out log $RS runHiCpca $pre $dirn $a $rr > /dev/null)
  rc=$(tail -1 $STATS | cut -d, -f6)
  res=""
  hn=$(norm x/hw/$id); rn=$(norm x/rw/$id)
  if [ $kind = err ]; then
    [ "$rc" != 0 ] || res="$res; homer-rs did not fail"
    grep -q "not available" x/rw/$id/log || res="$res; no error message"
    ls x/rw/$id | grep -q subPC1 && res="$res; homer-rs wrote subPC1 files"
    ls x/hw/$id | grep -q subPC1 || res="$res; HOMER wrote no subPC1 file"
  else
    [ -n "$(echo "$hn" | grep -v $'\t'd41d8cd98f00b204e9800998ecf8427e)" ] || res="HOMER output is empty"
    echo "$hn" | grep -q 'PC1.txt' || res="$res; HOMER wrote no PC1.txt"
    [ "$(echo "$hn" | cut -f1)" = "$(echo "$rn" | cut -f1)" ] || res="$res; file sets differ"
    for f in $(diff <(echo "$hn") <(echo "$rn") | grep '^<' | cut -c3- | cut -f1); do res="$res; $f differs"; done
  fi
  if [ -z "$res" ]; then pass=$((pass+1)); echo "ok   $id"; else fail=$((fail+1)); echo "FAIL $id $res"; fi
done < ${CASES:-xcases.txt}
echo "passed $pass, failed $fail"
