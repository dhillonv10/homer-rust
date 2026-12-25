#!/bin/bash
# analyzeHiC options beyond the contact matrices of acmp.sh (peak files, -ped,
# -compactionStats, -circos, -ifc, -washu, -loci, -boundary, -4C, -i, ...):
# HOMER (x/hw/<id>) vs homer-rs (x/rw/<id>). Every case runs in its own
# directory holding copies of the tag directories (links to the tag files, so
# background models are built there); every file a case writes, stdout and
# stderr are compared byte for byte.
# Arguments: P1..P4 = peak files x/p1.txt, x/p2.bed, x/p3.txt, x/p4.txt;
# INTF = x/int.txt (interactions from HOMER); SUB = the hicsub tag directory.
export PATH=/home/user/reference/homer/bin:$PATH
cd /home/user/reference/data/t10
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
STATS=${STATS:-/home/user/reference/data/t10/stats.x.csv}
ok=0; bad=0
prep() { rm -rf $1; mkdir -p $1; for d in hic hic1; do mkdir $1/$d; for f in $d/*; do ln -s $PWD/$f $1/$d/; done; done
  mkdir $1/hicsub; for f in x/hicsub/*; do ln -s $PWD/$f $1/hicsub/; done; }
sub() { local a=$1; a=${a//P1/../../p1.txt}; a=${a//P2/../../p2.bed}; a=${a//P3/../../p3.txt}; a=${a//P4/../../p4.txt}
  a=${a//INTF/../../int.txt}; a=${a//SUB/hicsub}; echo "$a"; }
files() { (cd $1 && find . -type f | sort); }
while read -r id dir args; do
  [ -z "$id" ] && continue
  [ -n "$1" ] && [[ ! " $* " =~ " $id " ]] && continue
  a=$(sub "$args")
  if [ ! -f x/h.$id.ok ]; then
    prep x/hw/$id
    (cd x/hw/$id && STATS=$STATS python3 ../../../../tm2.py "analyzeHiC,$id,homer" ../../h.$id.txt ../../h.$id.log analyzeHiC $dir $a > /dev/null) && touch x/h.$id.ok
  fi
  prep x/rw/$id
  (cd x/rw/$id && STATS=$STATS python3 ../../../../tm2.py "analyzeHiC,$id,homer-rs" ../../r.$id.txt ../../r.$id.log $RS analyzeHiC $dir $a > /dev/null)
  res=""
  hf=$(files x/hw/$id); rf=$(files x/rw/$id)
  if [[ " $args " == *" site "* ]]; then
    [ -s x/h.$id.log ] || res="HOMER wrote no message"
  else
    nonempty=0; [ -s x/h.$id.txt ] && nonempty=1
    for f in $hf; do [ -s x/hw/$id/$f ] && nonempty=1; done
    [ $nonempty = 1 ] || res="HOMER output is empty"
  fi
  [ "$hf" = "$rf" ] || res="$res; file sets differ"
  cmp -s x/h.$id.txt x/r.$id.txt || res="$res; stdout differs"
  cmp -s x/h.$id.log x/r.$id.log || res="$res; stderr differs"
  for f in $hf; do [ -f x/rw/$id/$f ] && { cmp -s x/hw/$id/$f x/rw/$id/$f || res="$res; $f differs"; }; done
  if [ -z "$res" ]; then ok=$((ok+1)); echo "ok   $id"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < ${CASES:-xcases.txt}
echo "passed $ok, failed $bad"
