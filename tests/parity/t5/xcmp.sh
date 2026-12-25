#!/bin/bash
# annotatePeaks: bedGraph/wiggle input (-bedGraph, -wig), -nuc/-di, -genomeOntology, motif
# outputs (-mbed/-mpeak, -mfasta, -matrix, -mlogic, -fm, -rm/-rmrevopp), -i/-pseudo, -local,
# -noblanks, -normLength, -dfile ...: homer-rs against HOMER.
# usage: xcmp.sh [case ids]   (CASES=cases11.txt, RS=homer-rs binary)
# cases11.txt: <id> <table|hist> <annotatePeaks args>; "X.<id>.<suffix>" in the args names
# an extra output (h./r. for HOMER/homer-rs), compared by suffix: .mlogic (sections as sets),
# .go (-genomeOntology directory, xcmp.py godir), .mx (-matrix prefix: its four files), else
# byte for byte. table: rows tie-equivalent (rows of equal score are in Perl hash order);
# hist: byte for byte. Timings go to stats.x.csv as "annotatePeaks,<case>,homer|homer-rs,...".
# bedGraph/wiggle inputs (x/) are made with HOMER's makeUCSCfile (wiggle: x/bg2wig.py).
export PATH=/home/user/reference/homer/bin:$PATH HOMER=/home/user/reference/homer
cd /home/user/reference/data/t5; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
export STATS=stats.x.csv; only=" $* "; C=${CASES:-cases11.txt}
# case IDs name the h./r. files, so they must not reuse another t5 suite's IDs (nor repeat)
dup=$(grep -v '^#' $C | cut -d' ' -f1 | sort | uniq -d)
for c in $(grep -v '^#' $C | cut -d' ' -f1); do grep -l "^$c " cases*.txt | grep -qv "^$C$" && dup="$dup $c"; done
[ -n "${dup// /}" ] && { echo "case IDs used twice or by other suites: $dup"; exit 1; }
if [ ! -s x/chip.bedGraph ]; then
  mkdir -p x
  makeUCSCfile ../t4/h.chip > x/chip.bedGraph 2> /dev/null
  makeUCSCfile ../t4/h.chip -strand - -neg -fragLength 1 > x/chipneg.bedGraph 2> /dev/null
  makeUCSCfile ../t4/h.input -res 200 -avg > x/input200.bedGraph 2> /dev/null
  python3 x/bg2wig.py var x/chip.bedGraph > x/chip.var.wig
  python3 x/bg2wig.py var x/chipneg.bedGraph > x/chipneg.var.wig
  python3 x/bg2wig.py fixed x/input200.bedGraph > x/input.fixed.wig
fi
TSS="pos:/home/user/reference/homer/data/genomes/hg38/hg38.tss pos:/home/user/reference/homer/data/promoters/human.pos"
while read -r id kind rest; do
  [ -z "$id" ] || [[ $id == \#* ]] && continue
  [ "$only" != "  " ] && [[ ! "$only" =~ " $id " ]] && continue
  h=${rest//X./h.}; r=${rest//X./r.}
  if ! { [ -f h.$id.ok ] && [ "$(cat h.$id.ok)" = "$h" ] && [ -s h.$id.txt ]; }; then
    rm -rf h.$id.go
    python3 ../tm2.py annotatePeaks,$id,homer h.$id.txt h.$id.log annotatePeaks.pl $h > /dev/null
    [ -s h.$id.txt ] && echo "$h" > h.$id.ok
  fi
  if [ ! -s h.$id.txt ]; then bad=$((bad+1)); echo "FAIL $id HOMER produced no output"; continue; fi
  rm -rf r.$id.go
  python3 ../tm2.py annotatePeaks,$id,homer-rs r.$id.txt r.$id.log $R annotatePeaks $r > /dev/null
  sed -i "1s/r\.$id\./h.$id./g" r.$id.txt
  if [ $kind = table ]; then res=$(python3 xcmp.py table h.$id.txt r.$id.txt $TSS)
  else res=$(python3 xcmp.py exact h.$id.txt r.$id.txt); fi
  for t in $rest; do
    [[ $t == X.$id.* ]] || continue
    f=${t#X.}
    case $f in
      *.mlogic) e=$(python3 xcmp.py mlogic h.$f r.$f) ;;
      *.go) e=$(python3 xcmp.py godir h.$f r.$f) ;;
      *.mx) e=ok; for s in stats.txt logPvalue.matrix.txt ratio.matrix.txt count.matrix.txt; do
              x=$(python3 xcmp.py exact h.$f.$s r.$f.$s); [[ $x == ok* ]] || e="$x"; done ;;
      *) e=$(python3 xcmp.py exact h.$f r.$f) ;;
    esac
    [[ $e == ok* ]] || res="$res; $f: $e"
  done
  if [[ "$res" == ok* && "$res" != *DIFF* ]]; then ok=$((ok+1)); echo "ok   $id $res"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < $C
echo "passed $ok, failed $bad"
