#!/bin/bash
# analyzeRepeats.pl: GFF/GFF3 input, -gwasCatalog, HOMER's packaged rna/repeats/miRNA annotations
# and the remaining options, homer-rs against HOMER.
# usage: xcmp.sh [case ids]   (RS=homer-rs binary; HONLY=1 only makes HOMER's outputs)
# xcases.txt: <id> <check> <args>; outputs in xr/ (h./r.<id>.txt), checks by x/xcheck.py.
# Timings go to stats.x.csv as "analyzeRepeats,<case>,homer|homer-rs,...".
export PATH=$PATH:/home/user/reference/homer/bin HOMER=/home/user/reference/homer
cd /home/user/reference/data/t7; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
export STATS=stats.x.csv; only=" $* "; C=xcases.txt; T=../tm2.py; mkdir -p xr
# case IDs name the output files: no repeats, none shared with acmp.sh
ids=$(grep -v '^#' $C | cut -d' ' -f1)
dup=$(echo "$ids" | sort | uniq -d)
for c in $ids; do grep -q "^a [a-z] $c " acmp.sh && dup="$dup $c"; done
[ -n "${dup// /}" ] && { echo "case IDs used twice or by acmp.sh: $dup"; exit 1; }
[ -s x/gwas.txt ] || python3 x/gwassim.py > x/gwas.txt
while read -r id kind rest; do
  [ -z "$id" ] || [[ $id == \#* ]] && continue
  [ "$only" != "  " ] && [[ ! "$only" =~ " $id " ]] && continue
  if ! { [ -f xr/h.$id.ok ] && [ "$(cat xr/h.$id.ok)" = "$rest" ] && [ -s xr/h.$id.txt ]; }; then
    python3 $T analyzeRepeats,$id,homer xr/h.$id.txt xr/h.$id.log analyzeRepeats.pl $rest > /dev/null
    [ -s xr/h.$id.txt ] && echo "$rest" > xr/h.$id.ok
  fi
  if [ ! -s xr/h.$id.txt ]; then bad=$((bad+1)); echo "FAIL $id HOMER produced no output"; continue; fi
  [ -n "$HONLY" ] && continue
  python3 $T analyzeRepeats,$id,homer-rs xr/r.$id.txt xr/r.$id.log $R analyzeRepeats.pl $rest > /dev/null
  if res=$(python3 x/xcheck.py $kind xr/h.$id.txt xr/r.$id.txt); then ok=$((ok+1)); echo "ok   $id ($(wc -l < xr/h.$id.txt) lines, check $kind)"
  else bad=$((bad+1)); echo "FAIL $id h=$(wc -l < xr/h.$id.txt) r=$(wc -l < xr/r.$id.txt) $res"; fi
done < $C
echo "passed $ok, failed $bad"
