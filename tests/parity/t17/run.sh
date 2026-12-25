#!/bin/bash
# DESeq2 as getDiffExpression.pl runs it (DESeq / results; vst and rlog with
# the design): homer-rs against R + DESeq2 1.42 on the simulated tables of
# sim.R. Every number within 1e-8 relative, NA in the same places.
cd "$(dirname "$0")"
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
pass=0; fail=0
for c in a b c d e f g h i j k l; do
  norm=""; [ -f $c.norm.txt ] && norm="-norm $c.norm.txt"
  for s in test vst rlog vstb; do
    [ $c = g ] && [ $s = rlog ] && continue
    st=$s; extra=""; [ $s = vstb ] && { st=vst; extra=-blind; }
    id=$c.$s
    if [ ! -f R.$id ] && [ ! -f R.$id.fail ]; then
      t0=$(date +%s.%N); $RS deseq2 $st $c.counts.txt $c.groups.txt $norm $extra -R R > R.$id 2>/dev/null || { rm -f R.$id; touch R.$id.fail; }; echo "$(date +%s.%N) - $t0" | bc > R.$id.time
    fi
    t0=$(date +%s.%N); $RS deseq2 $st $c.counts.txt $c.groups.txt $norm $extra > H.$id 2> H.$id.err; echo "$(date +%s.%N) - $t0" | bc > H.$id.time
    if [ -f R.$id.fail ]; then
      if [ -s H.$id ]; then echo "FAIL $id: R fails, homer-rs gave values"; fail=$((fail+1)); else echo "ok   $id (both fail: $(head -c 100 H.$id.err))"; pass=$((pass+1)); fi
    elif r=$(python3 cmp.py H.$id R.$id 1e-8); then echo "ok   $id $r"; pass=$((pass+1))
    else echo "FAIL $id $r $(head -c 200 H.$id.err)"; fail=$((fail+1)); fi
  done
done
echo "passed $pass, failed $fail"
