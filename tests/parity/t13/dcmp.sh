#!/bin/bash
# DESeq2 vst/rlog: homer-rs's own port against R + DESeq2 on simulated count
# tables. vst within 1e-9 of R; rlog within 1e-8 (its GLM stops at a 1e-4
# relative change in deviance, so last-bit rounding carries further); the
# same refusals. HOMER prints these values with 3 decimals.
cd "$(dirname "$0")"
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t13/stats.csv}
pass=0; fail=0
for c in c1 c2 c3 c4 c5 c6 c7 c8; do for m in vst rlog; do
  id=$c.$m
  [ -s h.$id ] || [ -f h.$id.fail ] || { python3 /home/user/reference/data/tm2.py "deseq2 $id R" h.$id /dev/null $RS deseq2 $m $c.txt -R R > /dev/null; [ -s h.$id ] || touch h.$id.fail; }
  python3 /home/user/reference/data/tm2.py "deseq2 $id homer-rs" r.$id r.$id.err $RS deseq2 $m $c.txt > /dev/null
  if [ -f h.$id.fail ]; then
    if [ -s r.$id ]; then echo "FAIL $id: R refuses, homer-rs gave values"; fail=$((fail+1)); else echo "ok   $id (both refuse)"; pass=$((pass+1)); fi
  elif r=$(python3 dcmp.py r.$id h.$id $([ $m = rlog ] && echo 1e-8 || echo 1e-9)); then echo "ok   $id $r"; pass=$((pass+1)); else echo "FAIL $id $r $(head -c 150 r.$id.err)"; fail=$((fail+1)); fi
done; done
echo "passed $pass, failed $fail"
