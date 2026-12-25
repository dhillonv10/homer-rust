#!/bin/bash
export HOMER=${HOMER:-/home/user/reference/homer}
# Run every homer-rs vs HOMER parity suite; write a one-line-per-suite summary.
#   checkall.sh [quick]   quick = skip the slow suites (GRO-seq, annotatePeaks)
D=/home/user/reference/data; S=$D/status.txt; cd $D
( cd /home/user/homer-rs && cargo build --release 2>&1 | grep -E "^error" ) && { echo "BUILD FAILED" > $S; exit 1; }
{
echo "checked $(date -u +%FT%TZ) at $(cd /home/user/homer-rs && git rev-parse --short HEAD)$(cd /home/user/homer-rs && git diff --quiet || echo '+dirty')"
run(){ printf '%-28s %s\n' "$1" "$(bash $D/$1 ${2:-} 2>&1 | tail -1)"; }
run t4/rcmp.sh; run t4/pkcmp.sh; run t4/dcmp.sh; run t4/mcmp.sh
run t6/mcmp.sh; run t6/mpk.sh; run t7/acmp.sh; run t7/xcmp.sh; run t5/ccmp.sh; run t5/pcmp.sh; run t5/rcmp5.sh; run t5/vcmp.sh; run t5/gcmp7.sh; run t5/gacmp.sh; run t5/xcmp.sh; run t10/acmp.sh; run t10/xcmp.sh; run t10/tad/tcmp.sh; run t10/tad/score/scmp.sh; run t11/pcmp.sh; run t11/xcmp.sh; run t9/xcmp.sh; run t12/ucmp.sh; run t12/conv/vcmp.sh; run t12/bw/bcmp.sh; run t12/bw/mbw.sh; run t12/bw/mkb.sh; run t13/dcmp.sh; run t5/dqcmp.sh; run t14/pcmp.sh; run t16/cmp.sh; run t15/check.sh; run t17/run.sh; run t18/dcmp.sh; run t19/pcmp.sh; run t20/cmp.sh; run t21/cmp.sh; run t22/cmp.sh; run t23/cmp.sh; printf '%-28s %s\n' 't5 -go' "$(CASES=cases8.txt bash $D/t5/gcmp7.sh 2>&1 | tail -1)"; printf '%-28s %s\n' 't5 -cons' "$(CASES=cases9.txt bash $D/t5/gcmp7.sh 2>&1 | tail -1)"
# normalization and Hi-C: only cases whose HOMER reference is finished
# (t8 o5 is left out: HOMER runs out of memory on it, see t8/o5.note)
for d in t8 t9; do
  : > $d/ready.txt.tmp
  for f in $d/cases*.txt $( [ $d = t8 ] && echo $d/c_rest2.txt ); do while read -r n a; do [ -f $d/h.$n.ok ] && [ "$d/$n" != t8/o5 ] && echo "$n $a" >> $d/ready.txt.tmp; done < $f; done
  sort -u -k1,1 $d/ready.txt.tmp > $d/ready.txt; rm $d/ready.txt.tmp
  printf '%-28s %s (of %s cases)\n' "$d ready cases" "$(bash $d/$( [ $d = t8 ] && echo ncmp.sh || echo hcmp.sh) ready.txt 2>&1 | tail -1)" "$(cat $d/cases*.txt $( [ $d = t8 ] && echo $d/c_rest2.txt ) | sort -u -k1,1 | grep -c .)"
done
if [ "$1" != quick ]; then run t6/gcmp.sh; run t5/rcmp.sh; fi
( cd /home/user/homer-rs && cargo test --release 2>&1 | grep "^test result" | head -1 | sed 's/^/cargo test: /' )
} > $S.tmp 2>&1
mv $S.tmp $S; cat $S
