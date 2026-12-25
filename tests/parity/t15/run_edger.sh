#!/bin/bash
# run R and homer-rs on every edgeR case; compare
B=${RS:-/home/user/homer-rs/target/release/homer-rs}
cd /home/user/reference/data/t15/edger
for d in ${@:-*/}; do d=${d%/}
  batch=0; head -1 $d/groups.txt | grep -q Batch && batch=1
  rep=1; disp=0.05; extra=""
  if [ -f $d/disp.txt ]; then rep=0; disp=$(cat $d/disp.txt); extra="-dispersion $disp"; fi
  norm=-; [ -f $d/norm.txt ] && { norm=$d/norm.txt; extra="$extra -norm $norm"; }
  ../make_edger_R.sh $d/counts.txt $d/groups.txt $d/r_out.txt $norm $batch $rep $disp > $d/script.R
  t0=$(date +%s.%N); Rscript $d/script.R > $d/r.log 2>&1; t1=$(date +%s.%N)
  $B edger $d/counts.txt $d/groups.txt $extra > $d/rs_out.txt 2> $d/rs.log; t2=$(date +%s.%N)
  rd=$(grep -A1 "Dispersion =" $d/r.log | tail -1); sd=$(grep -A1 "Dispersion =" $d/rs.log | tail -1)
  printf "%-16s R=%.2fs rs=%.3fs disp R=%s rs=%s " $d $(echo "$t1 - $t0" | bc) $(echo "$t2 - $t1" | bc) "$rd" "$sd"
  if [ -s $d/r_out.txt ]; then python3 -I ../compare.py $d/r_out.txt $d/rs_out.txt; else echo "R failed: $(tail -2 $d/r.log | tr '\n' ' ') | rs: $(cat $d/rs.log)"; fi
done
