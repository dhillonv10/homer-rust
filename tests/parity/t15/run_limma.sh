#!/bin/bash
# run R and homer-rs on every limma case; compare
B=${RS:-/home/user/homer-rs/target/release/homer-rs}
cd /home/user/reference/data/t15/limma
for d in */; do d=${d%/}
  batch=0; head -1 $d/groups.txt | grep -q Batch && batch=1
  ../make_limma_R.sh $d/data.txt $d/groups.txt $d/r_out.txt $batch > $d/script.R
  t0=$(date +%s.%N); Rscript $d/script.R > $d/r.log 2>&1; t1=$(date +%s.%N)
  $B limma $d/data.txt $d/groups.txt > $d/rs_out.txt 2> $d/rs.log; t2=$(date +%s.%N)
  printf "%-18s R=%.2fs rs=%.3fs " $d $(echo "$t1 - $t0" | bc) $(echo "$t2 - $t1" | bc)
  if [ -s $d/r_out.txt ]; then python3 -I ../compare.py $d/r_out.txt $d/rs_out.txt; else echo "R failed: $(tail -2 $d/r.log | tr '\n' ' ') | rs: $(cat $d/rs.log)"; fi
done
