#!/bin/bash
# compare homer-rs makeTagDirectory against HOMER reference directories h.*
cd /home/user/reference/data/t4
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
ok=0; bad=0
run(){ n=$1; shift; rm -rf r.$n; $R makeTagDirectory r.$n "$@" > r.$n.log 2>&1
  sed -i "s/^cmd=makeTagDirectory r\./cmd=makeTagDirectory h./" r.$n/tagInfo.txt 2>/dev/null
  if diff -rq h.$n r.$n > r.$n.diff 2>&1; then ok=$((ok+1)); echo "ok   $n ($(ls h.$n | wc -l) files)"; else bad=$((bad+1)); echo "FAIL $n: $(head -3 r.$n.diff | tr '\n' ' ')"; fi; }
run chip chip.sam
run input input.sam
run histone histone.sam
run keepone chip.sam -keepOne
run keepall chip.sam -keepAll -tbp 1
run mapq chip.sam -mapq 30 -fragLength 150 -flip
run bed chip.bed -format bed
run bed5 chip.bed -format bed -force5th
run pe pe.sam
run pesspe pe.sam -sspe -fragLength pe
run read1 pe.sam -read1 -fragLength given
run two chip.sam input.sam -single
run rmsoft chip.sam -rmsoft -mis 1
run omit chip.sam -omitSN -minlen 40 -maxlen 60
run comb -d h.chip h.input
run tot chip.sam -totalReads all
run tot2 chip.sam -totalReads 1e6 -name myexp -precision 2
run gc chip.sam -genome ../hg38.fa -checkGC
echo "passed $ok, failed $bad"
