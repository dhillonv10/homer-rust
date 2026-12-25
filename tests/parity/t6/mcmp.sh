#!/bin/bash
# methylation tag directories: homer-rs against HOMER (h.* made beforehand)
cd /home/user/reference/data/t6; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
m(){ n=$1; shift; rm -rf r.$n; $R makeTagDirectory r.$n "$@" > r.$n.log 2>&1; sed -i "s/^cmd=makeTagDirectory r\./cmd=makeTagDirectory h./" r.$n/tagInfo.txt; if diff -rq h.$n r.$n > r.$n.diff 2>&1; then ok=$((ok+1)); echo "ok   $n ($(ls h.$n | wc -l) files)"; else bad=$((bad+1)); echo "FAIL $n $(head -3 r.$n.diff)"; fi; }
m mA a.allc -format allC
m mB b.bismark -format bismark
m mC a.mcpg.bed -format mCpGbed -minCounts 5
m mD b.allc -format allC -mCcontext all -minCounts 0
m mE a.bismark b.bismark -format bismark -mCcontext CHG -minCounts 3
echo "passed $ok, failed $bad"
