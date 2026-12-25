#!/bin/bash
# Rust pipeline vs HOMER's findMotifsGenome.pl with a custom background
cd /home/user/reference/data/t3
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
cmpset(){ n=$1; d=h.$n
  awk -F'\t' 'NR==FNR{k[$1]=1;next} ($1 in k)' $d/group.adj $d/seq.tsv > $d/seq.used
  cmp -s $d/seq.used r.$n/seq.tsv && echo "ok   $n seq.tsv (same sequences, same order)" || echo "FAIL $n seq.tsv"
  sort $d/group.adj | cmp -s - <(sort r.$n/group.adj) && echo "ok   $n group.adj" || echo "FAIL $n group.adj"
  cmp -s $d/knownResults.txt r.$n/knownResults.txt && echo "ok   $n knownResults.txt" || echo "FAIL $n knownResults.txt"
  for f in $d/homerMotifs.motifs*; do cmp -s $f r.$n/$(basename $f) && echo "ok   $n $(basename $f)" || echo "FAIL $n $(basename $f)"; done
}
run(){ n=$1; shift; rm -rf r.$n; $R findMotifsGenome tg.txt ../hg38.fa r.$n "$@" -p 4 -keepFiles > r.$n.log 2>&1; cmpset $n; }
only=${1:-ABCD}
[[ $only == *A* ]] && run A -size 200 -bg bg.txt -len 8,10 -S 5
[[ $only == *B* ]] && run B -size given -bg bg.txt -len 8 -S 5
[[ $only == *C* ]] && run C -size -150,50 -bg bg.txt -mask -len 8 -S 5
[[ $only == *D* ]] && [ -f h.D.done ] && run D -size 100 -bg bg.txt -cpg -len 10 -S 5
