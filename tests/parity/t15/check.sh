#!/bin/bash
# limma and edgeR (getDiffExpression.pl's R scripts) against homer-rs. A case
# passes with ids and order identical and every number within 1e-9
# relative (bad=0 in compare.py); most are byte-identical. Timings go to
# stats.csv as "edgeR|limma,<case>,R|homer-rs".
cd /home/user/reference/data/t15
o=$(./run_edger.sh 2>&1; ./run_limma.sh 2>&1)
echo "$o" > last.out
echo "$o" | awk '{c=$1; sub(/_.*/,"",c); r=$2; s=$3; sub(/R=/,"",r); sub(/s$/,"",r); sub(/rs=/,"",s); sub(/s$/,"",s); t=(substr($1,1,1)=="E")?"edgeR":"limma"; print t","$1",R,"r",0,0"; print t","$1",homer-rs,"s",0,0"}' > stats.csv
ok=$(echo "$o" | grep -c " bad=0 "); n=$(echo "$o" | grep -c .)
same=$(echo "$o" | grep -c "identical=True")
echo "passed $ok, failed $((n-ok)) ($same byte-identical)"
