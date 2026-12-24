#!/bin/bash
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t3
G=../hg38.fa
run(){ n=$1; shift; findMotifsGenome.pl tg.txt $G h.$n "$@" -p 4 -keepFiles > h.$n.log 2>&1; touch h.$n.done; }



run D -size 100 -bg bg.txt -cpg -len 10 -S 5
run E -size 200 -cpg -nomotif
run F -size 200 -nomotif -N 9000
# FASTA input straight into homer2
awk -F'\t' 'NR==FNR{g[$1]=$2;next} ($1 in g){f=(g[$1]==1)?"t.fa":"b.fa"; print ">"$1"\n"$2 > f}' ../t1/g5k.adj ../t1/seq.tsv
homer2 known -i t.fa -b b.fa -m ../t1/m40.motifs -p 4 > h.fa.known 2> h.fa.known.err
homer2 denovo -i t.fa -b b.fa -len 8 -S 5 -p 4 > h.fa.dn8 2> h.fa.dn8.err
homer2 known -i t.fa -b b.fa -m ../t1/m40.motifs -p 4 -nlen 2 -stat hypergeo > h.fa.known2 2> h.fa.known2.err
touch h.all.done
