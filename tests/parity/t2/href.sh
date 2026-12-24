#!/bin/bash
# HOMER reference outputs on the 5k subset for the new options
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t2
S=../t1/seq.tsv; G=../t1/g5k.adj; M3=../t1/m3.motifs; M40=../t1/m40.motifs
run(){ name=$1; shift; "$@" > h.$name 2> h.$name.err; }
# de novo variants (-p 1 and -p 4 both deterministic given T rounding)
for L in 8 10 12 14 16 20; do
  homer2 denovo -s $S -g $G -len $L -S 8 -p 4 -o h.dn$L 2> h.dn$L.err
done
homer2 denovo -s $S -g $G -len 10 -S 8 -p 4 -olen 2 -oout h.olen2.oout -o h.olen2 2> h.olen2.err
homer2 denovo -s $S -g $G -len 10 -S 8 -p 4 -olen 3 -omax 5 -o h.olen3 2> h.olen3.err
homer2 denovo -s $S -g $G -len 8 -S 8 -p 1 -olen 1 -strand + -o h.olen1p 2> h.olen1p.err
homer2 denovo -s $S -g $G -len 10 -S 8 -p 4 -quickMask -o h.quick10 2> h.quick10.err
homer2 denovo -s $S -g $G -len 8 -S 12 -p 1 -quickMask -o h.quick8 2> h.quick8.err
homer2 denovo -s $S -g $G -len 12 -S 8 -p 4 -quickMask -nozoops -o h.quick12nz 2> h.quick12nz.err
homer2 denovo -s $S -g $G -len 10 -S 8 -p 4 -quickMask -olen 2 -strand + -o h.quick10olen 2> h.quick10olen.err
homer2 denovo -s $S -g $G -len 10 -S 6 -p 4 -quickMask -blen 3 -stat hypergeo -o h.quick10hyp 2> h.quick10hyp.err
homer2 denovo -s $S -g $G -len 10 -S 6 -p 4 -mis 1 -o h.mis1 2> h.mis1.err
homer2 denovo -s $S -g $G -len 14 -S 6 -p 4 -mis 3 -o h.mis3 2> h.mis3.err
homer2 denovo -s $S -g $G -len 13 -S 6 -p 4 -strand - -o h.neg13 2> h.neg13.err
# known / find / mask
run sr0.2 homer2 known -s $S -g $G -m $M40 -siteReduce 0.2 -mout h.sr0.2.mout -p 1
run sr0.05 homer2 known -s $S -g $G -m $M40 -siteReduce 0.05 -mout h.sr0.05.mout -p 4 -strand +
run mscore homer2 find -s $S -m $M3 -mscore -p 1
run mscoreoff homer2 find -s $S -m $M3 -mscore -p 1 -offset 0 -strand -
run mask homer2 mask -s $S -m $M3 -p 1
run maskp homer2 mask -s $S -m $M3 -p 1 -strand +
echo done > href.done
