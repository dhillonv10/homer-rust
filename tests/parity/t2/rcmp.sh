#!/bin/bash
# Rust vs HOMER reference on the 5k subset
cd /home/user/reference/data/t2
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
S=../t1/seq.tsv; G=../t1/g5k.adj; M3=../t1/m3.motifs; M40=../t1/m40.motifs
pass=0; fail=0
chk(){ if [ -f "$2" ] && cmp -s "$1" "$2"; then pass=$((pass+1)); echo "ok   $2"; else fail=$((fail+1)); echo "FAIL $2"; fi; }
dn(){ name=$1; shift; [ -f h.$name ] || { echo "skip $name (no reference yet)"; return; }; $R denovo -s $S -g $G "$@" -o r.$name 2> r.$name.err; chk r.$name h.$name; }
only=${1:-}
want(){ [ -z "$only" ] || [[ "$1" == $only ]]; }
for L in 8 10 12 14 16 20; do want dn$L && dn dn$L -len $L -S 8 -p 4; done
want olen2 && { dn olen2 -len 10 -S 8 -p 4 -olen 2 -oout r.olen2.oout; chk r.olen2.oout h.olen2.oout; }
want olen3 && dn olen3 -len 10 -S 8 -p 4 -olen 3 -omax 5
want olen1p && dn olen1p -len 8 -S 8 -p 1 -olen 1 -strand +
want quick10 && dn quick10 -len 10 -S 8 -p 4 -quickMask
want quick8 && dn quick8 -len 8 -S 12 -p 1 -quickMask
want quick12nz && dn quick12nz -len 12 -S 8 -p 4 -quickMask -nozoops
want quick10olen && dn quick10olen -len 10 -S 8 -p 4 -quickMask -olen 2 -strand +
want quick10hyp && dn quick10hyp -len 10 -S 6 -p 4 -quickMask -blen 3 -stat hypergeo
want mis1 && dn mis1 -len 10 -S 6 -p 4 -mis 1
want mis3 && dn mis3 -len 14 -S 6 -p 4 -mis 3
want neg13 && dn neg13 -len 13 -S 6 -p 4 -strand -
if [ -z "$only" ] || [ "$only" = known ]; then
[ -f h.sr0.2 ] && { $R known -s $S -g $G -m $M40 -siteReduce 0.2 -mout r.sr0.2.mout -p 4 > r.sr0.2 2>/dev/null; chk r.sr0.2 h.sr0.2; chk r.sr0.2.mout h.sr0.2.mout; }
[ -f h.sr0.05 ] && { $R known -s $S -g $G -m $M40 -siteReduce 0.05 -mout r.sr0.05.mout -p 4 -strand + > r.sr0.05 2>/dev/null; chk r.sr0.05 h.sr0.05; chk r.sr0.05.mout h.sr0.05.mout; }
[ -f h.mscore ] && { $R find -s $S -m $M3 -mscore -p 4 > r.mscore 2>/dev/null; chk r.mscore h.mscore; }
[ -f h.mscoreoff ] && { $R find -s $S -m $M3 -mscore -p 4 -offset 0 -strand - > r.mscoreoff 2>/dev/null; chk r.mscoreoff h.mscoreoff; }
[ -f h.mask ] && { $R mask -s $S -m $M3 -p 4 > r.mask 2>/dev/null; chk r.mask h.mask; }
[ -f h.maskp ] && { $R mask -s $S -m $M3 -p 4 -strand + > r.maskp 2>/dev/null; chk r.maskp h.maskp; }
fi
echo "passed $pass, failed $fail"
