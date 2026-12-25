#!/bin/bash
# compare homer-rs findPeaks with the HOMER outputs in pk/h.*.txt
cd /home/user/reference/data/t4
R=${RS:-/home/user/homer-rs/target/release/homer-rs}
ok=0; bad=0
fp(){ n=$1; shift; $R findPeaks "$@" -o pk/r.$n.txt > pk/r.$n.log 2>&1
  sed -i "s#-o pk/r\.$n\.txt#-o pk/h.$n.txt#; s#pk/r\.$n\.typical#pk/h.$n.typical#" pk/r.$n.txt
  if cmp -s pk/h.$n.txt pk/r.$n.txt; then ok=$((ok+1)); echo "ok   $n ($(grep -vc '^#' pk/h.$n.txt) peaks)"; else bad=$((bad+1)); echo "FAIL $n: $(diff pk/h.$n.txt pk/r.$n.txt | wc -l) diff lines, h=$(grep -vc '^#' pk/h.$n.txt) r=$(grep -vc '^#' pk/r.$n.txt)"; fi; }
sel="$1"
want(){ [ -z "$sel" ] || [[ "$sel" == *"$1"* ]]; }
want A && fp A h.chip -style factor
want B && fp B h.chip -style factor -i h.input
want C && fp C h.histone -style histone -i h.input
want D && fp D h.histone -style histone
want E && fp E h.chip -i h.input -strand separate
want F && fp F h.chip -i h.input -size 300 -minDist 500 -fdr 0.01 -F 2 -L 2 -C 0 -tbp 2
want G && fp G h.chip -style factor -poisson 1e-5 -i h.input -fragLength 150 -inputFragLength 100
want H && fp H h.histone -region -size 1000 -minDist 2500 -i h.input
want I && fp I h.chip -style dnase -i h.input
want J && fp J h.histone -style atac
want K && fp K h.histone -style super -i h.input -typical pk/r.K.typical.txt
want L && fp L h.histone -style superhistone -i h.input
want M && fp M h.chip -style clip -i h.input
want N && fp N h.chip -tagThreshold 25 -L 0 -C 0
want O && fp O h.chip -style factor -ntagThreshold 100 -i h.input -P 1e-6 -LP 1e-3 -inputSize 1000 -localSize 5000
want P && fp P h.two -style factor
want Q && fp Q h.chip -style tss -i h.input
want R && fp R h.histone -nfr -i h.input
want S && fp S h.histone -style damid -i h.input
want T && fp T h.chip -center -gsize 3e9 -norm 1e6 -i h.input -rev
want U && fp U h.keepall -style factor -i h.input -tbp 0 -inputtbp 1
want V && fp V h.pe -style factor
want W && fp W h.bed5 -style histone -size 300 -minDist 600 -regionRes 2
want X1 && fp X1 h.histone -style super -i h.input -inputPeaks pk/h.D.txt
want X2 && fp X2 h.histone -style super -i h.input -excludePeaks excl2.bed
want X3 && fp X3 h.chip -style factor -i h.input -excludePeaks excl.bed
want X4 && fp X4 h.chip -style factor -inputPeaks pk/h.B.txt -excludePeaks excl.bed
want X5 && fp X5 h.histone -style histone -inputPeaks excl2.bed
want X6 && fp X6 h.histone -style super -inputPeaks pk/h.C.txt -excludePeaks excl2.bed -strand separate
want U1 && fp U1 h.chip -style factor -i h.input -uniqmap ../umap
want U2 && fp U2 h.histone -style histone -uniqmap ../umap -gsize 1e9
echo "passed $ok, failed $bad"
