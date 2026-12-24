#!/bin/bash
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t4
mkdir -p pk
fp(){ n=$1; shift; findPeaks "$@" -o pk/h.$n.txt > pk/h.$n.log 2>&1; }
fp A h.chip -style factor
fp B h.chip -style factor -i h.input
fp C h.histone -style histone -i h.input
fp D h.histone -style histone
fp E h.chip -i h.input -strand separate
fp F h.chip -i h.input -size 300 -minDist 500 -fdr 0.01 -F 2 -L 2 -C 0 -tbp 2
fp G h.chip -style factor -poisson 1e-5 -i h.input -fragLength 150 -inputFragLength 100
fp H h.histone -region -size 1000 -minDist 2500 -i h.input
fp I h.chip -style dnase -i h.input
fp J h.histone -style atac
fp K h.histone -style super -i h.input -typical pk/h.K.typical.txt
fp L h.histone -style superhistone -i h.input
fp M h.chip -style clip -i h.input
fp N h.chip -tagThreshold 25 -L 0 -C 0
fp O h.chip -style factor -ntagThreshold 100 -i h.input -P 1e-6 -LP 1e-3 -inputSize 1000 -localSize 5000
fp P h.two -style factor
fp Q h.chip -style tss -i h.input
fp R h.histone -nfr -i h.input
fp S h.histone -style damid -i h.input
fp T h.chip -center -gsize 3e9 -norm 1e6 -i h.input -rev
fp U h.keepall -style factor -i h.input -tbp 0 -inputtbp 1
fp V h.pe -style factor
fp W h.bed5 -style histone -size 300 -minDist 600 -regionRes 2
touch pk/h.done
