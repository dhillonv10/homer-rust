#!/bin/bash
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t2
for L in 14 16; do /usr/bin/env bash -c "time homer2 denovo -s ../t1/seq.tsv -g g20k.adj -len $L -S 10 -p 4 -o h20.dn$L" > h20.dn$L.err 2>&1; done
homer2 denovo -s ../t1/seq.tsv -g g20k.adj -len 13 -S 10 -p 4 -mis 3 -o h20.mis3 > h20.mis3.err 2>&1
touch h20.done
