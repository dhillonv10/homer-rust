#!/bin/bash
# Replicate tag directories for pcmp.sh: each simulated SAM of t4 split into
# two halves (alternate reads), tag directories and peak files made by HOMER.
cd /home/user/reference/data/t19; export PATH=$PATH:/home/user/reference/homer/bin
for s in chip input histone; do
  awk -v o1=$s.1.sam -v o2=$s.2.sam '/^@/{print > o1; print > o2; next} {n++; if (n%2) print > o1; else print > o2}' ../t4/$s.sam
  for k in 1 2; do makeTagDirectory $s$k $s.$k.sam > /dev/null 2>&1; done
done
rm -f *.sam
for d in chip1 chip2; do findPeaks $d -style factor -o auto > /dev/null 2>&1; done
for d in histone1 histone2; do findPeaks $d -style histone -o auto > /dev/null 2>&1; done
