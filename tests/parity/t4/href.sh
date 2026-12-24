#!/bin/bash
export PATH=$PATH:/home/user/reference/homer/bin
cd /home/user/reference/data/t4
mk(){ n=$1; shift; makeTagDirectory h.$n "$@" > h.$n.log 2>&1; }
mk chip chip.sam
mk input input.sam
mk histone histone.sam
mk keepone chip.sam -keepOne
mk keepall chip.sam -keepAll -tbp 1
mk mapq chip.sam -mapq 30 -fragLength 150 -flip
mk bed chip.bed -format bed
mk bed5 chip.bed -format bed -force5th
mk pe pe.sam
mk pesspe pe.sam -sspe -fragLength pe
mk read1 pe.sam -read1 -fragLength given
mk two chip.sam input.sam -single
mk rmsoft chip.sam -rmsoft -mis 1
mk omit chip.sam -omitSN -minlen 40 -maxlen 60
mk comb -d h.chip h.input
mk tot chip.sam -totalReads all
mk tot2 chip.sam -totalReads 1e6 -name myexp -precision 2
touch h.done
