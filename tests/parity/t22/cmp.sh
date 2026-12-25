#!/bin/bash
# getTSSfromReads.pl, findcsRNATSS.pl, annotateTranscripts.pl: HOMER (hw/<id>) vs homer-rs (rw/<id>).
# cases.txt: <id> <mode> <script> <args...>   ($IN = input directory, $GRO = GRO-seq tag directory)
#   mode tss    getTSSfromReads: stdout compared without the hash-order TSS-<n> IDs and sorted;
#               stderr byte for byte except "TotalReads" (a sum in hash order: 10 significant digits)
#   mode tmp    getTSSfromReads -p: the rand()-named .tmp peak file by content; stderr byte for byte
#   mode csrna  findcsRNATSS: <prefix>.tss.txt/.alltss.txt by tsscmp.py (rows matched by ID; nearest-TSS
#               isoform ties); every other file byte for byte (stats.txt without "Random number used");
#               stderr: the script's own lines (the stats echo and threshold messages); the
#               metagene file (-metagene) by numcmp.py: its header names a rand() temporary file
#               (masked) and annotatePeaks.pl -hist's port differs in the 15th digit of some bins
#   mode at     annotateTranscripts: atcmp.py (hash-order ties, see there); stdout, ucsc.txt, stderr
#   mode err    stdout and stderr byte for byte (usage / error cases)
# The files left in the run directory must match by name (temporary *.tmp by count).
# A case only passes if HOMER produced output (stdout or the checked file; stderr for err).
# Inputs in in/ are simulated by sim.py (csRNA/input/RNA-seq 5' ends around refGene TSSs on
# chr19/21/22, made into tag directories with HOMER's makeTagDirectory); GRO-seq transcripts are
# findPeaks -style groseq output of t6.
# TWICE=1 also runs HOMER a second time (hw2/<id>) and checks it against the first run with the same
# comparison (to confirm that what is accepted as a tie is one in HOMER itself).
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
export HOMER=${HOMER:-/home/user/reference/homer}
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t22/stats.csv}
IN=$PWD/in
GRO=/home/user/reference/data/t6/h.gro
GENOME=$HOMER/data/genomes/hg38/hg38
pass=0; fail=0
declare -A sp sf
only=${1:-}
tr10() { awk '/^\tTotalReads: /{printf "\tTotalReads: %.10g\n", $2; next} {print}' "$1"; }
csown() { awk '/^cmd = /{s=1} s||/^\t(MaxDiff|MinP|Threshold|Using the default|Difference in distributions|!!!Warning|\tSometimes|Total tpfpdata|tp=|tpregions)|^Warning - |^!!! could not find|^Illegal division/' "$1" | sed -e 's/^Random number used: .*/Random number used: X/' -e 's/[0-9.e-]*\.\(tp\|fp\)Regions/X.\1Regions/g'; }
compare() { # <mode> <dir A> <dir B> -> sets why
  local m=$1 a=$2 b=$3
  case $m in
    err) cmp -s $a/err.txt $b/err.txt || why="$why stderr"; cmp -s $a/out.txt $b/out.txt || why="$why stdout" ;;
    tss) cmp -s <(cut -f2- $a/out.txt | sort) <(cut -f2- $b/out.txt | sort) || why="$why stdout(sorted)"
         cmp -s <(tr10 $a/err.txt) <(tr10 $b/err.txt) || why="$why stderr" ;;
    tmp) cmp -s <(cat $a/*.tmp 2>/dev/null) <(cat $b/*.tmp 2>/dev/null) || why="$why tmp-file"
         cmp -s $a/err.txt $b/err.txt || why="$why stderr"; cmp -s $a/out.txt $b/out.txt || why="$why stdout" ;;
    csrna) cmp -s <(csown $a/err.txt) <(csown $b/err.txt) || why="$why stderr"
         cmp -s $a/out.txt $b/out.txt || why="$why stdout"
         for f in $(cd $a && ls | grep -v -e '^out.txt$' -e '^err.txt$' -e '^ok$' -e '^args$' -e '\.tmp$'); do
           case $f in
             *.tss.txt|*.alltss.txt) r=$(python3 tsscmp.py $TSSREF $a/$f $b/$f) || why="$why $f($r)"; info="$info $f:${r#same }" ;;
             *.metagene.txt) r=$(python3 numcmp.py $a/$f $b/$f) || why="$why $f($r)"; info="$info $f:$r" ;;
             *.stats.txt) cmp -s <(sed 's/^Random number used: .*//' $a/$f) <(sed 's/^Random number used: .*//' $b/$f 2>/dev/null) || why="$why $f" ;;
             *) cmp -s <(sed 's/[0-9.e-]*\.[0-9]\.tmp/X.tmp/g' $a/$f) <(sed 's/[0-9.e-]*\.[0-9]\.tmp/X.tmp/g' $b/$f 2>/dev/null) || why="$why $f" ;;
           esac
         done ;;
    at) r=$(python3 atcmp.py $GENOME $a $b ${ATARGS:-}) || why="$why ($r)"; info=" ${r#same }" ;;
  esac
  local hf rf
  hf=$(cd $a && ls | grep -v -e '^out.txt$' -e '^err.txt$' -e '^ok$' -e '^args$' -e '\.tmp$')
  rf=$(cd $b && ls | grep -v -e '^out.txt$' -e '^err.txt$' -e '^ok$' -e '^args$' -e '\.tmp$')
  [ "$hf" = "$rf" ] || why="$why file-list"
  [ "$(ls $a | grep -c '\.tmp$')" = "$(ls $b | grep -c '\.tmp$')" ] || why="$why tmp-count"
}
while read -r id mode script args; do
  [ -z "$id" ] && continue; [[ $id == \#* ]] && continue
  [ -n "$only" ] && [[ $id != $only* ]] && continue
  args=${args//\$IN/$IN}; args=${args//\$GRO/$GRO}
  name=${script%.pl}
  TSSREF=$GENOME.tss; [[ $args == *-gtf* ]] && TSSREF=$IN/refGene.c3.gtf
  ATARGS=""; [[ $args == *-repeatSize* ]] && ATARGS="$(sed 's/.*-repeatSize \([^ ]*\).*/\1/' <<< "$args")"
  if [ ! -f hw/$id/ok ] || [ "$(cat hw/$id/args 2>/dev/null)" != "$script $args" ]; then
    rm -rf hw/$id; mkdir -p hw/$id
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer" out.txt err.txt $script $args >> ../../stats.out) && touch hw/$id/ok && echo "$script $args" > hw/$id/args
  fi
  rm -rf rw/$id; mkdir -p rw/$id
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer-rs" out.txt err.txt $RS $script $args >> ../../stats.out)
  why=""; info=""
  case $mode in
    err) [ -s hw/$id/err.txt ] || why="$why empty-homer-stderr" ;;
    tmp) [ -s "$(ls hw/$id/*.tmp 2>/dev/null | head -1)" ] || why="$why empty-homer-output" ;;
    csrna) [ "$(cat hw/$id/*.tss.txt 2>/dev/null | wc -l)" -gt 1 ] || why="$why empty-homer-output" ;;
    *) [ -s hw/$id/out.txt ] || why="$why empty-homer-output" ;;
  esac
  compare $mode hw/$id rw/$id
  if [ "${TWICE:-}" = 1 ]; then
    rm -rf hw2/$id; mkdir -p hw2/$id
    (cd hw2/$id && STATS= python3 /home/user/reference/data/tm2.py "$name,$id,homer" out.txt err.txt $script $args > /dev/null)
    w0=$why; why=""; i0=$info; info=""; compare $mode hw/$id hw2/$id
    [ -z "$why" ] || { w0="$w0 homer-vs-homer:$why"; }; why=$w0; info="$i0 | homer twice:$info"
  fi
  n=$(cat hw/$id/out.txt | wc -l)
  if [ -z "$why" ]; then echo "ok   $id ($n lines)$info"; pass=$((pass+1)); sp[$name]=$((${sp[$name]:-0}+1))
  else echo "FAIL $id:$why"; fail=$((fail+1)); sf[$name]=$((${sf[$name]:-0}+1)); fi
done < cases.txt
for k in $(printf '%s\n' "${!sp[@]}" "${!sf[@]}" | sort -u); do echo "  $k: passed ${sp[$k]:-0}, failed ${sf[$k]:-0}"; done
echo "passed $pass, failed $fail"
