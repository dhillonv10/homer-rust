#!/bin/bash
# HOMER Hi-C scripts (findHiCDomains.pl, annotateInteractions.pl, merge2Dbed.pl,
# tagDir2HiCsummary.pl, getHiCcorrDiff.pl): HOMER (hw/<id>) vs homer-rs (rw/<id>).
# cases.txt: <id> <mode> <script> <args...>
#   $IN      input directory (in/)
#   $TD/<d>  a copy of the Hi-C tag directory ../t10/<d> made in the run directory
#            (links to its files), so background models written there are compared too
#   mode cmp      stdout, stderr and every file left in the run directory byte for byte
#   mode sort     stdout and files compared with lines sorted (Perl hash order)
#   mode domains  as sort, with findHiCDomains' Boundary/Domain serial numbers masked
#                 (they follow the hash order of chromosomes); in stderr the Avg/STD of
#                 the index are compared to 10 significant digits (HOMER sums them in
#                 the hash order of chromosomes, so their last digits vary between runs)
#   mode norm     as sort, with rand() temp-file names masked and comma-separated lists
#                 inside a field sorted (annotateInteractions)
#   mode pin      as sort, but HOMER's script is run from pinned/ (made by pin.sh): the same
#                 script with its one hash-order-dependent computation made deterministic
#                 (merge2Dbed.pl: endpoints with equal starts are sorted in input order
#                 instead of Perl hash order, so which of two tied features absorbs the
#                 other no longer changes from run to run; HOMER's own output varies there)
#   mode normown  as norm, but of stderr only annotateInteractions' own messages are
#                 compared (those of the annotatePeaks.pl it runs for -ctcf are left out),
#                 and rand()-named *.pos files HOMER's annotatePeaks.pl leaves behind
#                 with genome "none" are not compared
#   mode err      no output expected; stderr byte for byte (usage / error cases)
# stderr is compared byte for byte (sorted in modes sort and norm), except with -cpu > 1, where child processes
# interleave it: then as a multiset of characters. Temporary *.tmp files (named
# from rand()) are compared by count and by content, in name order. A case only passes if HOMER produced output.
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
export HOMER=${HOMER:-/home/user/reference/homer}
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t20/stats.csv}
IN=$PWD/in
TDSRC=/home/user/reference/data/t10
./pin.sh
pass=0; fail=0
# stderr: rand() temp-file names masked; Perl's own warnings ("... at <script> line N")
# are not reproduced and are dropped from HOMER's stderr
emask() { sed -E 's/0\.[0-9]{6,}(e-[0-9]+)?\./RAND./g' "$1" | grep -Ev ' at /[^ ]*\.pl line [0-9]+'; }
chars() { emask "$1" | tr -d '[:space:]' | fold -w1 | sort | uniq -c; }
ecanon() { if [ "$2" = sort ] || [ "$2" = norm ] || [ "$2" = pin ]; then emask "$1" | sort
  elif [ "$2" = normown ]; then emask "$1" > "$1.m"; python3 -I $PWD/norm.py aerr "$1.m"; rm -f "$1.m"
  elif [ "$2" = domains ]; then emask "$1" > "$1.m"; python3 -I $PWD/norm.py derr "$1.m"; rm -f "$1.m"; else emask "$1"; fi; }
tmps() { for t in $(cd $1 && find . -name '*.tmp' | sort); do cat $1/$t; done; }
canon() { if [ "$2" = cmp ] || [ "$2" = err ]; then cat "$1"; elif [ "$2" = pin ]; then sort "$1"
  else python3 -I $PWD/norm.py "${2%own}" "$1" 2>/dev/null; fi; }
prep() { for d in hic hic1 hicbg; do mkdir $1/$d; for f in $TDSRC/$d/*; do ln -s $f $1/$d/; done; done; }
files() { (cd $1 && find . -type f ! -name out.txt ! -name err.txt ! -name ok ! -name args ! -name '*.tmp' | { [ "$mode" = normown ] && grep -Ev '^\./0\.[0-9]+\.(clean\.)?pos$' || cat; } | sort); }
declare -A sp sf
only=${1:-}
while read -r id mode script args; do
  [ -z "$id" ] && continue; [[ $id == \#* ]] && continue
  [ -n "$only" ] && [[ $id != $only ]] && continue
  args=${args//\$IN/$IN}
  td=0; [[ $args == *'$TD/'* ]] && td=1
  args=${args//\$TD\//}
  name=${script%.pl}
  if [ ! -f hw/$id/ok ] || [ "$(cat hw/$id/args 2>/dev/null)" != "$script $args" ]; then
    rm -rf hw/$id; mkdir -p hw/$id; [ $td = 1 ] && prep hw/$id
    hs=$script; [ $mode = pin ] && hs="perl $PWD/pinned/$script"
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer" out.txt err.txt $hs $args >> ../../stats.out) && touch hw/$id/ok && echo "$script $args" > hw/$id/args
  fi
  rm -rf rw/$id; mkdir -p rw/$id; [ $td = 1 ] && prep rw/$id
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer-rs" out.txt err.txt $RS $script $args >> ../../stats.out)
  ok=1; why=""
  if [ $mode = err ]; then [ -s hw/$id/err.txt ] || { ok=0; why="$why empty-homer-stderr"; }
  else
    ne=0; [ -s hw/$id/out.txt ] && ne=1
    for f in $(files hw/$id); do [ -s hw/$id/$f ] && ne=1; done
    [ -n "$(tmps hw/$id)" ] && ne=1
    [ $ne = 1 ] || { ok=0; why="$why empty-homer-output"; }
  fi
  if [[ " $args " =~ \ -cpu\ ([0-9]+)\  ]] && [ ${BASH_REMATCH[1]} -gt 1 ]; then
    cmp -s <(chars hw/$id/err.txt) <(chars rw/$id/err.txt) || { ok=0; why="$why stderr(chars)"; }
  else
    cmp -s <(ecanon hw/$id/err.txt $mode) <(ecanon rw/$id/err.txt $mode) || { ok=0; why="$why stderr"; }
  fi
  cmp -s <(canon hw/$id/out.txt $mode) <(canon rw/$id/out.txt $mode) || { ok=0; why="$why stdout"; }
  hf=$(files hw/$id); rf=$(files rw/$id)
  [ "$hf" = "$rf" ] || { ok=0; why="$why file-list"; }
  for f in $hf; do [ -f rw/$id/$f ] && { cmp -s <(canon hw/$id/$f $mode) <(canon rw/$id/$f $mode) || { ok=0; why="$why $f"; }; }; done
  [ "$(find hw/$id -name '*.tmp' | wc -l)" = "$(find rw/$id -name '*.tmp' | wc -l)" ] || { ok=0; why="$why tmp-count"; }
  cmp -s <(tmps hw/$id) <(tmps rw/$id) || { ok=0; why="$why tmp-content"; }
  n=$(cat hw/$id/out.txt $(for f in $hf; do echo hw/$id/$f; done) | wc -l)
  if [ $ok = 1 ]; then echo "ok   $id ($n lines)"; pass=$((pass+1)); sp[$name]=$((${sp[$name]:-0}+1))
  else echo "FAIL $id:$why"; fail=$((fail+1)); sf[$name]=$((${sf[$name]:-0}+1)); fi
done < cases.txt
for k in $(printf '%s\n' "${!sp[@]}" "${!sf[@]}" | sort -u); do echo "  $k: passed ${sp[$k]:-0}, failed ${sf[$k]:-0}"; done
echo "passed $pass, failed $fail"
