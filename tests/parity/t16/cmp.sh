#!/bin/bash
# Small HOMER scripts: HOMER (hw/<id>) vs homer-rs (rw/<id>).
# cases.txt: <id> <mode> <script> <args...>   ($IN = input directory)
#   mode cmp     stdout, stderr and every file left in the run directory byte for byte
#   mode sort    stdout compared sorted (Perl hash order), stderr byte for byte
#   mode err     no stdout expected; stderr byte for byte (usage / error cases)
#   mode distal  getDistalPeaks: stdout sorted (with rand() temp names masked); of
#                stderr only the lines getDistalPeaks and parseGTF print (the rest
#                is annotatePeaks.pl's); the TTS temp file left behind by content
#   mode rand=R  getRandomReads sampling: stderr byte for byte, and the sampled
#                lines (sorted, unique) must be a subset of case R's full output
# Temporary files named from rand() (*.tmp) are compared by count only.
# A case only passes if HOMER produced output (stdout, or stderr for err).
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin
# installed genome packages (getDistalPeaks with hg38 and no -gtf) are found through $HOMER
export HOMER=${HOMER:-/home/user/reference/homer}
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-/home/user/reference/data/t16/stats.csv}
IN=$PWD/in
pass=0; fail=0
mask() { sed 's/[0-9.e-]*\.2\.tmp/X.tmp/g' "$1" | sort; }
own() { awk -v t=$'\t' 'NR==1 || (lead && ($0=="" || $0 ~ "^"t"(Features that will be considered|"t"exon$|[0-9]+ lines contained useful|This seem very low)")) {print; next} {lead=0} $0 ~ "^"t"Kept " {print}' lead=1 "$1" | grep -v "^$"; }
declare -A sp sf
only=${1:-}
while read -r id mode script args; do
  [ -z "$id" ] && continue; [[ $id == \#* ]] && continue
  [ -n "$only" ] && [[ $id != $only* ]] && continue
  args=${args//\$IN/$IN}
  name=${script%.pl}
  if [ ! -f hw/$id/ok ] || [ "$(cat hw/$id/args 2>/dev/null)" != "$script $args" ]; then
    rm -rf hw/$id; mkdir -p hw/$id
    (cd hw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer" out.txt err.txt $script $args >> ../../stats.out) && touch hw/$id/ok && echo "$script $args" > hw/$id/args
  fi
  rm -rf rw/$id; mkdir -p rw/$id
  (cd rw/$id && python3 /home/user/reference/data/tm2.py "$name,$id,homer-rs" out.txt err.txt $RS $script $args >> ../../stats.out)
  ok=1; why=""
  if [ $mode = err ]; then [ -s hw/$id/err.txt ] || { ok=0; why="$why empty-homer-stderr"; }
  else [ -s hw/$id/out.txt ] || { ok=0; why="$why empty-homer-output"; }; fi
  if [ $mode = distal ]; then
    cmp -s <(own hw/$id/err.txt) <(own rw/$id/err.txt) || { ok=0; why="$why stderr"; }
    cmp -s <(cat hw/$id/*.tmp 2>/dev/null) <(cat rw/$id/*.tmp 2>/dev/null) || { ok=0; why="$why tts-file"; }
  else
    cmp -s hw/$id/err.txt rw/$id/err.txt || { ok=0; why="$why stderr"; }
  fi
  case $mode in
    cmp|err) cmp -s hw/$id/out.txt rw/$id/out.txt || { ok=0; why="$why stdout"; } ;;
    distal) cmp -s <(mask hw/$id/out.txt) <(mask rw/$id/out.txt) || { ok=0; why="$why stdout(sorted)"; } ;;
    sort) cmp -s <(sort hw/$id/out.txt) <(sort rw/$id/out.txt) || { ok=0; why="$why stdout(sorted)"; } ;;
    rand=*) ref=${mode#rand=}
      [ -s rw/$id/out.txt ] || { ok=0; why="$why empty-rs-output"; }
      [ -z "$(comm -23 <(sort -u rw/$id/out.txt) <(sort -u hw/$ref/out.txt))" ] || { ok=0; why="$why rs-not-subset"; }
      [ -z "$(comm -23 <(sort -u hw/$id/out.txt) <(sort -u hw/$ref/out.txt))" ] || { ok=0; why="$why homer-not-subset"; } ;;
  esac
  # files left in the run directory
  hf=$(cd hw/$id && ls | grep -v -e '^out.txt$' -e '^err.txt$' -e '^ok$' -e '^args$' -e '\.tmp$')
  rf=$(cd rw/$id && ls | grep -v -e '^out.txt$' -e '^err.txt$' -e '\.tmp$')
  [ "$hf" = "$rf" ] || { ok=0; why="$why file-list"; }
  for f in $hf; do cmp -s hw/$id/$f rw/$id/$f || { ok=0; why="$why $f"; }; done
  [ "$(ls hw/$id | grep -c '\.tmp$')" = "$(ls rw/$id | grep -c '\.tmp$')" ] || { ok=0; why="$why tmp-count"; }
  n=$(wc -l < hw/$id/out.txt)
  if [ $ok = 1 ]; then echo "ok   $id ($n lines)"; pass=$((pass+1)); sp[$name]=$((${sp[$name]:-0}+1))
  else echo "FAIL $id:$why"; fail=$((fail+1)); sf[$name]=$((${sf[$name]:-0}+1)); fi
done < cases.txt
for k in $(printf '%s\n' "${!sp[@]}" "${!sf[@]}" | sort -u); do echo "  $k: passed ${sp[$k]:-0}, failed ${sf[$k]:-0}"; done
echo "passed $pass, failed $fail"
