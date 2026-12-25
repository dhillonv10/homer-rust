#!/bin/bash
# findMotifs.pl (HOMER, h/<id>) vs homer-rs findMotifs (r/<id>); cases in cases.txt:
# Inputs (in/): targets.fa / background.fa = homerTools extract of t9/x/tg.txt (first 300) and
# every 6th region of t3/bg.txt (1500) on hg38.fa; bglong.fa = 3 kb regions (for -chopify);
# messy.fa = edited targets (lowercase, IUPAC, CRLF, duplicate/empty names, short/long);
# genes*.txt / bggenes.txt / group.txt = gene IDs (symbols, Entrez, RefSeq with versions)
# drawn from HOMER's human promoter set; junk.txt = unconvertible IDs.
#   <id> <mode> <arguments>   (OUT = output directory, $IN = in/, $M3 / $M40 = t1 motif files)
#   dir   every file HOMER leaves in the output directory, byte for byte; the output
#         directory name inside HTML pages is normalized; GO results of findGO.pl
#         (geneOntology.html and the ontology tables) are compared with their rows
#         and gene lists sorted, as HOMER prints them in Perl hash order;
#         motifFindingParameters.txt (the command line) is not compared and
#         rand()-named *.tmp files left by -keepFiles are compared by content
#   out   as dir, and stdout byte for byte (-find, -peaks, early exits)
#   fdr   as dir; -fdr's randomized runs are taken from HOMER's analysis
#         (HOMER_RS_FDR_FROM), as Perl's rand() labels cannot be reproduced
#   reuse as dir, after a first run with -keepFiles in place of -reuse in the same
#         output directory (-reuse reruns the motif finding on its seq.tsv/group.adj)
#   rand  random target/background labels (-rand) or scrambled background (no -fasta):
#         only the set of top-level files, the number of motifs per de novo file and the
#         number of known-result rows are compared
# HOMER runs once per case (cached in h/<id>, rerun when the arguments change).
#   cmp.sh [case glob]
cd "$(dirname "$0")"
export PATH=$PATH:/home/user/reference/homer/bin HOMER=${HOMER:-/home/user/reference/homer}
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
export STATS=${STATS:-$PWD/stats.csv}
IN=$PWD/in; M3=$PWD/../t1/m3.motifs; M40=$PWD/../t1/m40.motifs
GOF=" geneOntology.html $(tail -n +2 $HOMER/data/GO/GO.txt | cut -f3 | tr '\n' ' ') "
only=${1:-}; ok=0; bad=0; mkdir -p h r
files(){ [ -d $1 ] || return 0; (cd $1 && find . -type f ! -name motifFindingParameters.txt ! -name '*.tmp' | sort); }
tmps(){ [ -d $1 ] || return 0; for t in $(cd $1 && find . -name '*.tmp' | sort); do cat $1/$t; done; }
cmpdir(){ local h=$1 r=$2 f err="" n=0
  [ "$(files $h)" == "$(files $r)" ] || err=" filesets:$(diff <(files $h) <(files $r) | grep '^[<>]' | tr '\n' ' ' | cut -c1-200)"
  while read -r f; do f=${f#./}; [ -f $r/$f ] || continue; n=$((n+1)); b=${f##*/}
    if [[ "$GOF" == *" $b "* ]]; then
      cmp -s <(python3 -I norm.py $h/$f) <(python3 -I norm.py $r/$f) || err="$err $f"
    elif [[ $f == *.html ]]; then
      sed "s#$r/#$h/#g; s#$r\\b#$h#g" $r/$f | cmp -s - $h/$f || err="$err $f"
    else cmp -s $h/$f $r/$f || err="$err $f"; fi
  done < <(files $h)
  cmp -s <(tmps $h) <(tmps $r) || err="$err tmp-files"
  [ -z "$err" ] && { echo "$n files"; return 0; }; echo "differ:$(echo $err | cut -c1-300)"; return 1; }
summ(){ [ -d $1 ] || return 0; (cd $1 && for f in $(find . -maxdepth 1 -type f ! -name '*.tmp' ! -name motifFindingParameters.txt | sort); do
  case $f in *homerMotifs.motifs*) echo "$f $(grep -c '>' $f)";; */knownResults.txt) echo "$f $(wc -l < $f)";; *) echo $f;; esac; done); }
while read -r id mode args; do
  [ -z "$id" ] && continue; [[ $id == \#* ]] && continue
  [ -n "$only" ] && [[ $id != $only ]] && continue
  a=${args//\$IN/$IN}; a=${a//\$M40/$M40}; a=${a//\$M3/$M3}
  if [ ! -f h/$id.ok ] || [ "$(cat h/$id.args 2>/dev/null)" != "$a" ]; then
    rm -rf h/$id h/$id.ok
    b=${a//-reuse/-keepFiles}; [ $mode = reuse ] && findMotifs.pl ${b//OUT/h/$id} > /dev/null 2>&1
    python3 ../tm2.py "findMotifs,$id,homer" h/$id.out h/$id.err findMotifs.pl ${a//OUT/h/$id} > /dev/null
    echo "$a" > h/$id.args; touch h/$id.ok
  fi
  rm -rf r/$id
  b=${a//-reuse/-keepFiles}; [ $mode = reuse ] && $RS findMotifs ${b//OUT/r/$id} > /dev/null 2>&1
  env $([ $mode = fdr ] && echo HOMER_RS_FDR_FROM=h/$id/randomizations) python3 ../tm2.py "findMotifs,$id,homer-rs" r/$id.out r/$id.err $RS findMotifs ${a//OUT/r/$id} > /dev/null
  # a case only counts if HOMER produced something
  if [ -z "$(files h/$id)" ] && [ ! -s h/$id.out ] && ! grep -q 'less than 5%' h/$id.err; then
    bad=$((bad+1)); echo "FAIL $id: empty HOMER output"; continue; fi
  if [ $mode = rand ]; then
    if [ "$(summ h/$id)" == "$(summ r/$id)" ]; then res="$(summ h/$id | wc -l) files (structure)"; else res="differ: $(diff <(summ h/$id) <(summ r/$id) | grep '^[<>]' | tr '\n' ' ' | cut -c1-200)"; fi
  else
    res=$(cmpdir h/$id r/$id)
    [ $mode = out ] && { cmp -s h/$id.out r/$id.out && res="$res, stdout $(wc -l < h/$id.out) lines" || res="differ: stdout; $res"; }
  fi
  if [[ $res == differ* ]]; then bad=$((bad+1)); echo "FAIL $id: $res"; else ok=$((ok+1)); echo "ok   $id ($res)"; fi
done < cases.txt
echo "passed $ok, failed $bad"
