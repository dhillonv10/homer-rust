#!/bin/bash
# homer-rs vs HOMER: findMotifsGenome / homer2 options (cases in t9/xcases.txt,
# HOMER references made by t9/xref.sh into t9/x/h.<case>)
#   xcmp.sh [case glob]
cd /home/user/reference/data/t9/x
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
T=tg.txt; GEN=../../hg38.fa; B=../../t3/bg.txt; BB=bigbg.txt; M3=../../t1/m3.motifs; M40=../../t1/m40.motifs
S=../../t1/seq.tsv; GR=../../t1/g5k.adj
only=${1:-}
ok=0; bad=0
pass(){ ok=$((ok+1)); echo "ok   $1"; }
failc(){ bad=$((bad+1)); echo "FAIL $1: $2"; }
# compare a HOMER output directory with homer-rs's (directory names in the
# HTML pages normalized; HOMER's leftover temporary files and the command
# line record are not compared)
cmpdir(){ local n=$1 h=h.$1 r=r.$1 f rel nf=0 err=""
  [ -s $h/knownResults.txt ] || [ -s $h/homerMotifs.all.motifs ] || ls $h/homerMotifs.motifs* >/dev/null 2>&1 || { echo "empty HOMER output"; return 1; }
  while read -r f; do rel=${f#$h/}
    case "$rel" in motifFindingParameters.txt|*.tmp*) continue;; esac
    nf=$((nf+1))
    if [ ! -f "$r/$rel" ]; then err="$err missing:$rel"; continue; fi
    if [[ "$rel" == *.html ]]; then
      sed "s#$r/#$h/#g; s#$r\\b#$h#g" "$r/$rel" | cmp -s - "$f" || err="$err $rel"
    else cmp -s "$f" "$r/$rel" || err="$err $rel"; fi
  done < <(find $h -type f | sort)
  [ -z "$err" ] && { echo "$nf files"; return 0; }; echo "$(echo $err | wc -w) of $nf differ:$(echo $err | cut -c1-200)"; return 1; }
while read -r n tool args; do
  [ -n "$only" ] && [[ "$n" != $only ]] && continue
  if [ ! -f h.$n.ok ]; then failc $n "no HOMER reference (run ../xref.sh)"; continue; fi
  t=$T; [[ " $args " == *" -ref "* ]] && t=ids.txt  # -ref: the targets are a list of IDs
  rm -rf r.$n r.$n.oligos; a=$(eval echo "${args//OUT/r.$n}")
  if [ $tool = homer2 ]; then
    STATS=../stats.x.csv python3 ../../tm2.py "homer2,$n,homer-rs" /dev/null r.$n.log $RS $a -s $S -g $GR -o r.$n > /dev/null
    if [ ! -s h.$n ]; then failc $n "empty HOMER output"; continue; fi
    e=""; cmp -s h.$n r.$n || e="motifs differ"
    [ -f h.$n.oligos ] && { cmp -s h.$n.oligos r.$n.oligos || e="$e oligos differ"; }
    [ -z "$e" ] && pass "$n ($(grep -c '>' h.$n) motifs)" || failc $n "$e"
  else
    # -fdr: the randomized runs come from HOMER's analysis (random labels
    # cannot be reproduced); fm_fdr_rand below checks homer-rs's own ones
    fdrenv=""; [ $n = fm_fdr ] && fdrenv="HOMER_RS_FDR_FROM=h.$n/randomizations"
    env $fdrenv STATS=../stats.x.csv python3 ../../tm2.py "findMotifsGenome,$n,homer-rs" /dev/null r.$n.log $RS findMotifsGenome $t $GEN r.$n $a > /dev/null
    if res=$(cmpdir $n); then pass "$n ($res)"; else failc $n "$res"; fi
  fi
done < ../xcases.txt
# homer-rs's own -fdr randomizations: each randomized run must be what
# homer2 finds with the same random labels (HOMER's randomizeGroupFile.pl
# draws labels from Perl's rand(), so the labels themselves differ)
if [ -z "$only" ] || [[ fm_fdr_rand == $only ]]; then
  rm -rf r.fm_fdr_rand
  STATS=../stats.x.csv python3 ../../tm2.py "findMotifsGenome,fm_fdr_rand,homer-rs" /dev/null r.fm_fdr_rand.log $RS findMotifsGenome $T $GEN r.fm_fdr_rand -size 200 -bg $B -fdr 2 -len 8 -S 3 -noknown -nocheck -p 4 -keepFiles > /dev/null
  e=""; nr=0
  for g in r.fm_fdr_rand/randomizations/rand*.8.group; do i=$(basename $g .8.group); i=${i#rand}
    PATH=$PATH:/home/user/reference/homer/bin homer2 denovo -s r.fm_fdr_rand/seq.tsv -g $g -S 3 -stat binomial -mis 2 -cache 500 -minlp -10 -len 8 -o r.fm_fdr_rand/h2.r$i 2>/dev/null
    [ -s r.fm_fdr_rand/h2.r$i ] || e="$e no-homer2-output"
    cmp -s r.fm_fdr_rand/h2.r$i r.fm_fdr_rand/randomizations/homerMotifs.r$i.motifs8 || e="$e r$i"; nr=$((nr+1))
  done
  grep -q ',FDR:' r.fm_fdr_rand/homerMotifs.motifs8 || e="$e no-FDR-field"
  [ $nr -eq 2 ] && [ -z "$e" ] && pass "fm_fdr_rand ($nr randomized runs match homer2)" || failc fm_fdr_rand "$nr runs:$e"
fi
echo "passed $ok, failed $bad"
