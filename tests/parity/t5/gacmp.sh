#!/bin/bash
# annotatePeaks with an installed genome's packaged annotation (no -gtf), -cTSS, -gff, -gff3
# usage: gacmp.sh [case ids]   (CASES=cases10.txt, RS=homer-rs binary)
# Timings go to stats.ga.csv as "annotatePeaks,<case>,homer|homer-rs,wall,maxrss,rc".
# Nearest-TSS ties (equal-distance transcripts at the same position) are picked in Perl
# hash order by HOMER and differ between HOMER runs; gacmp.py accepts either choice.
export PATH=/home/user/reference/homer/bin:$PATH HOMER=/home/user/reference/homer
cd /home/user/reference/data/t5; R=${RS:-/home/user/homer-rs/target/release/homer-rs}; ok=0; bad=0
export STATS=stats.ga.csv; only=" $* "
[ -f refGene.c3.gff3 ] || python3 mkgff.py
# case IDs name the h./r. files, so they must not reuse another t5 suite's IDs
dup=$(cut -d' ' -f1 ${CASES:-cases10.txt} | grep -v '^#' | while read -r c; do grep -l "^$c " cases*.txt | grep -qv "^${CASES:-cases10.txt}$" && echo $c; done)
[ -n "$dup" ] && { echo "case IDs also used by other suites: $dup"; exit 1; }
while read -r id rest; do
  [ -z "$id" ] || [[ $id == \#* ]] && continue
  [ "$only" != "  " ] && [[ ! "$only" =~ " $id " ]] && continue
  h=${rest//X./h.}; r=${rest//X./r.}
  [ -f h.$id.ok ] && [ "$(cat h.$id.ok)" = "$h" ] || { python3 ../tm2.py annotatePeaks,$id,homer h.$id.txt h.$id.log annotatePeaks.pl $h > /dev/null && echo "$h" > h.$id.ok; }
  python3 ../tm2.py annotatePeaks,$id,homer-rs r.$id.txt r.$id.log $R annotatePeaks $r > /dev/null
  sed -i "1s/r\.$id\./h.$id./g" r.$id.txt
  # TSS positions for the tie check: the package, the -cTSS file, HOMER's own parse of -gtf/-gff/-gff3
  src="pos:/home/user/reference/homer/data/genomes/hg38/hg38.tss"
  a=($rest); fmt=""
  for ((k=0; k<${#a[@]}; k++)); do
    case ${a[k]} in
      -cTSS) src="mid:${a[k+1]}"; [ -f "${a[k+1]}" ] || src="" ;;
      -gtf|-gff|-gff3) fmt="${a[k]} $fmt"; ann=${a[k+1]} ;;
      -gid) fmt="$fmt -gid" ;;
    esac
  done
  if [ -n "$fmt" ] && [[ $src != mid:* ]]; then
    parseGTF.pl $ann tss ${fmt/-gtf/} 2> /dev/null > h.$id.gtss; src="pos:h.$id.gtss"
  fi
  [[ "$fmt" == -gtf* ]] && src="$src gtf:$ann"
  res=$(python3 gacmp.py h.$id.txt r.$id.txt $src)
  [ -f h.$id.stats ] && { cmp -s h.$id.stats r.$id.stats || res="$res; stats differ"; }
  if [[ "$res" == ok* ]]; then ok=$((ok+1)); echo "ok   $id $res"; else bad=$((bad+1)); echo "FAIL $id $res"; fi
done < ${CASES:-cases10.txt}
echo "passed $ok, failed $bad"
