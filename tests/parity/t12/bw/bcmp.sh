#!/bin/bash
# bigWig writer: UCSC bedGraphToBigWig vs homer-rs bedGraphToBigWig.
# Uncompressed (-unc) files must be byte-identical. Compressed files use another
# zlib encoder, so they are compared through UCSC's readers: the data
# (bigWigToBedGraph), the header and zoom levels (bigWigInfo) and summaries at
# several sizes over whole chromosomes (bigWigSummary).
cd "$(dirname "$0")"
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
U=/home/user/reference/ucsc
export STATS=${STATS:-/home/user/reference/data/t12/stats.csv}
pass=0; fail=0
# bigWigInfo without the on-disk sizes, which depend on the zlib encoder
info() { grep -v "^version\|^isCompressed\|^primaryDataSize" | awk 'NF==2 && $1 ~ /^[0-9]+$/ {print $1; next} {print}'; }
while read -r id in opts; do
  [ -z "$id" ] && continue
  ok=1
  python3 /home/user/reference/data/tm2.py "bigwig $id ucsc" /dev/null h.$id.log $U/bedGraphToBigWig $opts $in chrom.sizes h.$id.bw > /dev/null
  python3 /home/user/reference/data/tm2.py "bigwig $id homer-rs" /dev/null r.$id.log $RS bedGraphToBigWig $opts $in chrom.sizes r.$id.bw > /dev/null
  if [ ! -f h.$id.bw ]; then
    # UCSC refuses the input: homer-rs must refuse it too
    if [ -f r.$id.bw ]; then ok=0; echo "  $id: UCSC refused, homer-rs wrote a file"; fi
    echo "ok   $id (both refuse: $(head -c 60 h.$id.log))"; pass=$((pass+1)); continue
  elif [[ " $opts " == *" -unc "* ]]; then
    cmp -s h.$id.bw r.$id.bw || { ok=0; echo "  $id bytes differ"; cmp h.$id.bw r.$id.bw | head -1; }
  else
    cmp -s <($U/bigWigToBedGraph h.$id.bw /dev/stdout) <($U/bigWigToBedGraph r.$id.bw /dev/stdout) || { ok=0; echo "  $id data differs"; }
    cmp -s <($U/bigWigInfo -zooms -chroms h.$id.bw | info) <($U/bigWigInfo -zooms -chroms r.$id.bw | info) || { ok=0; echo "  $id bigWigInfo differs"; }
    for c in $(cut -f1 $in | grep -v '^track' | sort -u); do
      len=$(awk -v c=$c '$1==c{print $2}' chrom.sizes)
      for n in 1 7 100 1000; do
        a=$($U/bigWigSummary h.$id.bw $c 0 $len $n 2>&1; $U/bigWigSummary -type=max h.$id.bw $c 0 $len $n 2>&1; $U/bigWigSummary -type=std h.$id.bw $c 0 $len $n 2>&1)
        b=$($U/bigWigSummary r.$id.bw $c 0 $len $n 2>&1; $U/bigWigSummary -type=max r.$id.bw $c 0 $len $n 2>&1; $U/bigWigSummary -type=std r.$id.bw $c 0 $len $n 2>&1)
        [ "$a" = "$b" ] || { ok=0; echo "  $id summary differs: $c $n"; }
      done
    done
  fi
  if [ $ok = 1 ]; then echo "ok   $id ($(stat -c %s h.$id.bw) bytes)"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
