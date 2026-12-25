#!/bin/bash
# pos2bed.pl / bed2pos.pl: HOMER's Perl scripts vs homer-rs, stdout and every file written
cd "$(dirname "$0")"
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}
H=/home/user/reference/homer/bin
pass=0; fail=0
while read -r id cmd args; do
  [ -z "$id" ] && continue
  for w in h r; do rm -rf $w$id; mkdir $w$id; cp weird.txt weird.bed ctcf.peaks.txt $w$id/; done
  (cd h$id && perl $H/$cmd $args > stdout 2> stderr)
  (cd r$id && $RS ${cmd%.pl} $args > stdout 2> stderr)
  ok=1
  for f in $(cd h$id && ls | grep -v stderr); do cmp -s h$id/$f r$id/$f || { ok=0; echo "  $id differs: $f"; }; done
  [ "$(ls h$id)" = "$(ls r$id)" ] || { ok=0; echo "  $id file sets differ"; }
  cmp -s <(grep -v Output h$id/stderr) <(grep -v Output r$id/stderr) || echo "  $id (stderr summary differs)"
  if [ $ok = 1 ]; then echo "ok   $id"; pass=$((pass+1)); else echo "FAIL $id"; fail=$((fail+1)); fi
done < cases.txt
echo "passed $pass, failed $fail"
