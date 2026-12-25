#!/bin/bash
# getDiffExpression.pl (R with DESeq2/edgeR/limma) against homer-rs.
# stdout and -export files: dcmp.py (rows by id, numbers within $TOL);
# stderr identical apart from temporary file names.
cd /home/user/reference/data/t18; export PATH=$PATH:/home/user/reference/homer/bin
RS=${RS:-/home/user/homer-rs/target/release/homer-rs}; T=/home/user/reference/data/tm2.py
export STATS=/home/user/reference/data/t18/stats.csv
TOL=${TOL:-1e-8}
# DESeq2's test: HOMER differs from itself between identical runs (R gets
# the rows in Perl hash order): up to 6e-6 relative measured on D6, 6.7e-7
# on D4, 7.6e-8 on D8. Those cases are held to 1e-5.
DTOL=1e-5
ok=0; bad=0
while read c a; do
  [ -z "$c" ] && continue; case "$c" in \#*) continue;; esac
  [ -n "$1" ] && [[ "$c" != $1* ]] && continue
  mkdir -p out/$c/h out/$c/r
  if ! [ -s out/$c/h/stdout ] || ! grep -q "^getDiffExpression,$c,homer," $STATS 2>/dev/null || [ "$(cat out/$c/args 2>/dev/null)" != "$a" ]; then
    rm -f out/$c/h/*; (cd out/$c/h && python3 $T "getDiffExpression,$c,homer" stdout stderr getDiffExpression.pl $(echo $a | sed 's#\([a-z0-9]*\.txt\)#../../../\1#') > /dev/null); echo "$a" > out/$c/args
  fi
  rm -f out/$c/r/*; (cd out/$c/r && python3 $T "getDiffExpression,$c,homer-rs" stdout stderr $RS getDiffExpression $(echo $a | sed 's#\([a-z0-9]*\.txt\)#../../../\1#') > /dev/null)
  why=""; tol=$TOL; case "$c" in D*) tol=$DTOL;; esac
  [ -s out/$c/h/stdout ] || why="HOMER wrote nothing"
  [ -z "$why" ] && { r=$(python3 dcmp.py out/$c/h/stdout out/$c/r/stdout $tol) || why="stdout: $r"; }
  # temporary file names differ; R's own messages after a failed step are R's
  f() { sed -e '/^!!! R execution details:/q' "$1" | grep -v "^	See \|^	(homer-rs: \|^	(.*)$\|on closed filehandle" | sed 's#"[^"]*\(\.edgeR\.[a-z.]*\)"#"X\1"#'; }
  [ -z "$why" ] && ! diff -q <(f out/$c/h/stderr) <(f out/$c/r/stderr) > /dev/null && why="stderr differs"
  for x in out/$c/h/OUT*; do
    [ -e "$x" ] || continue; y=out/$c/r/$(basename $x)
    [ -e "$y" ] || { why="missing $(basename $x)"; continue; }
    python3 dcmp.py $x $y $tol > /dev/null || why="$why $(basename $x) differs"
  done
  # HOMER leaves its R files behind when R fails
  [ "$(ls out/$c/h | grep -vc edgeR)" = "$(ls out/$c/r | wc -l)" ] || why="$why file count"
  if [ -z "$why" ]; then ok=$((ok+1)); echo "ok   $c $r"; else bad=$((bad+1)); echo "FAIL $c $why"; fi
done < cases.txt
echo "passed $ok, failed $bad"
