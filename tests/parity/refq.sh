#!/bin/bash
# Resumable HOMER reference runs for makeTagDirectory test cases.
#   refq.sh <dir> <casefile> [<dir> <casefile> ...]
# A case is done when <dir>/h.<name>.ok exists; interrupted cases are rerun.
export PATH=$PATH:/home/user/reference/homer/bin
while [ $# -ge 2 ]; do
  d=/home/user/reference/data/$1; f=$2; shift 2
  cd "$d" || continue
  while read -r n args; do
    [ -z "$n" ] && continue
    [ -f h.$n.ok ] && continue
    rm -rf h.$n
    if STATS=stats.csv python3 ../tm2.py "makeTagDirectory,$n,homer" /dev/null h.$n.log makeTagDirectory h.$n $args; then
      touch h.$n.ok
    fi
  done < "$f"
done
echo "$(date -u +%FT%TZ) refq finished" >> /home/user/reference/data/heartbeat.log
