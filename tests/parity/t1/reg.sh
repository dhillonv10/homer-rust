#!/bin/bash
# regression: Rust output vs saved homer2 output on the 5k subset
cd /home/user/reference/data/t1
R=${RS:-/home/user/homer-rs/target/release/homer-rs}; V=/home/user/homer-rs/data/knownTFs/vertebrates/known.motifs
$R known -s seq.tsv -g g5k.adj -m $V -p 4 -mout /tmp/claude-0/s/225382843685/scratchpad/x.mout 2>/dev/null | cmp - h.known && echo known-ok
cmp /tmp/claude-0/s/225382843685/scratchpad/x.mout h.mout && echo mout-ok
$R find -s seq.tsv -m m3.motifs -strand + -offset 0 -p 4 2>/dev/null | cmp - h.find && echo find-ok
$R known -s seq.tsv -g g5k.adj -m m40.motifs -opt -p 4 -mout /tmp/claude-0/s/225382843685/scratchpad/x.omout 2>/dev/null | cmp - h.opt && echo opt-ok
cmp /tmp/claude-0/s/225382843685/scratchpad/x.omout h.omout && echo omout-ok
$R norm -s seq.tsv -g g5k.raw -nlen 3 -p 4 2>/dev/null | cmp - h.norm && echo norm-ok
