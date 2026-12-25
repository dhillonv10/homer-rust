#!/usr/bin/env python3
"""annotatePeaks -vst/-rlog: rows matched by PeakID (HOMER's order is Perl's
hash order); text fields identical, numbers within a tolerance (R's DESeq2
against homer-rs's port)."""
import sys
def read(f):
    L = open(f).read().split('\n')
    return L[0], {l.split('\t')[0]: l.split('\t') for l in L[1:] if l}
ha, h = read(sys.argv[1]); ra, r = read(sys.argv[2]); tol = float(sys.argv[3])
bad = 0; worst = 0.0; same = n = 0
if ha.split('\t')[1:] != ra.split('\t')[1:] or set(h) != set(r): print("header or ids differ"); sys.exit(1)
for k in h:
    for x, y in zip(h[k], r[k]):
        if x == y: same += 1; n += 1; continue
        n += 1
        try: d = abs(float(x) - float(y))
        except ValueError: bad += 1; continue
        worst = max(worst, d)
        if d > tol: bad += 1
print(f"{len(h)} rows, {same}/{n} fields identical, max diff {worst:.3g}, {bad} beyond {tol}")
sys.exit(1 if bad else 0)
