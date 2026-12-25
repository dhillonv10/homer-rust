#!/usr/bin/env python3
"""numcmp.py <a> <b>: same lines and fields; numbers may differ by 1e-12 (relative).
Used for findcsRNATSS.pl -metagene, whose histograms come from homer-rs's
annotatePeaks.pl -hist port, which sums some bins in a different order than
HOMER (differences in the 15th significant digit)."""
import sys, re
a = open(sys.argv[1]).read().split('\n')
b = open(sys.argv[2]).read().split('\n')
m = lambda l: re.sub(r'[0-9.e-]*\.[0-9]\.tmp', 'X.tmp', l)
if len(a) != len(b):
    sys.exit('lines %d vs %d' % (len(a), len(b)))
n = 0
for x, y in zip(a, b):
    if m(x) == m(y):
        continue
    fx, fy = x.split('\t'), y.split('\t')
    if len(fx) != len(fy):
        sys.exit('fields: ' + x[:60])
    for u, v in zip(fx, fy):
        if u != v:
            try:
                fu, fv = float(u), float(v)
            except ValueError:
                sys.exit('text: %s vs %s' % (u, v))
            if abs(fu - fv) > 1e-12 * max(abs(fu), abs(fv)):
                sys.exit('value: %s vs %s' % (u, v))
            n += 1
print('%d values within 1e-12' % n)
