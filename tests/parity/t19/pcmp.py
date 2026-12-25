#!/usr/bin/env python3
"""getDifferentialPeaksReplicates.pl output: '#cmd=...|' + a getDiffExpression
table. Rows by peak id (hash order in HOMER), text exact, numbers within tol."""
import re, sys
def rows(f):
    L = open(f).read().split('\n')
    return L[0], {l.split('\t')[0]: l.split('\t') for l in L[1:] if l}
ha, h = rows(sys.argv[1]); ra, r = rows(sys.argv[2]); tol = float(sys.argv[3])
bad = []; worst = 0.0; same = n = 0
# temporary file names in the embedded commands are random
norm = lambda x: re.sub(r'0\.\d+(\.(peaks|raw\.txt)| -fdr|\)|$| )', r'R\1', x)
if norm(ha) != norm(ra): bad.append('header')
if set(h) != set(r): bad.append(f'ids differ by {len(set(h) ^ set(r))}')
for k in set(h) & set(r):
    for x, y in zip(h[k], r[k]):
        n += 1
        if x == y: same += 1; continue
        try: a, b = float(x), float(y)
        except ValueError: bad.append(f'{k}: {x} vs {y}'); continue
        d = abs(a - b) / max(abs(a), abs(b), 1e-300)
        worst = max(worst, d)
        if d > tol: bad.append(f'{k}: {x} vs {y}')
print(f"{len(h)} rows, {same}/{n} fields identical, max rel diff {worst:.2g}" + (f", {len(bad)} bad: {bad[:3]}" if bad else ""))
sys.exit(1 if bad else 0)
