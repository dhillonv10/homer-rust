#!/usr/bin/env python3
"""getDiffExpression.pl output, HOMER against homer-rs. HOMER writes rows in
Perl hash order, and feeds them to R in hash order (so R's sums, and the last
digits, change from run to run): rows are compared sorted by id, text fields
exactly, numbers within a relative tolerance. Usage: dcmp.py h r tol"""
import sys
def rows(f):
    L = open(f).read().split('\n')
    return L[0], {l.split('\t')[0]: l.split('\t') for l in L[1:] if l}
def num(x):
    try: return float(x)
    except ValueError: return None
tol = float(sys.argv[3])
ha, h = rows(sys.argv[1]); ra, r = rows(sys.argv[2])
bad = []; worst = 0.0; same = n = 0
if ha != ra: bad.append('header')
if set(h) != set(r): bad.append(f'ids {len(set(h) ^ set(r))}')
for k in h:
    if k not in r: continue
    if len(h[k]) != len(r[k]): bad.append(f'{k} columns'); continue
    for x, y in zip(h[k], r[k]):
        n += 1
        if x == y: same += 1; continue
        a, b = num(x), num(y)
        if a is None or b is None: bad.append(f'{k}: {x} vs {y}'); continue
        d = abs(a - b) / max(abs(a), abs(b), 1e-300)
        if abs(a) < 1e-300 and abs(b) < 1e-300: d = 0
        worst = max(worst, d)
        if d > tol: bad.append(f'{k}: {x} vs {y}')
print(f"{len(h)} rows, {same}/{n} fields identical, max rel diff {worst:.2g}" + (f", {len(bad)} bad: {bad[:3]}" if bad else ""))
sys.exit(1 if bad else 0)
