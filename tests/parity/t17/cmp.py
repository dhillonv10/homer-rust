#!/usr/bin/env python3
"""Compare two write.table outputs cell by cell: same header, rows, order,
non-numeric cells and NA positions; numbers within a relative tolerance."""
import sys
def read(f):
    return [l.rstrip('\n').split('\t') for l in open(f) if l.strip()]
a, b = read(sys.argv[1]), read(sys.argv[2])
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
if len(a) != len(b):
    print(f"rows differ {len(a)} {len(b)}"); sys.exit(1)
mr = 0.0; worst = None; n = 0; ident = 0; bad = 0; na = 0
for i, (x, y) in enumerate(zip(a, b)):
    if len(x) != len(y):
        print(f"row {i} lengths differ"); sys.exit(1)
    for j, (u, v) in enumerate(zip(x, y)):
        try:
            fu, fv = float(u), float(v)
        except ValueError:
            if u != v:
                bad += 1
                if bad < 5: print(f"cell {i},{j}: {u!r} vs {v!r}")
            elif u == 'NA': na += 1
            continue
        n += 1; ident += u == v
        d = abs(fu - fv) / max(abs(fv), 1e-300) if fu != fv else 0.0
        if d > mr: mr = d; worst = (i, j, u, v)
print(f"max rel {mr:.3g} identical {ident}/{n} NA {na} mismatched-text {bad} worst {worst}")
sys.exit(0 if mr <= tol and bad == 0 else 1)
