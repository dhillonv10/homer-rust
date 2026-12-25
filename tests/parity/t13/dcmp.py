#!/usr/bin/env python3
"""Compare two transformed matrices: max absolute and relative difference."""
import sys
def read(f):
    return {l.split('\t')[0].strip('"'): [float(x) for x in l.rstrip('\n').split('\t')[1:]] for l in open(f) if l.strip()}
a, b = read(sys.argv[1]), read(sys.argv[2])
if set(a) != set(b):
    print("ids differ", len(a), len(b)); sys.exit(1)
ma = mr = 0.0; exact = n = 0
for k in a:
    for x, y in zip(a[k], b[k]):
        n += 1; d = abs(x - y); ma = max(ma, d); mr = max(mr, d / max(abs(y), 1e-300))
        exact += x == y
print(f"max abs {ma:.3g} max rel {mr:.3g} identical {exact}/{n}")
sys.exit(0 if ma < float(sys.argv[3] if len(sys.argv) > 3 else 1e-6) else 1)
