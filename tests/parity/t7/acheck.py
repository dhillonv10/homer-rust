#!/usr/bin/env python3
"""Compare two analyzeRepeats tables whose differences may only be the ones
HOMER itself leaves to Perl's hash order.
  x: same rows in any order
  c: same rows but for chr/start/end/strand of condensed entries
  g: one transcript per gene; a different pick must have identical values
  q: quantile normalised; same values per column, same value for untied rows
     (needs the un-normalised table as a third file)
"""
import sys
mode, hf, rf = sys.argv[1:4]
def rd(f):
    rows = {}
    with open(f) as fh:
        head = fh.readline()
        for l in fh:
            c = l.rstrip('\n').split('\t'); rows[c[0]] = c
    return head, rows
hh, h = rd(hf); rh, r = rd(rf)
ok = hh == rh
if mode == 'x':
    ok = ok and h == r
elif mode == 'c':
    ok = ok and h.keys() == r.keys() and all(h[k][5:] == r[k][5:] for k in h)
elif mode == 'g':
    gene = lambda c: c[7].split('|')[2]
    hg = {gene(c): c for c in h.values()}; rg = {gene(c): c for c in r.values()}
    ok = ok and len(hg) == len(h) and len(rg) == len(r) and hg.keys() == rg.keys()
    ok = ok and all(hg[g] == rg[g] or hg[g][8:] == rg[g][8:] for g in hg)
elif mode == 'q':
    _, base = rd(sys.argv[4])
    ok = ok and h.keys() == r.keys() == base.keys()
    ncol = len(next(iter(h.values())))
    for col in range(8, ncol):
        ok = ok and sorted(c[col] for c in h.values()) == sorted(c[col] for c in r.values())
        seen = {}
        for c in base.values(): seen[c[col]] = seen.get(c[col], 0) + 1
        ok = ok and all(h[k][col] == r[k][col] for k in h if seen[base[k][col]] == 1)
        ok = ok and all(h[k][:8] == r[k][:8] for k in h)
print('same' if ok else 'different')
sys.exit(0 if ok else 1)
