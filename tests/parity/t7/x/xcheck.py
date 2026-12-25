#!/usr/bin/env python3
"""Compare two analyzeRepeats tables up to what HOMER leaves to Perl's hash order.
  x: same rows in any order
  c: same rows but for chr/start/end/strand of condensed entries
  g: one transcript per gene (gene = 3rd field of the GTF annotation); a different pick
     must have identical values
  o: like g, with the gene taken from HOMER's own gene table (the row's name field and
     its values decide: rows of the same annotation whose values tie may differ)
  r: -log/-sqrt add random numbers: same rows, same Length/Copies/Annotation
  s: HOMER's rows are a subset of ours, the rest fitting in an unflushed 8 KB buffer
Prints 'same' or what differs; exit 1 if different.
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
why = []
if hh != rh: why.append('header')
if mode == 'x':
    if h != r:
        d = [k for k in h if h[k] != r.get(k)] + [k for k in r if k not in h]
        why.append('%d rows differ (h %d, r %d), e.g. %s' % (len(d), len(h), len(r), d[:3]))
elif mode == 'c':
    if h.keys() != r.keys() or any(h[k][5:] != r[k][5:] for k in h): why.append('rows')
elif mode in 'go':
    # g: gene = GTF gene id; o: gene = the annotation HOMER's gene table gave
    key = (lambda c: c[7].split('|')[2]) if mode == 'g' else (lambda c: c[7])
    hg = {}; rg = {}
    for c in h.values(): hg.setdefault(key(c), []).append(c)
    for c in r.values(): rg.setdefault(key(c), []).append(c)
    if hg.keys() != rg.keys(): why.append('genes')
    else:
        for g in hg:
            if sorted(x[8:] for x in hg[g]) != sorted(x[8:] for x in rg[g]):
                why.append('values of ' + g); break
            # the same pick: the same row (but for condensed coordinates)
            bad = [x[0] for x in hg[g] if x[0] in r and r[x[0]][5:] != x[5:]]
            if bad: why.append('row ' + bad[0]); break
elif mode == 's':
    # HOMER reads back a file it has not flushed (printExpression with genome "none"):
    # its rows are ours less those whose IDs sat in the unflushed tail (< 8 KB)
    extra = [k for k in r if k not in h]
    if any(r.get(k) != h[k] for k in h): why.append('rows')
    if sum(len(k) + 1 for k in extra) > 8192 + 200: why.append('%d extra rows' % len(extra))
elif mode == 'r':
    if h.keys() != r.keys() or any(h[k][5:8] != r[k][5:8] for k in h): why.append('rows')
print('same' if not why else 'different: ' + '; '.join(why))
sys.exit(0 if not why else 1)
