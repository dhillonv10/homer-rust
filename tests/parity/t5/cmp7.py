# Compare annotatePeaks tables row by row (rows keyed by peak ID); report column differences.
import sys
from collections import Counter
def load(f):
    L = open(f).read().split('\n')
    return L[0], {l.split('\t')[0]: l.split('\t') for l in L[1:] if l}
hh, h = load(sys.argv[1]); rh, r = load(sys.argv[2])
hdr = hh.split('\t'); 
msgs = []
if hh.split('\t')[1:] != rh.split('\t')[1:]: msgs.append('header differs')
if set(h) != set(r): msgs.append('id sets differ (%d vs %d)' % (len(h), len(r)))
# TSS positions per (chr, id) from the package, for tie checks
tss = {}
import os
pkg = '/home/user/reference/homer/data/genomes/hg38/hg38.tss'
for l in open(pkg):
    f = l.rstrip('\n').split('\t')
    if len(f) < 5 or l.startswith('#'): continue
    m = f[4] in ('-', '1')
    tss.setdefault((f[1], f[0].split('-HOMER')[0]), set()).add(int(f[3]) - 2000 if m else int(f[2]) + 2000)
for extra in sys.argv[3:]:
    for l in open(extra):
        f = l.rstrip('\n').split('\t')
        if len(f) < 5 or l.startswith('#'): continue
        m = f[4] in ('-', '1')
        tss.setdefault((f[1], f[0].split('-HOMER')[0]), set()).add(int(f[3]) - 2000 if m else int(f[2]) + 2000)
gcols = set(range(10, 19))
ties = 0
diff = Counter(); ex = {}
for k in h:
    if k not in r: continue
    a, b = h[k], r[k]
    if len(a) > 9 and len(b) > 9 and a[10] != b[10]:
        ta = [v for (c, i), v in tss.items() if False]
        pa = tss.get((a[1], a[10])); pb = tss.get((b[1], b[10]))
        if pa and pb and pa & pb and a[9].lstrip("-") == b[9].lstrip("-"):
            ties += 1
            a = a[:9] + a[19:]; b = b[:9] + b[19:]
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else None; y = b[i] if i < len(b) else None
        if x != y:
            c = hdr[i][:30] if i < len(hdr) else str(i)
            diff[c] += 1; ex.setdefault(c, (k, x, y))
if diff: msgs.append('cols ' + '; '.join('%s:%d e.g. %s' % (c, n, ex[c]) for c, n in diff.most_common()))
print(('ok (%d tied TSS)' % ties) if not msgs else ' | '.join(msgs))
