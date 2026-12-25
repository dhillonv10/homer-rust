# gacmp.py homer.txt rs.txt [pos:<file> | mid:<file>]...
# Compare annotatePeaks tables row by row (rows keyed by peak ID). Rows whose nearest
# TSS differs are accepted when HOMER's Perl hash order could have picked either: both
# IDs have a TSS at the same position on that chromosome and |distance| is equal; the
# gene columns (Nearest PromoterID .. Gene Type) of such rows are then not compared.
# TSS position sources: pos:<file> = HOMER tss file (start+2000 / end-2000 on -),
# mid:<file> = -cTSS file (floor of the region midpoint).
# gtf:<file>: with -gtf, HOMER fills a gene's "Nearest Unigene" with the last of its
# transcripts in Perl hash order (differs between HOMER runs), so any transcript_id of
# the row's gene (Entrez ID column = gene_id) is accepted there.
import sys, re
def load(f):
    L = open(f).read().split('\n')
    return L[0], {l.split('\t')[0]: l.split('\t') for l in L[1:] if l}
hh, h = load(sys.argv[1]); rh, r = load(sys.argv[2])
hdr = hh.split('\t'); msgs = []
if hh != rh: msgs.append('header differs')
if set(h) != set(r): msgs.append('id sets differ (%d vs %d)' % (len(h), len(r)))
tss = {}; g2t = {}
for spec in sys.argv[3:]:
    kind, f = spec.split(':', 1)
    if kind == 'gtf':
        for l in open(f):
            c = l.split('\t')
            if len(c) < 9: continue
            g = re.search(r'gene_id "([^"]*)"', c[8]); t = re.search(r'transcript_id "([^"]*)"', c[8])
            if g and t: g2t.setdefault(re.sub(r'\.\d+$', '', g.group(1)), set()).add(re.sub(r'\.\d+$', '', t.group(1)))
        continue
    for l in open(f):
        c = l.rstrip('\n').split('\t')
        if l.startswith('#') or len(c) < 4 or not re.fullmatch(r'-?\d+', c[2]): continue
        m = len(c) > 4 and c[4] in ('-', '1')
        p = (int(c[2]) + int(c[3])) // 2 if kind == 'mid' else (int(c[3]) - 2000 if m else int(c[2]) + 2000)
        tss.setdefault((c[1], re.sub(r'-HOMER.*$', '', c[0])), set()).add(p)
ties = 0; diff = {}; ex = {}
for k in h:
    if k not in r: continue
    a, b = h[k], r[k]
    if len(a) > 18 and len(b) > 18 and a[10] != b[10]:
        pa = tss.get((a[1], a[10])); pb = tss.get((b[1], b[10]))
        if pa and pb and pa & pb and a[9].lstrip('-') == b[9].lstrip('-'):
            ties += 1; a = a[:9] + a[19:]; b = b[:9] + b[19:]
    if g2t and len(a) > 18 and len(b) > 18 and a[11] == b[11] and a[12] != b[12] and {a[12], b[12]} <= g2t.get(a[11], set()):
        a = a[:12] + a[13:]; b = b[:12] + b[13:]
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else None; y = b[i] if i < len(b) else None
        if x != y:
            c = hdr[i][:30] if i < len(hdr) else str(i)
            diff[c] = diff.get(c, 0) + 1; ex.setdefault(c, (k, x, y))
if diff: msgs.append('cols ' + '; '.join('%s:%d e.g. %s' % (c, n, ex[c]) for c, n in sorted(diff.items(), key=lambda x: -x[1])))
print(('ok (%d tied TSS)' % ties) if not msgs else ' | '.join(msgs))
