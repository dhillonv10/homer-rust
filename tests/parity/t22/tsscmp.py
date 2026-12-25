#!/usr/bin/env python3
"""findcsRNATSS.pl <prefix>.tss.txt / .alltss.txt: HOMER vs homer-rs, tie-aware.
usage: tsscmp.py <gtf | HOMER .tss file> <homer file> <homer-rs file>
Rows are written in Perl hash order, so they are matched by tssClusterID
(clusters with the same coordinates share an ID: those rows are paired in
sorted order). The nearest-TSS columns (symbol, gene, transcript, type) come
from annotatePeaks.pl, which picks among isoforms sharing a TSS in hash
order: those may differ when both transcripts have a TSS in common and every
transcript has the same symbol/gene/type wherever it appears in either file.
Every other column must be identical."""
import sys, re, collections

gtf, hf, rf = sys.argv[1:4]
tss = collections.defaultdict(set)
name = {}
ext = {}
for l in (open(gtf) if not gtf.endswith('.gtf') else []):
    f = l.rstrip('\n').split('\t')
    if len(f) >= 5 and f[2].isdigit() and f[3].isdigit():
        d = {'0': '+', '1': '-'}.get(f[4], f[4])
        tss[re.sub(r'-HOMER\d+$', '', f[0])].add((f[1], (int(f[2]) + int(f[3])) // 2, d))
for l in (open(gtf) if gtf.endswith('.gtf') else []):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'exon':
        continue
    a = f[8]
    tid = re.search(r'transcript_id "([^"]*)"', a)
    gid = re.search(r'gene_id "([^"]*)"', a)
    gn = re.search(r'gene_name "([^"]*)"', a)
    if not tid:
        continue
    tid = tid.group(1)
    k = (f[0], f[6])
    e = ext.setdefault((tid, k), [int(f[3]), int(f[4])])
    e[0] = min(e[0], int(f[3])); e[1] = max(e[1], int(f[4]))
    name[tid] = (gid.group(1) if gid else '', gn.group(1) if gn else '')
for (tid, (c, d)), (s, e) in ext.items():
    tss[tid].add((c, s if d == '+' else e, d))


def base(t):
    return re.sub(r'-HOMER\d+$', '', t)


TIE = (20, 22, 23, 24)


def rows(p):
    lines = open(p).read().split('\n')
    head = lines[0]
    d = collections.defaultdict(list)
    for l in lines[1:]:
        if l == '':
            continue
        f = l.split('\t')
        d[f[0]].append(f)
    for k in d:
        d[k].sort(key=lambda f: [f[i] for i in range(len(f)) if i not in TIE])
    return head, d, len([l for l in lines[1:] if l])


hh, H, hn = rows(hf)
rh, R, rn = rows(rf)
bad = []
ties = 0
if hh != rh:
    bad.append('header')
if hn != rn or set(H) != set(R):
    bad.append('row set (%d vs %d rows)' % (hn, rn))
ann = {}
for D in (H, R):
    for g in D.values():
        for f in g:
            if len(f) > 24:
                v = (f[20], f[22], f[24])
                if ann.setdefault(f[23], v) != v:
                    bad.append('nearest TSS %s annotated %s and %s' % (f[23], ann[f[23]], v))
pairs = []
for k in H:
    if k not in R:
        continue
    if len(H[k]) != len(R[k]):
        bad.append(k + ' count')
        continue
    pairs.extend((k, a, b) for a, b in zip(H[k], R[k]))
for k, a, b in pairs:
    if len(a) != len(b):
        bad.append(k + ' columns')
        continue
    oth = [i for i in range(len(a)) if i not in TIE]
    if any(a[i] != b[i] for i in oth):
        bad.append(k + ' ' + str([i for i in oth if a[i] != b[i]]))
        continue
    if all(a[i] == b[i] for i in TIE):
        continue
    ta, tb = base(a[23]), base(b[23])
    ok = bool(tss[ta] & tss[tb])
    if ok:
        ties += 1
    else:
        bad.append(k + ' nearest TSS: %s/%s vs %s/%s' % (a[20], a[23], b[20], b[23]))
if bad:
    print('DIFF', len(bad), '; '.join(bad[:5]))
    sys.exit(1)
print('same (%d rows, %d nearest-TSS ties)' % (hn, ties))
