import sys, collections, re
# numcmp.py homer_file homer-rs_file homer_log: every PC column/track within
# 1e-9 of the chromosome's largest |value|. PC1's sign must match where
# HOMER's seed ratios decided it (pos != neg); elsewhere it is arbitrary.
def read(f):
    tracks, d = [], None
    for l in open(f):
        if l.startswith('#'): continue
        if l.startswith('track'):
            d = {}; tracks.append(d); continue
        c = l.rstrip('\n').split('\t')
        if len(c) >= 6:
            if not tracks: tracks.extend({} for _ in c[5:])
            for t, x in zip(tracks, c[5:]): t[(c[1], c[2])] = float(x)
        else: d[(c[0], c[1])] = float(c[3])
    return tracks
h, r = read(sys.argv[1]), read(sys.argv[2])
ratios = [float(x) for x in re.findall(r'Ratio of (?:pos|neg) in active to inactive: (\S+)', open(sys.argv[3]).read())]
chrs = sorted({k[0] for t in h for k in t})
decided = {c: i * 2 + 1 < len(ratios) and ratios[2 * i] != ratios[2 * i + 1] for i, c in enumerate(chrs)}
bad = 0
if len(h) != len(r): print('track count differs'); sys.exit(1)
for ti, (ht, rt) in enumerate(zip(h, r)):
    if set(ht) != set(rt): print('regions differ', ti, len(ht), len(rt)); bad = 1; continue
    by = collections.defaultdict(list)
    for k in ht: by[k[0]].append((ht[k], rt[k]))
    for c, v in by.items():
        s = 1 if sum(x * y for x, y in v) >= 0 else -1
        if ti == 0 and decided.get(c) and s < 0: print(c, 'sign differs'); bad = 1
        sc = max(abs(x) for x, _ in v) or 1
        md = max(abs(x - s * y) for x, y in v) / sc
        if md > 1e-9: print(c, 'track', ti, 'rel diff', md); bad = 1
sys.exit(bad)
