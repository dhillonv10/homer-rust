#!/usr/bin/env python3
"""Simulate csRNA-seq / input / RNA-seq 5'-end reads around refGene TSSs.
usage: sim.py <gtf> <outdir>"""
import sys, random, math, collections

gtf, outdir = sys.argv[1], sys.argv[2]
chrlen = {'chr19': 58617616, 'chr21': 46709983, 'chr22': 50818468}
tx = collections.OrderedDict()
for l in open(gtf):
    f = l.rstrip('\n').split('\t')
    if f[2] != 'exon' or f[0] not in chrlen:
        continue
    tid = f[8].split('transcript_id "')[1].split('"')[0]
    t = tx.setdefault(tid, {'c': f[0], 'd': f[6], 'ex': []})
    t['ex'].append((int(f[3]), int(f[4])))
for t in tx.values():
    t['ex'].sort()
    t['tss'] = t['ex'][0][0] if t['d'] == '+' else t['ex'][-1][1]

R = random.Random(17)
# expression per unique TSS
tsss = sorted({(t['c'], t['tss'], t['d']) for t in tx.values()})
level = {}
for k in tsss:
    if R.random() < 0.55:
        level[k] = math.exp(R.gauss(2.5, 1.3))
expressed = [t for t in tx.values() if (t['c'], t['tss'], t['d']) in level]
# enhancers: random intergenic bidirectional sites
enh = []
for c, L in chrlen.items():
    for _ in range({'chr19': 500, 'chr21': 200, 'chr22': 250}[c]):
        enh.append((c, R.randint(1000000, L - 1000000), math.exp(R.gauss(1.5, 0.9))))


def pois(r, lam):
    if lam > 50:
        return max(0, int(round(r.gauss(lam, math.sqrt(lam)))))
    L, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= r.random()
        if p <= L:
            return k
        k += 1


def exon_pos(r, t):
    tot = sum(e - s + 1 for s, e in t['ex'])
    x = r.randrange(tot)
    for s, e in t['ex']:
        if x < e - s + 1:
            return s + x
        x -= e - s + 1


def emit(out, c, p, d, ln=25):
    # p = 1-based 5' end
    if d == '+':
        s = p - 1
    else:
        s = p - ln
    if s < 0:
        return
    out.append((c, s, s + ln, d))


def sim(name, seed, scale, tssw, rnaw, noise, antis=True):
    r = random.Random(seed)
    reads = []
    for (c, p, d), lv in level.items():
        lam = lv * scale * tssw * math.exp(r.gauss(0, 0.25))
        for _ in range(pois(r, lam)):
            off = int(round(r.gauss(0, 4))) if r.random() < 0.8 else r.randint(-60, 60)
            emit(reads, c, p + off if d == '+' else p - off, d)
        if antis and r.random() < 0.6:
            q = p - 180 if d == '+' else p + 180
            od = '-' if d == '+' else '+'
            for _ in range(pois(r, lam * 0.3)):
                emit(reads, c, q + int(round(r.gauss(0, 5))), od)
    for c, p, lv in enh:
        lam = lv * scale * tssw
        for d, q in (('+', p + 90), ('-', p - 90)):
            for _ in range(pois(r, lam)):
                emit(reads, c, q + int(round(r.gauss(0, 5))), d)
    if rnaw > 0:
        for t in expressed:
            lv = level[(t['c'], t['tss'], t['d'])]
            for _ in range(pois(r, lv * scale * rnaw)):
                emit(reads, t['c'], exon_pos(r, t), t['d'])
    for c, L in chrlen.items():
        for _ in range(int(noise * L / 1e6)):
            emit(reads, c, r.randint(100000, L - 100000), r.choice('+-'))
    reads.sort()
    with open(f'{outdir}/{name}.bed', 'w') as o:
        for i, (c, s, e, d) in enumerate(reads):
            o.write(f'{c}\t{s}\t{e}\tr{i}\t0\t{d}\n')
    print(name, len(reads))


sim('csA', 1, 1.0, 6.0, 0.4, 40)
sim('csB', 2, 0.8, 6.0, 0.5, 40)
sim('csC', 3, 1.2, 5.0, 0.3, 50)
sim('inp', 4, 1.0, 0.6, 2.5, 40, antis=False)
sim('rna', 5, 1.0, 0.05, 12.0, 30, antis=False)
