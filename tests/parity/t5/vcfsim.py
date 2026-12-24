# Simulated VCF over the peak regions of peaks2.txt (for -vcf parity tests).
import random
random.seed(7)
peaks = []
for l in open('peaks2.txt'):
    if l.startswith('#'): continue
    f = l.split('\t')
    peaks.append((f[1], int(f[2]), int(f[3])))
pos = {}
for c, s, e in peaks:
    m = (s + e) // 2
    for _ in range(random.randint(0, 4)):
        pos.setdefault(c, set()).add(m + random.randint(-1200, 1200))
for c in list(pos):
    for _ in range(300):
        pos[c].add(random.randint(1, 5_000_000))
def key(c):
    t = c[3:]
    return (0, int(t)) if t.isdigit() else (1, t)
samples = ['s1', 'NA12878', 'kid', 's4']
out = open('sim.vcf', 'w')
out.write('##fileformat=VCFv4.2\n##source=sim\n')
out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
B = 'ACGT'
for c in sorted(pos, key=key):
    for p in sorted(pos[c]):
        r = random.random()
        if r < 0.7:
            ref = random.choice(B); alt = random.choice([b for b in B if b != ref])
        elif r < 0.8:
            ref = random.choice(B); alt = ref + ''.join(random.choice(B) for _ in range(random.randint(1, 4)))
        elif r < 0.9:
            ref = ''.join(random.choice(B) for _ in range(random.randint(2, 5))); alt = ref[0]
        else:
            ref = random.choice(B); alt = ','.join(random.sample([b for b in B if b != ref], 2))
        na = alt.count(',') + 2
        gts = []
        for _ in samples:
            q = random.random()
            if q < 0.1: g = '.'
            elif q < 0.2: g = './.:3'
            elif q < 0.5: g = '%d|%d:%d' % (random.randrange(na), random.randrange(na), random.randint(1, 60))
            else: g = '%d/%d' % (random.randrange(na), random.randrange(na))
            gts.append(g)
        out.write('\t'.join([c, str(p), '.', ref, alt, '50', 'PASS', '.', 'GT:DP'] + gts) + '\n')
