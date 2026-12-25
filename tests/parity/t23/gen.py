# test inputs for t23 (homerTools / getMappableRegions); deterministic
import random, math, os
R = random.Random(23)
os.makedirs('in', exist_ok=True)
def rseq(n, alpha='ACGT'):
    return ''.join(R.choice(alpha) for _ in range(n))
def qual(n, drop=None):
    q = []
    for i in range(n):
        v = R.randint(30, 40)
        if drop is not None and i >= drop: v = R.randint(2, 15)
        q.append(chr(v + 33))
    return ''.join(q)
AD = 'AGATCGGAAGAGCACACGTCT'
def read(i, mate=''):
    L = R.randint(40, 100)
    s = rseq(L)
    r = R.random()
    if r < 0.4:   # 3' adapter at a random position (possibly partial)
        p = R.randint(5, L - 3)
        s = (s[:p] + AD)[:L]
    elif r < 0.5: # some Ns
        s = ''.join(c if R.random() > 0.05 else 'N' for c in s)
    drop = R.randint(20, L) if R.random() < 0.3 else None
    return s, qual(L, drop)
def fastq(path, n, mate=None):
    with open(path, 'w') as f:
        for i in range(n):
            s, q = read(i)
            f.write('@read%d/%s extra\n%s\n+\n%s\n' % (i, mate or '1', s, q))
R.seed(1); fastq('in/r1.fastq', 3000)
R.seed(2); fastq('in/lib_R1.fastq', 1500, '1')
R.seed(3); fastq('in/lib_R2.fastq', 1500, '2')
# FASTA reads for trim (FASTA input path)
R.seed(4)
with open('in/reads.fa', 'w') as f:
    for i in range(500):
        s, q = read(i)
        f.write('>r%d\n%s\n' % (i, s))
# barcoded reads: 6 bp barcode + read
R.seed(5)
BC = ['ACGTAC', 'TTGACA', 'GGCCTA', 'CATGCA', 'AGAGAG']
W = [0.4, 0.25, 0.2, 0.1, 0.03]
with open('in/bc.fastq', 'w') as f:
    for i in range(4000):
        x = R.random(); acc = 0; b = None
        for bb, w in zip(BC, W):
            acc += w
            if x < acc: b = bb; break
        if b is None: b = rseq(6)
        s, q = read(i)
        q2 = qual(6) if R.random() > 0.1 else ''.join(chr(R.randint(2, 20) + 33) for _ in range(6))
        f.write('@bc%d\n%s\n+\n%s\n' % (i, b + s, q2 + q))
# truseq headers
R.seed(6)
TS = ['ACGTACGT', 'TTGACA', 'GGCCTAGG', 'CATG', 'NNNNNN']
with open('in/ts.fastq', 'w') as f:
    for i in range(3000):
        b = R.choice(TS) if R.random() < 0.9 else rseq(R.randint(4, 9))
        s, q = read(i)
        f.write('@M01:12:FC:1:1101:%d:%d 1:N:0:%s\n%s\n+\n%s\n' % (1000 + i, 2000 + i, b, s, q))
# sequences for freq
R.seed(7)
with open('in/seqs.tsv', 'w') as t, open('in/seqs.fa', 'w') as fa, open('in/seqs.fq', 'w') as fq:
    for i in range(400):
        L = R.choice([200, 200, 200, 150, 250])
        s = rseq(L, 'ACGTACGTacgtN')
        t.write('s%d\t%s\n' % (i, s))
        fa.write('>s%d\n' % i)
        for j in range(0, L, 70): fa.write(s[j:j + 70] + '\n')
        fq.write('@s%d\n%s\n+\n%s\n' % (i, s, qual(L)))
# distance matrices / data matrices for cluster
R.seed(8)
n = 25
pts = [(R.gauss(0, 1) + (i % 3) * 3, R.gauss(0, 1) + (i % 2) * 2) for i in range(n)]
names = ['g%d' % i for i in range(n)]
with open('in/dist.txt', 'w') as f:
    f.write('name\t' + '\t'.join(names) + '\n')
    for i in range(n):
        f.write(names[i] + '\t' + '\t'.join('%.4f' % math.dist(pts[i], pts[j]) for j in range(n)) + '\n')
with open('in/dist2.txt', 'w') as f:
    f.write('name\tdesc\t' + '\t'.join(names) + '\n')
    for i in range(n):
        f.write(names[i] + '\tx' + str(i) + '\t' + '\t'.join('%.4f' % (1.0 / (1 + math.dist(pts[i], pts[j]))) for j in range(n)) + '\n')
with open('in/data.txt', 'w') as f:
    m = 40
    f.write('gene\t' + '\t'.join('e%d' % j for j in range(7)) + '\n')
    for i in range(m):
        base = [R.gauss(0, 1) for _ in range(7)]
        grp = i % 4
        f.write('d%d\t' % i + '\t'.join('%.3f' % (b + (2 if j % 4 == grp else 0)) for j, b in enumerate(base)) + '\n')
with open('in/clA.txt', 'w') as f:
    for i in range(0, n, 3): f.write('g%d\tA\n' % i)
with open('in/clB.txt', 'w') as f:
    for i in range(1, n, 4): f.write('g%d\n' % i)
    f.write('notthere\n')
# BED/peak regions for extract: strands, edges, names
with open('in/regions.bed', 'w') as f:
    f.write('track name=x\n')
    f.write('chr21\t5010000\t5010200\tr1\t0\t+\n')
    f.write('chr21\t5010100\t5010300\tr2\t0\t-\n')
    f.write('chr21\t46709900\t46710100\tpastEnd\t0\t+\n')
    f.write('chr21\t46709983\t46709990\tlast\t0\t-\n')
    f.write('chr22\t0\t100\tstart0\t0\t+\n')
    f.write('chr22\t20000000\t20000500\tbig\t0\t-\n')
    f.write('chr22\t20000100\t20000150\tinside\t0\t+\n')
    f.write('chr22\t60000000\t60000100\tbeyond\t0\t+\n')
    f.write('chrUn_nope\t100\t200\tnochr\t0\t+\n')
    f.write('chr21\t9000000\t9000060\tlowercase\t0\t+\n')
    for i in range(200):
        c = R.choice(['chr21', 'chr22'])
        s = R.randint(10_000_000, 40_000_000)
        f.write('%s\t%d\t%d\tb%d\t0\t%s\n' % (c, s, s + R.randint(1, 3000), i, R.choice('+-')))
with open('in/regions.txt', 'w') as f:
    f.write('#peak file\n')
    f.write('p1\tchr21\t-5\t50\t+\n')
    f.write('p2\tchr21\t30000000\t30000400\t-\n')
    f.write('p2\tchr21\t30000000\t30000400\t+\n')
    f.write('p3\tchr22\t17000000\t17001000\t1\n')
    f.write('p4\tchr22\t17000500\t17000600\t0\n')
    for i in range(150):
        s = R.randint(15_000_000, 45_000_000)
        f.write('q%d\tchr21\t%d\t%d\t%s\n' % (i, s, s + R.randint(50, 600), R.choice('+-')))
with open('in/slice.bed', 'w') as f:
    R.seed(9)
    for i in range(300):
        c, L = R.choice([('chr22b', 600000), ('chr22c', 300000)])
        s = R.randint(-50, L)
        f.write('%s\t%d\t%d\tx%d\t0\t%s\n' % (c, max(s, 0), s + R.randint(1, 800), i, R.choice('+-')))
