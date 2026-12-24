# Simulated conservation tracks (digits 0-9 per base, smooth-ish) for the
# hg38 package, so -cons can be compared with HOMER. Written as FASTA, 50 per line.
import os, sys, random
out = '/home/user/reference/homer/data/genomes/hg38/conservation'
sizes = dict(l.split() for l in open('/home/user/reference/homer/data/genomes/hg38/chrom.sizes'))
table = bytes((48 + (b * 10 >> 8)) for b in range(256))
random.seed(3)
for chr in ['chr1', 'chr19', 'chr21', 'chr22']:
    n = int(sizes[chr])
    with open(f'{out}/{chr}.fa', 'wb') as f:
        f.write(f'>{chr}\n'.encode())
        done = 0
        while done < n:
            k = min(5_000_000, n - done)
            raw = os.urandom(k).translate(table)
            for i in range(0, k, 50):
                f.write(raw[i:i + 50]); f.write(b'\n')
            done += k
    print(chr, n, file=sys.stderr)
