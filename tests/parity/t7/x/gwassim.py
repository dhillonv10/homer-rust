# Simulated UCSC gwasCatalog.txt (hg38 table dump: bin chrom chromStart chromEnd name pubMedID
# author pubDate journal title trait initSample replSample region genes riskAllele riskAlFreq
# pValue pValueMlog pValueText orOrBeta ci95 platform cnv) for analyzeRepeats -gwasCatalog.
# SNPs fall in genes/exons of genes.gtf, in repeats.txt, in hg38.rna genes on other chromosomes,
# and at random; some studies share a SNP, some genes get several.
import random, re, sys
random.seed(7)
pos = []
for l in open('genes.gtf'):
    c = l.split('\t')
    if c[2] == 'exon' and random.random() < 0.01:
        s, e = int(c[3]), int(c[4]); pos.append((c[0], random.randint(s - 1, e - 1)))
    elif c[2] == 'transcript' and random.random() < 0.02:
        s, e = int(c[3]), int(c[4]); pos.append((c[0], random.randint(s - 1, e - 1)))
for l in open('repeats.txt'):
    c = l.split('\t')
    if random.random() < 0.01: pos.append((c[1], random.randint(int(c[2]), int(c[3]))))
for l in open('/home/user/reference/homer/data/genomes/hg38/hg38.rna'):
    c = l.split('\t')
    if c[1] not in ('chr19', 'chr21', 'chr22') and random.random() < 0.004:
        pos.append((c[1], random.randint(int(c[2]), int(c[3]))))
for ch in ('chr1', 'chr19', 'chr21', 'chr22', 'chrX'):
    for i in range(200): pos.append((ch, random.randint(1, 40000000)))
traits = ['Height', 'Body mass index', 'Type 2 diabetes', 'Crohn\'s disease', 'LDL cholesterol',
          'Schizophrenia', 'Asthma', 'Coronary artery disease', 'Breast cancer', 'Rheumatoid arthritis']
out = sys.stdout
n = 0
for ch, p in pos:
    for k in range(1 if random.random() < 0.85 else random.randint(2, 3)):
        n += 1
        rs = 'rs%d' % (1000 + n * 7 if k == 0 else 1000 + (n - k) * 7)
        tr = random.choice(traits)
        out.write('\t'.join(map(str, [585, ch, p, p + 1, rs, 20000000 + n, 'Author%d' % (n % 50), '2015-01-01',
            'Nature', 'A study of %s' % tr, tr, '1,000 cases', 'NA', '19q13', 'GENE%d' % n, rs + '-A', '0.3',
            '1E-8', '8.0', '', '1.2', '[1.1-1.3]', 'Illumina [1M]', 'N'])) + '\n')
