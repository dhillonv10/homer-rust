#!/usr/bin/env python3
"""Inputs for getDiffExpression.pl: HOMER-format tables with simulated counts."""
import random, math
random.seed(11)
def nb(mu, disp):
    if disp <= 0: return poisson(mu)
    shape = 1 / disp
    lam = random.gammavariate(shape, mu / shape)
    return poisson(lam)
def poisson(l):
    if l > 500: return max(0, int(random.gauss(l, math.sqrt(l)) + 0.5))
    L = math.exp(-l); k = 0; p = 1.0
    while True:
        p *= random.random()
        if p <= L: return k
        k += 1
def counts(n, groups, de=0.1, disp=0.08, zero=0.03):
    rows = []
    for i in range(n):
        base = math.exp(random.uniform(math.log(2), math.log(5000)))
        fc = {g: 1.0 for g in set(groups)}
        if random.random() < de:
            g = random.choice(sorted(set(groups)))
            fc[g] = random.choice([0.2, 0.3, 3, 5])
        if random.random() < zero:
            rows.append([0] * len(groups)); continue
        sf = [1, 0.8, 1.3, 1.1, 0.9, 1.2, 0.7, 1.0][:len(groups)]
        rows.append([nb(base * fc[g] * sf[k % len(sf)], disp) for k, g in enumerate(groups)])
    return rows
def repeats(name, n, groups, **kw):
    c = counts(n, groups, **kw)
    tot = [sum(r[k] for r in c) * 3.1 for k in range(len(groups))]
    hdr = ["Transcript/RepeatID (cmd=analyzeRepeats.pl rna hg38 -raw -d ...)", "chr", "start", "end", "strand", "Length", "Copies", "Annotation/Divergence"]
    hdr += [f"rna{k}/ FPKM ({tot[k]:.1f} Total, normalization factor = 1.00, effective total = 10000000)" for k in range(len(groups))]
    with open(name, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for i, r in enumerate(c):
            s = random.randint(1, 10**8)
            f.write("\t".join([f"NM_{i:06d}", f"chr{1 + i % 5}", str(s), str(s + 2000), "+", "2000", "1", f"G{i}|x|y"] + [str(v) for v in r]) + "\n")
def peaks(name, n, groups):
    c = counts(n, groups, disp=0.05)
    hdr = ["PeakID (cmd=annotatePeaks.pl peaks.txt hg38 -d ...)", "Chr", "Start", "End", "Strand", "Peak Score", "Focus Ratio/Region Size", "Annotation", "Detailed Annotation", "Distance to TSS", "Nearest PromoterID", "Entrez ID", "Nearest Unigene", "Nearest Refseq", "Nearest Ensembl", "Gene Name", "Gene Alias", "Gene Description", "Gene Type"]
    hdr += [f"chip{k}/ Tag Count in given bp ({sum(r[k] for r in c) * 2.0:.1f} Total, normalization factor = 1.00, effective total = 10000000)" for k in range(len(groups))]
    with open(name, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for i, r in enumerate(c):
            s = random.randint(1, 10**8)
            f.write("\t".join([f"peak{i}", f"chr{1 + i % 3}", str(s), str(s + 200), "+", "10", "NA", "Intergenic", "Intergenic", "1000", "NM_1", "1", "", "NM_1", "", "G", "", "", "protein-coding"] + [f"{v:.2f}" for v in r]) + "\n")
def tads(name, n, groups):
    hdr = ["#TADid", "chr", "start", "end", "strand", "score", "a", "b", "c", "d"] + [f"exp{k}" for k in range(len(groups))]
    with open(name, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for i in range(n):
            mu = random.uniform(0.5, 3); d = random.choice([0, 0, 0, 0.8])
            f.write("\t".join([f"tad{i}", "chr1", str(i * 100000), str(i * 100000 + 90000), "+", "1", "0", "0", "0", "0"] + [f"{random.gauss(mu + (d if g == groups[-1] else 0), 0.2):.4f}" for g in groups]) + "\n")
def pc1(name, n, groups):
    hdr = ["PeakID (cmd=annotatePeaks.pl tiles hg38 -bedGraph ...)", "Chr", "Start", "End", "Strand"] + [f"x{k}" for k in range(14)] + [f"pc{k}.bedGraph" for k in range(len(groups))]
    with open(name, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for i in range(n):
            chrn = f"chr{1 + i // (n // 2)}"
            pos = (i % (n // 2)) * 25000
            flip = 1 if (i // 40) % 3 == 1 else 0
            base = math.sin(i / 15.0) * 30
            vals = [random.gauss(base if not (flip and g == groups[-1]) else -base, 3) for g in groups]
            f.write("\t".join([f"t{i}", chrn, str(pos), str(pos + 25000), "+"] + ["0"] * 14 + [f"{v:.3f}" for v in vals]) + "\n")
repeats("r2x2.txt", 3000, ["a", "a", "b", "b"])
repeats("r3x3.txt", 4000, ["a", "a", "a", "b", "b", "b", "c", "c", "c"])
repeats("r1x1.txt", 2000, ["a", "b"])
repeats("r2x2b.txt", 2500, ["a", "a", "b", "b"], disp=0.15)
repeats("r4x4.txt", 6000, ["a"] * 4 + ["b"] * 4)
repeats("r7x7.txt", 1500, ["a"] * 7 + ["b"] * 7, disp=0.05)
peaks("p2x2.txt", 2000, ["a", "a", "b", "b"])
tads("tad.txt", 800, ["a", "a", "b", "b"])
pc1("pc1.txt", 1200, ["a", "a", "b", "b"])
