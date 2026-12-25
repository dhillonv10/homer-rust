#!/usr/bin/env python3
"""Inputs for pcmp.sh: p-value and logp matrices with ties, NA, tiny values,
logp values past double range, a single cell, CRLF line ends."""
import random
random.seed(7)
def w(name, rows, cols, gen):
    with open(name, 'w') as f:
        f.write("ID\t" + "\t".join(f"c{j}" for j in range(cols)) + "\n")
        for i in range(rows):
            f.write(f"g{i}\t" + "\t".join(gen(i, j) for j in range(cols)) + "\n")
def p(i, j):
    r = random.random()
    if r < 0.05: return "1"
    if r < 0.10: return "0.05"
    if r < 0.15: return f"{random.random()*1e-12:.6g}"
    return f"{random.random():.6g}"
w("p1.txt", 400, 3, p)
w("p2.txt", 5000, 4, lambda i, j: repr(random.random()**3))
w("p3.txt", 300, 2, lambda i, j: "NA" if random.random() < 0.1 else f"{random.random():.4g}")
def lp(i, j):
    v = random.expovariate(0.3)
    if random.random() < 0.02: v = random.uniform(300, 900)
    return f"{-v:.5f}" if random.random() < 0.8 else f"{v:.5f}"
w("lp1.txt", 600, 3, lp)
w("lp2.txt", 50, 2, lambda i, j: f"{-random.expovariate(0.1):.3f}")
w("one.txt", 1, 1, lambda i, j: "0.03")
open("crlf.txt", "w").write("ID\ta\tb\r\nx\t0.1\t0.2\r\ny\t0.01\t0.5\r\n")
