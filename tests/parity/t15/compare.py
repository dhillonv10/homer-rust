# compare two write.table outputs: ids/order identical, numbers within tol
import sys, math
def rd(p):
    return [l.rstrip('\n').split('\t') for l in open(p)]
a, b = rd(sys.argv[1]), rd(sys.argv[2])
tol = 1e-9
res = {'rows': len(a), 'identical_text': open(sys.argv[1]).read() == open(sys.argv[2]).read()}
if len(a) != len(b) or a[0] != b[0]:
    print("MISMATCH shape/header", len(a), len(b), a[0], b[0]); sys.exit(1)
maxrel = {h: 0.0 for h in a[0][1:]}
bad = 0; order_bad = 0; ndiff = 0
for ra, rb in zip(a[1:], b[1:]):
    if ra[0] != rb[0]:
        order_bad += 1
    for h, x, y in zip(a[0][1:], ra[1:], rb[1:]):
        if x == y: continue
        ndiff += 1
        try: fx, fy = float(x), float(y)
        except: bad += 1; continue
        if math.isnan(fx) and math.isnan(fy): continue
        d = abs(fx - fy); s = max(abs(fx), abs(fy))
        rel = d / s if s > 1e-300 else d
        if abs(fx) < 1e-12 and abs(fy) < 1e-12: rel = d
        maxrel[h] = max(maxrel[h], rel)
        if rel > tol: bad += 1
print("rows=%d order_mismatch=%d differing_cells=%d bad=%d identical=%s maxrel=%s" % (len(a)-1, order_bad, ndiff, bad, res['identical_text'], " ".join("%s:%.2g" % (k, v) for k, v in maxrel.items())))
sys.exit(1 if (bad or order_bad) else 0)
