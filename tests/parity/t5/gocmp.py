# Compare findGO output directories: rows as sets, gene lists sorted (HOMER prints them in hash order).
import sys, os, re
a, b = sys.argv[1], sys.argv[2]
def norm_txt(p):
    L = open(p).read().split('\n')
    rows = set()
    for l in L[1:]:
        if not l: continue
        f = l.split('\t')
        if len(f) > 9: f[9] = ','.join(sorted(f[9].split(',')))
        if len(f) > 10: f[10] = ','.join(sorted(f[10].split(',')))
        rows.add('\t'.join(f))
    return L[0], rows
def norm_html(p):
    t = open(p).read()
    head, _, rest = t.partition('<TR><TH>')
    rows = re.findall(r'<TR><TD>(.*?)</TD></TR>', rest, re.S)
    out = set()
    for r in rows:
        cells = r.replace('\n', '').split('</TD><TD>')
        cells[-1] = ','.join(sorted(cells[-1].split(',')))
        out.add('|'.join(cells))
    return head, out
fa = sorted(os.listdir(a)) if os.path.isdir(a) else []
fb = sorted(os.listdir(b)) if os.path.isdir(b) else []
if fa != fb: print('files differ', set(fa) ^ set(fb)); sys.exit()
bad = []
for f in fa:
    n = norm_html if f.endswith('.html') else norm_txt
    if n(os.path.join(a, f)) != n(os.path.join(b, f)): bad.append(f)
print('ok (%d files)' % len(fa) if not bad else 'DIFF ' + ' '.join(bad))
