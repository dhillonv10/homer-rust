# GO output of findGO.pl (run by findMotifs.pl): rows as a set, comma-separated
# gene lists sorted (HOMER prints them in Perl hash order)
import sys, re
def norm_txt(p):
    L = open(p).read().split('\n')
    rows = []
    for l in L[1:]:
        if not l: continue
        f = l.split('\t')
        for k in (9, 10):
            if len(f) > k: f[k] = ','.join(sorted(f[k].split(',')))
        rows.append('\t'.join(f))
    return [L[0]] + sorted(rows)
def norm_html(p):
    t = open(p).read()
    head, _, rest = t.partition('<TR><TH>')
    rows = re.findall(r'<TR><TD>(.*?)</TD></TR>', rest, re.S)
    out = []
    for r in rows:
        cells = r.replace('\n', '').split('</TD><TD>')
        cells[-1] = ','.join(sorted(cells[-1].split(',')))
        out.append('|'.join(cells))
    return [head] + sorted(out)
f = sys.argv[1]
print('\n'.join(norm_html(f) if f.endswith('.html') else norm_txt(f)))
