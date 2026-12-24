import sys,collections,re
# usage: cmp.py homer.txt rust.txt tss.txt gtf  -- column-wise comparison allowing HOMER's own run-to-run ties
hf,rf,tssf,gtf=sys.argv[1:5]
GID=len(sys.argv)>5
if GID: tssf='h.tssgid.txt'
tss={}
for l in open(tssf):
    c=l.rstrip('\n').split('\t'); d=c[4]
    p=int(c[2])+2000
    if GID: tss[(c[1],c[0])]={(c[1],p)}
    else: tss.setdefault(re.sub(r'-HOMER.*$','',c[0]),set()).add((c[1],p))
gnames=collections.defaultdict(set); t2g=collections.defaultdict(set); g2t=collections.defaultdict(set)
for l in open(gtf):
    c=l.split('\t')
    if len(c)<9: continue
    g=re.search(r'gene_id "([^"]*)"',c[8]); t=re.search(r'transcript_id "([^"]*)"',c[8])
    if g and t:
        sv=lambda x: re.sub(r'\.\d+$','',x)
        gg=sv(g.group(1)); t2g[sv(t.group(1))].add(gg); g2t[gg].add(sv(t.group(1)))
        nm=re.search(r'gene_name "([^"]*)"',c[8])
        if nm: gnames[gg].add(nm.group(1))
def load(f):
    L=open(f).read().split('\n'); d={}
    for l in L[1:]:
        if l: c=l.split('\t'); d[c[0]]=c
    return L[0],d
h0,h=load(hf); r0,r=load(rf)
cnt=collections.Counter(); bad=[]
if h0!=r0: cnt['header']+=1
if set(h)!=set(r): cnt['idset']+=1
GENE=(9,10,11,12,15)
for k,a in h.items():
    c=r.get(k)
    if c is None: continue
    n=max(len(a),len(c)); a=a+['']*(n-len(a)); c=c+['']*(n-len(c))
    diff=[i for i in range(n) if a[i]!=c[i]]
    if not diff: cnt['identical']+=1; continue
    if any(i not in GENE for i in diff): cnt['REAL']+=1; bad.append((a,c)); continue
    ok=True
    if a[10]!=c[10]:
        if GID:
            if tss.get((a[1],a[10]))!=tss.get((c[1],c[10])): ok=False
        elif not (tss.get(a[10],set()) & tss.get(c[10],set())) : ok=False
    if abs(int(a[9]))!=abs(int(c[9])): ok=False
    if (c[11]!=re.sub(r'\.\d+$','',c[10]) if GID else c[11] not in t2g.get(re.sub(r'\.\d+$','',c[10]),set())) or c[15] not in gnames.get(c[11],set()): ok=False
    if c[12] not in g2t.get(c[11],set()): ok=False
    if ok: cnt['tie-equivalent']+=1
    else: cnt['REAL']+=1; bad.append((a,c))
print(dict(cnt))
for a,c in bad[:4]: print(a); print(c)
