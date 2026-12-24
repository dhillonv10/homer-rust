#!/usr/bin/env python3
"""Simulated Hi-C read pairs on chr19, chr21, chr22 (HindIII), as two SAM files."""
import random, re, sys
random.seed(11)
FA='/home/user/reference/data/hg38.fa'
import os
offs=[(l.split(':>')[1].strip(),int(l.split(':')[0])) for l in open('offsets.txt')]
size=os.path.getsize(FA)
span={n:(o+len(n)+2,(offs[i+1][1] if i+1<len(offs) else size)) for i,(n,o) in enumerate(offs)}
def load(c):
    a,b=span[c]
    with open(FA,'rb') as f:
        f.seek(a); raw=f.read(b-a)
    return raw.replace(b'\n',b'').upper()
chrs=['chr19','chr21','chr22']
seqs={c:load(c) for c in chrs}
sites={c:[m.start()+1 for m in re.finditer(b'AAGCTT',seqs[c])] for c in chrs}
for c in chrs: print(c,len(sites[c]),file=sys.stderr)
comp=bytes.maketrans(b'ACGTN',b'TGCAN')
def end(c):
    """a read end near a restriction site, pointing at it"""
    s=random.choice(sites[c]); d=int(random.expovariate(1/120))+5
    if random.random()<0.5:
        st='+'; five=s-d
    else:
        st='-'; five=s+5+d
    return five,st
def near(c,pos):
    """a site near pos"""
    import bisect
    i=bisect.bisect_left(sites[c],pos); i=min(max(i,0),len(sites[c])-1)
    s=sites[c][i]; d=int(random.expovariate(1/120))+5
    return (s-d,'+') if random.random()<0.5 else (s+5+d,'-')
L=50
def sam(name,c,five,st,flag0,mapq):
    left=five if st=='+' else five-L+1
    if left<1 or left+L>len(seqs[c]): return None
    s=seqs[c][left-1:left-1+L]
    if b'N' in s: return None
    flag=flag0|(16 if st=='-' else 0)
    return f"{name}\t{flag}\t{c}\t{left}\t{mapq}\t{L}M\t*\t0\t0\t{s.decode()}\t{'I'*L}\tNM:i:0\tMD:Z:{L}\n"
N=int(sys.argv[1]) if len(sys.argv)>1 else 600000
o1=open('r1.sam','w'); o2=open('r2.sam','w'); hs=open('pairs.hicsummary','w')
for o in (o1,o2):
    o.write('@HD\tVN:1.0\tSO:unsorted\n')
    for c in chrs: o.write(f'@SQ\tSN:{c}\tLN:{len(seqs[c])}\n')
prev=None
for i in range(N):
    name=f'read{i}'
    r=random.random()
    if prev and r<0.04:
        a,b=prev                       # PCR duplicate
    else:
        c1=random.choices(chrs,[59,46,51])[0]
        p1,s1=end(c1)
        if r<0.15:                     # random ligation
            c2=random.choice(chrs); p2,s2=end(c2)
        elif r<0.30:                   # self ligation / dangling end: close, facing
            c2=c1; p2,s2=p1+random.randint(60,400),'-'
            if s1=='-': p1,p2,s1,s2=p1-random.randint(60,400),p1,'+','-'
        else:
            c2=c1; d=int(10**random.uniform(3,7.3))*random.choice((1,-1))
            p2,s2=near(c2,p1+d)
        a=(c1,p1,s1); b=(c2,p2,s2)
        prev=(a,b)
    if random.random()<0.5: a,b=b,a
    m1=random.choices([42,3],[95,5])[0]; m2=random.choices([42,3],[95,5])[0]
    l1=sam(name,*a,0,m1); l2=sam(name,*b,0,m2)
    if not l1 or not l2: continue
    u=random.random()
    if u<0.97: o1.write(l1)            # a few reads miss a mate
    if u>0.03: o2.write(l2)
    if 0.03<u<0.97 and m1>10 and m2>10:
        hs.write(f"{name}\t{a[0]}\t{a[1]}\t{a[2]}\t{b[0]}\t{b[1]}\t{b[2]}\n")
