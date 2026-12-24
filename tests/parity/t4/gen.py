#!/usr/bin/env python3
# Simulated ChIP-seq style alignments for exercising tag directories and peak calling.
import random, sys
random.seed(7)
chroms = {}
name=None; n=0; w=None
# chromosome lengths from the FASTA
import subprocess
out = subprocess.run(["awk", '/^>/{if(n)print n"\t"c; n=substr($1,2); c=0; next}{c+=length($0)}END{print n"\t"c}', "../hg38.fa"], capture_output=True, text=True).stdout
for l in out.strip().split("\n"):
    a,b=l.split("\t"); chroms[a]=int(b)
names=[c for c in chroms if "_" not in c]
tot=sum(chroms[c] for c in names)
def rand_pos():
    r=random.random()*tot
    for c in names:
        if r<chroms[c]: return c,int(r)+1
        r-=chroms[c]
    return names[-1],1000
peaks=[]
for l in open("../ctcf.peaks.txt"):
    f=l.rstrip("\n").split("\t")
    if f[1] in chroms: peaks.append((f[1],(int(f[2])+int(f[3]))//2))
random.shuffle(peaks)
strength=[random.paretovariate(1.3) for _ in peaks]
cum=[]; s=0
for x in strength: s+=x; cum.append(s)
import bisect
def cigar_for(rl):
    r=random.random()
    if r<0.86: return "%dM"%rl, rl
    if r<0.90: a=random.randint(1,8); return "%dS%dM"%(a,rl-a), rl-a
    if r<0.93: a=random.randint(1,8); return "%dM%dS"%(rl-a,a), rl-a
    if r<0.95: a=random.randint(5,rl-6); d=random.randint(1,3); return "%dM%dD%dM"%(a,d,rl-a), rl+d
    if r<0.97: a=random.randint(5,rl-8); return "%dM1I%dM"%(a,rl-a-1), rl-1
    if r<0.98: a=random.randint(5,rl-6); d=random.randint(80,2000); return "%dM%dN%dM"%(a,d,rl-a), rl+d
    if r<0.99: a=random.randint(2,6); return "%dH%dM"%(a,rl), rl
    return "%dM"%rl, rl
def mapq():
    r=random.random()
    return random.choice([30,37,40,42,60,255]) if r<0.84 else random.choice([0,1,3,9,10,11])
def emit(f,i,c,start,strand,rl,dupn=1):
    # start = leftmost aligned position (1-based)
    if start<1 or start+rl+2500>chroms[c]: return
    cg,_=cigar_for(rl)
    q=mapq()
    flag=16 if strand else 0
    r=random.random()
    if r<0.01: flag|=256
    tags="NM:i:%d\tMD:Z:%s"%(random.choice([0,0,0,1,2]), random.choice(["50","20A29","10C5T33","50","50"]))
    for d in range(dupn):
        f.write("r%d_%d\t%d\t%s\t%d\t%d\t%s\t*\t0\t0\t%s\t%s\t%s\n"%(i,d,flag,c,start,q,cg,"A"*rl,"I"*rl,tags))
def header(f):
    f.write("@HD\tVN:1.0\tSO:unsorted\n")
    for c in chroms: f.write("@SQ\tSN:%s\tLN:%d\n"%(c,chroms[c]))
def chip(fn,n,frac_peak,broad=False):
    with open(fn,"w") as f:
        header(f)
        for i in range(n):
            rl=random.choice([36,50,50,50,75])
            if random.random()<0.003:
                f.write("u%d\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n"%(i,"A"*rl,"I"*rl)); continue
            if random.random()<frac_peak:
                k=bisect.bisect_left(cum,random.random()*s)
                c,ctr=peaks[min(k,len(peaks)-1)]
                if broad: ctr+=int(random.gauss(0,1500))
                frag=max(rl+5,int(random.gauss(180,30)))
                fs=ctr-frag//2+int(random.gauss(0,12))
            else:
                c,fs=rand_pos(); frag=max(rl+5,int(random.gauss(180,30)))
            strand=random.random()<0.5
            start=fs if not strand else fs+frag-rl
            dupn=1
            r=random.random()
            if r<0.03: dupn=2
            elif r<0.035: dupn=random.randint(3,9)
            emit(f,i,c,start,strand,rl,dupn)
def pe(fn,n):
    with open(fn,"w") as f:
        header(f)
        for i in range(n):
            if random.random()<0.6:
                k=bisect.bisect_left(cum,random.random()*s); c,ctr=peaks[min(k,len(peaks)-1)]
                frag=max(60,int(random.gauss(200,40))); fs=ctr-frag//2+int(random.gauss(0,12))
            else:
                c,fs=rand_pos(); frag=max(60,int(random.gauss(200,40)))
            if fs<1 or fs+frag+100>chroms[c]: continue
            rl=50; q=mapq(); fwd_first=random.random()<0.5
            a=(fs, frag); b=(fs+frag-rl, -frag)
            if fwd_first: fl1,fl2=99,147
            else: fl1,fl2=163,83
            f.write("p%d\t%d\t%s\t%d\t%d\t%dM\t=\t%d\t%d\t%s\t%s\n"%(i,fl1,c,a[0],q,rl,b[0],frag,"A"*rl,"I"*rl))
            f.write("p%d\t%d\t%s\t%d\t%d\t%dM\t=\t%d\t%d\t%s\t%s\n"%(i,fl2,c,b[0],q,rl,a[0],-frag,"A"*rl,"I"*rl))
N=int(sys.argv[1]) if len(sys.argv)>1 else 1500000
chip("chip.sam",N,0.55)
chip("input.sam",N,0.03)
chip("histone.sam",N,0.7,broad=True)
pe("pe.sam",N//5)
