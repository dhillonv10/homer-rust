# hicsub: a background experiment that differs from hic: about 3/4 of the read pairs
import zlib, os
src='../hic'; dst='hicsub'
os.makedirs(dst, exist_ok=True)
tot={}; uniq={}
for c in ['chr19','chr21','chr22']:
    out=open('%s/%s.tags.tsv'%(dst,c),'w'); n=0; u=0
    for line in open('%s/%s.tags.tsv'%(src,c)):
        f=line.rstrip('\n').split('\t')
        a=(f[1],f[2],f[3]); b=(f[6],f[7],f[8])
        key='|'.join(map(str,sorted([a,b])))
        if zlib.crc32(key.encode()) % 4 == 0: continue
        out.write(line); n+=float(f[4]); u+=1
    tot[c]=n; uniq[c]=u
g=sum(tot.values()); gu=sum(uniq.values())
info=open(src+'/tagInfo.txt').read().split('\n')
o=[]
for l in info:
    f=l.split('\t')
    if f[0]=='genome': l='genome\t%d\t%.1f'%(gu,g)
    elif f[0] in tot: l='%s\t%d\t%.1f'%(f[0],uniq[f[0]],tot[f[0]])
    o.append(l)
open(dst+'/tagInfo.txt','w').write('\n'.join(o))
