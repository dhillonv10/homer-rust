import random
random.seed(7)
L={'chr19':58600255,'chr21':46692359,'chr22':50800051}
def gen(n,chrs,pre,lo=200,hi=6000):
    out=[]
    for i in range(n):
        c=random.choice(chrs); s=random.randint(1,L[c]-10000); e=s+random.randint(lo,hi)
        out.append((pre+str(i+1),c,s,e,random.choice('+-')))
    # a few overlapping / duplicate-position peaks
    for k in range(5):
        n0,c,s,e,d=out[k*3]
        out.append((pre+'ov'+str(k),c,s+50,e+3000,'+'))
    random.shuffle(out)
    return out
p=gen(150,list(L),'pk')
open('p1.txt','w').write('#PeakID\tchr\tstart\tend\tstrand\n'+''.join('%s\t%s\t%d\t%d\t%s\n'%x for x in p))
b=gen(80,list(L),'b',1000,20000)
open('p2.bed','w').write(''.join('%s\t%d\t%d\t%s\t0\t%s\n'%(x[1],x[2]-1,x[3],x[0],x[4]) for x in b))
s=gen(40,['chr21'],'s')
open('p3.txt','w').write(''.join('%s\t%s\t%d\t%d\t%s\n'%x for x in s))
# large regions for -chopify
r=[('reg1','chr21',20000000,26000000,'+'),('reg2','chr22',30000001,33500000,'+'),('reg3','chr19',5000000,9000000,'-')]
open('p4.txt','w').write(''.join('%s\t%s\t%d\t%d\t%s\n'%x for x in r))
