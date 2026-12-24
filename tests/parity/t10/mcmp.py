import sys
h=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
r=[l.rstrip('\n').split('\t') for l in open(sys.argv[2])][1:]
nd=0; big=0
for i,(a,b) in enumerate(zip(h,r)):
    for j,(x,y) in enumerate(zip(a,b)):
        if x!=y:
            nd+=1
            try:
                if abs(float(x)-float(y))>2e-3*max(abs(float(x)),1e-3): big+=1
            except: big+=1
            if nd<6: print(i,j,a[0],x,y)
print('diffs',nd,'big',big,'rows',len(h),len(r))
