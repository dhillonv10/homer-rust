import sys, subprocess, resource, time
# tm2.py <label> <stdout file> <stderr file> cmd...  -> appends "label,wall_s,maxrss_mb,rc" to $STATS (if set) and prints it
import os
t=time.time(); p=subprocess.run(sys.argv[4:], stderr=open(sys.argv[3],'w'), stdout=open(sys.argv[2],'w'))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
line="%s,%.2f,%.0f,%d" % (sys.argv[1], time.time()-t, r.ru_maxrss/1024, p.returncode)
print(line)
if os.environ.get('STATS'): open(os.environ['STATS'],'a').write(line+'\n')
