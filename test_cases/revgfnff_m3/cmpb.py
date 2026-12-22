import json,sys,numpy as np
def ld(f): return [json.loads(l) for l in open(f) if l.strip()]
a=ld(sys.argv[1]); b=ld(sys.argv[2]); ref={}
if len(sys.argv)>3:
    import glob
    for k in [0,1,2,5,10]:
        ref[k]=float(open('g%d_cpu.txt'%k).read().split('\n')[1].split()[2])
for k,(x,y) in enumerate(zip(a,b)):
    gx=np.array(x['gradient_eh_ang']);gy=np.array(y['gradient_eh_ang'])
    s='frame %2d dE %.2e dg %.2e'%(k,abs(x['energy_eh']-y['energy_eh']),abs(gx-gy).max())
    if k in ref: s+='  vs fresh: cpu %.2e gpu %.2e'%(x['energy_eh']-ref[k],y['energy_eh']-ref[k])
    print(s)
