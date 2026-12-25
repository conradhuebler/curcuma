import os, sys, subprocess, tempfile, json, re
import numpy as np
from q14_fd import write
from q14_scan import frames, B0, SW
B=sys.argv[1]; r=2.0
R0=['-method','revgfnff','-gfnff.topology_mode','react','-gfnff.disp_c6_fused','false','-gfnff.cache_topology','false']
E1=['-gfnff.react_frag_charge_ensemble','true']
ARMS={'static_rev':['-method','revgfnff','-gfnff.cache_topology','false'],'react':R0,'react+E':R0+E1}
sym,fr,_=frames([r]); X=fr[0]; h=1e-4; os.makedirs('runs_fresh',exist_ok=True)
def sp(args,Y,grad=False):
    d=tempfile.mkdtemp(prefix='f_',dir='runs_fresh'); write(f'{d}/c.xyz',sym,[Y])
    base=[*args,'-charge','-1','-no_bmt','-threads','1','-verbosity','0']+(['-dump_gradient','g.txt'] if grad else [])
    o=subprocess.run([B,'-sp','c.xyz',*base],cwd=d,capture_output=True,text=True).stdout
    e=float(re.search(r'Single Point Energy\s*=\s*(-?\d+\.\d+)',o).group(1))
    if grad:
        txt=open(f'{d}/g.txt').read(); G=np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1,3); return e,G
    return e
for name,args in ARMS.items():
    e0,G=sp(args,X,True); dev=[]
    for a in (0,1):
        for c in range(3):
            Yp=X.copy(); Yp[a,c]+=h; Ym=X.copy(); Ym[a,c]-=h
            dev.append(abs((sp(args,Yp)-sp(args,Ym))/(2*h)-G[a,c]))
    print(f'{name:12s} fresh-sp FD (8-digit energies, resolution ~5e-5 Eh/A) max {max(dev):.1e}  '+' '.join(f'{x:.1e}' for x in dev))
