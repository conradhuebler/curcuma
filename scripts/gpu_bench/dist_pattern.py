#!/usr/bin/env python3
# Claude Generated (Dec 2026). Input files p<n> for dist_rotation.cpp: dist_pattern.py 17 (17 = cutoff in Angstrom; without argument: densities).
# pattern spans as buildPatternBlocks for water spheres; cutoff calibrated on 10200 atoms (31.1 % density, 61.6 % of the work, 405 spans)
import numpy as np, sys, os
L=open(os.path.dirname(os.path.abspath(__file__))+'/../../test_cases/structures/bulk/water216-box.sc-s1.xyz').read().split('\n')
a=np.array([[float(x) for x in l.split()[1:4]] for l in L[2:650]]).reshape(216,3,3); box=18.62
g=np.array([[i,j,k] for i in range(5) for j in range(5) for k in range(5)])*box
m=(a[None]+g[:,None,None,:]).reshape(-1,3,3); d=np.linalg.norm(m[:,0]-m[:,0].mean(0),axis=1); o=np.argsort(d)
def pat(nw,rc,write=None):
    x=m[o[:nw]].reshape(-1,3); nat=len(x); order=np.arange(nat); st=[(0,nat)]
    while st:
        lo,hi=st.pop()
        if hi-lo<=8: continue
        p=x[order[lo:hi]]; ax=np.argmax(p.max(0)-p.min(0)); mid=(hi-lo)//2
        order[lo:hi]=order[lo:hi][np.argsort(p[:,ax],kind='stable')]; st+=[(lo,lo+mid),(lo+mid,hi)]
    nao=np.where(np.arange(nat)%3==0,4,1); s=np.zeros(nat+1,int); s[1:]=np.cumsum(nao[order]); n=s[-1]; X=x[order].astype(np.float32); ao=nao[order]
    spans=[]; dens=0
    for r0 in range(0,n,512):
        A=np.where((s[1:]>r0)&(s[:-1]<r0+512))[0]
        D2=((X[A][:,None]-X[None])**2).sum(2)<rc*rc; dens+=(ao[A][:,None]*ao[None]*D2).sum(); near=np.where(D2.any(0))[0]; cur=None
        for k in near:
            if cur and s[k]-cur[1]<=256: cur[1]=s[k+1]
            else:
                cur=[s[k],s[k+1]]; spans.append((r0,min(512,n-r0),cur))
    sp=[(r,h,c[0],c[1]) for r,h,c in spans]; w=sum(h*(b-a) for _,h,a,b in sp)/n/n
    if write: open(write,'w').write('\n'.join('%d %d %d %d'%t for t in sp)+'\n')
    return n,dens/n/n,w,len(sp)
if len(sys.argv)>1:
    for nw in (1500,2500,3400,5000): print(nw*3,pat(nw,float(sys.argv[1]),'p%d'%(6*nw)))
else:
    for rc in (15,17,19,21): print(rc,pat(3400,rc))
