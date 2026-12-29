#!/usr/bin/env python3
# Claude Generated (Dec 2026). Density of dist_rotation.cpp entry by entry; needs c1, c2 and their .P files from
#   dist_rotation 9000 1 p9000 1 c1; dist_rotation 9000 2 p9000 1 c2
import numpy as np
n=9000; no=6000; L=[tuple(map(int,l.split())) for l in open('p9000')]
want=np.zeros((n,n),bool)
for r,h,a,b in L: want[r:r+h,a:b]=True
want&=want.T   # pairs near in both directions = superset of the true pattern
for c,k in (('c1',1),('c2',2)):
    C=np.fromfile(c,np.float32).reshape(n,n)[:no].astype(np.float32).T; R=2*(C@C.T); seen=np.zeros((n,n),np.int8); err=0
    for i in range(k):
        f=open(f'{c}.P{i}','rb')
        while True:
            q=np.fromfile(f,np.int64,4)
            if len(q)<4: break
            r,h,a,b=q; p=np.fromfile(f,np.float32,h*(b-a)).reshape(b-a,h).T
            err=max(err,abs(p-R[r:r+h,a:b]).max()); seen[r:r+h,a:b]+=1
    low=np.arange(n)//512; diag=low[:,None]==low[None]
    tot=np.where(diag,seen,seen+seen.T)
    print(c,'max |P|',abs(R).max(),'max error',err,'| pattern pairs missing',int((want&(tot==0)).sum()),'counted twice',int((want&(tot>1)).sum()),'stored entries',int(seen.sum()))
