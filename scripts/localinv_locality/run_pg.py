"""Decay of P_G, K, G and S^-1 over distance for water (343 molecules), R/R_ext = 8/10.

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
import numpy as np
from li import *
X,Z,F,q=water(7);N=len(Z);A,D,_=buildA(X,Z,q,True);C=Cmat(F).toarray()
G=assemble(local_rows(X,A,8.0,10.0),N).toarray()
PG,S=PG_dense(G,C);K,_=PG_dense(np.linalg.inv(A),C)
Sinv=np.linalg.inv(S);cen=np.array([X[F==f].mean(0) for f in range(F.max()+1)])
Df=np.sqrt(((cen[:,None]-cen[None])**2).sum(-1))
print("S: nnz fraction",(S!=0).mean()," S^-1: fraction |.|>1e-6*max",(np.abs(Sinv)>1e-6*np.abs(Sinv).max()).mean())
print("r-bin  max|P_G|  max|K|  max|G|   | max|S^-1| (fragment centres)")
for lo in range(2,44,3):
    m=(D>=lo)&(D<lo+3);mf=(Df>=lo)&(Df<lo+3)
    print(f"{lo:3d}-{lo+3:3d} {np.abs(PG[m]).max():.2e} {np.abs(K[m]).max():.2e} {np.abs(G[m]).max():.2e} | {np.abs(Sinv[mf]).max() if mf.any() else 0:.2e}")
