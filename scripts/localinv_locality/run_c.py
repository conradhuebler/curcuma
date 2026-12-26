"""Projected-CG iteration counts versus N at constant density. Usage: python run_c.py water|waterone|alkane|mixed

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
import sys,time,numpy as np
from li import *
def rhs(Z): return -np.array([PAR[z][2] for z in Z])   # -chi only (no cnf*sqrt(CN), no dxi): simplified
def run(name,X,Z,F,q,corr,sets):
    A,D,_=buildA(X,Z,q,corr);b=rhs(Z);N=len(Z)
    res=[f"{name} N={N} nfrag={F.max()+1}"]
    it,qd=ppcg(A,b,F,None);res.append(f"diag:{it}")
    for R,Re in sets:
        G=assemble(local_rows(X,A,R,Re),N)
        it,ql=ppcg(A,b,F,G);res.append(f"li{R}/{Re}:{it} (dq={np.abs(ql-qd).max():.1e})")
    print("  ".join(res),flush=True)
mode=sys.argv[1]
S=((4,6),(6,8),(8,10),(10,12))
if mode=="water":
    for side in (4,5,6,7,8,10,12,14):
        X,Z,F,q=water(side); run(f"water side={side} molfrag",X,Z,F,q,True,S if side<=12 else ((8,10),))
if mode=="waterone":
    for side in (4,5,6,7,8,10,12):
        X,Z,F,q=water(side); run(f"water side={side} ONEfrag",X,Z,np.zeros(len(Z),int),q,True,S)
if mode=="alkane":
    for n in (50,100,200,400,800,1600):
        X,Z,F,q=alkane(n); run(f"alkane n={n}",X,Z,F,q,False,S)
if mode=="mixed":
    # alkane chain (one fragment) inside water: chain along x through the cube, waters closer than 2.6 A removed
    for side,n in ((6,14),(8,19),(10,24),(12,29)):
        Xw,Zw,Fw,qw=water(side);Xa,Za,Fa,qa=alkane(n)
        Xa=Xa-Xa.mean(0)+Xw.mean(0)
        d=np.sqrt(((Xw[:,None,:]-Xa[None,:,:])**2).sum(-1)).min(1)
        bad=np.unique(Fw[d<2.6*ANG]);keep=~np.isin(Fw,bad)
        Xw,Zw,qw=Xw[keep],Zw[keep],qw[keep];Fw=np.unique(Fw[keep],return_inverse=True)[1]+1
        run(f"alkane C{n} in water side={side}",np.vstack([Xa,Xw]),np.concatenate([Za,Zw]),np.concatenate([Fa,Fw]),np.concatenate([qa,qw]),True,S)
