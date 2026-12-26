"""Decay of A^-1 and K=(PAP)^+ over distance, spectra of P_G A on null(C) for Jacobi and localinv. Usage: python run_ab.py w1029|w1029one|w1029base|w375|w1536|dilute|alkane

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
import sys,time,numpy as np,scipy.linalg as sla
from li import *
np.set_printoptions(linewidth=200,precision=3)
def decay(M,D,label,rmax=44,same=None):
    print(f"  decay {label}: r-bin[bohr]  max|M_ij|  median|M_ij|")
    iu=np.triu_indices_from(M,1);d=D[iu];v=np.abs(M[iu])
    rs=[];ms=[]
    for lo in range(2,rmax,3):
        m=(d>=lo)&(d<lo+3)
        if m.sum()<10:continue
        print(f"    {lo:3d}-{lo+3:3d}  {v[m].max():.3e}  {np.median(v[m]):.3e}")
        rs.append(lo+1.5);ms.append(v[m].max())
    return np.array(rs),np.array(ms)
def analyse(name,X,Z,F,q,corr=True,sets=((4,6),(6,8),(8,10),(10,12)),dodecay=True):
    N=len(Z);nf=F.max()+1
    A,D,gam=buildA(X,Z,q,corr)
    w=np.linalg.eigvalsh(A)
    print(f"\n=== {name}: N={N} nfrag={nf} corr={corr} min(gam+dgam)={gam.min():.4f} min A_ii={np.diag(A).min():.4f}")
    print(f"  eig(A): min={w[0]:.5f} max={w[-1]:.3f} kappa={w[-1]/w[0]:.1f}")
    Ninv=np.linalg.inv(A);C=Cmat(F).toarray()
    K,_=PG_dense(Ninv,C)
    # check K == (PAP)^+
    P=np.eye(N)-C.T@np.linalg.solve(C@C.T,C)
    Kp=np.linalg.pinv(P@A@P,rcond=1e-10)
    print(f"  ||P_G(G=A^-1) - (PAP)^+||_max = {np.abs(K-Kp).max():.2e}  (||K||_max={np.abs(K).max():.3f})")
    wz=np.linalg.eigvalsh(P@A@P); wz=wz[nf:]
    print(f"  eig(A on null(C)): min={wz[0]:.5f} max={wz[-1]:.4f} kappa={wz[-1]/wz[0]:.1f}")
    if dodecay:
        decay(Ninv,D,"A^-1"); decay(K,D,"K=(PAP)^+")
    L=np.linalg.cholesky(A)
    def spec(G,lab,extra=""):
        PGm,S=PG_dense(G,C)
        ev=np.linalg.eigvalsh(L.T@PGm@L); nz=ev[nf:]   # nfrag zeros
        eg=np.linalg.eigvalsh(L.T@G@L)
        E=G-Ninv
        e2=np.linalg.norm(E,2);einf=np.abs(E).sum(1).max()
        gmin=np.linalg.eigvalsh(G)[0]
        ws=np.linalg.eigvalsh(S)
        print(f"  {lab:14s} |E|2={e2:.3e} |E|inf={einf:.3e} rho=max|eig(GA)-1|={max(abs(eg[0]-1),abs(eg[-1]-1)):.3f} bound|E|inf*lmax={einf*w[-1]:.2f} "
              f"eig(GA)=[{eg[0]:.3f},{eg[-1]:.3f}] k(GA)={eg[-1]/eg[0]:.2f} | null(C): [{nz[0]:.3f},{nz[-1]:.3f}] kappa={nz[-1]/nz[0]:.2f} | minEig(G)={gmin:.3e} k(S)={ws[-1]/ws[0]:.1f} {extra}")
    spec(np.diag(1/np.diag(A)),"diag")
    for R,Re in sets:
        rows=local_rows(X,A,R*1.0,Re*1.0)
        G=assemble(rows,N)
        spec(G.toarray(),f"li {R}/{Re}",f"nnz/row={G.nnz/N:.0f} block={np.mean([r[2] for r in rows.values()]):.0f}")
which=sys.argv[1]
if which=="w1029":
    X,Z,F,q=water(7); analyse("water cube 343 mol, 1 g/cm3, per-molecule constraints",X,Z,F,q)
if which=="w1029base":
    X,Z,F,q=water(7); analyse("water cube 343 mol, base params (q=0)",X,Z,F,q,corr=False,dodecay=False)
if which=="w1029one":
    X,Z,F,q=water(7); analyse("water cube 343 mol, ONE fragment",X,Z,np.zeros(len(Z),int),q,dodecay=False)
if which=="w1536":
    X,Z,F,q=water(8); analyse("water cube 512 mol",X,Z,F,q,dodecay=False)
if which=="w375":
    X,Z,F,q=water(5); analyse("water cube 125 mol",X,Z,F,q,dodecay=False)
if which=="dilute":
    X,Z,F,q=water(7,spacing_A=8.0); analyse("dilute water lattice 343 mol, spacing 8 A (vacuum gaps)",X,Z,F,q)
if which=="alkane":
    X,Z,F,q=alkane(340); analyse("all-trans alkane C340H682, one fragment",X,Z,F,q,corr=False)
