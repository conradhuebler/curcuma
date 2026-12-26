"""Perturbation test: which rows of Gl and G change bitwise when distant atoms move (dependence radius R+R_ext).

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
# perturbation test: which rows of Gl / G change bitwise when far atoms move
import numpy as np
from li import *
X,Z,F,q=water(8);N=len(Z);R,Re=8.0,10.0
A,D,_=buildA(X,Z,q,True)
rows=local_rows(X,A,R,Re);G=assemble(rows,N).toarray()
rng=np.random.default_rng(1)
# move all atoms of molecules whose O has x > xcut (also enlarges the bounding box)
xcut=np.percentile(X[:,0],70);moved=np.isin(F,F[(Z==8)&(X[:,0]>xcut)])
X2=X.copy();sh=rng.normal(0,0.05,(F.max()+1,3));X2[moved]+=sh[F[moved]]+np.array([3.0,0,0])  # rigid per molecule
A2,D2,_=buildA(X2,Z,q,True)
print("A entries between unmoved atoms bitwise equal:",np.array_equal(A[np.ix_(~moved,~moved)],A2[np.ix_(~moved,~moved)]))
rows2=local_rows(X2,A2,R,Re);G2=assemble(rows2,N).toarray()
# distance of each atom to nearest moved atom, in old and new geometry
dm=np.minimum(D[:,moved].min(1),D2[:,moved].min(1))
def rowsame(i): 
    a,b=rows[i],rows2[i]; return np.array_equal(a[0],b[0]) and np.array_equal(a[1],b[1])
same_l=np.array([rowsame(i) for i in range(N)])
same_g=np.array([np.array_equal(G[i],G2[i]) for i in range(N)])
for lab,same,rad in (("Gl (unsymmetrised)",same_l,Re),("G (symmetrised)",same_g,R+Re)):
    far=(dm>rad)&~moved
    print(f"{lab}: rows with dist-to-moved > {rad}: {far.sum()}, bitwise identical: {(same&far).sum()}, changed: {(~same&far).sum()}")
    near=(dm<=rad)&~moved
    print(f"    rows with dist <= {rad} (unmoved atoms): {near.sum()}, changed: {(~same&near).sum()}; largest dist of a changed row: {dm[~same&~moved].max():.3f} bohr")
band=(dm>Re)&(dm<=R+Re)&~moved
print(f"G rows with Rext < dist <= R+Rext: {band.sum()}, changed: {(~same_g&band).sum()}  -> dependence radius of a G row is R+Rext, not Rext")
print("pattern: max r_ij of a nonzero G entry =",D[G!=0].max()," (<= R =",R,")")
# index-order dependence: permute far atoms' indices? relabel test
perm=rng.permutation(N);inv=np.argsort(perm)
Xp=X[perm];Ap,_,_=buildA(Xp,Z[perm],q[perm],True)
Gp=assemble(local_rows(Xp,Ap,R,Re),N).toarray()
print("relabelling atoms: max|G_perm - P G P^T| =",np.abs(Gp-G[np.ix_(perm,perm)]).max()," (not bitwise: block order follows atom indices)")
