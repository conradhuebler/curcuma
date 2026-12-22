from common import *
def kappa_exact(A,G,frag):
    C=Cmat(frag).toarray(); nf=C.shape[0]; L=np.linalg.cholesky(A)
    PGm,S=PG_dense(G.toarray() if sp.issparse(G) else G,C)
    ev=np.linalg.eigvalsh(L.T@PGm@L)[nf:]; return ev[0],ev[-1]
for tag,nm in [("m1","waterbox_8__li8-10"),("m2","chain1410__li8-10"),("m1","graphene_30__li8-10"),("m1","graphene_14__li10-12"),("m1","diamond_13__li10-12"),("m2","chain1410__li4-6"),("m2","pep309__li4-6"),("m2","peo2910__li8-10"),("m1","diamond_9__li6-8"),("m1","diamond_13__li8-10")]:
    meta,A,X,frag,b,G=load(f"{RUNS}/{tag}/{nm}/dump")
    itd,_,rd,_=pcg(A,b,frag,None,meta["tol"],qfrag=meta["qfrag"],qlast=meta["qlast"])
    it,conv,ritz,st=pcg(A,b,frag,G,meta["tol"],qfrag=meta["qfrag"],qlast=meta["qlast"])
    # cold start for comparison
    itc,_,ritzc,stc=pcg(A,b,frag,G,meta["tol"],qfrag=meta["qfrag"],qlast=None)
    s=f"{nm}: jac {itd} li {it} ({st}) cold {itc} ritzk {ritz[1]/ritz[0] if ritz else None}"
    if st=="ok" and meta["N"]<=3200:
        lo,hi=kappa_exact(A,G,frag); s+=f" exact [{lo:.4f},{hi:.4f}] k={hi/lo:.3f}"
        Minv=sp.diags(1/np.diag(A)); lo,hi=kappa_exact(A,Minv,frag); s+=f" jac k={hi/lo:.2f}"
    if meta["N"]<=3200:
        w=np.linalg.eigvalsh(G.toarray()); s+=f" lminG {w[0]:.3e} nneg {(w<0).sum()} lmax {w[-1]:.3f} sumG {G.sum():.4e}"
    print(s,flush=True)
# Lanczos lambda_min for big diamonds (G only)
for nm in ["diamond_17__li6-8","diamond_17__li8-10","diamond_22__li6-8","diamond_22__li8-10","diamond_22__li10-12","diamond_17__li10-12"]:
    meta,X,G=loadGX(f"{RUNS}/m1/{nm}/dump")
    lam=spla.eigsh(G,k=6,which="SA",return_eigenvectors=False,tol=1e-8)
    print(nm,"smallest eig(G):",np.sort(lam),"sum(G)=S:",G.sum(), "N",meta["N"])
# perturbation: own recomputation
for nm in ["w216","peo500"]:
    m1,X1,G1=loadGX(f"{RUNS}/perturb/{nm}_orig__li8-10/dump"); m2,X2,G2=loadGX(f"{RUNS}/perturb/{nm}_shifted__li8-10/dump")
    moved=np.abs(X1-X2).max(1)>0
    D1=cKDTree(X1[moved]).query(X1)[0]; D2=cKDTree(X2[moved]).query(X1)[0]; dm=np.minimum(D1,D2)
    dG=(G1-G2); dG.eliminate_zeros(); pat=(abs(G1)>0).astype(int)-(abs(G2)>0).astype(int); pat.eliminate_zeros()
    ch=np.zeros(len(X1),bool); ch[np.unique(dG.nonzero()[0])]=True; ch[np.unique(pat.nonzero()[0])]=True
    um=~moved
    print(nm,"moved",moved.sum(),"far rows",(um&(dm>18)).sum(),"changed far",(ch&um&(dm>18)).sum(),"max dist changed",dm[ch&um].max(), "mid",(um&(dm>10)&(dm<=18)).sum(),"changed mid",(ch&um&(dm>10)&(dm<=18)).sum(), "shift vec", np.unique(np.round((X2-X1)[moved],6),axis=0))
