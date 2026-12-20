from common import *
# (a) where does the negative eigenvector sit?  (b) Bloch symbol of the interior row
for nm in ["diamond_9__li6-8","diamond_13__li6-8","diamond_13__li8-10","diamond_22__li6-8","diamond_22__li8-10"]:
    meta,X,G=loadGX(f"{RUNS}/m1/{nm}/dump"); N=meta["N"]
    base=nm.split("__")[0]; el,X0=read_elems(f"{RUNS}/scen/{base}.xyz")
    t=cKDTree(X); nC=np.array([sum(1 for j in t.query_ball_point(X[i],3.2) if j!=i and el[j]=="C") for i in range(N)])
    cls=np.where(el=="H",0,np.where(nC<4,1,2))  # 0 H, 1 surface C (bonded to H), 2 interior C
    # depth: distance to nearest H
    depth=cKDTree(X[el=="H"]).query(X)[0]
    lam,V=spla.eigsh(G,k=5,which="SA",tol=1e-10); o=np.argsort(lam); lam=lam[o]; V=V[:,o]
    one=np.ones(N)/np.sqrt(N)
    print(f"== {nm} N={N}: population H {np.mean(cls==0):.3f} surfC {np.mean(cls==1):.3f} intC {np.mean(cls==2):.3f}; mean row sum {G.sum()/N:+.5f}; interior-C mean row sum {np.asarray(G.sum(1)).ravel()[cls==2].mean():+.5f}, surface C {np.asarray(G.sum(1)).ravel()[cls==1].mean():+.5f}, H {np.asarray(G.sum(1)).ravel()[cls==0].mean():+.5f}")
    c=X.mean(0); Xc=X-c
    for k in range(5):
        v=V[:,k]; w=v*v
        # overlap with constant, with linear functions (p-like), sign uniformity
        lin=[abs(v@(Xc[:,a]/np.linalg.norm(Xc[:,a]))) for a in range(3)]
        print(f"  lambda {lam[k]:+.4e}: weight H {w[cls==0].sum():.3f} surfC {w[cls==1].sum():.3f} intC {w[cls==2].sum():.3f}; <v|1>^2 {(v@one)**2:.3f}; sum of <v|x,y,z>^2 {sum(l*l for l in lin):.3f}; weight depth>6 bohr {w[depth>6].sum():.3f} (population {np.mean(depth>6):.3f}); participation ratio {1/(N*(w*w).sum()):.3f}")
# (b) Bloch symbol from the row of the most central C atom of diamond_22
el,X0=read_elems(f"{RUNS}/scen/diamond_22.xyz")
for var in ["li4-6","li6-8","li8-10","li10-12"]:
    meta,X,G=loadGX(f"{RUNS}/m1/diamond_22__{var}/dump"); N=meta["N"]
    i=int(np.argmin(np.linalg.norm(X-X.mean(0),axis=1)+1e6*(el!="C")))
    cols=G.indices[G.indptr[i]:G.indptr[i+1]]; vals=G.data[G.indptr[i]:G.indptr[i+1]]; r=X[cols]-X[i]
    # sublattice: BFS parity over nearest-neighbour bonds among the columns
    sub={i:0}; t=cKDTree(X[cols]); front=[i]; idx={c:n for n,c in enumerate(cols)}
    while front:
        nf=[]
        for a in front:
            for n in t.query_ball_point(X[a],3.2):
                c=cols[n]
                if c not in sub: sub[c]=1-sub[a]; nf.append(c)
        front=nf
    sA=np.array([sub.get(c,-1)==0 for c in cols]); sB=np.array([sub.get(c,-1)==1 for c in cols]); assert (sA|sB).all()
    a=np.linalg.norm(r[sB],axis=1).min()*4/np.sqrt(3)
    rng=np.random.default_rng(0); K=rng.uniform(-2*np.pi/a,2*np.pi/a,size=(200000,3)); K[0]=0
    # lines Gamma-X, Gamma-L
    gAA=np.cos(K@r[sA].T)@vals[sA]; gAB=np.exp(1j*K@r[sB].T)@vals[sB]
    lo=gAA-abs(gAB); hi=gAA+abs(gAB)
    s0=vals.sum(); m=np.argmin(lo)
    print(f"diamond_22 {var}: lattice const {a:.3f} bohr, row sum {s0:+.5f} (symbol at k=0, lower band: {lo[0]:+.5f}, upper {hi[0]:+.4f}); min over k of lower band {lo.min():+.5f} at |k|a/2pi={np.linalg.norm(K[m])*a/2/np.pi:.3f}; fraction of k with negative symbol {np.mean(lo<0):.4f}; after clamp (diag += max(0,-rowsum)): min {lo.min()+max(0,-s0):+.5f}")
