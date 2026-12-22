"""EEQ system A, local-inverse preconditioner G (mirrors buildLocalInverse), projected PCG; shared by the run_*.py scripts.

Claude Generated (Dec 2026), AI-written and machine-run only; not reviewed by a human.
PYTHON RE-IMPLEMENTATION for analysis: NOT the curcuma C++ code (src/core/energy_calculators/ff_methods/eeq_solver.cpp).
Parameters gam/alpha/chi (H, C, O) from gfnff_par.h, dgam/alpha charge factors from eeq_solver.cpp; Phase-1 charges
of water are placeholders; right-hand side is -chi only. Results say nothing about the C++ code or real GFN-FF runs.
Needs numpy and scipy, no network, writes nothing. Run from this directory. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
# Python reimplementation for analysis only; NOT the curcuma C++ code.
import numpy as np, scipy.linalg as sla, scipy.sparse as sp
import scipy.sparse.linalg
from scipy.special import erf
from scipy.spatial import cKDTree
ANG=1.0/0.529177210903
# gfnff_par.h (gam_eeq, alpha_eeq, chi_eeq): H, C, O
PAR={1:(-0.448428,0.585069,1.227054),6:(-0.025895,0.903430,1.311555),8:(-0.031236,0.905347,1.691201)}
DGAM_FF={1:-0.08,6:-0.27,8:-0.15}   # calculateDgam (sp3)
ALP_FF={1:0.0,6:0.09,8:-0.03}       # eeq_solver.cpp ~1467

def water(side,spacing_A=3.104,seed=0,jit=0.15):
    rng=np.random.default_rng(seed)
    th=np.deg2rad(104.52)/2; d=0.9572
    loc=np.array([[0,0,0],[d*np.sin(th),0,d*np.cos(th)],[-d*np.sin(th),0,d*np.cos(th)]])
    X=[];Z=[];F=[];q=[]
    f=0
    for a in range(side):
        for b in range(side):
            for c in range(side):
                cen=np.array([a,b,c])*spacing_A+rng.normal(0,jit,3)
                for t in range(200):
                    Q,_=np.linalg.qr(rng.normal(size=(3,3)))
                    m=loc@Q.T+cen
                    if not X: break
                    P=np.array(X)
                    dmin=np.min(np.linalg.norm(P[:,None,:]-m[None,:,:],axis=2))
                    if dmin>1.55: break
                X+=list(m);Z+=[8,1,1];F+=[f]*3;q+=[-0.6,0.3,0.3];f+=1
    return np.array(X)*ANG,np.array(Z),np.array(F),np.array(q)

def alkane(n):
    X=[];Z=[]
    dcc=1.53;ang=np.deg2rad(112.0)/2
    dx=dcc*np.sin(ang);dy=dcc*np.cos(ang)
    hy=1.09*np.cos(np.deg2rad(109.5)/2);hz=1.09*np.sin(np.deg2rad(109.5)/2)
    for i in range(n):
        s=1 if i%2==0 else -1
        c=np.array([i*dx,s*dy/2,0.0]);X.append(c);Z.append(6)
        X.append(c+[0,s*hy,hz]);Z.append(1);X.append(c+[0,s*hy,-hz]);Z.append(1)
    X.append(X[0]+np.array([-0.9,-0.6,0]));Z.append(1)
    X.append(X[3*(n-1)]+np.array([0.9,(-0.6 if (n-1)%2==0 else 0.6),0]));Z.append(1)
    N=len(Z)
    return np.array(X)*ANG,np.array(Z),np.zeros(N,int),np.zeros(N)

def buildA(X,Z,q=None,corr=True):
    N=len(Z)
    gam=np.array([PAR[z][0] for z in Z]);al=np.array([PAR[z][1] for z in Z])
    if corr and q is not None:
        gam=gam+q*np.array([DGAM_FF[z] for z in Z])
        al=al+q*np.array([ALP_FF[z] for z in Z])
    a=al**2
    D=np.sqrt(((X[:,None,:]-X[None,:,:])**2).sum(-1)) if N<=3200 else None
    if D is None:
        D=np.empty((N,N))
        for s in range(0,N,1000):
            D[s:s+1000]=np.sqrt(((X[s:s+1000,None,:]-X[None,:,:])**2).sum(-1))
    np.fill_diagonal(D,1.0)
    A=erf(D/np.sqrt(a[:,None]+a[None,:]))/D
    np.fill_diagonal(A,gam+np.sqrt(2/np.pi)/np.sqrt(a))
    np.fill_diagonal(D,0.0)
    return A,D,gam

def local_rows(X,A,R,Rext,rows=None):
    """unsymmetrised Gl rows as dict i->(cols,vals); mirrors buildLocalInverse (r2<=, ascending index)."""
    Rext=max(Rext,R)
    tree=cKDTree(X);N=len(X)
    out={}
    for i in (range(N) if rows is None else rows):
        cand=np.array(sorted(tree.query_ball_point(X[i],Rext*1.0000001+1e-9)))
        r2=((X[cand]-X[i])**2).sum(1); r2[cand==i]=0.0
        m=r2<=Rext*Rext
        idx=cand[m];r2=r2[m]
        k=int(np.searchsorted(idx,i))
        B=A[np.ix_(idx,idx)]
        L=np.linalg.cholesky(B)   # raises if not PD
        e=np.zeros(len(idx));e[k]=1
        x=sla.cho_solve((L,True),e)
        keep=r2<=R*R
        out[i]=(idx[keep],x[keep],len(idx))
    return out

def assemble(rows,N):
    I=[];J=[];V=[]
    for i,(c,v,_) in rows.items():
        I+=[i]*len(c);J+=list(c);V+=list(0.5*v)
        I+=list(c);J+=[i]*len(c);V+=list(0.5*v)
    return sp.csr_matrix((V,(I,J)),shape=(N,N))

def Cmat(F):
    nf=F.max()+1
    return sp.csr_matrix((np.ones(len(F)),(F,np.arange(len(F)))),shape=(nf,len(F)))

def PG_dense(G,C):
    H=G@C.T; S=C@H
    return G-H@np.linalg.solve(S,H.T),S

def ppcg(A,b,F,G=None,tol=1e-12,maxit=500):
    N=len(b);nf=F.max()+1;cnt=np.bincount(F,minlength=nf)
    C=Cmat(F)
    def proj(v): return v-((C@v)/cnt)[F]
    if G is None:
        Minv=1/np.diag(A);sM=np.bincount(F,weights=Minv,minlength=nf)
        def prec(r):
            z=Minv*r; return z-Minv*(C@z)[F]/sM[F]
    else:
        H=(G@C.T).tocsr();S=(C@H).tocsc();lu=sp.linalg.splu(S)
        def prec(r):
            z=G@r; return z-H@lu.solve(C@z)
    tolabs=tol*(np.linalg.norm(b)+1)
    q=np.zeros(N);r=proj(b-A@q);z=prec(r);p=z.copy();rz=r@z;it=0
    while np.linalg.norm(r)>tolabs and it<maxit:
        Ap=A@p;pAp=p@Ap
        if pAp<=0: return -1,q
        al=rz/pAp;q+=al*p;r=proj(r-al*Ap);it+=1
        if np.linalg.norm(r)<=tolabs:break
        z=prec(r);rzn=r@z
        if rzn<=0:return -2,q
        p=z+(rzn/rz)*p;rz=rzn
    return it,q
