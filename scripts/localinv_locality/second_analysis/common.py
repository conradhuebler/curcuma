# Fable analysis helpers (scratch only). AI-generated, machine-run.
import sys, os, json, glob, re
sys.path.insert(0, "/home/conrad/src/claude_curcuma/curcuma/scripts/localinv_locality")
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, scipy.linalg as sla
from scipy.spatial import cKDTree
from real_analyze import load, pcg
from li import Cmat, PG_dense, local_rows, assemble
RUNS = "/home/conrad/src/claude_curcuma/localinv_runs"
RES = "/home/conrad/src/claude_curcuma/curcuma/scripts/localinv_locality/results_cpp"

def loadGX(prefix):
    meta = {}
    for line in open(prefix + ".meta"):
        k, v = line.split(); meta[k] = float(v) if any(c in v for c in ".e") else int(v)
    N = meta["N"]
    X = np.fromfile(prefix + ".X").reshape(N, 3)
    G = sp.csr_matrix((np.fromfile(prefix + ".Gval"), np.fromfile(prefix + ".Gidx", dtype=np.int32), np.fromfile(prefix + ".Gptr", dtype=np.int32)), shape=(N, N))
    return meta, X, G

def gl_matrix(X, A, R, Rext):
    """unsymmetrised Gl (row i = truncated column of local block inverse) as CSR"""
    rows = local_rows(X, A, R, Rext)
    N = len(X); I = []; J = []; V = []
    for i, (c, v, _) in rows.items():
        I += [i] * len(c); J += list(c); V += list(v)
    return sp.csr_matrix((V, (I, J)), shape=(N, N))

def spec_null(A, apply_dense, frag):
    """eigenvalues of M A on null(C) where M (dense symmetric N x N, already projected so that M C^T = 0) ; returns sorted nonzero-space eigenvalues"""
    L = np.linalg.cholesky(A)
    nf = int(frag.max()) + 1
    ev = np.linalg.eigvalsh(L.T @ apply_dense @ L)
    return ev  # caller drops nf zeros

def gen_pcg(A, b, frag, prec, tol, qfrag=None, qlast=None, maxit=500):
    """projected PCG with arbitrary preconditioner prec(r)->z (must return C z = 0). returns iters, status"""
    N = len(b); nf = frag.max() + 1
    cnt = np.bincount(frag, minlength=nf).astype(float)
    def proj(v): return v - (np.bincount(frag, weights=v, minlength=nf) / cnt)[frag]
    tol_abs = tol * (np.linalg.norm(b) + 1.0)
    q = qlast.copy() if qlast is not None and len(qlast) == N else np.zeros(N)
    qf = qfrag if qfrag is not None else np.zeros(nf)
    q += (qf - np.bincount(frag, weights=q, minlength=nf))[frag] / cnt[frag]
    r = proj(b - A @ q); z = prec(r); p = z.copy(); rz = r @ z; it = 0
    if np.linalg.norm(r) <= tol_abs: return 0, "ok"
    if not rz > 0: return 0, "indef"
    while it < maxit:
        Ap = A @ p; pAp = p @ Ap
        if not pAp > 0: return it, "indef"
        a = rz / pAp; q += a * p; r = proj(r - a * Ap); it += 1
        if np.linalg.norm(r) <= tol_abs:
            rt = proj(b - A @ q)
            return it, ("ok" if np.linalg.norm(rt) / tol_abs <= 10 else "trueres")
        z = prec(r); rzn = r @ z
        if not rzn > 0: return it, "indef"
        p = z + (rzn / rz) * p; rz = rzn
    return it, "noconv"

def make_proj(frag):
    nf = frag.max() + 1; cnt = np.bincount(frag, minlength=nf).astype(float)
    return lambda v: v - (np.bincount(frag, weights=v, minlength=nf) / cnt)[frag]

def prec_constraint(G, frag):
    """constraint preconditioner with general (possibly indefinite) S: z = G r - H S^-1 C G r ; uses LU, no PD requirement"""
    C = Cmat(frag); H = (G @ C.T).tocsr(); S = (C @ H).toarray()
    lu = sla.lu_factor(S)
    def prec(r):
        z = G @ r
        return z - H @ sla.lu_solve(lu, C @ z)
    return prec, S

def prec_pgp(G, frag):
    P = make_proj(frag)
    return lambda r: P(G @ P(r))

def build_rows(X, A, R, Rext, rows=None):
    """like li.local_rows but returns Gl (CSR, unsymmetrised), full-block row sum t_i = e_i^T B_i^-1 1, dropped sum d_i (entries R<r<=Rext), block sizes"""
    Rext = max(Rext, R); tree = cKDTree(X); N = len(X)
    I = []; J = []; V = []; t = np.zeros(N); d = np.zeros(N); bs = np.zeros(N, int)
    it = range(N) if rows is None else rows
    nb = tree.query_ball_point(X[list(it)], Rext * 1.0000001 + 1e-9)
    for i, cand in zip(it, nb):
        cand = np.array(sorted(cand)); r2 = ((X[cand] - X[i]) ** 2).sum(1); r2[cand == i] = 0.0
        m = r2 <= Rext * Rext; idx = cand[m]; r2 = r2[m]; k = int(np.searchsorted(idx, i))
        B = A[np.ix_(idx, idx)]
        e = np.zeros(len(idx)); e[k] = 1
        x = sla.cho_solve(sla.cho_factor(B, lower=True), e)
        keep = r2 <= R * R
        I += [i] * int(keep.sum()); J += list(idx[keep]); V += list(x[keep])
        t[i] = x.sum(); d[i] = x[~keep].sum(); bs[i] = len(idx)
    Gl = sp.csr_matrix((V, (I, J)), shape=(N, N))
    return Gl, t, d, bs

def read_elems(xyz):
    L = open(xyz).read().splitlines(); n = int(L[0].split()[0])
    el = [l.split()[0] for l in L[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]) / 0.529177210903
    return np.array(el), X
