from common import *
import time
def fsai_L(A, X, R):
    N = len(X); t = cKDTree(X); rows = []; cols = []; vals = []
    nb = t.query_ball_point(X, R)
    for i in range(N):
        P = sorted(j for j in nb[i] if j <= i)
        y = sla.cho_solve(sla.cho_factor(A[np.ix_(P, P)], lower=True), np.eye(len(P))[:, -1])
        y = y / np.sqrt(y[-1]); rows += [i] * len(P); cols += P; vals += list(y)
    return sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
def invsqrt_L(A, X, R, Rext):
    N = len(X); t = cKDTree(X); rows = []; cols = []; vals = []
    nb = t.query_ball_point(X, Rext)
    for i in range(N):
        idx = np.array(sorted(nb[i])); k = int(np.searchsorted(idx, i))
        w, V = np.linalg.eigh(A[np.ix_(idx, idx)]); x = (V * w ** -0.5) @ V[k]
        keep = np.linalg.norm(X[idx] - X[i], axis=1) <= R
        rows += [i] * int(keep.sum()); cols += list(idx[keep]); vals += list(x[keep])
    return sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
def dense_op(kind, G, frag):
    C = Cmat(frag).toarray(); Gd = G.toarray()
    if kind == "con":
        H = Gd @ C.T; S = C @ H; return Gd - H @ np.linalg.solve(S, H.T)
    nf = C.shape[0]; cnt = C.sum(1); P = np.eye(len(frag)) - C.T @ (C / cnt[:, None]); return P @ Gd @ P
def run(tag, nm, extra=False, dense_max=2100):
    meta, A, X, frag, b, Gc = load(f"{RUNS}/{tag}/{nm}/dump"); N = meta["N"]; R, Rext = meta["radius_bohr"], meta["ext_bohr"]; nf = int(frag.max()) + 1
    kw = dict(qfrag=meta["qfrag"], qlast=meta["qlast"]); tol = meta["tol"]
    Lc = np.linalg.cholesky(A) if N <= dense_max else None
    def report(name, G, kind="con", nnz=None):
        try:
            if kind == "con":
                prec, S = prec_constraint(G, frag); sneg = int((np.linalg.eigvalsh(S) <= 0).sum())
            else:
                prec = prec_pgp(G, frag); sneg = -1
            it, st = gen_pcg(A, b, frag, prec, tol, **kw)
        except Exception as e:
            it, st, sneg = -1, "error:" + type(e).__name__, -9
        s = f"  {name:22s} nnz/row {((G.nnz if nnz is None else nnz) / N):6.1f} iters {it:3d} {st:8s} Sneg {sneg:2d}"
        if Lc is not None:
            try:
                M = dense_op(kind, G, frag); ev = np.linalg.eigvalsh(Lc.T @ M @ Lc)
                # nf zero eigenvalues expected; report negatives and positive range
                tolz = 1e-9 * abs(ev).max(); neg = int((ev < -tolz).sum()); pos = ev[ev > tolz]
                s += f"  PGA: neg {neg} pos [{pos[0]:.4f}, {pos[-1]:.4f}] kappa {pos[-1] / pos[0]:.2f} (n>{2*np.median(pos):.2f}: {(pos > 2*np.median(pos)).sum()})"
            except Exception as e:
                s += " spec error"
        print(s, flush=True)
    itj, _, _, _ = pcg(A, b, frag, None, tol, **kw)
    print(f"== {tag}:{nm} N={N} nfrag={nf} R/Rext={R:g}/{Rext:g} cpp_ok={meta['ok']} Jacobi {itj}", flush=True)
    itc, _, _, stc = pcg(A, b, frag, Gc, tol, **kw); print(f"  cpp guards: {itc} {stc}")
    t0 = time.time(); Gl, t, d, bs = build_rows(X, A, R, Rext); tb = time.time() - t0
    G = ((Gl + Gl.T) * 0.5).tocsr(); print(f"  rebuild max diff {abs(G - Gc).max():.1e}; row sums of G: mean {G.sum() / N:+.5f} min {G.sum(1).min():+.4f} frac negative {(np.asarray(G.sum(1)).ravel() < 0).mean():.3f}; full-block sums t: mean {t.mean():+.5f} min {t.min():+.4f}; dropped d: mean {d.mean():+.5f}")
    lam = spla.eigsh(G, k=min(6, N - 2), which="SA", return_eigenvectors=False, tol=1e-9); lam.sort(); print("  smallest eig(G):", " ".join(f"{x:+.4e}" for x in lam))
    report("G con (LU S)", G, "con"); report("G pgp", G, "pgp")
    s = np.asarray(G.sum(1)).ravel()
    for fac in (1.0, 1.5, 3.0):
        report(f"rowshift x{fac} con", (G + sp.diags(np.maximum(0, -fac * s))).tocsr(), "con")
    report("rowshift x1.5 pgp", (G + sp.diags(np.maximum(0, -1.5 * s))).tocsr(), "pgp")
    ms = max(0.0, -s.mean())
    if ms > 0:
        for fac in (1.5, 3.0): report(f"meanshift x{fac} con", (G + fac * ms * sp.identity(N)).tocsr(), "con")
    report("lump (G_ii+=d_i) con", (G + sp.diags(d)).tocsr(), "con"); report("lump pgp", (G + sp.diags(d)).tocsr(), "pgp")
    report("lump+ (d_i>0 only) con", (G + sp.diags(np.maximum(d, 0))).tocsr(), "con")
    if lam[0] < 0:
        for fac in (1.01, 1.5, 3.0):
            report(f"lanczos shift x{fac} con", (G + fac * (-lam[0]) * sp.identity(N)).tocsr(), "con")
    L = fsai_L(A, X, R); report(f"fsai R={R:g}", (L.T @ L).tocsr(), "con", nnz=2 * L.nnz)
    if extra:
        L = fsai_L(A, X, R + 2); report(f"fsai R={R+2:g}", (L.T @ L).tocsr(), "con", nnz=2 * L.nnz)
        L = invsqrt_L(A, X, R, Rext); report("invsqrt L^T L", (L.T @ L).tocsr(), "con", nnz=2 * L.nnz)
        if N <= dense_max:
            Gd = Gl.T @ (A @ Gl.toarray()); report("Gl^T A Gl (dense)", sp.csr_matrix(Gd), "con", nnz=2 * Gl.nnz + N * N)
            mn = Gl.minimum(Gl.T); mx = Gl.maximum(Gl.T); Gmin = sp.csr_matrix(np.where(abs(mn.toarray()) < abs(mx.toarray()), mn.toarray(), mx.toarray()))
            w = np.linalg.eigvalsh(Gmin.toarray()); print(f"  min-abs symmetrisation: lambda_min {w[0]:+.4e} nneg {(w<0).sum()}"); report("min-abs sym con", Gmin, "con")
            ws = np.linalg.eigvals(Gl.toarray()); print(f"  eig(Gl) unsymmetrised: min real {ws.real.min():+.4e}, max |imag| {abs(ws.imag).max():.2e}, n(real<0) {(ws.real<0).sum()}")
if __name__ == "__main__":
    for a in sys.argv[1:]:
        tag, nm, ex = a.split(":"); run(tag, nm, extra=(ex == "1"))
