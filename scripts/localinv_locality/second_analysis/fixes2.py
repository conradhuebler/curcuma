from common import *
from fixes import fsai_L, dense_op
import time
def run(tag, nm, R=None, Rext=None, dense_max=2100, fs=True):
    meta, A, X, frag, b, Gc = load(f"{RUNS}/{tag}/{nm}/dump"); N = meta["N"]; nf = int(frag.max()) + 1
    R = R or meta["radius_bohr"]; Rext = Rext or meta["ext_bohr"]
    kw = dict(qfrag=meta["qfrag"], qlast=meta["qlast"]); tol = meta["tol"]
    Lc = np.linalg.cholesky(A) if N <= dense_max else None
    res = {}
    def report(name, G, kind="con"):
        try:
            if kind == "con": prec, S = prec_constraint(G, frag)
            else: prec = prec_pgp(G, frag)
            it, st = gen_pcg(A, b, frag, prec, tol, **kw)
        except Exception as e: it, st = -1, "error"
        s = f"{it}{'' if st == 'ok' else '(' + st + ')'}"
        if Lc is not None and st == "ok":
            M = dense_op(kind, G, frag); ev = np.linalg.eigvalsh(Lc.T @ M @ Lc); pos = ev[ev > 1e-9 * abs(ev).max()]; s += f" k={pos[-1] / pos[0]:.2f}"
        res[name] = s
    itj, _, _, _ = pcg(A, b, frag, None, tol, **kw)
    t0 = time.time(); Gl, t, d, bs = build_rows(X, A, R, Rext)
    G = ((Gl + Gl.T) * 0.5).tocsr(); s = np.asarray(G.sum(1)).ravel()
    lam = spla.eigsh(G, k=1, which="SA", return_eigenvectors=False, tol=1e-8)[0]
    itc, _, _, stc = pcg(A, b, frag, G, tol, **kw); res["cpp-guards"] = f"{itc}{'' if stc == 'ok' else '(' + stc + ')'}"
    report("pgp", G, "pgp")
    Gr = (G + sp.diags(np.maximum(0, -s))).tocsr(); report("clamp", Gr); report("clamp+pgp", Gr, "pgp")
    lr = spla.eigsh(Gr, k=1, which="SA", return_eigenvectors=False, tol=1e-8)[0]
    report("lump", (G + sp.diags(d)).tocsr()); report("lump+", (G + sp.diags(np.maximum(d, 0))).tocsr())
    if fs:
        L = fsai_L(A, X, R); report(f"fsai{R:g}", (L.T @ L).tocsr()); L = fsai_L(A, X, R + 2); report(f"fsai{R+2:g}", (L.T @ L).tocsr())
    print(f"{tag}:{nm} N={N} nf={nf} R/Rext={R:g}/{Rext:g} jac={itj} lmin(G)={lam:+.4f} meanrow={s.mean():+.4f} fracneg={np.mean(s<0):.2f} lmin(clamp)={lr:+.4f} | " + " | ".join(f"{k}: {v}" for k, v in res.items()), flush=True)
if __name__ == "__main__":
    for a in sys.argv[1:]:
        p = a.split(":"); run(p[0], p[1], float(p[2]) if len(p) > 2 and p[2] else None, float(p[3]) if len(p) > 3 and p[3] else None, fs=(len(p) < 5 or p[4] == "1"))
