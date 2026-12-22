"""Analysis of a dump written by the C++ code (-gfnff.dev_localinv_dump <prefix>, EEQSolver::solveWithProjectedPCG).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
Unlike li.py this reads the REAL matrix A (Phase-2 EEQ matrix of curcuma), the real geometry, fragments, right-hand
side b and the local inverse G that the C++ code built. Python only does the linear algebra afterwards.

Usage: python real_analyze.py <prefix> [--cpp-iters N] [--dense-max 3500] [--json out.json]
  - checks: A symmetric, G symmetric, largest r_ij of a stored G entry <= R, G entries per row
  - replay of the projected CG (cold start, tolerance of the C++ code) with Jacobi and with the dumped G;
    iteration counts are compared with --cpp-iters (the number the C++ code printed for localinv)
  - Ritz extremes of the preconditioned operator from the CG coefficients (any N)
  - N <= --dense-max: eigenvalues of A, of P_G A on null(C) (Jacobi and G), lambda_min(G), ||G - A^-1||,
    decay of |A^-1_ij| and |K_ij|, K = (PAP)^+, over the distance
Needs numpy and scipy. Context: docs/EEQ_LOCALINV_LOCALITY_2026-12.md
"""
import argparse
import json
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from li import Cmat, PG_dense


def load(prefix):
    meta = {}
    for line in open(prefix + ".meta"):
        k, v = line.split()
        meta[k] = float(v) if any(c in v for c in ".e") else int(v)
    N = meta["N"]
    A = np.fromfile(prefix + ".A", dtype=np.float64).reshape(N, N).T.copy()
    X = np.fromfile(prefix + ".X", dtype=np.float64).reshape(N, 3)
    frag = np.fromfile(prefix + ".frag", dtype=np.int32)
    b = np.fromfile(prefix + ".b", dtype=np.float64)
    import os
    meta["qfrag"] = np.fromfile(prefix + ".qfrag", dtype=np.float64) if os.path.exists(prefix + ".qfrag") else None
    meta["qlast"] = np.fromfile(prefix + ".qlast", dtype=np.float64) if os.path.exists(prefix + ".qlast") else None
    try:
        ptr = np.fromfile(prefix + ".Gptr", dtype=np.int32)
        idx = np.fromfile(prefix + ".Gidx", dtype=np.int32)
        val = np.fromfile(prefix + ".Gval", dtype=np.float64)
        G = sp.csr_matrix((val, idx, ptr), shape=(N, N))
    except FileNotFoundError:
        G = None
    return meta, A, X, frag, b, G


def pcg(A, b, frag, G, tol, maxit=500, qfrag=None, qlast=None):
    """Projected PCG as in solveWithProjectedPCG (cold start q=0 shifted to qfrag=0; G=None: Jacobi).
    Returns iterations, converged, Ritz extremes of the preconditioned operator from the CG coefficients."""
    N = len(b)
    nf = frag.max() + 1
    cnt = np.bincount(frag, minlength=nf).astype(float)
    C = Cmat(frag)

    def proj(v):
        return v - ((C @ v) / cnt)[frag]

    if G is None:
        Minv = 1.0 / np.diag(A)
        sM = np.bincount(frag, weights=Minv, minlength=nf)

        def prec(r):
            z = Minv * r
            return z - Minv * (C @ z)[frag] / sM[frag]
    else:
        H = (G @ C.T).tocsr()
        Sm = (C @ H)
        # C++: S = C G C^T is factorised with a sparse Cholesky; failure = build rejected ("S is not positive definite")
        try:
            np.linalg.cholesky(Sm.toarray())
        except np.linalg.LinAlgError:
            return 0, False, None, "rejected_S"
        lu = spla.splu(Sm.tocsc())

        def prec(r):
            z = G @ r
            return z - H @ lu.solve(C @ z)
    tol_abs = tol * (np.linalg.norm(b) + 1.0)
    # start as in run_cg: previous charges (warm start) or zero, shifted per fragment onto qfrag (zero if not dumped)
    q = qlast.copy() if qlast is not None and len(qlast) == N else np.zeros(N)
    qf = qfrag if qfrag is not None else np.zeros(nf)
    q += (qf - np.bincount(frag, weights=q, minlength=nf))[frag] / cnt[frag]
    r = proj(b - A @ q)
    z = prec(r)
    p = z.copy()
    rz = r @ z
    it = 0
    conv = np.linalg.norm(r) <= tol_abs
    al, be = [], []
    status = "ok"
    if G is not None and not conv and not rz > 0:
        return it, False, None, "indefinite_CG"
    while not conv and it < maxit:
        Ap = A @ p
        pAp = p @ Ap
        if not pAp > 0:
            status = "indefinite_CG"
            break
        a = rz / pAp
        q += a * p
        r = proj(r - a * Ap)
        it += 1
        al.append(a)
        if np.linalg.norm(r) <= tol_abs:
            conv = True
            break
        z = prec(r)
        rzn = r @ z
        if not rzn > 0:
            status = "indefinite_CG" if G is not None else "ok"
            break
        be.append(rzn / rz)
        p = z + (rzn / rz) * p
        rz = rzn
    if G is not None and status == "ok":
        if not conv:
            status = "no_convergence"
        else:   # guard (c) of the C++ code: true projected residual after the first converged solve of a build
            rt = proj(b - A @ q)
            if np.linalg.norm(rt) / tol_abs > 10.0:
                status = "true_residual"
    ritz = None
    if len(al) >= 2:
        k = len(al)
        d = np.empty(k)
        e = np.empty(k - 1)
        for j in range(k):
            d[j] = 1.0 / al[j] + (be[j - 1] / al[j - 1] if j > 0 else 0.0)
        for j in range(k - 1):
            e[j] = np.sqrt(be[j]) / al[j]
        T = np.diag(d) + np.diag(e, 1) + np.diag(e, -1)
        w = np.linalg.eigvalsh(T)
        ritz = (float(w[0]), float(w[-1]))
    return it, bool(conv), ritz, status


def decay_table(M, D, rmax=44.0):
    iu = np.triu_indices_from(M, 1)
    d = D[iu]
    v = np.abs(M[iu])
    rows = []
    for lo in np.arange(2.0, rmax, 3.0):
        m = (d >= lo) & (d < lo + 3.0)
        if m.sum() >= 10:
            rows.append((float(lo + 1.5), float(v[m].max()), float(np.median(v[m]))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--cpp-iters", type=int, default=None)
    ap.add_argument("--dense-max", type=int, default=3500)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    meta, A, X, frag, b, G = load(a.prefix)
    N = meta["N"]
    nf = int(frag.max()) + 1
    R, Rext = meta["radius_bohr"], meta["ext_bohr"]
    out = {"prefix": a.prefix, "N": N, "nfrag": nf, "R": R, "Rext": Rext, "cpp_ok": meta["ok"]}
    print(f"{a.prefix}: N={N} nfrag={nf} R/Rext={R:g}/{Rext:g} cpp_ok={meta['ok']} nnz/row={meta['nnz_per_row']:.1f} block={meta['mean_block']:.0f}")
    out["A_asym_max"] = float(np.abs(A - A.T).max())
    print(f"  max|A - A^T| = {out['A_asym_max']:.2e}")
    if G is not None:
        coo = G.tocoo()
        r = np.linalg.norm(X[coo.row] - X[coo.col], axis=1)
        out["G_asym_max"] = float(abs(G - G.T).max())
        out["G_rmax"] = float(r.max())
        out["G_nnz_row"] = G.nnz / N
        print(f"  G: nnz/row={G.nnz / N:.1f} max r_ij of a stored entry={r.max():.4f} bohr (R={R:g})  max|G-G^T|={out['G_asym_max']:.2e}")
    tol = meta["tol"]
    it_d, conv_d, ritz_d, _st = pcg(A, b, frag, None, tol, qfrag=meta['qfrag'], qlast=meta['qlast'])
    out["py_iters_diag"] = it_d
    print(f"  Python replay (warm start as C++): Jacobi {it_d} iterations (converged={conv_d}), Ritz [{ritz_d[0]:.3f}, {ritz_d[1]:.3f}]" if ritz_d else f"  Python replay (warm start as C++): Jacobi {it_d}")
    if ritz_d:
        out["ritz_diag"] = ritz_d
    if G is not None:
        it_g, conv_g, ritz_g, st_g = pcg(A, b, frag, G, tol, qfrag=meta['qfrag'], qlast=meta['qlast'])
        out["py_iters_li"] = it_g
        out["py_status_li"] = st_g
        print(f"  Python replay of the C++ guards for G: {st_g} (C++ build ok flag: {meta['ok']})")
        out["cpp_iters_li"] = a.cpp_iters
        print(f"  Python replay: localinv {it_g} iterations (converged={conv_g}), C++ printed {a.cpp_iters}; Ritz [{ritz_g[0]:.3f}, {ritz_g[1]:.3f}]" if ritz_g else f"  Python replay: localinv {it_g}")
        if ritz_g:
            out["ritz_li"] = ritz_g
            out["ritz_kappa_li"] = ritz_g[1] / ritz_g[0]
            if ritz_d:
                out["ritz_kappa_diag"] = ritz_d[1] / ritz_d[0]
    if N <= a.dense_max:
        C = Cmat(frag).toarray()
        w = np.linalg.eigvalsh(A)
        out["eigA"] = [float(w[0]), float(w[-1])]
        print(f"  eig(A) = [{w[0]:.4f}, {w[-1]:.3f}]  positive definite: {w[0] > 0}")
        if w[0] > 0:
            L = np.linalg.cholesky(A)
            Ninv = np.linalg.inv(A)
            K, _ = PG_dense(Ninv, C)

            def spec(Gd, lab):
                PGm, S = PG_dense(Gd, C)
                ev = np.linalg.eigvalsh(L.T @ PGm @ L)[nf:]
                return float(ev[0]), float(ev[-1])

            lo, hi = spec(np.diag(1.0 / np.diag(A)), "diag")
            out["spec_diag"] = [lo, hi]
            print(f"  P_G A on null(C), Jacobi:   [{lo:.4f}, {hi:.4f}] kappa={hi / lo:.2f}")
            if G is not None:
                Gd = G.toarray()
                lo, hi = spec(Gd, "li")
                out["spec_li"] = [lo, hi]
                out["kappa_li"] = hi / lo
                E = Gd - Ninv
                out["E_2"] = float(np.linalg.norm(E, 2))
                out["E_inf"] = float(np.abs(E).sum(1).max())
                out["G_lmin"] = float(np.linalg.eigvalsh(Gd)[0])
                print(f"  P_G A on null(C), localinv: [{lo:.4f}, {hi:.4f}] kappa={hi / lo:.2f}  |G-A^-1|_2={out['E_2']:.3e}  lambda_min(G)={out['G_lmin']:.3e}")
            D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
            out["decay_Ainv"] = decay_table(Ninv, D)
            out["decay_K"] = decay_table(K, D)
            print("  decay (r bohr: max, median): A^-1 | K=(PAP)^+")
            for (r1, m1, d1), (_, m2, d2) in zip(out["decay_Ainv"], out["decay_K"]):
                print(f"    {r1:5.1f}: {m1:.2e} {d1:.2e} | {m2:.2e} {d2:.2e}")
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
