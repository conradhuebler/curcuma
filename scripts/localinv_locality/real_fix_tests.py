"""Offline tests of ways to avoid the Jacobi fallback of the local inverse, on a REAL dump (C++ A, geometry, b, G).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human; Python only, nothing here is in the C++ code.
Reads a dump written with -gfnff.dev_localinv_dump (see real_analyze.py) of a case where the C++ guards rejected G, or of a
working case, and compares candidates G' for the same A, b and warm start:
  cpp        the dumped G (what the C++ code built)
  py         G rebuilt here from the real A and geometry (must equal cpp: validates the Python builder)
  shift      G + delta I, delta = 1.01 (-lambda_min(G)) + 1e-12 (only if G is indefinite)
  clip       G with eigenvalues below eps*max replaced by eps*max (dense eigendecomposition, diagnostic only)
  taper      entries multiplied by (1 - (r/R)^2)^2 (smooth cut-off at R)
  fsai       G = L^T L, row i of L from A[P,P] y = e_i, P = {j <= i within R}, L_ij = y_j / sqrt(y_i)  (SPD for any
             pattern; Kolotilina and Yeremin, SIAM J. Matrix Anal. Appl. 14 (1993) 45, from memory, not looked up)
  blockjac   block-diagonal inverse of principal blocks of A on cubic cells of side s bohr (SPD for any partition)
For each: stored entries per row, lambda_min(G'), iterations of the projected CG (replay, warm start as C++), spectrum
[lo, hi] and kappa of P_G' A on null(C) (dense, N <= --dense-max).

Usage: python real_fix_tests.py <dump prefix> [--dense-max 2600] [--json out.json]
"""
import argparse
import json

import numpy as np
import scipy.sparse as sp

from li import Cmat, PG_dense, assemble, local_rows
from real_analyze import load, pcg


def spectrum(A, G, frag, nf):
    C = Cmat(frag).toarray()
    L = np.linalg.cholesky(A)
    try:
        PGm, S = PG_dense(G, C)
        ev = np.linalg.eigvalsh(L.T @ PGm @ L)[nf:]
        return float(ev[0]), float(ev[-1])
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")


def fsai(A, X, R):
    N = len(X)
    from scipy.spatial import cKDTree
    t = cKDTree(X)
    rows, cols, vals = [], [], []
    for i in range(N):
        P = sorted(j for j in t.query_ball_point(X[i], R) if j <= i)
        if P[-1] != i:
            P.append(i)
        y = np.linalg.solve(A[np.ix_(P, P)], np.eye(len(P))[:, -1])
        y = y / np.sqrt(y[-1])
        rows += [i] * len(P)
        cols += P
        vals += list(y)
    L = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    return (L.T @ L).tocsr()


def blockjac(A, X, s):
    cell = np.floor(X / s).astype(int)
    key = {}
    for i, c in enumerate(map(tuple, cell)):
        key.setdefault(c, []).append(i)
    N = len(X)
    rows, cols, vals = [], [], []
    for idx in key.values():
        B = np.linalg.inv(A[np.ix_(idx, idx)])
        for a, i in enumerate(idx):
            for b_, j in enumerate(idx):
                rows.append(i)
                cols.append(j)
                vals.append(B[a, b_])
    return sp.csr_matrix((vals, (rows, cols)), shape=(N, N))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--dense-max", type=int, default=2600)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    meta, A, X, frag, b, Gc = load(a.prefix)
    N, nf = meta["N"], int(frag.max()) + 1
    R, Rext = meta["radius_bohr"], meta["ext_bohr"]
    tol = meta["tol"]
    dense = N <= a.dense_max
    print(f"{a.prefix}: N={N} nfrag={nf} R/Rext={R:g}/{Rext:g} cpp_ok={meta['ok']}")
    cands = {"cpp": sp.csr_matrix(Gc)}
    try:
        Gp = assemble(local_rows(X, A, R, Rext), N).tocsr()
        cands["py"] = Gp
        print(f"  Python rebuild vs dumped G: max|G_py - G_cpp| = {abs(Gp - Gc).max():.2e}")
    except np.linalg.LinAlgError:
        print("  Python rebuild: a block is not positive definite (as the C++ build would report)")
        Gp = Gc
    G0 = Gc.toarray() if dense else None
    if dense:
        w, V = np.linalg.eigh(G0)
        neg = int((w < 0).sum())
        print(f"  dumped G: lambda_min={w[0]:.3e} lambda_max={w[-1]:.3e}  negative eigenvalues: {neg} of {N}")
        d = max(0.0, -w[0]) * 1.01 + 1e-12
        cands["shift"] = sp.csr_matrix(G0 + d * np.eye(N)) if w[0] < 0 else cands["cpp"]
        eps = 1e-3 * w[-1]
        cands["clip"] = sp.csr_matrix((V * np.maximum(w, eps)) @ V.T)
        # deflate: repair only the few most negative eigenpairs, found with sparse Lanczos (scalable form of clip):
        # G' = G + sum_i (eps - lambda_i) v_i v_i^T for lambda_i < eps; applied here densely, in C++ it would be a low-rank update
        import scipy.sparse.linalg as spla
        k = min(8, N - 2)
        lam, vec = spla.eigsh(Gc, k=k, which="SA")
        Gd = G0.copy()
        nrep = 0
        for l_, v_ in zip(lam, vec.T):
            if l_ < eps:
                Gd += (eps - l_) * np.outer(v_, v_)
                nrep += 1
        print(f"  deflate: Lanczos found {nrep} eigenvalues below eps={eps:.2e} among the {k} smallest ({', '.join(f'{x:.2e}' for x in lam[:4])} ...)")
        cands["deflate"] = sp.csr_matrix(Gd)
    if not dense:   # sparse shift: lambda_min by Lanczos (diagnostic for large N; clip/deflate need dense algebra)
        import scipy.sparse.linalg as spla
        lam0 = float(spla.eigsh(Gc, k=1, which="SA")[0][0])
        print(f"  dumped G: lambda_min (Lanczos) = {lam0:.3e}")
        if lam0 < 0:
            cands["shift"] = sp.csr_matrix(Gc + (1.01 * (-lam0) + 1e-12) * sp.identity(N))
    coo = Gc.tocoo()
    r = np.linalg.norm(X[coo.row] - X[coo.col], axis=1)
    taper = (1.0 - np.minimum(r / R, 1.0) ** 2) ** 2
    cands["taper"] = sp.csr_matrix((coo.data * taper, (coo.row, coo.col)), shape=(N, N))
    cands["fsai"] = fsai(A, X, R)
    for s in (6.0, 10.0):
        cands[f"blockjac{s:g}"] = blockjac(A, X, s)
    out = {"prefix": a.prefix, "N": N, "nfrag": nf, "R": R, "Rext": Rext, "cpp_ok": meta["ok"], "cands": {}}
    it_d, _, _, _ = pcg(A, b, frag, None, tol, qfrag=meta["qfrag"], qlast=meta["qlast"])
    out["jacobi_iters"] = it_d
    print(f"  Jacobi: {it_d} iterations")
    print(f"  {'candidate':11s} {'nnz/row':>8s} {'lmin(G)':>10s} {'iters':>6s} {'C++ guard':>14s} {'S=CGC^T':>14s}  P_G A on null(C): [lo, hi]  kappa")
    for name, G in cands.items():
        nnzr = G.nnz / N
        lmin = float(np.linalg.eigvalsh(G.toarray())[0]) if dense else float("nan")
        try:
            it, conv, ritz, status = pcg(A, b, frag, G, tol, qfrag=meta["qfrag"], qlast=meta["qlast"])
        except Exception as e:   # singular S for an indefinite G
            it, conv, ritz, status = -1, False, None, "error"
        smin = float(np.linalg.eigvalsh(Cmat(frag).toarray() @ G.toarray() @ Cmat(frag).toarray().T)[0]) if dense and nf <= 3000 else float("nan")
        lo, hi = spectrum(A, G.toarray(), frag, nf) if dense else (float("nan"), float("nan"))
        out["cands"][name] = {"nnz_row": nnzr, "lmin": lmin, "iters": it, "converged": conv, "status": status, "S_min": smin, "lo": lo, "hi": hi,
                              "kappa": hi / lo if lo == lo and lo > 0 else None}
        print(f"  {name:11s} {nnzr:8.1f} {lmin:10.3e} {it:6d} {status:>14s} Smin={smin:9.2e}  [{lo:8.4f}, {hi:8.4f}]  {hi / lo if lo == lo and lo > 0 else float('nan'):.2f}")
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
