#!/usr/bin/env python3
"""Measurement probe (Claude Generated, Nov 2026; kept for reproduction of docs/QM_RI_QCOMP_2026-11.md, not a test):
Q-index compression of the RI-JK tensor on PySCF's own DF tensor (def2-universal-JKFIT), HF.
Usage: NT=<threads> python3 probe_pyscf.py <xyz> <basis> [gram,gramocc,gramoa,gramoa_g,gramocc_g,metric]
Variants:
  gram   : M = B W B^T (W = AO-pair weights, off-diagonal pairs x2 = full-matrix Frobenius), keep eigvecs with s > t
  gramocc: M_occ = sum_ij X^Q_ij X^P_ij of the converged occupied pairs (density-weighted; reference for "best possible")
  metric : drop eigenvalues w < t of the Coulomb-normalised metric (curcuma -qm.ri_metric eigen)
Energy errors vs the dense RI-JK: fixed density (dense density) and relaxed SCF from the dense density.
"""
import sys, time, numpy as np
from pyscf import gto, scf, df, lib

xyz, basis = sys.argv[1], sys.argv[2]
variants = sys.argv[3].split(",") if len(sys.argv) > 3 else ["gram"]
lib.num_threads(int(__import__("os").environ.get("NT", "16")))
lines = open(xyz).read().splitlines()
nat = int(lines[0]); atoms = "\n".join(lines[2:2 + nat])
mol = gto.M(atom=atoms, basis=basis, verbose=0, max_memory=150000)
aux = "def2-universal-jkfit"
mf = scf.RHF(mol).density_fit(auxbasis=aux)
mf.with_df.max_memory = 150000
mf.conv_tol = 1e-10; mf.conv_tol_grad = 1e-6; mf.max_cycle = 150
t0 = time.time(); e0 = mf.kernel(); tscf = time.time() - t0
B = np.asarray(mf.with_df._cderi)
naux, npair = B.shape
n = mol.nao
dm = mf.make_rdm1()
print(f"# {xyz.split('/')[-1]} {basis} n {n} naux {naux} nocc {mol.nelectron//2} E_dense {e0:.10f} cyc {mf.cycles} tscf {tscf:.1f}s", flush=True)
tri = np.tril_indices(n)
w = np.where(tri[0] == tri[1], 1.0, 2.0)
dmp = (dm)[tri] * w  # contraction weights for packed


def efix(Bc):
    # E2 at fixed density: 1/2 Tr(P J) - 1/4 Tr(P K)
    g = Bc @ dmp
    ej = 0.5 * g @ g
    mo = mf.mo_coeff[:, mf.mo_occ > 0]
    ek = 0.0
    for q0 in range(0, Bc.shape[0], 256):
        blk = Bc[q0:q0 + 256]
        for r in blk:
            full = lib.unpack_tril(r)
            x = mo.T @ full @ mo
            ek += np.sum(x * x)
    ek = 2.0 * ek  # Tr(P K)/4 with P = 2 C C^T: (1/4) * 4 sum_ij (ij|ij)... K energy = - sum_Q sum_ij (X_ij)^2
    return ej - 0.5 * ek


E2_dense = efix(B)


def relaxed(Bc):
    m2 = scf.RHF(mol).density_fit(auxbasis=aux)
    m2.with_df.max_memory = 150000
    m2.with_df._cderi = Bc
    m2.conv_tol = 1e-10; m2.conv_tol_grad = 1e-6; m2.max_cycle = 150
    e = m2.kernel(dm0=dm)
    return e, m2.cycles, m2.converged


thr = [1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9]
for v in variants:
    t1 = time.time()
    if v == "gram":
        Bw = B * np.sqrt(w)
        M = Bw @ Bw.T
        del Bw
        s, U = np.linalg.eigh(M)
        tag = "s"
    elif v == "gramocc":
        mo = mf.mo_coeff[:, mf.mo_occ > 0]
        no = mo.shape[1]
        X = np.empty((naux, no * no))
        for q in range(naux):
            full = lib.unpack_tril(B[q]); X[q] = (mo.T @ full @ mo).ravel()
        M = X @ X.T; del X
        s, U = np.linalg.eigh(M)
        tag = "s_occ"
    elif v in ("gramoa", "gramoa_g", "gramocc_g"):
        if v == "gramoa":
            V = mf.mo_coeff[:, mf.mo_occ > 0]
        else:
            D0 = mf.get_init_guess(key="minao") / 2.0
            ev, EV = np.linalg.eigh(D0)
            keepv = ev > 1e-10 * ev.max()
            V = EV[:, keepv] * np.sqrt(ev[keepv])
        no = V.shape[1]
        cols = n * no if v != "gramocc_g" else no * no
        X = np.empty((naux, cols))
        for q in range(naux):
            full = lib.unpack_tril(B[q]); x = full @ V
            X[q] = x.ravel() if v != "gramocc_g" else (V.T @ x).ravel()
        M = X @ X.T; del X
        s, U = np.linalg.eigh(M)
        tag = "s_" + v
    elif v == "metric":
        auxmol = df.addons.make_auxmol(mol, aux)
        j2 = auxmol.intor("int2c2e")
        T = df.incore.aux_e2(mol, auxmol, "int3c2e", aosym="s2ij").T  # naux x npair
        d = 1.0 / np.sqrt(np.diag(j2))
        jn = d[:, None] * j2 * d[None, :]
        wm, Um = np.linalg.eigh(jn)
        Tn = d[:, None] * T
        del T
        tag = "w"
    tsetup = time.time() - t1
    print(f"## variant {v} (decomposition {tsetup:.1f}s)", flush=True)
    for t in thr:
        if v != "metric":
            keep = s > t
            k = int(keep.sum())
            Bc = np.ascontiguousarray(U[:, keep].T @ B)
        else:
            keep = wm > t
            k = int(keep.sum())
            Bc = np.ascontiguousarray((Um[:, keep] / np.sqrt(wm[keep])).T @ Tn)
        dEf = efix(Bc) - E2_dense
        e, cyc, conv = relaxed(Bc)
        print(f"{v} {tag}>{t:.0e} k {k} naux/k {naux/k:.3f} dE_fixed {dEf:+.3e} dE_scf {e-e0:+.3e} cyc {cyc} conv {conv}", flush=True)
        if k == naux:
            break
