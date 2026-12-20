"""Perturbation test on two REAL dumps of the C++ local inverse (-gfnff.dev_localinv_dump, see real_analyze.py).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
Run curcuma twice on two structures that differ only in the position of a subset of atoms (real_run.py --perturb
writes the second structure: whole fragments moved rigidly). This script finds the moved atoms, then for every
unmoved atom i compares row i of G and the A entries between unmoved atoms bitwise, and sorts the rows by the
distance of atom i to the moved set (old and new positions): rows farther than R + R_ext must be identical.

Usage: python real_perturb.py <prefix_before> <prefix_after>
"""
import sys

import numpy as np

from real_analyze import load


def main():
    pa, pb = sys.argv[1], sys.argv[2]
    ma, A1, X1, f1, b1, G1 = load(pa)
    mb, A2, X2, f2, b2, G2 = load(pb)
    N = ma["N"]
    R, Rext = ma["radius_bohr"], ma["ext_bohr"]
    assert N == mb["N"] and R == mb["radius_bohr"] and Rext == mb["ext_bohr"], "dumps differ in N, R or R_ext"
    moved = np.linalg.norm(X1 - X2, axis=1) > 1e-9
    um = ~moved
    print(f"N={N}  moved atoms={moved.sum()}  R/Rext={R:g}/{Rext:g}  fragments equal={np.array_equal(f1, f2)}")
    print("A entries between unmoved atoms bitwise equal:", np.array_equal(A1[np.ix_(um, um)], A2[np.ix_(um, um)]))
    # distance of every atom to the moved set, old and new positions
    from scipy.spatial import cKDTree
    d1, _ = cKDTree(X1[moved]).query(X1)
    d2, _ = cKDTree(X2[moved]).query(X2)
    dm = np.minimum(d1, d2)
    G1 = G1.tocsr()
    G2 = G2.tocsr()
    same = np.zeros(N, bool)
    for i in range(N):
        a0, a1 = G1.indptr[i], G1.indptr[i + 1]
        b0, b1_ = G2.indptr[i], G2.indptr[i + 1]
        same[i] = np.array_equal(G1.indices[a0:a1], G2.indices[b0:b1_]) and np.array_equal(G1.data[a0:a1], G2.data[b0:b1_])
    far = um & (dm > R + Rext)
    mid = um & (dm > Rext) & (dm <= R + Rext)
    near = um & (dm <= Rext)
    print(f"rows with distance to moved set > R+Rext ({R + Rext:g}): {far.sum()}, bitwise identical: {(same & far).sum()}, changed: {(~same & far).sum()}")
    print(f"rows with Rext < distance <= R+Rext:                 {mid.sum()}, changed: {(~same & mid).sum()}")
    print(f"rows with distance <= Rext:                            {near.sum()}, changed: {(~same & near).sum()}")
    ch = um & ~same
    print(f"largest distance of a changed unmoved row: {dm[ch].max() if ch.any() else float('nan'):.3f} bohr (bound R+Rext = {R + Rext:g})")
    ok = (~same & far).sum() == 0
    print("RESULT:", "dependence radius R+Rext confirmed on this pair" if ok else "VIOLATION: a row beyond R+Rext changed")


if __name__ == "__main__":
    main()
