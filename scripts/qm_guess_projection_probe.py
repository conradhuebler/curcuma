#!/usr/bin/env python3
"""Probe of the idempotent projection of the atomic start density (Claude Generated, Nov 23 2026).

Usage: qm_guess_projection_probe.py structure.xyz      (needs PySCF and scipy; def2-SVP)

Prints the natural occupations at the n_occ cut, the Mulliken charges before and after the projection, and the
HOMO-LUMO gap of the first HF and B3LYP Fock matrix from both densities. PySCF's init_guess 'atom' stands in for
curcuma's -qm.scf_guess atom (not bitwise the same density). Evidence for docs/QM_B3LYP_RI_CONVERGENCE_2026-11.md.
"""
import sys
import numpy as np
from pyscf import gto, scf
from scipy.linalg import sqrtm, eigh

xyz = sys.argv[1]
mol = gto.M(atom=xyz, basis='def2-svp', verbose=0)
mf = scf.RHF(mol)
P = mf.get_init_guess(key='atom')
S = mol.intor('int1e_ovlp')
nocc = mol.nelectron // 2
Sh = np.real(sqrtm(S))
X = np.linalg.inv(Sh)
lam, V = eigh(Sh @ P @ Sh)
lam = lam[::-1]; V = V[:, ::-1]
C = X @ V[:, :nocc]
Pi = 2 * C @ C.T
print('n_occ', nocc, 'lowest kept', lam[nocc - 1], 'highest dropped', lam[nocc])
print('occupations around the cut:', np.round(lam[nocc - 6:nocc + 6], 4))
hist = np.histogram(lam, bins=[-0.1, 0.05, 0.5, 0.9, 1.1, 1.5, 1.9, 2.1])
print('occupation histogram', list(zip(np.round(hist[1][:-1], 2), hist[0])))
def mull(D):
    pop = np.einsum('ij,ji->i', D, S)
    q = np.array(mol.atom_charges(), dtype=float)
    for i, (sh0, sh1, a0, a1) in enumerate(mol.aoslice_by_atom()):
        q[i] -= pop[a0:a1].sum()
    return q
q0, q1 = mull(P), mull(Pi)
sym = [mol.atom_symbol(i) for i in range(mol.natm)]
for el in sorted(set(sym)):
    idx = [i for i, s in enumerate(sym) if s == el]
    print(f'{el}: n={len(idx)}  q(atom guess) mean {q0[idx].mean():+.3f}   q(projected) mean {q1[idx].mean():+.3f} '
          f'min {q1[idx].min():+.3f} max {q1[idx].max():+.3f}')
print('||P_proj - P_atom||_F', np.linalg.norm(Pi - P))

# first-iteration Fock matrices: HOMO-LUMO gap and the occupied-space overlap of the first step
from pyscf import dft
def first_step(label, mf, D):
    F = mf.get_fock(dm=D)
    e, Cn = eigh(F, S)
    Dn = 2 * Cn[:, :nocc] @ Cn[:, :nocc].T
    print(f'{label}: gap of F[P0] {e[nocc]-e[nocc-1]:+.4f} Eh (HOMO {e[nocc-1]:+.4f}, LUMO {e[nocc]:+.4f}), '
          f'||P1 - P0||_F {np.linalg.norm(Dn - D):.3f}, E[P0] {mf.energy_tot(dm=D):.6f}')
ks = dft.RKS(mol); ks.xc = 'b3lyp5'; ks.grids.level = 1
hf = scf.RHF(mol)
for nm, D in (('atom guess', P), ('projected', Pi)):
    first_step('HF    ' + nm, hf, D)
    first_step('B3LYP ' + nm, ks, D)
