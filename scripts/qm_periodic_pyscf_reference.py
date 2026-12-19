#!/usr/bin/env python3
"""PySCF references for the periodic native HF (QM_PERIODIC P2, docs/QM_PERIODIC_2026-11.md).

Gamma-point RHF/def2-SVP with Gaussian density fitting (pyscf.pbc GDF, which since PySCF 2.1 is the range-separated
RSGDF builder) and exxdiv = 'ewald', the formulation curcuma implements (qm_periodic.cpp). The auxiliary basis is
curcuma's own file src/core/energy_calculators/qm_methods/def2-universal-JKFIT.turbomole (parsed with
scripts/rimp2_reference.py), so both programs fit with the same numbers; the orbital basis is PySCF's def2-svp
(curcuma's built-in def2-SVP gives the same molecular HF energy to 1e-8 Eh, test_cases/qm_ri). cell.precision 1e-12
(1e-8 changes these energies by <= 2e-10 Eh, P1). Writes test_cases/qm_periodic/reference.json.

Run: ~/.venvs/qmref/bin/python scripts/qm_periodic_pyscf_reference.py
Claude Generated (Nov 2026).
"""
import json, os, sys, time

import numpy as np
from pyscf import lib
from pyscf.pbc import gto as pgto, scf as pscf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rimp2_reference import parse_turbomole, ROOT, QMDIR  # noqa: E402

OUT = os.path.join(ROOT, "test_cases/qm_periodic/reference.json")
AUX = parse_turbomole(os.path.join(QMDIR, "def2-universal-JKFIT.turbomole"))

WATER = [("O", (0.0, 0.0, 0.0)), ("H", (0.757, 0.586, 0.0)), ("H", (-0.757, 0.586, 0.0))]
DIMER = WATER + [("O", (0.0, 2.9, 0.3)), ("H", (0.757, 3.486, 0.3)), ("H", (-0.757, 3.486, 0.3))]
# ammonia (registry small/ammonia.ideal-c3v.xyz is not used: own coordinates, given here and in the test)
NH3 = [("N", (0.0, 0.0, 0.1173)), ("H", (0.0, 0.9377, -0.2737)), ("H", (0.8121, -0.4689, -0.2737)),
       ("H", (-0.8121, -0.4689, -0.2737))]


def supercell(atoms, L, n):
    out = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for s, (x, y, z) in atoms:
                    out.append((s, (x + i * L[0], y + j * L[1], z + k * L[2])))
    return out


def run(atoms, edges, cart=False, exxdiv="ewald"):
    c = pgto.Cell()
    c.atom = [[s, xyz] for s, xyz in atoms]
    c.basis = "def2-svp"
    c.cart = cart
    c.a = np.diag(edges)
    c.precision = 1e-12
    c.verbose = 0
    c.build()
    aux = {s: AUX[s] for s in set(a[0] for a in atoms)}
    mf = pscf.RHF(c, exxdiv=exxdiv).density_fit(auxbasis=aux)
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
    t = time.time()
    e = mf.kernel()
    assert mf.converged
    return {"energy": float(e), "e_nuc": float(c.energy_nuc()), "nao": int(c.nao), "naux": int(mf.with_df.auxcell.nao),
            "seconds": round(time.time() - t, 1)}


def main():
    lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", "8")))
    cases = {
        "water_c6": (WATER, (6.0, 6.0, 6.0), False),
        "water_c8": (WATER, (8.0, 8.0, 8.0), False),
        "water_c12": (WATER, (12.0, 12.0, 12.0), False),
        "water_c8_cart": (WATER, (8.0, 8.0, 8.0), True),
        "water_dimer_ortho": (DIMER, (5.0, 5.5, 6.0), False),
        "ammonia_ortho": (NH3, (5.5, 6.0, 6.5), False),
        "water_c6_super2": (supercell(WATER, (6.0, 6.0, 6.0), 2), (12.0, 12.0, 12.0), False),
    }
    ref = {"_comment": [__doc__.strip().splitlines()[0],
                        "PySCF %s, Gamma point, RHF/def2-SVP, GDF aux = curcuma def2-universal-JKFIT.turbomole, "
                        "exxdiv ewald, cell.precision 1e-12, conv_tol 1e-12; geometries in Angstrom" % __import__("pyscf").__version__]}
    for name, (atoms, edges, cart) in cases.items():
        r = run(atoms, edges, cart)
        r["edges"] = list(edges)
        r["cartesian"] = cart
        r["atoms"] = [[s, list(xyz)] for s, xyz in atoms]
        ref[name] = r
        print(f"{name:20s} E = {r['energy']:.12f}  E_nuc = {r['e_nuc']:.12f}  nao {r['nao']}  ({r['seconds']} s)", flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(ref, f, indent=1)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
