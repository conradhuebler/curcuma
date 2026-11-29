#!/usr/bin/env python3
"""PySCF same-grid references for the periodic native Kohn-Sham (QM_PERIODIC K1, docs/QM_PERIODIC_2026-11.md).

curcuma builds its own periodic grid (qmpbc::buildPeriodicGrid: home-atom grids, local fuzzy cells over the images);
CURCUMA_QM_PBC_GRID_DUMP=<file> writes its points and weights (Bohr). This script runs curcuma once per case to get
the grid, hands exactly those points and weights to pyscf.pbc.dft.RKS (Gamma point, GDF with curcuma's
def2-universal-JKFIT, exxdiv ewald for the hybrid) and writes the total energies to
test_cases/qm_periodic/reference_ks.json. xc strings as the molecular references (scripts/qm_lda/pbe/b3lyp_*):
lda = LDA_X,LDA_C_VWN (VWN5), pbe = GGA_X_PBE,GGA_C_PBE, b3lyp = HYB_GGA_XC_B3LYP5.

Run (ALWAYS with a hard memory cap; an uncapped run of this script filled 245 GB on Nov 28, 2026, see the doc):
  systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 -- \
      ~/.venvs/qmref/bin/python scripts/qm_periodic_ks_pyscf_reference.py --curcuma release/curcuma [--only case,...]
Claude Generated (Nov 2026).
"""
import argparse, json, os, resource, subprocess, sys, tempfile

import numpy as np
from pyscf import lib
from pyscf.pbc import gto as pgto, dft as pdft, scf as pscf
import pyscf.pbc.scf.hf as _pbc_hf

# PySCF's SCF._finalize calls makov_payne_correction for every charged cell: a printed analysis (not part of the
# energy) that evaluates the density on a uniform grid with the plane-wave cutoff of the all-electron basis. For the
# charged H3O+ cell (8 A, def2-SVP) that filled 245 GB and the kernel OOM killer took the whole session (Nov 28, 2026);
# at 6 A it still exceeded an 8 GB cap. Disabled here.
_pbc_hf.makov_payne_correction = lambda mf: 0.0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rimp2_reference import parse_turbomole, ROOT, QMDIR  # noqa: E402

OUT = os.path.join(ROOT, "test_cases/qm_periodic/reference_ks.json")
GEOM = os.path.join(ROOT, "test_cases/qm_periodic/reference.json")
AUX = parse_turbomole(os.path.join(QMDIR, "def2-universal-JKFIT.turbomole"))
XC = {"lda": "LDA_X,LDA_C_VWN", "pbe": "GGA_X_PBE,GGA_C_PBE", "b3lyp": "HYB_GGA_XC_B3LYP5",
      "tpss": "MGGA_X_TPSS,MGGA_C_TPSS", "scan": "MGGA_X_SCAN,MGGA_C_SCAN"}
# U1 (open shell) and charged-cell geometries (Angstrom), not in reference.json
EXTRA = {
    # NH2 (2B1, non-degenerate; OH 2Pi was tried first: PySCF's UHF drifts at |g| 1e-6 along the degenerate pi pair)
    "amidogen_c8": {"atoms": [["N", [0.0, 0.0, 0.0]], ["H", [0.8037, 0.6347, 0.0]], ["H", [-0.8037, 0.6347, 0.0]]],
                    "edges": [8.0, 8.0, 8.0]},
    "hydronium_c8": {"atoms": [["O", [0.0, 0.0, 0.1]], ["H", [0.0, 0.94, -0.18]], ["H", [0.814, -0.47, -0.18]],
                                ["H", [-0.814, -0.47, -0.18]]], "edges": [8.0, 8.0, 8.0]},
}
CASES = {  # name: (geometry, method, grid, unpaired electrons, charge)
    "water_c8_lda": ("water_c8", "lda", "sg1", 0, 0),
    "water_c8_pbe": ("water_c8", "pbe", "sg1", 0, 0),
    "water_c8_b3lyp": ("water_c8", "b3lyp", "sg1", 0, 0),
    "ammonia_ortho_pbe": ("ammonia_ortho", "pbe", "sg1", 0, 0),
    "water_dimer_ortho_b3lyp": ("water_dimer_ortho", "b3lyp", "sg1", 0, 0),
    "amidogen_c8_uhf": ("amidogen_c8", "hf", None, 1, 0),
    "amidogen_c8_upbe": ("amidogen_c8", "pbe", "sg1", 1, 0),
    "amidogen_c8_ub3lyp": ("amidogen_c8", "b3lyp", "sg1", 1, 0),
    "hydronium_c8_hf_charged": ("hydronium_c8", "hf", None, 0, 1),
    "water_c8_tpss": ("water_c8", "tpss", "sg1", 0, 0),          # M1: meta-GGAs
    "water_c8_scan": ("water_c8", "scan", "75x302", 0, 0),
    "ammonia_ortho_tpss": ("ammonia_ortho", "tpss", "sg1", 0, 0),
}


def grid_of(curcuma, geo, method, level, tmp, spin, charge):
    xyz = os.path.join(tmp, "g.xyz")
    with open(xyz, "w") as f:
        f.write("%d\nunitcell %.10f %.10f %.10f\n" % (len(geo["atoms"]), *geo["edges"]))
        for s, (x, y, z) in geo["atoms"]:
            f.write("%s %.10f %.10f %.10f\n" % (s, x, y, z))
    dump = os.path.join(tmp, "grid.txt")
    env = dict(os.environ, CURCUMA_QM_PBC_GRID_DUMP=dump)
    out = subprocess.run([curcuma, "-sp", xyz, "-method", method, "-qm.grid", level, "-no_bmt", "-threads", "8", "-spin", str(spin),
                          "-charge", str(charge), "-qm.pbc_charged", "background"],
                         capture_output=True, text=True, env=env, cwd=tmp)
    if out.returncode != 0:
        sys.exit("curcuma failed:\n" + out.stdout[-2000:] + out.stderr[-2000:])
    a = np.loadtxt(dump)
    return a[:, :3], a[:, 3]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curcuma", required=True)
    ap.add_argument("--only", default="", help="comma-separated case names; merged into the existing reference_ks.json")
    args = ap.parse_args()
    lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", "8")))
    geos = json.load(open(GEOM))
    ref = {"_comment": [__doc__.strip().splitlines()[0],
                        "PySCF %s pbc.dft.RKS, Gamma, GDF aux = curcuma def2-universal-JKFIT, exxdiv ewald, grid = curcuma's "
                        "periodic grid (dumped), cell.precision 1e-12, conv_tol 1e-12" % __import__("pyscf").__version__]}
    tmp = tempfile.mkdtemp(prefix="qm_pbc_ks_")
    only = [x for x in args.only.split(",") if x]
    if only and os.path.exists(OUT):
        old = json.load(open(OUT))
        for k, v in old.items():
            if k != "_comment":
                ref[k] = v
    for name, (gname, method, level, spin, charge) in CASES.items():
        if only and name not in only:
            continue
        geo = geos[gname] if gname in geos else EXTRA[gname]
        c = pgto.Cell()
        c.atom = [[s, x] for s, x in geo["atoms"]]
        c.basis = "def2-svp"
        c.a = np.diag(geo["edges"])
        c.precision = 1e-12
        c.spin = spin
        c.charge = charge
        c.verbose = 0
        c.build()
        aux = {s: AUX[s] for s in set(a[0] for a in geo["atoms"])}
        if method == "hf":
            mf = (pscf.UHF(c, exxdiv="ewald") if spin else pscf.RHF(c, exxdiv="ewald")).density_fit(auxbasis=aux)
            mf.conv_tol = 1e-12
            mf.max_cycle = 300
            e = mf.kernel()
            assert mf.converged
            ref[name] = {"geometry": gname, "atoms": geo["atoms"], "edges": geo["edges"], "method": method, "grid": None,
                         "spin": spin, "charge": charge, "energy": float(e),
                         "s2": float(mf.spin_square()[0]) if spin else 0.0}
            print("%-24s E = %.12f  (peak RSS %.1f GB)" % (name, e, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6), flush=True)
            continue
        coords, weights = grid_of(os.path.abspath(args.curcuma), geo, method, level, tmp, spin, charge)
        mf = (pdft.UKS if spin else pdft.RKS)(c, xc=XC[method], exxdiv="ewald").density_fit(auxbasis=aux)
        mf.grids = pdft.gen_grid.BeckeGrids(c)  # a container: coords set, so initialize_grids does not rebuild it
        mf.small_rho_cutoff = 0.0
        mf.grids.coords = coords
        mf.grids.weights = weights
        mf.grids.non0tab = None
        g = mf.grids  # PySCF resets / rebuilds the grid object during kernel(): keep these points and weights
        g.build = lambda *a, **k: g
        g.reset = lambda *a, **k: g
        mf.conv_tol = 1e-12
        mf.max_cycle = 300
        e = mf.kernel()
        assert mf.converged
        dm = mf.make_rdm1()
        n = float(np.dot(weights, mf._numint.get_rho(c, dm[0] + dm[1] if spin else dm, mf.grids)))
        ref[name] = {"geometry": gname, "atoms": geo["atoms"], "edges": geo["edges"], "method": method, "grid": level,
                     "spin": spin, "charge": charge, "energy": float(e), "npoints": int(len(weights)),
                     "sum_w": float(weights.sum()), "nelec_grid": n, "s2": float(mf.spin_square()[0]) if spin else 0.0}
        print("%-24s E = %.12f  points %d  N(grid) %.8f  (peak RSS %.1f GB)" % (name, e, len(weights), n,
              resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6), flush=True)
    with open(OUT, "w") as f:
        json.dump(ref, f, indent=1)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
