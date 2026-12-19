#!/usr/bin/env python3
"""Claude Generated (Dec 2026): fit -gfnff.hb_scale_cross for one solute-solvent system against GFN2.

Takes frames of a GFN-FF MD trajectory of a solute (first N atoms) in a solvent droplet, selects the k solvent molecules
nearest to the solute and compares the interaction E(all) - E(solute) - E(solvent part) from native GFN2 with GFN-FF at
hb_scale_cross = 0 and 1. The cross H-bond energy is linear in the factor (its terms are multiplied, the EEQ charges do not
change), so E_FF(s) = E_FF(0) + s (E_FF(1) - E_FF(0)) and the least-squares factor is
    s* = sum_i d_i (g_i - a_i) / sum_i d_i^2,   a_i = E_FF(0), d_i = E_FF(1) - E_FF(0), g_i = E_GFN2,
clamped to >= 0. The residuals at s* are printed per sample. Method: docs/HYBRID_QM_FF.md (scoped H-bond factors).
Usage: fit_hb_interface_factor.py CURCUMA trj.xyz N_SOLUTE ATOMS_PER_SOLVENT FRAMES K [-- extra gfnff arguments]
  FRAMES and K are comma lists (frame indices of the trajectory, numbers of nearest solvent molecules), e.g. 3,9,20 and 20,40.
Needs no numpy. Cost: per frame and k three GFN2 and four GFN-FF single points (GFN2 on solute + k molecules).
"""
import math, os, subprocess, sys, tempfile

K = 627.5094740631
if len(sys.argv) < 7:
    sys.exit(__doc__)
B, trj, ns, na = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
frames = [int(x) for x in sys.argv[5].split(",")]; ks = [int(x) for x in sys.argv[6].split(",")]
extra = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []


def energy(atoms, args):
    with tempfile.TemporaryDirectory() as d:
        with open(d + "/s.xyz", "w") as f:
            f.write("%d\n\n" % len(atoms))
            for a in atoms:
                f.write("%s %.10f %.10f %.10f\n" % tuple(a))
        p = subprocess.run([B, "-sp", "s.xyz", "-threads", "6", "-no_bmt", "-verbosity", "1"] + args, cwd=d, capture_output=True, text=True)
        for l in p.stdout.split("\n"):
            if "Single Point Energy =" in l:
                return float(l.split("=")[1].split()[0])
    sys.exit("no energy: " + p.stdout[-300:] + p.stderr[-300:])


L = open(trj).read().split("\n"); n = int(L[0]); nf = len(L) // (n + 2)
region = ["-gfnff.pair_repulsion_region", "1-%d" % ns]
rows = []
for fi in frames:
    fi = min(fi, nf - 1)
    f = [[l.split()[0]] + [float(x) for x in l.split()[1:4]] for l in L[fi * (n + 2) + 2: fi * (n + 2) + 2 + n]]
    sol = f[:ns]; nm = (n - ns) // na
    mols = sorted([f[ns + na * m: ns + na * m + na] for m in range(nm)],
                  key=lambda m: min(math.dist(a[1:], b[1:]) for a in m for b in sol))
    for k in ks:
        solv = [a for m in mols[:k] for a in m]; allx = sol + solv
        g = (energy(allx, ["-method", "gfn2"]) - energy(sol, ["-method", "gfn2"]) - energy(solv, ["-method", "gfn2"])) * K
        eS = energy(sol, ["-method", "gfnff"] + extra); eV = energy(solv, ["-method", "gfnff"] + extra)
        ff = [(energy(allx, ["-method", "gfnff"] + region + extra + ["-gfnff.hb_scale_cross", str(s)]) - eS - eV) * K for s in (0.0, 1.0)]
        rows.append((fi, k, g, ff[0], ff[1] - ff[0]))
        print("frame %d k %d: GFN2 %.1f, GFN-FF cross factor 0: %.1f, 1: %.1f kcal/mol" % (fi, k, g, ff[0], ff[0] + rows[-1][4]), flush=True)
den = sum(d * d for *_, d in rows)
s = max(0.0, sum(d * (g - a) for _, _, g, a, d in rows) / den) if den > 0 else 1.0
rms = math.sqrt(sum((a + s * d - g) ** 2 for _, _, g, a, d in rows) / len(rows))
print("least-squares hb_scale_cross = %.3f, rms residual %.1f kcal/mol over %d samples (rms at 1.0: %.1f)" %
      (s, rms, len(rows), math.sqrt(sum((a + d - g) ** 2 for _, _, g, a, d in rows) / len(rows))))
for fi, k, g, a, d in rows:
    print("  frame %d k %d: residual %+.1f kcal/mol" % (fi, k, a + s * d - g))
