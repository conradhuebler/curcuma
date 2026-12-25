#!/usr/bin/env python3
"""Claude Generated (Dec 25, 2026, H1): FD gate of the fully assembled revgfnff react surface at a stretched C-N bond.

Defect (H1, docs/REV_GFNFF_H1_REACT_GRADIENT_2026-12-25.md): the Phase-2 EEQ inputs of a react slot/corner and of every
frag-ensemble variant (GFNFF::captureCornerEEQ) took the FINAL hybridisation (after the GEODEP sp2 -> sp3 promotion) and no
pre-Hueckel pi list, while the workspace's Coulomb energy uses topo.dgam built from the set-up inputs (hybridisation before
the promotion). The charges then minimised another functional and the Hellmann-Feynman gradient missed dE/dq dq/dx: on
CH3NH- + 25 H2O with r(N-C) = 2.0 A (the pyramidal CH3 of the broken corner is sp2 before, sp3 after GEODEP) the error was
9.7e-5 Eh/A (react) and 6.0e-4 Eh/A (react + frag ensemble); after the fix 2.7e-8.
Check: methylamide-water25 from the structure library, methyl group moved to r(N-C) = 2.0 A, charge -1; for the arms react
and react + react_frag_charge_ensemble: analytic gradient (-sp -dump_gradient, Eh/A) against central differences
(h = 1e-4 A, one -sp -batch run of the displaced frames) on the 6 coordinates of N1 and C2; limit 1e-6 Eh/A.
AI-generated, machine-tested; human production testing pending.  Usage: check_gfnff_react_slot_eeq_fd.py CURCUMA_BINARY
"""
import json, math, os, shutil, subprocess, sys, tempfile

curcuma = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
STRUCT = os.path.join(HERE, "..", "structures", "clusters", "methylamide-water25.xyz")
MOVE = [1, 3, 4, 5]  # 0-based: C2 and the methyl hydrogens H4, H5, H6 (as test_cases/revgfnff_q14/q14_scan.py)
R, H, LIMIT = 2.0, 1e-4, 1e-6
REACT = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.disp_c6_fused", "false",
         "-gfnff.cache_topology", "false"]
ARMS = {"react": REACT, "react+ensemble": REACT + ["-gfnff.react_frag_charge_ensemble", "true"]}
BASE = ["-charge", "-1", "-no_bmt", "-threads", "1", "-verbosity", "0"]

L = open(STRUCT).read().splitlines()
n = int(L[0].split()[0])
sym = [l.split()[0] for l in L[2:2 + n]]
X = [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]
u = [X[1][k] - X[0][k] for k in range(3)]
r0 = math.sqrt(sum(v * v for v in u))
u = [v / r0 for v in u]
for a in MOVE:
    X[a] = [X[a][k] + (R - r0) * u[k] for k in range(3)]


def frames(path, Ys):
    with open(path, "w") as f:
        for Y in Ys:
            f.write(f"{n}\n\n" + "".join(f"{s} {p[0]:.12f} {p[1]:.12f} {p[2]:.12f}\n" for s, p in zip(sym, Y)))


failed = 0
W = tempfile.mkdtemp(prefix="curcuma_react_slot_eeq_fd_")
try:
    for name, args in ARMS.items():
        d = os.path.join(W, name.replace("+", "_"))
        os.makedirs(d)
        frames(os.path.join(d, "c.xyz"), [X])
        subprocess.run([curcuma, "-sp", "c.xyz", *args, *BASE, "-dump_gradient", "g.txt"], cwd=d, capture_output=True)
        if not os.path.exists(os.path.join(d, "g.txt")):
            print(f"  FAIL  {name}: no gradient dump"); failed += 1; continue
        vals = [float(x) for l in open(os.path.join(d, "g.txt")) if not l.startswith("#") for x in l.split()]
        G = [vals[3 * i:3 * i + 3] for i in range(n)]
        coords = [(a, c) for a in (0, 1) for c in range(3)]
        Ys = []
        for a, c in coords:
            for s in (1, -1):
                Y = [p[:] for p in X]; Y[a][c] += s * H; Ys.append(Y)
        frames(os.path.join(d, "fd.xyz"), Ys)
        subprocess.run([curcuma, "-sp", "fd.xyz", *args, *BASE, "-batch", "true", "-batch_out", "fd.jsonl"], cwd=d,
                       capture_output=True)
        E = {}
        if os.path.exists(os.path.join(d, "fd.jsonl")):
            for line in open(os.path.join(d, "fd.jsonl")):
                rec = json.loads(line); E[rec["frame"]] = rec["energy_eh"]
        if len(E) != 2 * len(coords):
            print(f"  FAIL  {name}: {len(E)} of {2 * len(coords)} displaced energies"); failed += 1; continue
        dev = max(abs((E[2 * k] - E[2 * k + 1]) / (2 * H) - G[a][c]) for k, (a, c) in enumerate(coords))
        ok = dev <= LIMIT
        print(("  PASS  " if ok else "  FAIL  ") + f"{name}: max |analytic - FD| = {dev:.2e} Eh/A (limit {LIMIT:.0e})")
        failed += 0 if ok else 1
finally:
    shutil.rmtree(W, ignore_errors=True)
sys.exit(1 if failed else 0)
