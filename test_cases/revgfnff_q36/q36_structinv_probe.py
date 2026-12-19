#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q36): cause of the two plain-gfnff structinv failures (rotate, fd).
# For each structure and arm: |dE| and max|g' - R g| over several rotations, CURINV role lines (CURCUMA_GFNFF_INVDBG),
# Richardson FD (struct_invariants.py procedure, first/middle/last atom), and a symmetry-broken control (+1e-6 A in z).
# Usage: q36_structinv_probe.py BINARY > log
import math, os, re, subprocess, sys, tempfile, shutil, json
B = sys.argv[1]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
STRUCTS = {"allyl": ("test_cases/structures/small/allyl-fragment.wcpt18-ts6h2o.xyz", 1),
           "formic": ("test_cases/structures/clusters/formic-acid-water.proton-transfer-ts.xyz", 0)}
ARMS = {"default": [], "sort_pprcht": ["-gfnff.inversion_sort_xtb", "false"], "orbit": ["-gfnff.inversion_role_rule", "orbit"]}
ROTS = [([1.0, 2.0, 3.0], 0.7), ([1, 0, 0], 0.3), ([0, 1, 0], 1.1), ([0, 0, 1], 2.0), ([1, -1, 0.5], 0.9),
        ([-2, 1, 1], 2.5), ([0.3, 0.3, 1], -1.4)]


def rot(axis, ang):
    n = math.sqrt(sum(a * a for a in axis)); x, y, z = [a / n for a in axis]
    c, s = math.cos(ang), math.sin(ang); C = 1 - c
    return [[c + x * x * C, x * y * C - z * s, x * z * C + y * s], [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
            [z * x * C - y * s, z * y * C + x * s, c + z * z * C]]


def ap(M, v): return [sum(M[i][j] * v[j] for j in range(3)) for i in range(3)]


def load(p):
    L = open(os.path.join(ROOT, p)).read().splitlines(); n = int(L[0])
    return [[l.split()[0]] + [float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]


def sp(atoms, spin, extra):
    d = tempfile.mkdtemp()
    with open(f"{d}/s.xyz", "w") as f:
        f.write(f"{len(atoms)}\n\n" + "".join(f"{a[0]} {a[1]:.15f} {a[2]:.15f} {a[3]:.15f}\n" for a in atoms))
    env = dict(os.environ, CURCUMA_GFNFF_INVDBG="1")
    r = subprocess.run([B, "-sp", "s.xyz", "-method", "gfnff", "-charge", "0", "-spin", str(spin), "-threads", "1", "-no_bmt",
                        "-verbosity", "0", "-dump_gradient", "g.txt", *extra], cwd=d, capture_output=True, text=True, env=env)
    inv = [l.split()[1:5] for l in (r.stdout + r.stderr).splitlines() if l.startswith("CURINV")]
    e, g = None, []
    if os.path.exists(f"{d}/g.txt"):
        for l in open(f"{d}/g.txt"):
            if l.startswith("# energy"): e = float(l.split()[2])
            elif not l.startswith("#") and l.strip(): g.append([float(x) for x in l.split()])
    shutil.rmtree(d, ignore_errors=True)
    return e, g, inv


def md(a, b): return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def fdtest(atoms, spin, extra, g0, h=0.005):
    n = len(atoms); worst = 0.0; per = {}
    for i in sorted({0, n // 2, n - 1}):
        for k in range(3):
            D = {}
            for st in (h, 2 * h):
                e = []
                for sg in (1, -1):
                    a2 = [list(a) for a in atoms]; a2[i][k + 1] += sg * st; e.append(sp(a2, spin, extra)[0])
                D[st] = (e[0] - e[1]) / (2 * st)
            dev = abs((4 * D[h] - D[2 * h]) / 3 - g0[i][k]); per[f"{i}{'xyz'[k]}"] = dev; worst = max(worst, dev)
    return worst, per


out = {}
for sname, (path, spin) in STRUCTS.items():
    atoms = load(path)
    for arm, extra in ARMS.items():
        e0, g0, inv0 = sp(atoms, spin, extra)
        rows = []
        for axis, ang in ROTS:
            M = rot(axis, ang)
            e, g, inv = sp([[a[0]] + ap(M, a[1:4]) for a in atoms], spin, extra)
            dg = [[x - y for x, y in zip(gr, ap(M, gg))] for gr, gg in zip(g, g0)]
            atoms_hit = [i + 1 for i, r in enumerate(dg) if max(abs(x) for x in r) > 1e-9]
            rows.append({"axis": axis, "ang": ang, "dE": abs(e - e0), "dg": md(g, [ap(M, x) for x in g0]),
                         "roles_changed": inv != inv0, "atoms_dg_gt_1e-9": atoms_hit})
        fdw, per = fdtest(atoms, spin, extra, g0)
        # symmetry-broken control: atom 3 (1-based) moved by +1e-6 A in z, then the same rotations
        br = [list(a) for a in atoms]; br[2][3] += 1e-6
        eb, gb, invb = sp(br, spin, extra)
        brk = []
        for axis, ang in ROTS:
            M = rot(axis, ang)
            e, g, inv = sp([[a[0]] + ap(M, a[1:4]) for a in br], spin, extra)
            brk.append(md(g, [ap(M, x) for x in gb]))
        out[f"{sname}/{arm}"] = {"E": e0, "inv": inv0, "rot": rows, "fd_worst": fdw, "fd_per": per,
                                 "broken_rot_dg_max": max(brk), "broken_inv": invb}
        print(f"{sname:7s} {arm:11s} E={e0:.12f} rot: max|dE| {max(r['dE'] for r in rows):.2e} "
              f"max|dg| {max(r['dg'] for r in rows):.2e} min|dg| {min(r['dg'] for r in rows):.2e} "
              f"roles changed {sum(r['roles_changed'] for r in rows)}/{len(rows)}; fd {fdw:.2e}; "
              f"broken-sym rot max|dg| {max(brk):.2e}", flush=True)
        for r in rows:
            print(f"    axis {r['axis']} ang {r['ang']}: |dE| {r['dE']:.2e} |dg| {r['dg']:.2e} roles_changed {r['roles_changed']} "
                  f"atoms {r['atoms_dg_gt_1e-9']}")
        print(f"    CURINV base {inv0}; fd per coordinate " + " ".join(f"{k}:{v:.1e}" for k, v in per.items()))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "q36_structinv_probe.json"), "w"), indent=1)
