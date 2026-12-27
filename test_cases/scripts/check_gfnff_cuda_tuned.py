#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 25, 2026, docs/GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md, section "Tests")
"""GFN-FF on CUDA: ctests of the -gfnff.dev_cuda_* switches taken from the SYCL kernels.

The switches are read once per process (static), so every variant is a separate curcuma run of the same binary.

Modes:
  ab_small   bitwise A/B, water clusters of 31, 33 and 65 atoms (sizes not divisible by 32), no cell
  ab_large   bitwise A/B, peo201-water500 (2910 atoms, no cell; also under the matrix-free EEQ opt-in), a water box of
             3000 atoms in an orthorhombic cell and 1536 atoms in a skewed cell
  sphere     negative control of the sphere bound (-gfnff.dev_cuda_sphere_margin) on peo201-water500: -20000 must lose
             pairs (list count, hash and gradient change); 1 and -100 must give the default lists and bits, and so must
             -20000 together with dev_cuda_row_lists 0 (the former kernels have no sphere test); w65 for information
  cpu        the rounding-changing opt-ins against the CPU on peo201-water500: dev_cuda_coulomb_xe 1 (-sp energy 1e-10 Eh,
             gradient 1e-12 Eh/A) and, in 10 NVE steps step by step, the default, coulomb_xe and the matrix-free EEQ
             (dev_cuda_eeq_free_rel 1 and 0; energy 1e-10 Eh, charges 1e-10 e, matrix-free 1e-9 e)
  fd         finite-difference gate of the assembled CUDA gradient with dev_cuda_coulomb_xe 1 on peo201-water500 (far
             pairs): 12 components, h = 1e-4 A, against the analytic gradient and the residuals of the default kernels

A/B means: the default (all switches on) against each switch off (dev_cuda_row_lists 0, dev_cuda_soa_forces 0,
dev_cuda_hb_shared 0, dev_cuda_eeq_loads 0, dev_hb_alpha_device 0). Compared bit for bit: the -sp gradient and energy (-dump_gradient, 17 digits),
the list hashes (-gfnff.dev_listhash 1, stderr lines LISTHASH), and for 12 MD steps md.csv (without the wall-clock column)
and .diag.jsonl (energy terms, charges, gradient norms each step), which covers the device EEQ after each move.
Structures are generated here (water lattices with a fixed random jitter) or read from test_cases/structures.
Exit 0 = pass, 1 = fail, 77 = skipped (no CUDA plugin or no device).
Usage: check_gfnff_cuda_tuned.py <curcuma-binary> <structures-dir> <mode> [--keep]  (--keep leaves the run directories)
"""
import glob
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

WATER = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
NH3 = [("N", 0.0, 0.0, 0.0), ("H", 1.012, 0.0, 0.0), ("H", -0.337, 0.954, 0.0), ("H", -0.337, -0.477, 0.826)]
CH4 = [("C", 0.0, 0.0, 0.0), ("H", 0.629, 0.629, 0.629), ("H", -0.629, -0.629, 0.629), ("H", -0.629, 0.629, -0.629),
       ("H", 0.629, -0.629, -0.629)]
OFF = {"row_lists": ["-gfnff.dev_cuda_row_lists", "0"], "soa_forces": ["-gfnff.dev_cuda_soa_forces", "0"],
       "hb_shared": ["-gfnff.dev_cuda_hb_shared", "0"], "eeq_loads": ["-gfnff.dev_cuda_eeq_loads", "0"],
       "hb_alpha": ["-gfnff.dev_hb_alpha_device", "0"]}
MATRIX_FREE = ["-gfnff.cuda_eeq_fp32", "true", "-gfnff.dev_eeq_gpu_free", "1", "-gfnff.dev_eeq_f32_acc", "1"]


class Skip(Exception):
    pass


def rotate(mol, rng):
    """Random rotation (unit quaternion) of a rigid unit."""
    q = [rng.gauss(0, 1) for _ in range(4)]
    n = math.sqrt(sum(v * v for v in q))
    w, x, y, z = (v / n for v in q)
    R = [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
         [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
         [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]
    return [(e, *(sum(R[r][c] * v[c] for c in range(3)) for r in range(3))) for e, *v in mol]


def lattice(a, b, c, al, be, ga):
    """Lattice vectors as rows (a along x, b in the xy plane), the convention of PBCUtils::buildLatticeVectors."""
    ca, cb, cg = (0.0 if t == 90.0 else math.cos(math.radians(t)) for t in (al, be, ga))
    sg = 1.0 if ga == 90.0 else math.sin(math.radians(ga))
    cy = (ca - cb * cg) / sg
    return [(a, 0.0, 0.0), (b * cg, b * sg, 0.0), (c * cb, c * cy, c * math.sqrt(max(0.0, 1 - cb * cb - cy * cy)))]


def grid_units(units, n, spacing, seed, cell=None, jitter=0.25):
    """Rigid units on an n x n x n grid of fractional points (cell given) or a cubic grid (spacing), randomly rotated
    and shifted by up to jitter Angstrom; units[k] is placed at grid point k, the rest of the grid stays empty."""
    rng = random.Random(seed)
    atoms = []
    pts = [(i, j, k) for i in range(n) for j in range(n) for k in range(n)]
    for unit, (i, j, k) in zip(units, pts):
        if cell:
            f = ((i + 0.5) / n, (j + 0.5) / n, (k + 0.5) / n)
            o = [sum(f[r] * cell[r][c] for r in range(3)) for c in range(3)]
        else:
            o = [spacing * i, spacing * j, spacing * k]
        o = [v + rng.uniform(-jitter, jitter) for v in o]
        atoms += [(e, x + o[0], y + o[1], z + o[2]) for e, x, y, z in rotate(unit, rng)]
    return atoms


def write_xyz(path, atoms, comment=""):
    with open(path, "w") as f:
        f.write(f"{len(atoms)}\n{comment}\n" + "".join(f"{e} {x:.6f} {y:.6f} {z:.6f}\n" for e, x, y, z in atoms))


def make_systems(tmp, sdir, names):
    """name -> (xyz path, cell flag). Every structure is generated with a fixed seed, peo201-water500 comes from the
    structure library."""
    out = {}
    for name in names:
        p = os.path.join(tmp, name + ".xyz")
        if name == "w31":    # 9 waters + NH3
            write_xyz(p, grid_units([WATER] * 9 + [NH3], 3, 3.0, 31))
        elif name == "w33":  # 11 waters
            write_xyz(p, grid_units([WATER] * 11, 3, 3.0, 33))
        elif name == "w65":  # 20 waters + CH4
            write_xyz(p, grid_units([WATER] * 20 + [CH4], 3, 3.0, 65))
        elif name == "peo2910":
            shutil.copy(os.path.join(sdir, "bulk", "peo201-water500.xyz"), p)
        elif name == "box3000":  # 1000 waters, cubic cell 31.04 A (1 g/cm3)
            a = 31.04
            write_xyz(p, grid_units([WATER] * 1000, 10, 0, 3000, cell=lattice(a, a, a, 90, 90, 90)),
                      f"unitcell {a} {a} {a}")
        elif name == "skew1536":  # 512 waters in a skewed cell (alpha 75, beta 100, gamma 110), about 1 g/cm3
            ang = (75.0, 100.0, 110.0)
            L = lattice(1, 1, 1, *ang)
            vol1 = abs(L[0][0] * (L[1][1] * L[2][2] - L[1][2] * L[2][1]))
            a = round((512 * 29.9 / vol1) ** (1 / 3), 4)
            write_xyz(p, grid_units([WATER] * 512, 8, 0, 1536, cell=lattice(a, a, a, *ang)),
                      f"unitcell {a} {a} {a} {ang[0]} {ang[1]} {ang[2]}")
        else:
            raise ValueError(name)
        out[name] = p
    return out


def common(gpu):
    c = ["-method", "gfnff", "-no_bmt", "-threads", "4", "-gfnff.cache_topology", "false"]
    if gpu:
        c += ["-gpu", "cuda", "-gpu_strict", "true"]
    return c


def periodic(path):
    with open(path) as f:
        f.readline()
        return "unitcell" in f.readline()


def run(binary, args, wd, timeout=1500):
    os.makedirs(wd, exist_ok=True)
    r = subprocess.run([binary] + args, cwd=wd, capture_output=True, text=True, errors="replace", timeout=timeout)
    if r.returncode != 0:
        out = r.stdout + r.stderr
        m = re.search(r"[^\n]*(no CUDA-capable device|no CUDA device|cudaErrorNoDevice|GPU plugin not present)[^\n]*", out, re.I)
        if m:
            raise Skip(m.group(0).strip())
        raise RuntimeError(f"curcuma {' '.join(args)} failed in {wd}:\n{out[-2000:]}")
    return r.stdout, r.stderr


def run_sp(binary, xyz, wd, extra, gpu=True):
    """-sp with gradient dump and list hashes; returns (energy line + gradient text, LISTHASH lines, gradient rows)."""
    os.makedirs(wd, exist_ok=True)
    shutil.copy(xyz, os.path.join(wd, "sys.xyz"))
    args = ["-sp", "sys.xyz"] + common(gpu) + ["-dump_gradient", "grad.txt", "-dump_atomic_charges", "q.txt",
                                               "-gfnff.dev_listhash", "1"] + extra
    if gpu and periodic(xyz):
        args += ["-gfnff.gpu_periodic", "true"]
    _, err = run(binary, args, wd)
    grad = open(os.path.join(wd, "grad.txt")).read()
    q = open(os.path.join(wd, "q.txt")).read() if os.path.exists(os.path.join(wd, "q.txt")) else ""
    return grad, q, sorted(l.strip() for l in err.splitlines() if l.startswith("LISTHASH"))


def run_md(binary, xyz, wd, extra, steps=12, gpu=True):
    """steps NVE steps of 0.5 fs from seeded velocities, diagnostics every step; the H-bond search runs every step
    (hb_update_force_every 1), so the device list kernels run during the MD, not only at the set-up."""
    os.makedirs(wd, exist_ok=True)
    shutil.copy(xyz, os.path.join(wd, "sys.xyz"))
    args = ["-md", "sys.xyz"] + common(gpu) + [
        "-md.max_time", str(0.5 * steps), "-md.time_step", "0.5", "-md.seed", "7", "-md.temperature", "300",
        "-md.thermostat", "none", "-md.print_frequency", "1", "-md.dump_frequency", "1", "-md.md_diagnostics", "true",
        "-gfnff.hb_update_force_every", "1", "-gfnff.dev_listhash", "1"] + extra
    if gpu and periodic(xyz):
        args += ["-gfnff.gpu_periodic", "true"]
    _, err = run(binary, args, wd)
    csvf = glob.glob(os.path.join(wd, "**", "*.md.csv"), recursive=True)
    diag = glob.glob(os.path.join(wd, "**", "*.diag.jsonl"), recursive=True)
    if not csvf or not diag:
        raise RuntimeError(f"no md.csv or diag.jsonl in {wd}")
    rows = open(csvf[0], encoding="utf-8-sig").read().splitlines()
    head = rows[0].split(";")
    drop = [i for i, h in enumerate(head) if h in ("remaining", "dt")]   # wall-clock columns
    csv_txt = "\n".join(";".join(v for i, v in enumerate(r.split(";")) if i not in drop) for r in rows)
    recs = [json.loads(l) for l in open(diag[0]) if l.strip()]
    for r in recs:
        r.pop("timing_ms", None)
    return csv_txt, recs, sorted(l.strip() for l in err.splitlines() if l.startswith("LISTHASH"))


def hb_alpha_route(binary, xyz, wd, extra):
    """The step phases named by dev_stepphase after an H-bond refresh: which route built the (H, B) list."""
    os.makedirs(wd, exist_ok=True)
    shutil.copy(xyz, os.path.join(wd, "sys.xyz"))
    _, err = run(binary, ["-md", "sys.xyz"] + common(True) + ["-md.max_time", "2", "-md.time_step", "0.5", "-md.seed", "7",
                 "-gfnff.hb_update_force_every", "1", "-gfnff.dev_stepphase", "1"] + extra, wd)
    return {w for w in ("updateHBAlphaOnDevice", "rebuildBondHBData") if f"HBXBSUB {w} " in err}


def first_diff(a, b):
    la, lb = a.splitlines(), b.splitlines()
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1}: '{x[:120]}' vs '{y[:120]}'"
    return f"lengths {len(la)} vs {len(lb)}"


def grad_rows(txt):
    e = float(re.search(r"energy (-?\d+\.\d+)", txt).group(1))
    g = [[float(v) for v in l.split()] for l in txt.splitlines() if l and not l.startswith("#")]
    return e, g


def mode_ab(binary, sdir, tmp, names, md_extra_sets):
    """md_extra_sets: name -> list of (tag, extra args common to A and B)."""
    systems = make_systems(tmp, sdir, names)
    ok = True
    for name in names:
        xyz = systems[name]
        for tag, base in md_extra_sets.get(name, [("", [])]):
            label = name + tag
            t0 = time.time()
            ga, qa, ha = run_sp(binary, xyz, os.path.join(tmp, label, "sp_on"), base)
            ca, da, hma = run_md(binary, xyz, os.path.join(tmp, label, "md_on"), base)
            print(f"{label}: default, {len(ha)} list hashes in -sp, {len(hma)} in MD, {len(da)} diag records "
                  f"({time.time() - t0:.1f} s)")
            for sw, args in OFF.items():
                if tag and sw not in ("eeq_loads",):   # the opt-in sets only need the switch that acts there
                    continue
                gb, qb, hb = run_sp(binary, xyz, os.path.join(tmp, label, "sp_" + sw), base + args)
                cb, db, hmb = run_md(binary, xyz, os.path.join(tmp, label, "md_" + sw), base + args)
                checks = [("gradient+energy", ga == gb, lambda: first_diff(ga, gb)),
                          ("charges", qa == qb, lambda: first_diff(qa, qb)),
                          ("list hashes sp", ha == hb, lambda: f"{ha} vs {hb}"),
                          ("md.csv", ca == cb, lambda: first_diff(ca, cb)),
                          ("diag.jsonl", da == db, lambda: "first differing step " + str(next(
                              (i for i, (x, y) in enumerate(zip(da, db)) if x != y), min(len(da), len(db))))),
                          ("list hashes md", hma == hmb, lambda: f"{len(hma)} vs {len(hmb)} lines")]
                if sw == "hb_alpha" and not periodic(xyz):   # equal bits do not show that the device kernels ran
                    ron = hb_alpha_route(binary, xyz, os.path.join(tmp, label, "route_on"), base)
                    roff = hb_alpha_route(binary, xyz, os.path.join(tmp, label, "route_off"), base + args)
                    checks.append(("(H, B) list route", ron == {"updateHBAlphaOnDevice"} and roff == {"rebuildBondHBData"},
                                   lambda: f"default {ron}, off {roff}"))
                bad = [(n, why()) for n, flag, why in checks if not flag]
                ok = ok and not bad
                print(f"  {sw} 0 vs default: " + ("bitwise equal" if not bad else "DIFFERENT " + "; ".join(
                    f"{n}: {w}" for n, w in bad)))
    return ok


def list_counts(hashes):
    """'LISTHASH d4pairs 3038582 abcd' -> {'d4pairs': (3038582, 'abcd')}; the first of each kind (the set-up lists)."""
    out = {}
    for l in hashes:
        p = l.split()
        if len(p) >= 4 and p[1] not in out:
            out[p[1]] = (int(p[2]), p[3])
    return out


def mode_sphere(binary, sdir, tmp):
    systems = make_systems(tmp, sdir, ["peo2910", "w65"])
    ok = True
    for name in ("peo2910", "w65"):
        xyz = systems[name]
        g0, q0, h0 = run_sp(binary, xyz, os.path.join(tmp, name, "default"), [])
        c0 = list_counts(h0)
        print(f"{name}: default lists " + ", ".join(f"{k} {v[0]}" for k, v in sorted(c0.items())))
        for m in ("1", "-100"):
            g, q, h = run_sp(binary, xyz, os.path.join(tmp, name, "m" + m), ["-gfnff.dev_cuda_sphere_margin", m])
            same = g == g0 and h == h0
            ok = ok and same
            print(f"  margin {m}: " + ("lists, gradient and energy bitwise equal to the default" if same else
                                       "DIFFERENT from the default: " + first_diff(g0, g)))
        g, q, h = run_sp(binary, xyz, os.path.join(tmp, name, "m-20000"), ["-gfnff.dev_cuda_sphere_margin", "-20000"])
        c = list_counts(h)
        lost = {k: (c0[k][0], c[k][0]) for k in c0 if k in c and c[k][0] < c0[k][0]}
        changed = [k for k in c0 if k in c and c[k][1] != c0[k][1]]
        e0, e = grad_rows(g0)[0], grad_rows(g)[0]
        print(f"  margin -20000: " + ", ".join(f"{k} {a} -> {b} pairs" for k, (a, b) in sorted(lost.items())) +
              f"; hashes changed: {', '.join(sorted(changed)) or 'none'}; dE = {e - e0:.3e} Eh")
        if name == "peo2910":   # the radius falls below the pair cutoff here (docs); the small cluster may not lose pairs
            hit = bool(lost) and bool(changed) and g != g0
            ok = ok and hit
            print("  negative control " + ("caught the loss (hash, count and gradient changed)" if hit else
                                           "FAILED: no pairs lost, the control tests nothing"))
            # the margin acts only through the row kernels: with them off the lists stay those of the default
            g, q, h = run_sp(binary, xyz, os.path.join(tmp, name, "m-20000_rows0"),
                             ["-gfnff.dev_cuda_sphere_margin", "-20000", "-gfnff.dev_cuda_row_lists", "0"])
            same = g == g0 and h == h0
            ok = ok and same
            print("  margin -20000 with dev_cuda_row_lists 0: " + ("bitwise equal to the default (the former kernels "
                  "ignore the margin)" if same else "DIFFERENT from the default: " + first_diff(g0, g)))
    return ok


def mode_cpu(binary, sdir, tmp):
    systems = make_systems(tmp, sdir, ["peo2910"])
    xyz = systems["peo2910"]
    ok = True
    # (1) -sp: the set-up charges come from the CPU EEQ, so this isolates the Coulomb tiles
    gc, _, _ = run_sp(binary, xyz, os.path.join(tmp, "sp_cpu"), [], gpu=False)
    ec, grc = grad_rows(gc)
    for tag, extra, lim_e, lim_g in (("CUDA default", [], 1e-10, 1e-12),
                                     ("coulomb_xe 1", ["-gfnff.dev_cuda_coulomb_xe", "1"], 1e-10, 1e-12)):
        g, _, _ = run_sp(binary, xyz, os.path.join(tmp, "sp_" + tag.replace(" ", "_")), extra)
        e, gr = grad_rows(g)
        dg = max(abs(a - b) for ra, rb in zip(gr, grc) for a, b in zip(ra, rb))
        flag = abs(e - ec) <= lim_e and dg <= lim_g
        ok = ok and flag
        print(f"-sp {tag} vs CPU: |dE| = {abs(e - ec):.2e} Eh (limit {lim_e}), max |dg| = {dg:.2e} Eh/A (limit {lim_g}) "
              + ("ok" if flag else "FAIL"))
    # (2) 10 NVE steps: the device EEQ runs after each move; energy and charges step by step against the CPU
    _, dc, _ = run_md(binary, xyz, os.path.join(tmp, "md_cpu"), [], steps=10, gpu=False)
    for tag, extra, lim_e, lim_q in (
            ("CUDA default", [], 1e-10, 1e-10),
            ("coulomb_xe 1", ["-gfnff.dev_cuda_coulomb_xe", "1"], 1e-10, 1e-10),
            ("matrix-free, free_rel 1", MATRIX_FREE, 1e-10, 1e-9),
            ("matrix-free, free_rel 0", MATRIX_FREE + ["-gfnff.dev_cuda_eeq_free_rel", "0"], 1e-10, 1e-9),
            ("matrix-free + coulomb_xe", MATRIX_FREE + ["-gfnff.dev_cuda_coulomb_xe", "1"], 1e-10, 1e-9)):
        _, dg, _ = run_md(binary, xyz, os.path.join(tmp, "md_" + re.sub(r"\W+", "_", tag)), extra, steps=10)
        de, dq = diag_diff(dc, dg)
        flag = de <= lim_e and dq <= lim_q
        ok = ok and flag
        print(f"10 NVE steps {tag} vs CPU: max |dE| = {de:.2e} Eh (limit {lim_e}), max |dq| = {dq:.2e} e (limit {lim_q}) "
              + ("ok" if flag else "FAIL"))
    return ok


def diag_diff(a, b):
    if len(a) != len(b):
        raise RuntimeError(f"diag records {len(a)} vs {len(b)}")
    de = dq = 0.0
    for x, y in zip(a, b):
        ex, ey = diag_energy(x), diag_energy(y)
        de = max(de, abs(ex - ey))
        qx, qy = diag_charges(x), diag_charges(y)
        if len(qx) != len(qy) or not qx:
            raise RuntimeError("no charges in the diagnostics")
        dq = max(dq, max(abs(u - v) for u, v in zip(qx, qy)))
    return de, dq


def diag_energy(r):
    """CPU records carry the terms, GPU records GPU_Total."""
    e = r.get("energy")
    if not isinstance(e, dict) or not e:
        raise RuntimeError(f"no energy block in diag record: {list(r)[:20]}")
    return float(e["GPU_Total"]) if "GPU_Total" in e else math.fsum(float(v) for v in e.values())


def diag_charges(r):
    for k in ("charges", "q", "eeq_charges"):
        if k in r:
            return [float(v) for v in r[k]]
    return []


FD_ATOMS = (0, 700, 1500, 2909)   # PEO chain start and middle, water, last atom of peo201-water500 (0-based)
FD_H = 1e-4                       # Angstrom
# Limits from the measurement of Dec 25, 2026 (docs/GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md, section "Tests"):
# FD_LIMIT_DIFF: the residual (FD - analytic) of dev_cuda_coulomb_xe 1 against that of the default kernels, per component
#   (measured <= 4e-9; the FD noise of a 367 Eh energy with 15 printed decimals at h = 1e-4 A is a few 1e-9).
# FD_LIMIT_ABS: absolute residual. Atom 2910 x and z give 1.39e-6 with the CPU (1.37e-6) and with CUDA alike: the
#   energy surface has a small step there (FD 1.12406e-2 at h = 1e-3, 1.12395e-2 at 1e-4, 1.12408e-2 at 1e-5 against the
#   analytic 1.12409e-2), a property of the method, not of a kernel; the other components are <= 8e-9.
FD_LIMIT_DIFF = 2e-8
FD_LIMIT_ABS = 2e-6


def read_atoms(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    return lines[1], [(l.split()[0], *map(float, l.split()[1:4])) for l in lines[2:2 + n]]


def fd_residuals(binary, xyz, wd, extra, gpu=True):
    """(FD - analytic) for the components FD_ATOMS x 3 of the assembled -sp gradient (energy from the dump header)."""
    comment, atoms = read_atoms(xyz)
    g0, _, _ = run_sp(binary, xyz, os.path.join(wd, "0"), extra, gpu=gpu)
    grad = grad_rows(g0)[1]
    res = []
    for a in FD_ATOMS:
        for c in range(3):
            e = []
            for sgn in (1, -1):
                moved = [list(x) for x in atoms]
                moved[a][1 + c] += sgn * FD_H
                p = os.path.join(wd, f"in_{a}_{c}_{sgn}.xyz")
                write_xyz(p, [tuple(x) for x in moved], comment)
                e.append(grad_rows(run_sp(binary, p, os.path.join(wd, f"{a}_{c}_{sgn}"), extra, gpu=gpu)[0])[0])
            res.append(((e[0] - e[1]) / (2 * FD_H) - grad[a][c], grad[a][c]))
    return res


def mode_fd(binary, sdir, tmp):
    """FD gate of the assembled CUDA gradient with dev_cuda_coulomb_xe 1 on peo201-water500 (2910 atoms without a cell,
    so the Coulomb tiles have far pairs): central differences of -sp energies, 12 components, h = 1e-4 A, compared with
    the analytic gradient and with the residuals of the default kernels (--cpu adds the CPU for information)."""
    xyz = make_systems(tmp, sdir, ["peo2910"])["peo2910"]
    xe = fd_residuals(binary, xyz, os.path.join(tmp, "xe"), ["-gfnff.dev_cuda_coulomb_xe", "1"])
    ref = fd_residuals(binary, xyz, os.path.join(tmp, "default"), [])
    cpu = fd_residuals(binary, xyz, os.path.join(tmp, "cpu"), [], gpu=False) if "--cpu" in sys.argv else None
    k = 0
    for a in FD_ATOMS:
        for c in range(3):
            extra = f" CPU {cpu[k][0]: .2e}" if cpu else ""
            print(f"  atom {a + 1} {'xyz'[c]}: analytic {xe[k][1]: .10e}  FD - analytic: coulomb_xe {xe[k][0]: .2e}, "
                  f"default {ref[k][0]: .2e}{extra}")
            k += 1
    worst_abs = max(abs(r) for r, _ in xe)
    worst_diff = max(abs(r - q) for (r, _), (q, _) in zip(xe, ref))
    ok_abs, ok_diff = worst_abs <= FD_LIMIT_ABS, worst_diff <= FD_LIMIT_DIFF
    print(f"FD gate coulomb_xe 1: max |FD - analytic| = {worst_abs:.2e} Eh/A (limit {FD_LIMIT_ABS:.0e}) "
          + ("ok" if ok_abs else "FAIL"))
    print(f"FD gate coulomb_xe 1 against the default kernels: max |residual difference| = {worst_diff:.2e} Eh/A "
          f"(limit {FD_LIMIT_DIFF:.0e}) " + ("ok" if ok_diff else "FAIL"))
    return ok_abs and ok_diff


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return 1
    binary, sdir, mode = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
    if not os.path.exists(os.path.join(os.path.dirname(binary), "libcurcuma_cuda.so")):
        print("SKIP: no CUDA plugin next to the binary")
        return 77
    tmp = tempfile.mkdtemp(prefix=f"gfnff_tuned_{mode}_")
    t0 = time.time()
    try:
        if mode == "ab_small":
            ok = mode_ab(binary, sdir, tmp, ["w31", "w33", "w65"], {})
        elif mode == "ab_large":
            ok = mode_ab(binary, sdir, tmp, ["peo2910", "box3000", "skew1536"],
                         {"peo2910": [("", []), ("+matrix-free", MATRIX_FREE)]})
        elif mode == "sphere":
            ok = mode_sphere(binary, sdir, tmp)
        elif mode == "cpu":
            ok = mode_cpu(binary, sdir, tmp)
        elif mode == "fd":
            ok = mode_fd(binary, sdir, tmp)
        else:
            print(__doc__)
            return 1
    except Skip as s:
        print("SKIP: no CUDA device\n" + str(s))
        return 77
    finally:
        if "--keep" not in sys.argv:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print("kept " + tmp)
    print(f"{'PASS' if ok else 'FAIL'} ({time.time() - t0:.1f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
