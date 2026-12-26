#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 17, 2026, docs/GFNFF_PME.md section ROCm)
"""GFN-FF on ROCm or CUDA (second argument, default rocm): smooth PME (-gfnff.pme true) of the periodic hybrid against the CPU PME and the device direct Ewald sum.

Builds an orthorhombic water box of 8 x 9 x 10 molecules (2160 atoms, cell 24.8 x 27.9 x 31.0 A, unitcell in the XYZ
comment line) and runs -sp -dump_gradient four times with -gfnff.ewald_r_cut 18 (same alpha everywhere):
  A  ROCm, pme true, order 8, spacing 0.6 Bohr
  B  CPU,  pme true, order 8, spacing 0.6 Bohr
  C  ROCm, pme false (direct Ewald on the device)
  D  ROCm, pme true, defaults (order 6, spacing 1.0)
Checks (limits fixed from the first measurement on one RX 9060 XT with margin):
  1. A vs B (same mesh, different FFT and summation order): |dE| <= 1e-9 Eh, max |dG| <= 1e-9 Eh/A;
  2. A vs C (fine mesh against the direct sum): |dE| <= 1e-6 Eh, max |dG| <= 1e-7 Eh/A;
  3. D vs C (default mesh): |dE| <= 1e-4 Eh, max |dG| <= 1e-5 Eh/A;
  4. no ROCm run prints the "pme is not available" warning, all ROCm runs pass -gpu_strict (no CPU fallback).

Exit 0 = pass, 1 = fail, 77 = skipped (no plugin or no device of that backend).
Usage: check_gfnff_rocm_pme.py <curcuma-binary> [rocm|cuda]
The CUDA variant (Dec 19, 2026) uses the same limits; they were set from the ROCm measurement, see docs/GFNFF_PME.md.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

LIMITS = {"A-B": (1e-9, 1e-9), "A-C": (1e-6, 1e-7), "D-C": (1e-4, 1e-5)}


def write_box(path, nx=8, ny=9, nz=10, a=3.1):
    mol = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
    lines = []
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                for e, x, y, z in mol:
                    lines.append(f"{e} {x + a * ix:.4f} {y + a * iy:.4f} {z + a * iz:.4f}")
    with open(path, "w") as f:
        f.write(f"{len(lines)}\nunitcell {a * nx:.4f} {a * ny:.4f} {a * nz:.4f}\n" + "\n".join(lines) + "\n")


def run(binary, box, workdir, gpu, extra):
    os.makedirs(workdir, exist_ok=True)
    shutil.copy(box, os.path.join(workdir, "in.xyz"))
    cmd = [binary, "-sp", "in.xyz", "-method", "gfnff", "-gpu", gpu, "-gpu_strict", "true", "-no_bmt",
           "-dump_gradient", "g.txt", "-gfnff.cache_topology", "false", "-gfnff.gpu_periodic", "true",
           "-gfnff.ewald_r_cut", "18"] + extra
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, timeout=600)
    out = r.stdout + r.stderr
    if r.returncode != 0:
        return None, out
    with open(os.path.join(workdir, "g.txt")) as f:
        lines = f.read().splitlines()
    e = float(re.search(r"energy (\S+)", lines[1]).group(1))
    g = [float(x) for l in lines[2:] if l.strip() and not l.startswith("#") for x in l.split()]
    return (e, g), out


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    binary = sys.argv[1]
    be = sys.argv[2] if len(sys.argv) > 2 else "rocm"
    if be not in ("rocm", "cuda"):
        print("backend must be rocm or cuda")
        return 1
    plugin = os.path.join(os.path.dirname(os.path.abspath(binary)), f"libcurcuma_{be}.so")
    if not os.path.exists(plugin):
        print(f"SKIP: no {be} plugin next to the binary")
        return 77
    tmp = tempfile.mkdtemp(prefix="gfnff_rocm_pme_")
    try:
        box = os.path.join(tmp, "box.xyz")
        write_box(box)
        fine = ["-gfnff.pme", "true", "-gfnff.pme_order", "8", "-gfnff.pme_spacing", "0.6"]
        specs = {"A": (be, fine), "B": ("none", fine), "C": (be, ["-gfnff.pme", "false"]),
                 "D": (be, ["-gfnff.pme", "true"])}
        res = {}
        ok = True
        for key, (gpu, extra) in specs.items():
            r, out = run(binary, box, os.path.join(tmp, key), gpu, extra)
            if r is None:
                if key == "A" and ("no HIP device" in out or "No HIP" in out or "no CUDA device" in out.lower()):
                    print("SKIP: no device")
                    return 77
                print(f"FAIL: run {key} failed\n" + out[-1500:])
                return 1
            if gpu == be and "pme is not available" in out:
                print(f"FAIL: run {key} reports PME as not available on {be}")
                ok = False
            res[key] = r
        for pair, (lim_e, lim_g) in LIMITS.items():
            a, b = res[pair[0]], res[pair[2]]
            if len(a[1]) != len(b[1]):
                print(f"FAIL: {pair}: gradient sizes differ")
                ok = False
                continue
            de = abs(a[0] - b[0])
            dg = max(abs(x - y) for x, y in zip(a[1], b[1]))
            flag = de <= lim_e and dg <= lim_g
            ok = ok and flag
            print(f"{pair}: |dE| = {de:.2e} Eh (limit {lim_e}), max |dG| = {dg:.2e} Eh/A (limit {lim_g}) {'ok' if flag else 'FAIL'}")
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
