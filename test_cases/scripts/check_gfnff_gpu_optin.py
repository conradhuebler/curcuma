#!/usr/bin/env python3
# Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026)
"""GFN-FF CUDA multi-GPU opt-in kernels: gradient against the default kernels and against finite differences.

Single points with the FP32 tile split (cuda_eeq_fp32) over all devices, once as it is (reference) and once with every
opt-in kernel switched on (OPTIN). The opt-ins only change rounding and the distribution of the work, so energy and
assembled gradient must agree. A central difference of the opt-in energy along the largest gradient components is
compared with both gradients; the opt-in gradient may not be further from it than the reference.

Exit 0 = pass, 1 = fail, 77 = skipped (fewer than two CUDA devices or no CUDA plugin).

Usage: check_gfnff_gpu_optin.py <curcuma-binary> <xyz of a few thousand atoms>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

TOL_E = 1e-8      # Eh
TOL_G = 1e-7      # Eh/A, component
TOL_FD = 2e-6     # Eh/A, excess of the opt-in deviation from the FD value over the reference deviation
H = 0.002         # A
N_FD = 6

BASE = ["-gfnff.cuda_eeq_fp32", "true", "-gfnff.dev_eeq_gpu_free", "1", "-gfnff.dev_eeq_f32_acc", "1",
        "-gpu_split_devices", "all", "-gpu_split_min_atoms", "0"]
OPTIN = ["-gfnff.dev_cuda_coulomb_xe", "1", "-gfnff.dev_cuda_eeq_check_xe", "1", "-gfnff.dev_cuda_d4_xe", "7",
         "-gfnff.dev_cuda_hb_xe", "1", "-gfnff.dev_list_split", "1"]


def single_point(binary, lines, workdir, extra):
    """-> (energy [Eh], gradient [Eh/A]); a fresh directory per call (no topology cache)."""
    d = tempfile.mkdtemp(dir=workdir)
    with open(os.path.join(d, "s.xyz"), "w") as f:
        f.writelines(lines)
    r = subprocess.run([binary, "-sp", "s.xyz", "-method", "gfnff", "-gpu", "cuda", "-gpu_strict", "true", "-no_bmt",
                        "-verbosity", "1", "-gradient", "-dump_gradient", "g.txt"] + extra,
                       cwd=d, capture_output=True, text=True, timeout=600)
    path = os.path.join(d, "g.txt")
    if r.returncode != 0 or not os.path.exists(path):
        print(f"run failed ({' '.join(extra)}): rc={r.returncode}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
        sys.exit(1)
    energy, grad = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("# energy"):
                energy = float(re.search(r"-?\d+\.\d+", line).group())
            elif not line.startswith("#"):
                grad.extend(float(x) for x in line.split())
    shutil.rmtree(d, ignore_errors=True)
    return energy, grad


def displaced(lines, atom, comp, delta):
    out = list(lines)
    p = out[2 + atom].split()
    p[1 + comp] = f"{float(p[1 + comp]) + delta:.10f}"
    out[2 + atom] = " ".join(p) + "\n"
    return out


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 1
    binary, xyz = sys.argv[1], sys.argv[2]
    try:
        smi = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True, timeout=30).stdout
    except Exception:
        smi = ""
    if sum(1 for l in smi.splitlines() if l.startswith("GPU ")) < 2:
        print("SKIP: fewer than two CUDA devices")
        return 77
    if not os.path.exists(os.path.join(os.path.dirname(os.path.abspath(binary)), "libcurcuma_cuda.so")):
        print("SKIP: no CUDA plugin next to the binary")
        return 77
    with open(xyz) as f:
        lines = f.readlines()
    tmp = tempfile.mkdtemp(prefix="gfnff_optin_")
    try:
        e0, g0 = single_point(binary, lines, tmp, BASE)
        e1, g1 = single_point(binary, lines, tmp, BASE + OPTIN)
        dg = max(abs(a - b) for a, b in zip(g0, g1))
        print(f"opt-in against default: |dE| {abs(e1 - e0):.2e} Eh, max|dg| {dg:.2e} Eh/A")
        ok = abs(e1 - e0) <= TOL_E and dg <= TOL_G
        for i in sorted(range(len(g1)), key=lambda k: -abs(g1[k]))[:N_FD]:
            atom, comp = divmod(i, 3)
            ep, _ = single_point(binary, displaced(lines, atom, comp, H), tmp, BASE + OPTIN)
            em, _ = single_point(binary, displaced(lines, atom, comp, -H), tmp, BASE + OPTIN)
            fd = (ep - em) / (2 * H)
            d0, d1 = abs(g0[i] - fd), abs(g1[i] - fd)
            print(f"atom {atom} {'xyz'[comp]}: FD {fd:+.8f}  default off by {d0:.2e}, opt-in off by {d1:.2e}")
            ok = ok and d1 <= d0 + TOL_FD
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
