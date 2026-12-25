#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, docs/GFNFF_PME_ROCM_PORT.md)
"""GFN-FF on CUDA or ROCm: -gfnff.farfield_shortcut false reaches the device Coulomb and EEQ kernels.

Non-periodic water cluster of 8 x 8 x 8 molecules (1536 atoms, so many pairs beyond g r = 6). Two -sp runs on the device,
shortcut on (default) and off. Checks: the off run prints the far-field warning (the switch arrived), and both agree in
energy and gradient (erf is exactly 1 in FP64 where the shortcut applies): |dE| <= 1e-9 Eh, max |dG| <= 1e-9 Eh/A.
The periodic hybrid does not use these kernels (Coulomb by Ewald sum), so the cluster is non-periodic on purpose.
Exit 0 = pass, 1 = fail, 77 = skipped (no plugin or no device).
Usage: check_gfnff_gpu_farfield.py <curcuma-binary> [cuda|rocm|sycl]
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile


def write_cluster(path, n=8, a=3.1):
    mol = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
    lines = [f"{e} {x + a * i:.4f} {y + a * j:.4f} {z + a * k:.4f}"
             for i in range(n) for j in range(n) for k in range(n) for e, x, y, z in mol]
    with open(path, "w") as f:
        f.write(f"{len(lines)}\ncluster\n" + "\n".join(lines) + "\n")


def run(binary, box, wd, be, extra):
    os.makedirs(wd, exist_ok=True)
    shutil.copy(box, os.path.join(wd, "in.xyz"))
    cmd = [binary, "-sp", "in.xyz", "-method", "gfnff", "-gpu", be, "-gpu_strict", "true", "-no_bmt", "-verbosity", "1",
           "-gfnff.cache_topology", "false", "-dump_gradient", "g.txt"] + extra
    r = subprocess.run(cmd, cwd=wd, capture_output=True, text=True, errors="replace", timeout=900)
    out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    if r.returncode != 0:
        return None, out
    lines = open(os.path.join(wd, "g.txt")).read().splitlines()
    e = float(re.search(r"energy (\S+)", lines[1]).group(1))
    g = [float(x) for l in lines[2:] if l.strip() and not l.startswith("#") for x in l.split()]
    return (e, g), out


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    binary = os.path.abspath(sys.argv[1])
    be = sys.argv[2] if len(sys.argv) > 2 else "cuda"
    if be not in ("cuda", "rocm", "sycl") or not os.path.exists(os.path.join(os.path.dirname(binary), f"libcurcuma_{be}.so")):
        print("SKIP: no plugin of that backend next to the binary")
        return 77
    tmp = tempfile.mkdtemp(prefix="gfnff_farfield_")
    try:
        box = os.path.join(tmp, "c.xyz")
        write_cluster(box)
        on, o1 = run(binary, box, os.path.join(tmp, "on"), be, [])
        off, o2 = run(binary, box, os.path.join(tmp, "off"), be, ["-gfnff.farfield_shortcut", "false"])
        if on is None or off is None:
            out = o1 if on is None else o2
            if "no CUDA device" in out.lower() or "No HIP" in out:
                print("SKIP: no device")
                return 77
            print("FAIL: run failed\n" + out[-1500:])
            return 1
        ok = "far-field shortcut off" in o2 and "far-field shortcut off" not in o1
        print("switch reached the device (warning printed only with false):", "ok" if ok else "FAIL")
        de = abs(on[0] - off[0])
        dg = max(abs(x - y) for x, y in zip(on[1], off[1]))
        flag = de <= 1e-9 and dg <= 1e-9
        ok = ok and flag
        print(f"on vs off: |dE| = {de:.2e} Eh, max |dG| = {dg:.2e} Eh/A (limits 1e-9) {'ok' if flag else 'FAIL'}")
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
