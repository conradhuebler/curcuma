#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Huebler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026)
"""-qm.scf_refine on (rotation of the occupied orbitals instead of full diagonalisations) against off: energy 1e-9 Eh, gradient
1e-7 Eh/Bohr, at least --min-steps iterations by rotation, at most two iterations more. Native code only, no external reference."""
import argparse
import os
import re
import subprocess
import sys

TC = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def run(a, mode):
    cmd = [a.dump, os.path.join(TC, a.xyz), a.method, "--verbosity", "2", "--threads", "2", "--gradient",
           "--qm", "basis", a.basis, "--qm", "scf_refine", mode]
    for kv in a.extra:
        cmd += ["--qm"] + kv.split("=", 1)
    env = dict(os.environ, CURCUMA_QM_BASIS_EMBEDDED_ONLY="1")
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    out = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout + p.stderr)
    if p.returncode != 0:
        print(out[-3000:])
        sys.exit("FAIL: dump_qm_energy exit %d" % p.returncode)
    energy = float(re.search(r"^energy\s+(\S+)", out, re.M).group(1))
    grad = [float(v) for m in re.finditer(r"^grad\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)", out, re.M) for v in m.groups()]
    its = int(re.search(r"converged in (\d+) iterations", out).group(1))
    m = re.search(r"(\d+) iterations by rotation of the orbitals; (\d+) refused", out)
    return energy, grad, its, int(m.group(1)) if m else 0


ap = argparse.ArgumentParser()
ap.add_argument("--dump", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--method", default="hf")
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--extra", nargs="*", default=[])
ap.add_argument("--min-steps", type=int, default=3)
a = ap.parse_args()
e0, g0, n0, s0 = run(a, "off")
e1, g1, n1, s1 = run(a, "on")
dg = max(abs(x - y) for x, y in zip(g0, g1)) if g0 else float("inf")
print("dE %.2e Eh, max |dg| %.2e Eh/Bohr, iterations %d / %d, by rotation %d" % (e1 - e0, dg, n0, n1, s1))
ok = abs(e1 - e0) <= 1e-9 and len(g0) == len(g1) and dg <= 1e-7 and s0 == 0 and s1 >= a.min_steps and n1 <= n0 + 2
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
