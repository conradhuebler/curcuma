#!/usr/bin/env python3
# Claude Generated (Dec 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
"""gfn1 and gfn2 on the CPU: integrals, Fock matrix and gradient from blocks of atom pairs (xtb_pair_blocks.cpp) against the former loops
over shells (CURCUMA_GRAD_SHELLPAIR=0), molecules with d shells: main group, transition metals, iodine. SCF threshold 1e-9.

Usage: check_xtb_pair_blocks.py <curcuma-binary> <test_cases/structures>
"""
import os
import re
import subprocess
import sys
import tempfile

FILES = ["small/hydrogen-sulfide.d-shell-validation.xyz", "small/aluminium-trichloride.xyz", "small/iodomethane.xyz", "small/mor41-pr05.xyz",
         "medium/fi-pyridine.xyz", "metals/titanium-tetrachloride.xyz", "metals/zinc-dichloride.xyz", "metals/mercury-dichloride.xyz"]


def run(binary, xyz, method, former):
    with tempfile.TemporaryDirectory(prefix="xtb_pairs_") as tmp:
        with open(xyz) as src, open(os.path.join(tmp, "m.xyz"), "w") as out:
            out.write(src.read())
        env = dict(os.environ, CURCUMA_GRAD_SHELLPAIR="0" if former else "1")
        p = subprocess.run([binary, "-sp", "m.xyz", "-method", method, "-no_bmt", "-verbosity", "1", "-threads", "4", "-scf_threshold", "1e-9",
                            "-dump_gradient", "g.txt"], cwd=tmp, env=env, capture_output=True, text=True, errors="replace", timeout=120)
        if p.returncode != 0:
            raise RuntimeError(p.stdout[-1500:] + p.stderr[-500:])
        energy = float(re.search(r"Final Energy: *(-?\d+\.\d+)", p.stdout).group(1))
        with open(os.path.join(tmp, "g.txt")) as fh:
            return energy, [float(x) for line in fh if not line.startswith("#") for x in line.split()]


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    ok = True
    for name in FILES:
        for method in ("gfn2", "gfn1"):
            (e0, g0), (e1, g1) = (run(os.path.abspath(sys.argv[1]), os.path.join(sys.argv[2], name), method, former) for former in (True, False))
            dg = max(abs(a - b) for a, b in zip(g0, g1)) if g0 and len(g0) == len(g1) else float("inf")
            good = abs(e0 - e1) <= 2e-8 and dg <= 5e-9
            ok = ok and good
            print(f"{method} {name}: |dE| = {abs(e0 - e1):.1e} Eh, max |dG| = {dg:.1e} Eh/A {'ok' if good else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
