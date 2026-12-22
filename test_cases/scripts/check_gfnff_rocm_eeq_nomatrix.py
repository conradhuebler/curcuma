#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, docs/ROCM_EEQ_NOMATRIX_2026-12.md)
"""GFN-FF on ROCm: projected-PCG EEQ without the N x N matrix (-gfnff.rocm_eeq_no_matrix) against the default path.

-sp -dump_gradient -dump_atomic_charges of polymer_2x.xyz (7320 atoms, device projected PCG from 500 atoms on) with
-gfnff.dev_eeq_no_reuse 1 (the single point solves the device EEQ instead of reusing the set-up CPU charges), switch
off and on. Checks:
  1. charges within 1e-9 e, energy within 1e-10 Eh, gradient component-wise within 1e-11 Eh/A
     (measured on one RX 9060 XT: 0 e at the 1e-10 print resolution, 0 Eh, 4e-15 Eh/Bohr);
  2. both runs reach the device projected PCG (PPCG ROCm line of -gfnff.dev_ppcg_iters);
  3. with the switch the VRAM report (-gfnff.dev_vram 1) lists no dense matrix d_A of 1 MiB or more
     (the switch-off run lists it: 409 MiB at 7320 atoms).

Exit 0 = pass, 1 = fail, 77 = skipped (no ROCm plugin or no HIP device).
Usage: check_gfnff_rocm_eeq_nomatrix.py <curcuma-binary> <polymer_2x.xyz>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

TOL_Q = 1e-9   # e
TOL_E = 1e-10  # Eh
TOL_G = 1e-11  # Eh/A


def run(binary, xyz, workdir, on):
    os.makedirs(workdir, exist_ok=True)
    shutil.copy(xyz, os.path.join(workdir, "in.xyz"))
    cmd = [binary, "-sp", "in.xyz", "-method", "gfnff", "-gpu", "rocm", "-gpu_strict", "true", "-no_bmt",
           "-dump_gradient", "g.txt", "-dump_atomic_charges", "q.txt", "-gfnff.cache_topology", "false",
           "-gfnff.dev_eeq_no_reuse", "1", "-gfnff.dev_ppcg_iters", "1", "-gfnff.dev_vram", "1",
           "-gfnff.rocm_eeq_no_matrix", "true" if on else "false"]
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, timeout=900)
    out = r.stdout + r.stderr
    if r.returncode != 0:
        return None, out
    with open(os.path.join(workdir, "g.txt")) as f:
        lines = f.read().splitlines()
    e = float(re.search(r"energy (\S+)", lines[1]).group(1))
    g = [float(x) for l in lines[2:] if l.strip() for x in l.split()]
    with open(os.path.join(workdir, "q.txt")) as f:
        q = [float(l) for l in f if l.strip() and not l.startswith("#")]
    return (e, g, q), out


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 1
    binary, xyz = sys.argv[1], sys.argv[2]
    plugin = os.path.join(os.path.dirname(os.path.abspath(binary)), "libcurcuma_rocm.so")
    if not os.path.exists(plugin):
        print("SKIP: no ROCm plugin next to the binary")
        return 77
    tmp = tempfile.mkdtemp(prefix="gfnff_rocm_nomatrix_")
    try:
        off, out_off = run(binary, xyz, os.path.join(tmp, "off"), False)
        if off is None:
            if "no HIP device" in out_off or "No HIP" in out_off:
                print("SKIP: no HIP device")
                return 77
            print("FAIL: switch-off run failed\n" + out_off[-1500:])
            return 1
        on, out_on = run(binary, xyz, os.path.join(tmp, "on"), True)
        if on is None:
            print("FAIL: switch-on run failed\n" + out_on[-1500:])
            return 1
        ok = True
        for name, out in (("off", out_off), ("on", out_on)):
            if "PPCG ROCm N=" not in out:
                print(f"FAIL: run {name} did not reach the device projected PCG")
                ok = False
        if "EEQ dense matrix d_A" in out_on:
            print("FAIL: the switch-on run allocated the dense matrix d_A")
            ok = False
        if "EEQ dense matrix d_A" not in out_off:
            print("NOTE: the switch-off VRAM report lists no d_A (report format changed?)")
        de = abs(off[0] - on[0])
        dg = max(abs(a - b) for a, b in zip(off[1], on[1]))
        dq = max(abs(a - b) for a, b in zip(off[2], on[2]))
        print(f"|dE| = {de:.2e} Eh, max |dG| = {dg:.2e} Eh/A, max |dq| = {dq:.1e} e")
        if len(off[1]) != len(on[1]) or len(off[2]) != len(on[2]):
            print("FAIL: dump sizes differ")
            ok = False
        if de > TOL_E or dg > TOL_G or dq > TOL_Q:
            print(f"FAIL: limits {TOL_E} Eh, {TOL_G} Eh/A, {TOL_Q} e")
            ok = False
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
