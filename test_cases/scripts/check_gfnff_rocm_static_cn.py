#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 18, 2026, docs/GFNFF_PME_ROCM_PORT.md, section static_cn)
"""GFN-FF -gfnff.static_cn true: CPU and ROCm use the same force of the frozen-CN energy.

With frozen CN the energy no longer depends on the coordinates through CN, so the force is dE/dx without the CN chain
rule; CUDA and ROCm skip it, the CPU used to apply the capture-geometry dCN/dx (up to 0.147 Eh apart after 40 steps on a
3000-atom box). Builds an orthorhombic water box of 8 x 8 x 8 molecules (1536 atoms, unitcell in the XYZ comment line),
runs a 20 fs NVE MD (-print 1) on the CPU and on ROCm (-gpu_strict, gpu_periodic) and compares Epot and Etot per step.
Static mode acts from the second energy call on, so the rows 0 and 1 agree anyway and the later rows carry the check.
Limit: max |dEpot| and max |dEtot| <= LIMIT (printed to 6 decimals; limit fixed from the first measurement with margin).
Second case (Dec 20, 2026): the same without a cell (4 x 4 x 4 molecules, 192 atoms, normal device path). There the frozen state used to be
captured on no path (the device path never calls prepareCNAndEEQ), so static_cn was silently ignored on ROCm; now the GPU wrapper hands
the CN of the first step to the GFNFF object (GFNFF::captureStaticCNFromDevice). Checks: CPU = ROCm within LIMIT, the log reports
"Static-mode captured" on ROCm, and a ROCm run without static_cn differs from the static one by more than 10 x LIMIT (the freeze is
visible, so the equality is not two runs that both ignore the option).
Exit 0 = pass, 1 = fail, 77 = skipped (no ROCm plugin or no HIP device).
Usage: check_gfnff_rocm_static_cn.py <curcuma-binary>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

LIMIT = 1e-4
ANSI = re.compile(r"\x1b\[[0-9;]*m")


def write_box(path, n=8, a=3.1, cell=True):
    mol = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
    lines = [f"{e} {x + a * i:.4f} {y + a * j:.4f} {z + a * k:.4f}"
             for i in range(n) for j in range(n) for k in range(n) for e, x, y, z in mol]
    with open(path, "w") as f:
        comment = f"unitcell {a * n:.4f} {a * n:.4f} {a * n:.4f}" if cell else "no cell"
        f.write(f"{len(lines)}\n{comment}\n" + "\n".join(lines) + "\n")


def run(binary, box, workdir, gpu, periodic=True, static=True):
    os.makedirs(workdir, exist_ok=True)
    shutil.copy(box, os.path.join(workdir, "in.xyz"))
    cmd = [binary, "-md", "in.xyz", "-method", "gfnff", "-no_bmt", "-max_time", "20", "-dt", "1", "-thermostat", "none",
           "-seed", "7", "-print", "1", "-verbosity", "2", "-gfnff.cache_topology", "false", "-gfnff.static_cn", "true" if static else "false"]
    if gpu:
        cmd += ["-gpu", "rocm", "-gpu_strict", "true"] + (["-gfnff.gpu_periodic", "true"] if periodic else [])
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, timeout=1500)
    out = ANSI.sub("", r.stdout + r.stderr)
    rows = []
    for line in out.splitlines():
        t = line.split()
        if len(t) >= 7:
            try:
                float(t[0])
                rows.append((float(t[1]), float(t[5])))   # Epot, Etot
            except ValueError:
                pass
    return r.returncode, rows, out


def main():
    binary = os.path.abspath(sys.argv[1])
    if not os.path.exists(os.path.join(os.path.dirname(binary), "libcurcuma_rocm.so")):
        print("SKIP  no libcurcuma_rocm.so next to the binary")
        return 77
    work = tempfile.mkdtemp(prefix="curcuma_static_cn_")
    try:
        box = os.path.join(work, "box.xyz")
        write_box(box)
        rc_g, g, out_g = run(binary, box, os.path.join(work, "rocm"), True)
        if re.search(r"no HIP device|hipErrorNoDevice|no usable HIP|plugin did not provide", out_g):
            print("SKIP  no usable ROCm device")
            return 77
        rc_c, c, _ = run(binary, box, os.path.join(work, "cpu"), False)
        ok = rc_g == 0 and rc_c == 0 and len(g) >= 15 and len(g) == len(c)
        print(("  PASS  " if ok else "  FAIL  ") + f"both runs finished, {len(c)} / {len(g)} rows (rc {rc_c} / {rc_g})")
        if not ok:
            return 1
        dp = max(abs(a[0] - b[0]) for a, b in zip(c, g))
        dt = max(abs(a[1] - b[1]) for a, b in zip(c, g))
        good = dp <= LIMIT and dt <= LIMIT
        print(("  PASS  " if good else "  FAIL  ") + f"static_cn CPU = ROCm: max |dEpot| {dp:.2e}, max |dEtot| {dt:.2e} Eh <= {LIMIT:.0e}")
        # second case: no cell, normal device path
        cl = os.path.join(work, "cluster.xyz")
        write_box(cl, n=4, cell=False)
        rc_g2, g2, out_g2 = run(binary, cl, os.path.join(work, "rocm_nc"), True, periodic=False)
        rc_c2, c2, _ = run(binary, cl, os.path.join(work, "cpu_nc"), False, periodic=False)
        rc_o2, o2, _ = run(binary, cl, os.path.join(work, "rocm_nc_off"), True, periodic=False, static=False)
        ok2 = rc_g2 == 0 and rc_c2 == 0 and rc_o2 == 0 and len(g2) >= 15 and len(g2) == len(c2) == len(o2)
        print(("  PASS  " if ok2 else "  FAIL  ") + f"no cell: three runs finished, {len(c2)} / {len(g2)} / {len(o2)} rows (rc {rc_c2} / {rc_g2} / {rc_o2})")
        if not ok2:
            return 1
        cap = "Static-mode captured" in out_g2
        print(("  PASS  " if cap else "  FAIL  ") + "no cell: ROCm log reports 'Static-mode captured'")
        dp2 = max(abs(a[0] - b[0]) for a, b in zip(c2, g2))
        dt2 = max(abs(a[1] - b[1]) for a, b in zip(c2, g2))
        good2 = dp2 <= LIMIT and dt2 <= LIMIT
        print(("  PASS  " if good2 else "  FAIL  ") + f"no cell: static_cn CPU = ROCm: max |dEpot| {dp2:.2e}, max |dEtot| {dt2:.2e} Eh <= {LIMIT:.0e}")
        vis = max(abs(a[0] - b[0]) for a, b in zip(g2, o2))
        goodv = vis > 10 * LIMIT
        print(("  PASS  " if goodv else "  FAIL  ") + f"no cell: ROCm with static_cn differs from ROCm without by max |dEpot| {vis:.2e} Eh > {10 * LIMIT:.0e}")
        return 0 if (good and cap and good2 and goodv) else 1
    finally:
        shutil.rmtree(work, ignore_errors=True)


sys.exit(main())
