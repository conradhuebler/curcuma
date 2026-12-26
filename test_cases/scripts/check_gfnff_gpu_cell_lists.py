#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, docs/GFNFF_PME_ROCM_PORT.md)
"""GFN-FF on CUDA or ROCm: the device cell lists (CN, repulsion, Ewald pairs, H-bond detection) against the all-pairs searches.

Builds an orthorhombic water box of 18 x 18 x 18 molecules (17496 atoms, cell 55.8 A) with -gfnff.ewald_r_cut 12 (4 Ewald cells
per edge; with pme the real-space radius is 18 A, 3 cells, which ROCm still searches all-pairs). The cell lists need at least
three cells per edge, so smaller boxes silently take the old path and would test nothing and runs 40 MD steps of 0.5 fs twice:
  A  defaults (cell lists on)
  B  -gfnff.dev_cn_cells 0 -gfnff.dev_rep_cells 0 -gfnff.dev_ewald_cells 0 -gfnff.dev_hb_cells 0 (all-pairs searches)
and once more with -gfnff.pme true (A2, B2). Fixed-point accumulation is the default, so the potential energies of A and
B must be identical to the printed 6 decimals; limit 1e-6 Eh.
Exit 0 = pass, 1 = fail, 77 = skipped (no plugin or no device).
Usage: check_gfnff_gpu_cell_lists.py <curcuma-binary> [cuda|rocm|sycl]
"""
import csv
import glob
import os
import shutil
import subprocess
import sys
import tempfile

LIMIT = 1e-6


def write_box(path, n=18, a=3.1):
    mol = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
    lines = [f"{e} {x + a * i:.4f} {y + a * j:.4f} {z + a * k:.4f}"
             for i in range(n) for j in range(n) for k in range(n) for e, x, y, z in mol]
    with open(path, "w") as f:
        f.write(f"{len(lines)}\nunitcell {a * n:.4f} {a * n:.4f} {a * n:.4f}\n" + "\n".join(lines) + "\n")


def run(binary, box, wd, be, extra):
    os.makedirs(wd, exist_ok=True)
    shutil.copy(box, os.path.join(wd, "sys.xyz"))
    cmd = [binary, "-md", "sys.xyz", "-method", "gfnff", "-gpu", be, "-gpu_strict", "true", "-no_bmt", "-verbosity", "1",
           "-gfnff.cache_topology", "false", "-gfnff.gpu_periodic", "true", "-gfnff.ewald_r_cut", "12", "-threads", "4", "-md.max_time", "20",
           "-md.time_step", "0.5", "-md.seed", "7", "-md.temperature", "300", "-md.print_frequency", "5",
           "-md.dump_frequency", "100000", "-md.thermostat", "csvr", "-md.coupling", "100"] + extra
    r = subprocess.run(cmd, cwd=wd, capture_output=True, text=True, errors="replace", timeout=1500)
    if r.returncode != 0:
        return None, r.stdout + r.stderr
    f = glob.glob(os.path.join(wd, "**", "*.md.csv"), recursive=True)[0]
    return [float(x["epot"]) for x in csv.DictReader(open(f, encoding="utf-8-sig"), delimiter=";")], ""


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    binary = os.path.abspath(sys.argv[1])
    be = sys.argv[2] if len(sys.argv) > 2 else "cuda"
    if be not in ("cuda", "rocm", "sycl") or not os.path.exists(os.path.join(os.path.dirname(binary), f"libcurcuma_{be}.so")):
        print("SKIP: no plugin of that backend next to the binary")
        return 77
    tmp = tempfile.mkdtemp(prefix="gfnff_cells_")
    try:
        box = os.path.join(tmp, "box.xyz")
        write_box(box)
        off = ["-gfnff.dev_cn_cells", "0", "-gfnff.dev_rep_cells", "0", "-gfnff.dev_ewald_cells", "0", "-gfnff.dev_hb_cells", "0"]
        ok = True
        for tag, pme in (("", []), ("+pme", ["-gfnff.pme", "true"])):
            a, oa = run(binary, box, os.path.join(tmp, "A" + tag), be, pme)
            b, ob = run(binary, box, os.path.join(tmp, "B" + tag), be, pme + off)
            if a is None or b is None:
                out = oa or ob
                if "no CUDA device" in out.lower() or "No HIP" in out:
                    print("SKIP: no device")
                    return 77
                print("FAIL: run failed\n" + out[-1500:])
                return 1
            d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("inf")
            flag = d <= LIMIT
            ok = ok and flag
            print(f"cell lists vs all pairs{tag}: {len(a)} rows, max |dEpot| = {d:.2e} Eh (limit {LIMIT}) {'ok' if flag else 'FAIL'}")
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
