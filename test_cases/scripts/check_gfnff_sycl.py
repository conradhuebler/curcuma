#!/usr/bin/env python3
# Claude Generated (Dec 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
"""GFN-FF on Intel GPUs: energy and gradient of -gpu sycl against the CPU.

Modes:  sp        molecules of test_cases/structures (gas phase)
        shifted   the same far from the origin (FP32 pairs of the coordinates must not lose digits there)
        periodic  water box with a cell: Ewald sum and PME
        fp32      -gfnff.cuda_eeq_fp32 true (the default) and false
        split     one molecule on two GPUs, -gfnff.gpu_split_devices 0,1 (skipped with one GPU)
        md        short MD, potential energy per step (device EEQ solver, FP32 and FP64 matrix)
        solvers   the exact EEQ solve methods of the backend against the CPU default (no sytrf, ldlt)
        md_periodic  the same with a cell, Ewald and PME

Runs one process at a time: several processes on one card can hang in the xe kernel driver (docs/GFNFF_SYCL.md).
Usage: check_gfnff_sycl.py <curcuma-binary> <test_cases/structures> <mode>      exit 77 = skipped
"""
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

METHOD = "gfnff"       # check_xtb_sycl.py sets gfn1 or gfn2
BACKEND = os.environ.get("CURCUMA_CHECK_BACKEND", "sycl")   # the same checks with cuda or rocm (docs/SQM_PLATFORM_TASKS_2026-12.md)
GRAD_LIMIT = 1e-9      # Eh/Angstrom
MD_LIMIT = 1e-6        # Eh, printed with 6 decimals
ENERGY_LIMIT = 2e-8    # Eh, the printed energy has 8 decimals
MOLECULES = ["small/water.xyz", "small/iodomethane.xyz", "small/methylene-triplet.xyz", "medium/caffeine.xyz",
             "medium/fi-pyridine.xyz", "clusters/water8-cluster.xyz", "clusters/na2cl2-isolated-ions.xyz",
             "clusters/jl22-bgal.conf6.xyz", "clusters/macrocycle-bgal.xyz", "large/pep20-peptide.gfnff-min.xyz",
             "bulk/peo201-chain.xyz"]


def run(binary, xyz, extra, sp=True):
    tmp = tempfile.mkdtemp(prefix="gfnff_sycl_")
    try:
        shutil.copy(xyz, os.path.join(tmp, "m.xyz"))
        cmd = [binary, "-sp" if sp else "-md", "m.xyz", "-method", METHOD, "-no_bmt", "-verbosity", "1", "-threads", "4"]
        cmd += (["-gfnff.cache_topology", "false"] if METHOD == "gfnff" else [])
        cmd += (["-dump_gradient", "g.txt"] if sp else []) + extra
        p = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, timeout=300)
        out = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout + p.stderr)
        if p.returncode != 0:
            raise RuntimeError(f"exit {p.returncode}: {' '.join(cmd)}\n{out[-1500:]}")
        if not sp:
            name = glob.glob(os.path.join(tmp, "**", "*.md.csv"), recursive=True)
            if not name:
                raise RuntimeError("no .md.csv\n" + out[-1500:])
            with open(name[0], encoding="utf-8-sig") as fh:
                return [float(row["epot"]) for row in csv.DictReader(fh, delimiter=";")], out
        energy = float(re.search(r"Single Point Energy = *([-\d.]+)", out).group(1))
        grad = []
        with open(os.path.join(tmp, "g.txt")) as fh:
            for line in fh:
                w = line.split()
                try:
                    grad.append([float(x) for x in w[-3:]])
                except ValueError:
                    pass
        return energy, grad
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def compare(name, binary, xyz, gpu_extra, common=()):
    e0, g0 = run(binary, xyz, list(common))
    e1, g1 = run(binary, xyz, ["-gpu", BACKEND, "-gpu_strict", "true"] + list(common) + gpu_extra)
    if not g0 or len(g0) != len(g1):
        print(f"{name}: gradient sizes {len(g0)} / {len(g1)} FAIL")
        return False
    dg = max(abs(a - b) for p, q in zip(g0, g1) for a, b in zip(p, q))
    ok = abs(e0 - e1) <= ENERGY_LIMIT and dg <= GRAD_LIMIT
    print(f"{name}: N = {len(g0)}, |dE| = {abs(e0 - e1):.1e} Eh, max |dG| = {dg:.1e} Eh/A {'ok' if ok else 'FAIL'}")
    return ok


def shifted(xyz, d):
    """Copy of an XYZ file moved by (d, -d, d) Angstrom."""
    fd, name = tempfile.mkstemp(suffix=".xyz", prefix="gfnff_sycl_shift_")
    with open(xyz) as fh, os.fdopen(fd, "w") as out:
        for k, line in enumerate(fh):
            w = line.split()
            out.write(line if k < 2 or len(w) < 4 else
                      f"{w[0]} {float(w[1]) + d:.9f} {float(w[2]) - d:.9f} {float(w[3]) + d:.9f}\n")
    return name


def water_box(n=12):
    """n^3 waters on a grid; with GFN-FF the cell must exceed the cutoffs in use, water216-box is too small."""
    tmp = tempfile.mkdtemp(prefix="gfnff_sycl_box_")
    cell, a = os.path.join(tmp, "box.xyz"), 3.1
    mol = [("O", 0.0, 0.0, 0.0), ("H", 0.9572, 0.0, 0.0), ("H", -0.2397, 0.9267, 0.0)]
    with open(cell, "w") as fh:
        fh.write(f"{3 * n**3}\nunitcell {n * a} {n * a} {n * a}\n")
        for i in range(n**3):
            fh.writelines(f"{e} {x + a * (i // n**2)} {y + a * (i // n % n)} {z + a * (i % n)}\n" for e, x, y, z in mol)
    return cell, tmp


def md(name, binary, xyz, gpu_extra, steps, common=()):
    """Potential energy per MD step. Unlike -sp, whose charges come from the CPU set-up, this runs the device EEQ solver."""
    args = ["-md.max_time", str(steps), "-md.time_step", "1", "-md.seed", "7", "-md.thermostat", "none",
            "-md.print_frequency", "1", "-md.dump_frequency", "100000"] + list(common)
    a, _ = run(binary, xyz, args, sp=False)
    b, _ = run(binary, xyz, args + ["-gpu", BACKEND, "-gpu_strict", "true"] + gpu_extra, sp=False)
    d = max((abs(x - y) for x, y in zip(a, b)), default=1.0)
    ok = len(a) == len(b) and len(a) >= steps and d <= MD_LIMIT
    print(f"MD {name}: {len(a)} / {len(b)} rows, max |dEpot| = {d:.1e} Eh {'ok' if ok else 'FAIL'}")
    return ok


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    binary, root, mode = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]
    if not os.path.exists(os.path.join(os.path.dirname(binary), f"libcurcuma_{BACKEND}.so")):
        print("SKIP: no SYCL plugin next to the binary")
        return 77
    probe = subprocess.run([binary, "-sp", os.path.abspath(os.path.join(root, "small/water.xyz")), "-method", "gfnff", "-gpu", BACKEND,
                            "-gpu_strict", "true", "-no_bmt", "-gfnff.cache_topology", "false"], capture_output=True, text=True,
                           cwd=tempfile.gettempdir())
    if probe.returncode == 3:
        print("SKIP: no usable Intel GPU")
        return 77
    path = lambda f: os.path.join(root, f)
    if mode == "sp":
        res = [compare(os.path.basename(m), binary, path(m), []) for m in MOLECULES]
    elif mode == "shifted":
        res = []
        for m in ("clusters/jl22-bgal.conf6.xyz", "bulk/peo201-chain.xyz"):
            f = shifted(path(m), 50000.0)
            res.append(compare("50000 A from the origin: " + os.path.basename(m), binary, f, []))
            os.unlink(f)
    elif mode == "fp32":
        res = [compare(f"fp32 {v} peo201-water500", binary, path("bulk/peo201-water500.xyz"), ["-gfnff.cuda_eeq_fp32", v])
               for v in ("true", "false")]
    elif mode == "periodic":
        cell, tmp = water_box()
        res = [compare("Ewald water1728", binary, cell, ["-gfnff.gpu_periodic", "true"]),
               compare("PME water1728", binary, cell, ["-gfnff.gpu_periodic", "true"], ["-gfnff.pme", "true"])]
        shutil.rmtree(tmp, ignore_errors=True)
    elif mode == "split":
        env = os.environ.get("ONEAPI_DEVICE_SELECTOR", "")
        try:
            big = path("bulk/peo201x2-water1500.gfnff-min.xyz")
            res = [md("split", binary, big, ["-gfnff.gpu_split_devices", "0,1"] + x, 5)
                   for x in (["-gfnff.cuda_eeq_fp32", "false"], ["-gfnff.cuda_eeq_fp32", "true"])]
        except RuntimeError as e:
            if "device" in str(e).lower() and env:
                print("SKIP: fewer than two GPUs visible")
                return 77
            raise
    elif mode == "md":
        res = [md("jl22-bgal", binary, path("clusters/jl22-bgal.conf6.xyz"), [], 20),
               md("peo201-water500", binary, path("bulk/peo201-water500.xyz"), [], 10),
               md("peo201-water500 fp64", binary, path("bulk/peo201-water500.xyz"), ["-gfnff.cuda_eeq_fp32", "false"], 10),
               # product without a stored matrix: forced for a small system, by default from 3200 atoms on
               md("urea-water197 no matrix", binary, path("clusters/urea-water-cluster197.unrelaxed.xyz"), ["-gfnff.dev_eeq_gpu_free", "1"], 20),
               md("peo201x2-water1500", binary, path("bulk/peo201x2-water1500.gfnff-min.xyz"), [], 5)]
    elif mode == "solvers":
        res = [md(m, binary, path("clusters/urea-water-cluster197.unrelaxed.xyz"), ["-gfnff.solve_method", m], 5)
               for m in ("cholesky", "ppcg", "pcg", "lu")]   # not batched: it drops the coupling between fragments (0.02 Eh here)
    elif mode == "md_periodic":
        cell, tmp = water_box()
        res = [md("Ewald water1728", binary, cell, ["-gfnff.gpu_periodic", "true"], 5),
               md("PME water1728", binary, cell, ["-gfnff.gpu_periodic", "true"], 5, ["-gfnff.pme", "true"])]
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        print(__doc__)
        return 2
    return 0 if all(res) else 1


if __name__ == "__main__":
    sys.exit(main())
