"""GPU (CUDA) MD runs on the real binary to see the local inverse with and without the row-sum clamp.

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
Runs `curcuma -md <xyz> -gpu cuda` (10 steps of 0.5 fs) with the device projected PCG and counts, from the output of
-gfnff.dev_ppcg_iters true: solves on localinv (iterations median/max), solves redone with Jacobi (warning "solve repeated with
diagonal Jacobi"), device clamp repairs, rejected builds, GPU fallbacks. The GPU solves print `precond=localinv gpu`
lines; the CPU-format PPCG lines belong to the set-up (Phase 1 and the first Phase 2 on the host) and are not counted.
Usage: python real_gpu.py --curcuma BIN --out DIR --variants clamp,noclamp --radii 6-8,8-10 NAME=FILE [...]
"""
import argparse
import json
import os
import re
import shutil
import statistics
import subprocess

ANSI = re.compile(r"\x1b\[[0-9;]*m")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curcuma", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variants", default="clamp,noclamp")
    ap.add_argument("--radii", default="8-10")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--max-time", type=float, default=5.0)
    ap.add_argument("--extra", default="")
    ap.add_argument("--host-build", action="store_true", help="-gfnff.dev_localinv_host_build 1: G built on the host (constraint form with S, as the CPU)")
    ap.add_argument("items", nargs="+")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    f = open(os.path.join(a.out, "gpu_results.jsonl"), "a")
    for it in a.items:
        name, xyz = it.split("=", 1)
        for rad in a.radii.split(","):
            R, E = rad.split("-")
            for v in a.variants.split(","):
                d = os.path.join(a.out, f"{name}__li{rad}__{v}")
                shutil.rmtree(d, ignore_errors=True)
                os.makedirs(d)
                base = os.path.basename(xyz)
                shutil.copy(xyz, os.path.join(d, base))
                cmd = [a.curcuma, "-md", base, "-method", "gfnff", "-gpu", "cuda", "-no_bmt", "-threads", str(a.threads),
                       "-max_time", str(a.max_time), "-time_step", "0.5", "-seed", "1", "-verbosity", "2",
                       "-eeq_solver.solve_method", "ppcg", "-eeq_solver.eeq_localinv_radius_bohr", R,
                       "-eeq_solver.eeq_localinv_ext_bohr", E] + (["-eeq_solver.eeq_localinv_clamp", "false"] if v == "noclamp" else []) \
                      + (a.extra.split() if a.extra else [])
                cmd += ["-gfnff.dev_ppcg_iters", "true"]
                if a.host_build:
                    cmd += ["-gfnff.dev_localinv_host_build", "1"]
                p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
                out = ANSI.sub("", p.stdout + p.stderr)
                open(os.path.join(d, "output.txt"), "w").write(out)
                li = [int(re.search(r"iters=(\d+)", l).group(1)) for l in out.splitlines()
                      if l.startswith("PPCG") and "precond=localinv gpu" in l and re.search(r"converged=1", l)]
                broke = sum(1 for l in out.splitlines() if l.startswith("PPCG") and "precond=localinv gpu" in l and "converged=0" in l)
                rec = {"name": name, "radii": rad, "variant": v, "rc": p.returncode,
                       "li_solves": len(li), "iters_median": statistics.median(li) if li else None, "iters_max": max(li) if li else None,
                       "first_attempt_breakdowns": broke,
                       "jacobi_redo_warnings": len(re.findall(r"solve repeated with diagonal Jacobi", out)),
                       "clamp_repairs": len(re.findall(r"device clamp of the negative row sums repaired", out)),
                       "host_clamps": len(re.findall(r"compensated in .* \(host build\)", out)),
                       "rejected_builds": len(re.findall(r"preconditioner rejected", out)),
                       "gpu_fallbacks": len(re.findall(r"localinv re-solve with Jacobi", out))}
                print(json.dumps(rec), flush=True)
                f.write(json.dumps(rec) + "\n")
                f.flush()


if __name__ == "__main__":
    main()
