"""Driver for the locality measurements on the REAL curcuma binary (single points, GFN-FF, CPU).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
For every structure and every variant it runs `curcuma -sp <xyz> -method gfnff` in a fresh directory (the GFN-FF
topology cache <basename>.topo.json lies next to the input and would otherwise be reused), with
-gfnff.dev_ppcg_iters true (iteration count of every projected-PCG solve on stderr) and, for localinv variants,
-gfnff.dev_localinv_dump <prefix> (dump of A, geometry, fragments, b and G of the first build, see real_analyze.py).

Variants: diag | li4-6 | li6-8 | li8-10 | li10-12  (localinv radius/extension in bohr; li8-10 = default)

Usage:
  python real_run.py run --curcuma BIN --out DIR --threads 8 --variants diag,li8-10 NAME=FILE [NAME=FILE ...]
  python real_run.py perturb --curcuma BIN --out DIR NAME=FILE [--shift-angstrom 3.0 --percentile 70]
Results: one JSON line per run in DIR/results.jsonl; dumps in DIR/<name>__<variant>/dump.*
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

VARIANTS = {
    "diag": ["-eeq_solver.eeq_ppcg_precond", "diag"],
    "li4-6": ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", "4", "-eeq_solver.eeq_localinv_ext_bohr", "6"],
    "li6-8": ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", "6", "-eeq_solver.eeq_localinv_ext_bohr", "8"],
    "li8-10": ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", "8", "-eeq_solver.eeq_localinv_ext_bohr", "10"],
    "li10-12": ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", "10", "-eeq_solver.eeq_localinv_ext_bohr", "12"],
}
RE_PPCG = re.compile(r"PPCG N=(\d+) nfrag=(\d+) iters=(\d+) converged=(\d) \|r\|=(\S+)(?: precond=(\w+) build_ms=(\S+) blocks_ms=(\S+) check_ms=(\S+) discarded=(\d+) nnz_row=(\S+) block=(\S+) true_res/tol=(\S+))?")
RE_WARN = re.compile(r"preconditioner (rejected|unusable)")


def run_one(curcuma, outdir, name, xyz, variant, threads, extra, dump, timeout):
    d = os.path.join(outdir, f"{name}__{variant}")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    base = os.path.basename(xyz)
    shutil.copy(xyz, os.path.join(d, base))
    if variant in VARIANTS:
        vargs = VARIANTS[variant]
    else:   # free form liR-E: radius R and extension E in bohr, e.g. li6-12
        r_, e_ = variant[2:].split("-")
        vargs = ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", r_, "-eeq_solver.eeq_localinv_ext_bohr", e_]
    cmd = [curcuma, "-sp", base, "-method", "gfnff", "-no_bmt", "-threads", str(threads),
           "-eeq_solver.solve_method", "ppcg"] + vargs + extra
    cmd += ["-gfnff.dev_ppcg_iters", "true"]
    if dump and variant != "diag":
        cmd += ["-gfnff.dev_localinv_dump", os.path.join(d, "dump")]
    t0 = time.time()
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=timeout)
    wall = time.time() - t0
    open(os.path.join(d, "stdout.txt"), "w").write(p.stdout)
    open(os.path.join(d, "stderr.txt"), "w").write(p.stderr)
    lines = [RE_PPCG.search(l) for l in p.stderr.splitlines()]
    lines = [m for m in lines if m]
    rec = {"name": name, "variant": variant, "xyz": xyz, "rc": p.returncode, "wall_s": round(wall, 2), "cmd": " ".join(cmd),
           "n_ppcg_lines": len(lines), "fallback_warnings": len(RE_WARN.findall(p.stderr + p.stdout))}
    if lines:
        rec["all_iters"] = [int(x.group(3)) for x in lines]
        # a single point solves the EEQ in sequence Phase 1, Phase 2, Phase 1, Phase 2 (seen in water216 and others);
        # the first Phase-2 solve (index 1) is the cold start that real_analyze.py replays from the dump
        m = lines[1] if len(lines) >= 2 else lines[-1]
        rec.update(N=int(m.group(1)), nfrag=int(m.group(2)), iters=int(m.group(3)), converged=int(m.group(4)), r=m.group(5))
        if m.group(6):
            rec.update(precond=m.group(6), build_ms=float(m.group(7)), discarded=int(m.group(10)), nnz_row=float(m.group(11)),
                       block=float(m.group(12)), true_res_over_tol=m.group(13))
    e = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)", p.stdout)
    rec["energy_Eh"] = float(e.group(1)) if e else None
    return rec


def read_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    el, xyz = [], []
    for l in L[2:2 + n]:
        t = l.split()
        el.append(t[0])
        xyz.append([float(t[1]), float(t[2]), float(t[3])])
    return L[1], el, np.array(xyz)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["run", "perturb"])
    ap.add_argument("--curcuma", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--variants", default="diag,li8-10")
    ap.add_argument("--dump", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--extra", default="", help="extra curcuma arguments, one string")
    ap.add_argument("--shift-angstrom", type=float, default=3.0)
    ap.add_argument("--percentile", type=float, default=70.0)
    ap.add_argument("--perturb-variant", default="li8-10", help="preconditioner variant of the perturbation runs")
    ap.add_argument("--perturb-atoms", type=float, default=0.0,
                    help="sigma in Angstrom: displace single atoms of the slab randomly (seed 1) instead of whole fragments; for one-fragment systems")
    ap.add_argument("items", nargs="+", help="NAME=FILE")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    extra = a.extra.split() if a.extra else []
    resf = open(os.path.join(a.out, "results.jsonl"), "a")
    for it in a.items:
        name, xyz = it.split("=", 1)
        xyz = os.path.abspath(xyz)
        if a.mode == "run":
            for v in a.variants.split(","):
                rec = run_one(a.curcuma, a.out, name, xyz, v, a.threads, extra, bool(a.dump), a.timeout)
                print(json.dumps(rec), flush=True)
                resf.write(json.dumps(rec) + "\n")
                resf.flush()
        else:
            # perturbation: run li8-10 on the structure, then shift whole fragments of the slab x > percentile
            pv = a.perturb_variant
            rec0 = run_one(a.curcuma, a.out, name + "_orig", xyz, pv, a.threads, extra, True, a.timeout)
            print(json.dumps(rec0), flush=True)
            d0 = os.path.join(a.out, f"{name}_orig__{pv}")
            frag = np.fromfile(os.path.join(d0, "dump.frag"), dtype=np.int32)
            comment, el, X = read_xyz(xyz)
            assert len(frag) == len(el), "fragment map and structure differ in atom count"
            if a.perturb_atoms > 0:   # single atoms of the slab x > percentile, random displacement (one-fragment systems)
                cut = np.percentile(X[:, 0], a.percentile)
                sel = X[:, 0] > cut
                disp = np.random.default_rng(1).normal(0.0, a.perturb_atoms, size=(len(X), 3))
            else:
                cen = np.array([X[frag == f].mean(0) for f in range(frag.max() + 1)])
                cut = np.percentile(cen[:, 0], a.percentile)
                sel = np.isin(frag, np.where(cen[:, 0] > cut)[0])
            raw = open(xyz).read().splitlines()
            p2 = os.path.join(a.out, f"{name}_shifted.xyz")
            with open(p2, "w") as f:
                # lines of unmoved atoms stay verbatim (rewriting them with fewer digits changed A by 1e-10)
                f.write(raw[0] + "\n" + raw[1] + "\n")
                for i, line in enumerate(raw[2:2 + len(el)]):
                    if sel[i] and a.perturb_atoms > 0:
                        t = line.split()
                        f.write(f"{t[0]} " + " ".join(f"{float(t[1 + d]) + disp[i, d]:.17g}" for d in range(3)) + "\n")
                    elif sel[i]:
                        t = line.split()
                        f.write(f"{t[0]} {float(t[1]) + a.shift_angstrom:.17g} {t[2]} {t[3]}\n")   # slab moves away from the rest
                    else:
                        f.write(line + "\n")
            rec1 = run_one(a.curcuma, a.out, name + "_shifted", p2, pv, a.threads, extra, True, a.timeout)
            print(json.dumps(rec1), flush=True)
            for r in (rec0, rec1):
                resf.write(json.dumps(r) + "\n")
            resf.flush()
            print(f"compare: python real_perturb.py {d0}/dump {os.path.join(a.out, name + '_shifted__' + pv)}/dump")


if __name__ == "__main__":
    main()
