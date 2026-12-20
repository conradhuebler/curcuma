"""Short MD runs on the REAL curcuma binary to see how a reused local inverse behaves (rebuilds, fallbacks, iterations per step).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
Runs `curcuma -md <xyz> -method gfnff -max_time T -time_step 1 -temperature 300 -seed 1` with the projected-PCG solver and the
given preconditioner variant (see real_run.py) with CURCUMA_PPCG_ITERS=1 and parses the PPCG line of every EEQ solve:
  solves, iterations per solve (mean, max, last), builds (solves with build_ms > 0), total build time, solves that ran with
  Jacobi although localinv was requested (precond=diag), solves that discarded iterations (a guard fired during the solve).
The structures are unrelaxed (generated); nothing here is a statement about the physics of the trajectory.

Usage: python real_md.py --curcuma BIN --out DIR --threads 8 --max-time 300 --variants diag,li8-10 NAME=FILE [...]
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import time

from real_run import RE_PPCG, VARIANTS


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curcuma", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--max-time", type=float, default=300.0)
    ap.add_argument("--variants", default="diag,li8-10")
    ap.add_argument("--timeout", type=int, default=7200)
    ap.add_argument("items", nargs="+")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    resf = open(os.path.join(a.out, "md_results.jsonl"), "a")
    for it in a.items:
        name, xyz = it.split("=", 1)
        for v in a.variants.split(","):
            d = os.path.join(a.out, f"{name}__{v}")
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
            base = os.path.basename(xyz)
            shutil.copy(xyz, os.path.join(d, base))
            if v in VARIANTS:
                vargs = VARIANTS[v]
            else:
                r_, e_ = v[2:].split("-")
                vargs = ["-eeq_solver.eeq_ppcg_precond", "localinv", "-eeq_solver.eeq_localinv_radius_bohr", r_, "-eeq_solver.eeq_localinv_ext_bohr", e_]
            cmd = [a.curcuma, "-md", base, "-method", "gfnff", "-no_bmt", "-threads", str(a.threads), "-max_time", str(a.max_time),
                   "-time_step", "1", "-temperature", "300", "-seed", "1", "-verbosity", "2", "-eeq_solver.solve_method", "ppcg"] + vargs
            env = dict(os.environ, CURCUMA_PPCG_ITERS="1")
            t0 = time.time()
            p = subprocess.run(cmd, cwd=d, env=env, capture_output=True, text=True, timeout=a.timeout)
            wall = time.time() - t0
            open(os.path.join(d, "stderr.txt"), "w").write(p.stderr)
            open(os.path.join(d, "stdout.txt"), "w").write(p.stdout)
            ms = [m for m in map(RE_PPCG.search, p.stderr.splitlines()) if m]
            its = [int(m.group(3)) for m in ms]
            # skip the set-up solves (first four lines: Phase 1, Phase 2, Phase 1, Phase 2 of the initialisation)
            step = ms[4:] if len(ms) > 4 else ms
            sit = [int(m.group(3)) for m in step]
            blds = [float(m.group(7)) for m in step if m.group(7) is not None and float(m.group(7)) > 0]
            rec = {"name": name, "variant": v, "xyz": xyz, "rc": p.returncode, "wall_s": round(wall, 1), "max_time_fs": a.max_time,
                   "solves_total": len(ms), "solves_md": len(sit),
                   "iters_mean": round(sum(sit) / len(sit), 2) if sit else None, "iters_max": max(sit) if sit else None,
                   "iters_first_md": sit[0] if sit else None, "iters_last": sit[-1] if sit else None,
                   "builds_md": len(blds), "build_ms_total": round(sum(blds), 1),
                   "solves_with_jacobi_although_localinv": sum(1 for m in step if v != "diag" and m.group(6) == "diag"),
                   "solves_with_discarded_iters": sum(1 for m in step if m.group(10) and int(m.group(10)) > 0),
                   "warn_rejected": len(re.findall(r"preconditioner rejected", p.stdout)),
                   "warn_unusable": len(re.findall(r"preconditioner unusable", p.stdout))}
            sm = re.search(r"EEQ ppcg localinv: (\d+) builds[^\n]*", re.sub(r"\x1b\[[0-9;]*m", "", p.stdout))
            rec["summary_line"] = sm.group(0) if sm else None
            print(json.dumps(rec), flush=True)
            resf.write(json.dumps(rec) + "\n")
            resf.flush()


if __name__ == "__main__":
    main()
