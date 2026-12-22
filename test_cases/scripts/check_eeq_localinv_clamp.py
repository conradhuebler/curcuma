#!/usr/bin/env python3
"""Claude Generated (Dec 2026): row-sum clamp of the local inverse (EEQ projected PCG, CPU), eeq_localinv_clamp.

AI-generated, machine-tested; human production testing pending. Uses only the curcuma binary and two hydrogen-terminated
diamond nanocrystals that this script generates (one fragment, compact 3D; 235 and 741 atoms, unrelaxed: only A matters).
With R/R_ext = 6/8 bohr the truncated local inverse G is not positive definite there (docs/EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md):
  235 atoms: the CG finds G indefinite (rz <= 0 or pAp <= 0); 741 atoms: the build rejects S = C G C^T.
Checks
  1. WITHOUT THE CLAMP (-eeq_solver.eeq_localinv_clamp false) both runs fall back to Jacobi with the old warnings.
  2. WITH THE CLAMP (default) neither warns, the Phase-2 solve runs on localinv with clamped=1 in at most 15 iterations
     (Jacobi needs 34 and 47), and the energy equals the exact Schur-Cholesky energy within 1e-8 Eh.
  3. A working setting (8/10 on the 235 atoms) is not touched: clamp on and off give identical PPCG lines and energy, clamped=0.
  4. THREADS - SP with the clamp at 1 and 4 threads: same energy (printed precision) and same iteration counts.
  5. MD - 3 fs (6 steps) with eeq_localinv_rebuild_bohr 0 (a new G every step; after the first repair every build is clamped at once):
     no warning, every solve clamped=1, two runs give bit-identical per-step charges, charges equal the diag MD within 1e-8 e.
The warning test matches "preconditioner rejected", not "rejected": the revgfnff MD end line "EEQ Phase-2 rejected
solves: 0" contains the bare word (merge of devel into revgfnff, Dec 22, 2026).
Usage: check_eeq_localinv_clamp.py CURCUMA_BINARY
"""
import json, os, re, shutil, subprocess, sys, tempfile

from diamond_generator import diamond, write_xyz

curcuma = sys.argv[1]
ANSI = re.compile(r"\x1b\[[0-9;]*m")
failed = 0


def check(ok, what):
    global failed
    print(("  PASS  " if ok else "  FAIL  ") + what)
    failed += 0 if ok else 1


D6, D9 = diamond(6.0), diamond(9.0)
check(len(D6) == 235 and len(D9) == 741, f"generated crystals: {len(D6)} and {len(D9)} atoms (expected 235 and 741)")
W = tempfile.mkdtemp(prefix="curcuma_clamp_")
for name, atoms in (("d6", D6), ("d9", D9)):
    write_xyz(os.path.join(W, name + ".xyz"), atoms, name)


def run(mode, name, extra, threads=4):
    """Fresh directory per run (no topology cache). Returns rc, log, energy (full precision), PPCG lines, per-step charges."""
    d = tempfile.mkdtemp(prefix="curcuma_clamp_run_")
    try:
        shutil.copy(os.path.join(W, name + ".xyz"), os.path.join(d, "m.xyz"))
        env = dict(os.environ)
        cmd = [curcuma, "-" + mode, "m.xyz", "-method", "gfnff", "-no_bmt", "-threads", str(threads), "-verbosity", "1",
               "-gfnff.cache_topology", "false", "-eeq_solver.solve_method", "ppcg", "-gfnff.dev_ppcg_iters", "true"]
        if mode == "sp":
            cmd += ["-dump_gradient", "grad.txt"]
        else:
            cmd += ["-md.max_time", "3", "-md.time_step", "0.5", "-md.md_diagnostics", "true", "-md.print_frequency", "1", "-md.dump_frequency", "1",
                    "-md.write_restart_frequency", "-1", "-md.seed", "7"]
        p = subprocess.run(cmd + extra, cwd=d, capture_output=True, text=True, timeout=600, env=env)
        log = ANSI.sub("", p.stdout + p.stderr)
        e = None
        g = os.path.join(d, "grad.txt")
        if os.path.exists(g):
            m = re.search(r"# energy (-?\d+\.\d+)", open(g).read())
            e = float(m.group(1)) if m else None
        q = []
        fn = os.path.join(d, "m.diag.jsonl")
        if os.path.exists(fn):
            q = [json.loads(l)["charges"] for l in open(fn) if l.strip()]
        return p.returncode, log, e, [l for l in log.splitlines() if l.startswith("PPCG")], q
    finally:
        shutil.rmtree(d, ignore_errors=True)


def it(line):
    return int(re.search(r"iters=(\d+)", line).group(1))


def li_lines(pp):
    return [l for l in pp if "precond=localinv" in l]


R68 = ["-eeq_solver.eeq_localinv_radius_bohr", "6", "-eeq_solver.eeq_localinv_ext_bohr", "8"]
NOCLAMP = ["-eeq_solver.eeq_localinv_clamp", "false"]
for name, jacobi, warn in (("d6", 34, "unusable (indefinite in the CG"), ("d9", 47, "rejected (S = C G C^T is not positive definite)")):
    rc_c, _, e_c, _, _ = run("sp", name, ["-eeq_solver.solve_method", "cholesky"])
    rc_n, log_n, e_n, pp_n, _ = run("sp", name, R68 + NOCLAMP)
    check(rc_n == 0 and warn in log_n and not li_lines(pp_n), f"{name} 6/8 without the clamp: {warn.split(' (')[0]}, solves on Jacobi")
    rc_y, log_y, e_y, pp_y, _ = run("sp", name, R68)
    ph2 = li_lines(pp_y)
    check(rc_y == 0 and "unusable" not in log_y and "preconditioner rejected" not in log_y and ph2 and all("clamped=1" in l for l in ph2) and max(it(l) for l in ph2) <= 15,
          f"{name} 6/8 with the clamp: no warning, localinv with clamped=1 in {[it(l) for l in ph2]} iterations (Jacobi {jacobi})")
    check(e_c is not None and e_y is not None and abs(e_y - e_c) < 1e-8, f"{name} 6/8 with the clamp: energy = Schur-Cholesky to 1e-8 Eh ({(e_y or 0) - (e_c or 0):+.2e})")

# 3. a working setting is not touched
rc_a, log_a, e_a, pp_a, _ = run("sp", "d6", [])
rc_b, log_b, e_b, pp_b, _ = run("sp", "d6", NOCLAMP)
strip = lambda pp: [re.sub(r"build_ms=\S+ blocks_ms=\S+ check_ms=\S+ ", "", l) for l in pp]
check(rc_a == 0 and rc_b == 0 and li_lines(pp_a) and e_a == e_b and strip(pp_a) == strip(pp_b) and all("clamped=0" in l for l in pp_a),
      "8/10 on 235 atoms: clamp on and off give identical PPCG lines and energy, clamped=0")

# 4. threads
r1 = run("sp", "d6", R68, threads=1)
r4 = run("sp", "d6", R68, threads=4)
check(r1[0] == 0 and r4[0] == 0 and r1[2] is not None and abs(r1[2] - r4[2]) < 1e-9 and [it(l) for l in r1[3]] == [it(l) for l in r4[3]],
      f"clamped SP at 1 and 4 threads: energy {r1[2]} vs {r4[2]}, iterations {[it(l) for l in r1[3]]} vs {[it(l) for l in r4[3]]}")

# 5. MD
MDX = R68 + ["-eeq_solver.eeq_localinv_rebuild_bohr", "0"]
rc_1, log_1, _, pp_1, q_1 = run("md", "d6", MDX)
rc_2, _, _, _, q_2 = run("md", "d6", MDX)
rc_d, _, _, _, q_d = run("md", "d6", ["-eeq_solver.eeq_ppcg_precond", "diag"])
md_li = li_lines(pp_1)
check(rc_1 == 0 and "unusable" not in log_1 and "preconditioner rejected" not in log_1 and len(md_li) >= 5 and all("clamped=1" in l for l in md_li),
      f"MD: {len(md_li)} solves on localinv, all clamped=1, no warning")
check(rc_2 == 0 and len(q_1) >= 5 and q_1 == q_2, f"MD: two runs give bit-identical charges ({len(q_1)} steps)")
n = min(len(q_1), len(q_d))
dq = max((abs(a - b) for i in range(n) for a, b in zip(q_1[i], q_d[i])), default=1.0)
check(rc_d == 0 and n >= 5 and dq < 1e-8, f"MD: charges equal the diag MD within 1e-8 e (max |dq| = {dq:.2e}, {n} steps)")

shutil.rmtree(W, ignore_errors=True)
print(f"{failed} check(s) failed" if failed else "all checks passed")
sys.exit(1 if failed else 0)
