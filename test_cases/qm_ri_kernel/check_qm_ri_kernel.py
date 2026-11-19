#!/usr/bin/env python3
"""-qm.ri_kernel classic|blocked: the blocked CPU RI-JK J/K loop against the classic one. Claude Generated (Nov 2026).

Both kernels form the same J and K from the stored packed FP64 tensor in a different order of operations
(qm_ri.cpp, RIJK::build and RIJK::buildStoredBlocked; docs/QM_RI_KERNEL_2026-11.md). Modes (--check):
  default   no flag vs -qm.ri_kernel blocked -qm.ri_schedule dynamic: every printed SCF line and E_elec identical (the
            default is the blocked kernel with the dynamic schedule since Nov 8 2026), the log names "kernel blocked,
            schedule dynamic", E vs PySCF (test_cases/qm_ri/reference.json) <= 1e-8 Eh.
  static    -qm.ri_schedule static vs dynamic (blocked kernel, 4 threads): |dE| <= --tol, first-build max|dJ|, max|dK|
            <= --tol-jk from the static run's own kernel check line (CURCUMA_QM_RI_KERNEL_CHECK=1, vs classic); the
            log names "schedule static"; -qm.ri_schedule foo fails loud.
  guess     -qm.scf_guess_idempotent auto (default with RI-JK) vs false: |dE| <= --tol (same fixed point, another SCF
            path), the verbosity-3 log of the default run names the idempotent projection, the false run does not.
  energy    blocked vs classic: |dE| <= --tol (1e-10 Eh at scf_threshold 1e-10); CURCUMA_QM_RI_KERNEL_CHECK=1 line of the
            first build: max|dJ|, max|dK| <= --tol-jk (1e-11); the log names "kernel blocked"; E vs PySCF <= 1e-8.
  gradient  -gradient -dump_gradient: blocked vs classic max|dg| <= --tol-grad (1e-9 Eh/Bohr), blocked vs the PySCF DF
            gradient (test_cases/qm_ri/reference_grad.json) <= 5e-10 Eh/Bohr.
  repeat    blocked twice at 4 threads: SCF lines, E_elec and the gradient file identical (bitwise reproducible).
  threads   blocked at --threads (e.g. 1, 3, 8) vs blocked at 4: |dE| <= --tol, max|dg| <= --tol-grad.
  fd        root CLAUDE.md finite-difference gate of the assembled surface: -sp -gradient -dump_gradient with -qm.ri jk
            -qm.ri_kernel blocked vs the four-point central difference of the -sp energies (the dump file's energy
            line, 17 digits), all coordinates, h = 1e-3 Angstrom, tol 1e-7 Eh/Bohr (the two-point difference has an
            O(h^2) error of 1.1e-6 Eh/Bohr at this h for both kernels, 2.7e-7 at h/2).
  unknown   -qm.ri_kernel foo must fail loud (non-zero exit, message), never run.
  fitsolve  -qm.ri_fit_solve skip|compact|all (setup solve B = L^-1 T, docs/QM_RI_SETUP_2026-11.md) on a generated chain of
            120 He atoms 10 Angstrom apart (n = 600: packed columns of distant pairs are exactly zero and fill whole
            256-column chunks): skip == all in every SCF line and in the first-build J/K hash
            (CURCUMA_QM_RI_KERNEL_HASH=1), the default (must report "compact", the default since Nov 19 2026) == compact
            in the same two, skip solves fewer columns than all, compact fewer than skip, |E compact - E all| <= --tol;
            on --mol: skip SCF lines == all, default == compact; -qm.ri_fit_solve foo fails loud.
Plain python3 (no numpy).
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--mol", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--tol", type=float, default=1e-10)
ap.add_argument("--tol-jk", type=float, default=1e-11)
ap.add_argument("--tol-grad", type=float, default=1e-9)
ap.add_argument("--threads", default="1")
ap.add_argument("--kernel", default="blocked", help="--check fd: kernel under test")
ap.add_argument("--h", type=float, default=1.0e-3, help="--check fd: step (Angstrom)")
a = ap.parse_args()

HERE = os.path.dirname(os.path.abspath(__file__))
RI = os.path.join(HERE, "..", "qm_ri")
ref = json.load(open(os.path.join(RI, "reference.json")))[a.mol]
xyz = os.path.join(RI, ref["xyz"])
BOHR = 0.529177210903  # -dump_gradient writes Eh/Angstrom
HF = ["-method", "hf", "-qm.ri", "jk", "-qm.scf_threshold", "1e-10", "-verbosity", "2", "-no_bmt"]


def run(args, threads=4, env=None, geom=None, cwd=None):
    cmd = [a.curcuma, "-sp", geom or xyz] + HF + ["-qm.threads", str(threads)] + args
    e = dict(os.environ)
    if env:
        e.update(env)
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, env=e, cwd=cwd)
    return out.returncode, re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)


def need(rc, txt, what):
    if rc != 0:
        print(txt[-3000:])
        sys.exit(f"{what}: curcuma exited with {rc}")


def energy(txt):
    ee = re.search(r"E_elec: (-?\d+\.\d+) Eh", txt)
    en = re.search(r"E_nn\s*: (-?\d+\.\d+) Eh", txt)
    if not ee or not en:
        print(txt[-3000:])
        sys.exit("no E_elec / E_nn in the output")
    return float(ee.group(1)) + float(en.group(1))


def scf_lines(txt):
    return [l for l in txt.splitlines() if "SCF iter" in l or "E_elec:" in l]


def read_dump(path):
    e, g = None, []
    for line in open(path):
        if line.startswith("# energy"):
            e = float(line.split()[2])
        elif not line.startswith("#") and line.strip():
            g += [float(x) * BOHR for x in line.split()]
    return e, g


def gradient(args, threads=4, geom=None):
    with tempfile.TemporaryDirectory() as tmp:
        dump = os.path.join(tmp, "g.txt")
        rc, txt = run(args + ["-gradient", "-dump_gradient", dump], threads=threads, geom=geom, cwd=tmp)
        need(rc, txt, "gradient run")
        if not os.path.exists(dump):
            sys.exit("no gradient file")
        raw = open(dump).read()
        e, g = read_dump(dump)
    return e, g, raw, txt


BLOCKED = ["-qm.ri_kernel", "blocked"]

if a.check == "fitsolve":
    # Claude Generated (Nov 2026)
    def cols(txt):
        m = re.search(r"-qm\.ri_fit_solve (\w+): (\d+) of (\d+) columns", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no -qm.ri_fit_solve statistics in the RI setup line")
        return m.group(1), int(m.group(2)), int(m.group(3))

    def khash(txt):
        m = re.search(r"QM RI kernel hash: (.*)", txt)
        if not m:
            print(txt[-3000:])
            sys.exit("no kernel hash line")
        return m.group(1).strip()

    with tempfile.TemporaryDirectory() as tmp:
        chain = os.path.join(tmp, "he120.xyz")
        with open(chain, "w") as f:
            f.write("120\nHe chain, 10 Angstrom spacing (generated by check_qm_ri_kernel.py)\n")
            for i in range(120):
                f.write(f"He {10.0 * i:.6f} 0.0 0.0\n")
        res = {}
        for mode in ("default", "skip", "all", "compact"):
            rc, txt = run([] if mode == "default" else ["-qm.ri_fit_solve", mode], env={"CURCUMA_QM_RI_KERNEL_HASH": "1"}, geom=chain, cwd=tmp)
            need(rc, txt, f"He chain, {mode}")
            res[mode] = (scf_lines(txt), khash(txt), cols(txt), energy(txt))
    d_name, d_cols, total = res["default"][2]
    s_cols, c_cols = res["skip"][2][1], res["compact"][2][1]
    # skip == all bitwise (same dtrsm calls on the same data); default == compact bitwise (the default IS compact)
    same = res["skip"][0] == res["all"][0] and res["skip"][1] == res["all"][1] and len(res["all"][0]) > 2
    same_dc = res["default"][0] == res["compact"][0] and res["default"][1] == res["compact"][1] and len(res["compact"][0]) > 2
    fewer = d_name == "compact" and d_cols == c_cols and s_cols < res["all"][2][1] == total and 0 < c_cols < s_cols
    dc = res["compact"][3] - res["all"][3]
    mol = {}
    for mode in ("default", "skip", "all", "compact"):
        rc0, t0 = run([] if mode == "default" else ["-qm.ri_fit_solve", mode])
        need(rc0, t0, f"{mode} run")
        mol[mode] = (scf_lines(t0), energy(t0))
    mol_same = mol["skip"][0] == mol["all"][0] and mol["default"][0] == mol["compact"][0] and len(mol["all"][0]) > 2
    mol_dc = mol["compact"][1] - mol["all"][1]
    rc2, t2 = run(["-qm.ri_fit_solve", "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_fit_solve" in t2
    ok = same and same_dc and fewer and abs(dc) <= a.tol and mol_same and abs(mol_dc) <= a.tol and loud
    print(f"He120 chain: skip vs all SCF lines and J/K hash {'identical' if same else 'DIFFER'}, default vs compact "
          f"{'identical' if same_dc else 'DIFFER'}; columns solved all {res['all'][2][1]}, skip {s_cols}, compact {c_cols}, default "
          f"({d_name}) {d_cols} of {total} ({'ok' if fewer else 'WRONG'}); E compact - all {dc:+.2e} (tol {a.tol:.0e}); {a.mol}: "
          f"skip vs all and default vs compact SCF lines {'identical' if mol_same else 'DIFFER'}, E compact - all {mol_dc:+.2e}; "
          f"unknown name {'fails loud' if loud else 'NOT REJECTED'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "default":
    rc0, t0 = run([])
    need(rc0, t0, "default run")
    rc1, t1 = run(BLOCKED + ["-qm.ri_schedule", "dynamic"])
    need(rc1, t1, "blocked/dynamic run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    marker = "kernel blocked, schedule dynamic" in t0 and "kernel blocked, schedule dynamic" in t1
    dp = energy(t0) - ref["pyscf"]["jk"]
    ok = same and marker and abs(dp) <= 1e-8
    print(f"{a.mol}: default and -qm.ri_kernel blocked -qm.ri_schedule dynamic SCF lines {'identical' if same else 'DIFFER'} "
          f"({len(scf_lines(t0))} lines), marker {'found' if marker else 'MISSING'}, E - PySCF {dp:+.2e}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "static":
    rc0, t0 = run(BLOCKED + ["-qm.ri_schedule", "dynamic"])
    need(rc0, t0, "dynamic run")
    rc1, t1 = run(BLOCKED + ["-qm.ri_schedule", "static"], env={"CURCUMA_QM_RI_KERNEL_CHECK": "1"})
    need(rc1, t1, "static run")
    m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", t1)
    if not m or "schedule static" not in t1:
        print(t1[-3000:])
        sys.exit("static schedule did not run (no check line / no 'schedule static' in the build statistics)")
    dJ, dK = float(m.group(4)), float(m.group(5))
    d = energy(t1) - energy(t0)
    rc2, t2 = run(BLOCKED + ["-qm.ri_schedule", "foo"])
    loud = rc2 != 0 and "unknown -qm.ri_schedule" in t2
    ok = abs(d) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk and loud
    print(f"{a.mol}: E static - dynamic {d:+.2e} (tol {a.tol:.0e}); static first build vs classic max|dJ|={dJ:.2e} max|dK|={dK:.2e} "
          f"(tol {a.tol_jk:.0e}); unknown schedule {'fails loud' if loud else 'NOT REJECTED'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "guess":
    rc0, t0 = run(["-verbosity", "3"])
    need(rc0, t0, "default run")
    rc1, t1 = run(["-qm.scf_guess_idempotent", "false", "-verbosity", "3"])
    need(rc1, t1, "scf_guess_idempotent false run")
    d = energy(t1) - energy(t0)
    marker = "idempotent projection" in t0 and "idempotent projection" not in t1
    ok = abs(d) <= a.tol and marker
    print(f"{a.mol}: E (idempotent guess off) - E (default) {d:+.2e} (tol {a.tol:.0e}); projection logged {'in the default run only' if marker else 'WRONG'}; "
          f"iterations {len([l for l in scf_lines(t0) if 'SCF iter' in l])} vs {len([l for l in scf_lines(t1) if 'SCF iter' in l])}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "energy":
    rc0, t0 = run(["-qm.ri_kernel", "classic"])
    need(rc0, t0, "classic run")
    rc1, t1 = run(BLOCKED, env={"CURCUMA_QM_RI_KERNEL_CHECK": "1"})
    need(rc1, t1, "blocked run")
    m = re.search(r"QM RI kernel check: n=(\d+) nfit=(\d+) r=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", t1)
    if not m or "kernel blocked" not in t1:
        print(t1[-3000:])
        sys.exit("blocked kernel did not run (no check line / no 'kernel blocked' in the build statistics)")
    dJ, dK = float(m.group(4)), float(m.group(5))
    e0, e1 = energy(t0), energy(t1)
    d, dp = e1 - e0, e1 - ref["pyscf"]["jk"]
    ok = abs(d) <= a.tol and dJ <= a.tol_jk and dK <= a.tol_jk and abs(dp) <= 1e-8
    print(f"{a.mol} (n={m.group(1)}, nfit={m.group(2)}, r={m.group(3)}): first build max|dJ|={dJ:.2e} max|dK|={dK:.2e} "
          f"(tol {a.tol_jk:.0e}); E blocked - classic {d:+.2e} (tol {a.tol:.0e}); E - PySCF {dp:+.2e}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient":
    gref = json.load(open(os.path.join(RI, "reference_grad.json")))["cases"][a.mol]["jk"]
    _, g0, _, _ = gradient(["-qm.ri_kernel", "classic"])
    _, g1, _, t1 = gradient(BLOCKED)
    if "kernel blocked" not in t1:
        sys.exit("blocked kernel did not run")
    d = max(abs(x - y) for x, y in zip(g0, g1))
    dp = max(abs(x - y) for x, y in zip(g1, gref["gradient"]))
    ok = d <= a.tol_grad and dp <= 5e-10 and len(g1) == len(gref["gradient"])
    print(f"{a.mol}: gradient blocked - classic max {d:.2e} Eh/Bohr (tol {a.tol_grad:.0e}), blocked - PySCF {dp:.2e} (tol 5e-10)  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    _, _, r0, t0 = gradient(BLOCKED)
    _, _, r1, t1 = gradient(BLOCKED)
    same = scf_lines(t0) == scf_lines(t1) and r0 == r1 and "kernel blocked" in t0
    print(f"{a.mol}: blocked at 4 threads twice: SCF lines and gradient file {'identical' if same else 'DIFFER'}  "
          f"{'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "threads":
    e4, g4, _, _ = gradient(BLOCKED, threads=4)
    worst_e, worst_g = 0.0, 0.0
    for t in a.threads.split(","):
        e, g, _, txt = gradient(BLOCKED, threads=int(t))
        if "kernel blocked" not in txt:
            sys.exit("blocked kernel did not run")
        worst_e = max(worst_e, abs(e - e4))
        worst_g = max(worst_g, max(abs(x - y) for x, y in zip(g, g4)))
    ok = worst_e <= a.tol and worst_g <= a.tol_grad
    print(f"{a.mol}: blocked at threads {a.threads} vs 4: max|dE| {worst_e:.2e} (tol {a.tol:.0e}), max|dg| {worst_g:.2e} "
          f"(tol {a.tol_grad:.0e})  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "fd":
    lines = open(xyz).read().splitlines()
    nat = int(lines[0])
    atoms = [l.split() for l in lines[2:2 + nat]]
    el = [x[0] for x in atoms]
    X = [[float(v) for v in x[1:4]] for x in atoms]
    KER = ["-qm.ri_kernel", a.kernel]
    _, g, _, txt = gradient(KER)
    if a.kernel == "blocked" and "kernel blocked" not in txt:
        sys.exit("blocked kernel did not run")
    h = a.h  # Angstrom
    worst = 0.0
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(nat):
            for k in range(3):
                ep = []
                for s in (2, 1, -1, -2):
                    Y = [row[:] for row in X]
                    Y[i][k] += s * h
                    p = os.path.join(tmp, f"d{i}_{k}_{s + 2}.xyz")
                    with open(p, "w") as f:
                        f.write(f"{nat}\n\n" + "".join(f"{el[j]} {Y[j][0]:.12f} {Y[j][1]:.12f} {Y[j][2]:.12f}\n" for j in range(nat)))
                    e, _, _, _ = gradient(KER, geom=p)
                    ep.append(e)
                fd = (-ep[0] + 8 * ep[1] - 8 * ep[2] + ep[3]) / (12 * h) * BOHR  # four-point stencil, O(h^4); Eh/Bohr
                worst = max(worst, abs(fd - g[3 * i + k]))
    ok = worst <= 1e-7
    print(f"{a.mol}: -qm.ri_kernel {a.kernel} analytic gradient vs four-point central FD of the -sp energies (h = {h} A): max {worst:.2e} Eh/Bohr "
          f"(tol 1e-7)  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "unknown":
    rc, txt = run(["-qm.ri_kernel", "foo"])
    msg = "unknown -qm.ri_kernel" in txt
    print(f"exit code {rc}, message {'found' if msg else 'missing'}")
    sys.exit(0 if (rc != 0 and msg) else 1)

sys.exit("unknown --check " + a.check)
