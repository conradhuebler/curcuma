#!/usr/bin/env python3
"""-qm.ri_sparse_threshold: the sparse fitted RI-JK tensor against the dense one. Claude Generated (Nov 2026).

The option keeps the Cholesky-fitted tensor B only in the tiles (aux atom, orbital tile, orbital tile) whose largest |B|
exceeds the threshold (qm_ri.cpp section 4c, docs/QM_RI_SPARSE_2026-11.md). It is an approximation; 0 (default) is the
dense code. Modes (--check):
  default    no flag vs -qm.ri_sparse_threshold 0: every printed SCF line identical, no "sparse" in the log.
  energy     --thr (default 1e-10) vs dense: |dE| <= --tol (1e-7 Eh); the build line names the sparse tensor and its
             stored fraction; --need-drop: the fraction must be below 100 % (tiles were dropped, the test is not vacuous).
  keepall    threshold 1e-300 (every tile kept) vs dense: |dE| <= 1e-10 (same mathematics, other summation order).
  repeat     sparse at 4 threads twice: SCF lines identical (bitwise reproducible for a fixed thread count).
  threads    sparse at --threads (e.g. 1, 3, 8) vs 4: |dE| <= 1e-10.
  curve      thresholds 1e-6 ... 1e-10: stored fraction non-increasing as the threshold falls (monotone), |dE| at the two
             smallest thresholds <= --tol; prints the curve.
  gradient   -gradient with the option on must fail loud and name the option (no gradient of another energy).
  invalid    the option with -qm.ri_metric eigen, with -qm.ri_storage batched and a negative value must fail loud.
Plain python3 (no numpy).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--thr", default="1e-10")
ap.add_argument("--tol", type=float, default=1e-7)
ap.add_argument("--threads", default="1,3,8")
ap.add_argument("--need-drop", action="store_true")
a = ap.parse_args()

HF = ["-method", "hf", "-qm.basis", a.basis, "-qm.ri", "jk", "-qm.scf_threshold", "1e-10", "-verbosity", "2", "-no_bmt"]
NAME = os.path.basename(a.xyz)


# one row of the SCF table (qm_scf_print.h) without its time column. Claude Generated (Dec 2026)
SCF_ROW = re.compile(r"\s\d+\s+-?\d+\.\d{10}(?:\s+\d\.\d\de[+-]\d+){3}")


def scf_rows(txt):
    return [m.group() for m in map(SCF_ROW.search, txt.splitlines()) if m]


def run(args, threads=4):
    with tempfile.TemporaryDirectory() as tmp:  # own directory: no caches next to the library file
        geom = os.path.join(tmp, "mol.xyz")
        shutil.copy(a.xyz, geom)
        cmd = [a.curcuma, "-sp", geom] + HF + ["-qm.threads", str(threads)] + args
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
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
    return scf_rows(txt) + [l for l in txt.splitlines() if "E_elec:" in l]


def fraction(txt):
    m = re.search(r"sparse tensor \(threshold \S+, ([0-9.]+) % of the dense tensor stored\)", txt)
    if not m:
        print(txt[-3000:])
        sys.exit("the sparse path did not run (no 'sparse tensor' in the RI build line)")
    return float(m.group(1))


SP = lambda t: ["-qm.ri_sparse_threshold", str(t)]

if a.check == "default":
    rc0, t0 = run([])
    need(rc0, t0, "default run")
    rc1, t1 = run(SP(0))
    need(rc1, t1, "threshold 0 run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    clean = all(k not in t for t in (t0, t1) for k in ("stored sparse", "sparse tensor"))  # the command echo names the flag
    ok = same and clean
    print(f"{NAME}: default and -qm.ri_sparse_threshold 0 SCF lines {'identical' if same else 'DIFFER'} ({len(scf_lines(t0))} lines), "
          f"sparse path {'not run' if clean else 'RAN'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check in ("energy", "keepall"):
    thr = "1e-300" if a.check == "keepall" else a.thr
    tol = 1e-10 if a.check == "keepall" else a.tol
    rc0, t0 = run([])
    need(rc0, t0, "dense run")
    rc1, t1 = run(SP(thr))
    need(rc1, t1, "sparse run")
    f = fraction(t1)
    d = energy(t1) - energy(t0)
    ok = abs(d) <= tol and (f < 100.0 or not a.need_drop)
    print(f"{NAME}: threshold {thr}: stored {f:.2f} % of the dense tensor, E sparse - dense {d:+.3e} Eh (tol {tol:.0e})"
          f"{', tiles dropped required' if a.need_drop else ''}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    rc0, t0 = run(SP(a.thr))
    need(rc0, t0, "first run")
    rc1, t1 = run(SP(a.thr))
    need(rc1, t1, "second run")
    fraction(t0)
    same = scf_lines(t0) == scf_lines(t1)
    print(f"{NAME}: sparse at 4 threads twice: SCF lines {'identical' if same else 'DIFFER'}  {'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "threads":
    rc, t4 = run(SP(a.thr), threads=4)
    need(rc, t4, "4 threads")
    e4, worst = energy(t4), 0.0
    for t in a.threads.split(","):
        rc, txt = run(SP(a.thr), threads=int(t))
        need(rc, txt, f"{t} threads")
        fraction(txt)
        worst = max(worst, abs(energy(txt) - e4))
    ok = worst <= 1e-10
    print(f"{NAME}: sparse at threads {a.threads} vs 4: max|dE| {worst:.2e} (tol 1e-10)  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "curve":
    rc0, t0 = run([])
    need(rc0, t0, "dense run")
    e0 = energy(t0)
    thrs = ["1e-6", "1e-7", "1e-8", "1e-9", "1e-10"]  # 1e-4 does not converge for PEO8, 1e-5 collapses C16H34/TZVP (docs)
    rows = []
    for t in thrs:
        rc, txt = run(SP(t))
        need(rc, txt, f"threshold {t}")
        rows.append((t, fraction(txt), energy(txt) - e0))
    mono = all(rows[i + 1][1] >= rows[i][1] for i in range(len(rows) - 1))
    tail = all(abs(r[2]) <= a.tol for r in rows[-2:])
    for t, f, d in rows:
        print(f"  threshold {t:>6}: stored {f:7.2f} %, E - dense {d:+.3e} Eh")
    ok = mono and tail
    print(f"{NAME}: stored fraction {'monotone' if mono else 'NOT MONOTONE'}, |dE| at 1e-9/1e-10 {'<=' if tail else '>'} {a.tol:.0e}  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient":
    with tempfile.TemporaryDirectory() as tmp:
        geom = os.path.join(tmp, "mol.xyz")
        shutil.copy(a.xyz, geom)
        dump = os.path.join(tmp, "g.txt")
        cmd = [a.curcuma, "-sp", geom] + HF + ["-qm.threads", "4", "-gradient", "-dump_gradient", dump] + SP(a.thr)
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
        txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
        has_grad = os.path.exists(dump)
    msg = "ri_sparse_threshold" in txt and "RI gradient not implemented" in txt
    ok = out.returncode != 0 and msg and not has_grad
    print(f"{NAME}: -gradient with the sparse tensor: exit code {out.returncode}, message {'found' if msg else 'missing'}, gradient file "
          f"{'WRITTEN' if has_grad else 'absent'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "invalid":
    cases = [(SP(a.thr) + ["-qm.ri_metric", "eigen"], "needs -qm.ri_metric cholesky"),
             (SP(a.thr) + ["-qm.ri_storage", "batched"], "needs stored storage"),
             (SP(-1), "must be >= 0")]
    ok = True
    for args, text in cases:
        rc, txt = run(args)
        good = rc != 0 and text in txt
        ok = ok and good
        print(f"  {' '.join(args)}: exit code {rc}, message '{text}' {'found' if text in txt else 'missing'}  {'ok' if good else 'FAIL'}")
    sys.exit(0 if ok else 1)

sys.exit("unknown --check " + a.check)
