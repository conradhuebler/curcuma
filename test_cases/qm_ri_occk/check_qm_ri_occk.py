#!/usr/bin/env python3
"""-qm.ri_occ_threshold: occ-RI-K (localised occupied factor, per-(aux atom, orbital) supports) against the dense RI-JK.
Claude Generated (Nov 2026).

The option builds K from a localised factor of P with blocks of the factor and of X^Q = B^Q L below the threshold
dropped (qm_ri.cpp section 4d, docs/QM_RI_OCCK_2026-11.md). It is an approximation, INACTIVE (measured not beneficial,
kept for transparency); 0 (default) is the old code. These tests guard the default, the refusals and the small-system
SVP behaviour only; the documented def2-TZVP SCF failure is not tested. Modes (--check):
  default    no flag vs -qm.ri_occ_threshold 0: every printed SCF line identical, no occ-RI-K in the log.
  energy     --thr vs dense RI-JK: |dE| <= --tol Eh; the occ path must have run, with --need-drop on a K flop fraction
             below 100 % (blocks were dropped, the test is not vacuous).
  repeat     occ-RI-K at 4 threads twice: SCF lines identical (bitwise for a fixed thread count).
  threads    occ-RI-K at --threads vs 4: |dE| <= 1e-9.
  gradient   -gradient with the option on must fail loud naming it.
  invalid    open shell, eigen metric, batched storage, mixed precision, local fit, -qm.ri_qcomp_threshold and a negative
             value must fail loud.
Plain python3 (no numpy).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--thr", default="1e-7")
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


def kfraction(txt):
    m = re.search(r"occ-RI-K threshold \S+: (\d+) of (\d+) builds localised.*?K flops ([0-9.]+) % of dense", txt)
    if not m or int(m.group(1)) == 0:
        print(txt[-3000:])
        sys.exit("the occ-RI-K path did not run (no localised build in the RI statistics line)")
    return float(m.group(3))


OC = lambda t: ["-qm.ri_occ_threshold", str(t)]

if a.check == "default":
    rc0, t0 = run([])
    need(rc0, t0, "default run")
    rc1, t1 = run(OC(0))
    need(rc1, t1, "threshold 0 run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    clean = all("occ-RI-K" not in t for t in (t0, t1))
    ok = same and clean
    print(f"{NAME}: default and -qm.ri_occ_threshold 0 SCF lines {'identical' if same else 'DIFFER'} ({len(scf_lines(t0))} lines), "
          f"occ path {'not run' if clean else 'RAN'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "energy":
    rc0, t0 = run([])
    need(rc0, t0, "dense run")
    rc1, t1 = run(OC(a.thr))
    need(rc1, t1, "occ-RI-K run")
    f = kfraction(t1)
    d = energy(t1) - energy(t0)
    ok = abs(d) <= a.tol and (f < 100.0 or not a.need_drop)
    print(f"{NAME}: threshold {a.thr}: K flops {f:.2f} % of dense, E occ - dense {d:+.3e} Eh (tol {a.tol:.0e})"
          f"{', drop required' if a.need_drop else ''}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    rc0, t0 = run(OC(a.thr))
    need(rc0, t0, "first run")
    rc1, t1 = run(OC(a.thr))
    need(rc1, t1, "second run")
    kfraction(t0)
    same = scf_lines(t0) == scf_lines(t1)
    print(f"{NAME}: occ-RI-K at 4 threads twice: SCF lines {'identical' if same else 'DIFFER'}  {'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "threads":
    rc, t4 = run(OC(a.thr), threads=4)
    need(rc, t4, "4 threads")
    e4, worst = energy(t4), 0.0
    for t in a.threads.split(","):
        rc, txt = run(OC(a.thr), threads=int(t))
        need(rc, txt, f"{t} threads")
        kfraction(txt)
        worst = max(worst, abs(energy(txt) - e4))
    ok = worst <= 1e-9
    print(f"{NAME}: occ-RI-K at threads {a.threads} vs 4: max|dE| {worst:.2e} (tol 1e-9)  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient":
    with tempfile.TemporaryDirectory() as tmp:
        geom = os.path.join(tmp, "mol.xyz")
        shutil.copy(a.xyz, geom)
        dump = os.path.join(tmp, "g.txt")
        cmd = [a.curcuma, "-sp", geom] + HF + ["-qm.threads", "4", "-gradient", "-dump_gradient", dump] + OC(a.thr)
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
        txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
        has_grad = os.path.exists(dump)
    msg = "ri_occ_threshold" in txt and "RI gradient not implemented" in txt
    ok = out.returncode != 0 and msg and not has_grad
    print(f"{NAME}: -gradient with occ-RI-K: exit code {out.returncode}, message {'found' if msg else 'missing'}, gradient file "
          f"{'WRITTEN' if has_grad else 'absent'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "invalid":
    cases = [(OC(a.thr) + ["-qm.ri_metric", "eigen"], "needs -qm.ri_metric cholesky"),
             (OC(a.thr) + ["-qm.ri_storage", "batched"], "needs stored storage"),
             (OC(a.thr) + ["-qm.ri_mixed_precision", "true"], "does not combine with -qm.ri_mixed_precision"),
             (OC(a.thr) + ["-qm.ri_fit_radius", "8"], "does not combine with -qm.ri_fit_radius"),
             (OC(a.thr) + ["-qm.ri_qcomp_threshold", "1e-6"], "does not combine with -qm.ri_occ_threshold"),
             (OC(a.thr) + ["-charge", "1", "-spin", "1"], "closed shell"),
             (OC(-1), "must be >= 0")]
    ok = True
    for args, text in cases:
        rc, txt = run(args)
        good = rc != 0 and text in txt
        ok = ok and good
        print(f"  {' '.join(args)}: exit code {rc}, message '{text}' {'found' if text in txt else 'missing'}  {'ok' if good else 'FAIL'}")
    sys.exit(0 if ok else 1)

sys.exit("unknown --check " + a.check)
