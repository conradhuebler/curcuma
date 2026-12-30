#!/usr/bin/env python3
"""-qm.ri_qcomp_threshold: Q-index compression of the RI-JK tensor against the dense RI-JK. Claude Generated (Nov 2026).

The option projects the stored fitted tensor B onto the eigenvectors of its Gram matrix B W B^T with eigenvalue above
the threshold (qm_ri.cpp section 4e, docs/QM_RI_QCOMP_2026-11.md). It is an approximation, INACTIVE (measured not
beneficial, kept for transparency); 0 (default) is the old code. Modes (--check):
  default    no flag vs -qm.ri_qcomp_threshold 0: every printed SCF line identical, no compression in the log.
  energy     --thr vs dense RI-JK: |dE| <= --tol Eh; the setup line must name the compression, with --need-drop fewer
             rows kept than the aux set has (the test is not vacuous).
  keepall    threshold 1e-300 (every row kept, B rotated by an orthogonal U) vs dense: |dE| <= 1e-10.
  repeat     compression at 4 threads twice: SCF lines identical (bitwise for a fixed thread count).
  noreuse    ri-mp2 with -qm.ri jk and the option: the correlation part must not reuse the compressed SCF tensor.
  gradient   -gradient with the option on must fail loud naming it.
  invalid    open shell, eigen metric, batched storage, mixed precision, local fit, -qm.ri_occ_threshold,
             -qm.ri_sparse_threshold and a negative value must fail loud.
Plain python3 (no numpy).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--check", required=True)
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--thr", default="1e-5")
ap.add_argument("--tol", type=float, default=1e-7)
ap.add_argument("--need-drop", action="store_true")
a = ap.parse_args()

HF = ["-qm.basis", a.basis, "-qm.ri", "jk", "-qm.scf_threshold", "1e-10", "-verbosity", "2", "-no_bmt"]
NAME = os.path.basename(a.xyz)


# one row of the SCF table (qm_scf_print.h) without its time column. Claude Generated (Dec 2026)
SCF_ROW = re.compile(r"\s\d+\s+-?\d+\.\d{10}(?:\s+\d\.\d\de[+-]\d+){3}")


def scf_rows(txt):
    return [m.group() for m in map(SCF_ROW.search, txt.splitlines()) if m]


def run(args, threads=4, method="hf"):
    with tempfile.TemporaryDirectory() as tmp:  # own directory: no caches next to the library file
        geom = os.path.join(tmp, "mol.xyz")
        shutil.copy(a.xyz, geom)
        cmd = [a.curcuma, "-sp", geom, "-method", method] + HF + ["-qm.threads", str(threads)] + args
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


def rows(txt):
    m = re.search(r"Q-index compression \(threshold \S+, INACTIVE experiment\): (\d+) of (\d+) fit rows kept", txt)
    if not m:
        print(txt[-3000:])
        sys.exit("the compression did not run (no Q-index compression in the RI setup line)")
    return int(m.group(1)), int(m.group(2))


QC = lambda t: ["-qm.ri_qcomp_threshold", str(t)]

if a.check == "default":
    rc0, t0 = run([])
    need(rc0, t0, "default run")
    rc1, t1 = run(QC(0))
    need(rc1, t1, "threshold 0 run")
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    clean = all("Q-index compression" not in t for t in (t0, t1))
    ok = same and clean
    print(f"{NAME}: default and -qm.ri_qcomp_threshold 0 SCF lines {'identical' if same else 'DIFFER'} ({len(scf_lines(t0))} lines), "
          f"compression {'not run' if clean else 'RAN'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check in ("energy", "keepall"):
    thr, tol = (a.thr, a.tol) if a.check == "energy" else ("1e-300", 1e-10)
    rc0, t0 = run([])
    need(rc0, t0, "dense run")
    rc1, t1 = run(QC(thr))
    need(rc1, t1, "compressed run")
    k, n = rows(t1)
    d = energy(t1) - energy(t0)
    drop_ok = (k < n) if a.need_drop else True
    if a.check == "keepall":
        drop_ok = k == n
    ok = abs(d) <= tol and drop_ok
    print(f"{NAME}: threshold {thr}: {k} of {n} rows kept, E qcomp - dense {d:+.3e} Eh (tol {tol:.0e})"
          f"{', drop required' if a.need_drop else ''}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "repeat":
    rc0, t0 = run(QC(a.thr))
    need(rc0, t0, "first run")
    rc1, t1 = run(QC(a.thr))
    need(rc1, t1, "second run")
    rows(t0)
    same = scf_lines(t0) == scf_lines(t1) and len(scf_lines(t0)) > 2
    print(f"{NAME}: compression at 4 threads twice: SCF lines {'identical' if same else 'DIFFER'}  {'ok' if same else 'FAIL'}")
    sys.exit(0 if same else 1)

if a.check == "noreuse":
    rc, txt = run(QC(a.thr), method="ri-mp2")
    need(rc, txt, "ri-mp2 run")
    rows(txt)
    reused = "RI tensor of the SCF reused" in txt
    own = "own RI setup" in txt
    ok = own and not reused
    print(f"{NAME}: ri-mp2 with compression: SCF tensor {'REUSED' if reused else 'not reused'}, own setup "
          f"{'found' if own else 'missing'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient":
    with tempfile.TemporaryDirectory() as tmp:
        geom = os.path.join(tmp, "mol.xyz")
        shutil.copy(a.xyz, geom)
        dump = os.path.join(tmp, "g.txt")
        cmd = [a.curcuma, "-sp", geom, "-method", "hf"] + HF + ["-qm.threads", "4", "-gradient", "-dump_gradient", dump] + QC(a.thr)
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
        txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
        has_grad = os.path.exists(dump)
    msg = "ri_qcomp_threshold" in txt and "RI gradient not implemented" in txt
    ok = out.returncode != 0 and msg and not has_grad
    print(f"{NAME}: -gradient with compression: exit code {out.returncode}, message {'found' if msg else 'missing'}, gradient file "
          f"{'WRITTEN' if has_grad else 'absent'}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "invalid":
    cases = [(QC(a.thr) + ["-qm.ri_metric", "eigen"], "needs -qm.ri_metric cholesky"),
             (QC(a.thr) + ["-qm.ri_storage", "batched"], "needs stored storage"),
             (QC(a.thr) + ["-qm.ri_mixed_precision", "true"], "does not combine with -qm.ri_mixed_precision"),
             (QC(a.thr) + ["-qm.ri_fit_radius", "8"], "does not combine with -qm.ri_fit_radius"),
             (QC(a.thr) + ["-qm.ri_occ_threshold", "1e-6"], "does not combine with -qm.ri_occ_threshold"),
             (QC(a.thr) + ["-qm.ri_sparse_threshold", "1e-10"], "does not combine with -qm.ri_sparse_threshold"),
             (QC(a.thr) + ["-charge", "1", "-spin", "1"], "refused for open shell"),
             (QC(-1), "must be >= 0")]
    ok = True
    for args, text in cases:
        rc, txt = run(args)
        good = rc != 0 and text in txt
        ok = ok and good
        print(f"  {' '.join(args)}: exit code {rc}, message '{text}' {'found' if text in txt else 'missing'}  {'ok' if good else 'FAIL'}")
    sys.exit(0 if ok else 1)

sys.exit("unknown --check " + a.check)
