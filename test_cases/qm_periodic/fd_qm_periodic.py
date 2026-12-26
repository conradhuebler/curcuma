#!/usr/bin/env python3
"""FD gate of the periodic native HF gradient (QM_PERIODIC G1): the fully assembled surface.

-sp -dump_gradient (analytic, Eh/Angstrom) vs central differences of -sp energies (17 digits from the -dump_gradient
header, so each displaced point also computes a gradient) with
Cartesian displacements of --h Angstrom, every coordinate of every atom, the cell fixed. Also checks the sum of the
gradient (translation invariance of a periodic energy) and, with --pyscf, nothing else (no PySCF needed here).
  --case <name>   entry of reference.json (geometry and cell)
  --tol           max |analytic - FD| in Eh/Angstrom (default 1e-6)
Claude Generated (Nov 2026). Plain python3.
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--case", required=True)
ap.add_argument("--h", type=float, default=2.5e-4)
ap.add_argument("--tol", type=float, default=1e-6)
ap.add_argument("--method", default="hf")
ap.add_argument("--extra", default="")
ap.add_argument("--ks", default="", help="reference_ks.json: take geometry, method, spin and charge of --case from it (U1)")
a = ap.parse_args()

if a.ks:
    kref = json.load(open(a.ks))[a.case]
    ref = {"atoms": kref["atoms"], "edges": kref["edges"]}
    a.method = kref["method"]
    if kref.get("spin") or kref.get("charge"):
        a.extra += " -spin %d -charge %d -qm.pbc_charged background" % (kref.get("spin", 0), kref.get("charge", 0))
else:
    ref = json.load(open(a.ref))[a.case]
tmp = tempfile.mkdtemp(prefix="qm_pbc_fd_")
TIGHT = ["-qm.scf_threshold", "1e-9", "-qm.scf_energy_threshold", "1e-12", "-qm.scf_gradient_threshold", "1e-8",
         "-qm.scf_gradient_threshold_tight", "1e-8"]


def write(atoms, name):
    p = os.path.join(tmp, name + ".xyz")
    with open(p, "w") as f:
        f.write("%d\nunitcell %.10f %.10f %.10f\n" % (len(atoms), *ref["edges"]))
        for s, (x, y, z) in atoms:
            f.write("%s %.10f %.10f %.10f\n" % (s, x, y, z))
    return p


def run(xyz, extra=None):
    gf = os.path.join(tmp, "g_%d.txt" % os.getpid())
    extra = extra if extra is not None else ["-dump_gradient", gf]
    cmd = [a.curcuma, "-sp", xyz, "-method", a.method, "-no_bmt", "-verbosity", "2"] + TIGHT + extra + a.extra.split()
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    if out.returncode != 0:
        print(txt[-2000:])
        sys.exit("FAIL: curcuma exit %d" % out.returncode)
    path = extra[extra.index("-dump_gradient") + 1]
    for l in open(path):
        m = re.search(r"# energy (\S+) Eh", l)
        if m:
            return float(m.group(1))
    sys.exit("FAIL: no energy in " + path)


atoms = [[s, list(x)] for s, x in ref["atoms"]]
x0 = write(atoms, "x0")
gfile = os.path.join(tmp, "grad.txt")
run(x0, ["-dump_gradient", gfile])
rows = [l.split() for l in open(gfile) if l.strip() and not l.startswith("#")]
ga = [[float(v) for v in r[:3]] for r in rows]
worst, total = 0.0, [0.0, 0.0, 0.0]
for i in range(len(atoms)):
    for k in range(3):
        total[k] += ga[i][k]
        ap_, am_ = json.loads(json.dumps(atoms)), json.loads(json.dumps(atoms))
        ap_[i][1][k] += a.h
        am_[i][1][k] -= a.h
        ep = run(write(ap_, "p"))
        em = run(write(am_, "m"))
        fd = (ep - em) / (2 * a.h)
        d = ga[i][k] - fd
        worst = max(worst, abs(d))
        print("atom %2d %s  analytic %+.9f  FD %+.9f  diff %+.2e" % (i, "xyz"[k], ga[i][k], fd, d), flush=True)
print("%s: max|analytic - FD| = %.2e Eh/A (tol %.0e), sum of gradient %.2e %.2e %.2e" % (a.case, worst, a.tol, *total))
sys.exit(0 if worst <= a.tol and max(abs(t) for t in total) <= a.tol else 1)
