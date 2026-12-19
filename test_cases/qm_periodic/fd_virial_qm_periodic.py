#!/usr/bin/env python3
"""Cell-scaling FD gate of the periodic native QM virial (QM_PERIODIC V1).

-sp -qm.pbc_virial true prints Xi = -dE/d eps (diagonal); here every axis k is strained by (1 +- h) (cell edge and every
x_k), the SCF energies (17 digits from the -dump_gradient header) give dE/d eps_k by central differences, and the
isotropic strain (all three axes) gives dE/d eps_iso = sum_k dE/d eps_k = -trace(Xi). Pass: max |FD + Xi| <= --tol (Eh).
Geometry from reference.json (--case) or reference_ks.json (--ks, also method, spin, charge).
Claude Generated (Nov 2026). Plain python3.
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--case", required=True)
ap.add_argument("--ks", default="")
ap.add_argument("--method", default="hf")
ap.add_argument("--h", type=float, default=2e-4)
ap.add_argument("--tol", type=float, default=1e-6)
ap.add_argument("--extra", default="")
a = ap.parse_args()
if a.ks:
    k = json.load(open(a.ks))[a.case]
    geo = {"atoms": k["atoms"], "edges": k["edges"]}
    a.method = k["method"]
    if k.get("spin") or k.get("charge"):
        a.extra += " -spin %d -charge %d -qm.pbc_charged background" % (k.get("spin", 0), k.get("charge", 0))
else:
    geo = json.load(open(a.ref))[a.case]
tmp = tempfile.mkdtemp(prefix="qm_pbc_vir_")
TIGHT = ["-qm.scf_threshold", "1e-9", "-qm.scf_energy_threshold", "1e-12", "-qm.scf_gradient_threshold", "1e-8",
         "-qm.scf_gradient_threshold_tight", "1e-8"]


def run(scale, extra):
    xyz = os.path.join(tmp, "s.xyz")
    with open(xyz, "w") as f:
        f.write("%d\nunitcell %.12f %.12f %.12f\n" % (len(geo["atoms"]), *[geo["edges"][i] * scale[i] for i in range(3)]))
        for s, x in geo["atoms"]:
            f.write("%s %.12f %.12f %.12f\n" % (s, *[x[i] * scale[i] for i in range(3)]))
    gf = os.path.join(tmp, "g.txt")
    cmd = [a.curcuma, "-sp", xyz, "-method", a.method, "-no_bmt", "-dump_gradient", gf] + TIGHT + extra + a.extra.split()
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    if out.returncode != 0:
        print(txt[-2000:])
        sys.exit("FAIL: curcuma exit %d" % out.returncode)
    e = None
    for l in open(gf):
        m = re.search(r"# energy (\S+) Eh", l)
        if m:
            e = float(m.group(1))
    return e, txt


_, txt = run([1.0, 1.0, 1.0], ["-qm.pbc_virial", "true"])
m = re.findall(r"virial Xi = -dE/d eps \(Eh\): xx (\S+) yy (\S+) zz (\S+)", txt)
if not m:
    sys.exit("FAIL: no virial line")
xi = [float(v) for v in m[-1]]
worst, fd = 0.0, []
for k in range(3):
    sp = [1.0, 1.0, 1.0]; sm = [1.0, 1.0, 1.0]
    sp[k] += a.h; sm[k] -= a.h
    d = (run(sp, [])[0] - run(sm, [])[0]) / (2 * a.h)
    fd.append(d)
    worst = max(worst, abs(d + xi[k]))
    print("axis %s: FD dE/deps %+.10f  -Xi %+.10f  diff %+.2e" % ("xyz"[k], d, -xi[k], d + xi[k]), flush=True)
diso = (run([1 + a.h] * 3, [])[0] - run([1 - a.h] * 3, [])[0]) / (2 * a.h)
worst = max(worst, abs(diso + sum(xi)))
print("isotropic: FD %+.10f  -trace(Xi) %+.10f  diff %+.2e" % (diso, -sum(xi), diso + sum(xi)))
print("%s %s: max |FD + Xi| = %.2e Eh (tol %.0e)" % (a.case, a.method, worst, a.tol))
sys.exit(0 if worst <= a.tol else 1)
