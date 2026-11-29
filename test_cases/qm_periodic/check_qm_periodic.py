#!/usr/bin/env python3
"""Periodic native HF (QM_PERIODIC P2) vs PySCF: curcuma -sp -method hf on a cell vs reference.json.

reference.json comes from scripts/qm_periodic_pyscf_reference.py (PySCF Gamma-point RHF/def2-SVP, GDF with curcuma's
def2-universal-JKFIT, exxdiv ewald). The total energy is E_elec + E_nn (verbosity 2, 10 decimals).
  --case <name>        one entry of reference.json, |E - E_pyscf| <= --tol (default 1e-8 Eh)
  --extra=...          extra curcuma flags (e.g. -qm.pbc_omega 1.0)
Claude Generated (Nov 2026). Plain python3 (no numpy).
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--case", required=True)
ap.add_argument("--tol", type=float, default=1e-8)
ap.add_argument("--extra", default="")
ap.add_argument("--ks", default="", help="reference_ks.json: --case is a Kohn-Sham case (method, grid, geometry from --ref)")
a = ap.parse_args()

method, level = "hf", None
if a.ks:
    kref = json.load(open(a.ks))[a.case]
    method, level = kref["method"], kref["grid"]
    ref = {"atoms": kref["atoms"], "edges": kref["edges"], "energy": kref["energy"], "e_nuc": float("nan")}
    spin, charge = kref.get("spin", 0), kref.get("charge", 0)
    if spin or charge:
        a.extra += " -spin %d -charge %d -qm.pbc_charged background" % (spin, charge)
else:
    ref = json.load(open(a.ref))[a.case]
tmp = tempfile.mkdtemp(prefix="qm_pbc_")
xyz = os.path.join(tmp, a.case + ".xyz")
with open(xyz, "w") as f:
    f.write("%d\nunitcell %.10f %.10f %.10f\n" % (len(ref["atoms"]), *ref["edges"]))
    for s, (x, y, z) in ref["atoms"]:
        f.write("%s %.10f %.10f %.10f\n" % (s, x, y, z))
cmd = [a.curcuma, "-sp", xyz, "-method", method, "-no_bmt", "-verbosity", "2", "-qm.scf_threshold", "1e-9",
       "-qm.scf_energy_threshold", "1e-11", "-qm.scf_gradient_threshold", "1e-7"] + (["-qm.cartesian_d", "true"] if ref.get("cartesian") else []) + (["-qm.grid", level] if level else []) + a.extra.split()
out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
ee = re.findall(r"E_elec\s*[:=]?\s*(-?[0-9.]+) Eh", txt)
en = re.findall(r"E_nn\s*[:=]?\s*(-?[0-9.]+) Eh", txt)
if out.returncode != 0 or not ee or not en or "periodic Gamma" not in txt:
    print(txt[-3000:])
    print("FAIL: no periodic energy (exit %d)" % out.returncode)
    sys.exit(1)
e = float(ee[-1]) + float(en[-1])
d = e - ref["energy"]
s2ok = True
if a.ks and kref.get("spin"):
    m = re.findall(r"<S\^2> (-?[0-9.]+)", txt)
    s2 = float(m[-1]) if m else float("nan")
    s2ok = abs(s2 - kref["s2"]) <= 1e-6
    print("%s: <S^2> curcuma %.6f PySCF %.6f" % (a.case, s2, kref["s2"]))
print("%s: E(curcuma) = %.10f  E(PySCF) = %.10f  diff = %.2e  E_nn %s (PySCF %.10f)" % (a.case, e, ref["energy"], d, en[-1], ref.get("e_nuc", float("nan"))))
sys.exit(0 if abs(d) <= a.tol and s2ok else 1)
