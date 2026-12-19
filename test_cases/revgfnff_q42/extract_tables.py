#!/usr/bin/env python3
# Claude Generated (Dec 2026) - RWP-Q Q42: ideal-CN tables from the D4 reference data stored in the repo (no network).
import re, json
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
D = REPO / "src/core/energy_calculators/dispersion"
fx = (D / "d4_reference_data_fixed.cpp").read_text()
refn = [int(x) for x in re.search(r"d4_refn = \{(.*?)\};", fx, re.S).group(1).replace("\n", " ").split(",") if x.strip()]
blk = re.search(r"d4_refcovcn = \{(.*?)\n\};", fx, re.S).group(1)
covcn = [[float(v) for v in row.split(",")] for row in re.findall(r"\{([^{}]*)\}", blk)]
cf = (D / "d4_reference_cn_fortran.cpp").read_text()
rows = re.findall(r"\n\s*\{([0-9.,\s-]+)\}", cf)
# refcn_fortran[state][Z-1]
eqn = [[float(v) for v in r.split(",") if v.strip()] for r in rows]
SYM = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi".split()
out = {}
for z, s in enumerate(SYM, 1):
    n = refn[z - 1]
    out[s] = dict(refn=n, refcovcn=covcn[z - 1][:n], refcn=[eqn[k][z - 1] for k in range(min(n, len(eqn)))] if len(eqn) >= 7 else None)
json.dump(out, open(Path(__file__).parent / "d4_ref_tables.json", "w"), indent=1)
print(len(refn), len(covcn), len(eqn), [len(r) for r in eqn])
for s in "Ru Rh Ir Mo Pt Cr W Co Mn Fe Ni Cu Pd Ti V Zn Os Re Au Ag Zr Al".split():
    print(s, out[s])
