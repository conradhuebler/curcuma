#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q39: tabulate reaction term sums (kcal/mol).
import json
from pathlib import Path
H = Path(__file__).resolve().parent
T = json.load(open(H / "terms_reactions.json")); R = {r["id"]: r for r in json.load(open(H / "metal_reactions.json"))}
names = ["Bond", "Angle", "Dihedral", "Inversion", "Dispersion", "Repulsion (bonded)", "Repulsion (nonbond)", "Coulomb", "H-bonds", "X-bonds", "BATM", "OverCoord", "Total"]
out = []
def P(s=""): out.append(s); print(s)
P("Reaction term sums (kcal/mol), sum coeff * term; err = Total - ref. Columns: dX = b2 - gfnff per term; gfnff term value in the row 'A', b2 in row 'B'.\n")
P("| id | arm | err | " + " | ".join(n.replace("Repulsion", "Rep") for n in names[:-1]) + " |"); P("|---|---|---:|" + "---:|" * (len(names) - 1))
for rid, o in T.items():
    r = R[rid]
    for a, nm in (("A", "gfnff"), ("B", "b2")):
        t = o[a]; P(f"| {rid} | {nm} | {t['Total']-r['ref']:+.1f} | " + " | ".join(f"{t.get(n,0):+.1f}" for n in names[:-1]) + " |")
    P(f"| {rid} | b2-gfnff | {o['B']['Total']-o['A']['Total']:+.1f} | " + " | ".join(f"{o['B'].get(n,0)-o['A'].get(n,0):+.1f}" for n in names[:-1]) + " |")
open(H / "terms_table.md", "w").write("\n".join(out) + "\n")
