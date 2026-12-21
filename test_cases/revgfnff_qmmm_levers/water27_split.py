#!/usr/bin/env python3
# Claude Generated (Dec 21, 2026): WATER27 neutral clusters, gfnff (Q37 arm A) against revgfnff b2 (arm B); reads Q37 energies only.
import json, sys
from pathlib import Path
H = Path(__file__).resolve().parent; Q = H.parent / "revgfnff_q37"
sys.path.insert(0, str(H.parents[1] / "scripts"))
import gmtkn55_reactions as G
E = {a: {k[8:]: v["e"] for k, v in json.load(open(Q / f"energies_{a}.json")).items() if k.startswith("GMTKN55/")} for a in "AB"}
rx, _ = G.load_reactions(strict=False)
rows = [r for r in rx if r.subset == "WATER27" and r.species[-1] == "H2O" and len(r.species) == 2]
ea = [G.evaluate(r, E["A"]) - r.ref for r in rows]; eb = [G.evaluate(r, E["B"]) - r.ref for r in rows]
for r, a, b in zip(rows, ea, eb): print(f"{r.species[0]:10s} ref {r.ref:7.1f}  gfnff {a:+7.2f} ({100*a/r.ref:+5.1f} %)  b2 {b:+7.2f} ({100*b/r.ref:+5.1f} %)")
print(f"n = {len(rows)}  MAD gfnff {sum(map(abs, ea))/len(ea):.2f}  b2 {sum(map(abs, eb))/len(eb):.2f} kcal/mol")
