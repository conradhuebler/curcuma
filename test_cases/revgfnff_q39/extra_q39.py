#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q39: exclusions, MOR41 bias structure, partner classes.
import json, re
import numpy as np
from pathlib import Path
from collections import defaultdict
H = Path(__file__).resolve().parent
R = json.load(open(H / "metal_reactions.json"))
out = []
def P(s=""): out.append(s); print(s)
def mad(v): v = np.array(v, float); return np.nanmean(np.abs(v))
g = [r for r in R if r["set"] == "GMTKN55"]
P("## GMTKN55 metal reactions: MAD (kcal/mol) after removing reaction classes with a reference-class problem\n")
P("| selection | n | gfnff | b2 | b1s | b0 |"); P("|---|---:|---:|---:|---:|---:|")
sel = [("all metal", lambda r: True),
       ("without G21IP, DIPCS10 (ionisation energies of free atoms/ions)", lambda r: r["sub"] not in ("G21IP", "DIPCS10")),
       ("... and without MB16-43 (artificial 16-atom clusters decomposed into hydrides/elements)", lambda r: r["sub"] not in ("G21IP", "DIPCS10", "MB16-43")),
       ("... and without W4-11 (atomisation of small molecules incl. Li/Be/Na/Mg/Al)", lambda r: r["sub"] not in ("G21IP", "DIPCS10", "MB16-43", "W4-11")),
       ("MB16-43 only", lambda r: r["sub"] == "MB16-43"),
       ("MB16-43 without #22 (b2 OverCoord outlier)", lambda r: r["sub"] == "MB16-43" and r["id"] != "MB16-43#22")]
for nm, f in sel:
    v = [r for r in g if f(r)]
    P(f"| {nm} | {len(v)} | " + " | ".join(f"{mad([r[a] for r in v if r[a] is not None]):.1f}" for a in "ABCD") + " |")
P("\nSubsets present among metal reactions: " + ", ".join(f"{s} (n={sum(1 for r in g if r['sub']==s)})" for s in sorted({r['sub'] for r in g})))
m = [r for r in R if r["set"] == "MOR41"]
P("\n## MOR41 bias structure (n = 41, kcal/mol)\n")
for a, nm in zip("ABCD", ("gfnff", "b2", "b1s", "b0")):
    e = np.array([r[a] for r in m]); ref = np.array([r["ref"] for r in m])
    P(f"{nm}: MAD {mad(e):.1f}; MD {e.mean():+.1f}; MAD after subtracting the median error ({np.median(e):+.1f}): {mad(e-np.median(e)):.1f}; Pearson r(err, ref) {np.corrcoef(e, ref)[0,1]:+.2f}; err<0 n={int((e<0).sum())}, err>0 n={int((e>0).sum())}")
P("\nMOR41 by reaction partner (the small molecule released/consumed), gfnff / b2 MD and MAD:\n")
P("| class (reactions) | n | gfnff MD | gfnff MAD | b2 MD | b2 MAD |"); P("|---|---:|---:|---:|---:|---:|")
by = defaultdict(list)
for r in m:
    lab = r["label"].split()
    small = [t.split("*")[1] for t in lab if t.split("*")[1] in ("CO", "H2", "C3H8", "C2H6", "C2H4", "AcI", "AcCl", "Bz", "CO2", "COD", "PhOH", "PhSH", "PhSeH")]
    key = "+".join(sorted(set(small))) or "other"
    by[key].append(r)
for k, v in sorted(by.items(), key=lambda kv: -len(kv[1])):
    P(f"| {k} | {len(v)} | {np.mean([r['A'] for r in v]):+.1f} | {mad([r['A'] for r in v]):.1f} | {np.mean([r['B'] for r in v]):+.1f} | {mad([r['B'] for r in v]):.1f} |")
P("\nMOR41 by metal period (4d/5d vs 3d; elements as in the reactions; n = reactions):\n")
per = {"3d": "Sc Ti V Cr Mn Fe Co Ni Cu Zn".split(), "4d": "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd".split(), "5d": "Hf Ta W Re Os Ir Pt Au Hg".split()}
P("| period | n | gfnff MD | gfnff MAD | b2 MD | b2 MAD |"); P("|---|---:|---:|---:|---:|---:|")
for p, els in per.items():
    v = [r for r in m if set(r["metals"]) & set(els)]
    if v: P(f"| {p} | {len(v)} | {np.mean([r['A'] for r in v]):+.1f} | {mad([r['A'] for r in v]):.1f} | {np.mean([r['B'] for r in v]):+.1f} | {mad([r['B'] for r in v]):.1f} |")
v = [r for r in m if r["metals"]]
P("\nMOR41 metals present: " + ", ".join(f"{k} (n={sum(1 for r in m if k in r['metals'])})" for k in sorted({x for r in m for x in r['metals']})))
open(H / "results_q39_extra.md", "w").write("\n".join(out) + "\n")
