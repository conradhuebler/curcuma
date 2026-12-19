#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q39: S30L-CI complexes with a metal element: errors and -verbosity 2 terms (gfnff vs b2).
import json, re, subprocess, shutil, sys
from pathlib import Path
H = Path(__file__).resolve().parent; REPO = H.parents[1]
AU = 627.509474
METALS = set("Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi".split())
BIN = REPO / "test_cases/revgfnff_q37/curcuma_b2"; SCR = Path(sys.argv[1])
E = {a: {k: v["e"] for k, v in json.load(open(H.parent / "revgfnff_q37" / f"energies_{a}.json")).items()} for a in "ABCD"}
refs = [float(x) for x in (REPO / "test_cases/s30lci_test_set/reference_s30lci").read_text().split()]
def atoms(c): return [(l.split()[3].capitalize(), *l.split()[:3]) for l in c.read_text().splitlines() if len(l.split()) >= 4 and not l.startswith("$")]
sel = []
for i in range(1, 31):
    el = {a[0] for a in atoms(REPO / f"test_cases/s30lci_test_set/{i}/AB/coord")} & METALS
    if el: sel.append((i, sorted(el)))
print("metal complexes:", sel)
def terms(i, part, arm):
    c = REPO / f"test_cases/s30lci_test_set/{i}/{part}/coord"; at = atoms(c); B = 0.52917721092
    wd = SCR / f"{i}_{part}_{arm}"; wd.mkdir(parents=True, exist_ok=True)
    (wd / "in.xyz").write_text(f"{len(at)}\nx\n" + "".join(f"{e} {float(a)*B:.8f} {float(b)*B:.8f} {float(d)*B:.8f}\n" for e, a, b, d in at))
    q = int((c.parent / ".CHRG").read_text().strip()) if (c.parent / ".CHRG").exists() else 0
    p = subprocess.run([str(BIN), "-sp", "in.xyz", "-method", "gfnff" if arm == "A" else "revgfnff", "-charge", str(q), "-verbosity", "2", "-no_bmt", "-gfnff.cache_topology", "false", "-threads", "1"], cwd=wd, capture_output=True, text=True)
    t = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout); r = {}
    for l in t.splitlines():
        m = re.match(r"\[RESULT\]\s+([A-Za-z][A-Za-z0-9 ()/\-]*?)\s{2,}([+-]\d+\.\d+)(?:\s|$)", l)
        if m and "case" not in l: r[m.group(1).strip()] = float(m.group(2))
    shutil.rmtree(wd, ignore_errors=True); return r
for i, el in sel:
    print(f"\ncomplex {i} metals {el}: ref {refs[i-1]:.2f}")
    for a, nm in zip("ABCD", ("gfnff", "b2", "b1s", "b0")):
        e = (E[a][f"S30LCI/{i}/AB"] - E[a][f"S30LCI/{i}/A"] - E[a][f"S30LCI/{i}/B"]) * AU
        print(f"  {nm}: E_int {e:+.1f}, err {e - refs[i-1]:+.1f}")
    for a, nm in (("A", "gfnff"), ("B", "b2")):
        T = {p: terms(i, p, a) for p in ("AB", "A", "B")}
        names = [n for n in T["AB"] if n not in ("Total",) ]
        d = {n: AU * (T["AB"].get(n, 0) - T["A"].get(n, 0) - T["B"].get(n, 0)) for n in names}
        print("  terms", nm, {n: round(v, 1) for n, v in d.items() if abs(v) > 0.05}, "Total", round(AU * (T["AB"]["Total"] - T["A"]["Total"] - T["B"]["Total"]), 1))
