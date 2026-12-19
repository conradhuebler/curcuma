#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q39: -sp -verbosity 2 term decomposition of the top-10 metal reactions per set, gfnff vs b2.
import json, re, subprocess, sys, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts")); import gmtkn55_reactions as G
BIN = REPO / "test_cases/revgfnff_q37/curcuma_b2"
SCR = Path(sys.argv[1])
rows = json.load(open(HERE / "metal_reactions.json"))
sel = set()
for s in ("GMTKN55", "MOR41"):
    rs = [r for r in rows if r["set"] == s]
    for a in "AB":
        for r in sorted(rs, key=lambda r: -abs(r[a]))[:10]: sel.add(r["id"])
rx, _ = G.load_reactions(strict=False); rxd = {f"{r.subset}#{r.index}": r for r in rx}
species = {}  # key -> (xyz, charge, spin)
react = {}
for rid in sorted(sel):
    if rid.startswith("MOR41#"):
        for l in rows:
            if l["id"] == rid:
                terms = [(t[2:], int(t[:2])) if False else (t.split("*")[1], int(t.split("*")[0])) for t in l["label"].split()]
        for n, c in terms:
            species[f"MOR41/{n}"] = (REPO / "test_cases/MOR41-testset" / n / "mol.xyz", 0, 0)
        react[rid] = [(f"MOR41/{n}", c) for n, c in terms]
    else:
        r = rxd[rid]; d = G.TESTSET / G.structure_dir(r.subset)
        for s_, c in zip(r.species, r.coeffs):
            q, u = G.structure_meta(r.subset, s_)[:2]
            species[f"G/{r.subset}/{s_}"] = (d / s_ / "struc.xyz", q, u)
        react[rid] = [(f"G/{r.subset}/{s_}", c) for s_, c in zip(r.species, r.coeffs)]
def run(task):
    key, arm = task; xyz, q, u = species[key]
    wd = SCR / (key.replace("/", "_") + "_" + arm); wd.mkdir(parents=True, exist_ok=True)
    shutil.copy(xyz, wd / "in.xyz")
    cmd = [str(BIN), "-sp", "in.xyz", "-method", "gfnff" if arm == "A" else "revgfnff", "-charge", str(q), "-spin", str(u), "-verbosity", "2", "-no_bmt", "-gfnff.cache_topology", "false", "-threads", "1"]
    p = subprocess.run(cmd, cwd=wd, capture_output=True, text=True, timeout=900)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout + p.stderr)
    t = {}
    for l in txt.splitlines():
        m = re.match(r"\[RESULT\]\s+([A-Za-z][A-Za-z0-9 ()/\-]*?)\s{2,}([+-]\d+\.\d+)(?:\s|$)", l)
        if m and not l.strip().startswith("[RESULT]    case"): t[m.group(1).strip()] = float(m.group(2))
    shutil.rmtree(wd, ignore_errors=True)
    return key, arm, t
tasks = [(k, a) for k in species for a in "AB"]
print(len(tasks), "runs", flush=True)
with ThreadPoolExecutor(4) as ex: res = list(ex.map(run, tasks))
T = {(k, a): t for k, a, t in res}
json.dump({"|".join(k): v for k, v in T.items()}, open(HERE / "terms_species.json", "w"), indent=0)
AU = 627.509474
out = {}
for rid, sp in react.items():
    o = {}
    for a in "AB":
        names = set()
        for k, c in sp: names |= set(T[(k, a)])
        o[a] = {n: AU * sum(c * T[(k, a)].get(n, 0.0) for k, c in sp) for n in names}
    out[rid] = o
json.dump(out, open(HERE / "terms_reactions.json", "w"), indent=1)
