#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q39: b2 OverCoord term on all 43 MB16-43 structures (metal vs metal-free), plus metal-pair switch probe.
import re, subprocess, sys, json, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
H = Path(__file__).resolve().parent; REPO = H.parents[1]
BIN = REPO / "test_cases/revgfnff_q37/curcuma_b2"; SCR = Path(sys.argv[1])
METALS = set("Li Be Na Mg Al K Ca".split())
d = REPO / "test_cases/GMTKN55-testset/MB16-43"
def run(a):
    n, extra = a
    x = d / n / "struc.xyz"; wd = SCR / f"{n}_{len(extra)}"; wd.mkdir(parents=True, exist_ok=True); shutil.copy(x, wd / "in.xyz")
    q = int((d / n / ".CHRG").read_text().strip()) if (d / n / ".CHRG").exists() else 0
    p = subprocess.run([str(BIN), "-sp", "in.xyz", "-method", "revgfnff", "-charge", str(q), "-verbosity", "2", "-no_bmt", "-gfnff.cache_topology", "false", "-threads", "1"] + extra, cwd=wd, capture_output=True, text=True)
    t = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)
    g = lambda k: (lambda m: float(m.group(1)) * 627.509474 if m else 0.0)(re.search(rf"\[RESULT\]\s+{k}\s+([+-]\d+\.\d+)", t))
    el = {l.split()[0].capitalize() for l in x.read_text().splitlines()[2:] if l.strip()}
    shutil.rmtree(wd, ignore_errors=True)
    return n, extra, sorted(el & METALS), g("OverCoord"), g("Bond")
names = sorted(p.name for p in d.iterdir() if (p / "struc.xyz").exists())
jobs = [(n, []) for n in names] + [(n, ["-gfnff.rev_over_metal_pairs", "true"]) for n in names]
with ThreadPoolExecutor(4) as ex: res = list(ex.map(run, jobs))
json.dump(res, open(H / "mb16_overcoord.json", "w"))
import numpy as np
for tag, ex_ in (("default b2", 0), ("rev_over_metal_pairs true", 1)):
    r = [x for x in res if bool(x[1]) == bool(ex_)]
    m = [x[3] for x in r if x[2]]; f = [x[3] for x in r if not x[2]]
    print(f"{tag}: metal structures n={len(m)} OverCoord median {np.median(m):.1f} max {max(m):.1f} n>10: {sum(v>10 for v in m)}; metal-free n={len(f)} median {np.median(f):.1f} max {max(f):.1f} n>10: {sum(v>10 for v in f)} kcal/mol")
for x in sorted([x for x in res if not x[1]], key=lambda x: -x[3])[:8]: print(x[0], x[2], round(x[3], 1))
