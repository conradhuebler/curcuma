#!/usr/bin/env python3
# Claude Generated (Dec 2026) - Q42: GFN-FF/D4 CN per atom of every metal-containing MOR41 structure
# (binary copy md5 477e49a0, revgfnff b2, 1 thread each, 4 in parallel). CN from the D4_GW_DIAG line at -verbosity 3.
import sys, re, json, subprocess, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts")); import mor41_validation as M
BIN = REPO / "test_cases/revgfnff_q37/curcuma_b2"
METALS = set(re.search(r'METALS = set\("([^"]+)"', (REPO / "test_cases/revgfnff_q37/analyze_q37.py").read_text()).group(1).split())
def has_metal(n):
    return any(l.split()[0].capitalize() in METALS for l in (REPO / "test_cases/MOR41-testset" / n / "mol.xyz").read_text().splitlines()[2:] if len(l.split()) >= 4)
names = sorted(n for n in {n for r in M.parse_reactions() for n in r["terms"]} if has_metal(n))
def run(n):
    d = HERE / "runs_cn" / n; d.mkdir(parents=True, exist_ok=True)
    shutil.copy(REPO / "test_cases/MOR41-testset" / n / "mol.xyz", d / "a.xyz")
    with open(d / "run.log", "w") as f:
        subprocess.run([str(BIN), "-sp", "a.xyz", "-method", "revgfnff", "-threads", "1", "-verbosity", "3", "-no_bmt"], cwd=d, stdout=f, stderr=subprocess.STDOUT, timeout=900)
    cn = {}
    for l in (d / "run.log").read_text().splitlines():
        m = re.search(r"D4_GW_DIAG: atom (\d+) \(Z=\s*(\d+)\) CN=([-0-9.eE+]+)", l)
        if m and int(m.group(1)) not in cn: cn[int(m.group(1))] = float(m.group(3))
    return n, [cn[k] for k in sorted(cn)]
with ThreadPoolExecutor(4) as ex: res = dict(ex.map(run, names))
json.dump(res, open(HERE / "cn_gfnff.json", "w"))
print(len(names), "structures")
