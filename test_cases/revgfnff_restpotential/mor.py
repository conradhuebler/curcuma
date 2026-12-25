import json, os, re, shutil, subprocess, sys
from pathlib import Path
REPO = Path("/home/conrad/src/curcuma_branches/revgfnff/curcuma")
BIN = REPO / "test_cases/revgfnff_q51/curcuma_release_m"
sys.path.insert(0, str(REPO / "scripts"))
import mor41_validation as M
import numpy as np
AU = 627.5094740631
arms = {"B": ["-method", "revgfnff"],
        "T": ["-method", "revgfnff", "-gfnff.rev_tm_x_depth", "46.5"],
        "TL": ["-method", "revgfnff", "-gfnff.rev_tm_x_depth", "46.5", "-gfnff.rev_tm_l_depth", "0"]}
arms["PW"]=["-method","revgfnff","-gfnff.rev_over_partner_weight","true"]
arms = {k: arms[k] for k in sys.argv[1:]}
mo = REPO / "test_cases/MOR41-testset"
res = json.load(open("mor.json")) if os.path.exists("mor.json") else {}
for arm, fl in arms.items():
    res.setdefault(arm, {})
    for md in sorted(mo.iterdir()):
        x = md / "mol.xyz"
        if not x.exists() or md.name in res[arm]: continue
        wd = Path("w") / arm / md.name; wd.mkdir(parents=True, exist_ok=True)
        shutil.copy(x, wd / "in.xyz")
        p = subprocess.run([str(BIN), "-sp", "in.xyz"] + fl + ["-charge", "0", "-spin", "0", "-verbosity", "0", "-no_bmt",
                            "-gfnff.cache_topology", "false", "-threads", "1"], cwd=wd, capture_output=True, text=True, timeout=900)
        m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", p.stdout + p.stderr)
        res[arm][md.name] = float(m.group(1)) if m else None
        shutil.rmtree(wd, ignore_errors=True)
    json.dump(res, open("mor.json", "w"))
