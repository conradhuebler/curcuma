#!/usr/bin/env python3
"""M5 (Claude Generated, Dec 23, 2026): write the 26 affected molecules (M4 list) and 5 controls to WORK/<id>/t.xyz plus meta.json.
usage: m5_prep.py WORK. Affected = rows of test_cases/revgfnff_m4/secondcall_before_after.txt with before-dE31 > 1e-9 and after < 1e-12
(PR21 copies excluded). Controls: seeded random sample of structures with N 12..60 not in the list, fixed in this script (seed 5)."""
import json, os, random, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
_P1 = os.path.join(HERE, "..", "revgfnff_p1", "p1_run.py")
ns = {"__file__": _P1, "__name__": "p1lib"}
exec(compile(open(_P1).read().replace("\nmain()", "\npass"), _P1, "exec"), ns)
S = {f"{s[0]} {s[1]}": s for s in ns["structures"]()}
aff = []
for l in open(os.path.join(HERE, "..", "revgfnff_m4", "secondcall_before_after.txt")):
    if l.startswith("#"): continue
    nm, rest = l.split(" | ")[0], l.split(" | ")[1:]
    b = float(rest[0].split()[0]); a = float(rest[1].split()[0])
    if abs(b) > 1e-9 and abs(a) < 1e-12: aff.append(nm.strip())
W = sys.argv[1]; os.makedirs(W, exist_ok=True)
rng = random.Random(5)
cand = sorted(k for k, s in S.items() if k not in aff and 12 <= int(s[2].split("\n")[0]) <= 60 and s[0] != "mor41")
ctl = rng.sample(cand, 5)
meta = {}
for grp, names in (("aff", aff), ("ctl", ctl)):
    for nm in names:
        s = S[nm]; i = re.sub(r"[^A-Za-z0-9]+", "_", nm)
        d = os.path.join(W, grp + "_" + i); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "t.xyz"), "w").write(s[2])
        meta[grp + "_" + i] = {"name": nm, "group": grp, "N": int(s[2].split("\n")[0]), "charge": s[3], "spin": s[4]}
json.dump(meta, open(os.path.join(W, "meta.json"), "w"), indent=1)
print(len(aff), "affected,", len(ctl), "controls")
