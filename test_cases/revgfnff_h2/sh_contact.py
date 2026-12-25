#!/usr/bin/env python3
"""H2 S-H...X rigid-contact check: revgfnff b2 vs b2 + PW on the four class-S scans. Claude Generated (Dec 2026).
Uses scripts/revgfnff_contact.py (protocol: topology frame = largest separation, batch reuse, cache off)."""
import sys, json, tempfile
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import revgfnff_contact as C
binary = Path(sys.argv[1]).resolve()
AU = C.AU2KCAL
out = {}
wd = tempfile.mkdtemp(prefix="h2_contact_")
for system in sorted(p.name for p in C.S_DIR.iterdir() if (p / "energies.json").exists()):
    info, pts = C.load_scan(system)
    frames = [p["frame"] for p in pts]; com = [f"{system} {p['label']}" for p in pts]
    q, s = info["charge"], info["mult"] - 1
    topo = pts[-1]["frame"]
    res = {}
    for arm, extra in (("A0", ["-gfnff.rev_over_partner_weight", "false"]), ("A1", ["-gfnff.rev_over_partner_weight", "true"])):
        e, _, _ = C.batch_energies(binary, [topo] + frames, ["seed"] + com, q, s, "revgfnff", wd, True, extra)
        ef, _, _ = C.batch_energies(binary, frames, com, q, s, "revgfnff", wd, False, extra)
        res[arm] = {"kept": [(x - e[0]) * AU for x in e[1:]], "fresh": [(x - ef[-1]) * AU for x in ef]}
    ref, _ = C.interaction_curve([(p["d"], p["energy_eh"]) for p in pts])
    out[system] = {"d": [p["d"] for p in pts], "ref": [r[1] for r in ref], **res}
json.dump(out, open("out/sh_contact.json", "w"), indent=1)
print("system d  ref  A0kept  A1kept  loss(A0-A1)kept  loss_fresh")
worst = {}
for sname, r in out.items():
    for i, d in enumerate(r["d"]):
        lk = r["A0"]["kept"][i] - r["A1"]["kept"][i]; lf = r["A0"]["fresh"][i] - r["A1"]["fresh"][i]
        print(f"{sname} {d:.2f} {r['ref'][i]:8.2f} {r['A0']['kept'][i]:8.2f} {r['A1']['kept'][i]:8.2f} {lk:8.2f} {lf:8.2f}")
        if d >= 2.2 and (sname not in worst or lk > worst[sname][0]): worst[sname] = (lk, d)
print("WORST kept loss per system (kcal/mol, d):", {k: (round(v[0], 3), v[1]) for k, v in worst.items()})
print("n systems", len(out), "points per system", {k: len(v['d']) for k, v in out.items()})
