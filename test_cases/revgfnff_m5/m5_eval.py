#!/usr/bin/env python3
"""M5 (Claude Generated, Dec 23, 2026): evaluate WORK/results.json against test_cases/revgfnff_m5/PREREG.md; prints table + summary."""
import json, sys
d = json.load(open(sys.argv[1] + "/results.json")); M, R = d["meta"], d["res"]
def stat(v): v = sorted(v); return "median %.2e max %.2e" % (v[len(v)//2], v[-1]) if v else "-"
rows = []; fails = {k: [] for k in "1234"}; ctl = []
for mol, r in R.items():
    o, n = r["old"], r["new"]; m = M[mol]
    rc_ok = all(x["rc"] == 0 and not x["nan"] for x in (n["opt"], n["md"]))  # NEW must be clean; OLD failures are reported separately
    old_rc = [k for k in ("opt", "md") if o[k]["rc"] != 0 or o[k]["nan"]]
    nr = (o["md"]["nrows"], n["md"]["nrows"])
    if m["group"] == "ctl":
        ctl.append((m["name"], o["md"]["md5"] == n["md"]["md5"], o["opt"]["E"] == n["opt"]["E"] and o["opt"]["iters"] == n["opt"]["iters"], rc_ok, nr)); continue
    dE = n["opt"]["E"] - o["opt"]["E"] if o["opt"]["E"] is not None and n["opt"]["E"] is not None else float("nan")
    do = o["md"]["etot"][-1] - o["md"]["etot"][0]; dn = n["md"]["etot"][-1] - n["md"]["etot"][0]
    e1 = n["md"]["epot"][1] - o["md"]["epot"][1]; e0 = n["md"]["epot"][0] - o["md"]["epot"][0]
    emax = max(abs(a - b) for a, b in zip(n["md"]["epot"], o["md"]["epot"]))
    c1 = abs(dE) <= 1e-3; c2 = abs(dn) <= 1.2 * abs(do) + 2e-6; c3 = rc_ok and nr == (201, 201); c4 = abs(e1) <= 1.2e-4
    for k, c in zip("1234", (c1, c2, c3, c4)):
        if not c: fails[k].append(m["name"])
    if old_rc: print("OLD binary non-zero rc/NaN:", m["name"], old_rc, "opt gnorm old/new", o["opt"]["gnorm"], n["opt"]["gnorm"])
    rows.append((m["name"], m["N"], o["opt"]["iters"], n["opt"]["iters"], dE, do, dn, e0, e1, emax, c1 and c2 and c3 and c4))
print("%-34s %4s %5s %5s %9s %9s %9s %9s %9s %9s %s" % ("molecule", "N", "itO", "itN", "dE_opt", "drift_o", "drift_n", "dEp[0]", "dEp[1]", "max|dEp|", "ok"))
for r in rows: print("%-34s %4d %5s %5s %9.1e %9.1e %9.1e %9.1e %9.1e %9.1e %s" % r)
print("affected n=%d, all criteria pass: %d; failures per criterion:" % (len(rows), sum(r[-1] for r in rows)), {k: v for k, v in fails.items()})
print("opt |dE| ", stat([abs(r[4]) for r in rows])); print("opt iters equal: %d of %d" % (sum(r[2] == r[3] for r in rows), len(rows)))
print("step-1 |dEpot|", stat([abs(r[8]) for r in rows])); print("max over run |dEpot|", stat([r[9] for r in rows]))
print("drift old |d|", stat([abs(r[5]) for r in rows]), "| new", stat([abs(r[6]) for r in rows]))
print("controls n=%d:" % len(ctl)); [print("  ", c) for c in ctl]
