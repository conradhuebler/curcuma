#!/usr/bin/env python3
"""Adversarial probes for the interhalogen rows: ordinary X-Y-containing anions must NOT become
2c-3e excess-electron candidates. Usage: adversarial_xy.py BIN_OLD BIN_NEW [out.json]
Per case and config (rec, recX): SqeHardness term (x*g, nonzero = a perceived excess pair),
extension-rule fires (verbosity-2 '2c-3e candidate bond' line), total energy old vs new.
Claude Generated (Oct 2026)."""
import json, os, subprocess, sys, tempfile, math
from concurrent.futures import ThreadPoolExecutor
OLD, NEW = sys.argv[1:3]
OUT = sys.argv[3] if len(sys.argv) > 3 else "/var/tmp/trihal_fix/adversarial_xy.json"
REC = ["-gfnff.rev_charge_model", "sqe", "-gfnff.rev_sqe_phase1", "true", "-gfnff.rev_excess_electron", "true",
       "-gfnff.rev_excess_mode", "harris", "-gfnff.frag_charge_model", "ensemble", "-gfnff.frag_charge_s_max", "1.2",
       "-gfnff.rev_sqe_virtual_pairs", "true", "-gfnff.rev_sqe_group_pairs_only", "true",
       "-gfnff.frag_charge_atomic_ea", "true", "-gfnff.rev_pi_excess_electron", "true"]
CFG = {"rec": REC, "recX": REC + ["-gfnff.rev_excess_bond_extend", "1.8"]}
T = "/var/tmp/trihal_fix/adv"; os.makedirs(T, exist_ok=True)
K = 627.5094740631


def run(binp, atoms, q, flags):
    d = tempfile.mkdtemp(dir=T)
    open(d + "/m.xyz", "w").write(f"{len(atoms)}\n\n" + "\n".join(f"{a} {x:.6f} {y:.6f} {z:.6f}" for a, x, y, z in atoms) + "\n")
    p = subprocess.run([binp, "-sp", "m.xyz", "-method", "revgfnff", "-batch", "true", "-batch_out", "o.jsonl",
                        "-gfnff.cache_topology", "false", "-charge", str(q), "-threads", "1", "-verbosity", "2",
                        "-no_bmt"] + flags, cwd=d, capture_output=True, text=True)
    try:
        r = json.loads(open(d + "/o.jsonl").readline())
    except Exception:
        return None
    return dict(E=r["energy_eh"], H=r["terms"].get("SqeHardness", 0.0) * K, fired=p.stdout.count("2c-3e candidate bond"),
                q=r.get("charges"))


def lin(*spec):  # linear chain along z: [(elem, z), ...]
    return [(e, 0.0, 0.0, z) for e, z in spec]


cases = {}
# --- must NOT be perceived: closed-shell trihalide anions (symmetric and asymmetric) ---
cases["ClBrCl- (BrCl2-) 2.45/2.45"] = (lin(("Cl", -2.45), ("Br", 0), ("Cl", 2.45)), -1, False)
cases["ClICl- (ICl2-) 2.56/2.56"] = (lin(("Cl", -2.56), ("I", 0), ("Cl", 2.56)), -1, False)
cases["BrIBr- (IBr2-) 2.71/2.71"] = (lin(("Br", -2.71), ("I", 0), ("Br", 2.71)), -1, False)
cases["FIF- (IF2-) 2.10/2.10"] = (lin(("F", -2.10), ("I", 0), ("F", 2.10)), -1, False)
cases["FBrF- (BrF2-) 1.95/1.95"] = (lin(("F", -1.95), ("Br", 0), ("F", 1.95)), -1, False)
cases["BrBrCl- asym 2.55/2.40"] = (lin(("Br", -2.55), ("Br", 0), ("Cl", 2.40)), -1, False)
cases["IICl- asym 2.95/2.55"] = (lin(("I", -2.95), ("I", 0), ("Cl", 2.55)), -1, False)
cases["ClBrCl- stretched 2.30/3.20"] = (lin(("Cl", -2.30), ("Br", 0), ("Cl", 3.20)), -1, False)
cases["ClICl- stretched 2.40/3.40"] = (lin(("Cl", -2.40), ("I", 0), ("Cl", 3.40)), -1, False)
# --- halide ... neutral X-Y halogen-bond complexes (HAL59-type, anionic) ---
cases["Cl- ... Br-Cl (XB 3.0)"] = (lin(("Cl", -3.0), ("Br", 0), ("Cl", 2.18)), -1, False)
cases["Br- ... I-Cl (XB 3.1)"] = (lin(("Br", -3.1), ("I", 0), ("Cl", 2.36)), -1, False)
cases["F- ... Br-F (XB 2.4)"] = (lin(("F", -2.4), ("Br", 0), ("F", 1.78)), -1, False)
cases["Cl- ... I-F (XB 3.0)"] = (lin(("Cl", -3.0), ("I", 0), ("F", 1.94)), -1, False)
cases["I- ... I-Br (XB 3.3)"] = (lin(("I", -3.3), ("I", 0), ("Br", 2.51)), -1, False)
# halide ... CF3X (organic halogen bond, HAL59 CF3Br/CF3I analogues)
def cf3x(X, rcx, hal, rxh):
    return [(hal, 0, 0, -rxh), (X, 0, 0, 0), ("C", 0, 0, rcx), ("F", 1.25, 0, rcx + 0.45),
            ("F", -0.625, 1.083, rcx + 0.45), ("F", -0.625, -1.083, rcx + 0.45)]
cases["Cl- ... Br-CF3 (XB 3.1)"] = (cf3x("Br", 1.93, "Cl", 3.1), -1, False)
cases["Br- ... I-CF3 (XB 3.3)"] = (cf3x("I", 2.14, "Br", 3.3), -1, False)
cases["F- ... I-CF3 (XB 2.6)"] = (cf3x("I", 2.14, "F", 2.6), -1, False)
# neutral X-Y (HAL59 FBr / FI analogues) and X-Y...Lewis base, must never carry x
cases["neutral BrCl 2.18"] = (lin(("Br", 0), ("Cl", 2.18)), 0, False)
cases["neutral IF ... NH3 (XB 2.6)"] = ([("F", 0, 0, -1.94), ("I", 0, 0, 0), ("N", 0, 0, 2.6), ("H", 0.94, 0, 2.93),
                                         ("H", -0.47, 0.81, 2.93), ("H", -0.47, -0.81, 2.93)], 0, False)
# two separate halides at q=-2 and a halide with a neutral X-Y far away
cases["Cl- ... Br- q=-2, 4.0 A"] = (lin(("Cl", 0), ("Br", 4.0)), -2, False)
cases["Cl- ... I-Br, Cl on the I side 5.5 A"] = (lin(("Cl", -5.5), ("I", 0), ("Br", 2.51)), -1, False)
# --- MUST be perceived: the bare radical anions near the reference minimum, with/without water ---
for name, a, b, r in (("BrCl-", "Br", "Cl", 2.83), ("BrF-", "Br", "F", 2.32), ("ICl-", "I", "Cl", 3.07),
                      ("IF-", "I", "F", 2.53), ("IBr-", "I", "Br", 3.27)):
    cases[f"{name} {r} bare"] = (lin((a, 0), (b, r)), -1, True)
    cases[f"{name} {r} + water H-bonded on axis at {b}"] = ([(a, 0, 0, 0), (b, 0, 0, r), ("H", 0, 0, r + 2.2),
                                                            ("O", 0, 0, r + 3.16), ("H", 0.93, 0, r + 3.40)], -1, True)

res = {}
with ThreadPoolExecutor(int(os.environ.get("AJOBS", "8"))) as ex:
    fut = {(k, c, b): ex.submit(run, binp, a, q, CFG[c]) for k, (a, q, want) in cases.items()
           for c in CFG for b, binp in (("old", OLD), ("new", NEW))}
    for key, f in fut.items():
        res[key] = f.result()
bad = 0
rows = {}
for k, (a, q, want) in cases.items():
    for c in CFG:
        o, n = res[(k, c, "old")], res[(k, c, "new")]
        if o is None or n is None:
            print(f"FAIL {k} {c}"); bad += 1; continue
        perceived = abs(n["H"]) > 1e-9
        ok = perceived == want
        bad += not ok
        rows[f"{k}|{c}"] = dict(old=o, new=n, want=want, ok=ok)
        print(f"{'ok ' if ok else 'BAD'} {c:4s} {k:46s} x*g old {o['H']:8.2f} new {n['H']:8.2f}  fired {o['fired']}->{n['fired']}  dE(new-old) {(n['E'] - o['E']) * K:+9.3f}")
print("unexpected:", bad)
json.dump(rows, open(OUT, "w"), indent=1)
