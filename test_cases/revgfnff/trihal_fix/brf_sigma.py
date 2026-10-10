#!/usr/bin/env python3
"""BrF- static curve with recX + -gfnff.frag_charge_ea_sigma 0.005 (X2_INTERHALOGEN_FIT_STATUS.md
section 5) on two binaries: full rms vs DLPNO-CCSD(T) and the max per-point difference.
Usage: brf_sigma.py BIN_OLD BIN_NEW.  Claude Generated (Oct 10, 2026)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import revgfnff_x2_survey as s

base = s.configs
s.configs = lambda pair: {**base(pair), "recX_s005": (base(pair)["recX"][0],
                                                      base(pair)["recX"][1] + ["-gfnff.frag_charge_ea_sigma", "0.005"])}
res = {}
for tag, b in zip(("old", "new"), sys.argv[1:3]):
    rows = s.curve(b, "BrF-", "recX_s005")
    st = s.stats("BrF-", rows)
    res[tag] = rows
    print(f"{tag}: n {st['n']} full rms {st['full']:.2f} bond+c {st['bonded_all']:.2f} asym {st['asym']:.2f} "
          f"E(9 A) {rows[-1]['E']:.2f}")
print("max |dE| old-new (kcal/mol):", max(abs(a["E"] - b["E"]) for a, b in zip(res["old"], res["new"])))
