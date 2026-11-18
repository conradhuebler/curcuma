#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026) - AI-generated, machine-tested; human production testing pending
"""Write a charge_file for GFN-FF external charges (-gfnff.charge_source file, docs/EXTERNAL_CHARGES.md).

Sources:
  dump   curcuma EEQ charge dump (-gfnff.dump_charges true -> charges_dump_N<atoms>.json): writes
         {"charges": q_phase2, "charges_phase1": q_phase1}, the identity input of scope all
  atomic one value per line (curcuma -sp ... -dump_atomic_charges FILE, or any text column)
  orca   ORCA output (.out): --kind mulliken | loewdin | hirshfeld | chelpg (last block in the file)

Several inputs (one per structure, same order as the multi-structure .xyz) give
{"charges": [[...], [...], ...]}. The sum is printed; GFN-FF refuses a sum that differs from the
molecule charge by more than 1e-4 e unless -gfnff.charges_rescale true.

Examples:
  make_charges.py dump charges_dump_N24.json -o caffeine.charges.json
  make_charges.py orca water27.out --kind mulliken -o water27.charges.json
  make_charges.py atomic q.txt --phase2-only -o q.json
"""
import argparse
import json
import re
import sys


def read_dump(path):
    d = json.load(open(path))
    q2 = [a["q_phase2"] for a in d["atoms"]]
    q1 = [a["q_phase1"] for a in d["atoms"]] if all("q_phase1" in a for a in d["atoms"]) else None
    return q2, q1, "curcuma EEQ dump"


def read_atomic(path):
    q = []
    for line in open(path):
        line = line.split("#", 1)[0].split()
        if not line:
            continue
        try:
            q.append(float(line[-1]))
        except ValueError:
            if q:
                raise SystemExit(f"{path}: '{line[-1]}' is not a number")
    return q, None, "text column"


# One regex per ORCA population block; each captures the table rows ("idx El : q [spin]").
ORCA_BLOCKS = {
    "mulliken": r"MULLIKEN ATOMIC CHARGES[^\n]*\n-+\n((?:\s*\d+\s+\S+\s*:\s*-?\d+\.\d+[^\n]*\n)+)",
    "loewdin": r"LOEWDIN ATOMIC CHARGES[^\n]*\n-+\n((?:\s*\d+\s+\S+\s*:\s*-?\d+\.\d+[^\n]*\n)+)",
    "chelpg": r"CHELPG Charges\s*\n-+\n((?:\s*\d+\s+\S+\s*:\s*-?\d+\.\d+[^\n]*\n)+)",
    # same pattern as scripts/revgfnff_ref.py (ATOM CHARGE SPIN table)
    "hirshfeld": r"HIRSHFELD ANALYSIS.*?\n\s*ATOM\s+CHARGE\s+SPIN\s*\n((?:\s*\d+\s+\S+\s+-?\d+\.\d+\s+-?\d+\.\d+\n)+)",
}


def read_orca(path, kind):
    text = open(path, errors="replace").read()
    blocks = re.findall(ORCA_BLOCKS[kind], text, re.S)
    if not blocks:
        raise SystemExit(f"{path}: no {kind} charge block found")
    q = []
    for ln in blocks[-1].strip().splitlines():
        t = ln.replace(":", " ").split()
        q.append(float(t[2]))
    return q, None, f"ORCA {kind}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", choices=["dump", "atomic", "orca"])
    ap.add_argument("inputs", nargs="+", help="one file per structure")
    ap.add_argument("--kind", default="mulliken", choices=sorted(ORCA_BLOCKS), help="ORCA population analysis")
    ap.add_argument("--phase2-only", action="store_true", help="dump: write only q_phase2 (no charges_phase1)")
    ap.add_argument("-o", "--output", required=True, help="charge_file to write (JSON)")
    a = ap.parse_args()

    q2s, q1s, kind = [], [], ""
    for p in a.inputs:
        if a.source == "dump":
            q2, q1, kind = read_dump(p)
        elif a.source == "atomic":
            q2, q1, kind = read_atomic(p)
        else:
            q2, q1, kind = read_orca(p, a.kind)
        q2s.append(q2)
        q1s.append(None if a.phase2_only else q1)
        print(f"{p}: {len(q2)} charges, sum {sum(q2):+.6f} e ({kind})")
    out = {"kind": kind}
    out["charges"] = q2s[0] if len(q2s) == 1 else q2s
    if all(q is not None for q in q1s):
        out["charges_phase1"] = q1s[0] if len(q1s) == 1 else q1s
    with open(a.output, "w") as f:
        json.dump(out, f, indent=1)
    print(f"written {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
