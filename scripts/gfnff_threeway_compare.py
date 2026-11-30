#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026).
"""
Three-way GFN-FF single-point comparison: curcuma, pprcht/gfnff and xtb.

For every sub-directory of SET_DIR that holds a `mol.xyz` (MOR41 layout) the total GFN-FF energy is computed with
  cur         curcuma, default (inversion neighbour sort as in xtb)
  cur_nosort  curcuma with -gfnff.inversion_sort_xtb false (the sort of the port source pprcht)
  pprcht      pprcht/gfnff app (external/gfnff, cmake -Dbuild_exe=ON)
  xtb         xtb --gfnff --sp
Every run gets its own fresh directory (GFN-FF writes a topology cache next to the input) and one thread.
The verdict rule of docs/GFNFF_THREEWAY_MOR41.md: cur == pprcht != xtb is a reference split, cur != pprcht is a
curcuma bug.

Usage:
  scripts/gfnff_threeway_compare.py test_cases/MOR41-testset --work /tmp/tw --pprcht /path/to/gfnff [--xtb xtb]
Writes WORK/threeway.json (energies in Eh) and prints the summary table (kcal/mol).
Only structures with a mol.xyz are handled; Turbomole `coord` sets (S30L) are not.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys

KCAL = 627.5095  # Eh -> kcal/mol
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THRESHOLD = 0.1  # kcal/mol, deviation counted as a difference


def run(cmd, wdir, pattern, timeout):
    """Run cmd in wdir with one OpenMP thread; return the last match of pattern as float or None."""
    env = dict(os.environ, OMP_NUM_THREADS="1")
    r = subprocess.run(cmd, cwd=wdir, env=env, capture_output=True, text=True, timeout=timeout)
    m = re.findall(pattern, r.stdout + r.stderr)
    return float(m[-1]) if m else None


def programs(args):
    cur = [args.curcuma, "-sp", "mol.xyz", "-method", "gfnff", "-threads", "1", "-verbosity", "1"]
    cur_pat = r"Final Energy:\s*(-?\d+\.\d+)"
    return [
        ("cur", cur, cur_pat),
        ("cur_nosort", cur + ["-gfnff.inversion_sort_xtb", "false"], cur_pat),
        ("pprcht", [args.pprcht, "mol.xyz"], r"total energy\s+(-?\d+\.\d+)"),
        ("xtb", [args.xtb, "mol.xyz", "--gfnff", "--sp", "--norestart"], r"TOTAL ENERGY\s+(-?\d+\.\d+)"),
    ]


def stats(ok, a, b):
    x = sorted(abs(r[a] - r[b]) * KCAL for r in ok.values())
    return "n=%d  median=%.2e  max=%.3f  >%.1f kcal/mol: %d" % (len(x), x[len(x) // 2], x[-1], THRESHOLD,
                                                               sum(v > THRESHOLD for v in x))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("set_dir", help="directory with one sub-directory per structure, each holding mol.xyz")
    ap.add_argument("--work", required=True, help="scratch directory (one fresh sub-directory per run)")
    ap.add_argument("--pprcht", required=True, help="pprcht/gfnff executable")
    ap.add_argument("--xtb", default=shutil.which("xtb") or "xtb")
    ap.add_argument("--curcuma", default=os.path.join(REPO, "release", "curcuma"))
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--only", nargs="*", help="structure names to run (default all)")
    args = ap.parse_args()

    names = sorted(n for n in os.listdir(args.set_dir) if os.path.isfile(os.path.join(args.set_dir, n, "mol.xyz")))
    if args.only:
        names = [n for n in names if n in set(args.only)]
    if not names:
        sys.exit("no structure with mol.xyz in " + args.set_dir)

    out = {}
    for n in names:
        out[n] = {}
        for tag, cmd, pat in programs(args):
            d = os.path.join(args.work, n + "_" + tag)
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
            shutil.copy(os.path.join(args.set_dir, n, "mol.xyz"), d)
            try:
                out[n][tag] = run(cmd, d, pat, args.timeout)
            except subprocess.TimeoutExpired:
                out[n][tag] = None
    with open(os.path.join(args.work, "threeway.json"), "w") as f:
        json.dump(out, f, indent=0)

    missing = {n: [t for t, v in r.items() if v is None] for n, r in out.items() if None in r.values()}
    ok = {n: r for n, r in out.items() if None not in r.values()}
    print("structures: %d, complete: %d, missing energies: %s" % (len(out), len(ok), missing or "none"))
    if not ok:
        sys.exit(1)
    for a, b in [("cur", "pprcht"), ("cur_nosort", "pprcht"), ("cur", "xtb"), ("pprcht", "xtb")]:
        print("%-11s vs %-7s %s" % (a, b, stats(ok, a, b)))
    differ = [n for n, r in ok.items() if abs(r["cur"] - r["xtb"]) * KCAL > THRESHOLD]
    split = [n for n in differ if abs(ok[n]["cur_nosort"] - ok[n]["pprcht"]) * KCAL <= THRESHOLD]
    print("cur != xtb: %d; of these cur == pprcht (reference split): %d; cur != pprcht: %s"
          % (len(differ), len(split), sorted(set(differ) - set(split)) or "none"))
    print("structures with cur != xtb:", " ".join(sorted(differ)))


if __name__ == "__main__":
    main()
