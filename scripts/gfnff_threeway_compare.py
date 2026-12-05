#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026).
"""
Three-way GFN-FF single-point comparison: curcuma, pprcht/gfnff and xtb.

Two set layouts are recognised (--layout auto):
  mor41  every sub-directory of SET_DIR holds a `mol.xyz` (charge 0)
  gmtkn55 SET_DIR/<subset>/<name>/struc.xyz with optional `.CHRG` and `.UHF` (GMTKN55); names are
         '<subset>/<name>'. A `.UHF` structure is run like any other (GFN-FF has no spin state: curcuma,
         xtb and pprcht gave the same energy with and without spin on RC21/me) and flagged `uhf` in the JSON
  s30l   SET_DIR/<n>/{A,B,AB}/coord in Turbomole format (Bohr) with an optional `.CHRG` (S30L, S30L-CI); the
         coordinates are converted once to xyz (Angstrom) and the same file goes to all programs; association
         energies E(AB) - E(A) - E(B) are compared in addition to the total energies
For every structure the total GFN-FF energy is computed with
  cur         curcuma, default (inversion neighbour sort as in xtb)
  cur_nosort  curcuma with -gfnff.inversion_sort_xtb false (the sort of the port source pprcht)
  cur_ref     curcuma with both reference switches: -gfnff.inversion_sort_xtb false and
              -gfnff.frag_charge_model reference (net charge on the fragment of atom 1, as pprcht and xtb);
              only differs from cur_nosort for charged multi-fragment systems
  pprcht      pprcht/gfnff app (external/gfnff, cmake -Dbuild_exe=ON)
  xtb         xtb --gfnff --sp
Every run gets its own fresh directory (GFN-FF writes a topology cache next to the input) and one thread.
The verdict rule: cur_ref == pprcht != xtb is a reference split, cur_ref != pprcht is a curcuma deviation to look at.
(cur differs from cur_ref by the deliberate defaults inversion_sort_xtb true and frag_charge_model ensemble.)

Usage:
  scripts/gfnff_threeway_compare.py test_cases/MOR41-testset --work /tmp/tw --pprcht /path/to/gfnff [--xtb xtb]
  scripts/gfnff_threeway_compare.py test_cases/s30l_test_set --work /tmp/tw_s30l --pprcht /path/to/gfnff
  scripts/gfnff_threeway_compare.py test_cases/GMTKN55-testset --work /tmp/tw_g --pprcht /path/to/gfnff --jobs 8
Writes WORK/threeway.json (energies in Eh) and prints the summary table (kcal/mol).
Charges: curcuma -charge N, pprcht -c N, xtb --chrg N. No spin is passed to any program.
--work must not exist yet or be empty of the run directories: nothing is deleted.
"""
import argparse
import concurrent.futures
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


def programs(args, charge):
    cur = [args.curcuma, "-sp", "mol.xyz", "-method", "gfnff", "-threads", "1", "-verbosity", "1",
           "-charge", str(charge)]
    cur_pat = r"Final Energy:\s*(-?\d+\.\d+)"
    return [
        ("cur", cur, cur_pat),
        ("cur_nosort", cur + ["-gfnff.inversion_sort_xtb", "false"], cur_pat),
        ("cur_ref", cur + ["-gfnff.inversion_sort_xtb", "false", "-gfnff.frag_charge_model", "reference"], cur_pat),
        ("pprcht", [args.pprcht, "mol.xyz", "-c", str(charge)], r"total energy\s+(-?\d+\.\d+)"),
        ("xtb", [args.xtb, "mol.xyz", "--gfnff", "--sp", "--norestart", "--chrg", str(charge)], r"TOTAL ENERGY\s+(-?\d+\.\d+)"),
    ]


BOHR = 0.529177210903  # Bohr -> Angstrom (CODATA 2018, as src/core/units.h)


def coord_to_xyz(coord, xyz):
    """Turbomole $coord section (Bohr) -> xyz (Angstrom). Later sections ($redundant, ...) are ignored."""
    atoms, in_coord = [], False
    for line in open(coord):
        t = line.split()
        if line.startswith("$"):
            if in_coord:
                break  # next section ends the coordinates
            in_coord = line.split()[0] == "$coord"
            continue
        if not in_coord or len(t) < 4 or line.startswith("#"):
            continue
        atoms.append((t[3].capitalize(), *(float(v) * BOHR for v in t[:3])))
    declared = [int(l.split()[1]) for l in open(coord) if l.split()[:1] == ["number_of_atoms"]]
    if declared and declared[0] != len(atoms):
        sys.exit("%s: %d atoms read, number_of_atoms says %d" % (coord, len(atoms), declared[0]))
    with open(xyz, "w") as f:
        f.write("%d\n%s\n" % (len(atoms), coord))
        for el, x, y, z in atoms:
            f.write("%s %.10f %.10f %.10f\n" % (el, x, y, z))


def read_charge(folder):
    f = os.path.join(folder, ".CHRG")
    return int(open(f).read().split()[0]) if os.path.isfile(f) else 0


def collect(set_dir, work, layout):
    """Return (layout, {name: (xyz_path, charge, uhf)}); s30l names are '<n>_<A|B|AB>'."""
    subs = sorted(os.listdir(set_dir))
    if layout == "auto":
        if os.path.isfile(os.path.join(set_dir, "1", "AB", "coord")):
            layout = "s30l"
        elif any(os.path.isfile(os.path.join(set_dir, s, m, "struc.xyz"))
                 for s in subs if os.path.isdir(os.path.join(set_dir, s)) and not s.startswith(("_", "."))
                 for m in os.listdir(os.path.join(set_dir, s))):
            layout = "gmtkn55"
        else:
            layout = "mor41"
    items = {}
    if layout == "mor41":
        for n in subs:
            if os.path.isfile(os.path.join(set_dir, n, "mol.xyz")):
                items[n] = (os.path.join(set_dir, n, "mol.xyz"), 0, 0)
    elif layout == "gmtkn55":
        for sub in subs:
            if sub.startswith(("_", ".")) or not os.path.isdir(os.path.join(set_dir, sub)):
                continue
            for m in sorted(os.listdir(os.path.join(set_dir, sub))):
                d = os.path.join(set_dir, sub, m)
                if os.path.isfile(os.path.join(d, "struc.xyz")):
                    uhf_f = os.path.join(d, ".UHF")
                    uhf = int(open(uhf_f).read().split()[0]) if os.path.isfile(uhf_f) and open(uhf_f).read().strip() else 0
                    items["%s/%s" % (sub, m)] = (os.path.join(d, "struc.xyz"), read_charge(d), uhf)
    else:
        os.makedirs(os.path.join(work, "_xyz"), exist_ok=True)
        for n in subs:
            for part in ("A", "B", "AB"):
                d = os.path.join(set_dir, n, part)
                if os.path.isfile(os.path.join(d, "coord")):
                    xyz = os.path.join(work, "_xyz", "%s_%s.xyz" % (n, part))
                    coord_to_xyz(os.path.join(d, "coord"), xyz)
                    items["%s_%s" % (n, part)] = (xyz, read_charge(d), 0)
    return layout, items


def natural(name):
    """Sort key: digit runs numerically, the rest as text (names like AHB21/16 or 7_AB)."""
    return [(0, int(t), "") if t.isdigit() else (1, 0, t) for t in re.split(r"[_/]", name)]


def stats(ok, a, b):
    x = sorted(abs(r[a] - r[b]) * KCAL for r in ok.values())
    return "n=%d  median=%.2e  max=%.3f  >%.1f kcal/mol: %d" % (len(x), x[len(x) // 2], x[-1], THRESHOLD,
                                                               sum(v > THRESHOLD for v in x))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("set_dir", help="test set directory (layouts: see above)")
    ap.add_argument("--work", required=True, help="scratch directory (one fresh sub-directory per run)")
    ap.add_argument("--pprcht", required=True, help="pprcht/gfnff executable")
    ap.add_argument("--xtb", default=shutil.which("xtb") or "xtb")
    ap.add_argument("--curcuma", default=os.path.join(REPO, "release", "curcuma"))
    ap.add_argument("--layout", choices=["auto", "mor41", "s30l", "gmtkn55"], default="auto")
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--only", nargs="*", help="structure names to run (default all); s30l: '<n>_<A|B|AB>'; "
                    "gmtkn55: '<subset>/<name>'")
    ap.add_argument("--jobs", type=int, default=1, help="structures run in parallel (each program uses one thread)")
    args = ap.parse_args()

    os.makedirs(args.work, exist_ok=True)
    layout, items = collect(args.set_dir, args.work, args.layout)
    names = sorted(items, key=natural)
    if args.only:
        names = [n for n in names if n in set(args.only)]
    if not names:
        sys.exit("no structure found in " + args.set_dir)
    print("layout: %s, structures: %d, charged: %d" % (layout, len(names), sum(items[n][1] != 0 for n in names)) + ", with .UHF (radicals): %d" % sum(items[n][2] > 0 for n in names))

    def one(n):
        src, charge, uhf = items[n]
        res = {"charge": charge, "uhf": uhf}
        for tag, cmd, pat in programs(args, charge):
            d = os.path.join(args.work, n.replace("/", "__") + "_" + tag)
            os.makedirs(d)  # fails if the directory exists: nothing is overwritten or deleted
            shutil.copy(src, os.path.join(d, "mol.xyz"))
            try:
                res[tag] = run(cmd, d, pat, args.timeout)
            except subprocess.TimeoutExpired:
                res[tag] = None
        return n, res

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        out = dict(pool.map(one, names))
    out = {n: out[n] for n in names}
    with open(os.path.join(args.work, "threeway.json"), "w") as f:
        json.dump(out, f, indent=0)

    tags = ["cur", "cur_nosort", "cur_ref", "pprcht", "xtb"]
    missing = {n: [t for t in tags if r[t] is None] for n, r in out.items() if any(r[t] is None for t in tags)}
    ok = {n: r for n, r in out.items() if n not in missing}
    print("complete: %d, missing energies: %s" % (len(ok), missing or "none"))
    if not ok:
        sys.exit(1)
    pairs = [("cur", "pprcht"), ("cur_nosort", "pprcht"), ("cur_ref", "pprcht"), ("cur", "xtb"), ("cur_ref", "xtb"),
             ("pprcht", "xtb")]
    print("--- total energies per structure")
    for a, b in pairs:
        print("%-11s vs %-7s %s" % (a, b, stats(ok, a, b)))
    report(ok, "structures", lambda n: ok[n])
    openshell = {n: r for n, r in ok.items() if r["uhf"] > 0}
    if openshell:
        print("--- structures with .UHF (radicals; GFN-FF has no spin state), reported separately: n=%d" % len(openshell))
        for a, b in pairs:
            print("%-11s vs %-7s %s" % (a, b, stats(openshell, a, b)))

    if layout == "s30l":  # association energies of complete A/B/AB triples
        de = {}
        for n in sorted({k.split("_")[0] for k in ok}, key=int):
            if all("%s_%s" % (n, p) in ok for p in ("A", "B", "AB")):
                de[n] = {t: ok[n + "_AB"][t] - ok[n + "_A"][t] - ok[n + "_B"][t] for t in tags}
        with open(os.path.join(args.work, "association.json"), "w") as f:
            json.dump(de, f, indent=0)
        print("--- association energies E(AB)-E(A)-E(B), complete triples: %d" % len(de))
        for a, b in pairs:
            print("%-11s vs %-7s %s" % (a, b, stats(de, a, b)))
        report(de, "complexes", lambda n: de[n])


def report(d, what, get):
    """Classify the entries where curcuma (defaults) and xtb differ."""
    key = natural
    differ = [n for n in d if abs(get(n)["cur"] - get(n)["xtb"]) * KCAL > THRESHOLD]
    # cur_ref == xtb: only the deliberate curcuma defaults differ from the reference
    by_default = [n for n in differ if abs(get(n)["cur_ref"] - get(n)["xtb"]) * KCAL <= THRESHOLD]
    # cur_ref == pprcht != xtb: reference split between pprcht and xtb
    split = [n for n in differ if n not in by_default
             and abs(get(n)["cur_ref"] - get(n)["pprcht"]) * KCAL <= THRESHOLD]
    other = [n for n in differ if n not in by_default and n not in split]
    print("%s with cur != xtb: %d" % (what, len(differ)))
    for label, lst in (("deliberate defaults (cur_ref == xtb)", by_default),
                       ("reference split (cur_ref == pprcht != xtb)", split),
                       ("unexplained (cur_ref != pprcht, != xtb)", other)):
        print("  %-45s %d  %s" % (label, len(lst), " ".join(sorted(lst, key=key))))


if __name__ == "__main__":
    main()
