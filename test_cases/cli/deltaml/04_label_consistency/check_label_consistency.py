"""Stored Delta-ML labels against fresh single points - Claude Generated (Dec 22, 2026).

Usage: check_label_consistency.py <dataset.json> <input.xyz> <fresh dir> <tol_E Eh> <tol_G Eh/A>

The dataset written by -activelearn holds, per structure, geometry (flat, Angstrom), energy_base, gradient_base, energy_ref and
gradient_ref. <fresh dir>/fNNN/{base,ref}.grad are the -dump_gradient files of single points on frame NNN of the input (energy in
the second header line, gradient rows in Eh/Angstrom). Checks, for every structure k:
  - the stored geometry is frame k of the input (order, 1e-6 A)
  - |E_stored - E_fresh| <= tol_E and max |g_stored - g_fresh| <= tol_G for base and reference
Exit 0 = all pass, 1 = a check failed, 2 = unreadable input.
(Named check_*.py because .gitignore excludes compare_*.py, which is why the first version of this helper was never committed.)
"""
import json
import re
import sys


def read_xyz_frames(path):
    lines = open(path).read().split("\n")
    frames, i = [], 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0])
        frames.append([[float(x) for x in l.split()[1:4]] for l in lines[i + 2:i + 2 + n]])
        i += n + 2
    return frames


def read_grad(path):
    lines = open(path).read().split("\n")
    e = float(re.search(r"energy\s+(\S+)\s+Eh", lines[1]).group(1))
    g = [float(x) for l in lines[2:] if l.strip() for x in l.split()[:3]]
    return e, g


def main():
    if len(sys.argv) != 6:
        print(__doc__)
        return 2
    ds_path, xyz_path, fresh, tol_e, tol_g = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
    try:
        ds = json.load(open(ds_path))["structures"]
        frames = read_xyz_frames(xyz_path)
    except (OSError, ValueError, KeyError) as exc:
        print("cannot read input: %s" % exc)
        return 2
    if len(ds) != len(frames):
        print("FAIL: %d stored structures, %d input frames" % (len(ds), len(frames)))
        return 1
    bad = 0
    worst = {"energy_base": 0.0, "energy_ref": 0.0, "gradient_base": 0.0, "gradient_ref": 0.0}
    for k, s in enumerate(ds):
        flat = [x for row in frames[k] for x in row]
        dg = max(abs(a - b) for a, b in zip(s["geometry"], flat)) if len(s["geometry"]) == len(flat) else float("inf")
        if dg > 1e-6:
            print("FAIL: structure %d is not input frame %d (geometry differs by %.3e A)" % (k, k, dg))
            bad += 1
            continue
        for tag in ("base", "ref"):
            e, g = read_grad("%s/f%03d/%s.grad" % (fresh, k, tag))
            de = abs(s["energy_" + tag] - e)
            dgr = max(abs(a - b) for a, b in zip(s["gradient_" + tag], g))
            worst["energy_" + tag] = max(worst["energy_" + tag], de)
            worst["gradient_" + tag] = max(worst["gradient_" + tag], dgr)
            if de > tol_e or dgr > tol_g:
                print("FAIL: structure %d %s: dE %.3e (tol %.1e), dg %.3e (tol %.1e)" % (k, tag, de, tol_e, dgr, tol_g))
                bad += 1
    print("structures %d, largest deviation: " % len(ds) + ", ".join("%s %.2e" % kv for kv in worst.items()))
    print("PASS" if bad == 0 else "FAIL: %d check(s)" % bad)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
