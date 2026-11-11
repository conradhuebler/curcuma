#!/usr/bin/env python3
# Claude Generated (Nov 2026)
"""Evaluate a curcuma method on the 345 sugar conformers with DLPNO-CCSD(T) reference energies.

Data: test_cases/reference_data/sugar_dlpno/sugar_dlpno_reference.json (energies, split) and the four
ensembles test_cases/structures/ensembles/sugar-*-dlpno-frames*.xyz. See docs/SUGAR_REFERENCE_SET.md.

Per frame one single point (`curcuma -sp <xyz> -method M -threads 1 -no_bmt <extra>`) in an own directory
(GFN-FF writes <name>.topo.json next to the input). Error of a conformer, per half (train, test) and in total:
  err = (E_model - E_model,ref) - (E_DLPNO - E_DLPNO,ref)   [kcal/mol],
ref = the frame with the lowest DLPNO energy of that half over all four sugars.

Usage: sugar_confs_eval.py --curcuma BIN --method revgfnff --extra "-gfnff.rev_well_table v3" --json out.json
"""
import argparse, hashlib, json, os, re, subprocess, sys, tempfile, shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REF = os.path.join(ROOT, "test_cases/reference_data/sugar_dlpno/sugar_dlpno_reference.json")
LIB = os.path.join(ROOT, "test_cases/structures")
EH2KCAL = 627.5094740631
SUGARS = ["aGlu", "bGlu", "aGal", "bGal"]


def read_frames(path):
    """Claude Generated: return list of (comment, [atom lines]) of a multi-frame xyz."""
    L = open(path).read().splitlines()
    i, out = 0, []
    while i < len(L) and L[i].strip():
        n = int(L[i].split()[0])
        out.append((L[i + 1], L[i + 2:i + 2 + n]))
        i += n + 2
    return out


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def run_one(job):
    """Claude Generated: single point of one frame; returns (id, energy in Eh or None)."""
    sid, atoms, curcuma, method, extra = job
    d = tempfile.mkdtemp(prefix="sugar_" + sid + "_")
    try:
        xyz = os.path.join(d, "mol.xyz")
        with open(xyz, "w") as f:
            f.write(f"{len(atoms)}\n{sid}\n" + "\n".join(atoms) + "\n")
        cmd = [curcuma, "-sp", "mol.xyz", "-method", method, "-threads", "1", "-no_bmt"] + extra
        r = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
        m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)", r.stdout)
        return sid, (float(m.group(1)) if m else None)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def rank(x):
    """Claude Generated: average ranks (ties share the mean rank)."""
    x = np.asarray(x, float)
    o = np.argsort(x, kind="stable")
    r = np.empty(len(x))
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[o[j + 1]] == x[o[i]]:
            j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return r


def spearman(a, b):
    """Claude Generated: Spearman rho = Pearson correlation of the ranks."""
    ra, rb = rank(a), rank(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def evaluate(entries, emodel, label):
    """Claude Generated: statistics of one subset; entries with missing model energy are counted and skipped."""
    ok = [e for e in entries if emodel.get(e["id"]) is not None]
    res = {"set": label, "n": len(ok), "missing": len(entries) - len(ok)}
    if len(ok) < 3:
        return res
    ref = min(ok, key=lambda e: e["E_dlpno_Eh"])
    err = {e["id"]: ((emodel[e["id"]] - emodel[ref["id"]]) - (e["E_dlpno_Eh"] - ref["E_dlpno_Eh"])) * EH2KCAL for e in ok}
    allerr = np.array(list(err.values()))
    res["reference_frame"] = ref["id"]
    res["MAD"] = float(np.mean(np.abs(allerr)))
    res["SD_all"] = float(np.std(allerr))
    sds, shifts = [], {}
    for s in SUGARS:
        v = np.array([err[e["id"]] for e in ok if e["sugar"] == s])
        if len(v):
            sds.append(float(np.std(v)))
            shifts[s] = float(np.mean(v))
    res["SD_within_sugar_mean"] = float(np.mean(sds))
    res["sugar_shift"] = shifts
    res["spearman"] = spearman([emodel[e["id"]] for e in ok], [e["E_dlpno_Eh"] for e in ok])
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--curcuma", default=os.environ.get("CURCUMA"), help="curcuma binary (default: $CURCUMA)")
    ap.add_argument("--method", default="gfnff")
    ap.add_argument("--extra", default="", help="extra curcuma arguments as one string")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--cache", default="sugar_confs_cache.json", help="energy cache (key: md5 of binary + method + extra + id)")
    ap.add_argument("--json", default=None, help="write the table as JSON")
    a = ap.parse_args()
    if not a.curcuma or not os.path.exists(a.curcuma):
        sys.exit("curcuma binary missing: --curcuma BIN or $CURCUMA")
    extra = a.extra.split()
    ref = json.load(open(REF))
    entries = ref["entries"]
    # frames and consistency check (tag in the comment line == id)
    atoms = {}
    for f in sorted({e["ensemble_file"] for e in entries}):
        fr = read_frames(os.path.join(LIB, f))
        for e in entries:
            if e["ensemble_file"] == f:
                com, at = fr[e["frame_index"]]
                if com.split()[0] != e["id"]:
                    sys.exit(f"frame {e['frame_index']} of {f} is {com.split()[0]}, expected {e['id']}")
                atoms[e["id"]] = at
    prefix = hashlib.md5((md5_file(a.curcuma) + "|" + a.method + "|" + " ".join(extra)).encode()).hexdigest()
    cache = {}
    if os.path.exists(a.cache):
        cache = json.load(open(a.cache))
    todo = [e["id"] for e in entries if f"{prefix}:{e['id']}" not in cache]
    print(f"binary md5 {md5_file(a.curcuma)}, method {a.method}, extra '{' '.join(extra)}': {len(entries)} frames, {len(todo)} to run")
    jobs = [(i, atoms[i], os.path.abspath(a.curcuma), a.method, extra) for i in todo]
    with ThreadPoolExecutor(a.jobs) as ex:
        for n, (sid, en) in enumerate(ex.map(run_one, jobs), 1):
            cache[f"{prefix}:{sid}"] = en
            if n % 50 == 0:
                json.dump(cache, open(a.cache, "w"))
    json.dump(cache, open(a.cache, "w"))
    emodel = {e["id"]: cache.get(f"{prefix}:{e['id']}") for e in entries}
    table = [evaluate([e for e in entries if e["split"] == h], emodel, h) for h in ("train", "test")]
    table.append(evaluate(entries, emodel, "all"))
    print(f"{'set':6s} {'n':>4s} {'miss':>4s} {'MAD':>6s} {'SD_all':>6s} {'SD_sug':>6s} {'Spearman':>8s}  shift per sugar (kcal/mol)")
    for t in table:
        if "MAD" not in t:
            print(t["set"], "too few energies")
            continue
        sh = " ".join(f"{s}={t['sugar_shift'][s]:+.2f}" for s in SUGARS if s in t["sugar_shift"])
        print(f"{t['set']:6s} {t['n']:4d} {t['missing']:4d} {t['MAD']:6.2f} {t['SD_all']:6.2f} {t['SD_within_sugar_mean']:6.2f} {t['spearman']:8.2f}  {sh}")
    if a.json:
        json.dump({"curcuma_md5": md5_file(a.curcuma), "method": a.method, "extra": a.extra, "table": table,
                   "energies_Eh": emodel}, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
