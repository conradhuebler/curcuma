#!/usr/bin/env python3
# Claude Generated (Dec 2026)
"""MOR41 with native gqc-rxn-3c against the published GQC-Rxn-3c v1.3 predictions.

Reference for "published": manifests/v13/MOR41_v13.json of github.com/jinzhezenggroup/gqc-rxn-3c (MIT licence), which holds
per reaction the prediction of the authors' PySCF plugin (pred_kcal_mol, grid level 3, DF) and the DLPNO reference
(ref_kcal_mol). Structures: test_cases/MOR41-testset (scripts/fetch_testset.py fetch mor41), closed shell, charge 0.
Energies are cached in _run_gqc/energies.json (key = structure + options); curcuma options are part of the key.

    python scripts/gqc_mor41_compare.py --published MOR41_v13.json [--jobs 4 --threads 6] [--only 1 2 3] [--ri jk]
"""
import argparse, json, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TESTSET = REPO / "test_cases" / "MOR41-testset"
RUN = TESTSET / "_run_gqc"
HARTREE = 627.5094740631


def parse_reactions():
    rx = {}
    for line in (TESTSET / "reactions.dat").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        head, rest = line.split(None, 2)[:2], line.split(None, 2)[2]
        prod, reac = rest.split("|")
        def side(s):
            t = s.split()
            return [(int(t[i]), t[i + 1]) for i in range(0, len(t), 2)]
        rx[int(head[0])] = (float(head[1]), side(prod), side(reac))
    return rx


def energy(name, opts, threads, curcuma):
    d = RUN / name
    d.mkdir(parents=True, exist_ok=True)
    xyz = d / "mol.xyz"
    xyz.write_text((TESTSET / name / "mol.xyz").read_text())
    cmd = [str(curcuma), "-sp", str(xyz), "-method", "gqc-rxn-3c", "-qm.grid", "sg3", "-verbosity", "1", "-no_bmt",
           "-threads", str(threads), "-scf_allow_unconverged", "false"] + opts
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=d)
    m = re.search(r"gqc-rxn-3c Final Energy: (\S+) Eh", r.stdout)
    return float(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--published", required=True)
    ap.add_argument("--curcuma", default=str(REPO / "release" / "curcuma"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--only", type=int, nargs="*")
    ap.add_argument("--ri", default="jk", help="-qm.ri value (the plugin uses density fitting: jk)")
    a = ap.parse_args()
    rx = parse_reactions()
    pub = {int(x["id"].split("_")[1]): x for x in json.load(open(a.published))["reactions"]}
    ids = a.only or sorted(rx)
    opts = ["-qm.ri", a.ri]
    cache_f = RUN / "energies.json"
    RUN.mkdir(exist_ok=True)
    cache = json.load(open(cache_f)) if cache_f.exists() else {}
    key = lambda n: n + "|" + " ".join(opts)
    need = sorted({n for i in ids for _, n in rx[i][1] + rx[i][2] if key(n) not in cache or cache[key(n)] is None})
    print("structures to compute:", len(need), flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        for n, e in zip(need, ex.map(lambda n: energy(n, opts, a.threads, a.curcuma), need)):
            cache[key(n)] = e
            json.dump(cache, open(cache_f, "w"), indent=1)
            print(n, e, flush=True)
    print("\n id  curcuma   published  diff(curcuma-pub)   DLPNO ref")
    diffs, errs_c, errs_p = [], [], []
    for i in ids:
        ref, prod, reac = rx[i]
        es = [cache.get(key(n)) for _, n in prod + reac]
        if None in es:
            print("%3d  (SCF failed or missing)" % i)
            continue
        de = (sum(c * cache[key(n)] for c, n in prod) - sum(c * cache[key(n)] for c, n in reac)) * HARTREE
        p = pub[i]["pred_kcal_mol"]
        diffs.append(de - p); errs_c.append(de - ref); errs_p.append(p - ref)
        print("%3d %9.3f %9.3f %8.3f %9.2f" % (i, de, p, de - p, ref))
    if diffs:
        n = len(diffs)
        mae = lambda v: sum(abs(x) for x in v) / n
        print("\nn=%d  MAE(curcuma-published) %.3f  max %.3f  MD %.3f kcal/mol" % (n, mae(diffs), max(abs(x) for x in diffs), sum(diffs) / n))
        print("MAE vs DLPNO: curcuma %.3f, published %.3f kcal/mol" % (mae(errs_c), mae(errs_p)))


if __name__ == "__main__":
    main()
