#!/usr/bin/env python3
"""H2 analysis per PREREG.md (Claude Generated, Dec 2026). Cluster bootstrap 2000 resamples, seed 20261225."""
import csv, glob, random, math, statistics as st
DRAWS, SEED = 2000, 20261225
def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k in ("t_max_k", "epot_min_rel_kj", "max_step_kj", "dt_fs", "duration_ps", "explode_t_ps"):
            try: r[k] = float(r[k])
            except ValueError: r[k] = float("nan")
        for k in ("replicate", "nan", "rc", "temperature"): r[k] = int(float(r[k]))
    return rows
def bad(r): return r["max_step_kj"] >= 100.0
def coll(r): return bool(r["nan"]) or r["t_max_k"] > 5 * r["temperature"] or r["epot_min_rel_kj"] < -150.0
def pair(rows, f):
    d = {}
    for r in rows: d.setdefault((r["cell"], r["replicate"], r["dt_fs"]), {})[r["arm"]] = r
    return [(k, int(f(v["A0"])), int(f(v["A1"]))) for k, v in d.items() if "A0" in v and "A1" in v]
def boot(ps, cluster):
    by = {}
    for k, a, b in ps: by.setdefault(cluster(k), []).append(b - a)
    keys = list(by); rng = random.Random(SEED); ms = []
    for _ in range(DRAWS):
        pick = [by[keys[rng.randrange(len(keys))]] for _ in keys]
        ms.append(sum(map(sum, pick)) / sum(map(len, pick)))
    ms.sort()
    flat = [x for l in by.values() for x in l]
    rng = random.Random(SEED + 1); ps_ = []
    for _ in range(DRAWS):
        s = [flat[rng.randrange(len(flat))] for _ in flat]; ps_.append(sum(s) / len(s))
    ps_.sort()
    return (sum(flat) / len(flat), ms[int(.025 * DRAWS)], ms[int(.975 * DRAWS) - 1], ps_[int(.025 * DRAWS)], ps_[int(.975 * DRAWS) - 1], len(flat), len(keys))
def report(name, rows, f):
    ps = pair(rows, f)
    m, lo, hi, plo, phi, n, nc = boot(ps, lambda k: k[0])
    n0 = sum(a for _, a, _ in ps); n1 = sum(b for _, _, b in ps)
    disc10 = sum(1 for _, a, b in ps if a == 0 and b == 1); disc01 = sum(1 for _, a, b in ps if a == 1 and b == 0)
    print(f"{name}: n={n} pairs, clusters={nc}; A0 {n0}/{n}={n0/n:.4f}  A1 {n1}/{n}={n1/n:.4f}  d={m:+.4f}  cluster95=[{lo:+.4f},{hi:+.4f}]  pair95=[{plo:+.4f},{phi:+.4f}]  discordant A1-only {disc10}, A0-only {disc01}")
    return m, lo, hi
if __name__ == "__main__":
    r25 = load("out/runs_dt0.25.csv")
    print("rc != 0:", sum(r["rc"] != 0 for r in r25), "of", len(r25), " md5:", {r["binary_md5"] for r in r25})
    print("== P1 (bad, dt 0.25, all T)"); p1 = report("P1 bad", r25, bad)
    report("P1' collapse(dt 0.25, all T) [descriptive]", r25, coll)
    for T in (600, 1200, 2000):
        report(f"  bad  T={T}", [r for r in r25 if r["temperature"] == T], bad)
        report(f"  coll T={T}", [r for r in r25 if r["temperature"] == T], coll)
    r2 = [r for r in r25 if r["temperature"] == 2000]
    for dt in ("0.125", "0.0625"): r2 += load(f"out/runs_2000K_dt{dt}.csv")
    print("== P2 (collapse, 2000 K, 3 dt)"); p2 = report("P2 collapse", r2, coll)
    report("  P2 bad [descriptive]", r2, bad)
    for dt in (0.25, 0.125, 0.0625): report(f"  coll dt={dt}", [r for r in r2 if r["dt_fs"] == dt], coll)
    for arm in ("A0", "A1"):
        s = [r for r in r2 if r["arm"] == arm and coll(r)]
        print(f"  {arm} collapsed {len(s)}: " + "; ".join(f"{r['cell']} r{r['replicate']} dt{r['dt_fs']} nan={r['nan']} Tmax={r['t_max_k']:.0f} Emin={r['epot_min_rel_kj']:.0f} t={r['explode_t_ps']}" for r in s))
    # time to collapse: first time T>1.5T or nan (explode_t_ps) among collapsed
    for arm in ("A0", "A1"):
        ts = [r["explode_t_ps"] for r in r2 if r["arm"] == arm and coll(r) and r["explode_t_ps"] == r["explode_t_ps"]]
        print(f"  {arm} time to first T>1.5T/NaN among collapsed (n={len(ts)}): median {st.median(ts) if ts else float('nan'):.3f} ps")
    print("== NH3 at 2000 K (nh3_3, nh3_h2o)")
    nh = [r for r in r2 if r["system"] in ("nh3_3", "nh3_h2o")]
    extra = []
    for f in sorted(glob.glob("out/runs_nh3_seed*.csv")):
        s = f.split("seed")[1].split(".")[0]
        for r in load(f): r["seed"] = int(s); extra.append(r)
    for arm in ("A0", "A1"):
        a = [r for r in nh if r["arm"] == arm]; b = [r for r in extra if r["arm"] == arm]
        print(f"  {arm}: replicate set n={len(a)} collapsed {sum(map(coll,a))}; extra seeds n={len(b)} ({len({r['seed'] for r in b})} seeds x 2 systems) collapsed {sum(map(coll,b))}; per system: " +
              ", ".join(f"{s} {sum(coll(r) for r in b if r['system']==s)}/{sum(1 for r in b if r['system']==s)}" for s in ("nh3_3", "nh3_h2o")))
    allnh = nh + extra
    ps = pair(allnh, coll) if False else None
    print("  rc != 0 in NH3 extra:", sum(r["rc"] != 0 for r in extra))
