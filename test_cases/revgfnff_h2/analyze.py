#!/usr/bin/env python3
"""Pre-registered analysis for pw_md_sweep.py (see STATUS.md). Claude Generated (Oct 2026)."""
import csv, math, random, sys, statistics as stt

DRAWS = 10000
SEED = 20260921


def load(path, dt=None):
    rows = []
    for r in csv.DictReader(open(path)):
        for k in ("temperature", "replicate", "natoms", "rows", "rc", "exploded", "nan", "rebuilds", "n_ge100", "nframes"):
            r[k] = int(float(r[k]))
        for k in ("dt_fs", "t_max_k", "epot_min_rel_kj", "max_step_kj", "min_hx_A", "min_hb_heavy_A",
                  "frac_hx13", "frac_hb24", "frac_contact", "frac_transfer", "frac_hfree", "duration_ps"):
            r[k] = float(r[k])
        if dt is None or r["dt_fs"] == dt:
            rows.append(r)
    return rows


def pairs(rows):
    d = {}
    for r in rows:
        d.setdefault((r["cell"], r["replicate"]), {})[r["arm"]] = r
    return {k: v for k, v in d.items() if "A0" in v and "A1" in v}


def fin(x):
    return x == x and abs(x) != float("inf")


def boot_mean_diff(pr, key, unit, rng):
    """mean of paired differences A1-A0 and its cluster-bootstrap SE (resample `unit` clusters)."""
    by = {}
    for (c, rep), v in pr.items():
        a, b = v["A1"][key], v["A0"][key]
        if fin(a) and fin(b):
            by.setdefault(v["A0"][unit], []).append(a - b)
    allv = [x for l in by.values() for x in l]
    if not allv:
        return float("nan"), float("nan"), 0, 0
    keys = list(by)
    ms = []
    for _ in range(DRAWS):
        pick = [by[keys[rng.randrange(len(keys))]] for _ in keys]
        s = sum(sum(l) for l in pick); n = sum(len(l) for l in pick)
        ms.append(s / n)
    return sum(allv) / len(allv), stt.pstdev(ms), len(keys), len(allv)


def boot_bad(pr, unit, rng, thr=100.0):
    by = {}
    for (c, rep), v in pr.items():
        by.setdefault(v["A0"][unit], []).append((v["A1"]["max_step_kj"] >= thr, v["A0"]["max_step_kj"] >= thr))
    keys = list(by)
    allv = [x for l in by.values() for x in l]
    p1 = sum(a for a, b in allv) / len(allv); p0 = sum(b for a, b in allv) / len(allv)
    dd = []
    for _ in range(DRAWS):
        pick = [by[keys[rng.randrange(len(keys))]] for _ in keys]
        n = sum(len(l) for l in pick)
        dd.append((sum(a for l in pick for a, b in l) - sum(b for l in pick for a, b in l)) / n)
    dd.sort()
    return p0, p1, p1 - p0, dd[int(0.025 * DRAWS)], dd[int(0.975 * DRAWS) - 1], len(allv)


def main(path, dt):
    rows = load(path, dt)
    pr = pairs(rows)
    cells = sorted({k[0] for k in pr})
    systems = sorted({v["A0"]["system"] for v in pr.values()})
    md5s = sorted({r["binary_md5"] for r in rows})
    print("dt %g fs: rows %d, pairs %d, cells %d, systems %d, binary md5 %s, rc!=0: %d"
          % (dt, len(rows), len(pr), len(cells), len(systems), ",".join(md5s), sum(r["rc"] != 0 for r in rows)))
    for arm in ("A0", "A1"):
        s = [r for r in rows if r["arm"] == arm]
        hard = [r for r in s if r["nan"] or r["t_max_k"] > 5 * r["temperature"]]
        print("  %s: runs %d  exploded(T>1.5x or NaN) %d  hard(T>5x or NaN) %d  NaN %d  rebuilds mean %.1f  "
              "frac_contact mean %.4f  min H..X %.3f  min D..A %.3f  epot_min_rel mean %.1f  bad>=100 %d  "
              "transfer mean %.4f  hfree mean %.4f"
              % (arm, len(s), sum(r["exploded"] for r in s), len(hard), sum(r["nan"] for r in s),
                 stt.mean(r["rebuilds"] for r in s), stt.mean(r["frac_contact"] for r in s if fin(r["frac_contact"])),
                 min(r["min_hx_A"] for r in s), min(r["min_hb_heavy_A"] for r in s),
                 stt.mean(r["epot_min_rel_kj"] for r in s if fin(r["epot_min_rel_kj"])),
                 sum(r["max_step_kj"] >= 100 for r in s),
                 stt.mean(r["frac_transfer"] for r in s if fin(r["frac_transfer"])),
                 stt.mean(r["frac_hfree"] for r in s if fin(r["frac_hfree"]))))
        if hard:
            print("    hard explosions: " + "; ".join("%s r%d t=%s" % (r["cell"], r["replicate"], r["explode_t_ps"]) for r in hard[:12]))
    for unit, tag in (("cell", "PRIMARY (clusters = cells)"), ("system", "robustness (clusters = systems)")):
        rng = random.Random(SEED)
        print("\n %s" % tag)
        e0 = sum(v["A0"]["exploded"] for v in pr.values()); e1 = sum(v["A1"]["exploded"] for v in pr.values())
        print("  C1 exploded runs A0 %d / A1 %d  -> %s" % (e0, e1, "met" if e1 <= e0 else "NOT met"))
        for key, crit, sign in (("frac_contact", "C2", +1), ("epot_min_rel_kj", "C3", -1),
                                ("frac_hx13", "C2a", +1), ("frac_hb24", "C2b", +1),
                                ("frac_transfer", "desc", 0), ("frac_hfree", "desc", 0),
                                ("min_hx_A", "desc", 0), ("min_hb_heavy_A", "desc", 0), ("rebuilds", "desc", 0)):
            m, se, nc, n = boot_mean_diff(pr, key, unit, rng)
            a0 = stt.mean(v["A0"][key] for v in pr.values() if fin(v["A0"][key]))
            a1 = stt.mean(v["A1"][key] for v in pr.values() if fin(v["A1"][key]))
            if sign > 0:
                verdict = "met" if m <= 2 * se else "NOT met"
            elif sign < 0:
                verdict = "met" if m >= -2 * se else "NOT met"
            else:
                verdict = ""
            print("  %-4s %-16s A0 %10.4f  A1 %10.4f  d %+10.4f +- %8.4f (%5.1f SE)  clusters %d pairs %d  %s"
                  % (crit, key, a0, a1, m, se, m / se if se > 0 else float("nan"), nc, n, verdict))
        p0, p1, dp, lo, hi, n = boot_bad(pr, unit, rng)
        worse = dp > 0 and lo > 0
        print("  C4   bad(max_step>=100) A0 %.4f  A1 %.4f  dp %+.4f [95%% %+.4f,%+.4f] n %d  -> %s"
              % (p0, p1, dp, lo, hi, n, "NOT met (A1 worse)" if worse else "met"))
    print("\n per temperature (descriptive): T  pairs  contact A0/A1  epot_min A0/A1  bad A0/A1  expl A0/A1  transfer A0/A1  hfree A0/A1")
    for T in sorted({v["A0"]["temperature"] for v in pr.values()}):
        s = [v for v in pr.values() if v["A0"]["temperature"] == T]
        f = lambda arm, k: stt.mean(v[arm][k] for v in s if fin(v[arm][k]))
        print("  %5d %4d  %.4f/%.4f  %8.1f/%8.1f  %2d/%2d  %2d/%2d  %.4f/%.4f  %.4f/%.4f" % (
            T, len(s), f("A0", "frac_contact"), f("A1", "frac_contact"), f("A0", "epot_min_rel_kj"), f("A1", "epot_min_rel_kj"),
            sum(v["A0"]["max_step_kj"] >= 100 for v in s), sum(v["A1"]["max_step_kj"] >= 100 for v in s),
            sum(v["A0"]["exploded"] for v in s), sum(v["A1"]["exploded"] for v in s),
            f("A0", "frac_transfer"), f("A1", "frac_transfer"), f("A0", "frac_hfree"), f("A1", "frac_hfree")))
    print("\n per cell (descriptive, n=6 each): cell  contact A0/A1  minHX A0/A1  minDA A0/A1  epot_min A0/A1  bad A0/A1  hfree A0/A1")
    for c in cells:
        s = [v for k, v in pr.items() if k[0] == c]
        f = lambda arm, k: stt.mean(v[arm][k] for v in s if fin(v[arm][k]))
        g = lambda arm, k: min(v[arm][k] for v in s)
        print("  %-14s %.3f/%.3f  %.2f/%.2f  %.2f/%.2f  %7.1f/%7.1f  %d/%d  %.3f/%.3f" % (
            c, f("A0", "frac_contact"), f("A1", "frac_contact"), g("A0", "min_hx_A"), g("A1", "min_hx_A"),
            g("A0", "min_hb_heavy_A"), g("A1", "min_hb_heavy_A"), f("A0", "epot_min_rel_kj"), f("A1", "epot_min_rel_kj"),
            sum(v["A0"]["max_step_kj"] >= 100 for v in s), sum(v["A1"]["max_step_kj"] >= 100 for v in s),
            f("A0", "frac_hfree"), f("A1", "frac_hfree")))


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 0.25)
