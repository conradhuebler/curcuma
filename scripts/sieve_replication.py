#!/usr/bin/env python3
"""F0.3 replication: GFN-FF sieve of raw ConfSearch snapshots and funnel metric
"after optimisation on the candidate surface" (docs/REV_GFNFF_F03_SIEVE_2026-12-07.md).

Claude Generated (Dec 7, 2026), AI-generated, machine-tested only.

Input: one ConfSearch repetition of the peptide WEKLQ, a pair of files
  <prefix>.s1_explore.gfn2.xyz  raw snapshots, header carries the gfn2 single-point energy
  <prefix>.s2_relax.gfn2.xyz    gfn2-optimised structures of the same snapshots (same label)
Pairs are matched by the frame label (first token of the comment line); frames present in
only one file are dropped and counted. No gfn2 calculation is made here; only GFN-FF
single points and GFN-FF optimisations with the given curcuma binary (1 thread each).

Usage: sieve_replication.py PREFIX_PATH CURCUMA_BIN WORKDIR [--no-opt]
  PREFIX_PATH e.g. .../input.cycle04_T450K_r3  (without the .s1_/.s2_ part)
Writes WORKDIR/ff_cache.json (cache; keys = label) and prints a JSON metrics summary.
"""
import json, math, os, re, subprocess, sys
import numpy as np

EH2KJ = 2625.499638


def read_xyz(path):
    L = open(path).read().split("\n")
    i, out = 0, []
    while i < len(L) and L[i].strip().isdigit():
        n = int(L[i]); c = L[i + 1]
        lab = c.split()[0]
        m = re.search(r"Energy = (-?\d+\.\d+)", c)
        sym = [l.split()[0] for l in L[i + 2:i + 2 + n]]
        g = np.array([[float(x) for x in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])
        out.append(dict(label=lab, E=float(m.group(1)) if m else float("nan"), sym=sym, xyz=g))
        i += n + 2
    return out


def write_xyz(path, fr):
    with open(path, "w") as f:
        f.write("%d\n%s\n" % (len(fr["sym"]), fr["label"]))
        for s, p in zip(fr["sym"], fr["xyz"]):
            f.write("%-2s %14.8f %14.8f %14.8f\n" % (s, *p))


def kabsch_rmsd(a, b):
    a = a - a.mean(0); b = b - b.mean(0)
    u, s, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    D = np.diag([1, 1, d])
    r = u @ D @ vt
    return float(np.sqrt(((a @ r - b) ** 2).sum() / len(a)))


def rank(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort"); r = np.empty(len(x)); r[order] = np.arange(len(x))
    # average ties
    for v in np.unique(x):
        idx = np.where(x == v)[0]
        if len(idx) > 1:
            r[idx] = r[idx].mean()
    return r


def spearman(x, y):
    return float(np.corrcoef(rank(x), rank(y))[0, 1])


def ff_calc(cur, work, label, fr, do_opt):
    """GFN-FF single point and optimisation, own directory per structure (topo.json cache trap)."""
    d = os.path.join(work, "s", re.sub(r"[^A-Za-z0-9_.-]", "_", label))
    os.makedirs(d, exist_ok=True)
    inp = os.path.join(d, "x.xyz"); write_xyz(inp, fr)
    res = {}
    o = subprocess.run([cur, "-sp", "x.xyz", "-method", "gfnff", "-threads", "1", "-verbosity", "1", "-no_bmt"],
                       cwd=d, capture_output=True, text=True, errors="replace")
    m = re.search(r"gfnff Final Energy:\s*(-?\d+\.\d+)", o.stdout)
    res["E_sp"] = float(m.group(1)) if m else None
    if do_opt:
        subprocess.run([cur, "-opt", "x.xyz", "-method", "gfnff", "-threads", "1", "-verbosity", "1", "-no_bmt"],
                       cwd=d, capture_output=True, text=True, errors="replace")
        p = os.path.join(d, "x.opt.xyz")
        if os.path.exists(p):
            o2 = read_xyz(p)[-1]
            res["E_opt"] = o2["E"]; res["xyz_opt"] = o2["xyz"].round(6).tolist()
    return res


def retention(score, depth_E, frac, ntop=10):
    """number of the ntop deepest (by depth_E) kept when the lowest `frac` of `score` is kept"""
    n = len(score); k = int(math.ceil(frac * n))
    top = set(np.argsort(depth_E)[:ntop]); kept = set(np.argsort(score)[:k])
    return len(top & kept), k


def random_expect(n, k, ntop=10):
    return ntop * k / n


def main():
    prefix, cur, work = sys.argv[1:4]
    do_opt = "--no-opt" not in sys.argv
    os.makedirs(work, exist_ok=True)
    ex = read_xyz(prefix + ".s1_explore.gfn2.xyz"); rl = read_xyz(prefix + ".s2_relax.gfn2.xyz")
    rd = {f["label"]: f for f in rl}
    pairs = [(f, rd[f["label"]]) for f in ex if f["label"] in rd]
    cpath = os.path.join(work, "ff_cache.json")
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    for i, (s, r) in enumerate(pairs):
        c = cache.get(s["label"])
        if c is None or c.get("E_sp") is None or (do_opt and "E_opt" not in c):
            cache[s["label"]] = ff_calc(cur, work, s["label"], s, do_opt)
            if i % 20 == 0:
                json.dump(cache, open(cpath, "w"))
    json.dump(cache, open(cpath, "w"))
    pairs = [(s, r) for s, r in pairs if cache[s["label"]].get("E_sp") is not None]
    n = len(pairs)
    E_g2opt = np.array([r["E"] for s, r in pairs]) * EH2KJ
    E_g2sp = np.array([s["E"] for s, r in pairs]) * EH2KJ
    E_ffsp = np.array([cache[s["label"]]["E_sp"] for s, r in pairs]) * EH2KJ
    out = dict(prefix=os.path.basename(prefix), n_explore=len(ex), n_relax=len(rl), n_pairs=n)
    out["relax_median_kJ"] = float(np.median(E_g2sp - E_g2opt))
    out["rho_ffsp_vs_g2opt"] = spearman(E_ffsp, E_g2opt)
    out["rho_g2sp_vs_g2opt"] = spearman(E_g2sp, E_g2opt)
    deepest = int(np.argmin(E_g2opt))
    out["deepest_rank_ffsp"] = int(rank(E_ffsp)[deepest]) + 1
    out["deepest_rank_g2sp"] = int(rank(E_g2sp)[deepest]) + 1
    ret = {}
    for fr in (0.10, 0.15, 0.20, 0.25, 0.30):
        a, k = retention(E_ffsp, E_g2opt, fr); b, _ = retention(E_g2sp, E_g2opt, fr)
        ret[str(fr)] = dict(k=k, ffsp=a, g2sp=b, random=round(random_expect(n, k), 2))
    out["retention_top10"] = ret
    # a variant: top ten counted only among distinct minima is not attempted here (no dedup)
    if do_opt:
        ok = [i for i, (s, r) in enumerate(pairs) if "E_opt" in cache[s["label"]]]
        E_ffopt = np.array([cache[pairs[i][0]["label"]]["E_opt"] for i in ok]) * EH2KJ
        sub = np.array(ok)
        rm = [kabsch_rmsd(np.array(cache[pairs[i][0]["label"]]["xyz_opt"]), pairs[i][1]["xyz"]) for i in ok]
        rm0 = [kabsch_rmsd(pairs[i][0]["xyz"], pairs[i][1]["xyz"]) for i in ok]
        out["n_opt"] = len(ok)
        out["rmsd_ffopt_to_g2min_median"] = float(np.median(rm))
        out["rmsd_ffopt_to_g2min_q25_q75"] = [float(np.percentile(rm, 25)), float(np.percentile(rm, 75))]
        out["rmsd_snapshot_to_g2min_median"] = float(np.median(rm0))
        heavy = np.array([x != "H" for x in pairs[0][0]["sym"]])
        rmh = [kabsch_rmsd(np.array(cache[pairs[i][0]["label"]]["xyz_opt"])[heavy], pairs[i][1]["xyz"][heavy]) for i in ok]
        out["rmsd_heavy_ffopt_to_g2min_median"] = float(np.median(rmh))
        top = np.argsort(E_g2opt)[:10]
        pw = [kabsch_rmsd(pairs[a][1]["xyz"], pairs[b][1]["xyz"]) for ai, a in enumerate(top) for b in top[ai + 1:]]
        out["top10_pairwise_rmsd_min_median"] = [float(np.min(pw)), float(np.median(pw))]
        top_i = [int(np.where(sub == t)[0][0]) for t in top if t in set(sub)]
        out["rmsd_ffopt_to_g2min_top10_median"] = float(np.median([rm[i] for i in top_i])) if top_i else None
        out["rho_ffopt_vs_g2opt"] = spearman(E_ffopt, E_g2opt[sub])
        ret2 = {}
        for fr in (0.10, 0.15, 0.20, 0.25, 0.30):
            a, k = retention(E_ffopt, E_g2opt[sub], fr)
            ret2[str(fr)] = dict(k=k, ffopt=a, random=round(random_expect(len(ok), k), 2))
        out["retention_top10_after_ffopt"] = ret2
        out["deepest_rank_ffopt"] = int(rank(E_ffopt)[int(np.argmin(E_g2opt[sub]))]) + 1
    # ten deepest DISTINCT gfn2 minima (greedy, all-atom Kabsch RMSD > 0.75 A to every earlier pick;
    # no permutation mapping, so symmetric rotamers count as distinct)
    picks = []
    for i in np.argsort(E_g2opt):
        if all(kabsch_rmsd(pairs[i][1]["xyz"], pairs[j][1]["xyz"]) > 0.75 for j in picks):
            picks.append(int(i))
        if len(picks) == 10:
            break
    dist = {}
    for fr in (0.10, 0.15, 0.20, 0.25, 0.30):
        k = int(math.ceil(fr * n)); kept = set(np.argsort(E_ffsp)[:k]); kg = set(np.argsort(E_g2sp)[:k])
        dist[str(fr)] = dict(ffsp=len(kept & set(picks)), g2sp=len(kg & set(picks)))
        if do_opt:
            sub_pos = {int(t): q for q, t in enumerate(sub)}
            ko = set(int(sub[q]) for q in np.argsort(E_ffopt)[:int(math.ceil(fr * len(sub)))])
            dist[str(fr)]["ffopt"] = len(ko & set(picks))
    out["retention_distinct_top10"] = dist
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(work, "metrics.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
