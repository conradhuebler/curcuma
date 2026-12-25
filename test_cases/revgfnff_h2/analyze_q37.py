#!/usr/bin/env python3
# Claude Generated (Dec 2026) - RWP-Q Q37 analysis; bootstrap seed 1, 20000 reps, reactions as units.
import json, math, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import gmtkn55_reactions as G
import mor41_validation as M
AU = 627.509474
ARMS = "ABCD"
NB = 20000
METALS = set("Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Ac Th Pa U Np Pu".split())
E = {a: {k: v["e"] for k, v in json.load(open(HERE / "out/static" / f"energies_{a}.json")).items()} for a in ARMS}

def elements(xyz_text):
    return {l.split()[0].capitalize() for l in xyz_text.splitlines()[2:] if l.strip()}
def metal_struct(path):
    return bool(elements(path.read_text()) & METALS)

# ---------------- GMTKN55
rx, problems = G.load_reactions(strict=False)
print("problems:", len(problems))
def gen(a):
    en = {k[8:]: v for k, v in E[a].items() if k.startswith("GMTKN55/")}  # 'dir/name'
    return {id(r): G.evaluate(r, en) for r in rx}
V = {a: gen(a) for a in ARMS}
subs = sorted({r.subset for r in rx})
by = defaultdict(list)
for r in rx: by[r.subset].append(r)
refabs = {s: np.mean([abs(r.ref) for r in by[s]]) for s in subs}
mean_abs = np.mean([refabs[s] for s in subs])
nref = {s: len(by[s]) for s in subs}
Ntot = sum(nref.values())
fac = {s: nref[s] * mean_abs / refabs[s] for s in subs}
err = {a: {s: np.array([np.nan if V[a][id(r)] is None else V[a][id(r)] - r.ref for r in by[s]]) for s in subs} for a in ARMS}
metal_cache = {}
def rx_metal(r):
    if id(r) not in metal_cache:
        d = G.TESTSET / G.structure_dir(r.subset)
        metal_cache[id(r)] = any(metal_struct(d / s / "struc.xyz") for s in r.species)
    return metal_cache[id(r)]
metal = {s: np.array([rx_metal(r) for r in by[s]]) for s in subs}
openshell = {s: np.array([G.reaction_flags(r)[1] for r in by[s]]) for s in subs}

def mad(e): return np.nanmean(np.abs(e)) if np.isfinite(e).any() else np.nan
def wtmad(errd, mask=None):
    num = den = 0.0
    for s in subs:
        e = errd[s] if mask is None else errd[s][~mask[s]]
        if not np.isfinite(e).any(): continue
        num += fac[s] * mad(e); den += nref[s]
    return num / den
rng = np.random.default_rng(1)
# common stratified indices: draw once per rep per subset (same for all arms)
idx = {s: rng.integers(0, nref[s], size=(NB, nref[s])) for s in subs}
def boot_subset(s, a, b):
    ea, eb = err[a][s], err[b][s]
    ok = np.isfinite(ea) & np.isfinite(eb)
    ea, eb = np.abs(ea[ok]), np.abs(eb[ok])
    if ok.sum() == 0: return None
    # map indices to available units: resample among available reactions
    n = ok.sum(); ii = rng.integers(0, n, size=(NB, n)) if False else idx[s][:, :n] % n
    d = eb[ii].mean(1) - ea[ii].mean(1)
    return d
def ci(d): return np.percentile(d, [2.5, 97.5])
def verdict(c): return "better" if c[1] < 0 else ("worse" if c[0] > 0 else "n.d.")

out = []
def P(s=""): out.append(s); print(s)

# paired-available set for total bootstrap
def total_boot(a, b, mask=None):
    ds = np.zeros(NB); den = 0.0
    for s in subs:
        ea, eb = err[a][s], err[b][s]
        ok = np.isfinite(ea) & np.isfinite(eb)
        if mask is not None: ok &= ~mask[s]
        if ok.sum() == 0: continue
        n = ok.sum(); ii = idx[s][:, :n] % n
        da = np.abs(ea[ok])[ii].mean(1); db = np.abs(eb[ok])[ii].mean(1)
        ds += fac[s] * (db - da); den += nref[s] if mask is None else (~mask[s]).sum() * 0 + nref[s]
    return ds / den
miss = {a: sum(np.isnan(err[a][s]).sum() for s in subs) for a in ARMS}
P(f"GMTKN55: {Ntot} reactions, {len(subs)} subset directories; missing reactions per arm: {miss}")
P("\n## GMTKN55 total (all reactions, open-shell included as in October)\n")
P("| arm | WTMAD-2 | MAD all | n | MAD closed-shell | n closed |")
P("|---|---:|---:|---:|---:|---:|")
for a in ARMS:
    allv = np.concatenate([err[a][s] for s in subs]); cs = np.concatenate([err[a][s][~openshell[s]] for s in subs])
    P(f"| {a} | {wtmad(err[a]):.2f} | {mad(allv):.2f} | {np.isfinite(allv).sum()} | {mad(cs):.2f} | {np.isfinite(cs).sum()} |")
P("\nPaired WTMAD-2 differences (bootstrap, stratified by subset, seed 1, 20000):\n")
P("| pair | diff | 95 % interval | verdict |"); P("|---|---:|---|---|")
for a, b in [("A","B"), ("A","C"), ("A","D"), ("C","B"), ("D","B")]:
    d = total_boot(a, b); pt = wtmad(err[b]) - wtmad(err[a]); c = ci(d)
    P(f"| {b} - {a} | {pt:+.2f} | [{c[0]:+.2f}, {c[1]:+.2f}] | {verdict(c)} |")
# closed-shell WTMAD-2 with the fixed factors
P("\nWTMAD-2 closed-shell reactions only (factors fixed from the full set):\n")
P("| arm | WTMAD-2 closed |"); P("|---|---:|")
for a in ARMS: P(f"| {a} | {wtmad(err[a], openshell):.2f} |")
d = total_boot("A","B", openshell); P(f"B - A closed-shell: {wtmad(err['B'],openshell)-wtmad(err['A'],openshell):+.2f} [{ci(d)[0]:+.2f}, {ci(d)[1]:+.2f}]")
P("\n## GMTKN55 metal-containing vs not (reactions with any structure with a metal element)\n")
P("| group | n | MAD A | MAD B | MAD C | MAD D | B - A [95 %] |"); P("|---|---:|---:|---:|---:|---:|---|")
for name, sel in [("metal", True), ("no metal", False)]:
    rows = {a: np.concatenate([err[a][s][metal[s] == sel] for s in subs]) for a in ARMS}
    n = int(sum((metal[s] == sel).sum() for s in subs))
    dd = np.zeros(NB)
    ea, eb = np.abs(rows["A"]), np.abs(rows["B"]); ok = np.isfinite(ea) & np.isfinite(eb)
    ii = rng.integers(0, ok.sum(), size=(NB, ok.sum())) if ok.sum() else None
    if ii is not None:
        dd = eb[ok][ii].mean(1) - ea[ok][ii].mean(1); c = ci(dd); dtxt = f"{mad(rows['B'])-mad(rows['A']):+.2f} [{c[0]:+.2f}, {c[1]:+.2f}]"
    else: dtxt = "-"
    P(f"| {name} | {n} | " + " | ".join(f"{mad(rows[a]):.2f}" for a in ARMS) + f" | {dtxt} |")
P("\n## GMTKN55 per subset: MAD (kcal/mol), n = reactions; B - A with 95 % interval\n")
P("| subset | n | A | B | C | D | B - A [95 %] | verdict | WT2 contribution A / B |"); P("|---|---:|---:|---:|---:|---:|---|---|---|")
sub_rows = []
for s in subs:
    d = boot_subset(s, "A", "B"); c = ci(d); pt = mad(err["B"][s]) - mad(err["A"][s])
    v = verdict(c) + (" (n<10)" if nref[s] < 10 else "")
    ctr = lambda a: fac[s] * mad(err[a][s]) / Ntot
    P(f"| {s} | {nref[s]} | " + " | ".join(f"{mad(err[a][s]):.2f}" for a in ARMS) + f" | {pt:+.2f} [{c[0]:+.2f}, {c[1]:+.2f}] | {v} | {ctr('A'):.2f} / {ctr('B'):.2f} |")
    sub_rows.append((s, nref[s], pt, v))
vc = defaultdict(int)
for r in sub_rows: vc[r[3].split()[0]] += 1
P(f"\nVerdict counts over {len(subs)} subsets (B vs A): {dict(vc)}")
P("\n### Official categories (WTMAD-2 by category)\n")
P("| category | n | A | B | C | D |"); P("|---|---:|---:|---:|---:|---:|")
for cat, ss in G.OFFICIAL_CATEGORY.items():
    ss = [s for s in ss if s in subs]
    def wt(a):
        num = sum(fac[s] * mad(err[a][s]) for s in ss); den = sum(nref[s] for s in ss); return num / den
    P(f"| {cat} | {sum(nref[s] for s in ss)} | " + " | ".join(f"{wt(a):.2f}" for a in ARMS) + " |")

# ---------------- MOR41
P("\n## MOR41 (41 reactions, all structures metal-organic)\n")
M.cache = None
rxm = M.parse_reactions()
def mor_err(a):
    out = []
    for r in rxm:
        tot = 0.0
        for nme, c in r["terms"].items():
            e = E[a].get(f"MOR41/{nme}")
            if e is None: tot = None; break
            tot += c * e
        out.append(np.nan if tot is None else tot * AU - r["ref"])
    return np.array(out)
me = {a: mor_err(a) for a in ARMS}
P("| arm | n | MAD | MD | max abs | missing |"); P("|---|---:|---:|---:|---:|---:|")
for a in ARMS:
    e = me[a]; P(f"| {a} | {np.isfinite(e).sum()} | {mad(e):.2f} | {np.nanmean(e):+.2f} | {np.nanmax(np.abs(e)):.1f} | {np.isnan(e).sum()} |")
def pair_boot(ea, eb, n_units):
    ok = np.isfinite(ea) & np.isfinite(eb); ea, eb = np.abs(ea[ok]), np.abs(eb[ok])
    ii = rng.integers(0, ok.sum(), size=(NB, ok.sum()))
    return eb[ii].mean(1) - ea[ii].mean(1), ea.mean(), eb.mean()
P("\n| pair | diff MAD | 95 % interval | verdict |"); P("|---|---:|---|---|")
for a, b in [("A","B"), ("A","C"), ("A","D"), ("C","B"), ("D","B")]:
    d, ma, mb = pair_boot(me[a], me[b], 41); c = ci(d); P(f"| {b} - {a} | {mb-ma:+.2f} | [{c[0]:+.2f}, {c[1]:+.2f}] | {verdict(c)} |")

# ---------------- S30L-CI
P("\n## S30L-CI (30 complexes, association energies)\n")
refs = [float(x) for x in (REPO / "test_cases/s30lci_test_set/reference_s30lci").read_text().split()]
def s30(a):
    o = []
    for i in range(1, 31):
        ks = [E[a].get(f"S30LCI/{i}/{p}") for p in ("AB", "A", "B")]
        o.append(np.nan if None in ks else (ks[0] - ks[1] - ks[2]) * AU - refs[i - 1])
    return np.array(o)
se = {a: s30(a) for a in ARMS}
metal_c = np.array([any(metal_struct(REPO / f"test_cases/s30lci_test_set/{i}/{p}/coord") if False else bool({l.split()[3].capitalize() for l in (REPO / f"test_cases/s30lci_test_set/{i}/{p}/coord").read_text().splitlines() if len(l.split()) >= 4 and not l.startswith("$")} & METALS) for p in ("AB",)) for i in range(1, 31)])
P(f"complexes with a metal element in AB: {int(metal_c.sum())} (n={len(metal_c)})\n")
P("| arm | n | MAD | MD | max abs | MAD metal-free | n | MAD with metal | n |"); P("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
for a in ARMS:
    e = se[a]; P(f"| {a} | {np.isfinite(e).sum()} | {mad(e):.2f} | {np.nanmean(e):+.2f} | {np.nanmax(np.abs(e)):.1f} | {mad(e[~metal_c]):.2f} | {int((~metal_c).sum())} | {mad(e[metal_c]) if metal_c.any() else float('nan'):.2f} | {int(metal_c.sum())} |")
P("\n| pair | diff MAD | 95 % interval | verdict |"); P("|---|---:|---|---|")
for a, b in [("A","B"), ("A","C"), ("A","D"), ("C","B"), ("D","B")]:
    d, ma, mb = pair_boot(se[a], se[b], 30); c = ci(d); P(f"| {b} - {a} | {mb-ma:+.2f} | [{c[0]:+.2f}, {c[1]:+.2f}] | {verdict(c)} |")
P("\nper complex error (kcal/mol), A | B:")
P(" ".join(f"{i+1}:{se['A'][i]:+.1f}|{se['B'][i]:+.1f}" for i in range(30)))
(HERE / "results_q37.md").write_text("\n".join(out) + "\n")
