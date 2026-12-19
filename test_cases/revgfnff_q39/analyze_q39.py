#!/usr/bin/env python3
# Claude Generated (Dec 2026) - RWP-Q Q39: decomposition of the metal errors from Q37 energies (no new runs).
import json, sys, csv
from collections import defaultdict
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import gmtkn55_reactions as G
import mor41_validation as M
AU = 627.509474
ARMS = "ABCD"; NAME = {"A": "gfnff", "B": "b2", "C": "b1s", "D": "b0"}
METALS = set("Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Ac Th Pa U Np Pu".split())
E = {a: {k: v["e"] for k, v in json.load(open(HERE.parent / "revgfnff_q37" / f"energies_{a}.json")).items()} for a in ARMS}
def elems(t): return {l.split()[0].capitalize() for l in t.splitlines()[2:] if l.strip()}
out = []
def P(s=""): out.append(s); print(s)

rows = []  # dict per reaction
# GMTKN55
rx, _ = G.load_reactions(strict=False)
for r in rx:
    d = G.TESTSET / G.structure_dir(r.subset)
    ms = set(); mcharge = []
    for s in r.species:
        el = elems((d / s / "struc.xyz").read_text()) & METALS
        ms |= el
        if el:
            q = G.structure_meta(r.subset, s)[0]; mcharge.append(q)
    if not ms: continue
    vals = {a: G.evaluate(r, {k[8:]: v for k, v in E[a].items() if k.startswith("GMTKN55/")}) for a in ARMS}
    ch, os_ = G.reaction_flags(r)
    rows.append(dict(set="GMTKN55", sub=r.subset, id=f"{r.subset}#{r.index}", label=r.label, ref=r.ref, metals=sorted(ms),
                     mq=mcharge, charged=ch, open=os_, **{a: (None if vals[a] is None else vals[a]-r.ref) for a in ARMS}))
# MOR41
for r in M.parse_reactions():
    ms = set()
    for n in r["terms"]:
        ms |= elems((REPO/"test_cases/MOR41-testset"/n/"mol.xyz").read_text()) & METALS
    vals = {}
    for a in ARMS:
        t = 0.0
        for n, c in r["terms"].items(): t += c * E[a][f"MOR41/{n}"]
        vals[a] = t * AU - r["ref"]
    lab = " ".join(f"{c:+d}*{n}" for n, c in r["terms"].items())
    rows.append(dict(set="MOR41", sub="MOR41", id=f"MOR41#{r['id']}", label=lab, ref=r["ref"], metals=sorted(ms), mq=[0], charged=False, open=False, **vals))
json.dump(rows, open(HERE / "metal_reactions.json", "w"), indent=0)
with open(HERE / "metal_reactions.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["set", "subset", "id", "ref", "metals", "charged", "open", "err_gfnff", "err_b2", "err_b1s", "err_b0", "label"])
    for r in rows: w.writerow([r["set"], r["sub"], r["id"], r["ref"], "+".join(r["metals"]), int(r["charged"]), int(r["open"]), *[("" if r[a] is None else f"{r[a]:.2f}") for a in ARMS], r["label"]])

def arr(rs, a): return np.array([np.nan if r[a] is None else r[a] for r in rs])
def mad(x): return np.nanmean(np.abs(x))
for sname in ("GMTKN55", "MOR41"):
    rs = [r for r in rows if r["set"] == sname]
    P(f"\n## {sname}: metal reactions n = {len(rs)}\n")
    P("| arm | n | MAD | MD | median abs | max abs | share of sum abs in top 10 | n |")
    P("|---|---:|---:|---:|---:|---:|---:|---:|")
    for a in ARMS:
        e = arr(rs, a); ae = np.sort(np.abs(e[np.isfinite(e)]))[::-1]
        P(f"| {NAME[a]} | {len(ae)} | {ae.mean():.1f} | {np.nanmean(e):+.1f} | {np.median(ae):.1f} | {ae.max():.1f} | {ae[:10].sum()/ae.sum():.2f} | 10 |")
    # top 10 by |error| for gfnff and for b2
    for a in "AB":
        e = arr(rs, a); o = np.argsort(-np.abs(np.nan_to_num(e)))[:10]
        P(f"\nTop 10 by |error| of {NAME[a]} (n = {len(rs)}; kcal/mol; err = calc - ref):\n")
        P("| id | ref | metals | gfnff | b2 | b1s | b0 | b2-gfnff |"); P("|---|---:|---|---:|---:|---:|---:|---:|")
        for i in o:
            r = rs[i]; f = lambda a_: "n/a" if r[a_] is None else f"{r[a_]:+.1f}"
            P(f"| {r['id']} | {r['ref']:.1f} | {'+'.join(r['metals'])} | {f('A')} | {f('B')} | {f('C')} | {f('D')} | {r['B']-r['A']:+.1f} |")
    # difference distribution
    ok = [r for r in rs if r["A"] is not None and r["B"] is not None]
    dB = np.array([r["B"]-r["A"] for r in ok]); dabs = np.array([abs(r["B"])-abs(r["A"]) for r in ok])
    P(f"\nb2 - gfnff signed shift (n = {len(ok)}): median {np.median(dB):+.1f}, quartiles {np.percentile(dB,25):+.1f} / {np.percentile(dB,75):+.1f}, max abs {np.abs(dB).max():.1f}; reactions with |shift| < 5: {int((np.abs(dB)<5).sum())}, > 50: {int((np.abs(dB)>50).sum())}")
    P(f"Change in |error| (b2 - gfnff): improved by > 10: {int((dabs<-10).sum())}, worsened by > 10: {int((dabs>10).sum())}, within 10: {int((np.abs(dabs)<=10).sum())} (n = {len(ok)}); sum of improvements {dabs[dabs<0].sum():.0f}, sum of worsenings {dabs[dabs>0].sum():.0f} kcal/mol")
    # sign
    for a in ARMS:
        e = arr(rs, a); e = e[np.isfinite(e)]
        P(f"{NAME[a]}: calc too negative (overbound, err < 0): {int((e<0).sum())}, underbound (err > 0): {int((e>0).sum())} (n = {len(e)})")
    # per subset
    if sname == "GMTKN55":
        P("\nPer subset (metal reactions only; MAD kcal/mol; n = reactions; share = subset sum |err gfnff| / total):\n")
        P("| subset | n | gfnff | b2 | b1s | b0 | MD gfnff | share |"); P("|---|---:|---:|---:|---:|---:|---:|---:|")
        tot = np.nansum(np.abs(arr(rs, "A")))
        by = defaultdict(list)
        for r in rs: by[r["sub"]].append(r)
        for s, v in sorted(by.items(), key=lambda kv: -np.nansum(np.abs(arr(kv[1], "A")))):
            P(f"| {s} | {len(v)} | " + " | ".join(f"{mad(arr(v,a)):.1f}" for a in ARMS) + f" | {np.nanmean(arr(v,'A')):+.1f} | {np.nansum(np.abs(arr(v,'A')))/tot:.2f} |")
    # per element n >= 3
    P(f"\nPer metal element (reactions containing the element in any structure; n >= 3 only; elements overlap):\n")
    P("| element | n | gfnff MAD | b2 MAD | b1s MAD | b0 MAD | MD gfnff | MD b2 |"); P("|---|---:|---:|---:|---:|---:|---:|---:|")
    byel = defaultdict(list)
    for r in rs:
        for m in r["metals"]: byel[m].append(r)
    for m, v in sorted(byel.items(), key=lambda kv: -len(kv[1])):
        if len(v) < 3: continue
        P(f"| {m} | {len(v)} | " + " | ".join(f"{mad(arr(v,a)):.1f}" for a in ARMS) + f" | {np.nanmean(arr(v,'A')):+.1f} | {np.nanmean(arr(v,'B')):+.1f} |")
    # charge / open
    P("\nCharged / open-shell split:\n")
    P("| class | n | gfnff MAD | b2 MAD |"); P("|---|---:|---:|---:|")
    for nm, f in [("neutral closed", lambda r: not r["charged"] and not r["open"]), ("charged", lambda r: r["charged"]), ("open shell", lambda r: r["open"])]:
        v = [r for r in rs if f(r)]
        if v: P(f"| {nm} | {len(v)} | {mad(arr(v,'A')):.1f} | {mad(arr(v,'B')):.1f} |")
    # reference size
    ref = np.array([abs(r["ref"]) for r in rs])
    P(f"\nReference |dE| median {np.median(ref):.1f} kcal/mol (n = {len(rs)}); err gfnff / |ref| median {np.median(np.abs(arr(rs,'A'))/np.maximum(ref,1)):.2f}")
open(HERE / "results_q39.md", "w").write("\n".join(out) + "\n")
