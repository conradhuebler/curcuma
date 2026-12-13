#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q30 hold-out 4 pre-registration). Offline only: reads the stored Q29 single points
# (test_cases/revgfnff_q29/evaluate.json, new b2 md5 af2ddea1, arms def and v1a) and
#  (1) freezes the per-element constants of every arm from the 89 existing anions (35 training + 54 hold-out 1-3),
#  (2) simulates the power of the hold-out-4 criteria with the 54-species residual distribution as basis.
# No curcuma run, no ORCA run. usage: python3 power.py > power.out   (writes power.json)
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(f'{HERE}/../revgfnff_q29/evaluate.json'))['rows']
KJ = 4.184; SEED = 20261213
def kj(x): return f'{x:.2f} ({x*KJ:.1f})'

# ---------------------------------------------------------------- arms (quantity q; prediction error = q - c_Z, c_Z = mean q over the constant set)
# err = PA_model - PA_DLPNO; dT = T(HA) - T(A-); PA_model = sum dT.
ARMS = {
    'H-a  V1a, Bond kept, Coulomb x 0.4':   ('v1a', lambda r: r['err'] - 0.6 * r['dT']['Coulomb']),
    'H-b  V1a, Bond kept, Coulomb x 0.3':   ('v1a', lambda r: r['err'] - 0.7 * r['dT']['Coulomb']),
    'H-b  V1a, Bond kept, Coulomb x 0.5':   ('v1a', lambda r: r['err'] - 0.5 * r['dT']['Coulomb']),
    'M0   default b2, element constant':    ('def', lambda r: r['err']),
    'V1a  alone, element constant':         ('v1a', lambda r: r['err']),
    'K    element constant on the PA':      ('def', lambda r: -r['pa_dlpno']),   # q - c = -(PA_DLPNO - mean): residual of "predict the mean"
    'A    default, Bond removed, Coul x0.4': ('def', lambda r: r['err'] - r['dT']['Bond'] - 0.6 * r['dT']['Coulomb']),
    'D    default, Bond kept, Coul x0.4':   ('def', lambda r: r['err'] - 0.6 * r['dT']['Coulomb']),
}
def anions(arm, sets): return [r for r in D[arm] if r['role'] == 'anion' and r['set'] in sets]
def consts(rows, q):
    c = {}
    for r in rows: c.setdefault(r['el'], []).append(q(r))
    return {e: (float(np.mean(v)), len(v)) for e, v in c.items()}
ALL = ('train', 'h1', 'h2', 'h3')
print('=== 1. Frozen constants for hold-out 4: mean q per element over the 89 existing anions (35 training + 54 hold-out 1-3), kcal/mol ===')
print('    sign convention: prediction error of an arm = q(species) - c_Z; for K the "prediction" is the mean DLPNO PA of the element.')
FROZEN = {}
for nm, (arm, q) in ARMS.items():
    c = consts(anions(arm, ALL), q); FROZEN[nm] = {e: v[0] for e, v in c.items()}
    print(f'  {nm:40s} ' + '  '.join(f'{e} {c[e][0]:+9.2f} (n={c[e][1]})' for e in ('N', 'O', 'P', 'S', 'C') if e in c))
cnt = consts(anions('def', ALL), lambda r: 0)
print('  n per element (89): ' + ', '.join(f'{e} {v[1]}' for e, v in sorted(cnt.items())))
print('  mean DLPNO PA per element (89): ' + ', '.join(f'{e} {-FROZEN["K    element constant on the PA"][e]:.2f}' for e in ('N', 'O', 'P', 'S')))

# ---------------------------------------------------------------- 2. simulation basis: the 54 hold-out anions, constants from the 35 training anions (as Q29)
print('\n=== 2. Simulation basis: hold-out 1-3 residuals with constants from the 35 training anions (Q29 setting) ===')
def resid(nm, sets_c, sets_e):
    arm, q = ARMS[nm]; c = consts(anions(arm, sets_c), q)
    rows = anions(arm, sets_e); return np.array([q(r) - c[r['el']][0] for r in rows]), [r['el'] for r in rows], [r['label'] for r in rows]
E = {}
for nm in ARMS: E[nm], EL, LAB = resid(nm, ('train',), ('h1', 'h2', 'h3'))
EL = np.array(EL)
def mad(x): return float(np.mean(np.abs(x)))
for nm in ARMS: print(f'  {nm:40s} MAD n=54 {kj(mad(E[nm]))}; N/O/P/S only n={int(np.sum(EL != "C"))} {kj(mad(E[nm][EL != "C"]))}')
HA, K, M0 = 'H-a  V1a, Bond kept, Coulomb x 0.4', 'K    element constant on the PA', 'M0   default b2, element constant'
for sub, msk in (('54', np.ones(len(EL), bool)), ('NOPS 50', EL != 'C')):
    print(f'  observed {sub}: R1 = MAD(H-a)/MAD(K) = {mad(E[HA][msk])/mad(E[K][msk]):.3f}; R2 = MAD(H-a)/MAD(M0) = {mad(E[HA][msk])/mad(E[M0][msk]):.3f}')
for e in 'CNOPS':
    m = EL == e; print(f'   element {e} n={m.sum():2d}: MAD H-a {mad(E[HA][m]):6.2f}, K {mad(E[K][m]):6.2f}, M0 {mad(E[M0][m]):6.2f}; ratio H-a/K {mad(E[HA][m])/mad(E[K][m]):.2f}')
# same with LOO constants inside the 89 (descriptive: how H-a does when the constant comes from the other 88)
print('  descriptive, leave-one-out over all 89 anions (constant from the other members of the element):')
for nm in (HA, K, M0, 'V1a  alone, element constant', 'A    default, Bond removed, Coul x0.4'):
    arm, q = ARMS[nm]; rows = anions(arm, ALL); res = []
    for e in sorted({r['el'] for r in rows}):
        v = np.array([q(r) for r in rows if r['el'] == e])
        if len(v) < 2: continue
        res += list(v - (v.sum() - v) / (len(v) - 1))
    print(f'   {nm:40s} LOO MAD {kj(mad(np.array(res)))} (n={len(res)})')

# ---------------------------------------------------------------- 3. second simulation basis: leave-one-set-out (constants from the other three sets)
# Closer to the hold-out-4 design (constants from all earlier anions, applied to a new set of new classes). Sets: training anions, hold-out 1, 2, 3.
print('\n=== 3. Second basis: leave-one-set-out residuals (constant of each element from the other three sets), C N O P S anions ===')
def lso(nm):
    arm, q = ARMS[nm]; res, el, st = [], [], []
    for s in ALL:
        c = consts(anions(arm, tuple(x for x in ALL if x != s)), q)
        for r in anions(arm, (s,)):
            if r['el'] in 'CNOPS' and r['el'] in c: res.append(q(r) - c[r['el']][0]); el.append(r['el']); st.append(s)
    return np.array(res), np.array(el), np.array(st)
E2 = {nm: lso(nm)[0] for nm in ARMS}; _, EL2, ST2 = lso(HA)
print('  set     n  | ' + ' | '.join(nm[:4].strip() for nm in ARMS) + ' | R1 H-a/K | R2 H-a/M0')
for s in ALL + ('pooled',):
    m = (ST2 == s) if s != 'pooled' else np.ones(len(ST2), bool)
    print(f'  {s:7s} {m.sum():2d} | ' + ' | '.join(f'{mad(E2[nm][m]):5.2f}' for nm in ARMS) + f' | {mad(E2[HA][m])/mad(E2[K][m]):.3f}    | {mad(E2[HA][m])/mad(E2[M0][m]):.3f}')
for e in 'CNOPS':
    m = EL2 == e; print(f'  element {e} n={m.sum():2d}: H-a {mad(E2[HA][m]):6.2f}, K {mad(E2[K][m]):6.2f}, M0 {mad(E2[M0][m]):6.2f}; H-a/K {mad(E2[HA][m])/mad(E2[K][m]):.2f}')

# ---------------------------------------------------------------- 4. power simulation
# Paired draws of species (one index vector for H-a, K, M0) with replacement; within each simulated set the R1 interval is a paired
# percentile bootstrap (B draws; the registered evaluation uses 5000). Criteria as registered: C1 R1 <= 0.85, C2 upper 95 % limit of R1 < 1.0,
# C3 R2 <= 0.6, C4 element guard (no element with n >= 6 where MAD_Z(H-a) > 1.10 MAD_Z(K)). Refuted: R1 >= 0.95 or lower 95 % limit of R1 > 0.85.
# Null: with probability 0.5 the H-a and K residuals of a drawn species are swapped (expected R1 = 1).
COMP = {'N': 10, 'O': 10, 'P': 9, 'S': 9}
def criteria(eh, ek, em, el, rng, B):
    n = len(eh); r1 = mad(eh) / mad(ek); r2 = mad(eh) / mad(em)
    idx = rng.integers(0, n, (B, n)); r1b = np.abs(eh[idx]).mean(1) / np.abs(ek[idx]).mean(1); lo, hi = np.percentile(r1b, [2.5, 97.5])
    g = all(not ((el == e).sum() >= 6 and mad(eh[el == e]) > 1.10 * mad(ek[el == e])) for e in set(el))
    core = (r1 <= 0.85) and (hi < 1.0) and (r2 <= 0.6)
    return core and g, core, (r1 >= 0.95) or (lo > 0.85), r1, hi
def simulate(EB, ELB, n, comp, null, nsim, B, rng):
    pool = np.where(ELB != 'C')[0]; pools = {e: np.where(ELB == e)[0] for e in 'NOPS'}
    o = np.zeros((nsim, 5))
    for s in range(nsim):
        if comp is None: ix = rng.choice(pool, n)
        else:
            sc = {e: max(1, round(comp[e] * n / sum(comp.values()))) for e in comp}; ix = np.concatenate([rng.choice(pools[e], sc[e]) for e in sc])
        eh, ek, em = EB[HA][ix].copy(), EB[K][ix].copy(), EB[M0][ix]
        if null: sw = rng.random(len(ix)) < 0.5; eh[sw], ek[sw] = EB[K][ix][sw], EB[HA][ix][sw]
        o[s] = criteria(eh, ek, em, ELB[ix], rng, B)
    return o
print('\n=== 4. Power simulation (seed %d, 2000 simulated sets x 1000 bootstrap draws each) ===' % SEED)
rng = np.random.default_rng(SEED); RES = {}; NSIM, B = 2000, 1000
print('  basis | composition | n | pop. R1 | P(pass, C1-C4) | P(pass, C1-C3) | P(refuted) | null: P(pass C1-C4) / P(pass C1-C3) / P(refuted) | median R1')
for bname, EB, ELB in (('Q29 (constants 35)', E, EL), ('leave-set-out', E2, EL2)):
    for cname, comp in (('pool-like', None), ('registered N10 O10 P9 S9', COMP)):
        for n in (20, 30, 38, 50, 76, 100):
            o = simulate(EB, ELB, n, comp, False, NSIM, B, rng); z = simulate(EB, ELB, n, comp, True, NSIM // 2, B, rng)
            if comp is None: m = ELB != 'C'; pr = mad(EB[HA][m]) / mad(EB[K][m])
            else:
                w = {e: comp[e] / sum(comp.values()) for e in comp}; pr = sum(w[e] * mad(EB[HA][ELB == e]) for e in comp) / sum(w[e] * mad(EB[K][ELB == e]) for e in comp)
            RES[f'{bname}|{cname}|{n}'] = dict(pop_r1=pr, pass_all=o[:, 0].mean(), pass_core=o[:, 1].mean(), refuted=o[:, 2].mean(), null_pass_all=z[:, 0].mean(), null_pass_core=z[:, 1].mean(), null_refuted=z[:, 2].mean(), med_r1=float(np.median(o[:, 3])))
            v = RES[f'{bname}|{cname}|{n}']
            print(f'  {bname:18s} | {cname:24s} | {n:3d} | {pr:.3f} | {v["pass_all"]:.3f} | {v["pass_core"]:.3f} | {v["refuted"]:.3f} | {v["null_pass_all"]:.3f} / {v["null_pass_core"]:.3f} / {v["null_refuted"]:.3f} | {v["med_r1"]:.3f}')
json.dump(dict(frozen_constants_89=FROZEN, n_per_element_89={e: v[1] for e, v in cnt.items()}, sim=RES, seed=SEED, nsim=NSIM, boot=B, comp=COMP),
          open(f'{HERE}/power.json', 'w'), indent=1)
