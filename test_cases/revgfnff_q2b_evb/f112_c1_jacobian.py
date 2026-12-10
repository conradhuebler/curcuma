#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.12 stage C1; AI-generated, machine-run only, not reviewed).
"""F1.12 C1: sensitivity of the PA errors (64 species of f14) and of the sentinel sets to the element EEQ parameters.

Plan fixed before the data (task of Dec 10, 2026; decisions marked [pre] were taken here before any Jacobian was seen):
- candidates: chi_eeq, gam_eeq, alpha_eeq, cnf_eeq for H C N O F P S Cl Br I (40); central difference +-2 % relative.
- energies: f112_runner (b2, release_m), with the Phase-2 energy correction for the chi/gam/cnf override defect.
- J_PA (64 x 40): d err_b2 / d(relative change), kcal/mol per unit relative change.
- J_neutral: reaction energies of AHB21 CHB6 IL16 PA26 PArel BH76 W4-11 S66 PCONF21 SCONF (SCONF = the sugar set).
  [pre] rows = reactions (not 10 set rows): with 10 rows and 40 columns the GSVD has a >= 30-dim null space and the
  first-order MAD change ignores redistribution; per-set weight 1/sqrt(n_set), so the per-set norm is the RMS change of
  its reaction energies (an upper bound of |dMAD|). The set-row version d MAD/du is reported as secondary.
- [pre] PA measure: RMS over the 64 species of the change of err after removing the (element, role) mean (the element
  constant absorbs a uniform shift; only the within-element spread matters for the LOO-MAD).
- [pre] step: unit relative step ||u||_2 = 0.10 (10 % RMS-free norm in relative parameter units).
- [pre] Schonungsgrad of a direction u: dPA(u) / (20 * dN(u)), dN = RMS over the 10 sets of the per-set RMS change.
  C1 passes with >= 2 generalized eigen-directions of ratio >= 3 whose PA change at ||u|| = 0.10 is >= 20 kcal/mol and
  that are not 'blind' (>= 50 % of |u|^2 on Br/I parameters: no sentinel structure contains Br or I).
usage: systemd-run --user --scope -p MemoryMax=8G python3 f112_c1_jacobian.py --phase base|jac|analyze [--jobs 4]
"""
import argparse, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_runner as R  # noqa: E402

GR = R.GR
OUT = f'{HERE}/f112_jacobian.json'
CACHE = f'{HERE}/f112_sp/energies.json'
H = 0.02
KNOWN = {'PArel': 31.009, 'AHB21': 8.751, 'PA26': 1009.283, 'W4-11': 46.860, 'BH76': 27.294, 'IL16': 71.1, 'CHB6': 2.41}


def species():
    return json.load(open(f'{HERE}/f14_species_table.json'))['species']


def pa_errors(E):
    """64 err = PA_model - PA_DLPNO (kcal/mol), f14 convention, from {id: E_Eh}."""
    out = []
    for s in species():
        ei, en = E.get(f"PA/{s['ion_job']}"), E.get(f"PA/{s['neutral_job']}")
        if ei is None or en is None: out.append(np.nan); continue
        out.append((en - ei) * R.AU2KCAL - s['pa_dlpno'])   # anion E(HA)-E(A-), cation E(B)-E(BH+): both neutral - ion
    return np.array(out)


def reactions():
    rx, _ = GR.load_reactions(R.SENTINELS, strict=False)
    return rx


def rx_values(rx, E):
    return np.array([np.nan if (v := GR.evaluate(r, E)) is None else v for r in rx])


def groups():
    return np.array([f"{s['element']}|{s['role']}" for s in species()])


def m0_loo(g, y):
    res = np.full(len(y), np.nan)
    for G in np.unique(g):
        k = np.where(g == G)[0]
        if len(k) < 2: continue
        for i in k: res[i] = y[i] - (y[k].sum() - y[i]) / (len(k) - 1)
    return res


def center(g, v):
    c = np.asarray(v, float).copy()
    for G in np.unique(g): m = g == G; c[m] -= c[m].mean()
    return c


def energies_of(res, ov, base):
    return {sid: R.corrected(rec, ov, base) for sid, rec in res.items()}


def candidates():
    return [(k, z) for el, z in R.ELEMENTS.items() for k in R.KINDS]


def phase_base(eng, structs, rx):
    base = R.default_tables()
    t0 = time.time(); res = eng.run(structs, [{}]); dt = time.time() - t0
    E = energies_of(res['{}'], {}, base)
    err = pa_errors(E); sp = species(); g = groups()
    dev = max(abs(err[i] - sp[i]['err_b2']) for i in range(len(sp)))
    role = np.array([s['role'] for s in sp])
    m0 = {r: float(np.nanmean(np.abs(m0_loo(g[role == r], err[role == r])))) for r in ('anion', 'cation')}
    v = rx_values(rx, E)
    mad = {s: float(np.nanmean(np.abs(np.array([v[i] - rx[i].ref for i in range(len(rx)) if rx[i].subset == s])))) for s in R.SENTINELS}
    failed = [k for k, e in E.items() if e is None]
    print(f'base: {len(structs)} structures in {dt:.0f} s, failed {len(failed)}, md5 {eng.md5}')
    print(f'PA reproduction vs f14 err_b2: max |dev| {dev:.2e} kcal/mol (n = {len(sp)}); M0 anions {m0["anion"]:.2f} (28.5), cations {m0["cation"]:.2f} (24.6)')
    for s in R.SENTINELS:
        n = sum(1 for r in rx if r.subset == s)
        print(f'  {s:8s} n={n:4d} MAD {mad[s]:9.3f}  known {KNOWN.get(s, "-")}')
    return {'pa_dev_max': dev, 'm0': m0, 'mad': mad, 'failed': failed, 'seconds': dt}


def phase_jac(eng, structs, rx):
    base = R.default_tables(); C = candidates(); ovs = []
    for k, z in C:
        p0 = base[k][z - 1]
        ovs += [{(k, z): p0 * (1 + H)}, {(k, z): p0 * (1 - H)}]
    res = eng.run(structs, [{}] + ovs)
    E0 = energies_of(res['{}'], {}, base)
    err0, v0 = pa_errors(E0), rx_values(rx, E0)
    JPA = np.zeros((len(err0), len(C))); JN = np.zeros((len(rx), len(C)))
    nonlin = []
    for j, (k, z) in enumerate(C):
        p0 = base[k][z - 1]
        op, om = {(k, z): p0 * (1 + H)}, {(k, z): p0 * (1 - H)}
        Ep, Em = energies_of(res[R.override_json(op)], op, base), energies_of(res[R.override_json(om)], om, base)
        ep, em = pa_errors(Ep), pa_errors(Em); vp, vm = rx_values(rx, Ep), rx_values(rx, Em)
        JPA[:, j] = (ep - em) / (2 * H); JN[:, j] = (vp - vm) / (2 * H)
        # curvature check: |(e+ + e- - 2 e0)| relative to |e+ - e-|
        nonlin.append(float(np.nanmax(np.abs(ep + em - 2 * err0)) / max(np.nanmax(np.abs(ep - em)), 1e-12)))
    json.dump({'meta': {'binary_md5': eng.md5, 'h_rel': H, 'candidates': [f'{k}:{z}' for k, z in C],
                        'base_values': [base[k][z - 1] for k, z in C], 'species': [s['label'] for s in species()],
                        'reactions': [f'{r.subset}/{r.label}' for r in rx], 'units': 'kcal/mol per unit relative change',
                        'energy_correction': 'f112_runner.corrected (Phase-2 EN/Self defect of the chi/gam/cnf override)'},
               'err0': err0.tolist(), 'rx0': v0.tolist(), 'rx_ref': [r.ref for r in rx], 'J_PA': JPA.tolist(),
               'J_neutral': JN.tolist(), 'nonlinearity': nonlin}, open(OUT, 'w'))
    print(f'J written: {JPA.shape} / {JN.shape}; max nonlinearity ratio {max(nonlin):.3f}')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--phase', required=True); ap.add_argument('--jobs', type=int, default=4)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    eng = R.Engine(CACHE, a.jobs)
    structs = R.pa_structures() + R.sentinel_structures(); rx = reactions()
    if a.phase == 'base':
        json.dump(phase_base(eng, structs, rx), open(f'{HERE}/f112_base.json', 'w'), indent=1)
    elif a.phase == 'jac':
        phase_jac(eng, structs, rx)


if __name__ == '__main__':
    main()
