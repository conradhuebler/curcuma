#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.12 stage C1; AI-generated, machine-run only, not reviewed).
"""F1.12 C1 robustness checks, all POST HOC (decided after f112_c1_analyze.py had shown the gate result):
 R1 one-sided Jacobians (forward, backward) instead of the central one: best non-blind ratio.
 R2 sentinel measure without W4-11 (largest set).
 R3 the 10 set rows d MAD/du (first order) as the only constraint, as the task wording 'S x P' can be read: J_MAD has a
    >= 30-dim null space, so the ratio is unbounded there; reported is the largest centred PA change at ||u|| = 0.1 inside
    that null space and the best linear improvement of the within-element PA error from it (in-sample, all 64 species).
 R4 per-set RMS changes of the best non-blind direction of the main analysis."""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_c1_jacobian as C  # noqa: E402
R = C.R
STEP, W = 0.10, 20.0


def gsvd_best(A, B, blind):
    P = A.shape[0]; Bm = W ** 2 * B + 1e-10 * np.trace(B) / P * np.eye(P)
    Li = np.linalg.inv(np.linalg.cholesky(Bm)); lam, V = np.linalg.eigh(Li @ A @ Li.T); U = Li.T @ V
    best = None
    for k in np.argsort(lam)[::-1]:
        u = U[:, k] / np.linalg.norm(U[:, k]) * STEP
        if (u[blind] ** 2).sum() >= 0.5 * (u ** 2).sum(): continue
        dpa, dn = np.sqrt(max(u @ A @ u, 0)), np.sqrt(max(u @ B @ u, 0))
        r = dpa / (W * dn)
        if best is None or r > best[0]: best = (r, dpa, dn, u)
    return best


def main():
    J = json.load(open(C.OUT)); cand = J['meta']['candidates']; P = len(cand)
    base = R.default_tables(); eng = R.Engine(C.CACHE, 4)
    structs = R.pa_structures() + R.sentinel_structures(); rx = C.reactions(); sub = np.array([r.subset for r in rx])
    g = C.groups(); blind = np.array([c.split(':')[1] in ('35', '53') for c in cand])
    res = eng.run(structs, [{}])   # cache only
    E0 = C.energies_of(res['{}'], {}, base); e0, v0 = C.pa_errors(E0), C.rx_values(rx, E0)
    Jf = np.zeros((64, P)); Jb = np.zeros((64, P)); Nf = np.zeros((len(rx), P)); Nb = np.zeros((len(rx), P))
    for j, c in enumerate(cand):
        k, z = c.split(':')[0], int(c.split(':')[1]); p0 = base[k][z - 1]
        for sgn, JP, JNN in ((1, Jf, Nf), (-1, Jb, Nb)):
            ov = {(k, z): p0 * (1 + sgn * C.H)}
            E = C.energies_of(eng.run(structs, [ov])[R.override_json(ov)], ov, base)
            JP[:, j] = sgn * (C.pa_errors(E) - e0) / C.H; JNN[:, j] = sgn * (C.rx_values(rx, E) - v0) / C.H
    S = R.SENTINELS

    def mats(JPA, JN, sets):
        Jc = np.column_stack([C.center(g, JPA[:, j]) for j in range(P)])
        A = Jc.T @ Jc / 64
        B = sum(JN[sub == s].T @ JN[sub == s] / (sub == s).sum() for s in sets) / len(sets)
        return Jc, A, B
    out = {}
    JPAc, JNc = np.array(J['J_PA']), np.array(J['J_neutral'])
    for name, JP, JNN, sets in (('central', JPAc, JNc, S), ('forward', Jf, Nf, S), ('backward', Jb, Nb, S),
                                ('central_noW4', JPAc, JNc, [s for s in S if s != 'W4-11'])):
        _, A, B = mats(JP, JNN, sets); r = gsvd_best(A, B, blind)
        out[name] = {'ratio': float(r[0]), 'dPA': float(r[1]), 'dN': float(r[2])}
        print(f'R1/R2 {name:13s}: best non-blind ratio {r[0]:.2f} (dPA {r[1]:.2f}, dN {r[2]:.3f} at ||u|| = {STEP})')
    # R4 per-set RMS of the central best direction
    Jc, A, B = mats(JPAc, JNc, S); r = gsvd_best(A, B, blind); u = r[3]
    print('R4 best direction, per-set RMS change of reaction energies (kcal/mol): '
          + ', '.join(f'{s} {np.sqrt(np.mean((JNc[sub == s] @ u) ** 2)):.3f}' for s in S))
    # R3 null space of the first-order set-MAD rows
    err_rx = v0 - np.array([x.ref for x in rx])
    JM = np.array([np.mean(np.sign(err_rx[sub == s])[:, None] * JNc[sub == s], 0) for s in S])
    nb = ~blind
    _, sv, Vt = np.linalg.svd(JM[:, nb]); Nn = Vt[np.sum(sv > 1e-9 * sv[0]):].T      # null space (non-blind params)
    Jn = Jc[:, nb] @ Nn
    s_n = np.linalg.svd(Jn, compute_uv=False)
    print(f'R3 null space of the 10 set-MAD rows (non-blind, dim {Nn.shape[1]}): largest centred PA RMS change at ||u|| = {STEP}: '
          f'{s_n[0] / 8 * STEP:.1f}; directions >= 20: {(s_n / 8 * STEP >= 20).sum()}')
    # best in-sample linear improvement in that null space, ridge-free LSQ of centred err, then |u| and the true per-reaction RMS
    ec = np.concatenate([C.center(g, e0)])
    role = np.array([s['role'] for s in C.species()])
    for lim in (0.1, 0.3, 1.0):
        # minimise ||ec + Jn a||^2 subject to ||Nn a|| <= lim (bisection on a ridge)
        lo, hi = 1e-12, 1e12
        for _ in range(200):
            mu = np.sqrt(lo * hi); a = -np.linalg.solve(Jn.T @ Jn + mu * np.eye(Jn.shape[1]), Jn.T @ ec)
            if np.linalg.norm(a) > lim: lo = mu
            else: hi = mu
        a = -np.linalg.solve(Jn.T @ Jn + hi * np.eye(Jn.shape[1]), Jn.T @ ec); u = np.zeros(P); u[nb] = Nn @ a
        enew = e0 + JPAc @ u
        m0 = {ro: float(np.nanmean(np.abs(C.m0_loo(g[role == ro], enew[role == ro])))) for ro in ('anion', 'cation')}
        rms = {s: float(np.sqrt(np.mean((JNc[sub == s] @ u) ** 2))) for s in S}
        print(f'R3 ||u|| <= {lim}: linear in-sample M0 anions {m0["anion"]:.1f}, cations {m0["cation"]:.1f} (28.5 / 24.6); '
              f'per-reaction RMS change max {max(rms.values()):.1f} ({max(rms, key=rms.get)}), set MAD rows first order 0; '
              f'largest |u_j| {np.max(np.abs(u)):.3f} ({cand[int(np.argmax(np.abs(u)))]})')
        out[f'R3_{lim}'] = {'m0': m0, 'rms_max': max(rms.values()), 'u': u.tolist()}
    json.dump(out, open(f'{HERE}/f112_c1_robust.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
