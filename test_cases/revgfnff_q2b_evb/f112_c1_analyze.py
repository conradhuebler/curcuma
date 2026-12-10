#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.12 stage C1; AI-generated, machine-run only, not reviewed).
"""F1.12 C1 evaluation of f112_jacobian.json (definitions and the gate in the docstring of f112_c1_jacobian.py).
Prints: SVD of the centred J_PA, the generalized eigen-directions (PA vs sentinels), the C1 verdict, per-parameter
sensitivities. Writes f112_c1_result.json."""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_c1_jacobian as C  # noqa: E402

STEP = 0.10; W = 20.0; GATE_RATIO = 3.0; GATE_PA = 20.0


def main():
    J = json.load(open(C.OUT))
    cand = J['meta']['candidates']; P = len(cand)
    JPA = np.array(J['J_PA']); JN = np.array(J['J_neutral'])
    g = C.groups(); n = JPA.shape[0]
    Jc = np.column_stack([C.center(g, JPA[:, j]) for j in range(P)])
    rx = C.reactions(); sub = np.array([r.subset for r in rx])
    S = C.R.SENTINELS
    A = Jc.T @ Jc / n
    BN = sum(JN[sub == s].T @ JN[sub == s] / max((sub == s).sum(), 1) for s in S) / len(S)   # mean over sets of per-set MS
    blind = np.array([c.split(':')[1] in ('35', '53') for c in cand])
    # SVD of the centred PA Jacobian: RMS change at ||u|| = STEP along each right singular vector
    sv = np.linalg.svd(Jc, compute_uv=False)
    pa_rms_step = sv / np.sqrt(n) * STEP
    print(f'J_PA centred (n = {n} species x P = {P}): RMS PA change at ||u|| = {STEP} along singular directions:')
    print('  ' + ' '.join(f'{x:.1f}' for x in pa_rms_step[:12]))
    print(f'  directions with >= {GATE_PA} kcal/mol: {(pa_rms_step >= GATE_PA).sum()}')
    # generalized eigenproblem A u = lam (W^2 BN) u, ridge on BN for the blind columns
    eps = 1e-10 * np.trace(BN) / P
    Bm = W ** 2 * BN + eps * np.eye(P)
    L = np.linalg.cholesky(Bm); Li = np.linalg.inv(L)
    lam, V = np.linalg.eigh(Li @ A @ Li.T)
    U = Li.T @ V
    order = np.argsort(lam)[::-1]
    rows = []
    for k in order:
        u = U[:, k] / np.linalg.norm(U[:, k]) * STEP
        dpa = float(np.sqrt(u @ A @ u)); dn = float(np.sqrt(u @ BN @ u))
        per_set = {s: float(np.sqrt(np.mean((JN[sub == s] @ u) ** 2))) for s in S}
        bf = float((u[blind] ** 2).sum() / (u ** 2).sum())
        top = sorted(range(P), key=lambda j: -abs(u[j]))[:4]
        rows.append({'ratio': dpa / (W * dn) if dn > 0 else float('inf'), 'dPA': dpa, 'dN_rms': dn, 'dN_max_set': max(per_set.values()),
                     'worst_set': max(per_set, key=per_set.get), 'blind_frac': bf,
                     'top': [(cand[j], round(float(u[j]), 4)) for j in top], 'u': u.tolist()})
    print(f'\nGeneralized directions (ratio = dPA / ({W:.0f} dN), ||u|| = {STEP}), first 10:')
    print('| # | ratio | dPA | dN rms | dN max set (set) | blind | largest components |')
    for i, r in enumerate(rows[:10]):
        print(f"| {i + 1} | {r['ratio']:.2f} | {r['dPA']:.1f} | {r['dN_rms']:.3f} | {r['dN_max_set']:.3f} ({r['worst_set']}) | {r['blind_frac']:.2f} | "
              + ', '.join(f'{a} {b:+.3f}' for a, b in r['top']) + ' |')
    ok = [r for r in rows if r['ratio'] >= GATE_RATIO and r['dPA'] >= GATE_PA and r['blind_frac'] < 0.5]
    ok_any = [r for r in rows if r['ratio'] >= GATE_RATIO and r['blind_frac'] < 0.5]
    print(f'\nC1 gate: directions with ratio >= {GATE_RATIO}, dPA >= {GATE_PA} at ||u|| = {STEP}, not blind: {len(ok)} (need >= 2)'
          f'; ratio >= {GATE_RATIO} regardless of size: {len(ok_any)}; blind directions with ratio >= {GATE_RATIO}: '
          f'{sum(1 for r in rows if r["ratio"] >= GATE_RATIO and r["blind_frac"] >= 0.5)}')
    # step needed for 20 kcal/mol along the best non-blind direction
    nb = [r for r in rows if r['blind_frac'] < 0.5]
    for r in nb[:3]:
        print(f"  best non-blind: ratio {r['ratio']:.2f}, dPA {r['dPA']:.1f} at ||u|| = {STEP} -> 20 kcal/mol needs ||u|| = {STEP * GATE_PA / max(r['dPA'], 1e-9):.2f}")
    # secondary: set rows d MAD / du (first order, sign of the base error)
    err_rx = np.array(J['rx0']) - np.array(J['rx_ref'])
    JM = np.array([np.mean(np.sign(err_rx[sub == s])[:, None] * JN[sub == s], 0) for s in S])
    for i, r in enumerate(nb[:3]):
        u = np.array(r['u']); print(f'  direction {i + 1}: first-order dMAD per set ' + ', '.join(f'{s} {x:+.2f}' for s, x in zip(S, JM @ u)))
    # per-parameter sensitivity: RMS of centred PA change and RMS sentinel change for a 10 % change of that parameter alone
    print('\nSingle parameters at +10 %: centred PA rms | sentinel rms (mean over sets) | ratio')
    single = []
    for j in range(P):
        e = np.zeros(P); e[j] = STEP
        dpa = float(np.sqrt(e @ A @ e)); dn = float(np.sqrt(e @ BN @ e))
        single.append((cand[j], dpa, dn, dpa / (W * dn) if dn > 0 else float('inf')))
    for c, dpa, dn, r in sorted(single, key=lambda t: -t[1])[:12]:
        print(f'  {c:14s} {dpa:8.2f} {dn:8.3f} {r:8.2f}')
    print(f"\nmax nonlinearity (|e+ + e- - 2e0| / |e+ - e-|): {max(J['nonlinearity']):.3f}")
    json.dump({'pa_rms_step': pa_rms_step.tolist(), 'directions': rows, 'single': single,
               'gate_pass': len(ok) >= 2, 'n_ok': len(ok)}, open(f'{HERE}/f112_c1_result.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
