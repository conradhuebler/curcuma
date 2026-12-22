#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q57; AI-generated, machine-run only, not reviewed). POST HOC analyses (not registered).
import numpy as np, sys, os
sys.argv = ['x']; HERE = os.path.dirname(os.path.abspath(__file__))
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import q57_analyse as A
e, X, Em, Eh, trip = A.res['gfnff']; N = len(e); out = open(f'{HERE}/q57_posthoc.out', 'w')
def P(s=''): print(s); out.write(s + '\n')
r = lambda k: np.array([t[k] for t in trip])
P(f'## POST HOC (n = {N}, gfnff)')
# 1 log-variance shares of ln|E_main| (exact additive decomposition)
fac = {'basicity_B': r('basB'), 'acidity_A': r('acA'), 'Q_A': r('QA'), 'Q_B': r('QB'), 'Q_H': r('QH'), 'rdamp': r('rdamp'), 'damp_outl': r('doutl'), 'outl_nb': r('onb'), 'outl_lp': r('olp'), 'scale': r('gs')}
lnE = np.log(-Em); v = lnE.var(ddof=1)
P(f'(a) share of Var[ln|E_main|] (sd of ln|E_main| = {np.sqrt(v):.3f}, n = {N}); share_k = Cov(ln f_k, ln|E|)/Var; product of factors reproduces E to 1.3e-6')
tot = 0
for k, f in fac.items():
    s = np.cov(np.log(f), lnE)[0, 1] / v; tot += s; P(f'   {k:11s} {100 * s:6.1f} %')
P(f'   sum {100 * tot:.1f} % (E differs from the factor product by <= 1.3e-6 relative)')
# 2 distance
rHB = r('rHB'); rAB = r('rAB')
P(f'(b) R^2 of e on r(H...N) = {A.r2(rHB, e):.3f} (Q^2 {A.loo_q2(rHB, e):+.3f}), on r(O...N) = {A.r2(rAB, e):.3f} (Q^2 {A.loo_q2(rAB, e):+.3f}); corr(f_rad, r_HB) = {np.corrcoef(X["f_rad"], rHB)[0, 1]:+.3f}; r_HB range {rHB.min():.3f}-{rHB.max():.3f} A, sd {rHB.std(ddof=1):.3f}')
# 3 two factors
def multi(cols):
    M = np.column_stack([np.ones(N)] + cols); b, *_ = np.linalg.lstsq(M, e, rcond=None); res = e - M @ b; R = 1 - (res ** 2).sum() / ((e - e.mean()) ** 2).sum()
    P_ = 0.0
    for i in range(N):
        o = np.arange(N) != i; bb, *_ = np.linalg.lstsq(M[o], e[o], rcond=None); P_ += (e[i] - M[i] @ bb) ** 2
    q = 1 - P_ / ((e - e.mean()) ** 2).sum(); p = M.shape[1]; return R, 1 - (1 - R) * (N - 1) / (N - p), q
for name, cols in [('f_rad + f_ang', [X['f_rad'], X['f_ang']]), ('f_rad + f_QB', [X['f_rad'], X['f_QB']]), ('f_rad + f_ang + f_QB', [X['f_rad'], X['f_ang'], X['f_QB']])]:
    R, Ra, Q = multi(cols); P(f'(c) {name}: R^2 {R:.3f}, adjusted {Ra:.3f}, LOO Q^2 {Q:+.3f}')
# 4 class eta^2 for orientation (Q54: 0.434) and the case type
lab = np.array([A.CLASS[n] for n in A.TAGS]); h, _, _ = (lambda y, l: (sum((l == c).sum() * (y[l == c].mean() - y.mean()) ** 2 for c in set(l)) / ((y - y.mean()) ** 2).sum(), 0, 0))(e, lab)
P(f'(d) eta^2 of e on the 8 classes = {h:.3f} (Q54: 0.434); case type 2 (n = {sum(t["case"] == 2 for t in trip)}) mean e {e[[t["case"] == 2 for t in trip]].mean():+.2f}, case 4 (n = {sum(t["case"] == 4 for t in trip)}) mean e {e[[t["case"] == 4 for t in trip]].mean():+.2f}')
# 5 the HB term vs e: what part of e is outside the HB term
c = np.corrcoef(Eh, e)[0, 1]
P(f'(e) e on E_HB,int: R^2 {c * c:.3f}; residual sd after regressing e on E_HB,int {np.sqrt(((e - np.polyval(np.polyfit(Eh, e, 1), Eh)) ** 2).sum() / (N - 2)):.2f} kcal/mol (sd of e {e.std(ddof=1):.2f}); a perfect HB term cannot be inferred from this')
# 6 acidity of N-H donors: sum of N-H...O triples (second donor), amine
sec = []
for n in A.TAGS:
    etot, hbt, rows = A.load(n, 'gfnff'); sec.append(sum(x['E'] for x in rows if x['Zi'] == 7 and x['Zk'] == 8) * A.KC)
sec = np.array(sec); P(f'(f) N-H...O(water) triples: sum per complex mean {sec.mean():.3f}, min {sec.min():.3f} kcal/mol (n = {N}); not part of the main triple')
# 7 leave-class-out for f_rad (to see that it is not the aromatic split)
m = np.array([c == 'arom' for c in lab]); b, a = np.polyfit(X['f_rad'][~m], e[~m], 1)
P(f'(g) f_rad fitted on the 17 non-aromatic, applied to the 5 aromatic: mean abs error {np.abs(e[m] - (a + b * X["f_rad"][m])).mean():.2f} against {np.abs(e[m] - e[~m].mean()).mean():.2f} (constant); n = 5')
