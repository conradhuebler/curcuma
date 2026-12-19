#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B, calculation M2). Infinite chain of titratable sites with a
# nearest-neighbour repulsion w between two protonated neighbours (Ising, 2x2 transfer matrix, exact).
# alpha = degree of protonation. Assumptions, not measurements: pKa0 7.5, T 298.15 K, w 0-3 kcal/mol.
import math
RT = 0.0019872 * 298.15          # kcal/mol
LN10 = math.log(10.0)
print(f'RT ln10 = {RT*LN10:.3f} kcal/mol = {RT*LN10*4.184:.2f} kJ/mol per pKa unit')

def alpha(pH, pKa0, w):
    def lnlam(lz):
        z = math.exp(lz); u = math.exp(-w / RT)
        tr, det = 1 + z * u, z * u - z
        return math.log((tr + math.sqrt(tr * tr - 4 * det)) / 2)
    lz = LN10 * (pKa0 - pH); h = 1e-5
    return (lnlam(lz + h) - lnlam(lz - h)) / (2 * h)

def pH_at(a, pKa0, w):
    lo, hi = -10.0, 25.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if alpha(mid, pKa0, w) > a else (lo, mid)
    return lo

pK = 7.5
print('\nTable 1: alpha(pH) and apparent pKa (pH at alpha 0.5), pH width alpha 0.9 -> 0.1')
for w in (0.0, 1.0, 2.0, 3.0):
    print(f'  w {w:.1f}: ' + ' '.join(f'pH{p:g}:{alpha(p, pK, w):.2f}' for p in (4, 5, 6, 7, 8, 9)) +
          f' | pKa_app {pH_at(0.5, pK, w):.2f} width {pH_at(0.1, pK, w) - pH_at(0.9, pK, w):.2f}')
print('\nTable 2: error d_alpha at pH 7 for an error dE of the single-site protonation energy (too stable = +)')
for w in (0.0, 1.0, 2.0, 3.0):
    a0 = alpha(7, pK, w)
    print(f'  w {w:.1f}: alpha {a0:.2f} | ' + ' '.join(f'dE {dE:+.1f}: {alpha(7, pK + dE / (RT * LN10), w) - a0:+.2f}' for dE in (0.5, 1.0, 2.0, 5.0, -1.0, -2.0)))
print('\nTable 3: largest |d_alpha| over pH 3-11 for dE = 1.0 and for an error dw = 0.5 of the neighbour coupling')
for w in (0.0, 1.0, 2.0, 3.0):
    g = [3 + 0.05 * i for i in range(161)]
    m1 = max(abs(alpha(p, pK + 1.0 / (RT * LN10), w) - alpha(p, pK, w)) for p in g)
    m2 = max(abs(alpha(p, pK, w + 0.5) - alpha(p, pK, w)) for p in g)
    print(f'  w {w:.1f}: dE 1.0 -> {m1:.2f}; dw +0.5 -> {m2:.2f}')
print('\nTable 4: dE needed to keep |d_alpha| <= 0.10 at every pH (bisection)')
for w in (0.0, 1.0, 2.0, 3.0):
    lo, hi = 0.0, 5.0
    g = [3 + 0.05 * i for i in range(161)]
    for _ in range(40):
        mid = (lo + hi) / 2
        m = max(abs(alpha(p, pK + mid / (RT * LN10), w) - alpha(p, pK, w)) for p in g)
        lo, hi = (mid, hi) if m <= 0.10 else (lo, mid)
    print(f'  w {w:.1f}: dE <= {lo:.2f} kcal/mol ({lo*4.184:.2f} kJ/mol) = {lo/(RT*LN10):.2f} pKa units')
