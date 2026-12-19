#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q36): h dependence of the allyl FD residual at atom 1 z (kink signature), one-sided
# slopes, and the symmetry-broken control of the formic-acid TS (O7 moved by +1e-6 A in z). Usage: Q36_BIN=... q36_kink_check.py
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q36_structinv_probe_lib as P
for arm, ex in (("default", []), ("orbit", ["-gfnff.inversion_role_rule", "orbit"])):
    at = P.load(P.STRUCTS["allyl"][0]); e0, g0, _ = P.sp(at, 1, ex)
    for h in (0.01, 0.005, 0.0025, 0.001, 0.0002):
        ep = P.sp([a if i else [a[0], a[1], a[2], a[3] + h] for i, a in enumerate(at)], 1, ex)
        em = P.sp([a if i else [a[0], a[1], a[2], a[3] - h] for i, a in enumerate(at)], 1, ex)
        fwd = (ep[0] - e0) / h; bwd = (e0 - em[0]) / h; cen = (ep[0] - em[0]) / (2 * h)
        print(f"allyl {arm:7s} atom1 z h={h:<7g} central-g {cen - g0[0][2]:+.2e} fwd-g {fwd - g0[0][2]:+.2e} bwd-g {bwd - g0[0][2]:+.2e}"
              f"  g+(atom1 z) {ep[1][0][2]:+.6e} g-(atom1 z) {em[1][0][2]:+.6e} roles+ {ep[2][0]} roles- {em[2][0]}")
at = P.load(P.STRUCTS["formic"][0]); br = [list(a) for a in at]; br[6][3] += 1e-6
eb, gb, ib = P.sp(br, 0, [])
w = 0.0
for axis, ang in P.ROTS:
    M = P.rot(axis, ang); e, g, inv = P.sp([[a[0]] + P.ap(M, a[1:4]) for a in br], 0, [])
    w = max(w, P.md(g, [P.ap(M, x) for x in gb]))
print(f"formic default, O7 z + 1e-6 A: max|g' - R g| over {len(P.ROTS)} rotations {w:.2e}, roles {ib}")
