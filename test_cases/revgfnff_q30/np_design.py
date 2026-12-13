#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q30): supplementary power of an N+P-only design (alternative (c) in the PREREG, not registered).
# Reuses power.py sections 1-4 definitions without the main simulation loop. usage: python3 np_design.py > np_design.out
import io, contextlib, numpy as np
src = open(__file__.replace('np_design.py', 'power.py')).read().split("print('\\n=== 4. Power simulation")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
rng = np.random.default_rng(SEED + 1)
for bname, EB, ELB in (('Q29 (constants 35)', E, EL), ('leave-set-out', E2, EL2)):
    for n in (19, 38):
        comp = {'N': 10, 'P': 9}
        o = simulate(EB, ELB, n, comp, False, 2000, 1000, rng); z = simulate(EB, ELB, n, comp, True, 1000, 1000, rng)
        print(f'{bname:18s} N+P n={n}: P(pass C1-C4) {o[:,0].mean():.3f}, P(refuted) {o[:,2].mean():.3f}, median R1 {np.median(o[:,3]):.3f}; null P(pass) {z[:,0].mean():.3f}')
