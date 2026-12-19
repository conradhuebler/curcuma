# RWP-Q Q38 pre-registration: X-H tail match for non-bridging H, cost and feasibility (Dec 19, 2026)

AI-generated (Claude Opus agent), not reviewed. Preparation only: no source change, no ORCA run, no commit. Full text, criteria
and scripts: `test_cases/revgfnff_q38/PREREG.md` (emulation with a copy of `test_cases/revgfnff_q37/curcuma_b2`, md5 477e49a0).
Units kcal/mol (kJ/mol = x 4.184); n with every number.

**Recommendation (agent).** Approve the DLPNO curves (28 core hours, 42 with margin, 8 cores at most, 3.5-5.3 h wall) and run
the offline gate K0 before any code: with the curves and the emulator the X-H band criterion K1 can be decided without a build.
Build only if K0 is met, with variant V-4h.

## Problem
The b2 Morse tail of X-H bonds is curvature-pinned and too soft between 1.2 and 1.6 r_e (0.36-0.84 of the r2SCAN-3c rise at
1.4 r_e, n = 8). The Q16 tail match fixes this shape for heavy-atom bonds; on X-H it cost AHB21 +0.327 and PT +0.12/+0.19, so
Q17 left X-H out. No DLPNO X-H curve exists.

## Reference (not run)
26 rigid X-H scans (f = 0.90-1.60 r_e, 15 frames), DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO as Q15, species by a fixed rule (hydride,
methyl, vinyl derivative, two anions per element where they exist): C 6, N 5, O 4, S 4, P 5, F 1, Cl 1; statements only for
C, N, O, S, P, anions pooled (n = 9). O-H is outside form 6 in b2 and acts as control. Cost from the 210 Q15 jobs (27.8 core h):
t = exp(-13.83) N_bf^2.12 x 1.58 for anions -> 28 core hours for 380 single points.

## Model and emulation
w in [0, 1] blends the tail-match range into the X-H Morse tail (w = 1 = Q16 on X-H, w = 0 = b2); 0 new numbers. The emulator
reproduces the measured X-H share of Q16 on 1388 scorecard single points (same 36 changed, 33 within 0.002, 3 overestimated by
0.58-2.6 via the share factor) and Q37 arm B to 5e-9 Eh.

| variant (h = no tail on H-F/Cl/Br/I) | AHB21 | PArel | WCPT18 | PX13 | PT scans | GMTKN55 WTMAD-2 (n = 1505) |
|---|---:|---:|---:|---:|---|---|
| V-0 (Q16 X on X-H) | +0.327 | -0.152 | -0.356 | +0.340 | 3 changed | -0.022 [-0.096, +0.049] |
| V-1 neighbour count | +0.327 | 0.000 | -0.114 | +0.026 | 3 changed | +0.015 [-0.037, +0.066] |
| V-2 CN of H | +0.327 | -0.027 | +0.082 | +0.090 | 3 changed | +0.014 [-0.024, +0.055] |
| V-3 HB-CN of H | +0.327 | -0.152 | -0.344 | +0.317 | 3 changed | -0.022 [-0.096, +0.049] |
| **V-4h** HB count over atoms > 2 bonds from X | **0** | **-0.155** | **-0.049** | **0** | **none** | **-0.027 [-0.088, +0.029]** |

Finding: the AHB21 cost is not a shared proton but isolated HF and HCl fragments at the complex geometry (r/r0 1.35 and 1.28,
no partner), so no bridging weight removes it; only the halogen-pair switch does. V-4 was formed after the V-1 to V-3 pilot, so
its scorecard numbers are in-sample. PA26 +0.039 (limit 0.05), MOR41 and S30L-CI 0 structures changed.

## Criteria (fixed)
K0 emulated K1 on the DLPNO curves before the build; K1 >= 16 of 20 counted curves (C, N, S, P) in the band [1/1.5, 1.5] at
1.25 r_e and median |ln ratio| <= 0.106 (react arm B0); K2 scorecard rule B, AHB21/PT bitwise or within the rule (PArel -0.15 and
WCPT18 -0.21 aims, not counted); K3 GMTKN55/MOR41/S30L-CI not distinguishably worse (paired bootstrap as Q37); K4 B0 NVE n = 6
no collapse, drift within B0 + 0.5; K5 FD <= 1e-6 Eh/A incl. a frame with the weight in transition; K6 ctest incl. structinv;
K7 switch off bitwise. Plugin ABI 51 -> 52.

## Largest risk
The halogen switch keeps AHB21 bitwise by hiding error compensation (H-F/H-Cl stay soft, n = 1 curve each); the bridged-H regime
is never compared with a reference.
