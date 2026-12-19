# RWP-Q Q43 PREREG: softer weights for the plan changes of the react fragment-charge ensemble (Dec 19, 2026)

AI-generated, machine-run only, not reviewed. Preparation only: no source change, no commit, no ORCA run. Full pre-registration with
code line references, criteria and decision tree: `test_cases/revgfnff_q43/PREREG.md` (scripts and results in the same directory; run
directories and the binary copy are not for commit). Binary: copy of `test_cases/revgfnff_q37/curcuma_b2` (md5 477e49a0); it reproduces
Q24a (seed 100, 1036 plan lines, 274.68 kcal/mol) and Q21 B0Xh (5 of 5 seeds), not Q21 B0 (the b2 preset now contains skip_h).

## Question
Q41 found that plan changes of the fragment-charge ensemble carry 83-100 % of sum |dE_jump| in charged water boxes. Would a softer
weight function of the charge variants remove those jumps, and what would a switch for it have to pass?

## Answer (plain)
**Mostly they are not jumps.** The logged plan-change dE_jump is E(now) minus the old plan evaluated at the same geometry but with the
weights of the previous MD step (`gfnff_frag_charge.cpp:1398-1420`). In the CH3NH- boxes (Q24a) and in Cl- runs without heavy-atom
chemistry it is the one-step drift of the proton-window weights times the energy spread between charge groupings: 93-100 % of the
logged plan sum in the decomposed runs, 0 discrete events in 6 of 6 runs, no entering weight above 0.1 in 36423 printed Q24a lines.
The real discontinuities are two other things, both in hot Cl-/water (Q21 B0Xh, the 5 largest of 30 runs rerun): heavy-atom merges and
cuts of the base fragmentation at the Cl-O pass-1 threshold (543.6 kcal/mol) and three-partner swaps of a free hydrogen at a symmetric
bridge (148.0 kcal/mol), against 143.8 kcal/mol of drift. The Boltzmann-like weights (tau on energies, sigma on free charges) carry
<= 6.3 kcal/mol of 85-1441 kcal/mol of weight drift per run: making them softer changes nothing; a wider proton window only lowers the
logged drift (cosmetic).

## Measurements (n per cell in brackets)
| test | result |
|---|---|
| F1/F2 dt 0.25 / 0.125 / 0.0625 fs, 0.5 ps, mamide_w25 V1a 1000 K and cl_w30 B0 2000 K (4 seeds each) | mamide median plan |dE| ratio 0.23 / 0.06 (drift-like), tail of one seed step independent; cl_w30 too few lines |
| F3 per-call decomposition at verbosity 3 (4 runs) | dE = D + N - Lv, residual <= 0.9 kcal/mol per run; D (persisting keys) 93-100 % in the large-sum run; all drift is corner (proton window) weight |
| F4 Q21 B0Xh seeds 102/106/119/122/128 rerun (md.csv equal to Q21) | discrete 691.6 of 835.4 kcal/mol: heavy-atom merge/cut 543.6 (Cl1-O at 2.10 A), three-partner swap 148.0 |
| F5 same + existing `react_frag_heavy_split_blend` (3 seeds) | heavy class 543.6 -> 101.5 kcal/mol (-81 %; left: first merge of a bond formed inside the window); raw plan sum 691.4 -> 279.9 |

## Hypotheses (registered refutation and outcome, detail in PREREG section 2)
- H1 softer weights smooth the jumps: refuted as a cure (inner weights carry ~0; the drift is not a discontinuity).
- H2 stale charges: refuted for plan changes (old-plan variants were evaluated one step before and are re-solved; holds for variant react events, Q13).
- H3 integer placement switching: refuted (0 placement-only plan changes in 36423 Q24a lines).
- H4 measurement artefact (one-step weight drift): holds for Q24a and drift-type Q21 runs.
- H5 heavy-atom merges and three-partner swaps carry the discrete part: holds on 5 Q21 B0Xh seeds.

## Switch variants (opt-in, default off = bitwise, weight function per variant, no group parameter)
V1 wider proton window and V2 larger tau (existing PARAMs, no build; expected effect on discrete jumps 0), V3 the existing Q14 heavy-atom
window (no build), V4 (build, 0 new parameters) `react_frag_proton_partition`: every fragment within the proton window of a hydrogen gets
weight g_f / sum g, g_f = 1 - smootherstep((s_f - s_min)/w), corners in mixed radix; a third partner then enters continuously.
Recommended: V4 measured together with V3; V0 (consistent plan-jump reporting) is optional because `q43_discrete.py` on verbosity-3 logs gives
the split without a build. Pseudocode: PREREG section 3.

## Emulated effect and acceptance (PREREG sections 4-5)
Q21 B0Xh: discrete share of the plan sum 54.5-88.7 %; V3 + V4 expected to cut the discrete sum by ~85 % (range 70-95 %, n = 3-5 selected seeds),
the raw logged sum by 45-85 %. Q24a: no discrete part to remove (<= 3.4 %), raw sum unchanged except by V1 (cosmetic). The operator's K1 (raw
sums, -50 %) is kept and reported but is expected to fail in Q24 for any non-cosmetic variant; the deciding criterion K1c is the discrete sum
(-50 % and per-run median below half in Q21 B0Xh/B0; cells with < 5 kcal/mol baseline must not gain more than 5). K2 NVE drift +0.3
kcal/mol/ps, K3 static scorecard bitwise (the switch acts only with `react_frag_charge_ensemble` and proton mode), K4 collapses / Cl-O formations,
K5 FD gate incl. frames with 3 partners, K6 ctest, K7 bitwise off (975 x 2), K8 Q12b hysteresis; decision tree in PREREG.

## Cost and largest risk
One Opus build session (4-6 h), plugin ABI 51 -> 52 to be safe, ~10 CPU-h of MD (Q21 90 runs, Q24a 180 runs at verbosity 3, NVE 40).
Largest risk: V4 changes the charge distribution wherever a hydrogen has two or more partners in the window (also the two-partner formula),
so proton-transfer paths and barriers move (K8); next: corner count up to 3^4 per placement set (variant memory and the 256-variant guard).

## Limits
Q21 evidence from 5 selected seeds (65.8 % of the arm's sum) and 3 seeds with V3; Q21 B0 not reproducible with this binary; the discrete rule
(weight >= 0.1 per call) is a threshold, the largest smooth entry seen was 0.055 (one event checked by geometry). Human production testing pending.
