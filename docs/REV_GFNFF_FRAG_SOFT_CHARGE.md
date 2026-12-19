# revgfnff: soft fragment charge constraint (`-gfnff.rev_frag_soft_charge`, Nov 20, 2026)

🤖 AI-generated, ⚙️ machine-tested; human production testing pending. Opt-in, default off, `revgfnff` only, CPU.
Code: `GFNFF::buildFragSoftCoupling()`, `finishFragSoftSolve()`, `fragSoftGradient()`, `fragSoftPairCounts()`
(`ff_methods/gfnff_method.cpp`), soft KKT branch in `EEQSolver::calculateFinalCharges()` (`setFragSoftLaplacian`).

## Model
- GFN-FF solves the Phase-2 EEQ with one integer constraint per fragment (bond-graph component, `detectMolecularFragments`
  on `nb_full`). At an SN2 transition state the C...X contacts are longer than the bond threshold (1.25 x CN radii), so
  X-, CH3 and X stay three fragments and the charge cannot delocalise (Cl-/CH3Cl: barrier error +78.5 kcal/mol, n = 1).
- With the switch, touching groups A, B exchange charge t_AB through a conductance c_AB = c0 s(b_AB), b_AB = sum of the
  narrow bond order (`rev_bo2_*`) over the A-B pairs, s = cubic smoothstep on [b_lo, b_hi] (exactly 0 below b_lo).
- Charges minimise 1/2 q^T A q - chi^T q + sum t^2/(2c) subject to C q - B t = Q: KKT block [[A, C^T], [C, -L]], L the
  weighted contact Laplacian, dense LU. The total of every contact-connected set stays exact. Where the projected PCG is
  resolved (`auto` from 500 atoms, or `solve_method ppcg`) the same system is solved thin since Q48 (Dec 19, 2026): A + C^T
  L_c^+ C per contact component, one constraint per component ([REV_GFNFF_Q48_THIN_EEQ_2026-12-19.md](REV_GFNFF_Q48_THIN_EEQ_2026-12-19.md)).
- Energy: workspace energy at the soft charges plus sum c (lambda_A - lambda_B)^2 / 2 (not in the term table). Gradient:
  stationary in q and t, so only -1/2 (dlambda)^2 dc/db db/dx is added; FD gate passed (below).
- Phase 1 (topology charges, bond/angle parameters, alpeeq, dgam) is unchanged: a geometry-dependent Phase-1 coupling
  would enter about ten parameter classes without dq/dx, and the `-sp` FD gate would fail.

## Switches
| PARAM | Default | Meaning |
|---|---|---|
| `rev_frag_soft_charge` | false | on/off; false = bit-identical |
| `rev_frag_soft_c0` | 1.0 | conductance at full contact (e^2/Eh) |
| `rev_frag_soft_b_lo`, `rev_frag_soft_b_hi` | 0.05, 0.5 | smoothstep window of b_AB |
| `rev_frag_soft_scope` | charged | charged = net-charged systems only; all = every system |
| `rev_frag_soft_pairs` | heavy | heavy = pairs with H or a metal do not count; all = every pair |

## Measured (binary md5 c5534afd, 1 thread, fresh directory per structure, `-cache_topology false`)
- Off: md5 of the `-sp` batch output equal to the build before for GMTKN55 2462/2462, MOR41 95/95, S30L-CI 90/90,
  sugars 345/345, BH76 86/86, SN2 paths 26/26; plain gfnff likewise.
- c0 = 1 (charged, heavy): BH76 anionic SN2 (n = 16) MAD 75.58 -> 35.03, MSE +66.63 -> -7.21; BH76 (n = 76) 43.25 -> 34.71;
  SN2 Cl path barrier error +78.5 -> +41.4 (vs GFN2 CI-NEB, n = 1). c0 was chosen on BH76 anionic (in-sample).
- 12 of 2462 GMTKN55 structures change; only G21EA gets worse (+1.76 MAD, one structure, Cl2- EA_25).
- `pairs all` (first version) was rejected: AHB21 11.08 -> 15.73, CHB6 2.41 -> 33.34 (n = 6), WATER27 overbound.
- FD (h = 1e-3 A, all 3N): max |FD - g| 1.0e-6 to 5.7e-6 Eh/A on 8 structures, h^2 scaling checked on two.

## Not tested
MD (energy conservation), optimisations, react topology mode (switch inactive there), periodic cells (inactive), GPU (the device EEQ does
not know the switch; whether `-gpu cuda` falls back or ignores it was not checked), metals, Phase-1 coupling; large systems run the thin path since Q48 (K2 there: 1968 atoms, n = 1).

## Uebernahme (20.11.2026, Orchestrator)

Diff unveraendert uebernommen (ohne X2-Ausnahme). Nachpruefung im Hauptklon, Binary `release_sn2` (CPU, md5 `0cfd881990ce67f2c21a17fc6375da2c`): `check_gfnff_fallbacks.py` 312 Literale ok; Schalter aus: `-sp`-Energie identisch zu `release_cuda3` auf 21 Strukturen aus `test_cases/structures` (n = 21, 19 mit Energieausgabe, Unterschied nur im Zeittext); Schalter an: BH76 `fch3clts` (q = -1) -1,5594 gegen -1,4352 Eh. Bekannt: G21EA verletzt Regel B (+1,76 kcal/mol, n = 25, nur Cl2-); c0 = 1 ist in der Probe (BH76 anionische SN2, n = 16) gewaehlt, Hold-out und MD ausstehend; ctest nicht gelaufen (nur Ziel `curcuma` gebaut).
