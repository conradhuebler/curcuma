# revgfnff coupling map: model sites and the findings they touch (Dec 14, 2026)

🤖 AI-generated, not reviewed. Operator request (Dec 13-14, 2026): think the open problems together and judge every variant on all
axes at once. Evidence comes only from the cited documents and from the three scorecard test runs of this date (F1.21); everything
else is marked **Vermutung** (conjecture). Status: **belegt** = a measurement supports it, **Vermutung** = not measured,
**widerlegt** = a pre-set test failed. n is given with every number. Units kcal/mol unless noted (kJ/mol = x 4.184).

Scorecard (`scripts/revgfnff_scorecard.py`, results in `test_cases/revgfnff_scorecard/`, not tracked) axes: **a** PA error of 64
species + hold-out 1 (n = 14) and 2 (n = 20); **b** ten sentinel sets + PX13/WCPT18/G21EA/G21IP; **c** 7 proton-transfer scans
with carried react topology; **d** react NVE drift and undo count (Q8/Q9, `--with-md`); **e** sugar ranking (n = 174/171), PCONF21,
SCONF; **f** bitwise neutral structures (562 Q5); **g** time per single point. Abbreviations: Q2A = [REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md),
WP = [REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md), GM = `gfnff_method.cpp`.

## 1. Model site -> findings

| model site | findings it touches (source) | status | test that checks it | axes | variants built | open |
|---|---|---|---|---|---|---|
| **Site hybridisation after (de)protonation** (neighbour-count rule: N/P nb 2 -> sp2 GM:11910, O/S nb 1 -> sp2 GM:11962, bare OH-/SH- sp by the CO rule GM:11967) | F1.19: bstrength of the carrier bonds rises at 24 of 35 anions, k_b part LOO ratio 0.722 (p 0.0001, n = 31); F1.20: rule on, N series 121 -> 84, O series 48 -> 84, LOO 28.46 -> 29.86 (n = 31), hold-out 1 ratio 0.868 (n = 14), hold-out 2 0.711 (n = 20, sd 2.86); BH76 27.29 -> 26.03 (12 of 76 reactions, OH- + CH3F pair) | **belegt** for N (per element N 30.9 -> 22.9, n = 6), **widerlegt** as a general anion rule in the F1.20 form (OH-/SH- overshoot, O 19.7 -> 28.4, n = 7) | F1.20 criteria A-D; scorecard t2 | a, b, c | `rev_anion_hyb_protonated` (opt-in) | narrower rule needs its own pre-registration and a third hold-out (hold-outs 1 and 2 are now seen) |
| same site, **proton-transfer corners in react** | scorecard t2 (new, Dec 14): with the F1.20 rule the carried scans of the 3 anionic systems change, the 4 cationic ones stay bitwise; rms of the shape vs r2SCAN-3c ClH2O- 23.8 -> 10.4 (fwd) / 34.5 -> 13.7 (bwd), OH-...H2O 18.7 -> 3.2 / 14.7 -> 4.7, FH2O- bwd 53.3 -> 35.5; largest step not larger in any system (n = 7) | **belegt** that it couples; r2SCAN-3c is no reference for anions (Q0 mean abs I 10.83), so "better shape" is a **Vermutung** | scorecard axis c (fwd and bwd) | c, d | same switch | react MD with a firing site not run (F1.20); DLPNO points on one anionic scan |
| same site, **CSR offsets** (`rev_charge_state_ref`, per element x charge) | F1.2: CSR raises the within-element PA spread (N 76.6 -> 86.7, P 29.8 -> 90.9, n = 2 each); Q6: the CSR step in ClH2O- (26.6-27.5) is the charge-state blend, not bond perception | **Vermutung** that part of the CSR offset compensates the hybridisation error (an element constant cannot follow a per-site bstrength change) | scorecard with CSR alone and CSR + rule (section 2, V2) | a, b, c | CSR T0/T3 (built in) | not measured together |
| same site, **SN2 diabats** | Q2b stage 2: a diabat is a full GFN-FF topology incl. hybridisation; F1.20 changed the CH3 of the SN2 TS and hoch3fcomp2/ts | **Vermutung** (EVB line stopped, WP 2a) | BH76 per reaction (axis b) | b | `rev_vb_*` (stopped) | none planned |
| **Element-neighbour switches dxi/dgam** (ff factors, `EEQSolver::calculateDgam`) | F1.16: 0 of 32 directions pass (best ratio 0.222); removing the N dgam shrinks the N series by 33 (n = 1 pair) at sentinel ratio 0.155 (IL16 moves most); default review: `dgam_pi_membership` changes 442 structures, sugar Spearman unchanged 0.686/0.414 (n = 174/171) | **widerlegt** as a PA lever under sparing; coupling to conformer HB strength **Vermutung**, for the one switch measured: no effect on the sugar ranking | F1.16 gate; axes b, e | a, b, e | `dgam_pi_membership` (opt-in, other purpose) | N dgam and the F1.20 rule both shrink the N series: overlap not measured |
| **n_heavy term** (substituent count at the site) | F1.15: S1 training 0.90 (p 0.0088, n = 31), hold-out 1 0.42 but confounded with acceptor carbanions; F1.17: A carries (0.779, n = 20, gain from 7 species), B fails (p 0.097); F1.20 post hoc: + n_heavy on top of the rule 0.884 (no additive gain, expected 0.580 from F1.19) | **Vermutung** (small signal; reading table: constants per element only) | F1.17 criteria A/B | a | none (not in the code) | interaction with the hybridisation rule: the rule removes part of what n_heavy described (N) |
| **bstrength / k_b** (bond force constant, GM:9203, bsmat GM:8500) | F1.19: k_b part carries an n_heavy-independent part (r_nh +0.08), N k_b r_err +0.87 (n = 6), P k_b span 88.6; F1.18: bond term over-responds (r +0.73), a physically signed k ~ b term enlarges the error | **belegt** in sample (n = 31), out of sample only through F1.20 | F1.19 split; F1.20 | a, b | through `rev_anion_hyb_protonated` | P k_b span not touched by the rule (P 28.9 -> 29.4) |
| **Coulomb self-energy / hardness** (EEQ Phase 2) | F1.10 A': the PA spread sits in Coulomb (span 66-104 per anion element, n = 5-7), second in Bond; F1.11 SQE kappa 0/10; F1.12 EEQ refit 0 directions (chi moves sentinels as much); F1.13 EEQ-BC M0 28.5 -> 142.9; F1.14 dipoles 4-15x too small | carrier **belegt**, all four levers **widerlegt** under sparing | F1.11-F1.14 gates | a, b | SQE (opt-in), override path fixed (F1.12) | atom-in-molecule closure (T4-type, Q2A finding 2) not built |
| **Bond detection and undo energies in react** | Q6: fresh-SP steps (ClH2O- 83) are an artefact, carried 11.6-28 and continuous; carried surface hysteresis up to 17.5 (ClH2O-); Q8: NVE loss -6.33 kcal/mol/ps at undone X-H contact formations (n = 6); Q9: row +1 channel removed, drift -2.54 (A1 -2.11 missed), undo count 0.92 | **belegt** | Q9 A1-A3; scorecard axis d | c, d | `react_undo_energy_consistent` (opt-in) | logged channel (row 0) open; hysteresis not fixed |
| **Fluorine pattern** (beta-F next to the site) | F1.17: 4 of 4 fluoro residuals +36 to +57 (n = 4) plus CF3CH2O- +49 in hold-out 1; scorecard t2: the F1.20 rule leaves them (+37 to +52) | pattern **belegt** (n = 5), cause **Vermutung** (inductive effect beyond the first shell) | per-species residuals of axis a | a | none (group term excluded by the design rule) | only an atom-level route; F1.16 directions failed |
| **CSR** (charge-state reference table, Q2a, F1.2) | Q2A: T3 halves the SN2 hold-out reaction error 69.1 -> 40.1 (n = 14, 6 effective group values), no table improves the barrier/TS (I 28.2); F1.2 spread up with CSR; F1.11/F1.15 side rows: CSR worsens anion M0 28.5 -> 33.7 (n = 31) | **belegt** for reaction energies of halide SN2, **widerlegt** for the within-element PA spread | Q1/Q2a hold-out (`scripts/q0_holdout.py`, not an axis of the scorecard) | a, b, c | `rev_charge_state_ref` T0 + Br/I | no Br/I halide outside the hold-out; IL16 decides against T1/T4 cations |
| **EVB/VB diabats** (Q2b) | F0.1: Marcus-linear null I MAD 4.3 beats EVB 9.5-11.5 (n = 14); N/P couplings 4-12x smaller | **widerlegt** (line stopped) | - | b, c | `rev_vb_diabat`, `rev_vb_evb`, ... (opt-in) | none |
| **Sampling surface** (F0.3, Fable reviews A/B) | F0.3: sieve holds in 2 of 5 repetitions, GFN-FF-optimised vs gfn2-optimised Spearman 0.49 (one molecule); reviews disagree on exploration vs selection | **Vermutung** both ways; decisive measurement F2.2 missing | F2.2 (operator release) | e (sugar only as a static proxy) | none | outside the scorecard |

Reading across rows: one site (hybridisation of the anionic centre) appears in four rows and moves axes a, b and c together;
the Coulomb levers moved a and b together in the wrong ratio (F1.12, F1.16). The scorecard makes both visible in one run.

## 2. Joint variants to test together (scorecard as acceptance)

Acceptance for every variant: scorecard against b2 (frozen a8c2bedf) on all standard axes plus `--with-md` when react flags are
involved; pre-set criteria as in F1.20 (anions LOO <= 0.85 x M0, sd ratio <= 1.4, series; sentinels <= +1.0 per set; PT largest
step not larger; neutral bitwise unless the variant intends otherwise; sugar train not worse). Hold-out 1 and 2 are **seen** by
F1.20 and no longer independent for any hybridisation variant: a third hold-out is required (below).

| id | combination | why together | hold-out | cost |
|---|---|---|---|---|
| V1 | hybridisation rule narrowed (only sites whose saturated neighbours are all C/Si/H, or N/P only; OH-/SH- excluded from the sp start) + per-element constants, no n_heavy slope | F1.20 per element: N improves, O/S worsen from the CO-rule sp start; F1.17 reading table: constants, no slope | new hold-out 3: N/P anions with n_heavy 0-3 not in F1.15/F1.17, plus O/S anions with substituents, about 20 species; PREREG before the build | 1 small src change (opt-in), 40 ORCA jobs |
| V2 | V1 (or the F1.20 rule) + CSR T3 (`rev_charge_state_ref`) | CSR raises the within-element spread (F1.2) that the rule partly removes (N); both act on the anion charge-state energy | Q0 SN2 hold-out (reaction error, n = 14) plus hold-out 3 | no build; scorecard + `q0_holdout.py` |
| V3 | opt-in bundle "charge state": rule + `react_undo_energy_consistent` + CSR, react MD on | the rule changes react PT corners (axis c, t2) and the undo path decides NVE (axis d); they meet in anionic water clusters | cl_w30 and a new anionic cluster not used in Q7-Q9 (n = 3 seeds) | 12 MD runs per arm, about 20 min on 6 cores |
| V4 | V1 + N dgam scale (F1.16 D3' column) | both shrink the N series (37 and 33, n = 1 pair each); overlap or additivity unknown | as V1 | needs a new opt-in PARAM for the D3' factor (none in `gfnff.h`; F1.16: `param_json` cannot express it) |

What would refute the coupling reading: V2 with CSR alone and CSR + rule giving the same within-element spread (no interaction);
V3 with the rule leaving axis d unchanged on a cluster where the rule fires.

## 3. Limits and gaps

- The scorecard has no SN2 hold-out axis (Q1/Q2a `q0_holdout.py`), no GMTKN55-wide or MOR41 axis and no GPU axis; react MD with a
  firing anionic site has not been run.
- PT axis reference is r2SCAN-3c (shape only); DLPNO exists for no scan.
- Statements in section 1 marked Vermutung come from reading the documents, not from a test made for them.
