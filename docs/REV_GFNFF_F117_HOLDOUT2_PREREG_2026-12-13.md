# F1.17 second hold-out pre-registration: n_heavy without acceptor carbanions (Dec 13, 2026)

AI-generated (🤖), written before any reference job of this set; not reviewed. To be committed by the operator before the first ORCA job.
Predecessor: [F1.15 pre-registration](REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md) and its result
([Q2A, F1.15 hold-out result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f115-hold-out-result-dec-12-2026)). Model-side script
`test_cases/revgfnff_q2b_evb/f117_holdout2_predict.py` (`.json`, `.out`; structures in `f117_holdout2/`, not tracked). Convention as F1.4:
anion PA = E(HA) - E(A-), electronic, no ZPE, err = curcuma - DLPNO, kcal/mol (kJ/mol = x 4.184).

Why: hold-out 1 passed (S1/S0 MAD ratio 0.42, n = 14), but its four n_heavy = 3 species were all acceptor-substituted carbanions, so n_heavy
and delocalisation were confounded; without them the ratio was 0.76 (n = 10, post hoc). This set has no carbon site at all.

## (a) Species (20 anions; none in `f14_species_table.json` or in hold-out 1)

Site = O, N, S or P; conjugate acid = proton on the site. n_heavy = non-H atoms within 1.25 x (sum of covalent radii) of the site atom
(rule of F1.15; equals the registered value for all 20 xtb start structures). O and S carry n_heavy 1 only, N and P 1 or 2; no acceptor, no
conjugation at the site. Priority order = column #; every prefix of length >= 12 keeps >= 3 species per element and >= 4 with n_heavy 2.

| # | species | site | n_heavy | tag | reason |
|---|---|---|---|---|---|
| 1 | pyrrolidide C4H8N- | N | 2 | ring | five-ring, saturated |
| 2 | phospholanide C4H8P- | P | 2 | ring | five-ring, saturated |
| 3 | n-C3H7NH- | N | 1 | alkyl | n-propyl, chain length vs C2H5NH- (hold-out 1) |
| 4 | t-C4H9PH- | P | 1 | alkyl | tert-butyl, alpha branching |
| 5 | t-C4H9O- | O | 1 | alkyl | tert-butyl, three beta carbons |
| 6 | CF3CH2S- | S | 1 | fluoro | S analogue of the hold-out-1 outlier CF3CH2O- (+49 kcal/mol) |
| 7 | piperidide C5H10N- | N | 2 | ring | six-ring |
| 8 | CH3(i-C3H7)P- | P | 2 | alkyl | acyclic, methyl + isopropyl |
| 9 | CHF2CH2O- | O | 1 | fluoro | fluorine count 2 (series with CF3CH2O-, CH2FCH2O-) |
| 10 | i-C4H9S- | S | 1 | alkyl | iso-butyl, beta branching |
| 11 | (CH3)3SiO- | O | 1 | silyl | silanolate; O-Si pair absent from training |
| 12 | c-C3H5S- | S | 1 | cyclopropyl | cyclopropyl |
| 13 | CF3CH2NH- | N | 1 | fluoro | beta-CF3 at N |
| 14 | H3SiPH- | P | 1 | silyl | P-Si pair absent from training |
| 15 | azetidide C3H6N- | N | 2 | ring | four-ring (strain) |
| 16 | phosphinanide C5H10P- | P | 2 | ring | six-ring |
| 17 | H3SiNH- | N | 1 | silyl | N-Si pair absent from training |
| 18 | c-C3H5PH- | P | 1 | cyclopropyl | cyclopropyl |
| 19 | CH3(t-C4H9)N- | N | 2 | alkyl | acyclic, methyl + tert-butyl |
| 20 | CH2FCH2O- | O | 1 | fluoro | fluorine count 1; risk: ring closure to oxirane + F- in the r2SCAN-3c optimisation (then excluded) |

Distribution: O 5, S 4 (all n_heavy 1); N 7 (3 x 1, 4 x 2); P 6 (3 x 1, 3 x 2); n_heavy 2: 7. Substituent subsets (fixed now): fluoro
{6, 9, 13, 20}, silyl {11, 14, 17}, plain (alkyl, ring, cyclopropyl) = the other 13.
Not chosen: (H3Si)2N- (Si negative hyperconjugation = a delocalisation confound of its own), cyclopropoxide (ring opening of a strong base),
H3SiCH2O- (Brook rearrangement), iso-butyl at O (O already has five).

## (b) Frozen values (b2, kcal/mol; from `f117_holdout2_predict.out`)

Fit as F1.15: within-element least-squares slope, c_Z = mean_Z(err - s n_heavy). Set 35 = training anions (reproduces `f115_substituent.json`
to 7e-15); set 49 = 35 + the 14 hold-out-1 anions with their r2SCAN-3c-geometry errors (`f115_holdout_eval.json`).

| model | role | s | c_N | c_O | c_P | c_S | mean n_heavy N / O / P / S (set) |
|---|---|---|---|---|---|---|---|
| S0_49 | primary reference | 0 | 1005.01 | 995.89 | 961.61 | 957.72 | 1.125 / 0.900 / 1.125 / 0.875 |
| S1_49 | **primary** | +32.181 | 968.80 | 966.93 | 925.40 | 929.56 | as above |
| S0_35 | control reference | 0 | 998.78 | 988.91 | 956.93 | 959.28 | 1.000 / 0.857 / 1.000 / 0.800 |
| S1_35 | control | +28.967 | 969.82 | 964.08 | 927.96 | 936.11 | as above |
| S1_45 | reported only | +28.850 | 972.55 | 969.93 | 929.15 | 932.47 | set 49 minus the 4 acceptor carbanions |

Missing constants: all four site elements have a constant in every set; a species whose site element has none is not admissible (none is).
Si and F occur only as substituents and need no constant. Note before the data: s_49 is raised by the four acceptor carbanions (S1_45: 28.9).
Predicted errors (depend only on element and n_heavy): S1_49 - S0_49 = +28.2 for N/P with n_heavy 2, -4.0 for N/P with n_heavy 1,
+3.2 for O, +4.0 for S. The test is therefore carried by the 7 n_heavy = 2 species; the n_heavy 1 species test the constants.

| element, n_heavy | S0_49 | S1_49 | S0_35 | S1_35 | S1_45 |
|---|---|---|---|---|---|
| N, 1 | 1005.0 | 1001.0 | 998.8 | 998.8 | 1001.4 |
| N, 2 | 1005.0 | 1033.2 | 998.8 | 1027.7 | 1030.2 |
| P, 1 | 961.6 | 957.6 | 956.9 | 956.9 | 958.0 |
| P, 2 | 961.6 | 989.8 | 956.9 | 985.9 | 986.8 |
| O, 1 | 995.9 | 999.1 | 988.9 | 993.0 | 998.8 |
| S, 1 | 957.7 | 961.7 | 959.3 | 965.1 | 961.3 |

Documentation only (start geometries: Open Babel --gen3d, xtb 6.7.1 GFN2 --opt tight, gas phase; 40/40 converged, connectivity kept;
curcuma b2 `/tmp/curcuma_frozen_f113`, md5 a8c2bedf...): PA_model per species in `f117_holdout2_predict.out`. The final model side is
recomputed on the r2SCAN-3c geometries.

## (c) Procedure

1. Reference (after this file is committed): r2SCAN-3c Opt+Freq of A- and HA (protocol of F1.4/F1.15), start = `f117_holdout2/<key>_{A,HA}/sp/s.xyz`;
   DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO single points. Imaginary mode: re-optimise along the mode once (as F1.15).
2. Model: `curcuma -sp -method revgfnff -charge q -no_bmt -threads 1` with `/tmp/curcuma_frozen_f113` on the r2SCAN-3c geometries; nothing refitted.
3. Evaluation script imports `criteria`, `criterion_B`, `perm_matrix`, `ranks`/`spearman` from `f117_holdout2_predict.py` (not retyped).

## (d) Criteria (fixed now)

Primary (A), for S1_49 against S0_49 on all evaluable species:
1. MAD(err - S1_49) <= 0.85 x MAD(err - S0_49);
2. hold-out slope s_h = sum(x y) / sum(x x) > 0, no intercept, x = n_heavy - mean n_heavy of the element in set 49 (table b), y = err - c_Z(S0_49);
3. Spearman rho(S1_49 prediction, err) >= 0.5 over all evaluable species.
Verdict: **carries** = 1-3 met; **refuted** = ratio >= 1.12; otherwise **not decidable**. Fewer than 12 evaluable: report only, no verdict.
S1_35 against S0_35 (set-35 means in 2) is evaluated with the same rules as control and labelled; S1_45 is reported only.

Second criterion (B), within-element slope without any element constant, N and P only:
s_w = sum_Z sum_i (n_i - n_Z)(err_i - err_Z) / sum_Z sum_i (n_i - n_Z)^2 (means over the hold-out species of element Z).
B passes if s_w > 0 and the exact one-sided permutation p (all distinct assignments of the observed n_heavy values within each element;
700 for the full set) is < 0.05. Reported with it, not counted: exact two-sided permutation p of s_w = s_49 ("consistent with s_49" if
p >= 0.05); MAD ratio S1_49/S0_49 separately in the n_heavy = 2 and n_heavy = 1 subsets; stratified bootstrap 95 % interval of s_w.
B needs both n_heavy levels in an element; an element that loses a level drops out of B; with neither N nor P left, B is not evaluable.

Decisions fixed now (F1.15 had to make these afterwards, `f115_holdout_eval.out` Decisions 1-6):
1. Evaluable = anion and acid both: Opt+Freq ok, 0 imaginary modes after the final optimisation, DLPNO ok, r2SCAN-3c connectivity equal to the
   xtb start (1.25 x covalent radii). A failing pair is excluded and listed, never replaced.
2. Verdict mapping as above; a pass of S1_35 alone is reported as control, not as support.
3. Bootstrap (ratio and s_h intervals, reported): species with replacement, 2000 draws, seed 20261213, percentiles 2.5/97.5; draws with
   sum(x x) = 0 discarded and counted. Criterion B uses the exact permutation, not the bootstrap.
4. Spearman: average ranks for ties, own code (`ranks`); within-element rho (err and prediction centred per element, elements with one
   species drop out) reported, not counted.
5. n_heavy is re-determined on the r2SCAN-3c anion; a change keeps the species, uses the new value, is flagged; predictions follow from (b).
6. S2 (per-element slope) and S5/dE_pol are not evaluated in this hold-out.
7. Substituent patterns (descriptive, decision-relevant in (f)): a subset shows a pattern if >= 3 of the 4 fluoro species, or all 3 silyl
   species, have S1_49 residuals (err - S1_49) of one sign larger in magnitude than MAD(err - S1_49) of the plain subset. The O fluorine
   series CH2FCH2O- / CHF2CH2O- / CF3CH2O- (hold-out 1, +49.3 against S1_35) is reported as residual against F count.

Known weaknesses (written before the data): rho is driven by the element constants (prediction constant within O and S); the ratio criterion
sees only the 7 n_heavy = 2 species; DLPNO and missing ZPE are part of the target, as in F1.4.

## (e) Power (simulation, `f117_holdout2_predict.out`)

(A) paired bootstrap of the 10 hold-out-1 non-carbon species (S0_35/S1_35 residual pairs, ratio 0.762), |r1| rescaled to the true ratio,
20000 draws: at n = 20, P(ratio <= 0.85) = 0.77 for a true ratio 0.76 and 0.145 for 1.00; P(ratio >= 1.12) = 0.001 and 0.225.
(B) simulation in this design: err = S0_49 + lambda (S1_49 - S0_49) + eps, eps drawn from 34 out-of-sample S1 residuals of N/O/P/S
(24 training LOO, 10 hold-out 1; MAD 17.8), full criterion, 20000 draws:

| n (n_heavy 2) | true ratio (lambda) | P(carries) | P(refuted) | P(B) | P(carries and B) |
|---|---|---|---|---|---|
| 12 (4) | 0.76 (1.06) | 0.73 | 0.02 | 0.00 (9 permutations, p >= 1/9) | 0.00 |
| 16 (6) | 0.76 (0.99) | 0.75 | 0.02 | 0.56 | 0.51 |
| 18 (6) | 0.76 (1.09) | 0.80 | 0.01 | 0.77 | 0.70 |
| 20 (7) | 0.76 (1.04) | 0.80 | 0.00 | 0.77 | 0.70 |
| 20 (7) | 1.00 (0.42) | 0.16 | 0.24 | 0.26 | 0.11 |
| 20 (7) | 1.24 (0, no slope) | 0.005 | 0.78 | 0.05 | 0.003 |

Choice n = 20: power for "carries" rises from 0.73 (n = 12) to 0.80, and B is only testable from n ~ 16 (exact permutation set).
Limit: the 0.85 threshold does not separate a true ratio of 0.76 from 1.00 at n <= 20 (false "carries" 16 % at 1.00; a ratio of 1.00 here
means a real but smaller slope, lambda 0.42, so B passing there is not false). Against "no slope at all" the false-alarm rate is 0.5 %.
20 gives margin for exclusions (>= 12 rule; CH2FCH2O- at risk).

## (f) Reading table (decision after the evaluation; all rows also report S1_35 and S1_45)

| result | meaning | next decision |
|---|---|---|
| A carries, B passes, s_w consistent with s_49, no F/Si pattern | n_heavy carries at O/N/S/P without acceptors | build as opt-in, global slope + element constants (refit on all evaluated anions, operator release) |
| A carries, B passes, s_w below s_49 (p < 0.05) | slope real but inflated by the acceptor carbanions | build as opt-in only with the S1_45-type slope; refit decision by the operator |
| A carries, B fails | gain comes from the constants / O-S shift, not from n_heavy | parameters per element only (constants), no slope |
| A not decidable, B passes | slope real within N/P, MAD gain too small at n = 20 | no build; per-element slope for N/P only as a candidate, needs a further hold-out |
| A not decidable, B fails | no evidence either way | stop the n_heavy line (no build) |
| A refuted (ratio >= 1.12) | the hold-out-1 pass was the acceptor confound | discard n_heavy; delocalisation is a separate question |
| S1_35 carries, S1_49 does not | the hold-out-1 carbanions moved the parameters | use set-45 parameters if built at all |
| fluoro pattern (any row) | beta-fluorine inductive effect not described by n_heavy | no fluoro term (group parameters excluded by the design rule); only an atom-level route (F1.16 directions) |
| silyl pattern (any row) | site-Si pair differs | a site-element/Si pair parameter; admissibility under the design rule is an operator decision |
| fewer than 12 evaluable | - | report only |

## (g) Cost

40 structures (20 species x A-/HA; F1.15 counting "28 jobs for 14 species"), each r2SCAN-3c Opt+Freq + DLPNO single point. Mean size 12.7
atoms / 4.7 heavy atoms against 10.9 / 4.4 in hold-out 1; scaled from 1.3 h at 8 cores for hold-out 1 by sum(heavy^3) (x 1.59) or
sum(atoms^3) (x 2.34): 2.1-3.0 h at 8 cores, 17-24 core hours (estimate, not measured).

## (h) Faults and agent decisions in this pre-registration

- First power run used a stratified bootstrap interval for criterion B; it was anti-conservative (B "passed" in 10-28 % of draws without any
  slope, cells of 2-4 species). Replaced by the exact within-element permutation before any reference number existed (false-alarm 0.05).
- Agent choices not in the task: S1_45 as reported-only control; the true-ratio-1.00 scenario realised as a smaller slope (lambda 0.42), and
  an additional "no slope" scenario (lambda 0); species priority order; consistency test of s_w against s_49 (reported, not counted);
  substituent-pattern rule 7 in (d).
- At n = 14 a true ratio of 0.76 is not reachable in this design (lambda <= 3); that row is missing from the power table in the `.out`.
