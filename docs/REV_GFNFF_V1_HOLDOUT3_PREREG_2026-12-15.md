# F1.23 third hold-out pre-registration: V1 forms of the anionic-site hybridisation rule (Dec 15, 2026)

AI-generated (🤖), written before any reference job of this set; not reviewed. To be committed by the operator before the first ORCA job.
Predecessors: [F1.15 PREREG](REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md), [F1.17 PREREG](REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md); rule and
tuning data: [Q2A, F1.20, F1.22, F1.23](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f123-v1-narrower-anionic-site-hybridisation-dec-15-2026).
Model-side script `test_cases/revgfnff_q2b_evb/f123_holdout3_predict.py` (`.json`, `.out`; structures in `f123_holdout3/`, not tracked).
Convention as F1.4: anion PA = E(HA) - E(A-), electronic, no ZPE, err = PA_model - PA_DLPNO, kcal/mol (kJ/mol = x 4.184).

**Read first (operator decision before the commit).** With the criteria exactly as set in the task, this hold-out is not able to decide:
(i) the sd criterion (sd ratio <= 1.4) is met with probability about 0.02 even by the V1 arms (estimate from the 34 seen hold-out anions,
section e), so "carries" is close to impossible whatever the data; (ii) a true MAD ratio of 0.76 is not reachable in this design (constants
per element absorb the uniform part of the V1 shift; the expected ratio is at best 0.81-0.83), so the requested power of 0.8 at 0.76 cannot be
met at any n <= 30. Section (f) lists the alternatives; nothing in (d) was changed by the agent.
**Two versions are laid open: version A = section (d) as set in the task; version B = section (d-B), proposed after the power analysis.**
The operator chooses one before the commit; the other is deleted or marked "not in force". Version B is motivated only by the power
analysis and the tuning set (69 seen anions); no hold-out-3 reference exists, so no hold-out-3 number entered the choice.

## (a) Arms and what is tested

| arm | flags (`-method revgfnff`, preset b2) | binary |
|---|---|---|
| off (S0) | none | frozen `/tmp/curcuma_frozen_f113` (md5 a8c2bedf...) |
| V1a | `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P` | new build (F1.23) |
| V1b | `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P,O,S`, `rev_anion_hyb_co_fix true` | new build (F1.23) |

`co_fix` raises a site the reference CO rule put at sp (bare OH-, SH-, and here ClO-) by one step to sp2 instead of two to sp3 (agent reading
of the task, see F1.23). Question: does a V1 form predict the PA of new saturated-site anions better than off, each with per-element
constants frozen on the 69 tuning anions? Both V1 arms are tested against off (two primary tests, no multiplicity correction; stated, not hidden).

## (b) Species (30 anions; none in `f14_species_table.json`, hold-out 1 or hold-out 2)

Site = the anionic atom; conjugate acid = proton on the site. Every species has a saturated candidate site (the F1.22 rule fires at exactly the
registered atom in all 30 xtb anions; checked). n_heavy = non-H neighbours of the site within 1.25 x covalent radii (F1.15 rule). No fluorine,
no silicon (0 of the allowed 4). Priority order = #; the prefix of 24 is N 10, P 6, O 4, S 4 (the task minimum) and holds all O/S hetero species.

| # | species | site | n_heavy | tag | # | species | site | n_heavy | tag |
|---|---|---|---|---|---|---|---|---|---|
| 1 | i-C3H7NH- | N | 1 | alkyl | 16 | n-C4H9PH- | P | 1 | alkyl |
| 2 | CH3(C2H5)N- | N | 2 | alkyl | 17 | (CH3)2NNH- | N | 1 | hetero (N-N) |
| 3 | i-C3H7PH- | P | 1 | alkyl | 18 | neo-C5H11O- | O | 1 | alkyl |
| 4 | CH3(C2H5)P- | P | 2 | alkyl | 19 | t-C4H9S- | S | 1 | alkyl |
| 5 | n-C3H7O- | O | 1 | alkyl | 20 | (i-C3H7)2N- | N | 2 | alkyl |
| 6 | n-C3H7S- | S | 1 | alkyl | 21 | P2H3- | P | 1 | hetero (P-P) |
| 7 | N2H3- (hydrazide) | N | 1 | hetero (N-N) | 22 | n-C4H9NH- | N | 1 | alkyl |
| 8 | (n-C3H7)2N- | N | 2 | alkyl | 23 | (n-C3H7)2P- | P | 2 | alkyl |
| 9 | CH3OO- | O | 1 | hetero (O-O) | 24 | CH3(n-C3H7)N- | N | 2 | alkyl |
| 10 | HSS- | S | 1 | hetero (S-S) | 25 | c-C6H11NH- | N | 1 | ring |
| 11 | t-C4H9NH- | N | 1 | alkyl | 26 | morpholide | N | 2 | ring, hetero |
| 12 | (i-C3H7)2P- | P | 2 | alkyl | 27 | c-C6H11PH- | P | 1 | ring |
| 13 | ClO- | O | 1 | hetero, CO rule | 28 | CH3(t-C4H9)P- | P | 2 | alkyl |
| 14 | CH3SS- | S | 1 | hetero (S-S) | 29 | c-C6H11O- | O | 1 | ring |
| 15 | azepanide | N | 2 | ring | 30 | c-C6H11S- | S | 1 | ring |

Distribution (30): N 12 (6 x n_heavy 1, 6 x 2), P 8 (4 / 4), O 5, S 5 (n_heavy 1 only: an O/S site has one neighbour). OH-/SH- analogues
(bonus): CH3OO-, HSS-, CH3SS- (site with a heteroatom neighbour) and ClO- (the only one the CO rule reaches; HSS-/CH3OO- are sp2 sites).
Not chosen: BrO-/IO- (ECP basis needed for DLPNO), HOS- (isomer HSO-), CH3ONH- (N-O cleavage risk), cyclopropyl/oxiranyl and beta-F
species (ring opening, fluoro pattern of F1.17), silyl (F1.17 Si pattern absent but a second confound).

## (c) Frozen values (kcal/mol; from `f123_holdout3_predict.out`)

Constants c_Z(arm) = mean err of that arm over the 69 tuning anions (35 training on the f110 geometries + 14 hold-out 1 + 20 hold-out 2 on the
r2SCAN-3c geometries; values from the scorecard JSONs `test_cases/revgfnff_scorecard/f123_V1a.json`, `f123_V1b.json`, base = frozen b2).
No slope (F1.17 reading table: constants only). The rule has no number, so nothing else is fitted.

| arm | c_N | c_O | c_P | c_S | n N / O / P / S |
|---|---|---|---|---|---|
| off | 1017.12 | 998.63 | 966.25 | 961.83 | 15 / 14 / 14 / 11 |
| V1a | 983.84 | 998.63 | 960.47 | 961.83 | same |
| V1b | 983.84 | 991.93 | 960.47 | 956.86 | same |

Prediction = PA_model(arm) - c_Z(arm) (= predicted DLPNO PA). On the xtb start geometries (documentation only), d = pred(V1) - pred(off):
N n_heavy 2 -19.4 to -20.8 (6 species), N alkyl n_heavy 1 about -2, hydrazides +15.8 (N2H3-) and +3.9; P -0.4 to -1.9 (all 8);
V1b only: HSS- +16.5, CH3SS- +16.8, O -0.7 to -3.7, alkyl S -0.4. V1a and V1b differ in 10 species (all O and S), by more than 5 kcal/mol
only in HSS- and CH3SS-; `co_fix` itself moves ClO- by -0.7 against the F1.22 rule (weakly tested). The test is carried by about 10 species.

Model side (documentation): Open Babel --gen3d, xtb 6.7.1 GFN2 --opt tight, gas phase; 60/60 converged, connectivity and registered n_heavy kept;
new binary without flags = frozen binary bit for bit (60/60); neutral acids unchanged by every arm (30/30 each). The final model side is
recomputed on the r2SCAN-3c geometries with the frozen binary (off) and the F1.23 build (md5 57b6468b..., or a later build bitwise equal on
these 60 structures).

## (d) Criteria (fixed now; exactly as set in the task)

Primary, for V1x (x = a, b) against off on all evaluable species, residual r = pred - PA_DLPNO:
1. MAD(r_V1x) <= 0.85 x MAD(r_off);
2. sd ratio sd(PA_model,V1x)/sd(PA_DLPNO) <= 1.4, pooled within element over elements with >= 2 species (`sd_ratio` in the script);
3. Spearman rho(pred_V1x, PA_DLPNO) >= 0.5 over all evaluable species (the ranking of the PAs; average ranks for ties, own `ranks`);
4. no element with n >= 4 evaluable species worse than off by more than 10 % (MAD_Z(V1x) <= 1.10 MAD_Z(off)).
Verdict per arm: **carries** = 1-4 met; **refuted** = ratio >= 1.12; otherwise **not decidable**. Evaluable species fewer than 24 (80 % of 30):
report only, no verdict.

Fixed now (what F1.15 decided afterwards, `f115_holdout_eval.out` Decisions 1-6, and F1.17 Extra 1-6):
1. Evaluable = anion and acid both: Opt+Freq ok, 0 imaginary modes after the final optimisation (one re-optimisation along the mode, as F1.15),
   DLPNO ok, r2SCAN-3c connectivity equal to the xtb start (1.25 x covalent radii). A failing pair is excluded and listed, never replaced.
2. The F1.22 rule must fire at the registered site of every evaluable anion on the r2SCAN-3c geometry (verbosity 3); a species where it does not
   is excluded and listed (rule-scope check, not a data choice).
3. Bootstrap (ratio interval, reported): species with replacement, one index vector per draw for both arms, 2000 draws, seed 20261215,
   percentiles 2.5/97.5.
4. Within-element Spearman (pred and PA_DLPNO centred per element) reported, not counted.
5. n_heavy is re-determined on the r2SCAN-3c anion and reported; it does not enter any prediction.
6. Reported with the verdict, not counted: MAD(r_V1b)/MAD(r_V1a); MAD per element and per tag (hetero vs alkyl/ring); the n_heavy 2 and 1
   subsets of N and P; bias; the F1.22 arm (`rev_anion_hyb_protonated` alone, constants from its scorecard) as context.
7. Sentinel gate (C), part of "carries" for a build decision but measured before the hold-out on the tuning data (scorecard): the ten sentinel
   sets of F1.12 each not worse than +1.0 kcal/mol against b2; cations and neutral structures bitwise equal to off. Status at this
   registration: met by V1a (all ten sets unchanged) and V1b (worst AHB21 -0.008, BH76 -0.64); f123_bitwise: 844/844 non-anions bitwise.
8. Evaluation script imports `criteria`, `sd_ratio`, `ranks`, `spearman`, `boot_ratio` from `f123_holdout3_predict.py` (not retyped).

Known weaknesses (written before the data): (i) criterion 2 is nearly unreachable (section e); (ii) the ratio criterion sees about 10 species
with a non-trivial d; for V1a the O/S species have d = 0 and dilute the ratio towards 1; (iii) criterion 3 is driven by the element spread of
the PAs and says little about V1; (iv) DLPNO, missing ZPE and one conformer each are part of the target, as in F1.4.

## (d-B) Version B (alternative criteria, proposed Dec 15 before any reference; `test_cases/revgfnff_q2b_evb/f123_rolecst.py`, `.out`, `.json`)

Question of the coordinator: the anion PA error carries one constant common to all anions (missing E(H+), atom zero; F1.2), so element
constants absorb every element-uniform shift of the rule; is a single role constant the better yardstick? Offline on the 69 tuning anions:

| tuning set (seen), kcal/mol | role-constant LOO off -> V1a / V1b (ratio [95 %]) | element-constant LOO off -> V1a / V1b (ratio) |
|---|---|---|
| training 35 | 39.95 -> 38.63 / 38.88 (0.967 [0.88, 1.05] / 0.973) | 28.46 -> 27.01 / 28.56 (0.949 / 1.004) |
| hold-out 1, 14 | 23.57 -> 20.23 / 18.86 (0.858 / 0.800 [0.53, 1.09]) | 15.49 -> 13.25 / 13.41 (0.855 / 0.866) |
| hold-out 2, 20 | 32.93 -> 20.48 / 20.15 (0.622 [0.43, 0.86] / 0.612) | 21.52 -> 20.01 / 19.94 (0.930 / 0.927) |
| pooled 69 | 34.38 -> 28.76 / 29.16 (0.836 [0.74, 0.93] / 0.848) | 24.88 -> 22.14 / 22.38 (0.890 / 0.900) |

Element means of the role residual (pooled 69; off -> V1a / V1b): N +42.0 -> +17.2 / +19.3, O +23.5 -> +32.0 / +27.4, P -8.8 -> -6.2 / -4.0,
S -13.3 -> -4.8 / -7.7, C -26.6 -> -18.2 / -16.0; range over N, O, P, S 55.3 -> 38.2 / 35.1 (F1.22 34.0). The rule's cross-element gain is
real on the tuning data and comes mainly from N. The off N bias is large in all three subsets (+23.7, +48.6, +55.9), so it is expected to
reappear in any new N set. sd ratio within element, pooled 69: off 1.96, V1a 1.98, V1b 2.02; global (role constant) 1.86 -> 1.83 / 1.81.

Simulation as in F1.17, extended by element biases: PA_DLPNO = pred_off + lambda d - b_Z - e. The within-element noise e is drawn from the
element-specific LOO residuals of the V1 arm. b_Z = (1 - lambda) b_off + lambda b_V1 (tuning element means with their standard error), or
the random-bias null b_Z ~ N(0, 26.5). 5000 draws. P(carries) with criteria 1, 3, 4 counted; P(sd within element of V1 <= off) is reported
separately: 0.79 in paired draws of the seen hold-out anions (both compositions):

| design (cost) | criteria | V1 fully right (lambda 1) | half effect | null: off biases replicate | null: random element biases |
|---|---|---|---|---|---|
| n = 20 N+P, V1a (80 jobs, 35-49 core h) | element constants (A without the 1.4 rule) | 0.77 | 0.18 | 0.010 (refuted 0.70) | - (absorbed) |
| same | role constant (coordinator proposal) | 0.93 | 0.95 | **0.94** | 0.15 |
| n = 30 all, V1a (120 jobs, 47-62 core h) | element constants | 0.54 | 0.05 | 0.001 | - |
| same | role constant | 0.71 | 0.69 | **0.64** | 0.13 |
| n = 30 all, V1b | element constants / role constant | 0.65 / 0.77 | 0.08 / 0.74 | 0.001 / **0.66** | - / 0.12 |

Reading: the role constant **does not reject a null**. It "carries" in 64-94 % of the draws in which the rule's within-element pattern is
worthless and only the off biases seen in the tuning set recur (they are stable, see above). It rejects random element biases only at
12-15 % false "carries". A hold-out cannot test the cross-element part better than the 69 tuning anions already do. Element constants
separate well in the N+P design (0.77 against 0.010). The O/S species dilute the n = 30 design (0.54-0.65). Earlier figure in (e)
(0.31-0.46): pooled noise across elements; here the noise is element-specific. Both depend on the pool.

**Version B (proposal), counted, per arm, residual with element constants frozen on the 69 tuning anions as in (c):**
B1 MAD ratio <= 0.85; B2 sd within element (V1x) <= sd within element (off), replacing <= 1.4; B3 Spearman >= 0.5; B4 no element
(n >= 4) worse than off by more than 10 %. Primary design: V1a on the 20 N and P species (#1-4, 7-8, 11-12, 15-17, 20-28 of (b)).
V1b on all 30 is the secondary test (labelled, not needed for the V1a verdict). Verdict, refuted >= 1.12 and decisions 1-8 as in (d).
Reported, not counted: role-constant ratio and element-mean range (N, O, P, S) per arm, with bootstrap intervals.
Expected P(carries) of V1a, n = 20: about 0.77 x 0.79 = 0.6 if V1a is fully right (B2 assumed independent); 0.18 x 0.79 at half effect;
<= 0.01 without effect. The 0.8 target is not reached with B2 counted; without B2 it is 0.77. Cost: N+P only 80 jobs, 35-49 core hours
(4.4-6.1 h wall at 8 parallel jobs); all 30 species 120 jobs, 47-62 core hours.

## (e) Power (simulation, `f123_holdout3_predict.out`)

Design simulation as F1.17: PA_DLPNO_i = pred_off_i + lambda d_i - eps_i, eps from element-LOO residuals of the V1 arm over the N/O/P/S tuning
anions (primary pool, as F1.17 used the candidate model's residuals: n = 54, MAD 16.6 / 16.9); control pools: off arm (MAD 19.9), V1 arm on
the 41 saturated-site tuning anions only (MAD 16.2 / 16.7). lambda = 1: V1 fully right; lambda for an expected ratio 1.00; 5000 draws.
Criterion 2 is not simulated this way (the noise inflates the DLPNO spread); P(sd ratio <= 1.4) is estimated by drawing the hold-out-3
composition from the 34 seen hold-out anions: off 0.002, V1a 0.019, V1b 0.018 (median sd ratio 2.5).

| arm, n = 30, primary pool | expected ratio | P(c1) | P(c1, c3, c4) | P(refuted) | P(carries) incl. c2 (x 0.02) |
|---|---|---|---|---|---|
| V1a, lambda 1 | 0.887 | 0.31 | 0.31 | 0.001 | about 0.006 |
| V1a, ratio 1.00 (lambda 0.47) | 1.000 | 0.03 | 0.03 | 0.08 | < 0.001 |
| V1b, lambda 1 | 0.861 | 0.46 | 0.42 | 0.001 | about 0.008 |
| V1b, ratio 1.00 (lambda 0.45) | 1.000 | 0.04 | 0.03 | 0.10 | < 0.001 |
| V1a / V1b, lambda 0 (no effect) | 1.12 / 1.14 | 0.000 | 0.000 | 0.51 / 0.61 | 0 |

A true ratio of 0.76 is not reachable: the smallest expected ratio over lambda in [0, 3] is 0.83 (V1a) and 0.81 (V1b), at lambda 2.3-2.6
(n = 24, 27 and 30 alike, all pools). Choice: n = 30 (the maximum allowed; larger n raises P(c1) but not the expected ratio).
Against "no effect" the test is sharp (refuted in 51-61 %, false "carries" <= 0.1 %); against "V1 fully right" it is weak (31-46 % without c2).

## (f) Reading table (decision after the evaluation) and alternatives for the operator

| result | meaning | next decision |
|---|---|---|
| V1a and V1b carry | rule right at N/P; O/S neutral or better with co_fix | V1b as opt-in candidate (narrower than F1.22); default decision by the operator |
| V1a carries, V1b not | N/P part carries, O/S part (incl. co_fix, HSS-/CH3SS-) does not | V1a as opt-in candidate |
| V1b carries, V1a not | gain sits in O/S (HSS-, CH3SS-, O shift) | check the hetero tag first (2 species carry the V1a/V1b difference); no build before that |
| neither carries, neither refuted | not decidable (expected under the c2 criterion) | no build; see alternatives below |
| V1a or V1b refuted (ratio >= 1.12) | the F1.20 N gain was a property of the seen anions | stop the hybridisation line for that arm |
| fewer than 24 evaluable | - | report only |

Alternatives (not in force; the operator may replace (d) before the commit): (A) c2' = sd ratio(V1x) <= sd ratio(off) instead of <= 1.4
(the sd ratio is a model-wide property that this rule cannot bring below 1.4: tuning set 1.70 off, 1.76/1.83 V1); (B) accept the low power and
read "not decidable" as the expected outcome, then do not spend the ORCA time; (C) a smaller, sharper set: only the N n_heavy 2, hydrazide and
S-S species (where |d| > 15), with a within-element contrast test; not simulated here.

## (g) Cost (estimate, not measured)

60 structures (30 x A-/HA), each r2SCAN-3c Opt+Freq + DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO (protocol F1.4/F1.15/F1.17), 120 jobs plus
re-optimisations. Hold-out 2 used 23.2 core hours (Opt+Freq 1.2, DLPNO 22.0; one core per job, `_q0_orca` result files). Scaled by
sum(heavy^3) (x 2.03) or sum(atoms^3) (x 2.67): 47-62 core hours, 6-8 h wall at 8 parallel jobs; the largest jobs are the
cyclohexyl and di-n-propyl/diisopropyl species (7 heavy atoms, 20-21 atoms).

## (h) Faults and agent decisions in this pre-registration

- The task's literal co_fix reading (CO rule off, then sp3) gives OH-/SH- the same hybridisation as the F1.20 rule, so V1b would equal F1.22
  except at C; implemented instead: CO-rule site one step (sp -> sp2). The literal form is reproducible as elements N,P,O,S without co_fix
  (`V1b_lit` in F1.23, equal to F1.22 on 28/28 changed tuning anions).
- Agent choices not in the task: the 30 species and their order; three noise pools; the separate sd estimate; the rule-scope exclusion
  (decision 2); the reported-only F1.22 arm; the hetero tag. The power tables were run before any reference number exists.
- Version B (d-B) was written after the power analysis, at the coordinator's request, before any reference number. Agent choices in it:
  the element-bias generative model, the random-bias null (tau = sd of the off element means), the N+P restriction as primary design,
  and keeping element constants instead of the proposed role constant (the reason is the null rows of the table).
- The prediction table is on xtb geometries; d on r2SCAN-3c geometries can differ by a few kcal/mol (not estimated).

## (i) Operator decision (Dec 15, 2026, before any reference calculation)

The operator chose **version B** (section (d-B)): primary design V1a on the 20 N and P species (#1-4, 7-8, 11-12, 15-17, 20-28 of (b)), element constants, criterion B2 `sd(V1) <= sd(off)` in place of `<= 1.4`; V1b on all 30 species is not run (O and S species are not calculated). Role constant and element-mean span are reported only, not counted. The O/S species stay on the list as reserve for a later decision. No criterion of (d-B) has been changed after this entry.
