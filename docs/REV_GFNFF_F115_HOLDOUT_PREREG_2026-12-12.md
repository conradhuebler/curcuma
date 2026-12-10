# F1.15 hold-out pre-registration: substituent term n_heavy (Dec 12, 2026)

AI-generated (🤖), written before any reference job of the hold-out set; not reviewed. To be committed by the operator before the
first ORCA job. Step 1 (training analysis): [Q2A F1.15](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f115-substituent-term-and-dipoles-step-1-dec-12-2026).
Model-side script `test_cases/revgfnff_q2b_evb/f115_holdout_predict.py` (`.json`, `.out`; structures in `f115_holdout/`, not tracked);
frozen values from `f115_substituent.py` / `f115_substituent.json`. Convention as F1.4: anion PA = E(HA) - E(A-) (minus the conventional PA),
electronic, no ZPE, err = curcuma - DLPNO, kcal/mol (kJ/mol = x 4.184).

Status of step 1 (does not change here): no model met the step-1 criterion; best of 4 is S2 (LOO-MAD 24.5 = 0.86 x M0, p 0.019),
S1 has 25.7 (0.90, p 0.0088). The expected hold-out ratio is therefore above the 0.85 threshold (power below 0.5, section e).

## (a) Species (14 anions, none in `f14_species_table.json`)

Conjugate acid = proton on the site atom (as F1.4). n_heavy = non-H atoms within 1.25 x (sum of covalent radii) of the site atom
(rule fixed here; equals the topological value for all 14 start structures). Training n_heavy per element: C 0-2, N 0-2, O 0-1, P 0-2, S 0-1.

| species | site | n_heavy | in training range | reason |
|---|---|---|---|---|
| C(CN)3- | C | 3 | no (extrapolation) | three cyano, delocalised like CH2CN- |
| (CH3)2C(CN)- | C | 3 | no | alkyl + cyano at the carbanion |
| CH3C(CN)2- | C | 3 | no | two cyano |
| (CH3)2C(CHO)- | C | 3 | no | enolate, C side, like CH3COCH2- |
| C2H5NH- | N | 1 | yes | ethyl instead of methyl |
| (C2H5)2N- | N | 2 | yes | diethyl ((CH3)2N- only in training) |
| C2H5O- | O | 1 | yes | ethyl |
| (CH3)2CHO- | O | 1 | yes | isopropyl, branching in the second shell |
| CF3CH2O- | O | 1 | yes | fluorinated; inductive effect n_heavy cannot see |
| C2H5S- | S | 1 | yes | ethyl |
| (CH3)2CHS- | S | 1 | yes | isopropyl |
| H3SiS- | S | 1 | yes | silyl; S-Si pair absent from training |
| C2H5PH- | P | 1 | yes | ethyl |
| (C2H5)2P- | P | 2 | yes | diethyl ((CH3)2P- only in training) |

Limit of the design: a site with more heavy neighbours than in training exists only for carbon (O-, S- carry at most one, N- and
P- at most two heavy neighbours), so all four extrapolation species are carbanions. tert-Butyl anion (n_heavy 3) was not chosen
(gas-phase EA of t-butyl near zero or negative, not checked; CH3- is already only marginally bound). O and S hold-out species all
have n_heavy 1, so they test the element constant and the pair-free claim of the model, not the slope.

## (b) Frozen values (all 35 anions, b2; kcal/mol)

| model | definition | C | N | O | P | S | slope(s) | other |
|---|---|---|---|---|---|---|---|---|
| S0 (= M0) | err = c_Z | 922.82 | 998.78 | 988.91 | 956.93 | 959.28 | - | F 832.50, Cl 886.92, Br 870.07, I 912.47 |
| S1 (primary) | err = c_Z + s n_heavy | 893.85 | 969.82 | 964.08 | 927.96 | 936.11 | s = +28.967 | halides as S0 |
| S2 (best of 4) | err = c_Z + s_Z n_heavy | 901.58 | 941.41 | 970.71 | 937.92 | 950.93 | C 21.245, N 57.373, O 21.228, P 19.010, S 10.437 | halides as S0 |
| S5 (post hoc) | err = c_Z + s n_heavy + beta dE_pol | 904.10 | 979.42 | 969.79 | 937.87 | 942.55 | s = +25.680 | b_pol = -beta = 0.922 |

S1 is the primary hold-out model (fixed here, before any hold-out reference number): it is the only model with p < 0.0125 in step 1,
and the S2 slopes of O and S rest on one n_heavy = 0 species each (OH-, SH-). S2 is evaluated as the secondary model (best of 4, labelled).
S3/S4 (dE_pol factor 1) did not add over S1 (p 0.36/0.53) and are reported only; their values are in `f115_substituent.json`.

## (c) Procedure and prediction

1. Reference side (later, operator release): r2SCAN-3c Opt+Freq of A- and HA (protocol and settings of F1.4, `_q0_orca/gen/make_inputs_p9.py`),
   start = the xtb geometries in `f115_holdout/<species>_{A,HA}/sp/s.xyz`; DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO single points. A structure with an
   imaginary mode is re-optimised along the mode (as F1.4); a structure whose connectivity changes is excluded and listed, never replaced.
2. Model side, recomputed on the r2SCAN-3c geometries: `curcuma -sp -method revgfnff -charge q -no_bmt -threads 1 -gfnff.dump_charges true`
   with `/tmp/curcuma_frozen_f113` (md5 a8c2bedf...); PA_model and err from these energies. n_heavy and dE_pol (F1.14 model, q2 charges) are
   re-determined on the r2SCAN-3c geometries; the prediction is c_Z + s n_heavy with the frozen values of (b), nothing refitted.
3. Prediction registered now (start geometries: Open Babel --gen3d, then xtb 6.7.1 GFN2 --opt tight, gas phase; all 28 converged,
   connectivity kept). S0/S1/S2 depend only on n_heavy, so these predicted errors are final unless n_heavy changes:

| species | n_heavy | PA_model b2 (xtb geom.) | dE_pol | pred. err S0 | S1 | S2 | S5 |
|---|---|---|---|---|---|---|---|
| C(CN)3- | 3 | 694.1 | -3.17 | 922.8 | 980.8 | 965.3 | 984.1 |
| (CH3)2C(CN)- | 3 | 590.7 | +3.75 | 922.8 | 980.8 | 965.3 | 977.7 |
| CH3C(CN)2- | 3 | 650.9 | +0.08 | 922.8 | 980.8 | 965.3 | 981.1 |
| (CH3)2C(CHO)- | 3 | 621.7 | +2.97 | 922.8 | 980.8 | 965.3 | 978.4 |
| C2H5NH- | 1 | 602.3 | +10.93 | 998.8 | 998.8 | 998.8 | 995.0 |
| (C2H5)2N- | 2 | 633.2 | +8.92 | 998.8 | 1027.7 | 1056.2 | 1022.6 |
| C2H5O- | 1 | 614.0 | +5.77 | 988.9 | 993.0 | 991.9 | 990.2 |
| (CH3)2CHO- | 1 | 604.1 | +5.95 | 988.9 | 993.0 | 991.9 | 990.0 |
| CF3CH2O- | 1 | 669.9 | -0.37 | 988.9 | 993.0 | 991.9 | 995.8 |
| C2H5S- | 1 | 601.6 | +6.16 | 959.3 | 965.1 | 961.4 | 962.6 |
| (CH3)2CHS- | 1 | 594.4 | +6.09 | 959.3 | 965.1 | 961.4 | 962.6 |
| H3SiS- | 1 | 610.3 | +3.58 | 959.3 | 965.1 | 961.4 | 964.9 |
| C2H5PH- | 1 | 595.2 | +8.47 | 956.9 | 956.9 | 956.9 | 955.7 |
| (C2H5)2P- | 2 | 598.0 | +6.55 | 956.9 | 985.9 | 975.9 | 983.2 |

## (d) Criterion (fixed now)

For S1 (primary) and S2 (secondary), each on all evaluable hold-out species (n <= 14):
1. MAD(err - pred_S) <= 0.85 x MAD(err - pred_S0);
2. sign of the hold-out slope equal to training (positive): s_h = sum(x y) / sum(x x) with y = err - c_Z(S0) and x = n_heavy - mean training
   n_heavy of the element (C 1.0, N 1.0, O 0.857, P 1.0, S 0.8); bootstrap 95 % interval over species (2000) reported;
3. Spearman rho(pred_S, err) >= 0.5 over the hold-out species.
"Substituent term carries" only if S1 meets 1-3. A pass of S2 alone is reported as best of 2, not as support.
Known weakness of 3 (written before the data): pred_S varies mostly by the element constant, so rho tests the element constants as much as the
slope; the within-element rho (err and pred centred per element) is reported, not counted. Evaluation needs >= 12 evaluable species; below that,
report only, no verdict.

## (e) Precision at n = 14

Bootstrap of the step-1 LOO residuals (31 predictable training anions, 20000 draws of 14, `f115_substituent.json` key `holdout_precision`):
MAD(S0) 28.1 [16.3, 42.3], half-width +-13.0 kcal/mol (+-54 kJ/mol); MAD(S1) 25.2 +-12.0. Paired ratio S1/S0 0.91 [0.71, 1.12]; null ratio
(n_heavy permuted within element) 1.04 [0.86, 1.23]. Reading: a hold-out ratio <= 0.85 is reached by the null in 2.2 % of draws, so a pass
separates from "no information"; S1 as measured in training reaches it in 29 % of draws (S2: 44 %), so a fail does not refute an effect of the
training size. A ratio >= 1.12 lies outside the training expectation of S1 and refutes it. Between 0.85 and 1.12 the hold-out does not decide.
Limits: the bootstrap draws from the training element mix, the hold-out has 4 extrapolated carbanions; LOO residuals approximate errors of the
frozen fit; DLPNO and missing ZPE are part of the target, as in F1.4.
