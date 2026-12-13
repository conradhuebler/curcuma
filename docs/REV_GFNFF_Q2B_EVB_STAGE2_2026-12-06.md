# RWP-Q Q2b stage 2: EVB mixing of the VB diabats (`rev_vb_evb`, Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-tested, human review and production testing pending. Opt-in switch, default off (bitwise
unchanged). Builds on [REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md](REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md) (diabats, stage 1b)
and the offline test of [REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md](REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md) ("second run").
Energies kcal/mol; I = intrinsic error (err_fwd + err_rev)/2 vs DLPNO-CCSD(T); MAD (n).

**Preset note (Dec 13, 2026, Q27/Q28).** The built-in h table belongs to the b2 of Dec 6 - Dec 12, 2026 (= today's
`-method revgfnff -gfnff.rev_well_tail_match_skip_h false`); every number in this document holds only with that flag. Under the
new b2 (skip_h from the preset, Q23) the table no longer reproduces the symmetric barriers (+8.3 to +24.5, n = 7) and the I MAD
of the 14 asymmetric TS rises 9.53 -> 14.43 (n = 14; [Q27](REV_GFNFF_Q27_DIABAT_GAP_NEW_B2_2026-12-13.md)). With the flag the
numbers reproduce bitwise (690 single points, Q28 2a). A refit of the element table on the new-b2 diabats overfits (LOO 14.44
vs in-sample 8.27, n = 14; [Q28](REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md)); the table stays as is. `cli_gfnff_22` carries the flag.

## Mechanism

- `-gfnff.rev_vb_evb true`: E = m - sqrt(d^2 + H12^2), m = (E_A + E_B)/2, d = (E_A - E_B)/2 (lower eigenvalue of the
  2x2 EVB matrix, Warshel and Weiss 1980). E_A, E_B = the stage-1b diabats (`rev_vb_diabat` A/B with R0 + R2 + R3 forced
  in the diabat instances); every other switch is passed on unchanged, so CSR T3 needs `-gfnff.rev_charge_state_ref true`
  (built-in table = T3).
- H12 = sqrt(h_Nu h_X) g, g = exp(-beta (s_Nu + s_X - s0_Nu - s0_X)), s_Y = r(C, Y) / (Rcov_C + Rcov_Y) (Pyykkö radii,
  `Elements::CovalentRadius`, same as `q0_holdout.RCOV`). s0_Z = s of the attaching atom at the symmetric TS Z-CH3-Z
  (r2SCAN-3c geometry), so g = 1 at every symmetric crossing point. A global s0 with h_Z rescaled by g(TS) is the same
  model (H12 at an asymmetric pair differs only by exp(-beta(sigma - (sigma_a + sigma_b)/2)) in both forms).
- Parameters, fixed before any code measurement (`test_cases/revgfnff_q2b_evb/q2b_evb_stage2_params.py`, untracked):
  h_Z reproduces the forward barrier of Z-CH3-Z on the stage-1b diabats (DLPNO; I from wB97X-3c): F 94.55, Cl 45.30,
  Br 64.09, I 71.20, O 56.10, S 38.54, C (of CN) 49.15. beta = 0.539: least squares on the SHAPE of the 4 symmetric
  stretch scans (r2SCAN-3c, 25 frames each, one free constant per scan, 100 frames); no TS or complex energy enters.
  Element entries only (design rule); override `-gfnff.rev_vb_evb_table 'Z:h_Eh,s0;...'`, `-gfnff.rev_vb_evb_beta`; an
  attaching element without entry is an error.
- Gradient (Hellmann-Feynman): dE/dx = c_A^2 dE_A/dx + c_B^2 dE_B/dx + 2 c_A c_B dH12/dx, c_A^2 = (1 - d/R)/2,
  2 c_A c_B = -H12/R, R = sqrt(d^2 + H12^2); dH12/dx = -beta H12 dsigma/dx over the two pairs (C, Nu), (C, X).
- Architecture: the master owns two complete GFNFF instances (A, B), built at the first `Calculation()` after
  `InitialiseMolecule()`, as the frag-ensemble variants are. Each keeps its own topology, EEQ and caches; the master's
  perceived topology is set up but not evaluated. Why: a diabat is a full GFN-FF topology (bond list, hybridisation,
  Phase-1 charges), which the existing per-instance diabat code already builds correctly (diabats inside the EVB =
  standalone `rev_vb_diabat` runs: 169/169 within the 8-decimal rounding of the stored stage-1b values; at full
  precision 2-5e-11 Eh apart on the 2 ctest structures, not bitwise, cause not traced); sharing one workspace
  would need two parameter sets per instance. Cost: two GFN-FF evaluations per step. Charges returned = c_A^2 q_A +
  c_B^2 q_B; energy components = those of the dominant diabat (the coupling is in none).
- Atoms: `rev_vb_atoms` / the automatic rule of stage 1 (`resolveVBAtoms`, unchanged). Refused with `rev_vb_diabat`,
  `topology_mode react`, `charge_groups`, a periodic cell. GPU: counted CPU fallback (`vbDiabatActive()`), plugin ABI 39 -> 40.
- Code: `vbEvbBuild`, `vbEvbCalculation` (gfnff_frag_charge.cpp), parsing in the GFNFF constructor, hooks in
  `InitialiseMolecule` and `Calculation` (gfnff_method.cpp). Log line at verbosity 2: `rev_vb_evb: E_A ... E_B ... H12 ...`.

## Checks

- Switch off bitwise, binary before/after (md5 of `-dump_gradient`): Cl-CH3-Cl TS revgfnff and gfnff, caffeine, F- ...
  CH3Cl complex with `topology_mode react`, `rev_vb_evb false` = absent; 20 fs react MD of that complex: `md.csv`,
  `final.json`, trajectory without the version string identical. 6/6.
- FD gate, full surface (`-dump_gradient` vs central differences of the dumped energy, h 1e-4 A, n = 18 components each):
  symmetric TS Cl_Cl 8.6e-9, asymmetric TS F_Cl 1.1e-8, Cl- ... CH3Cl complex with the far Cl moved to 6.0 A (g 0.37,
  c_B^2 0.97) 6.8e-9 and to 11.0 A (g 0.079, c_B^2 0.998) 6.8e-9 Eh/A.
- ctest `cli_gfnff_22_rev_vb_evb` (new, 13 checks): off bitwise, diabats inside = standalone (1e-9), E <= min(E_A, E_B),
  closed form, TS symmetry (c_A^2 = 0.5000), refusals, missing element (P), FD at TS 9.0e-9 and complex 9.0e-9 Eh/A.
- `cli_gfnff_*` + `gfnff_param_fallbacks` 30/30 (one skipped: GPU); `check_gfnff_fallbacks.py` 355 literals OK;
  `structinv` 205/206, the failure (`formic_acid_water_proton_transfer_ts_gfnff` rotate 3.66e-8) is the known one;
  `check_docs.py` only the 2 known errors.

## Results (`q2b_evb_stage2_measure.py`, untracked; 169 structures, 0 failed; outputs `stage2_measure.out`, `stage2_fd.out`)

| quantity | value | criterion |
|---|---|---|
| I MAD, 14 asymmetric DLPNO TS | **9.53** (lower diabat 32.1, b2 30.4); max 24.7 (OH_CN); mean -4.1 | <= 15: met |
| same with beta 0 (g = 1, the offline model) | 11.48 = offline 11.5 | reproduced |
| 6 symmetric DLPNO TS + I_I (wB97X-3c): barrier - reference | <= 5e-5 (rounding of the stored energies) | by construction |
| I-containing asymmetric TS vs wB97X-3c (h_I from wB97X-3c) | 9.4 (b2 26.5), n = 5 | information |
| complex binding MAD (DLPNO, n = 33) | **11.86** (physical diabat 6.40; mean signed -11.6) | <= 6.0: **not met** |
| symmetric scans, max neighbour step | F 2.9, Cl 2.6, Br 2.4, I 2.6 (r2SCAN 4.0/4.7/3.1/2.6) | <= 5: met |
| scan shape vs r2SCAN (rms, constant removed) | F 9.6, Cl 5.6, Br 3.6, I 5.4; minimum at frame 4/9/24/24 vs 10/15/12/12 | **wrong shape** |

- g at the 14 TS: 0.79-1.01; the gain over g = 1 (11.5 -> 9.5) comes from the four early F/OH TS (g 0.86-0.88).
- Complexes: H12 median 48.9 (29.3-86.3) kcal/mol, the EVB lies a median 16.8 (max 38.9) below the physical diabat; the
  dominant state is the physical one in 43/43. sigma - sigma0 at the complexes is only 0.04-1.08 (TS: up to 0.5), so
  sigma does not separate a complex from an early TS, and beta = 0.54 decays slowly. Diagnostic only (in-sample, not a
  parameter choice): beta 3 would give complexes 5.2 and TS 6.9, but scan shape rms 46; a plateau form g = exp(-beta
  max(0, Delta)^2) fitted to the scans (beta 3.58) gives complexes 10.6, TS 8.7. No tried g meets complexes and scans.
- Scans: smooth, but E_A along the symmetric stretch falls monotonically to the stretched end (the fading forced bond
  plus the far anion), and the slowly varying H12 does not turn that into the r2SCAN minimum; for Br and I the EVB
  minimum is the most stretched frame. This is the diabat diagonal, as in stage 1b, not the coupling.
- Asymptotics (Nu group moved along C -> Nu from a reactant complex): EVB - physical diabat F_Cl -32.1 (complex),
  -3.8 at +3 A, -0.87 at +5 A, -0.088 at +8 A (s_Nu + s_X 8.7), -0.004 at +12 A; CN_Cl -0.16 at +8 A (8.4), -0.009 at
  +12 A. Below 0.1 kcal/mol only from s_Nu + s_X of about 8.5-9, i.e. a nucleophile 9-10 A from the carbon.

## Leave-one-element-out (code: `-gfnff.rev_vb_evb_table` with h_Z := mean of the other six h)

| Z left out | h used (own) | n TS with Z | I MAD |
|---|---|---|---|
| Br | 59.1 (64.1) | 4 | 8.8 |
| C (CN) | 61.6 (49.1) | 5 | 11.0 |
| Cl | 62.3 (45.3) | 5 | 17.5 |
| F | 54.1 (94.6) | 5 | 13.9 |
| O (OH) | 60.5 (56.1) | 5 | 12.5 |
| S (SH) | 63.4 (38.5) | 4 | 14.4 |
| I | 58.0 (71.2) | 0 DLPNO TS | - |

Pooled 28 predictions: I MAD 13.1. This is the expected precision for an element without its own symmetric
calibration; s0_Z (a geometry) was kept, so a truly new element also needs its symmetric TS geometry.

## Limits

Gas-phase anionic SN2 at a methyl carbon only; single points on r2SCAN-3c geometries; 14 DLPNO TS, 33 complexes, 4
scans; h_Z from n = 1 symmetric TS per element (in-sample for every element of the test TS); h_I from wB97X-3c; the
diabat switches R0/R2/R3 are forced inside the EVB (the h_Z belong to that diagonal); no MD, no optimisation, GPU never
run (fallback only); energy components are those of one diabat.

## Counter-questions

- Is the TS gain real out of sample? The 14 TS are new combinations, not new elements; LOEO gives 13.1 (n = 28): worse
  than in-sample 9.5, still below b2 30.4. Refuted by new nucleophiles (DLPNO runs pending in `_q0_orca`) with I MAD > 15.
- Is H12 a coupling or a diagonal repair? 38-95 kcal/mol at the TS and 29-86 at the complexes: it lowers every geometry
  where both partners are near, which costs 5.5 kcal/mol of complex binding. The measurement that separates them: the
  complexes with H12 -> 0 would need diabats whose minimum along the symmetric stretch is at the TS; the scans show
  the opposite (monotone E_A).
- Would a larger beta fix the complexes? In sample yes (beta 3: 5.2), but the scans, the only allowed training, then
  fail by an rms of 46 kcal/mol; the conflict sits in the coordinate sigma and in the diabat shape.

## Recommendation

Keep `rev_vb_evb` opt-in, not a default candidate: criterion 3 (complexes <= 6.0) fails at 11.9 and the scan shape is
wrong, although the TS criterion holds (9.5, LOEO 13.1). Next lever is the diagonal (a symmetric-stretch minimum in
E_A, e.g. R3 fading only beyond the TS distance), then a coordinate for g that distinguishes complex from TS. Sketch for
the react mode: an EVB instance is one topology corner pair; the react scan would open it when a methyl carbon sees a
second nucleophile within the join radius (forming bond + breaking bond of the same carbon) and close it when c_A^2 or
c_B^2 > 1 - 1e-6, handing the bond set of the dominant diabat back to the react slot (that hand-over is a measured jump,
as FRAGENS plan changes are).

## Out-of-sample check with the P6 DLPNO data (Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-run (`test_cases/revgfnff_q2b_evb/q2b_evb_p6.py`, untracked, output `p6.out`; binary `release_m/curcuma`, no src change). Data: `_q0_orca/Q0_P6.md`. Tests, criteria and the
parameter rules were fixed before the run; built-in table and beta unchanged. I = (err_fwd + err_rev)/2 vs DLPNO, fwd = Nu- + CH3-X from separated species.
Limits: n = 4 (iodine), n = 1 (NH2/F); single points on r2SCAN-3c geometries, gas phase; the TS search failed for NH2/Cl, PH2/Cl, PH2/Br
(gaps, no data); iodine DLPNO uses the PP basis, not validated; the DLPNO NH2/NH2 TS is the second start (rotated NH2, n_imag 1).
Hin/Rueck checked against the jobs: tag a_b = a- + CH3b forward (I/OH 48.1 = I- + CH3OH; OH- + CH3I -15.1); the b2 species energies equal `rows.json` bitwise (n = 15).

**T-I (built-in table, h_I from wB97X-3c, n = 4): criterion I MAD <= 15 met, 10.8** (lower diabat 32.3, b2 25.1; mean signed -6.1).

| TS | DLPNO fwd / rev | EVB fwd / rev | I EVB | I lower diabat | I b2 |
|---|---|---|---|---|---|
| Cl/I | -4.3 / 6.8 | -3.4 / -4.2 | -5.0 | 28.7 | -11.7 |
| F/I | -15.2 / 28.4 | -36.7 / 0.8 | -24.5 | 14.7 | 10.8 |
| I/OH | 48.1 / -15.1 | 52.6 / -28.1 | -4.3 | 28.2 | 25.4 |
| I/CN | 38.1 / -6.7 | 87.8 / -37.7 | 9.4 | 57.5 | 52.7 |

- I/I: DLPNO 0.78, EVB 0.59 (= its wB97X-3c input, so by construction), lower diabat 71.8, b2 32.5.
- Counter-question "is 10.8 a TS result?": per direction the EVB error is larger, MAD fwd 19.2, rev 20.7 (n = 4 each). I cancels the error of the
  separated species (err fwd - err rev: Cl/I +11.9, F/I +6.1, I/OH +17.6, I/CN +80.8). Same quantity for the 14 earlier TS: median |.| 33.3, max 92.7
  (CN pairs 50-93, n = 5). The I metric is blind to it; the 80 for I/CN decides that I/CN looks good (9.4) while fwd is +49.7.
  F/I (-24.5) is the one TS above the 15 limit; the mean passes because the other three are 4-9.
- Not refuted by the criterion, but n = 4 is a statement about four TS, not about iodine.

**T-N/P (a): h from the symmetric TS, same method as the other elements** (h = sqrt((m - E_target)^2 - d^2), E_target = DLPNO barrier on the b2 separated species):

| TS | DLPNO | b2 | diabat E_A / E_B | E_A - E_B | h (kcal/mol) | real solution | s0 |
|---|---|---|---|---|---|---|---|
| NH2/NH2 | 28.78 | +50.77 | 36.49 / 36.46 | 0.03 | **7.69** | yes (m - E_target 7.69 > abs(d) 0.01) | 1.4545 |
| PH2/PH2 | 25.04 | -32.58 | 40.59 / 40.59 | 0.00 | **15.54** | yes | 1.3859 |

Code check with the derived table: EVB barrier 28.784 / 25.044 = DLPNO (g = 1.0000). Existing h: F 94.6, Cl 45.3, Br 64.1, I 71.2, O 56.1, S 38.5, C 49.1 (mean 59.8):
h_N and h_P are 4-12 times smaller, below every existing element. The diabats alone are 7.7 / 15.5 kcal/mol above the DLPNO barrier (b2 alone: +22.0 / -57.6),
so the coupling needed is small; for N and P the diabat diagonal is close to the reference, for the first row F/O/C it is not, i.e. h is not a transferable
property of the element in this model. Symmetric points are single points: form along the stretch not measured (no N/P scans).

- Prerequisite found: the built-in R2 table (`rev_vb_contact_rep_table`) has no N and P, `rev_vb_evb` errors out for NH2/PH2. Entries by the stage-1b rule
  (own C-Z well of b2 in CH3-Z, C-Z distance; no reference energy; the rule reproduces the built-in F, Cl, O to 5 digits): N 0.14698 Eh, 1.4700 A; P 0.09437 Eh, 1.8734 A, passed as table
  override (the built-in R2 table needs these two entries for N and P before the switch works for them).

**NH2/F (n = 1; DLPNO fwd -2.8, rev 34.9):**

| variant | EVB fwd / rev | err fwd / rev | I |
|---|---|---|---|
| (a) h_N = 7.69 from NH2/NH2, s0 from that TS | -1.5 / 63.8 | +1.4 / +28.8 | **+15.1** |
| (b) h_N = 59.8 (mean of the seven, unseen element), same s0 | -48.4 / 16.9 | -45.5 / -18.0 | **-31.8** |
| lower diabat | 20.1 / 85.3 | +22.9 / +50.4 | +36.6 |
| b2 | 11.0 / 76.2 | +13.8 / +41.3 | +27.6 |

- (a) hits the forward barrier (+1.4) and misses the reverse by 28.8: the b2 separated species carry a reaction-energy error of -27.5 kcal/mol (EVB = b2 species), I = 15.1 is mainly that, not the TS.
- (b) shows the sensitivity: h_N 7.7 vs 59.8 moves the TS by 47 kcal/mol; the "average element" is not usable for N (I -31.8, worse in magnitude than b2 27.6).
- Descriptive only (n = 1); (a) uses the h of the same element from the NH2/NH2 TS, so this is a prediction for a new combination, not a new element.

## Recommendation addendum

TS criterion on iodine is met (10.8, n = 4), but with 20 kcal/mol per-direction errors hidden by the reaction-energy error of the separated species; N and P need h 4-12 times smaller than every other element, and the average-h
prediction for N misses by 32 (n = 1). Refutation measurement for "h is an element property": a second N or P TS with DLPNO (NH2/Cl, PH2/Cl, PH2/Br TS searches failed).

## Stage 2b: diagonal and coupling coordinate (Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-tested, human review pending. Every change is an opt-in switch (default off = bitwise);
plugin ABI 40 -> 41. Script `test_cases/revgfnff_q2b_evb/q2b_evb_2b.py` (untracked; header holds the pre-registered rules,
cache `rows_2b.json`), FD `q2b_evb_2b_fd.py` (`fd_2b.out`). Training data: the 4 symmetric stretch scans (all shape
parameters) and the 9 symmetric DLPNO TS (h_Z; I_I and NH2/PH2 from the P6 data, I_I with the iodine ECP set). Test data:
14 asymmetric DLPNO TS + 4 iodine TS (K3, n = 18), 33 complexes (K1). Selection rule: minimum scan-shape rms (100 frames).
I = (err_fwd + err_rev)/2, fwd = Nu- + CH3-X from separated b2 species (CSR T3).

### Changes

- **Table gap (task 0)**: built-in R2 entries N 0.14698 Eh / 1.4700 A, P 0.09437 Eh / 1.8734 A (stage-1b rule; the rule
  reproduces the built-in F, Cl, O, Br, I, S to the printed digits; C of CN- cannot be read by the script, kept). Built-in
  EVB entries N (h 7.69 kcal/mol, s0 1.4545) and P (15.54, 1.3859) from the P6 symmetric TS. Before, N and P were errors.
- **R5 `rev_vb_bond_fade`** (+ `_center`, `_width`): the forced bond gets its own term-weight switch b = 1/2 (1 + erf(k (s -
  c)/c)), s = r/(Rcov_C + Rcov_Z) (Pyykko), through `RevSettings::vb_pair_*` in `FFWorkspace::revWeight`, so the well and
  every angle/torsion term through that bond fade together. Element dependence only through the radii.
- **R6 `rev_vb_cn_exclude`**: every pair between the ion fragment of the diabat (charged, non-bonded partner) and the rest
  leaves the per-step CN (value and dCN/dx; `vbExcludeCNPairValue/Derivative`). No parameter. The topology-build Phase-2
  charges are not reused with R6 (they were solved with the full CN; reusing them broke Hellmann-Feynman, FD error 5e-4
  Eh/A before the fix).
- **`rev_vb_evb_coupling onesided`** (+ `rev_vb_evb_onesided_beta` 1.76): g = exp(-b max(0, x)^2), x = s_Nu + s_X - s0_Nu - s0_X
  ('exp' = stage 2, default). With R6 the EVB master takes a second built-in h table (same rule on the R6 diabats).

### Findings on the diagonal (task 1)

- **R3 is not the cause; the fader idea is refuted on the scans.** w of the forced bond is 0.991-1.000 over all scan frames
  (CURCUMA_WELLDUMP); the stage-1b variants with and without R3 differ by <= 0.4 kcal/mol on the scans. R5 grid (c 1.35-1.8,
  k -4 to -15, 40 points, both g forms): no point puts the EVB or E_A minimum within +-2 frames for all four scans (I 8-12
  frames late at every point); the points closest to K2 (c 1.35-1.5) raise h (F 95 -> 95-122) and worsen every test quantity (K1 14.0-21.0, K3 I
  11.4-13.3). By the selection rule the best R5 point (c 1.8, k -15) is inactive in the scan range (rms 5.0495 vs 5.0530).
- **Cause of the falling diagonal (decomposition, diabat A, Cl/F/I scans):** moving only Nu out from the TS distance by 0.3 A
  lowers E_A by 43 (F), 13 (Cl), 22 (I); stretching only C-X raises it by 10, 6, 1. Of the Nu part: R2 decay 13/8/6 and
  Coulomb 14/1/13, the latter mostly the EEQ term -q cnf sqrt(CN) of the ion, whose CN counts the methyl C (cnf F 0.064, Br
  0.050, I 0.069, Cl 0.014: the scan that was least wrong is the one with the small cnf).
- **h is mostly diagonal artefact:** h_Z vs R2(TS) + ion-CN term at the symmetric TS: Pearson r 0.89 (n = 9); h minus both is
  25.8-28.8 kcal/mol for Cl, Br, I, O, S, C (n = 6), 41.5 for F, -10.7 for N, 7.1 for P.
- R6 removes the CN part: h F 94.6 -> 69.6, Cl 45.3 -> 41.8, Br 64.1 -> 43.7, I 71.0 -> 40.1, O 56.1 -> 50.7, S 38.5 -> 38.8,
  C 49.1 -> 54.4, N 7.7 -> 6.0, P 15.5 -> 17.7; physical-diabat complex binding MAD 6.40 -> 5.45 (n = 33). With R6 alone E_A
  still has its minimum at the last frame of all four scans; R6 + R5 grid (same 40 points): no point meets +-2 on all four
  (n = 162 grid lines in both grids); at c 1.35-1.4 iodine reaches it, but F and Cl then sit 5-7 frames too early.

### Results (selected model = R6 + onesided, b 1.76; R5 off; offline closed form = code within 1.1e-7 Eh, n = 172,
rounding of the s0 table)

| quantity | stage 2 (exp) | onesided, no R6 (b 3.58) | **R6 + onesided** | criterion |
|---|---|---|---|---|
| scan-shape rms, all 100 frames | 6.41 | 5.05 | **4.03** | selection |
| K2 EVB argmin F/Cl/Br/I (r2SCAN 10/15/12/12) | 4/9/24/24 | 6/16/15/18 | **5/19/14/17** | +-2: **not met** (F, Cl, I) |
| K2 max step / shape rms per scan | <= 2.9 / 9.6, 5.6, 3.6, 5.4 | <= 3.6 / 3.8, 2.0, 5.6, 7.2 | **<= 3.6 / 6.0, 2.3, 3.2, 3.7** | <= 5 / <= 10: met |
| K1 complex binding MAD (n = 33) | 11.85 | 10.55 | **10.49** (mean -10.2) | <= 6.0: **not met** |
| K3 I MAD / fwd MAD / rev MAD (n = 18) | 9.80 / 25.8 / 18.5 | 8.65 / 24.9 / 17.7 | **7.70 / 23.1 / 18.0** | I <= 15 met, fwd <= 20 **not met** |
| K4 LOEO pooled I / fwd (n = 47 incl. sym. TS) | 12.9 / 24.9 | 12.6 / 24.5 | **8.5 / 21.4** | I met, fwd **not met** |
| K4 asymmetric TS only (n = 38) | 10.7 / 25.5 | 10.3 / 25.0 | **7.1 / 23.0** | information |

- LOEO per element (R6 + onesided, I MAD, n): F 10.5 (8), Cl 6.2 (7), Br 4.7 (5), I 3.7 (5), O 7.0 (7), S 4.6 (5), C 9.3 (7),
  **N 33.9 (2), P 25.5 (1)**: N and P still need h 6-18 against 39-70 for the others; the mean of the others misses them.
- Forward-error floor: the b2 separated species carry reaction-energy errors (err_fwd - err_rev, any TS energy) of median
  |26.5| kcal/mol (CN pairs 50-93, n = 18); even I = 0 for every TS gives fwd MAD 18.8. K3/K4-fwd <= 20 needs nearly perfect
  TS energies; the EVB cannot change the species energies.
- NH2/F (n = 1): I +4.8 (stage 2 +15.1); fwd -9.0, rev +18.5.

### Why K1 is not reachable with g(s_Nu, s_X) (task 2)

The early F/OH TS (F_Br, F_Cl, F_I, OH_Br, OH_Cl, I_OH, I_CN, OH_CN) lie within 0.1 (in s - s0 of both pairs) of a complex
geometry: 9 of 18 TS within 0.1, OH_CN at 0.00; their CH3 umbrella (0.31-0.39 A) is that of the complexes (0.29-0.43 A).
Any coupling factor of these coordinates gives the same H12 at those TS and complexes; with h 39-70 the complexes are
over-bound (mean -10.2). The premise of the task (complex = ion at 3-4 A, TS = both C-X at 1.2-1.4 r_eq) does not hold for
the F/OH TS of this set. An asymmetry term (s_Nu - s_X) has no training data: the scans are symmetric.

### Checks (K5)

- Switches off bitwise, binary before (stage 2, md5 10234e0b) / after: Cl-CH3-Cl TS revgfnff and gfnff, caffeine, F- ...
  CH3Cl react mode, EVB 'exp' at TS and complex, diabat A + R2 + R3: 7/7 `-dump_gradient` md5 identical; 20 fs react MD:
  `md.csv`, trajectory, `final.json` identical.
- FD full surface (h 1e-4 A, n = 18 each), R6 + onesided: F_Cl TS 1.1e-8, complex at g 0.98 7.2e-9, at g 0.0026 6.8e-9,
  Cl_Cl stretched to x = +0.002 1.4e-8, Cl_Cl r2SCAN TS (x = 0, the seam) 1.9e-6: error proportional to h (onesided, b 3.58:
  4.1e-6 / 1.1e-6 / 3.0e-7 at h 1e-4 / 3e-5 / 1e-5), the curvature jump of g, not a gradient error. R6 diabats A and B at
  I_I, F_Cl, OH_CN TS: 1.0e-8 to 3.1e-8. R5 (c 1.5, k -15): same values as without it.
- ctest `cli_gfnff_22_rev_vb_evb` extended to 26 checks (2b: off == absent, onesided g closed form, R6 table, FD R6 and R5);
  `cli_gfnff_*` + `gfnff_param_fallbacks` 30/30 (GPU test skipped); `check_gfnff_fallbacks.py` 362 literals OK; `structinv`
  205/206 (known `formic_acid_water_proton_transfer_ts_gfnff` rotate 3.66e-8).

### Limits

Gas phase, methyl SN2, single points on r2SCAN-3c geometries; h from n = 1 symmetric TS per element; R6 was added after the
first test evaluation of R5 (the selection rule was kept, but the candidate set grew after seeing test numbers; R6 has no
parameter and its motivation came from the scans and symmetric TS only); s0_Z needs the symmetric TS geometry of each
element; the onesided g has a curvature jump at every symmetric TS (Hessians and TS searches there are ill-defined); no MD,
no optimisation; GPU never run (counted CPU fallback); R6 not available with the fused CN build (error).

### Counter-questions

- Is h a coupling? Mostly not: r 0.89 with two diagonal terms (n = 9); after R6 the 7 original elements span 39-70 (was 39-95).
  Refuted by a diagonal free of artefacts that still needs h > 30: the remaining ~27 for Cl/Br/I/O/S/C may be such a residue
  (or the R2 wall); not separable here.
- Is the LOEO gain (12.9 -> 8.5) real? It comes from the narrower h spread, with no parameter fitted to TS; N/P (n = 3) still
  fail. Refuted by new elements or TS with DLPNO giving I MAD > 15.
- Does the fwd criterion test the EVB? Only partly: its floor at I = 0 is 18.8 from the separated species.

### Recommendation

Stop the EVB line for K1 and K2 on these coordinates: K1 is structurally unreachable with any g(s_Nu, s_X) (early TS =
complex geometries) and K2 failed for every tested diagonal (no grid point with all four scans within +-2 frames). Keep R6 as
the one physically motivated diagonal repair (no parameter; h spread 39-95 -> 39-70; LOEO I 12.9 -> 8.5, n = 47; physical
complexes 6.40 -> 5.45). Next decision for the operator: either a diagonal whose minimum lies on the symmetric stretch
(needs a term beyond R2/CN, e.g. a three-centre/four-electron repulsion of Nu against the C-X bond pair) or accepting EVB
only as a TS-energy correction without complexes. K3/K4 forward errors need the separated-species energies, not the EVB.

## Stage 2c: a diagonal term for the symmetric-stretch minimum (Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-run, human review pending. Line chosen by the operator (the orchestrator had recommended the
separated-species energies). **No source change remains**: the selected candidate is an existing PARAM value; the one new
switch that was built (C1) failed on the training scans and was reverted (patch kept untracked:
`test_cases/revgfnff_q2b_evb/stage2c_c1_rep_membership.patch`); release_m binary after the revert = before (md5 4f685d2d).
Script `test_cases/revgfnff_q2b_evb/q2b_evb_2c.py` (untracked; cache `rows_2c.json`, test output `stage2c_test.out`, FD
`stage2c_fd.out`). Base = the selected stage-2b model (R0 + R2 + R3 + R6, coupling 'onesided', beta refit on the scans).

### Diagnosis (training data only: the 4 symmetric r2SCAN-3c scans, 25 frames each)

- Shape needed vs shape present (base, diabat A, kcal/mol): E_A from frame 0 to the r2SCAN minimum F -3.5, Cl -20.3, Br -23.6,
  I -19.4 (r2SCAN -18.8, -28.9, -16.6, -13.9); from that minimum to frame 24 F -13.8, Cl -4.0, Br -2.5, I -5.8 (r2SCAN +15.1,
  +5.5, +7.1, +6.2). With the onesided g (flat inside s0) the EVB minimum sits where E_A has zero slope: E_A needs an outer
  rise for all four, a steeper inner wall for F and Cl, a softer one for Br and I.
- Term decomposition of E_A along the F/Cl/I scans (R0+R2+R3+R6, frame 0 to 24): R2 -43/-26/-22, bond +38/+22/+19,
  OverCoord -8.5/-19/-20 (flat beyond the TS), Angle -7/-8/-2, and the **non-bonded repulsion rises** to +22.7 (F, frame 13),
  +9.3 (Cl, 14), +7.2 (I, 15) before it decays: the rev repulsion blend (`revBlendNB`, 0.5 at 1.3x the covalent sum) gives the
  forced-off pair C...Nu the weaker bonded parameters at short distance. This hump makes the local E_A minimum of F at frame 5.

### Candidate list (fixed before any test evaluation; the order of events is stated)

| id | term | parameters |
|---|---|---|
| C1 | `rev_vb_rep_membership`: the repulsion of the forced-off pair (C, charged partner) always non-bonded, of the forced bond always bonded (the diabat's bond membership extends to the repulsion parameter set; Pauli wall of a pair that is never bonded) | none |
| C2 | C1 with the R2 Born-Mayer wall removed (D_Z = 0; the model's own non-bonded wall replaces the added one) | none |
| C3 | R2 decay length rho as the one global parameter, fitted on the scan shape (grid 0.10-0.60 A), without C1 | rho (global) |

Order: C1 was formulated from the decomposition, implemented as an opt-in switch and run on the training scans; C2 was added
after C1's scan result (the C1 wall is ~100 kcal/mol, see below), C3 after C2's; the list was then closed and only then the test
data were evaluated, once per candidate. Every candidate's coupling beta is refit on the scans (stage-2b procedure), so each
model has two scan-fitted globals (beta, and rho for C3). A term with element-dependent curvature (needed by the opposite
signs above) was not found among parameter-free terms; none was added.

### Training (scan shape, 100 frames; h from the 9 symmetric TS, kcal/mol)

| model | beta | shape rms | per scan F/Cl/Br/I | EVB argmin - r2SCAN F/Cl/Br/I | max step | h F, Cl, Br, I, O, S, C, N, P |
|---|---|---|---|---|---|---|
| base (2b) | 1.76 | 4.03 | 6.0/2.3/3.2/3.7 | -5/+4/+2/+5 | 3.6 | 69.6, 41.8, 43.7, 40.1, 50.7, 38.8, 54.4, 6.0, 17.7 |
| C1 | 12.0 (grid edge) | 18.05 | 24.1/15.1/16.0/15.5 | +2/+1/+2/+3 | 15.1 | 93.7, 46.9, 54.9, 51.6, 54.8, 42.1, 56.3, 6.4, 17.9 |
| C2 | 12.0 (grid edge) | 11.82 | 16.5/8.8/10.1/10.4 | +2/+1/+2/+3 | 11.4 | 68.7, 36.1, 41.4, 40.6, 36.3, 31.3, 37.5, 0.0, 10.2 |
| **C3, rho 0.30 (selected)** | 1.66 | **3.97** | 6.1/2.4/2.9/3.4 | -5/+4/+1/+5 | 3.8 | 65.1, 39.5, 40.9, 37.8, 46.8, 36.3, 49.8, 2.6, 15.7 |

- C3 grid (shape rms): rho 0.10 7.00, 0.15 5.28, 0.20 4.34, 0.25 4.01, **0.30 3.97**, 0.345 4.03, 0.40 4.14, 0.50 4.33, 0.60 4.50:
  flat around the stage-1b value; a smaller rho moves the F/Cl minimum further inward (rho 0.10: -6/-7/-2/-3), i.e. rho shifts
  all four the same way and cannot meet +-2 on F and I together.
- C1: the pure non-bonded C...F repulsion falls by 81 kcal/mol from frame 0 to the TS and by 122 to frame 24 (C...Cl, I
  similar in kind): the GFN-FF non-bonded repulsion at 1.6-2.2 A is the wall the rev blend was built to avoid. With it the
  scans need beta at the grid edge (12) and are 3-4 times too steep.
- Repair target for h (all nine <= 30): **not met** by any candidate (C3 F 65.1, N 2.6; C2 N 0.0).

### Test (evaluated once per candidate; n as in stage 2b)

| quantity | base (2b) | C1 | C2 | **C3** | criterion |
|---|---|---|---|---|---|
| K2 argmin within +-2 on all 4 scans | no (F, Cl, I) | no (shape) | no (shape) | **no (F -5, Cl +4, I +5)** | not met |
| K2 max step / shape rms per scan | 3.6 / <= 6.0 | 15.1 / <= 24.1 | 11.4 / <= 16.5 | **3.8 / <= 6.1** | <= 5 / <= 10 |
| K1 complex binding MAD (n = 33) | 10.49 | 3.84 | 3.31 | **9.69** (mean -9.4; physical diabat 4.85) | <= 6.0 |
| K3 I / fwd / rev MAD (n = 18) | 7.70 / 23.1 / 18.0 | 9.77 / 24.0 / 17.4 | 8.51 / 23.0 / 17.5 | **7.47 / 22.9 / 17.9** | I <= 15, fwd <= 20 |
| K4 LOEO pooled I / fwd (n = 47) | 8.51 / 21.4 | 14.45 / 24.6 | 11.87 / 22.7 | **8.11 / 21.2** | I <= 15, fwd <= 20 |
| K4 asymmetric only (n = 38) | 7.05 / 23.0 | 13.40 / 26.0 | 10.98 / 24.4 | 6.66 / 22.9 | information |
| NH2/F (n = 1) I | +4.8 | +28.3 | +29.0 | +6.9 | information |

- C3 LOEO per element (I MAD, n): F 9.7 (8), Cl 5.8 (7), Br 4.4 (5), I 3.5 (5), O 6.8 (7), S 4.2 (5), C 8.8 (7), N 34.1 (2), P 24.2 (1).
- C1/C2 meet K1 only through beta = 12 (the coupling is gone at the complexes); that beta is what the scans demand once the
  diagonal is too steep, not a property of the term. Diagnostic, not a selection (the rule selects by scan shape).
- K5 for the selected C3 (no code): FD of the full surface, h 1e-4 A, n = 18 components each: F_Cl TS 1.1e-8, Cl_Cl
  complex g 0.98 7.2e-9 and g 0.0026 6.8e-9, Cl_Cl stretched to x = +0.002 1.4e-8, Cl_Cl r2SCAN TS 1.9e-6 (the known C1 seam
  of the onesided g, proportional to h, stage 2b). Switch-off bitwise: no source change (binary md5 identical). ctest
  `cli_gfnff_22_rev_vb_evb` extended (rho reaches the EVB diabats, FD gate with rho 0.3 at the complex).

### Limits

Same as stage 2b (gas phase, methyl SN2, single points, h from n = 1 symmetric TS per element). The candidate set grew twice
after training results (C1 -> C2 -> C3), never after test results. C1/C2 are parameter-free only for the term; the coupling
beta hit the grid edge. The decomposition covers F, Cl, I (Br not decomposed). C1 alters only the two diabat pairs; a
scaled C...Nu wall (between the blend and the full non-bonded wall) would need a parameter and was not tried.

### Counter-questions

- Does the selected model differ from the base? Barely: shape rms 3.97 vs 4.03, K3 I 7.47 vs 7.70, K1 9.69 vs 10.49
  (n = 33); the scan argmins are the same within one frame. C3 is a re-confirmation of rho, not a new diagonal.
- Is K2 unreachable with a diagonal at all? Not shown; shown is that no tested global or parameter-free change moves F/Cl
  and Br/I in opposite directions. Refuted by a diagonal term with an element-specific inner-wall curvature from model
  quantities that puts all four argmins within +-2.
- Are the C1/C2 K1 passes a lead? Only together with a steep coupling decay; stage 2b got K1 5.2 in sample from beta 3 alone.
  The complexes follow beta, not the diagonal.

### Recommendation

Stop this line (diagonal for K2) with the current model components. Cause: the shape correction the scans need has opposite
signs for F/Cl (steeper inner wall) and Br/I (softer), the only global knob (rho) moves all four the same way, and the
parameter-free membership fix exposes a non-bonded wall 4-5 times too steep. h is not repaired (F 65, N 2.6). The forward
errors (K3/K4 fwd 21-23) still sit on the separated-species floor of stage 2b (18.8 at I = 0), which is the orchestrator's
recommended lever.

## Marcus null test (Dec 7, 2026)

🤖 AI-generated, ⚙️ offline analysis of stored numbers (`test_cases/revgfnff_q2b_evb/q2b_marcus_null.py`, untracked; no curcuma run, no ORCA run, no src change). Roadmap step F0.1, review B point W2.
Question: is the EVB gain at the asymmetric TS more than additivity of the symmetric barriers? Energies kcal/mol, barriers relative to the separated species, I = (err_fwd + err_rev)/2 vs DLPNO-CCSD(T), MAD.
Data: n = 14 asymmetric TS (Br/CN/Cl/F/OH/SH set, as in the EVB test), n = 4 iodine TS (Cl/I, F/I, I/OH, I/CN; DLPNO iodine ECP set, P6). E0 = mean of the two DLPNO symmetric barriers (Br 0.8, CN 28.3, Cl 2.3, F -0.4, OH 14.4, SH 13.8, I 0.78; n = 7 values).
Marcus L: fwd = E0 + dE/2, rev = E0 - dE/2. Marcus Q: + dE^2/(16 E0), standard piecewise form (|dE| >= 4 E0: fwd = dE if dE > 0 else 0; also used for E0 <= 0). Marcus Qf: Q only where E0 >= 1 and |dE| < 4 E0, else L. dE = DLPNO reaction energy, or b2 + CSR T3 / b2 (separated species of `rows.json`, b2 = E - O).

| model | I MAD n=14 | fwd MAD n=14 | rev MAD n=14 | mean I n=14 | I MAD n=4 (I) | fwd n=4 | rev n=4 |
|---|---|---|---|---|---|---|---|
| EVB stage 2 (beta 0.539) | 9.5 | 27.6 | 17.9 | -4.1 | 10.8 | 19.2 | 20.7 |
| EVB offline (beta 0, reproduces 11.5) | 11.5 | 29.3 | 19.8 | -6.9 | not run | | |
| null of the offline script (lower diabat - mean h) | 24.8 | 33.5 | 32.3 | -24.8 | no h_I | | |
| b2 + CSR T3 at the TS | 30.4 | 30.6 | 32.6 | +11.4 | 25.1 | 36.7 | 13.6 |
| **Marcus L, dE DLPNO** | **4.3** | 4.3 | 4.3 | +1.1 | **4.2** | 4.2 | 4.2 |
| Marcus Q, dE DLPNO | 8.2 | 8.2 | 8.2 | +8.2 | 10.5 | 10.5 | 10.5 |
| Marcus Qf, dE DLPNO | 5.4 | 5.4 | 5.4 | +3.0 | 5.8 | 5.8 | 5.8 |
| Marcus L, dE b2 + CSR T3 | 4.3 | 23.2 | 17.6 | +1.1 | 4.2 | 12.3 | 18.6 |
| Marcus Qf, dE b2 + CSR T3 | 5.6 | 25.0 | 16.6 | +2.9 | 4.2 | 12.3 | 18.6 |
| Marcus Q, dE b2 + CSR T3 | 21.3 | 26.4 | 23.4 | +21.3 | 20.8 | 35.4 | 9.1 |
| Marcus L, dE b2 (no CSR) | 4.3 | 36.4 | 32.6 | +1.1 | 4.2 | 31.2 | 24.2 |

- Marcus L with DLPNO reaction energies beats the EVB on I: 4.3 vs 9.5 (n = 14) and 4.2 vs 10.8 (n = 4). Marcus L is closer than EVB stage 2 at 15 of 18 TS. The criterion fixed in the task (Marcus with DLPNO dE reaches I MAD <= EVB) is **met: the EVB TS number (9.5-11.5) is not evidence of anything beyond additivity of the symmetric barriers**. The EVB carries nothing of its own at the TS in this data.
- Exact identity: the linear Marcus I error is E0 - (fwd_ref + rev_ref)/2 whatever dE is used (checked, max deviation 7e-15), so the I MAD of 4.3 / 4.2 holds with curcuma reaction energies too. The I metric cannot see the reactant error (known); the forward error can: with b2 + CSR T3 dE Marcus L gives fwd 23.2 (n = 14), 12.3 (n = 4), with b2 alone 36.4 / 31.2; with DLPNO dE 4.3 / 4.2. The reactant (reaction-energy) error therefore costs about 19 kcal/mol of forward MAD (n = 14, b2 + CSR T3) and eats the whole gain: EVB fwd 27.6 vs Marcus L (curcuma dE) 23.2 vs b2 TS 30.6 (n = 14). Differences of 4-8 kcal/mol between these three are within what n = 14 with 6 group values can carry only weakly.
- The quadratic form is worse than linear in this data (8.2 / 10.5, n = 14 / 4) because the halide pairs have E0 of 0.2-1.5 kcal/mol (E0 < 1 at 2 of 14 and 1 of 4 TS; |dE| >= 4 E0 at 4 of 14 and 3 of 4 TS), outside the validity of the form (it assumes E0 > 0 relative to the complex, here the reference is the separated species). Qf (quadratic only where valid) 5.4 / 5.8 is no better than L. The quadratic Marcus with curcuma dE (21.3) is dominated by the reactant error through the 1/E0 term.
- Worst TS for Marcus L: OH_CN +36.3 (E0 21.4 vs DLPNO intrinsic -15.1; EVB +24.7), the only TS of the 14 with |I| above 7.3 (the other 13 are <= 7.3). Mean signed I +1.1 (EVB -4.1).
- The earlier "null" (24.8, lower diabat minus the mean element offset) is not an additivity test: it keeps the unmixed diabat error. The proper additive null is Marcus (4.3); the 24.8 vs 11.5 comparison of the offline script and "EVB beats the null" must not be quoted.

Limits and counter-questions
- Marcus here uses the DLPNO symmetric barriers and DLPNO reaction energies of each asymmetric TS, i.e. reference data of the TS being predicted (reaction energy) and of its two symmetric partners; the EVB uses only the 7 symmetric values (no reaction energy of the test TS). The comparison therefore tests what EVB adds over the same symmetric data, not what it saves in reference calculations. With curcuma reaction energies the I MAD of Marcus L is the same 4.3 (identity above), so the statement does not depend on the DLPNO dE for I.
- The symmetric barriers are the calibration of the EVB h_Z as well; no independent information enters the 14 test TS, which share 6 elements (6 independent values, review B point 3). One geometry per TS (r2SCAN-3c), gas phase, methyl SN2 only. n = 14 and n = 4 are statements about these TS, not about reactivity or iodine.
- Not tested: whether the EVB gives a better surface shape (complexes, scans); this analysis only withdraws the I MAD as evidence for it. Stages 2b/2c already found the shape wrong (K1, K2 not met).
- Refutation of this conclusion would need Marcus L with DLPNO dE failing on new TS (e.g. NH2/PH2 combinations, secondary carbon) while the EVB holds; no such data exist. Marcus additivity itself is a property of the reference data here (I error E0 - I_ref: 4.3 MAD, n = 14), not a model result.

Consequence for the reports: "TS criterion met" (I 9.5, 10.8, LOEO 13.1) is information-free relative to additivity; the EVB line stays stopped, and the forward barrier is bounded by the reactant error (roadmap F1.1/F1.2), not by the TS model.
