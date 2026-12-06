# RWP-Q Q2b stage 2: EVB mixing of the VB diabats (`rev_vb_evb`, Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-tested, human review and production testing pending. Opt-in switch, default off (bitwise
unchanged). Builds on [REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md](REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md) (diabats, stage 1b)
and the offline test of [REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md](REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md) ("second run").
Energies kcal/mol; I = intrinsic error (err_fwd + err_rev)/2 vs DLPNO-CCSD(T); MAD (n).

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
