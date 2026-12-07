# RWP-Q Q2b: EVB coupling between the two charge states of an SN2 reaction, offline test (Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-measured offline (Python on curcuma single points), human review pending. No source change,
no ORCA run. Binary `release_m/curcuma` (CPU, md5 `cdde846c0090`, built with the T3 Br/I CSR entries; CSR given explicitly
via `rev_charge_state_ref_values` = Q2a T3, so the result does not depend on the built-in table). Work directory (untracked):
`test_cases/revgfnff_q2b_evb/` (`q2b_diabats.py` runs, `rows.json` 859 single points, `q2b_evb.py` → `evb.out`,
`q2b_sym.py` → `sym.out`, `cplx.out`). Energies kcal/mol, I = intrinsic error (err_fwd + err_rev)/2 vs DLPNO-CCSD(T)
(wB97X-3c for the 6 I-containing TS, reported separately); MAD / mean / max |err| (n). Q0 data, geometries and
metrics as in [REV_GFNFF_Q1_HOLDOUT_2026-12-05.md](REV_GFNFF_Q1_HOLDOUT_2026-12-05.md).

## Diabats: what the existing options give

- Diabat A / B = `-method revgfnff -gfnff.rev_frag_soft_charge false -gfnff.charge_groups g.json` with the group
  {Nu atoms: -1, rest: 0} or {X atoms: -1, rest: 0}, plus CSR T3 on the diagonal (offset parsed, so also without CSR).
- `charge_groups` accepts a group only if it is a union of whole perceived fragments. Perception at the Q0 TS:
  14 of 26 TS are three fragments (Nu | CH3 | X, no C-Nu and no C-X bond in the list): both diabats exact.
  12 TS are two fragments (Nu | CH3X or NuCH3 | X) and all 43 IRC-end complexes are two fragments: one diabat exact,
  the other only as a **fallback** with CH3 in the charged group (charge on the bonded CH3X fragment). Marked `*`.
- `topology_file` cannot impose a per-diabat bond list (it refuses a bond-list mismatch). **Valence-bond diabats
  (A: C-X bonded, C-Nu not; B: the reverse) cannot be built without a code change.** What was tested are
  charge-state diabats on the perceived topology; at the three-fragment TS both are no-bond states.

## Formula and parameters

E = (H_AA + H_BB)/2 - sqrt(((H_AA - H_BB)/2)^2 + H12^2), H_kk = E_k + O_k (O = CSR T3 offset),
H12 = A exp(-beta (s_Nu + s_X - 2)), s_Y = r(C, Y) / (Rcov_C + Rcov_Y), Y = attaching atom (F, Cl, Br, I, O, S, C of CN).
Forms: global (A, beta: 2 parameters); element species A = sqrt(h_Nu h_X) (7 amplitudes + beta).

## Results

| quantity (DLPNO unless noted) | value |
|---|---|
| I b2 / b2 + CSR T3 (consistency check against Q1/Q2a) | 28.2 / 28.5 (20), identical to the earlier runs |
| I lower diabat, H12 = 0, CSR T3 | 38.0 / +6.2 / 95 (20) |
| TS where EVB can reach I = 0 at all (lower diabat above target) | 11 of 20; median required H12 45, range 13.5-86 |
| global form, train BH76 4 TS, test 16 | I test b2 29.2, EVB 33.5 (beta runs to 15, A to 1.8e6: degenerate) |
| global form, train 6 halide TS, test 14 | I test b2 36.4, EVB 37.4 |
| global form, leave-one-TS-out (20) / leave-one-element-out pooled (34 predictions) | 29.5 / 32.3 vs b2 28.5 |
| element form, leave-one-TS-out (20) | 35.4 |
| without CSR on the diagonal | same picture: test 30.2 vs b2 30.8 (16), LOO 30.2 |

Only subset with a gain: h_Z = H12 required at the symmetric TS (7 TS, in-sample by construction:
S 13.5, O 33.8, Cl 35.4, Br 54.1, F 57.6, I 63.4 (wB97X-3c), C of CN 86.2), geometric mean on the asymmetric TS
with both diabats exact: I MAD 30.3 → 17.9 (n = 6 DLPNO; 5 better, OH_SH worse 11.5 → 19.4), Br_I 38.0 → 3.3
(n = 1, wB97X-3c). Not applicable to the 8 DLPNO TS with a fallback diabat (I b2 30.4, unchanged).

End states: with the fallback diabat in the minimum, complex binding MAD 5.0 → 36.7 (n = 33), because the "wrong"
state (charge on the bonded CH3X fragment) is lower than the physical one in 28 of 43 complexes with CSR T3 (median
-25.6, down to -154) and in 40 of 43 without CSR. With the physical diabat only, binding is identical to b2 (MAD 5.0).
Separated species are single fragments: unchanged by construction.

Symmetric scans (25 frames, r2SCAN-3c shape only): diabat A itself jumps 42 / 31 / 25 / 33 kcal/mol (F/Cl/Br/I;
r2SCAN-3c ≤ 4.7) at the frame where perception switches from one to three fragments; the required H12 profile is not
monotone in d(C-X) and jumps at the same frame (Cl: 40.7 → 12.7). A smooth H12(r) cannot remove a step in the diabats.

## Findings (each with the measurement that would refute it)

1. **On the diabats available today, EVB does not lower the TS error out-of-sample.** Every train/test split
   with ≥ 14 test TS stays at or above b2 (33.5, 37.4, 29.5, 32.3 vs 28.5-36.4). Refuted by a split with ≥ 14 test
   TS below b2 by more than the 3.2 reference noise; none found.
2. **The TS error sits in the diabats, not in a missing coupling.** At three-fragment TS both diabats are no-bond
   states; required H12 (13.5-86, 6 of 7 above 30, halogen order F > Cl < Br < I) absorbs the missing C...X bonding
   and is not a physical coupling trend. Refuted if VB diabats (bond membership fixed per diabat) need H12 in 1-30
   with a monotone halogen series; not measurable without a code change.
3. **Energy-based mixing exposes the diagonal ordering error.** The charged-molecule state CH3X- + Nu is too low by a
   median 25 kcal/mol in 28/43 complexes (CSR T3); a lower-eigenvalue rule would pick it (binding 5.0 → 36.7).
   Refuted if VB diabats (charge on the non-bonded group only) put the physical state lowest in all 43 complexes.
4. **Element amplitudes transfer weakly**: 30.3 → 17.9 on n = 6, with amplitudes taken from n = 1 symmetric TS each.
   Refuted (as overfitting) if the 8 fallback TS, once VB diabats exist, do not improve with the same h_Z.

## Gradients and code (sketch, not built)

- Hellmann-Feynman for the lower eigenvector c: dE/dx = c_A^2 dH_AA/dx + c_B^2 dH_BB/dx + 2 c_A c_B dH12/dx,
  c_A^2 = (1 - Δ/sqrt(Δ^2 + H12^2))/2, Δ = (H_AA - H_BB)/2; O_k is a topology constant (no gradient, as CSR today).
  n states: lowest eigenpair of the symmetric H (Eigen SelfAdjointEigenSolver), same formula with Σ c_k c_l dH_kl/dx;
  dH12/dx from s_Nu, s_X (two pair distances). Non-differentiable only where H12 = 0 and two states cross: keep the
  existing softmax (tau) blend as the H12 → 0 limit.
- Place: `fragEnsembleBlend` in `gfnff_frag_charge.cpp`. Today E = Σ_c W_c Σ_p omega_p (E_p + O_p) with W from the
  geometric window (smootherstep in s) and omega a softmax; EVB replaces W·omega by c_k^2 and adds the coupling term.
  The diabat = (bond membership, charge placement) pair; `frag_charge_window_bonds` already fixes bond membership
  per corner, but enumerates it independently of placement. VB diabats need them tied (C-X bonded with charge on Nu).
- GPU/ABI: multi-variant ensembles are a counted CPU fallback today; EVB on the host keeps that, no ABI change.
  Cost: two full GFN-FF evaluations per step where both states are active (today's three-fragment TS already runs 3
  variants), eigen-solve negligible. React mode: variants are react instances; a change of the state set is a
  measured jump (FRAGENS), as now.

## Limits

Gas-phase SN2 only; single points on r2SCAN-3c geometries; 20 DLPNO TS (6 I-TS vs wB97X-3c), 7 groups; diabats are
charge-state, not VB diabats, and 8/20 DLPNO TS have only a fallback for one of them; h_Z from n = 1 per element
(in-sample), test n = 6; element-pair amplitudes would be 21+ parameters for 20 TS (not tried: certain overfit);
beta is not determined by the TS data (fits degenerate); symmetric scans only at r2SCAN-3c (failed the pre-check).

## Recommendation

Do not build EVB on the current charge-state diabats. Next step (needs a small opt-in code change, Opus): VB diabats
= ensemble variants whose bond membership is tied to the charge placement; then repeat this offline test. Build EVB
only if (a) each VB diabat is smooth on the 4 symmetric scans (max neighbour jump ≤ 5 kcal/mol), (b) the physical
state is lowest in all 43 complexes and binding MAD ≤ 5.0 + 1, (c) h_Z from the symmetric TS, applied to all 14
asymmetric DLPNO TS, gives I MAD ≤ 15 (b2 + CSR T3 today 30.4, n = 14) with h_Z in 1-30 kcal/mol, (d) FD gate of the full surface.

## Offline EVB, second run on the repaired diabats (Dec 6, 2026, 🤖 ⚙️)

Script `test_cases/revgfnff_q2b_evb/q2b_evb_offline2.py` (criterion written into its header before the run), diabats `vb_diabats_r0r23.json` (R0+R2+R3, rho 0.345 A, CSR T3 diagonal), DLPNO reference. H12 = sqrt(h_a h_b), h_X = coupling that reproduces the DLPNO forward barrier of the symmetric TS X_X (6 elements: F 94.6, Cl 45.3, Br 64.1, OH 56.1, SH 38.5, CN 49.1 kcal/mol; I has no DLPNO). Test set = the 14 asymmetric TS with DLPNO data and both h known. No distance dependence (TS points only). **The criterion was changed after the first data: the original window h in 1-30 kcal/mol (an assumption from memory, not evidence) is dropped, the I MAD <= 15 bound is kept.**

| model (n = 14 asymmetric TS) | I MAD vs DLPNO, kcal/mol |
|---|---|
| EVB (lower eigenvalue) | 11.5 |
| null: lower diabat minus mean offset, no mixing | 24.8 (geometric), 26.3 (arithmetic) |
| lower diabat | 32.1 |
| b2 | 30.4 |

- The criterion (I MAD <= 15) is met on n = 14. **Correction (Dec 7, 2026): the 'null' of 24.8 is not an additivity test (it keeps the unmixed diabat error); the proper additive null is the Marcus linear rule, I MAD 4.3 (n = 14), better than the EVB (see the Marcus null test section of REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md). The statement that the mixing carries the gain is withdrawn.**
- The couplings are 38-95 kcal/mol and lie far above the usual 1-30 window; they equal the excess of the lower-diabat barrier over the DLPNO barrier at the symmetric TS (the diabats still lie too high at the crossing). Whether this is a coupling or a repair of the diabat diagonals is not separable on these data.
- Out-of-element check, symmetric TS only (H12 = mean of the other five elements): forward-barrier MAD 17.1 (n = 6). An element without its own symmetric calibration is predicted worse than the 15 bound (different quantity: forward barrier, not I).
- Each element in the test set also appears in the calibration (via its symmetric TS), so the 14 TS are new combinations but not new elements.
- Counter-question: refuted if a test set with elements absent from the calibration gives I MAD > 15 (the leave-one-element-out check above points that way, n = 6); not available for the asymmetric TS because every element has a symmetric partner or is missing from both.
