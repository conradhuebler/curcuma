# H1: react-mode gradient at a stretched C-N bond (lever B1 of the Dec 25 review) (Dec 25, 2026)

AI-generated investigation and fix (Claude), machine-tested only; human review pending. CPU only (no CUDA build).
Base HEAD 7825f903 (built incrementally in `release_m4`: `curcuma_head` md5 5683e184, the M4 binary `ae12cc12` gives the
same FD numbers); fixed binary `curcuma_fix` md5 f4198c96. No commit. Preregistration, scripts and outputs:
`test_cases/revgfnff_h1/` (`PREREG.md` written before the first measurement).

## Result

| Item | Result |
|---|---|
| Cause | `GFNFF::captureCornerEEQ()` handed the react slot, the react corners and every frag-ensemble variant the FINAL hybridisation (after the GEODEP sp2 -> sp3 promotion) and no pi list for their per-call Phase-2 EEQ; the workspace's Coulomb energy uses `topo.dgam`, built in Phase 1C from the hybridisation BEFORE the promotion. The charges minimised another functional than the one evaluated, so the Hellmann-Feynman gradient missed dE/dq dq/dx. Same defect class as M4 (plain per-call path), in the react inputs M4 left open. |
| Fix | yes, one hunk in `captureCornerEEQ()` (`gfnff_method.cpp`): `rev_hyb_eeq` and `is_pi` from `pi_fragments`, as M4 did for the plain path; not with rev SQE (`m_rev_sqe`, unchanged) |
| Criterion (prereg, from the review) | met: max abs(analytic - FD) 2.66e-8 Eh/A over 7 arms x 4 distances x 30 coordinates (before 6.60e-4); 1950 single points of K1 bitwise |
| Plain gfnff | unchanged: P1 2837/2837 energies and gradient text bitwise; K1 gfnff arm 975/975 bitwise |
| revgfnff react energies | change (not only gradients), see below; all changes negative |

## Steps

1. H-d first (discontinuity): FD with h = 1e-3, 1e-4, 1e-5 A, 6 coordinates of N1/C2, r(N-C) 2.00 A (`hd_step.out`): react
   9.58e-5 / 9.72e-5 / 9.72e-5, react + ensemble 5.95e-4 / 5.96e-4 / 5.96e-4 Eh/A. The error does not depend on h, so it is
   a gradient error, not an energy jump. H-d refuted.
2. Input check (temporary env-gated print in `captureCornerEEQ`, removed): at r 2.00 A the corner with 54 bonds (N-C
   broken) has C2 with `rev_hyb_eeq` 2 and final hybridisation 3 (pyramidal 3-coordinated CH3 promoted by GEODEP); the
   corner with 55 bonds has no difference. Same in the ensemble arm (4 captures each).
3. A/B in one binary (temporary env switch, removed): set-up inputs in the capture take every arm at r 2.00 A from
   9.7e-5 to 6.0e-4 down to 2.65e-8 Eh/A (30 coordinates; `fd_ab_off_r20.out`, `fd_ab_on_r20.out`). H-a supported;
   H-b and H-c refuted for this frame: the error is gone with the ensemble weights, plan and slot weights untouched.
   Energy components (verbosity 2): only Coulomb moves.
4. Clean fix, rebuilt, criterion run (`fd_h1.py`, `fd_crit_head.out`, `fd_crit_fix.out`), max abs(analytic - FD) in Eh/A:

| arm | r 1.90 head / fix | 2.00 | 2.10 | 2.20 |
|---|---|---|---|---|
| react | 1.53e-4 / 2.66e-8 | 9.72e-5 / 2.65e-8 | 5.00e-5 / 2.66e-8 | 1.43e-5 / 2.65e-8 |
| static_rev | 2.65e-8 / 2.65e-8 | 2.66e-8 / 2.66e-8 | 2.66e-8 / 2.66e-8 | 2.64e-8 / 2.64e-8 |
| react+E, react+E+P, react+E+P+B0 | 5.89e-4 / 2.65e-8 | 5.96e-4 / 2.65e-8 | 6.22e-4 / 2.65e-8 | 6.60e-4 / 2.65e-8 |
| react+E+P+B0+SW | 2.26e-5 / 2.66e-8 | 1.12e-4 / 2.65e-8 | 3.65e-4 / 2.66e-8 | 6.04e-4 / 2.65e-8 |
| react+B0 | 1.53e-4 / 2.66e-8 | 9.72e-5 / 2.65e-8 | 5.00e-5 / 2.66e-8 | 1.43e-5 / 2.65e-8 |

   2.65e-8 is the floor of this FD setup (static arm; one of the 12 random water coordinates).

## What changes (head -> fix)

- Q14 frame energies (`de.out`, full precision): static 0 at all four distances; react and react+B0 -6.2e-7, -2.8e-7,
  -9.0e-8, -9.3e-9 Eh at r 1.9/2.0/2.1/2.2; react+E (+P, +B0) -1.30e-5 to -1.48e-5 Eh; with the heavy-split blend -3.0e-7
  to -1.37e-5 Eh. All lower: the charges now minimise the functional that is evaluated.
- React census on the K1 structures (`k1_react.py`, n = 975, arms revgfnff react and react + ensemble + proton
  assignment): 973 bitwise, 2 change in both arms: IL16/230 and IL16/231, dE -4.3e-6 and -4.4e-6 Eh, max abs(dg) 6.7e-4 and
  7.3e-4 Eh/A. FD there (`fd_il16.out`, 18 coordinates each, react): head 6.5e-4 and 7.1e-4, fix 8.5e-9 and 9.5e-9 Eh/A,
  so the defect was present in those two structures as well (n = 2).
- Scorecard (`scripts/revgfnff_scorecard.py`, base = head binary, variant = fix, preset b2, no MD axis;
  `test_cases/revgfnff_h1/scorecard/h1_fix.md`): PA, hold-outs, 14 sentinel/information sets, sugar, Q5 bitwise (562)
  all identical. PT scans (react, carried topology): 6 of 7 systems identical; n2h7 changes at the two end frames
  (dE up to 0.05 kcal/mol), its largest neighbour step fwd 5.153 -> 5.165, bwd 11.045 -> 11.066 kcal/mol. The display rule
  (G if the step does not grow by more than 0.01) marks this R on both paths; the overall PT maxima (24.16 fwd, 28.11 bwd,
  from fh2o) are unchanged.
- Gates: K1 (`q46_k1_bitwise.py`, head vs fix) revgfnff 975/975 and gfnff 975/975 bitwise, failed 0. P1
  (`p1_run.py`, plain gfnff) 2837/2837 energies and gradient text bitwise.
- Consequence: every react-MD number of Q13 to Q44 (and Q21/Q24/Q44 baselines) was measured with binaries that carry this
  error. Its size on NVE drift is not measured here.

## Regression test

ctest `gfnff_react_slot_eeq_fd` (labels `gfnff;rev;react`, `test_cases/scripts/check_gfnff_react_slot_eeq_fd.py`, no
numpy): methylamide-water25 from the structure library at r(N-C) 2.0 A, arms react and react + ensemble, 6 coordinates of
N1/C2, limit 1e-6 Eh/A. Head binary: FAIL (9.72e-5, 5.96e-4); fix: PASS (1.47e-8, 1.02e-8).
ctest on the fixed build (`CURCUMA=release_m4/curcuma ctest -j8 -R "gfnff_react|gfnff_rev|gfnff_sqe|gfnff_eeq_second_call|
simplemd_1[3-9]|simplemd_2[0-6]|revgfnff"`, `ctest_fix.log`): 27/27 pass (incl. the new test, `gfnff_react_fd_gradient`,
`gfnff_eeq_second_call`, `revgfnff_pbc`, `cli_simplemd_13` to `_26`). Full `ctest` not run.

## Not covered / open

- GPU: the changed code is host code. The CUDA react hybrid (`rev_gpu_react`) reads `m_react_slot_eeq->hybridization`
  through `reactSlotPhase2ChiGam()`, so it now gets the set-up hybridisation too, while its device EEQ parameters
  (`prepareEEQParametersForGPU`) already used `topo.dgam`. Not built or run with CUDA or ROCm.
- rev SQE (`rev_charge_model sqe`) corners keep the final hybridisation, as the static SQE path (`revSolveSplitCharges`) does;
  whether SQE has the same mismatch was not checked (TODO entry kept for that part).
- FD checked on one frame family (Q14, 4 distances) and two IL16 structures; no react MD (NVE drift) before/after, the
  scorecard MD axis was not run.
- The verbosity-2 energy table in react mode shows the slot corner only, not the blended energy (seen here, not changed).
