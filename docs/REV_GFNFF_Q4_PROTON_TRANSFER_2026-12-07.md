# RWP4 step F0.2: proton-transfer scans against revgfnff variants (Dec 7, 2026)

AI-generated, machine-measured only, human review pending. Script `test_cases/revgfnff_q2b_evb/a2_proton_transfer.py`
(reuses `scripts/q0_holdout.py`), binary `release_m/curcuma` (CPU), data `_q0_orca` (key A2 of `q0_summary.json`). Raw numbers:
`test_cases/revgfnff_q4_a2/a2_results.json` (all curves, charges), `a2_tables.txt`, `sp_cache.json`. 770 single points
(110 frames x 7 variants), 0 failed, about 8 s wall time in total.

## Setup and limits

- Systems: n = 7 (ClH2O-, FH2O-, OH-H2O as `ohh2o`, H5O2+, H7O3+, H9O4+, N2H7+), 12-23 points each. Scan coordinate = donor-H
  distance (relaxed r2SCAN-3c scan, other coordinates relaxed). Frames are the r2SCAN-3c geometries from `A2_relsp_*`; curcuma
  does NOT relax them, so strain of the frozen geometry in the force field enters every curve.
- Reference r2SCAN-3c is not reliable for anions/SN2 (Q0: mean |I| 10.83 kcal/mol); read this as a shape comparison only.
  No DLPNO data exist for these scans.
- Offset: constant offset removed (mean of E - E_ref over the scan); rms = rms of the remainder. Null model = flat curve (rms =
  std of the reference profile).
- Variants (default `-sp`, constant topology): `b2` (`-method revgfnff`), `b2_csr` (+ `rev_charge_state_ref`, built-in table), `gfnff`,
  `sqe` (`rev_charge_model sqe`), `b0`. Added for the charge-state switch: `b2_react` and `b2_csr_react` = + `topology_mode react`,
  `react_frag_charge_ensemble`, `react_frag_proton_assign`. In plain `-sp` the ensemble count is >1 only for ClH2O- (3 points).
- Charges: Phase-2 EEQ charges from `-gfnff.dump_charges` (FIFO, ensemble blend, heuristic as in Q1) against r2SCAN-3c Hirshfeld.
  The dump does not hold the SQE split-charge result (Q1 finding), so the `sqe` charge columns are NOT measured, and gfnff/b2/b0/csr
  share one charge set (same EEQ, charge columns identical). Dipole: |mu| about the centre of mass; checked: Hirshfeld charges
  about the COM reproduce the ORCA dipole better than about the frame origin in 6 of 7 systems (MAE 0.2-0.7 D vs 0.4-5.1 D; clear for
  ClH2O-, FH2O-, N2H7+, near tie for H7O3+, H9O4+, worse for OH-...H2O 0.72 vs 0.11 D; `a2_results.json` key `ref`).
- Acceptor = nearest other heavy atom of H in each frame. Barriers are relative to the lowest point left/right of the maximum;
  in 7 of 7 reference profiles the maximum is the first or last point (no interior maximum), so "barrier" there is 0 on one side.

## Results (n = 7 systems)

| variant | rms after offset, median / max (kcal/mol) | systems below the flat-curve null | systems with max position off by > 1 index | neighbour steps of the difference curve > 2 kcal/mol (sum over 110 points) |
|---|---|---|---|---|
| b2 | 11.87 / 62.63 | 0 | 7 | 59 |
| b2_csr | 11.87 / 36.98 | 0 | 6 | 59 |
| gfnff | 17.02 / 70.54 | 0 | 7 | 75 |
| sqe | 7.56 / 53.51 | 0 | 7 | 60 |
| b0 | 10.63 / 67.55 | 0 | 7 | 67 |
| b2_react | 6.56 / 61.53 | 1 (H9O4+) | 5 | 55 |
| b2_csr_react | 6.56 / 31.68 | 1 (H9O4+) | 5 | 56 |

Per system rms (b2 / b2_csr / sqe / b2_react / b2_csr_react; null = std of the reference, reference range in brackets):
ClH2O- 40.6 / 25.1 / 32.9 / 42.3 / 31.7 (null 16.9, 50.9); FH2O- 62.6 / 37.0 / 53.5 / 61.5 / 18.2 (3.2, 10.1);
H5O2+ 7.5 / 7.5 / 7.6 / 5.9 / 5.9 (2.0, 7.4); H7O3+ 6.4 / 6.4 / 6.1 / 4.8 / 4.8 (4.7, 14.4); H9O4+ 8.2 / 8.2 / 7.1 / 5.5 / 5.5 (6.9, 20.7);
N2H7+ 11.9 / 11.9 / 11.9 / 6.6 / 6.6 (1.0, 4.2); OH-...H2O 20.0 / 20.0 / 4.9 / 10.0 / 10.0 (1.7, 6.2). Full table with all variants: `a2_tables.txt`.

- No default-mode variant beats the flat curve on any of the 7 systems; with react + ensemble + proton assignment one system
  (H9O4+, 5.5 vs 6.9, n = 1) does. The profile shape is therefore not reproduced; part of this is the frozen geometry (not measured separately).
- The large errors are steps, not slopes: largest neighbour step of the difference curve in `b2`: 84 (ClH2O-, r 1.35-1.40), 115 (FH2O-,
  1.15-1.20), 55 (N2H7+, 1.30-1.35), 35 (OH-...H2O), 26 (H5O2+), 14 (H7O3+, H9O4+) kcal/mol. These coincide with the largest H-charge jump
  of the Phase-2 charges (same r pair in 6 of 7 systems; OH-...H2O not) and, for the anions, with the proton changing group. Largest per-point step of the reference profile: 1.7-3.7 kcal/mol (n = 7).
- `react_frag_proton_assign` smooths the steps most for the anions with a real group change: FH2O- 115 -> 34 (b2_react) -> 26
  (b2_csr_react), OH-...H2O 35 -> 9, N2H7+ 55 -> 23, H5O2+ 26 -> 8; ClH2O- unchanged (84 -> 83).
- Charge-state switch (variants of the ensemble, from the count of ensemble variants > 1): plain `b2` only for ClH2O- (r 1.25-1.35); with
  `topology_mode react` + ensemble + proton assign: ClH2O- 1.15-1.45, FH2O- 1.10-1.35, H5O2+ 1.10-1.40, H9O4+ 1.15-1.40, N2H7+ 1.20-1.50,
  OH-...H2O 1.10-1.40, H7O3+ 0.95-1.40 (window wider than for the other systems). The geometric crossing (r_DH = r_HA) lies at r 1.20-1.30
  for 6 systems and r 1.55 for ClH2O- (the ensemble window ends 0.10 before it, where the 84 kcal/mol step sits).
- CSR: identical to b2 for all four cations and OH-...H2O (constant per topology, no term inside one group); for ClH2O- and FH2O- it
  changes the offset between the two charge states (rms 40.6 -> 25.1, 62.6 -> 37.0) but moves the maximum (r_max index 8 -> 22 for
  ClH2O-; ref maximum at index 22 = last point; FH2O- 2 -> 6, ref 13) and with react 18.2 for FH2O-. n = 2 anions; this is not a result.
- Barriers: fwd/rev from the profiles are in `a2_tables.txt`; since the reference maximum sits at an end point in 7 of 7 systems (ClH2O-,
  FH2O-, H7O3+, H9O4+ at the last point; H5O2+, N2H7+, OH-...H2O at the first), every curcuma profile with an internal maximum
  (all variants in the default mode: imax 2-8 of 11-23) has a barrier of 9-143 kcal/mol that the reference does not have (b2 fwd: 53.8, 13.4, 20.9,
  26.4, 35.0, 55.1, 46.3 kcal/mol).
- Charges against Hirshfeld (Phase-2 EEQ is on another scale than Hirshfeld): q_H MAD 0.36-0.49 e (median 0.43, n = 7), donor 0.27-0.69, acceptor
  0.14-0.66; the scan-induced change of the acceptor charge is 0.11-0.70 e in curcuma against 0.19-0.50 in Hirshfeld, donor change -0.01 to -0.27 against
  -0.17 to -0.35 (ClH2O- worst: acceptor +0.70 vs +0.50). Hirshfeld q_H changes by less than 0.04 e over each scan (the proton does not carry the
  transfer), curcuma q_H changes by up to 0.16 e (react, H7O3+); the largest neighbour step of the H charge in `b2` is 0.395 (ClH2O-), 0.382 (FH2O-), 0.186 (N2H7+), 0.168 (H5O2+) e and
  0.01-0.08 e for the other three; in react mode 0.02-0.07 e for 6 of 7 (H7O3+ 0.161).
- Dipoles: curcuma |mu| is larger than the reference by +0.3 to +2.7 D (mean signed over each scan, n = 7, both modes), i.e. every system
  has a positive bias, MAD per system 1.5-2.7 D (b2, n = 7).

## Counter-questions

- Is the step at the group change real or a frozen-geometry artefact? Not separated: no curcuma relaxation was done; the same
  frames in `gfn2` (not run) would tell. The steps coincide with charge jumps, which points to the charge model, not geometry.
- Does a flat curve beating all variants say the profile is wrong or the reference small? Reference ranges are 4-51 kcal/mol; five systems
  are below 15. The error exceeds the reference signal; a reference with more signal (anions, ClH2O-) is not better (rms 25-45 vs null 16.9).
- Which measurement would refute "CSR helps anions here"? ClH2O- and FH2O- only improved in rms while the maximum moved; a second halide
  (Br-, I-: built-in table has them) is not in this set; n = 2.
- Hirshfeld is no proper reference for the EEQ charge scale; only changes along the scan and steps are comparable.
- Not done: SQE charges (dump limit), react-mode variant with `rev_charge_state_ref` only for cations, GPU, different variant counts of
  the `frag_charge_*` knobs, any relaxed curcuma scan.
