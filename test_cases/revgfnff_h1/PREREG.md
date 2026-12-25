# H1 preregistration: react-mode energy/gradient mismatch at a stretched C-N bond (Dec 25, 2026)

Claude Generated (AI, before any measurement of this session). Source: lever B1 of
`docs/REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md`; probe `test_cases/revgfnff_restpotential/fd_probe.out`.

Frame: Q14 geometry (`test_cases/structures/clusters/methylamide-water25.xyz`, methyl group moved along N-C),
charge -1, `release_m4/curcuma` (CPU, M4), 1 thread. Arms (7, from `q14_fd_probe.py`): react, static_rev, react+E,
react+E+P, react+E+P+B0, react+E+P+B0+SW, react+B0.

## Acceptance criterion (copied from the Fable report)

Rule met if max |analytic - FD| <= 1e-6 Eh/A in all 7 arms at r(N-C) = 1.90, 2.00, 2.10, 2.20 A (30 coordinates each:
18 of N1, C2, H3-H6 plus 12 random, seed 7, h = 1e-4 A, batch FD as in `q14_fd.py`) AND the 1950 single points of
`test_cases/revgfnff_q46/q46_k1_bitwise.py` (975 structures x {revgfnff b2, gfnff}) stay bitwise equal to the state
before the change. Refuted if the react arms stay above 1e-5 Eh/A with corrected inputs.

## Hypotheses and the observation that refutes each

- H-d (discontinuity / FD step): the energy jumps inside the FD stencil. Test first: h = 1e-3, 1e-4, 1e-5 A on the
  6 coordinates of N1/C2. Refuted if the error is the same (within 20 %) at all three h (a true gradient error is
  h-independent; a jump of size J gives an error ~ J/(2h), growing 10x per decade of h).
- H-a (GEODEP hybridisation in react slot/corners/variants): refuted if a build that feeds the pre-GEODEP hybridisation
  (`rev_hyb_eeq`) and the pre-Hueckel pi list into the react slot, corner and variant Phase-2 inputs leaves the react
  arms above 1e-5 Eh/A; also refuted if the react hybridisation arrays at this frame equal `rev_hyb_eeq` already
  (then the mismatch cannot come from them).
- H-b (charge derivative with plan change / fragment-charge ensemble): refuted if the error is present with the ensemble
  off (arm react) at the same size and the term decomposition puts the error outside the EEQ/Coulomb part.
- H-c (topology crossing, slot weight not differentiated): refuted if the error is unchanged when the slot weight is
  constant across the stencil and the term decomposition shows the error in a term that does not depend on the weight.

Term decomposition: per-term FD (energy components at verbosity 2 or a dedicated term dump) vs the per-term analytic
gradient where available; the term whose FD error carries the total error is the located one.

## Stop rule

If the cause is not clearly local, or the fix changes plain-gfnff results (P1 not bitwise), no src change stays; report
cause and options. If the fix changes revgfnff-react energies (not only gradients), report with numbers and run P1
(`test_cases/revgfnff_p1/p1_run.py`, n = 2837, expected bitwise) and the revgfnff scorecard (b2, before/after).
