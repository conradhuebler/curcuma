# RWP-Q Q27 pre-registration: diabat gap of cli_gfnff_21 under the new preset b2 (written Dec 13, 2026, before any Q27 run)

AI-generated (Claude Opus), not reviewed. Measurement and evaluation only; no source change. If a clear code error is found it is
reported, not fixed.

## Question
Q23 (n = 1): with preset b2 incl. `rev_well_tail_match_skip_h true` (new b2) the cli_gfnff_21 check 3 value E_A - E_B at
F- ... CH3Cl becomes -1.96 kcal/mol instead of -22.5 (old b2 = new b2 + `-gfnff.rev_well_tail_match_skip_h false`).
Is this a defect of the new well, a defect of the diabat construction, or an intended effect; what to do with test 21?

## Definitions (from test_cases/cli/gfnff/21_rev_vb_diabat/run_test.sh and docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md)
- Structure `fluoride-ch3cl.sn2-complex` (BH76 fch3clcomp1), charge -1, CSR on (`-gfnff.rev_charge_state_ref true`), no R0/R2/R3.
  Automatic atoms: methyl C, Nu = Cl (lower index), X = F.
- Diabat A = Nu- ... H3C-X = Cl- ... H3C-F: C-F forced bonded (r about 2.5 A), C-Cl forced non-bonded, charge -1 on Cl.
- Diabat B = F- ... H3C-Cl: C-Cl bonded (near its bond length), charge on F = the physical state (equals plain b2 in test 21).
- "Diabat gap" = E_A - E_B at this geometry (single point). Negative = unphysical order (the stage-1 failure).
- u = (r - r0)/(rcov_i + rcov_j) with r0 = runtime r0 of WELLDUMP and GFN-FF covalent radii; the tail match changes only the
  Morse range a of form-6 wells for bonds without an H end; it acts for u > 0.20 (blend) and fully for u >= 0.40.

## Arms (same binary release_m/curcuma, md5 recorded at run time, no rebuild)
- OLD = `-method revgfnff -gfnff.rev_well_tail_match_skip_h false`; NEW = `-method revgfnff` (skip_h from the preset).
- Everything else identical per measurement; `-threads 1`, `-gfnff.cache_topology false`, fresh directory per single point.

## Measurements
- M1 (mechanism, test-21 structures TS + complex): energies of b2, diabat A, diabat B in both arms (s1 = stage 1 and r0r23 = stage 1b
  R0+R2+R3, CSR on); verbosity-2 term table of each; WELLDUMP of each (r, r0, well, w, E per bond); C-F, C-Cl distances and u.
- M2 (stage-1 and stage-1b diabats on the Q0 set, script logic of q2b_vb.py, recomputed in both arms with the current binary):
  169 structures (26 TS, 43 complexes, 4 x 25 symmetric scan frames) x 2 diabats x 2 variants (s1, r0r23); plain b2 with CSR
  on the 183 structures of rows.json (incl. separated species). No cached Dec-5 energies are used for the comparison.
- M3 (EVB stage 2, `-gfnff.rev_vb_evb true`, built-in table/beta, CSR T3 as q2b_evb_stage2_measure.py) on the 169 structures,
  both arms. Secondary (offline, closed form, labelled as such): h_Z recalibrated on the NEW-arm diabats by the stage-2 rule
  (h reproduces the symmetric DLPNO / wB97X-3c barrier, g = 1 at the symmetric TS), g taken from the code output per structure.
- M4: run cli_gfnff_21 and cli_gfnff_22 logic unchanged (ctest) to record pass/fail; the new-b2 value of check 3 from M1.
- Reference data: DLPNO-CCSD(T) of _q0_orca (TS barriers, complex binding) as used by q2b_evb.build; no new ORCA runs.

## Predictions (written before the runs)
- P1: at F- ... CH3Cl, diabat B and plain b2 are bitwise identical between OLD and NEW (C-Cl at u < 0.20; skip_h has no target).
  The whole change E_A(NEW) - E_A(OLD) is in the bond term of the forced C-F (u > 0.40), sign positive (the matched tail
  recovers more depth, so the stretched bond is less bound); Coulomb, angle, torsion, repulsion, dispersion change by < 0.01
  kcal/mol (the switch alters only the Morse range).
- P2: at the Cl-CH3-Cl TS both diabats rise by the same amount (mirror symmetry kept, |E_A - E_B| < 0.5 in both arms).
- P3 (M2): physical diabats at the 43 complexes are unchanged where the physical forced bond is at u < 0.20; unphysical diabats rise;
  so criterion 2a (physical state lowest) does not get worse: count NEW >= count OLD (n = 43), median gap NEW >= OLD.
- P4 (M3): with the built-in h table (calibrated on old-b2 diabats) the symmetric TS no longer reproduce their reference barrier
  under NEW (the diabats at a symmetric TS have stretched heavy-atom bonds, u > 0.20).
- P5: Marcus L (q2b_marcus_null.py) uses reference numbers only; its I MAD 4.3 (n = 14) / 4.2 (n = 4) is unchanged by construction.

## Decision rules (fixed now)
- D1 "intended effect" if P1 holds (change only in the forced non-H bond term at u > 0.20, B and b2 bitwise) and the FD gates of the
  assembled surface pass under NEW (cli_gfnff_21 checks 6/10 and cli_gfnff_22 under NEW). Then the -1.96 is the documented
  action of the switch (Q16: stretched heavy-atom bonds become less bound) on a bond the diabat forces.
- D2 "defect of the diabat construction" if B or plain b2 change, or a term other than the bond term changes by >= 0.01 kcal/mol,
  or the diabats inside the EVB differ from standalone diabats under NEW by > 1e-9 Eh (settings not forwarded).
- D3 "defect of the well" if the forced-bond energy leaves [-D, 0], or the symmetric-scan diabats under NEW have a neighbour step
  > 5 kcal/mol where OLD had <= 5 (stage-1 criterion 1), or an FD gate fails.
- D4 "open" if none of D1-D3 is decided by the data.
- Reference effect (M2/M3): a metric counts as better/worse if its MAD changes by more than 0.5 kcal/mol (or a count by >= 1);
  otherwise "unchanged". n is stated with every number.
- Test 21: the 5 kcal/mol threshold is our assumption (no reference). The threshold is not moved to fit a seen value. The test may
  move to the new b2 only if (i) D1 holds and (ii) check 3 can be re-stated as a property that does not depend on the seen number
  (e.g. B == b2 plus a recorded value with a tolerance as a regression pin, or the R0+R2+R3 physical-order checks 8/9 which have a
  qualitative reference: the physical state must be lowest). Proposal only; any change to the test text goes to the operator first.

## Not done without asking
New ORCA/DLPNO calculations (cost estimate only), rebuilds, source changes, commits.
