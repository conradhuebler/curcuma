# Q33 pre-registration: free-valence rescaling of the bond-strength depth (emulation only)

Written 2026-12-19 before any variant number was computed. AI-generated (Claude Opus agent). Only probe run before
writing: one CH3 single point at verbosity 3 to learn the output format (no variant evaluated).
Binary: copy of `release_m/curcuma`, md5 `431ed07765684da978b98e0e4c89a7b2`, preset b2 (default of `-method revgfnff`).
No source change, no commit. Units kcal/mol (kJ/mol = x 4.184).

## 0. Question

Does a correction that rescales the bond depth of an atom by its FREE VALENCE (electron book-keeping: nominal valence
minus bond orders, with charge state) reduce the defects of review part A (docs/REV_GFNFF_FABLE_REVIEW_ENERGETICS_2026-12-19.md:
radical fragments re-parametrised as multiple-bond atoms, BDE 18-43 too small) without worsening the scorecard?

## 1. Quantities (fixed now)

Per structure, from the b2 GFN-FF topology of that structure (`-gfnff.dump_params` bond list, verbosity-3 lines
`BOND_FACTORS` (bstr per bond) and the atom table (Hyb per atom)):

- Val_Z: H 1, Li/Na/K 1, Be/Mg 2, B/Al 3, C/Si/Ge 4, N/P/As 3, O/S/Se 2, F/Cl/Br/I 1, noble gases 0; any other element: F = 0.
- n_i = number of bonds of atom i in the GFN-FF bond list; v_i = max(0, Val_Z - n_i).
- Zwitterion promotion (1,3-dipoles, nitro, CO, N-oxides): after a maximum b-matching of the v_i over bonds (pi pairs), while
  at least 2 leftover units remain in a component and an atom X in {N, P, As, O, S, Se} is bonded to a leftover atom a and a
  second leftover unit b lies on a, on X or on a neighbour of X: v_X += 1, v_b -= 1 (formal X+ / b-), re-match.
- Charge: the structure charge q removes |q| leftover units (q < 0 from the leftover atom of highest Pauling chi, q > 0 lowest),
  as far as leftover exists; closed-shell ions therefore get F = 0.
- Blocks = connected components of the atoms with v_i >= 1. Block without remaining leftover: F_i = 0 for all its atoms.
  Block with leftover: Hueckel on the block (one orbital per atom, beta = -1, alpha = 0, n_atoms - q_block electrons, aufbau,
  degenerate SOMOs split evenly), F_i = max(0, v_i - sum_j P_ij) (pi bond orders P; = review A-1 form; methyl 1, allyl end 0.29).
- rho_i = 0 if F_i < 0.2 (dead zone of A-1), else min(F_i, 1).

## 2. Variants (functional form and parameter count, fixed now)

Correction acts on the DEPTH only (like p_pi / p_ring3 of `strength`: in the core u <= 0.20 a constant, energy change
-dD per bond, exact; beyond u = 0.20 not emulable, see 5).

- **V0 (A-1 as proposed, 0 parameters):** dD_ij = -|k_b,ij| sum_{a in {i,j}} rho_a phi_a,ij, phi_a,ij = max(0, 1 - bs_cf/bs_ij),
  bs_ij = bstr of the bond (log), bs_cf = bsmat[3][hyb of the partner] (atom a counted as sp3; H partner = sp3 row).
- **V1 (PRIMARY, 1 parameter per element):** as V0 with amplitude f_Z: dD_ij = -|k_b,ij| sum_a f_{Z_a} rho_a phi_a,ij.
  Fitted: f_C, f_N, f_O (the elements with rho > 0 in the training data) = 3 parameters; every other element f = 1 (= V0).
  Bounds 0 <= f <= 5.
- **V2 (SECONDARY, 1 parameter per element):** plain depth fraction, not tied to bstrength: dD_ij = -|k_b,ij| sum_a g_{Z_a} rho_a.
  Fitted g_C, g_N, g_O (3 parameters), bounds 0 <= g <= 0.5; other elements g = median(g_C, g_N, g_O).
- Universal part in all three: the free-valence rule of section 1 (no number besides the dead zone 0.2 taken from A-1).

Fit: least squares of (model - reference) on the training data only.

## 3. Data split

- **Training (fit of V1/V2):** fragment BDEs at r2SCAN-3c geometries, n = 18 quantities: M2 (CH4 -> CH3 + H relaxed, CH4 -> CH3
  tetrahedral + H, C2H6 -> 2 CH3, H2 -> 2 H, CH4 -> CH2(singlet) + H2; geometries `test_cases/revgfnff_caffeine_react/5k/frag/`,
  references of the review M2 table) and M5 (13 rigid breaks from the class-A minimum, fragments of the far frame, reference
  = energies.json of `test_cases/revgfnff/ref/A/<bond>_uks`). Criterion C2 uses leave-one-out predictions for V1/V2.
- **Held out (never in the primary fit):** the 8 ORCA path endpoints (first and last frame of
  `test_cases/revgfnff_caffeine_react/5k/runs/<path>/rev_react/f.xyz`, reference `5k/<path>.json`, fresh topology per frame);
  GMTKN55 BH76RC (30), RSE43 (43), YBDE18 (18), W4-11 (140) (`scripts/gmtkn55_reactions.py`, no spin to the FF).
- **Secondary leave-one-set-out:** V1/V2 refitted on training + 3 of the 4 GMTKN55 sets, predicted on the 4th. Reported, not a
  criterion.

## 4. Criteria (b2 = base)

- **C1 paths:** median |endpoint error| over the 8 paths falls by >= 30 % against b2.
- **C2 fragment BDE:** median |error| over the 18 training quantities (V1/V2: leave-one-out) falls by >= 30 % against b2.
- **C3 rule B:** MAD of BH76RC, RSE43, YBDE18 and W4-11 each <= b2 MAD + 0.05.
- **C4 scorecard (scripts/revgfnff_scorecard.py axes), where emulable:**
  a PA (109 single points): count of species with rho > 0; 0 = unchanged (G/'='); otherwise "changed, not emulated".
  b sentinel: BH76 (76, TS bonds beyond u = 0.20 flagged) and W4-11 emulated; the other sentinel sets and PX13/WCPT18/G21EA/
  G21IP: count of structures with rho > 0, emulated MAD change where they are equilibrium structures; display G = change <= +1.0.
  c PT scans: not emulable (carried topology, stretched bonds); only the count of rho > 0 atoms at the scorecard
  structures with charge, if frames are reachable.
  d MD: not emulable. e sugar (345 conformers): count of conformers with rho > 0; 0 = unchanged.
  f bitwise: neutral Q5 structures with rho > 0 change; expected red for every radical (W4-11, BH76 radicals are neutral);
  reported separately: closed-shell (even electron count) neutral structures with rho > 0 = false positives of the rule.
  g time: not emulable (estimate only).
- **Pass of the idea:** V1 passes C1, C2 and C3 (all four sets), and no emulated C4 sentinel set worse than +1.0. V0 is
  reported with the same criteria. V2 passing alone counts as an exploratory pass only (second form, multiple comparison).

## 5. Refutation (which number means: idea dead)

- **R1:** V0 and V1 both miss C1 or C2 (gain < 30 %): the bstrength free-valence rescaling does not carry the part-A defects.
- **R2:** C1/C2 met, but V0 and V1 both violate rule B on at least one of the four sets: carries the defects, but not as a
  default in this form (scorecard cost named).
- **R3 (mechanism, per element):** fitted f_Z > 3 for C, N or O: the hybridisation bonus explains less than a third of the
  defect at that element; the mechanism "radical read as multiple-bond atom via bstrength" is refuted there.
- **Not emulable** means: the quantity depends on more than a constant depth shift in the core (bonds with u > 0.20, judged
  by r / r0_topology > 1.12 as a conservative proxy; carried topology; gradients; MD; wall time). Such quantities are listed
  as not emulated and never count as a pass. A structure whose correction touches such a bond is counted and reported apart.

## 6. Controls

- b2 baseline reproduces the review numbers (M2: CH4 -> CH3 + H 75.4, C2H6 -> 2 CH3 31.6; BH76 MAD 26.97, RSE43 11.8).
- Emulation check: the constant-shift claim tested with an existing depth lever (`rev_well_strength_ionic` 8 -> 16) on a
  few structures, predicted from the dump vs a real run (must agree to 1e-3 kcal/mol for equilibrium structures).
- Verbosity 3 does not change the energy (checked on the same structures against verbosity 0).

Late decisions, if any, are named in the report as such.
