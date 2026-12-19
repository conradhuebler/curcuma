# RWP-Q Q33: free-valence rescaling of the bond depth, offline emulation (Dec 19, 2026)

AI-generated (Claude Opus agent), machine-measured, not reviewed by a human. No source change, no commit, no MD, no ORCA.
Single points only, with a copy of `release_m/curcuma` (md5 `431ed07765684da978b98e0e4c89a7b2`, unchanged before and after),
preset b2, 1 thread per run, at most 4 runs at once. Pre-registration: `test_cases/revgfnff_q33/PREREG.md` (written before any
variant number). Scripts and small results: `test_cases/revgfnff_q33/` (`runs_cache/` not for commit). Units kcal/mol
(kJ/mol = x 4.184). Every number carries its n.

**Answer (plain).** No, not in the pre-registered form. Rescaling the bond depth of an atom by its free valence fixes part
of the fragment energies, but it does not fix the 8 ORCA paths, and every variant breaks rule B on RSE43 or YBDE18 and costs
the sentinel WCPT18 +8.8 to +16.6 MAD. Refutation R1 applies: V0 and V1 both miss C1 (paths), and V1 also misses C2.
- Removing the hybridisation bonus with no new parameter (V0) lowers the median fragment-BDE error from 28.4 to 18.3
  kcal/mol (119 -> 77 kJ/mol, -35 %, n = 20). Paths get worse (44.8 -> 48.2, n = 8). RSE43 +16.3, YBDE18 +7.9 and W4-11 +2.2
  MAD.
- With one amplitude per element (V1) the BDE gain is gone under leave-one-out (-10 %). The cost on rule B stays (RSE43 +1.08,
  YBDE18 +1.66).
- The plain depth fraction (V2, exploratory) passes C2 (-36 %) but misses C1 (+2 %) and breaks rule B on RSE43 (+0.81).

What the emulation does show: the hybridisation bonus is the mechanism at C and N. At O it explains about half of the
defect (the fitted amplitude for O is 2.2). Three things block a default: (i) delocalised radicals (RSE43), (ii)
transition states with a shared proton, which the topology rule reads as radicals (WCPT18 12 of 18, PX13 3 of 13), and
(iii) the 3-ring paths, whose good b2 values come from two errors that cancel (`rev_well_strength_ring3` against an
over-stabilised trimethylene biradical).

## 1. Method

**Free valence (PREREG section 1).** Per structure, the b2 GFN-FF bond list (`-gfnff.dump_params`) is used together with
`bstr` per bond and the hybridisation used in the bstrength lookup (verbosity-3 lines `BOND_FACTORS` and
`Topology: ... hyb1=, hyb2=`). The steps:
1. v_i = Val_Z - number of bonds.
2. Maximum b-matching for the pi pairs. 1,3-dipoles (CO, nitro, ozone, diazomethane) are resolved by promoting an atom to
   its onium form.
3. The structure charge removes leftover units.
4. In blocks that still have leftover units, Hueckel gives F_i = v_i - sum_j P_ij.
5. rho_i = 0 for F < 0.2, else min(F, 1).

Checks on constructed cases: methyl 1, CH2 2, allyl end 0.29, allyl cation, OH-, NH4+, CO, nitro, ozone and HCN 0, NO2 O
0.29.

**Variants (PREREG section 2), all as a depth change dD of the form-6 well:**
- V0: dD = -|k_b| sum_a rho_a (1 - bs_cf/bs), where bs_cf = bsmat[sp3][partner]. This is review proposal A-1. It has 0
  parameters.
- V1: as V0, with an amplitude f_Z per element. f_C, f_N and f_O are fitted (3 parameters, bounds 0-5).
- V2: dD = -|k_b| sum_a g_Z rho_a. g_C, g_N and g_O are fitted (3 parameters, bounds 0-0.5).

The fits use only the fragment BDEs (M2 5 quantities, M5 15 rigid breaks, n = 20).

**Emulation accuracy.**
- Below u = 0.20 a depth change is a constant in the b2 kernel (`ff_workspace_gfnff.cpp`, E = (1 - S)(w Eg - dD) + S Em).
  Control: `rev_well_strength_ring3` 0.12 -> 0.06 on three cyclopropane frames gives a real dE of -19.9165 / -19.9165 /
  -20.0081. The emulation gives the same to 4 decimals (n = 3).
- Beyond u = 0.20 the exact form-6 expression is used, with x = r - r0(topology) (late decision L2, section 5). It was
  validated against real runs of two existing levers on 309 equilibrium structures (RSE43, YBDE18, W4-11, fragments, path
  endpoints):
  - `rev_well_strength_ionic` 8 -> 16: maximum deviation 0.78 (median 0.0000).
  - `rev_well_strength_ionic_h true`: maximum deviation 0.41.
- Not emulable: BH76 transition states with a valence-shared H, where the share factor multiplies the well (up to 25
  kcal/mol off, 12 of 73 BH76 species with deviation > 0.1). The BH76 sentinel row is therefore approximate.
- H-O bonds (mixed core) are emulated as a constant shift.
- Further controls:
  - The b2 baseline reproduces the review: M2 75.4 / 102.0 / 31.6 / 101.9 / 74.7; BH76 MAD 26.97; RSE43 MAD 11.78.
  - Energies at verbosity 3 equal those at verbosity 0 within 3e-6 kcal/mol (n = 20).

## 2. Criteria C1 to C3 (pre-registered rule; L1 in brackets where different)

| Quantity | n | b2 | V0 (0 par.) | V1 (3 par.) | V2 (3 par., exploratory) |
|---|---:|---:|---:|---:|---:|
| C2 fragment BDE, median abs. error, LOO for V1/V2 | 20 | 28.4 | 18.3 (-35 %) | 25.4 (-10 %) [L1 20.4, -28 %] | 18.2 (-36 %) [L1 13.4, -53 %] |
| C1 path endpoints, median abs. error | 8 | 44.8 | 48.2 (+7 %) | 44.9 (+0 %) | 45.7 (+2 %) |
| C3 BH76RC MAD | 30 | 47.39 | -10.29 | -8.17 | -10.30 |
| C3 RSE43 MAD | 43 | 11.78 | **+16.32** | **+1.08** [L1 +4.28] | **+0.81** |
| C3 YBDE18 MAD | 18 | 23.14 | **+7.92** | **+1.66** | -0.97 |
| C3 W4-11 MAD | 140 | 46.84 | **+2.23** [L1 +0.48] | -0.27 [L1 -0.78] | +0.47 [L1 -0.01] |

Changes are MAD differences against b2. Bold marks a rule-B violation (> +0.05). Fitted amplitudes:
- V1: f_C 0.24, f_N 0.00 [L1 1.01], f_O 2.21.
- V2: g_C 0.060, g_N 0.025 [L1 0.061], g_O 0.416.

Secondary leave-one-set-out (fit on the fragments plus 3 of the 4 sets, prediction on the 4th; not a criterion):
- V1: RSE43 +2.46, YBDE18 +0.18, W4-11 -1.25, BH76RC -8.13.
- V2: RSE43 +1.04, YBDE18 -0.66, W4-11 -0.37, BH76RC -6.20.

RSE43 fails rule B in every arm (n = 43).

**Fragments (n = 1 each; kcal/mol).**

| Quantity | Reference | b2 | V0 | V1 | V2 |
|---|---:|---:|---:|---:|---:|
| CH4 -> CH3 + H | 108.3 | 75.4 | 100.4 | 81.5 | 96.0 |
| C2H6 -> 2 CH3 | 89.0 | 31.6 | 81.7 | 43.8 | 72.9 |
| CH4 -> CH2(s) + H2 | 136.8 | 74.7 | 91.4 | 78.7 | 88.5 |
| HO-H rigid | 121.5 | 59.3 | 87.3 | 121.2 | 107.0 |
| H2N-H rigid | 110.6 | 84.9 | 102.4 | 84.9 | 90.8 |
| H3C-OH rigid | 98.0 | 40.6 | 68.7 | 102.5 | 107.5 |
| H3C-NH2 rigid | 92.3 | 62.3 | 79.7 | 62.3 | 87.3 |
| H2N-NH2 rigid | 59.5 | 34.3 | 69.3 | 34.3 | 46.2 |
| HC-N...H (HCN C-H) rigid | 130.1 | 141.2 | **353.1** | 167.0 | 168.4 |

Notes on the fragments:
- Methyl relaxed or planar: the GFN-FF C-H bstrength goes from 1.0 to 1.0792. V0 removes it and lands 8 below the
  reference, for both C-H and C-C.
- OH radical: GFN-FF calls the O "sp", so the O-H bstrength is 1.3234. V0 recovers 28 of the missing 62.
- Rigid pyramidal methyl stays sp3 in GFN-FF, so V0 does not touch the rigid C-X breaks. Their errors (C-H 13, C-C 23, C-F
  14, C-Cl 27) are well-depth errors (review M5, part 2), not hybridisation.
- CN radical: the C is sp because of the real triple bond. The sp3 counterfactual of A-1 removes a third of the triple-bond
  depth (+212). The A-1 form is wrong for radical centres that have genuine pi bonds. This is also why the fitted f_C drops
  to 0.24.

**Paths (n = 1 each; kcal/mol, endpoint energy last - first).**

| Path | ORCA | b2 | V0 | V1 | V2 |
|---|---:|---:|---:|---:|---:|
| CH4 -> CH2 + H2 | 136.8 | 73.9 | 90.7 | 78.0 | 87.7 |
| cp-H shift | 75.0 | 133.7 | 149.8 | 137.6 | 147.0 |
| A1 tmm -> cp | -55.5 | -59.4 | -107.6 | -71.2 | -99.1 |
| A2 cp -> tmm | 56.3 | 62.8 | 110.9 | 74.5 | 102.4 |
| A3b tmm -> propene | -62.0 | -25.3 | -73.4 | -37.0 | -65.0 |
| B, B2 (allyl/cyclopropyl cation) | 32.6 / -29.4 | -17.6 / 15.1 | unchanged | unchanged | unchanged |
| C cpc -> cyclobutyl | 5.7 | 50.8 | 51.0 | 50.8 | 51.0 |

Notes on the paths:
- The trimethylene biradical (tmm) gets two rho = 1 ends, so V0 raises it by about 48 (201 kJ/mol). A3b improves (36.7 ->
  11.4 absolute error), but A1 and A2 lose their b2 agreement.
- In b2, A1 and A2 match ORCA only because `rev_well_strength_ring3` was fitted while tmm was over-stabilised. A
  free-valence term would need a ring3 refit, which this run did not do.
- The cation paths B and B2 have F = 0 after the charge rule, so the term cannot touch them.

## 3. Scorecard axes (C4), emulated where possible

- **a PA:** 0 of 109 species have rho > 0 (closed-shell ions get F = 0 through the charge rule), so the axis is unchanged.
- **b sentinel:** MAD change; V0 / V1 / V2 under the pre-registered rule; display G = change <= +1.0.

  | Set | n | b2 MAD | V0 | V1 | V2 |
  |---|---:|---:|---:|---:|---:|
  | AHB21, CHB6, PA26, PArel, PCONF21, S66, SCONF | 21, 6, 26, 20, 18, 66, 17 | - | 0.00 | 0.00 | 0.00 |
  | BH76 (approximate) | 76 | 26.97 | -1.74 | +1.14 | -0.92 |
  | IL16 | 16 | 71.07 | -6.86 | +1.72 | +4.04 |
  | W4-11 | 140 | 46.84 | +2.23 | -0.27 | +0.47 |
  | WCPT18 (information row) | 18 | 24.88 | **+16.64** | **+8.80** | **+12.17** |
  | PX13 (information row) | 13 | 102.52 | -0.18 | 0.00 | -0.46 |
  | G21EA (information row) | 25 | 589.75 | +18.07 | +6.75 | +5.80 |
  | G21IP (information row) | 36 | 712.61 | -1.49 | -2.43 | -1.49 |

  Every variant has a red set: V0 W4-11, V1 BH76 and IL16, V2 IL16. Among the information rows, WCPT18 is red in all three.

  The structure counts behind this:
  - PArel: 2 structures have rho > 0, but no PArel reaction changes (the touched species cancel or are unused).
  - WCPT18: all 12 touched structures are closed-shell transition states. The shared proton belongs to only one heavy atom
    in the GFN-FF topology, and the other heavy atom is read as a radical.
  - IL16: 15 closed-shell ion pairs are touched. The charge rule works on the total charge 0, not per ion.
- **c PT scans:** not emulated (carried topology, stretched bonds). The same shared-proton mechanism as in WCPT18 is
  expected there.
- **d MD:** not emulable.
- **e sugar:** 0 of 345 conformers have rho > 0, so the axis is unchanged.
- **f bitwise:**
  - Neutral Q5 structures: 98 of 390 change.
  - 40 of these 98 have an even electron count. They include carbenes and AlX/BX (W4-11 ch2, cf2, ccl2, alcl, bf ...,
    arguably right), hypervalent S (s4-c2v, so3) and P=O (PArel h4p2o7) as rule defects, and proton-transfer transition
    states (BH76, PX13, WCPT18).
  - Ions: 4 of 92 cations and 6 of 80 anions change.
  - 45 of the 103 neutral odd-electron structures stay unchanged: 23 free atoms (no bonds) and 22 BH76 transition states,
    where the GFN-FF topology gives the open-shell atom a full set of bonds.
  - The dead zone does not keep the closed-shell structures bitwise equal.
- **g time:** not emulable. The term is a topology constant, so the cost would be negligible (estimate, not measured).

## 4. Refutation status (PREREG section 5)

- **R1 applies.** V0 and V1 both miss C1 (+7 %, +0 %), and V1 also misses C2 (-10 %). So the bstrength free-valence
  rescaling does not carry the part-A defects as a whole. It carries the fragment part (V0 -35 %), not the paths.
- **R2 applies to every arm that passes C2:**
  - V0 breaks rule B on RSE43, YBDE18 and W4-11.
  - V2 breaks it on RSE43.
- **R3 does not apply:** f_C 0.24, f_N 1.01 (L1), f_O 2.21, all < 3. The mechanism "radical read as multiple-bond atom via
  bstrength" stands for C, N and O (n = 20 fragments). At O it covers about 1/2.2 of the defect.
- **Not emulable:** MD, gradients, the PT scans, wall time, and BH76 transition states with a valence-shared H. None of these
  is counted as a pass.

## 5. Late decisions (named, made after seeing data)

- **L1 (rule):** in radical blocks, subtract the 2nd and 3rd matched pi pair of a multiple bond. One Hueckel orbital per atom
  sees only one pi bond, and the pre-registered rule gave the N of the CN radical F = 1. Both rules are reported; the
  verdict uses the pre-registered one, and L1 does not change it.
- **L2 (emulator):** for bonds beyond u = 0.20 the exact form-6 expression is used instead of "not emulable", with the
  stretch u from the GFN-FF covalent radii. The proxy r/r0 > 1.12 flagged equilibrium cyclopropane, and 309 structures
  validate the expression (section 1). In the end 0 to 5 reactions per set touch a bond with S > 0 (RSE43 0, YBDE18 0, BH76RC 1, W4-11 1, BH76 5).
- **L3 (n):** the training set has 20 quantities, not the pre-registered 18. The M5 recalculation reached 15 of 17 bonds
  (n2h4 and f2 in addition to the review's 13); h2o2 and cl2 were skipped because a reference point is missing.

## 6. What would have to change (not tested)

- The counterfactual of A-1 should be the hybridisation that GFN-FF would assign with the free valence counted as a bond
  (sp2 -> sp3, sp -> sp2), not always sp3. That stops the CN-type over-correction.
- The rule needs a TS/shared-proton exclusion, for example via the second-strongest H partner, and per-component charges
  (ion pairs) before it can touch WCPT18, PX13 and IL16.
- RSE43 damage under V0 (+16.3, n = 43) is the same "localised against delocalised radical" split that refuted
  `rev_sp2_needs_pi` (RSE43 +8.13). The continuous Hueckel weight does not remove it.
- Any free-valence depth term would need a joint refit with `rev_well_strength_ring3`, because of the tmm cancellation.

Not tested: a real build, gradients, FD gate, CPU = GPU, react mode, the PT axis, the S30L and MOR41 sets, spin. The
references are r2SCAN-3c with n = 1 per path and per fragment. Human review pending.
