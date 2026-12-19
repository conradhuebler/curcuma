# RWP-Q Q34: pre-registration, onium rule without the radical-pair reading of the parity clause

Written 2026-12-19 before any measurement and before the code change. Criteria below are fixed; any later decision is
listed as such in the report (docs/REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md).

## 1. What the code does today (read from HEAD 023a3471)

`FFWorkspace::prepareShareCaps()` (src/core/energy_calculators/ff_methods/ff_workspace_gfnff.cpp, lines 3932-4011) sets
`onium[i] = 1` for N with exactly 4 / O with exactly 3 partners in the corner bond list when
(a) `RevSettings::closed_shell` (uhf 0 and an even electron count of the whole system), (b) no metal partner,
(c) no partner with more partners than its nominal valence, and (d) the connected component of the corner bond list that
holds the atom has `Qf = lround(sum of phase-1 topological charges) >= 1` **or** `(sum Z - Qf)` odd.
The onium flag then raises the share cap to `X_i >= 1` (shareCapForAtom), which feeds the conserving valence share (well
factors) and, through `rev_over_budget`, the E_over valence. The halonium rule (lines 4012-4071, F with 2 partners, preset
b1s/b2) uses the same two-way (d).

Consequence of the parity alternative of (d): with Qf = 0 for every fragment of a neutral system, any odd-electron component
counts as a cation as soon as the whole system is even. H3O (11 electrons) next to an H atom (1 electron) satisfies (a) and
(d) exactly like NH4+ next to Cl-; the topology does not tell them apart. In the methanol-dimer frame 1848 (12 atoms) the
two components are CH-OH2 (17 electrons) and CH3-OH2 (19 electrons), both odd, both with a 3-coordinate O; both O get
`X >= 1`, and no component in the system could carry the negative charge. Odd total electron count: (a) already switches
both rules off (M8 first attempt), nothing to change there.

## 2. The switch

`-gfnff.rev_share_onium_counterion` (Bool, PARAM default false, hardcoded fallback false, RevSettings field, revgfnff only;
false = bitwise HEAD). With it on, the parity alternative of (d) is accepted only when the corner bond list holds a
counter-ion for it:

- a cation-by-parity component = a component with at least one centre that passes (a)-(c), Qf < 1 and an odd electron count;
- a counter-anion candidate = a component with an odd electron count, Qf <= 0, no centre that passes (a)-(c), and at least
  one atom of an element whose Pauling electronegativity (CurcumaElements::PAULING_EN) is larger than carbon's (2.55): the
  extra electron needs an acceptor atom more electronegative than carbon (N, O, F, Cl, Br, I, S; not H, C, B, Se, metals);
- if the number of counter-anion candidates is smaller than the number of cation-by-parity components, no component
  passes (d) through parity (all centres that rely on parity lose the flag); the charge alternative Qf >= 1 is untouched.

Same test inside the halonium rule (its F centres and the onium centres both count as "centre" for the candidate test).
No group table, no new number: the only constant is the electronegativity of carbon taken from the element table.

Expected effect (prediction, not criterion): H3O + H, NH4 + H: no counter-anion (the H atom has EN 2.20) -> centre dropped;
frame 1848: 2 cation-by-parity components, 0 candidates -> both dropped; IL16, S30L-CI 27/28, WATER27 H3OpH2O6OHm, WCPT18
and PX13 TS with OH-/NH2- partners: candidate present -> unchanged. Known blind spots: carbanions, BH4-, a radical partner
that contains N/O/halogen (OH, NO2, Cl atom) still counts as an anion.

GPU: the CUDA hybrid has never run with this switch; it is a counted CPU fallback (no device run in this work).
Plugin ABI 49 -> 50 (RevSettings is part of the FFWorkspace layout shared with the plugin).

## 3. Measurements and acceptance criteria (all must hold; the result may be negative)

Binaries: REF = `test_cases/revgfnff_q34/curcuma_ref_431ed077` (copy of release_m/curcuma, md5 431ed077..., built from HEAD
023a3471: `make -n` in release_m listed no object to rebuild); NEW = release_m/curcuma after the change (md5 in the report).
"on" = `-method revgfnff -gfnff.rev_share_onium_counterion true`; "b2" = `-method revgfnff`; "off" = b2 plus
`-gfnff.rev_share_onium_rule false`.

K1 radical pairs (n = 2, M8 geometries of test_cases/revgfnff_fable_energetics/m8.py): reaction XH_{n+1} + H -> XH_n + 2 H.
  on: dE equals "off" within 0.01 kcal/mol for H3O + H and NH4 + H (both negative, i.e. extra H unbound).
K2 methanol-dimer frame 1848 and the 26 ORCA MD frames of M6 (r2SCAN-3c = min(RKS, BS-UKS, triplet), each frame relative to
  frame 0 of its run, so 22 non-trivial frames): MAD(on) <= MAD(b2) over the 22 frames, and |err(on)| <= |err(b2)| at frame
  1848. Frames computed with fresh topology per frame (as M6).
K3 scorecard (scripts/revgfnff_scorecard.py, axes pa, holdout, sentinel, pt, sugar, bitwise, time; no MD), variant NEW + on,
  base REF + b2: every sentinel set (AHB21 CHB6 IL16 PA26 PArel BH76 W4-11 S66 PCONF21 SCONF) and also PX13 and WCPT18 meet
  rule B (MAD <= base + 0.05 kcal/mol); no set that meets rule A (MAD <= gfnff + 0.05) under the base violates it under the
  variant; PA anions/cations and both hold-outs not R; PT fwd and bwd G or =; sugar G or =. Bitwise axis f: information.
K4 the 38 genuine onium structures of the October audit (test_cases/revgfnff_share_onium/onium_before_after.txt: IL16 24,
  S30L-CI 6, PArel 4, PA26 2, RSE43 1, WATER27 1): number with OverCoord < 1 kcal/mol under "on" >= that under b2 and >= 31;
  report n per class. Prediction (not criterion): all 38 total energies "on" == b2 within 1e-8 Eh.
K5 FD gradient of the assembled surface (-dump_gradient vs central differences of -sp energies, h = 1e-4 A, every
  coordinate) with "on" for NH4 + H (6 atoms), frame 1848 (12 atoms) and acetate-ammonium-6a (12 atoms):
  max |analytic - FD| <= max(1e-6 Eh/A, 1.5 x the same quantity for b2 on that structure).
K6 ctest `cli_gfnff_*` and `gfnff_param_fallbacks` in release_m with CURCUMA=release_m/curcuma: 100 % pass (the new test
  cli_gfnff_38 included).
K7 bitwise with the switch off: 975 structures x 2 single points (bw975.py wrapper of q23_bitwise G1, -method revgfnff,
  md5 of -dump_gradient) REF vs NEW: 0 differences, 0 missing.

New test cli_gfnff_38_rev_share_onium_counterion (registered in test_cases/cli/CMakeLists.txt): library structures
ammonium.ideal-td (+ H atom at 6 A, neutral, built in the script) and acetate-ammonium-6a: default == switch false (md5),
NH4 + H on == off (1e-10 Eh) and on != b2, acetate-ammonium on == b2 (md5), FD gate on NH4 + H.
