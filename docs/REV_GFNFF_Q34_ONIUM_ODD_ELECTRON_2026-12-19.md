# RWP-Q Q34: the odd-electron clause of the onium rule and an opt-in counter-ion check (2026-12-19)

AI-generated, machine-tested only; human review pending. Pre-registration: `test_cases/revgfnff_q34/PREREG.md` (written
before the code change and before any measurement; criteria unchanged). Runs: `test_cases/revgfnff_q34/` (untracked).
Energies in kcal/mol, kJ/mol in brackets; n is given with every number.

Modes removed on 2026-12-19 (commit 7cb77fd3 reproduces them): `en`, `any`, `en_noparity_charged`, `en_neutral`; `true` is an error since then ([Q36](REV_GFNFF_Q36_ONIUM_CLEANUP_STRUCTINV_2026-12-19.md)).

## Answer

The clause does turn radical pairs into ion pairs; that is visible in the code and reproduced. A switch that asks for a
counter-anion removes the effect on the radical pairs and the methanol-dimer frames, but it fails the pre-registered
scorecard criterion. It reverts one WCPT18 transition state, whose partner is a hydrocarbon fragment, to the state without
the onium rule (WCPT18 MAD +3.50, n = 18). It also raises the middle of the carried N2H7+ proton-transfer scan by up to
13.3 kcal/mol. The result is negative. The switch stays opt-in (default false, bitwise the state before).

## 1. Where the clause acts (code of HEAD 023a3471)

`FFWorkspace::prepareShareCaps()` (`ff_workspace_gfnff.cpp`): `onium[i]` for N with 4 / O with 3 partners in the corner
bond list if (a) `RevSettings::closed_shell` (uhf 0 and even electron count of the WHOLE system), (b) no metal partner,
(c) no over-coordinated partner, (d) the connected component of the corner bond list has `Qf = lround(sum q_topo) >= 1`
or `(sum Z - Qf)` odd. The flag raises the share cap to X >= 1 (`shareCapForAtom`); X enters the conserving valence
share (bond wells) and, through `rev_over_budget`, the E_over valence. The halonium rule (F with 2 partners, presets
b1s/b2) uses the same (d).

In a neutral system every GFN-FF fragment has Qf = 0, so (d) accepts any odd-electron component as soon as the system is
even. There is no threshold beyond the rounding of Qf. Two cases that (d) cannot tell apart:
- H3O (11 electrons) + H atom (1): (a) holds (12 electrons), (d) holds by parity. The same holds for NH4+ Cl-.
- Methanol-dimer frame 1848 (12 atoms, distance criterion 1.9 A): components CH-OH2 (17 electrons) and CH3-OH2 (19),
  both odd, each with a 3-coordinate O. Both O get X >= 1, and no component is left that could carry the negative charge.

With an odd total electron count, (a) already switches both rules off (that is why M8's first attempt with isolated H3O and
NH4 showed no effect). The reviewer's finding (M8) is therefore traceable in the code.

## 2. The switch `-gfnff.rev_share_onium_counterion` (opt-in)

With the switch on, the parity alternative of (d) holds only if the corner bond list contains at least as many
counter-anion candidates as there are cation-by-parity components:
- cation-by-parity component: a centre that passes (a)-(c), Qf < 1, odd electron count;
- counter-anion candidate: an odd electron count, Qf <= 0, no centre, and at least one atom whose Pauling EN is larger than
  that of carbon (2.55, `CurcumaElements::PAULING_EN`).

Otherwise no centre passes through parity. The charge alternative Qf >= 1 stays untouched. The same check applies to the
halonium rule. No group table and no new number. Code: `parityCounterionsPresent()` and the two (d) loops in
`prepareShareCaps()`, `RevSettings::share_onium_counterion`, PARAM and fallback `false`. GPU: counted CPU fallback
(`gfnff_gpu_method_impl.h`); plugin ABI 49 -> 50. Test `cli_gfnff_38_rev_share_onium_counterion`.

Binaries: REF = copy of `release_m/curcuma` md5 431ed077 (built from HEAD 023a3471; `make -n` listed nothing to rebuild);
NEW = `release_m/curcuma` md5 eeaba8bb21c7c5a519183738bfb3f1b2.

## 3. Results against the pre-registered criteria

| Criterion | Result | Met |
|---|---|---|
| K1 radical pairs, n = 2: dE(XH_{n+1} + H -> XH_n + 2 H) "on" = "rule off" within 0.01 | H3O: b2 +68.85 (+288.1), on -61.57 (-257.6) = off; NH4: b2 +102.89 (+430.5), on -48.54 (-203.1) = off; difference 0 in both | yes |
| K2 26 ORCA MD frames (22 non-trivial, r2SCAN-3c): MAD(on) <= MAD(b2), frame 1848 | MAD b2 61.63 (257.9), on 50.25 (210.2), n = 22; frame 1848 error b2 -335.9 (-1405), on -212.5 (-889); only 1848 and meoh2_r2_MDmin change, on = off on all 26 | yes |
| K3 scorecard, rule B on 10 sentinel sets + PX13 + WCPT18, PT fwd/bwd G | 10 sentinel sets and PX13 identical (0 structures changed); **WCPT18 24.878 -> 28.376 (+3.498, +14.64 kJ/mol), n = 18, 1 structure changed: rule B violated**; **PT fwd R** (n2h7 largest step 5.15 -> 10.57), PT bwd G (n2h7 rms 4.98 -> 5.21); PA, hold-outs, sugar identical | **no** |
| K4 38 onium structures, OverCoord < 1 | b2 31 of 38, on 31 of 38 (IL16 20/24, S30L-CI 4/6, PArel 3/4, PA26 2/2, RSE43 1/1, WATER27 1/1); total energy changed in 0 of 38 | yes |
| K5 FD of the assembled surface, h = 1e-4 A, all coordinates | NH4 + H 3.5e-9 (b2 1.2e-9), frame 1848 3.8e-8 (3.8e-8), acetate-ammonium-6a 1.3e-8 (1.3e-8) Eh/A; limit 1e-6 | yes |
| K6 ctest `cli_gfnff_*` + `gfnff_param_fallbacks`, CURCUMA = release_m/curcuma | 46 of 46 (cli_gfnff_10_gpu_eeq_scope_flags skipped, no GPU build; cli_gfnff_38 passes all 6 checks) | yes |
| K7 bitwise with the switch off, 975 structures x 2 single points | 1950 single points, 0 missing, 0 differences | yes |

Scorecard: `test_cases/revgfnff_scorecard/q34_onium_counterion.md` (bitwise axis f: 389 of 390 neutral Q5 structures
equal, the one difference is WCPT18/ts6h2o; cations 92/92, anions 80/80).

## 4. The two costs

**WCPT18/ts6h2o** (12 atoms, water-assisted H shift in propene, neutral). In the TS bond list the water O holds three H
(H3O-like, 11 electrons). The partner is the C3H5 fragment (23 electrons, only C and H), which is no counter-anion
candidate. The switch therefore removes the onium cap. Barrier vs reference 59.63: b2 50.31 (210.5), err -9.32; on 131.92
(552.0), err +72.29; rule off 131.92, identical to "on" (n = 1 reaction). This is the blind spot "carbanions" named in the
pre-registration. With the EN of carbon as threshold, an allyl-like anion is not seen.

**n2h7 proton-transfer scan** (N2H7+, charge +1, react topology carried, frag ensemble on). Frames 4-7 of the forward path
rise by 3.4, 13.3, 5.5 and 0.5; frames 6-9 of the backward path by 1.5, 6.3, 8.1 and 2.7 (n = 1 scan). In a charged system
the parity alternative still fires, so some corner holds an NH4 component with Qf < 1. The cause has not been checked; a
hypothesis is that a react corner or a charge-placement variant puts the +1 on the NH3 fragment, after which neither
fragment is a counter-anion candidate (NH3 with Qf = +1 fails Qf <= 0). Checking this needs the per-corner Qf, which no
existing dump prints.

## 5. Late decisions and what is not covered

- Late decision: the halonium rule gets the same check (written into the pre-registration before the measurement; no
  halonium structure changed in the scorecard sets).
- The WCPT18 reaction numbers and the n2h7 frame differences were extracted after the scorecard run. They do not change
  the verdict.
- Not measured: GPU (counted fallback, never run), react MD, optimisation, periodic cells, open-shell input (`-spin`).
  The anion test misses carbanions and BH4-, while a radical partner with N, O or a halogen (OH, NO2, a Cl atom) still
  counts as an anion.
- Candidate for a new pre-registration, not done here: lower the acceptor threshold to "any non-H atom" (keeps
  ts6h2o; the H atom of K1 and frame 1848, which has no centre-free odd component, stay excluded). Decide separately
  whether the parity alternative should apply at all in charged systems (n2h7).
