# revgfnff RWP3b: single-atom soft rule and smoothing of the SN2 topology steps (Dec 5, 2026)

🤖 AI-generated code and analysis, ⚙️ machine-measured; nothing here is TESTED. Continuation of
[REV_GFNFF_RWP3_SN2_2026-12-05.md](REV_GFNFF_RWP3_SN2_2026-12-05.md) (work package RWP3 of
[REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md)). Branch `agent/rwp3b` from `6c59c4f1`, CPU
Release build (`USE_CUDA=OFF`, same CMake options as `release_m`), binary md5 `3b8333a83d7fcab38b6d48019b6f545e`. No default
changed; three opt-in switches. Single points: `-threads 1`, `-cache_topology false`, fresh directory per structure. Scripts and
raw data (not versioned): `_rwp3b/` in the worktree (`scan.py`, `scan_x.py`, `fd.py`, `harness.py`, `ana.py`, `intrinsic_b.py`,
`arms/E_*.json`, `res/`). Energies kcal/mol; n = structures, reactions or TS as stated. GFN2 is a path shape, not a reference.

## 0. Briefing

- **Part 0 (single-atom rule), ready for the operator's decision:** `-gfnff.rev_frag_soft_skip_single_atoms true` changes 2 of
  2972 harness structures (Cl2-, He2+); G21EA 590.26 -> 588.51 (n = 25), SIE4x4 296.28 -> 295.54 (n = 16), every other set,
  the 4 BH76 SN2 TS and the sugar ranking bitwise unchanged; FD gate passes. Exactly the RWP3 prediction.
- **Part 1, negative for the acceptance criteria:** the new opt-in `frag_charge_window_bonds` makes the SN2 surface
  continuous (FD gate 1e-8 Eh/A inside the window, largest neighbour jump at 0.005 A spacing 0.6 (Cl) / 2.9 (F)), but the
  gap between the one-group and the split description does not disappear, it becomes a ramp, and the merged (overbound)
  description leaks into the BH76 TS geometries: mean |I| 10.96 -> 59.2 (n = 4 TS, 8 values), BH76 MAD 27.64 -> 34.22
  (rule B violated). Not recommended for any preset.
- **Why smoothing alone cannot reach the goal:** the steps are energy differences between two complete topological
  descriptions at the same geometry (Cl 26.9 / 17.0, F 96.4 / 63.0, Br 38.9 / 25.9, I 23.6 / 16.1), while GFN2 changes by
  < 5. Any C1/C2 blend keeps the height and only spreads it; the B1s TS values are good because c0 = 1 was calibrated in the
  split "3/4" regime between the two steps. Next option: section 4.

## 1. Part 0: no soft contact between two single-atom groups

Code: `buildFragSoftCoupling()` counts the atoms per constraint group and skips a contact whose two groups are both one
atom (PARAM `rev_frag_soft_skip_single_atoms`, Bool, default false = fallback). The GPU hybrid reads the soft contacts from the
host instance (`fragSoftTransferEnergy/Gradient`), so the rule acts there as well; not run on a GPU.

| set (n) | B1s | B1s + rule | gfnff (Gp) |
|---|---|---|---|
| G21EA (25), open set | 590.26 | 588.51 | 587.04 |
| SIE4x4 (16), open set | 296.28 | 295.54 | 293.37 |
| BH76 (76), RC21 (21), PArel (20), AHB21 (21) | unchanged | unchanged | |
| sugar Spearman train/test (174/171) | 0.686/0.414 | 0.686/0.414 | |

Changed structures (2972-structure harness = GMTKN55 2442 + MOR41 95 + S30L-CI 90 + sugar 345): `G21EA/EA_25` (Cl2-,
dE = -43.77) and `SIE4x4/he2+_1.0` (dE = -164.80); 2970 bitwise. FD gate (h = 1e-4 A, all 3N, `-dump_gradient` against
central differences of separate `-sp` runs): Cl2- 6.7e-9, He2+ 3.6e-8, `clch3clts` 2.5e-8 Eh/A. G21EA stays +0.77 above b0
(588.51 vs 587.74, other B1s items); whether rule B applies to the open sets is the operator's decision (RWP3 section 6).

## 2. Part 1: reproduction and the candidate

**Reproduction** (`scan.py`, `release_m`, 0.025 A grid): identical to RWP3 to 0.01 kcal/mol. Steps: Cl A +26.85 at
2.200 -> 2.225, B +16.98 at 2.350 -> 2.375; F A +96.42 at 1.750 -> 1.775, B +63.00 at 1.925 -> 1.950. Existing window
(`frag_charge_s_max 1.4`, scope all): new jumps -21.44 (Cl, 2.275 -> 2.300) and +41.51 (F, 1.825 -> 1.850), step B for F
+11.9 left.

**Cause of the window's new jumps** (bond dump of the variants): the merged corner variant at s > 1 has no pass-1 C-X bond and
gets both back in pass 2 only while the half charge (-0.5) widens the radius (`rqshrink` 0.23 x qa); where that fails the bond
list drops 5 -> 3. Step B is the same mechanism in the split variants (charge -1, pass-2 bond lost at thr2 ~ 1.07 x thr1
(Cl), ~1.10 x (F)). The pass-1 threshold of the window and the charge-dependent pass-2 decisions are two independent sets of
discrete cuts.

**Candidate (built, opt-in): `frag_charge_window_bonds`** (with `frag_charge_s_max > 1`):
- every atom pair inside the window [1, s_max] (s = r / pass-1 threshold) is its own blended contact (lambda_p = L(s_p),
  smootherstep, C2); with one window pair per fragment pair the corner weights equal the existing per-fragment-pair ones;
- each corner fixes the bond membership of the window pairs in both q-loop passes (merged = bonded, separated = never
  bonded); new `GFNFF::setBondMembershipOverride()`, applied at the end of `perceiveGeometricBonds()`; the variant key carries
  the membership; the master's free evaluation is not reused as a corner while window pairs exist;
- new scope value `frag_charge_window_scope heavy` (no H, no metal end; the soft-pair rule), so a hydrogen bond or cation
  contact never opens the window;
- GPU: any window contact is the existing counted CPU fallback (`fp.window_contacts > 0`); react mode: not active.

| d C-Cl (A) | 2.200 | 2.225 | 2.275 | 2.300 | 2.325 | 2.375 | 2.450 | max jump (0.025 A) |
|---|---|---|---|---|---|---|---|---|
| B1s | -9.8 | +17.1 | +15.1 | +14.6 | +14.2 | +31.1 | +28.5 | 26.85 |
| window 1.3 heavy, no bonds | -9.8 | -11.9 | -14.6 | -35.0 | -33.0 | -27.4 | -16.2 | 20.45 |
| **window 1.3 heavy + bonds** | -9.8 | -11.9 | -14.6 | -14.9 | -14.4 | -10.7 | -1.8 | **3.07** |
| GFN2 | -2.6 | -2.6 | -1.9 | -1.3 | -0.5 | +1.5 | +5.3 | 1.36 |

| d C-F (A) | 1.750 | 1.775 | 1.825 | 1.850 | 1.900 | 1.950 | 2.050 | max jump (0.025 A) |
|---|---|---|---|---|---|---|---|---|
| B1s | -9.1 | +87.3 | +85.8 | +85.9 | +85.8 | +148.5 | +141.3 | 96.42 |
| window 1.3 heavy, no bonds | -9.1 | -12.1 | -11.0 | +31.0 | +38.7 | +67.3 | +103.2 | 41.93 |
| **window 1.3 heavy + bonds** | -9.1 | -12.1 | -10.6 | -5.6 | +12.3 | +37.4 | +91.4 | **14.05** |
| GFN2 | -2.6 | -3.3 | -3.9 | -3.8 | -2.8 | -1.0 | +4.3 | 1.50 |

- Continuity: on a 0.005 A grid the largest neighbour difference is 0.62 (Cl) and 2.85 (F), i.e. it scales with the grid;
  the remaining "14" on the 0.025 A grid is the slope of the F ramp (max 570 kcal/mol/A), not a step. Goal "each step <= 10"
  met for Cl on any grid; for F only as a smooth ramp of +100 over ~0.3 A.
- FD gate (h = 1e-4 A, all 3N) on frames inside the window: Cl 2.30 / 2.35 A 1.2e-8 / 1.3e-8, F 1.85 / 1.90 A 8.9e-9 /
  4.6e-8 Eh/A (max |g| up to 0.36 Eh/A).
- s_max 1.2 instead of 1.3: Cl max jump 5.2, F 22.3 (narrower ramp).

**Acceptance measurements** (all 2972 structures per arm; neutral structures bitwise by construction, confirmed):

| arm | mean abs I (8 values, 4 TS) | BH76 SN2 MAD (16) | F/F, Cl/Cl, F/Cl, OH/F (I, separated) | changed structures |
|---|---|---|---|---|
| B1s | 10.96 | 34.21 | -17.2, -0.7, +11.0, -8.7 | - |
| window 1.3 heavy, no bonds | 75.68 | 75.97 | -114.1, -48.2, -29.8, -100.7 | |
| window 1.3 heavy + bonds | **59.16** | 65.48 | -113.7, -29.4, -24.0, -59.4 | 15 |
| window 1.2 heavy + bonds | 51.37 | 62.75 | -106.9, -25.1, +8.0, -59.2 | |

- Rules (window 1.3 + bonds against B1s / Gp, 52 closed sets): BH76 27.64 -> 34.22 (n = 76, **rule B violated**); BH76RC
  47.03 -> 47.00, RC21 26.84 -> 25.36, PArel 27.81 -> 18.38, AHB21 8.751 -> 8.747; open sets G21EA 590.26 -> 592.39, SIE4x4
  296.28 -> 298.97; sugar 0.686/0.414 unchanged. Mean set MAD (52) 27.663 -> 27.579.
- Structures with a heavy-atom contact in the window (all 15 changed, all charged; dE vs B1s): BH76 `fch3fts` -96.6,
  `hoch3fts` -50.7, `fch3clts` -35.0, `clch3clts` -28.7, `hoch3fcomp1` -0.9; PArel `h2s2o72` -108.8, `c2h2f41` -79.8; RC21
  `5e` -52.5; G21EA `EA_25` -53.1; SIE4x4 `he2+_1.0` -100.6, `h2o2+_1.0` -47.7, `he2+_1.25` -7.7, `nh32+_1.0` -2.2; AHB21
  `2` -0.07, `21` < 0.01. Equilibrium geometries without such a contact: bitwise (2957 of 2972).
- Switch off: B1s and gfnff (`inversion_sort_xtb false`) of this binary are bitwise identical to `release_m` on all 2972
  structures (0 differ); `check_gfnff_fallbacks.py` passes (343 fallbacks).

**Reading:** the merged (one-group, both C-X bonded) description is overbound at TS distances by ~25 (Cl) to ~95 (F); a
window on the far side of the pass-1 cut gives it weight at the BH76 TS (s = 1.03-1.05) and pulls every SN2 TS down. The
term split of RWP3 (step A, Cl: Coulomb +51.4, transfer +24.6, Bond -38.0, Angle -13.8) says the overbinding is the
unrestricted charge delocalisation of the one-group EEQ, partly offset by bonded strain.

## 3. Other leaving groups (Br-, I-), no reference data

`scan_x.py`: [X-CH3-X]- with the CH3 of `clch3clts`, both C-X = d. GFN-FF and GFN2 parameters exist for Br and I; no TS
reference exists locally (none invented). GFN2 symmetric-stretch minimum as rough TS distance:

| X | step A (d, height) | step B (d, height) | regime 3/4 | GFN2 minimum | regime there |
|---|---|---|---|---|---|
| Cl | 2.200 -> 2.225, +26.9 | 2.350 -> 2.375, +17.0 | 2.225-2.350 | 2.200 (BH76 TS 2.32) | 5/5, 0.025 A before A |
| Br | 2.400 -> 2.425, +38.9 | 2.550 -> 2.575, +25.9 | 2.425-2.550 | 2.425 | 3/4, first point after A |
| I | 2.575 -> 2.600, +23.6 | 2.725 -> 2.750, +16.1 | 2.600-2.725 | 2.625 | 3/4 |

- Same topology regime structure for all four halides (two cuts ~0.15 A apart, 3/4 window between). Where the TS lies relative
  to the cuts depends on the TS geometry: for Cl the GFN2 minimum (2.200) and the BH76 geometry (2.32) are on different sides
  of step A; for Br the GFN2 estimate sits within 0.025 A of step A. A TS distance uncertainty of 0.05 A therefore moves the
  B1s barrier by 24-39 kcal/mol for Cl/Br/I and ~96 for F.

## 4. Next option (not built)

- **Plateau-preserving windows**: blend step A on the INNER side of the pass-1 cut (s in [s_lo, 1], merged -> the B1s 3/4
  state with split groups and the pass-2 bond of the charged halide) and step B on the OUTER side of the pass-2 cut (3/4 ->
  3/3). The BH76 TS (s = 1.03-1.05, inside the 3/4 plateau) would keep its B1s energy bitwise and c0 = 1 its calibration;
  needs per-pass membership override and base fragments cut at s_lo. Estimate (not measured): smootherstep peak slope
  1.875 x height / width; with s_lo = 0.9 (width 0.22 A Cl, 0.18 A F) and a 0.2 A outer window, per 0.025 A: Cl A 5.7, B 4.0;
  F A 25.7, B 14.8. Meets <= 10 for Cl/Br/I, not for F; leaves ramps of the full step height (spurious forces up to
  ~1000 kcal/mol/A for F); bridge bonds of charged species stretched beyond 0.9 x threshold would be touched (count open).
- **Closing the gap instead of spreading it** (the physical lever): the one-group regime overbinds because the EEQ
  delocalises the charge without the c0 restriction. A conductance that grows continuously to "one group" at s -> 1
  (c(s) -> infinity) with the split groups kept below the cut would join both sides through the charge model; the
  TS value then depends on c(s), i.e. a new in-sample calibration on the same 4 TS. Hold-out data (RWP3 section 1) remain
  the precondition.

## Not checked

GPU (no CUDA build; Part 0 acts in the host soft route by code reading, the window is a counted CPU fallback by code
reading); react mode (`frag_charge_window_bonds` inactive there); MD with either switch; any SN2 TS beyond the 4 BH76 TS;
Br/I barriers (no reference); hold-out; FD at the exact window edges s = 1 and s = s_max (C2 by construction, not sampled);
memory/time of the per-pair corners for systems with many window pairs (`frag_charge_max_edges` 4 caps them, the rest is
treated as separated, discontinuously).
