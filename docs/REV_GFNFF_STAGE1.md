# rev-gfnff stage 1: continuous bond order, blended repulsion, over-coordination, multi-transition blending

AI-generated (Sep 2026), machine-tested only. Method name `revgfnff` (alias `gfnff-rev`);
`gfnff` is untouched (golden `gfnff_val_*` ctests bit-identical). CPU only. Roadmap:
`docs/REV_GFNFF_ROADMAP.md` WP3; data: `docs/REV_GFNFF_DATA_BASIS.md`.

## Stage 1a: switches and terms (`rev_bond_order.h`, kernels in `ff_workspace_gfnff.cpp`)

All switches have the erf form `b(r) = 1/2 (1 + erf(k (r - R)/R))`, `R = f (rcov_i + rcov_j) fat_i fat_j`
(the react scan's threshold expression). Five of them, with different roles:

| switch | f | k | used for | why |
|---|---|---|---|---|
| term weight `w` | 2.0 | -7.5 | bond well and angle/torsion/inversion damping x the SHIFTED weight `(w - w_join)/(1 - w_join)` (w_join = `rev_bo_form` 0.05); react scan join (w > 0.05) and well removal (w < 0.02) on the raw w | wide, so the Gaussian well keeps its tail; with the shift a pair joins and leaves the lists at exactly zero weight (the raw join cost 1-5 kJ/mol and was the last visible jump) |
| bond order `b2` | 1.4 | -8 | over-coordination sums (topological 1,3 pairs excluded); formation threshold of a 1,3 pair (ring closure, `rev_bo13_form` 0.1) | 1 at the bond, ~0.03 at a heavy-atom 1,3 distance; a fit may soften it |
| repulsion blend, bonded list `b4` | 1.7 | -12 | `b4 E_bonded + (1-b4) E_nonbonded` for pairs in the bond list | 1 - 1e-9 at 1.1x and 0.9993 at 1.38x (the turning point of a hot X-H bond): at 1.5x/-10 the 4.5 % of the huge non-bonded repulsion there blew up 0.5 fs MD; 0.5 at 1.7x where a bond really breaks |
| repulsion blend, non-bonded list `b5` | 1.3 | -12 | the same blend for pairs NOT in the bond list (topological 1,3 excluded) | ~0 at 1,4 and H-bond distances, so nothing leaks at equilibrium; a pair that approaches joins the bond list at 2.3x, where both switches read ~0, so the list move is continuous |
| transition coordinate `c` | 1.6 | -8 | stage 1b: the blend coordinate s of a topology change (below) | plateau (> 0.9) out to 1.4x, so a hot X-H bond does not chatter; 0.02 at 1.9x |

Over-coordination: `E_over,i = p_Z softplus_k(sum_j b2_ij - Val_Z - 0.5)^2`, sigma partners only
(k = 10, p = 0.3 Eh, per-element overrides via the `rev` section of `-gfnff.param_file`).

**Changed Oct 17, 2026 (🤖/⚙️, OverCoord fix "Option A", `test_cases/revgfnff_overcoord/REPORT.md`):** `Val_Z`
above is now `Val_Z + X_i`, the excess-budget cap of the conserving share (STAGE3A 1.3), and pairs with a metal
end no longer enter `sum_j b2_ij`. Switches: `-gfnff.rev_over_budget` (default true; false = bare `Val_Z`) and
`-gfnff.rev_over_metal_pairs` (default false; true = metal pairs counted); both legacy values reproduce the old
energies bitwise. Before, E_over penalised NH4+/H3O+/BF4-/ClO4- at equilibrium (43.7-1174 kcal/mol) and read a
whole binding pocket around Na/Mo as partners (S30L-CI 30_AB +6410 kcal/mol); the "Val = 6 for metals:
effectively no penalty" statement in the FIXED note below did not hold. STAGE3A's "bit-identical at
equilibrium" refers to the share factor only, never to E_over.

**FIXED (Sep 2026, AI/machine-tested): a bare alkali/alkaline-earth cation read as grossly
over-coordinated.** `revValence()` (`gfnff_method.cpp`) gave Li/Na/K (Z=3/11/19) a nominal
valence of 1.0 and Be/Mg/Ca (Z=4/12/20) 2.0 - aimed at simple molecular compounds (LiH, MgO) - and
`revOverP()` falls back to the generic default `p_Z = 0.3 Eh` for any element without its own
override, which these never got (the WP3 fit only ever touched H/C/N/O). Found via GMTKN55 CHB6
(charged H-bond / cation-pi complexes) during the stage-2 kappa_Z fit's dataset check: a bare Li+
sitting non-covalently above a benzene ring accumulates a non-trivial continuous bond order
`b2_ij` to all six ring carbons simultaneously (none of them a real sigma bond), so `sum_j b2_ij`
easily exceeds `Val_Z = 1`, and the term contributed **+4.97 Eh** where the correct total energy
is -1.16 Eh (confirmed against both plain `gfnff`, unaffected, and `xtb --gfnff`, -1.155727 vs
-1.155726 Eh) - the entire ~3000 kcal/mol CHB6 residual on the three cation-pi reactions. Fixed by
letting Z=3/4/11/12/19/20 fall through to the same `default: return 6.0` ("hypervalence-capable
main group and metals: effectively no penalty") every other metal already gets - nothing here was
ever calibrated against alkali/alkaline-earth chemistry either, so nothing was traded away; only
the failure mode is gone. CHB6 (all 6 reactions) MAD 1550.6 -> 47.6 kcal/mol, RMS 2161.3 -> 66.1
(worst single reaction now -145.3, the Li+-benzene case - genuinely hard for any classical force
field, not a bug). `ctest -L gfnff`: same 66/69 as before the fix (the pre-existing
`cli_curcumaopt_07`/`cli_simplemd_18`/`cli_simplemd_20`, unrelated) - plain `gfnff` is untouched
since `revValence()` is only reachable through `-method revgfnff`. See
`test_cases/revgfnff/_log/WORK_STATUS.md` package 15.

**Why the switches were softened (Sep 12, 2026).** The first version used `b2` at 1.3x/-16 for
the repulsion blend and E_over. Every `revgfnff` MD run then exploded within 1 ps (T = 1e9 K),
also with a static topology, while `gfnff` on the same input was fine and dt = 0.25 fs cured it.
That is an integrator instability, not a bookkeeping error: a hot H2 at 3000 K reaches 1.32-1.38x
its covalent sum, i.e. the centre of that switch, so at every outer turning point 60 % of the
non-bonded repulsion and the E_over slope switched on with curvatures of 10-20 Eh/Bohr^2 (the H2
bond itself: 0.37). Turning single terms off made it worse (they partly cancel). Repulsion blend
and E_over now run on 1.4x/-8 (curvature 4x the H2 bond instead of 20x). That is still marginal
at 0.5 fs (T spikes to 30 kK on 2 H2 / N2+3H2 even with a static topology), so **`revgfnff` runs
at dt = 0.25 fs**; there all three demo systems stay at their thermostat temperature.

**X-H stability at 0.5 fs (Sep 12, 2026, second pass).** With the switches above a static
`revgfnff` topology is stable at 0.5 fs (2 H2 3.8 kK, N2 + 3 H2 3.7 kK, was 1e9). Reactive runs
at 0.5 fs still blow up occasionally (1 of 3 runs on 2 H2 and on the 4 H square): a
re-parametrisation of several hundred kJ/mol crossed within one step catapults a hydrogen,
which then crosses other windows in one step. Tried and measured: a softer transition switch
(k = -5) is LESS stable (more overlapping transitions); a softer E_over (softplus k = 5) leaks
0.3 kcal/mol at equilibrium and makes the 4 H square explode; forcing a two-coordinate H to
hyb = 0 (no sp-sp well doubling) makes the jumps larger because the angle term at that H then
takes a tetrahedral theta0 - the consistent treatment is stage 3. What did help: every
transition window starts at the coordinate the scan actually saw (s = 0 by construction even
when c moved 0.15 in one step) and s is a smoothstep in the window (C1 at both ends). So
`revgfnff` MD was capped at **dt = 0.25 fs** (`-md.rev_dt_cap`, plain-printed warning + clamp, 0
disables); since Oct 18, 2026 the cap is react-only and temperature dependent, see
"Time-step cap (option B)" below.

> **Time-scale note (Sep 2026).** Every "fs" on this page predates the MD time-step unit fix
> (`CurcumaUnit::Constants::MD_TIME_UNIT_FS`, `AIChangelog`), so it must be multiplied by
> **1.9516144** to read what was actually integrated: the cap's 0.25 was really 0.488 fs and the
> "0.5 fs with the cap off" runs were 0.976 fs. The **PARAM value was not changed**, so the cap
> now clamps to a genuine 0.25 fs — a real tightening by that factor, and every stability number
> below is therefore conservative. Re-measured tail statistics at true fs:
> `docs/REV_GFNFF_STAGE3A.md` section 2.2.

Final numbers (3 x 3 runs): at 0.25 fs 2 H2 78-97 % of the jumps below 1 kJ/mol and
100 % below 5 (max 1-3), N2 + 3 H2 96-99 % below 1, 99-100 % below 5 (max 4, one run 43); at 0.5 fs
with the cap off 2 H2 and N2 + 3 H2 no longer explode (T_max 9.7-12.5 / 3.7-6.3 kK) but only
80-93 % of the jumps stay below 5 kJ/mol, and the 4 H square still blows up in 1 of 3 runs.

### Time-step cap (option B, Oct 18, 2026, 🤖 AI-generated, ⚙️ machine-tested)

`SimpleMD::ApplyRevTimeStepCap()` (`src/capabilities/simplemd.cpp`) clamps the step only for `-method revgfnff`
with `topology_mode react` (read from the energy-calculator config, `gfnff` scope wins, unset = `constant`).
T_ref = max(`temperature`, `initial_temperature`, `temp_schedule` targets, `temp_regions` temperatures and targets).
Cap `-md.rev_dt_cap` **0.125 fs** for T_ref <= `-md.rev_dt_cap_hot_threshold` (1000 K), else `-md.rev_dt_cap_hot`
**0.03125 fs**; `-md.rev_dt_cap 0` removes both; a step at or below the cap is kept; the clamp prints a WARNING
(method, mode, T_ref, requested/used step) and one NOTE line. `constant` (the revgfnff default) is not capped.
Basis: `test_cases/revgfnff_gradient_defects/dtcap/REPORT.md` (1617 runs, NVE 5 ps / CSVR 10 ps, n=3-6, <= 24 atoms,
criterion fixed before the data: mean |dEtot/dt| <= max(3 S(0.03125), 2e-5 Eh/ps)):
- `constant`: 0.5 fs passes every NVE cell up to 2000 K (12 cells incl. caffeine); 7000 K H2 bath needs 0.25.
- react: 0.25 fs passes in no cell with topology events (water hexamer 300-2000 K, methanol dimer 2000 K, caffeine
  300 K collapse in 2/3 runs, H2 bath); 0.125 fs holds up to 1000 K (C1 window), methanol dimer 2000 K NVE needs 0.03125.
- Options: (A) 0.03125 everywhere, cost x7.9 against 0.25; (B) 0.125 up to 1000 K / 0.03125 above, x2.0 / x7.9;
  (C) the existing 0.0625 advisory as cap, x4.0 (fails only methanol dimer 2000 K, 4.0e-5). Operator chose **B**.
- Caffeine in react is defective at any dt (1,3 ring pairs formed/demoted ~1.7 rebuilds per step from t = 0,
  collapse at 1000/2000 K); open (item 5j, `TODO.md` "react-Koffein defekt"). Events at high temperature may need smaller steps.
- Tested: `cli_simplemd_21_gfnff_rev_dt_cap` (methane, six cases, effective step from the MD table). Not tested:
  `temp_regions` (code reading only), GPU, restart (a restart file's `dT` overrides the cap as before).
- Changed tests: 16, 17, 20 and the 18 INFO arm request 0.25 fs above 1000 K and now run at 0.03125 fs (they pass,
  their calibration notes refer to 0.25); 19 requests 0.125 fs in every arm (react arms were clamped, static not).

## Stage 1b: multi-transition blending over topology corners

The discontinuity of the reactive mode is not the well of the pair that changes (that is ~5
kJ/mol at w = 0.05) but the **re-selected parameters of the neighbours** (an H with two partners
is perceived sp and its H-H bond takes `bsmat[1][1] = 1.98` instead of 1.00; a nitrogen going sp
-> sp2 swaps the N-N bond strength). Stage 1b makes every topology change a continuous blend:

- A **transition** t is a pair (i, j) forming or breaking, with a coordinate `s_t in [0, 1]`
  (smoothstep) over a window of the transition switch: formation from the coordinate seen at
  detection (at least `rev_tr_begin` 0.02) to `rev_tr_end` 0.8, break from the coordinate seen
  (at most `rev_tr_prebreak` 0.5) to 0.02; a formed bond "sticks", so it does not chatter; a
  1,3 ring closure runs on `b2: 0.1 -> 0.9`.
- Up to `rev_max_transitions` (4) transitions run at once; the force field is evaluated on every
  **corner** of the topology hypercube (2^k complete parameter sets: bonded and non-bonded lists,
  Coulomb self-energy, e0, and an own EEQ solve per corner per step) and blended,
  `E = sum_b W_b E_b`, `W_b = prod_t (b_t ? s_t : 1 - s_t)`, with the gradient
  `sum_b W_b grad E_b + sum_t (dE/ds_t) (ds_t/dr_t) r_t`. Each corner is an `FFWorkspace::TopologyState`
  swapped into the evaluation slot in O(1) (`swapState`), so no kernel knows about the blend.
- The **well of a transition pair is in every corner** (a forming pair's Bond entry is copied
  into the corners without the bond, a broken bond's entry stays as a *fading well* until
  w < 0.02), so the blend only carries the re-parametrisation. Wells of in-flight formations are
  also appended to corners generated later (`appendFadingWells`).
- Ends: `s = 1` completes (keep the corners with the bit set), `s = 0` plus hysteresis reverts
  (`rev_tr_revert` 0.75 for a break; w < 0.025 for a formation). Both are exactly continuous
  (measured 0.0 kJ/mol). When a fifth event arrives the transition closest to either end is
  snapped there (measured, reported as `promote`/`demote`).
- The 1,3 test of the scan uses only **settled** bonds (transitions below s = 0.5 do not count),
  otherwise a pre-bond at w = 0.05 turns a third atom's ordinary well join into a "ring closure"
  that waits for the tight switch and then joins with the full well.
- The scan never holds a formation back (a delayed well join *is* the hard swap); a demoted
  formation restarts at once (`rev_demote_cooldown` 0).

Everything is switchable: `rev_blend false` gives stage 1a (measured for comparison).

### Fading-well weight (`rev_fading_well_weight`, Oct 17, 2026, 🤖 AI-generated, ⚙️ machine-tested)

Evidence: `test_cases/revgfnff_pw_md/5c/` (REPORT_5c.md, verify/STATUS.md; untracked).

- **Cause** of the geminal H-H bond at 1.5 A and beyond in react MD: the fading well of a broken bond was
  not weighted by w in the new well form (`ff_workspace_gfnff.cpp` `calcBonds()`:
  `energy = new_form ? well : well * w;`), and the scan's `fading_drop` (`gfnff_method.cpp`) only
  removed the pair from `m_rev_fading`, so the copy stayed in the slot bond list until the next
  unrelated rebuild (an H-H well of -270 kJ/mol at 1.6 A, -50 at 2.7 A).
- **Fix** (default `true`; `false` = legacy, bit-identical to the previous binary): fading wells
  (`Bond::rev_fading`) are multiplied by w in every well form, gradient as in the Gauss branch;
  `removeOrphanFadingWells()` regenerates the slot list at ntr 0 when it carries a dropped fading well.
  The regeneration re-perceives the topology at the current geometry and can re-parametrise unchanged
  neighbours without an event (Nov 19, 2026, +362 kJ/mol); opt-in `rev_fading_remove_in_place` erases the
  copy in place instead: [REV_GFNFF_FADING_REMOVAL_2026-11-19.md](REV_GFNFF_FADING_REMOVAL_2026-11-19.md).
- **Measured** (8 small systems x 1000/2000/3000 K x 6 replicates, dt 0.125 fs, 20 ps): persistent
  geminal H-H 8/144 runs -> 0/144; geminal H-H at H...H >= 1.3 A at some point 30/144 in the base;
  NH3 3000 K Epot_min -330/-333 kJ/mol before the fix. Single points and plain `gfnff` unchanged
  (2647/2647 bit-identical).
- **Not solved**: with the non-default A1 setting the fix gives 4/6 explosions on NH3-H2O (2000 K,
  mechanism open); on the return path 1.2-1.4 A the bond term stays 125-289 kJ/mol too high in both
  settings, and the fix makes 1.3-1.4 A worse (better from 1.5 A).
- **Gradient**: the fading branch is exact (Richardson 1e-9, 226 frames; fix/legacy error ratio max
  2.54); the pre-registered criterion max |analytic - FD| <= 5e-5 Eh/A was missed (2.6e-4) because of
  two base defects present in both settings: an h-independent error on the CH4 carbon (1.2e-5 to
  2.6e-4 Eh/A) and a kink at the start of the blend window (linear in h, 4.2e-3 at h = 0.001). The
  operator relaxed the criterion for these two defects (Oct 17, 2026). `cli_simplemd_18` slope
  +1.54e-4 Eh/ps against +1.05e-4 legacy, paired difference over 18 temperatures within 2 SE.

### EEQ sync in react mode (`rev_react_eeq_sync`, Oct 18, 2026, 🤖 AI-generated, ⚙️ machine-tested)

Evidence: `test_cases/revgfnff_gradient_defects/` (REPORT.md, c2/STATUS.md; untracked).

- **Cause** of the h-independent gradient error on the CH4 carbon (up to 2.6e-4 Eh/A, Coulomb term):
  `prepareCNAndEEQ()` took the Phase-2 EEQ inputs (Phase-1 charges, hybridisation, alpeeq, fragments) from
  `getCachedTopology()`, which in react mode re-derives the hybridisation from the geometry at every 0.5 Bohr full
  update (a CH3 radical flips sp2/sp3), while the workspace keeps the parameter set of the last rebuild. The
  charges then minimise a different EEQ functional than the Coulomb term evaluates (Hellmann-Feynman broken).
- **Fix** (default `true`; `false` = legacy, bit-identical: 5/5 react MD tables CH4/NH3/H2 bath): the slot's EEQ
  inputs are captured whenever its parameter set is generated (`syncReactSlotEEQ()`, `m_react_slot_eeq`) and used
  by the per-step solve. eeq charge model only; the sqe path is unchanged.
- **Measured**: real FD plateau frames (CH4 3000 K, 4 trajectories, 7684 frames, h 0.004..0.00025 A) 93 -> 21,
  at ntr = 0 74 -> 5; single points 2647/2647 unchanged (`gfnff`, `revgfnff -sp`); `cli_simplemd_18` unchanged
  (H2 bath, +1.5392e-4 Eh/ps). React trajectories with CH3 events change: CH4 3000 K CSVR rebuild mean 384 -> 469
  (n = 6, mixed sign per pair), NH3/H2O identical.
- **Open**: worst residual 1.3e-4 Eh/A (CH3 + H, Coulomb, cache inputs = slot inputs); candidate `calculateDxi()`
  re-detecting the hybridisation inside the solver. GPU and charged systems not checked.

### C2 blend window (`rev_window_c2`, opt-in, Oct 18, 2026, 🤖 AI-generated, ⚙️ machine-tested)

The window function s = 3u^2 - 2u^3 (`FFWorkspace::updateTransitions()`) is C1: the curvature jumps by
6 D (du/dx)^2 at every window entry (4.7 Eh/Bohr^2 in the 12-H2 bath, ~13x the H2 force constant).
`-gfnff.rev_window_c2 true` uses the quintic s = 6u^5 - 15u^4 + 10u^3 (C2, same window widths). **Default false**
(cubic, bit-identical to the state before); operator decision Oct 18, 2026: adopted as opt-in. Data, rules and
patch: `test_cases/revgfnff_gradient_defects/c2/`, `c2b/REPORT.md`, `dtcap/REPORT.md` (untracked; <= 24 atoms).
- **Single points**: unchanged with both values (2647/2647 `gfnff` and `revgfnff -sp`); s acts only inside react
  transitions. FD at s = 0 falls with h^2 (closest frame 1.2e-3 -> 1.1e-6 over h 0.004 -> 0.00025; C1 linear).
- **Better with C2**: residual NVE drift in the H2 bath at small dt vanishes (dt 0.03125 fs 3.75e-4 -> 4.5e-5
  Eh/ps; dt 0.0078 fs 3.3e-5 -> 1.0e-6, n = 6); test-18 point paired -1.51e-4 +- 4.0e-5 Eh/ps (n = 18). At
  dt 0.125 fs C2 reaches the dt-converged rebuild rate (CH4 107 %, bath 106 %), C1 does not (23 %); the earlier
  "+47..+174 % events" rested on that under-resolved C1 count. At dt 0.25 both arms see 4-13 % of it.
- **Worse with C2**: H2 bath NVE at dt 0.125 fs drifts more (3.3e-2 vs 8.0e-3 Eh/ps, 6/6 near-identical reps);
  CSVR rattling +4.7 +- 2.1 percentage points (2.3 SE; pooled +2.2 +- 1.6, n = 70).
- **Unchanged**: at converged dt 98 % of the events are formation/revert rattling of one geminal H-H pair in both
  arms (a model property, not C2 noise); the react dt cap choice for w6/meoh2 <= 2000 K is the same.
- **Why default off**: the bath at dt 0.125 drifts more, CSVR rattling rises, and nh3 (SD ~ 100 rebuilds/ps),
  larger, charged and open-shell systems, pair_validity, sqe charges and GPU are not measured.

## Formation criterion: which switch joins a new bond (`rev_form_switch`, Sep 12, 2026)

Until Sep 12, 2026 a non-bonded pair joined the bond list once the **wide term-weight switch**
(`rev_bo_center` 2.0, width -7.5) rose above `rev_bo_form` = 0.05. That switch crosses 0.05 at
**2.31x the covalent sum**, which is inside hydrogen-bond and van-der-Waals contact range, so the
criterion joined contacts that are not bonds. Measured on the Cs water dimer (O-O 2.910 A, donor
H...O 1.952 A), `revgfnff -gfnff.topology_mode react`, 300 K, 1 ps, dt 0.25 fs, no thermostat:

| switch at | H...O 1.952 A (1.954x) | O...O 2.910 A (2.185x) | value at a bond (0.96x) |
|---|---:|---:|---:|
| wide term weight `rev_bo_*` (2.0/-7.5) | **0.5956** | **0.1631** | 1.000000 |
| narrow bond order `rev_bo2_*` (1.4/-6) | **3.9e-04** | **9.7e-07** | 0.9961 |

The wide switch reads the hydrogen bond as 60 % of a bond: both contacts joined at t = 0 and the
run produced **18 formations / 15 breaks / 33 rebuilds per ps** on a molecule that does not react,
with a mean Epot **4.03 kcal/mol below** the same run in static topology. The narrow switch reads
3.9e-04 there - a factor 260 below even a 0.1 threshold.

**Default since Sep 12, 2026: `rev_form_switch = order`** - a fresh pair joins once its NARROW bond
order exceeds `rev_bo2_form` (0.1, crossing at **1.611x** the covalent sum). Three independent
radii coincide there, which is why 0.1 was chosen rather than a tighter or looser value:

- the non-rev react mode has formed at `react_form_factor` = **1.6x** since it existed (tests 13-15),
- a bond starts **breaking** at transition coordinate 0.5, which is exactly **1.600x**, so formation
  and break are now symmetric about the same radius,
- it is the value `rev_bo13_form` already uses for a 1,3 ring closure on the same switch.

The result is insensitive to the exact number: 0.02 (1.739x) and 0.05 (1.671x) also give zero
formations on the water dimer, as does the default up to 800 K.

Two things follow from joining at a radius where the well is no longer ~0, and both are part of the
mode rather than of the threshold:

1. **The transition runs on the narrow switch too** (`tr.tight`, as a 1,3 closure always has),
   window `rev_bo2_form` -> 0.9, i.e. 1.611x -> 1.189x. On the wider bo3 coordinate the join would
   already sit at c = 0.47 against a window end of 0.8 - 0.06x the covalent sum for H-H, and the FD
   gradient of an active transition degraded to 6.9e-04 Eh/A there (2.1e-05 with the narrow window).
2. **The forming pair's own well is not copied into the old corners** (`RevTransition::well_blend`):
   at 1.611x the wide term weight is already 0.982, so copying it would switch the full well on at
   the event - which is exactly the non-rev hard swap (measured |dE_jump| up to 0.158 Eh on the H4
   test). With the well left to the blend the event is energy-neutral by construction (s = 0).
   A **fading well** is exempt: it re-forms on the bo3 coordinate and is already in every corner,
   so it keeps the old treatment (dropping it on a revert cost +190 kJ/mol until that was fixed).

`-gfnff.rev_form_switch weight` restores the previous behaviour bit-for-bit (verified: water dimer
18/15/33 and H4 94/94/240 with identical jump statistics).

Measured effect, 4 free H atoms, 6000 K, wall 2.5 A, dt 0.25 fs, 5 ps, `revgfnff`:

| | formations | rebuilds | median \|dE_jump\| | max \|dE_jump\| |
|---|---:|---:|---:|---:|
| `weight` (previous) | 94 | 240 | 0.00 Eh | 0.0335 Eh |
| `order` (new default) | 17 | 50 | 0.00 Eh | **3e-05 Eh** |

## Measured (dt = 0.25 fs, 2-5 ps, CSVR, spherical wall; `scripts/revgfnff_jump_stats.py`)

Per-event jump `dE_jump` = E(after) - E(before) at the same geometry at every topology event,
split per term (`REACT jump terms`, verbosity 3):

| run | median abs dE_jump [kJ/mol] | share < 1 kJ/mol | share < 5 | max |
|---|---:|---:|---:|---:|
| 2 H2, 3000 K, no blend (stage 1a) | 20.5 | 0.38 | 0.45 | 1657 |
| 2 H2, 3000 K, stage 1b | 0.4 | 0.33-0.62 | 0.90-1.00 | 5-8 |
| 4 H, 2000 K, no blend | 79 | 0.18 | 0.29 | 413 |
| 4 H, 2000 K, stage 1b | 0.1 | 0.40-0.43 | 0.77-0.88 | 93 (start artefact, below) |
| N2 + 3 H2, 3500 K, no blend | 192 | 0.02 | 0.12 | 1020 |
| N2 + 3 H2, 3500 K, stage 1b | 0.1 | 0.89-0.98 | 0.98-1.00 | 4-9 |

Ranges are three runs at 0.95/1.0/1.05 of the temperature (at the time `-md.seed` did not change
the initial velocities, so the temperature was the only cheap lever for statistics; since the merge
of devel/methods on 2026-10-31 the seed reaches the velocity draw and seed replicates at a fixed
temperature are possible too; the T-shift ranges stay valid as measured). Temperatures
stay at the thermostat value (2 H2 / N2+3H2: T_max 6-9 / 3.8-4.3 kK). Final numbers (all fixes,
3 x 3 runs): N2 + 3 H2 95-96 % of the jumps below 1 kJ/mol, 99-100 % below 5, max 4-7 kJ/mol;
2 H2 87-90 % below 5, max 6 (one run has no event at all in 2 ps once the repulsion leak that
used to dissociate hot H2 is gone). Completions,
reverts and demotes cost exactly 0.0 kJ/mol; the Coulomb jump of a fragment merge (up to -50
kJ/mol at s = 0 before) is gone because the EEQ is solved per corner.

**Scope of these numbers: diatomics only, and the tail does not transfer.** Every cell above is
2 H2, 4 H or N2 + 3 H2, where a bond event cannot re-parametrise a molecular fragment. The full
polyatomic baseline is now measured (5 systems spanning C-O / C-N / C-C / N-N / O-O bonds,
1000/2000/3000 K, 3 start frames each, 5 ps, 11527 rebuilds; full tables in
`test_cases/revgfnff/_log/POLY_JUMP_BASELINE.md`):

| | n | median | max | < 1 kJ | < 5 kJ |
|---|---:|---:|---:|---:|---:|
| polyatomic, all (order criterion) | 11527 | 0.00 | **423.5** | 0.966 | 0.986 |
| ... formations only | 5617 | 0.00 | 78.7 | 0.996 | - |
| ... breaks only | 5630 | 0.00 | **423.5** | 0.934 | 0.974 |
| diatomic (cells above, 12 runs, older binary) | - | 0.0-0.4 | 0.7-45.3 | - | - |

So the **bulk matches** (median 0.00 kJ/mol, 96.6 % below 1) and the **tail is ~10x larger**:
423.5 vs 45.3 kJ/mol. The sharp result is that the roughness is almost entirely on the
**break** side - 58 of the 61 events >= 50 kJ/mol are bond breaks, formations are effectively
smooth (3 of 5617 above 50 kJ, 99.6 % below 1), and the three worst events are all H-H breaks in
ethane (3000 K: +423.5 at t = 1849 fs and +394.4 at t = 2011 fs; 2000 K: +310.3), where the bond
term carries +452 kJ/mol and the bonded/non-bonded repulsion partially cancels it. The worst
temperature dependence is equally clear: 1000 K max 2.9, 2000 K max 310.3, 3000 K max 423.5
kJ/mol. **Stage 3 must therefore measure the break side, not the formation side.**

Two earlier numbers in this file were wrong and are superseded: a methanol run reported "median
44.5 / max 69.2 kJ/mol at 1000 K" from **n = 3 events**, which a 5 ps re-measurement over 84
events at the same temperature (median 0.00, max 0.00) shows was unrepresentative - a median from
three events is not a statistic. The class-A bond scans remain valid as *signed* per-term
information (8 polyatomic bonds at -25..-85 kJ/mol per rebuild, the new topology lower, i.e.
spurious heating) but they sample single stretched bonds, not MD event distributions.
`-method revgfnff` without `-gfnff.topology_mode react` produces **zero** rebuilds - the jump
statistics exist only in react mode.

**Remaining tail.** (1) The 4 H square start geometry (1.3 A, all pairs at w = 0.5) begins with
six wells joining at half weight - a property of the test input (seeding the initial topology with
those pairs was tried and rejected: it also seeds their hybridisation). (2) The well join itself at w = 0.05 costs 1-5 kJ/mol
(`rev_bo_form` could go to 0.02 at the price of more candidates); no jump above 40 kJ/mol
remains on 2 H2 and N2 + 3 H2 (3 x 3 runs). (3) Chatter: hot bonds cross `c = 0.5` and come back (100-200 reverts per
3 ps), each cycle two parameter generations and 2^k evaluations; harmless for the energy, a
cost for large systems. (4) The blend force `dE/ds ds/dr` of a re-parametrisation worth
300-600 kJ/mol over a ~0.5 Bohr window is 0.2-0.3 Eh/Bohr; that is what makes dt = 0.25 fs
necessary and what a physically sensible re-parametrisation (an H is never sp; stage 3) will
shrink.

**Stage 2 (split charges) on the same two systems.** `docs/REV_GFNFF_STAGE2.md` repeats this table
for `-gfnff.rev_charge_model sqe` (kappa_H = kappa_N = 0.2 Eh) against an `eeq` baseline of the
same binary and seeds, n = 3 each: both stay inside the numbers above, and the single ~43-45
kJ/mol N2 + 3 H2 outlier that this table records as "one run 43" appears once in three runs for
BOTH charge models.

- **Gradient**: `test_gfnff_rev_fd` (H2 scans, CH4 + H, stretched N2H2, and four react
  sequences walked into their transition windows) agrees with central finite differences to the
  same residual as plain `gfnff`.
- **NVE**: `revgfnff` and `gfnff` drift identically on 2 H2 at 3000 K (2.1e-4 / 8.4e-5 / 5.2e-5
  Eh per ps at dt 0.25 / 0.125 / 0.0625 with no events) - but that drift is LINEAR in dt for
  plain `gfnff` too, unlike the dt^2 scaling Known Issue #28 measured on CH4/H2O/NH3. Not
  root-caused (not a rev issue; the wall is ~0 there). CLI test 18 therefore compares the two.
- **Equilibrium**: caffeine `revgfnff` vs `gfnff`: total **+0.002 kcal/mol** (-4.67273413 vs
  -4.67273707 Eh; over-coordination 2e-6 Eh, bonded repulsion +2e-6). Two leaks were found and
  closed on the way: the torsion weights were taken on the stored quartet's (i,j) and (k,l)
  pairs, which are the 1,3 distances (the outer atoms hang crosswise, i on k and l on j) and
  therefore read 0.5-0.96 at equilibrium, halving the torsion term; and the repulsion blend
  switch (see the table). Cache hazard found doing this: the `.topo.json` cache replayed a
  `gfnff` parameter set for `revgfnff` (and vice versa); the fingerprint now carries the rev
  settings. Also fixed: `-gfnff.rev_*` and `-gfnff.param_file` were ignored in `-sp` runs (the
  gfnff sub-config arrives after construction; `setParameters` now re-reads it).
- Cost: 2^k force evaluations and EEQ solves per step while k transitions are in flight; a
  locality optimisation (only terms touched by a transition differ between corners) is the
  obvious next step for systems beyond the demo size.

## Parameters (all `-gfnff.<name>`, defaults in `gfnff.h`)

`rev_bo_center/width` (2.0/-7.5), `rev_bo2_center/width` (1.4/-6), `rev_bo3_center/width`
(1.6/-8), `rev_bo4_center/width` (1.7/-12), `rev_bo5_center/width` (1.3/-12), `-md.rev_dt_cap` (0.125 fs, react only; `-md.rev_dt_cap_hot` 0.03125 above `-md.rev_dt_cap_hot_threshold` 1000 K), `rev_bo_form/break` (0.05/0.02), `rev_tr_begin/end/prebreak/revert`
(0.02/0.8/0.5/0.75), `rev_bo13_form` (0.1), `rev_form_switch` (order), `rev_bo2_form` (0.1), `rev_max_transitions` (4), `rev_demote_cooldown`
(0), `rev_blend` (true), `rev_over_p/k/shift`. Diagnostics: `CURCUMA_REACTSCAN=1` prints every
stretched bond and every candidate pair per scan (call, r, w, c, fading/1,3/in-transition
flags); verbosity 3 prints the per-term jump of every event.
