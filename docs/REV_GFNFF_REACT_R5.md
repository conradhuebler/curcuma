# revgfnff react, stage R5: local parameter regeneration (profile, locality, design, spike), Dec 5, 2026

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACT_R5_CHECK` by `-gfnff.dev_react_r5_check`, `CURCUMA_REACT_R5_DIFF` by `-gfnff.dev_react_r5_diff`, `CURCUMA_REACT_R5_PROF` by `-gfnff.dev_react_r5_prof`.

🤖 AI-generated, ⚙️ machine-tested (CPU Release build, `USE_CUDA=OFF`, 1 thread), **not** human production tested.
Operator decision of Dec 5, 2026: stage R5 of [REV_GFNFF_REACT_GPU.md](REV_GFNFF_REACT_GPU.md) (section 6) as planning and
spike work, nothing as default. Branch `agent/react-r5` on 99102bbd. Scripts and logs: `release/r5test/` of that worktree
(`run_md.sh`, `runjob.sh`, `cmp.py`, `prof_sum.py`, `diff_sum.py`, `sp_static.sh`).

## 1. Result in brief

- **A local (incremental) regeneration cannot be bitwise equal to the full one.** One bond change alters the Phase-1
  charges q_a of almost every atom (section 3), and q_a enters every bonded term, the D4 zeta, the repulsion exponents and
  the H-bond charges; in addition the full regeneration re-derives every geometry-dependent parameter (bond r0 from the
  current CN, angle r0, torsion V, inversion fc) at the current geometry. A neighbourhood update therefore keeps
  parameters the full regeneration would change: it is a model change, not an optimisation. `react_incremental_params`
  was **not** built.
- **Where the time goes** (section 2): in event-rich runs 41-77 % of the call time is react bookkeeping. Of that, about
  half is parameter generation (2^k sets per event, each a complete topology perception in two q-loop passes plus all
  lists) and the other half the two dE_jump diagnostic energies per begin and per finish (each a full blended evaluation
  of all corners with one EEQ solve per corner). The corner loop of the normal calls is the rest.
- **Spike built instead** (section 5): the smallest result-identical part with the largest gain is in the corner loop:
  corners whose blend weight is exactly zero (a transition at s = 0 or s = 1) are not evaluated. Opt-in PARAM
  `-gfnff.react_skip_zero_weight_corners` (default false). Plus the profile instrumentation (`CURCUMA_REACT_R5_PROF=1`),
  the locality measurement (`CURCUMA_REACT_R5_DIFF=1`) and the bitwise check (`CURCUMA_REACT_R5_CHECK=1`), all without
  effect on the numbers.

## 2. Profile of event-rich runs

`CURCUMA_REACT_R5_PROF=1`, revgfnff react, csvr 10 fs, seed 42, dt 0.25 fs, `rev_dt_cap 0`, `disp_c6_fused false`,
1 thread, 1 ps = 4001 calls, n = 1 per system, up to 4 jobs in parallel on a 32-core machine. Seconds summed over the run;
"sets" counts every generated parameter set (corners, slot, revert regeneration).

| system | N | T (K) | wall (s) | begins | react bookkeeping | param sets (ms/set) | topology / HB-XB detect / D4 pairs / rest (s) | dE_jump energies | corner loop of the calls |
|---|---:|---:|---:|---:|---|---|---|---:|---:|
| urea/water | 197 | 1500 | 120.9 | 326 | 49.2 s (41 %) | 1999 (11.9) | 9.3 / 7.9 / 4.1 / 2.6 | 23.9 s | 63.4 s (53 %) |
| pep20 | 309 | 1500 | 1186.7 | 2889 | 914.1 s (77 %) | 25859 (18.8) | 251.9 / 64.7 / 74.1 / 96.6 | 414.6 s | 252.5 s (21 %) |
| aaa-bglc | 117 | 1500 | 74.1 | 639 | 48.3 s (66 %) | 5331 (5.0) | 11.8 / 3.1 / 7.7 / 3.9 | 20.9 s | 22.6 s (31 %) |
| Pt4 storm (wall 4.5 A, no metal guard) | 10 | 2000 | 6.0 | 353 | 3.7 s (64 %) | 2991 (1.0) | 0.4 / 0.0 / 2.4 / 0.2 | 0.7 s | 1.9 s (33 %) |

- **Calls by transitions in flight** (pep20): k = 4 holds 3208 of 4001 calls at 362 ms each (react 284, workspace 74),
  k = 0 costs 8 ms. Every begin at k = 4 first snaps one transition (finish), then generates 2^4 - 1 = 15 new corner sets
  plus the slot. Urea/water: 472 k = 4 calls at 133 ms, 533 k = 0 calls at 4.5 ms.
- **Inside one set** (pep20, summed over both q-loop passes): Phase-1 EEQ 95 s, CN/neighbour lists/hybridisation/rings
  80 s, Phase-2 topology EEQ 41 s, topological distances 20 s; parameter lists: D4 pairs 74 s (a new D4 generator per
  set, reference C6 and Gaussian weights rebuilt), HB/XB detection 65 s (below 800 atoms the O(n_AB n_H) loop), torsions
  42 s, repulsion 23 s, angles 21 s. Urea/water: HB/XB detection is 2/3 of the parameter lists.
- **EEQ** is not the dominant cost at these sizes: the per-corner Phase-2 solves are 13-26 % of the corner evaluations
  (urea/water 13.4 of 86.2 s, pep20 137 of 666 s); the slot solve (`prepareCNAndEEQ`) 1-5 % of the calls.
- **dE_jump diagnostics**: `rebuildReactiveTopology` and `finishTransition` evaluate the full blended energy before and
  after every event (documented as "always measured"). In the k = 4 storm each is 16 corners with 15 EEQ solves; they
  cost as much as all parameter generation together (urea/water 23.9 vs 24.0 s, pep20 415 vs 488 s). In urea/water 127 of
  325 "before" energies of a begin directly follow the "after" energy of a finish in the same call (same state, same
  geometry).

## 3. Locality of one event (`CURCUMA_REACT_R5_DIFF=1`)

At every begin event three sets are compared term by term, bit for bit: the old slot as installed, the old bond list
regenerated now (topology unchanged, geometry new) and the new slot. For each list: terms added, removed or changed,
and their distance in bonds from the event pair over the union of both bond graphs (-1 = not connected = another
molecule). Medians over all events of a run:

| system (N) | events | atoms connected to the pair | q_a changed | q_a in other molecules | q_a at >= 4 bonds, same molecule | bonds / angles / torsions / inversions changed | D4 pairs / HB triples changed |
|---|---:|---:|---:|---|---|---|---|
| urea/water, 100 fs (197) | 123 | 16 | 190 | 175 atoms, \|dq\| <= 6.8e-15 | - | 28 / 74 / 100 / 98 % | 76 / 100 % |
| F-(H2O)30, 300 fs (91) | 16 | 4 | 86 | 82 atoms, <= 4.1e-15 | - | 3 / 86 / - / - % | 82 / 100 % |
| aaa-bglc, 300 fs (117) | 33 | 117 | 117 | - | median 2.5e-2, max 3.5e-2 e | 94 / 100 / 100 / 100 % | 100 / 100 % |
| pep20, 200 fs (309) | 635 | 309 | 309 | - | (not measured) | 93 / 100 / 100 / 97 % | 100 / 100 % |
| Pt4 storm, 1 ps (10) | 353 | 10 | 10 | - | - | 93 / 100 / 100 / - % | 100 / 100 % |

- **Topology part** (old bonds now -> new bonds now): within the molecule of the event q_a moves physically everywhere
  (the fragment charge constraint redistributes it; bglc: 0.025 e at four and more bonds), in other molecules only by
  rounding (<= 7e-15, the solve is global), but bitwise in 85-95 % of all atoms. Through q_a every bonded term (fqq of
  bonds, angle fc, torsion V, inversion fc), the D4 zeta, the repulsion exponents and the charges of all H-bond triples
  move. The Phase-2 topology charges (`eeq_charges`, used by the torsion set-up) change physically also in other molecules
  (urea/water median 3e-3 e, F-(H2O)30 4e-2 e). Hybridisation changes only at the event atoms (distance <= 1); pi bond
  orders up to 55 bonds away in pep20.
- **Geometry part** (same bonds, regenerated at a later geometry): every bond (r0 from the current CN), every angle (stored
  bond lengths), most torsions and inversions change (bglc 33 of 33 events, F-(H2O)30 16 of 16). A slot generated earlier
  in the same call (revert, then begin) shows no change (pep20: 628 of 635 events, urea/water 104 of 123).
- **Consequence**: neither "keep everything outside the k-neighbourhood" nor "update the q_a-dependent factors only" is
  bitwise. The first freezes the geometry-dependent parameters of the unaffected part at the geometry of an earlier event
  (history-dependent parameters, as already observed for the fading-well regeneration, +362 kJ/mol without an event,
  [REV_GFNFF_FADING_REMOVAL_2026-11-19.md](REV_GFNFF_FADING_REMOVAL_2026-11-19.md)); the second still needs the full
  topology perception (q_a, CN, hybridisation) and touches 70-100 % of all terms.

## 4. Design: what could be local, what stays global

| part | depends on | local? | bitwise route |
|---|---|---|---|
| bond list, neighbour lists, rings, hybridisation, pi systems, topological distances | bond graph (+ geometry: GEODEP hybridisation, metal character) | yes in principle (k <= 3-5 bonds) | needs a re-entrant topology perception per region; order of every list must follow the full build |
| Phase-1 q_a, alpeeq, dxi, dgam | global constrained EEQ | **no** | none (warm start does not give the same bits) |
| bond/angle/torsion/inversion parameters | q_a, CN of the current geometry, hybridisation, rings | no (via q_a and CN) | regenerate all, as now |
| D4 pair list, C6 | geometry (CN, Gaussian weights) + zeta(q_a) | geometry part shared by all sets of one event | **event cache**: CN, weights, reference C6, pair list built once per `rebuildReactiveTopology` call and reused by its 2^k sets; only zeta per set |
| repulsion partition | bond graph + geometry | partition local, exponents via q_a | as D4: pair geometry once per event |
| HB/XB triples | geometry + q_a thresholds + neighbour lists | candidate geometry shared per event | AB/H geometric pre-list once per event, q_a filter per set |
| Phase-2 EEQ per corner | geometry + corner inputs | global | unchanged; a warm start changes bits (not bitwise) |

- **Order rule.** A term list built from a shared cache must keep the full build's order (the energy sums are not
  associative). The caches above only remove repeated geometry work inside one event; the per-set loops stay as they are,
  so the order is unchanged by construction.
- **Check.** `CURCUMA_REACT_R5_CHECK=1` regenerates the slot set of every event a second time from the same bond list at
  the same geometry and compares every list, field, per-atom vector and scalar bit for bit (`r5diff::mismatch`); abort on a
  difference, one line `REACT_R5_CHECK sets N mismatches 0` at exit. A cached or local path must pass this comparison
  against the full regeneration in the same place.
- **Risks.** (1) Hidden state written during generation (`m_cached_topology`, D4 generator, HB reference, EEQ solver
  caches): a cache must leave the same state as the last full generation. (2) A local path is only bitwise when the
  full build's term order is reproduced; any reordering changes the energies in the last bits and the MD diverges.
  (3) The 0.5-Bohr geometry tracker and the pair-validity gate re-enter the generation; both must see the same inputs.

## 5. Spike: zero-weight corners (built), instrumentation and check

- **Rule.** In `FFWorkspace::calculate`, a non-slot corner whose weight contains a factor that is exactly 0 (transition t
  at s_t = 0 and corner has bit t, or s_t = 1 and corner lacks it) with ds_t/dw = 0 enters E, G, dE/dCN and every dE/ds
  only as 0 x value. With `-gfnff.react_skip_zero_weight_corners true` such corners are neither prepared (EEQ solve) nor
  evaluated; their products are left out instead of being added as +-0. Identical except when a sum is exactly -0.0 or a
  skipped corner would have returned a non-finite energy. The slot corner is always evaluated. PARAM default false =
  fallback false (`check_gfnff_fallbacks.py`: 342 fallbacks, no mismatch); new `RevSettings` member, plugin ABI 36.
- **Share of skippable corners**: urea/water 11815 of 30752 corner evaluations (38 %; first 100 fs 43 %). Side effects
  of a skipped corner (its stored EEQ charges, the HB list version counter of `swapState`, the well-form cache) are
  recomputed before any later use or only steer a GPU re-upload; checked by the runs below, not by proof.

- **Bitwise react MD** (settings of section 2, 1 ps; arms: B = binary of 99102bbd, O = new binary switch off, N = switch
  on, C = N + `CURCUMA_REACT_R5_CHECK=1`; compared: trajectory md5, md5 of the `CURCUMA_ENERGY_TRACE` lines = energy and
  max gradient of every call, CSV without wall columns, the bond-event lines and the dE_jump/blend lines):

| system | N | T (K) | calls | bond events | B = O = N = C | check: sets, mismatches | wall O -> N (s) | speed-up |
|---|---:|---:|---:|---:|---|---|---|---:|
| urea/water | 197 | 1500 | 4001 | 630 | identical | 326, 0 | 121.6 -> 84.8 | 1.43x |
| pep20 | 309 | 1500 | 4001 | 5765 | identical | 2889, 0 | 1288.0 -> 1012.4 | 1.27x |
| aaa-bglc | 117 | 1500 | 4001 | 1263 | identical | 639, 0 | 77.3 -> 60.2 | 1.28x |
| F-(H2O)30 (q = -1) | 91 | 1200 | 3913 | 288 | identical | 165, 0 | 9.6 -> 8.7 | 1.10x |
| Pt4 storm (wall, no metal guard) | 10 | 2000 | 4001 | 665 | identical | 353, 0 | 5.9 -> 4.9 | 1.20x |

  F-(H2O)30 is torn apart after 3913 calls (MD abort "structure spans 106 A") in every arm, also with the 99102bbd binary.
  Base-binary walls: 120.5, 1250.1, 76.1, 23.6 (run next to three pep20 jobs), 5.8 s; n = 1, up to 4 jobs in parallel.
- **Where the gain comes from** (urea/water, `CURCUMA_REACT_R5_PROF`, off -> on): corner evaluations 30752 -> 18937,
  react bookkeeping 49.2 -> 34.4 s (dE_jump energies 23.9 -> 12.5 s; parameter generation unchanged), corner loop of the
  calls 63.4 -> 34.5 s, k = 4 call 132.5 -> 79.6 ms. The parameter generation (the actual R5 target) is untouched, which
  is why pep20 gains least.
- **Static**: `-sp -dump_gradient` on the 40 structures of R2 (clusters, medium, metals, pep20): revgfnff react switch
  off, on and on + check = 99102bbd (md5 of gradient and energy trace, 40/40 each; 7 structures begin a transition at the
  input geometry, the check regenerated 7 sets, 0 mismatches); gfnff react and plain gfnff 40/40 = 99102bbd.
- **Instrumentation**: `CURCUMA_REACT_R5_PROF=1` (header `react_r5_profile.h`, buckets printed at exit, set-up excluded;
  also collects the `CURCUMA_GFNFF_PROFILE` set-up phases of every regeneration), `CURCUMA_REACT_R5_DIFF=1` (two
  `REACT_R5_DIFF geo|top` lines per begin event, costs one extra parameter generation per event; energy trace equal to arm O over
  the 401-4001 calls of all five diff runs), `CURCUMA_REACT_R5_CHECK=1` (above). With none set the trajectories equal 99102bbd (arm O).

## 6. Next options (ordered by gain per effort)

1. **dE_jump diagnostics** (20-35 % of the wall time in storms). (a) Reuse the "after" energy of a finish as the "before"
   energy of a begin in the same call (same state; bitwise; 39 % of the begins in urea/water; < 0.5 day). (b) Opt-out PARAM
   that skips both evaluations (dE_jump then NaN in the event record; trajectory unchanged by construction, to be measured;
   operator decision because the record is documented as always measured).
2. **Event cache for the geometry part of the 2^k sets** (D4 CN/weights/reference C6/pair list, repulsion and HB/XB
   candidate geometry): bitwise by construction, about 1/4-1/3 of the generation time (D4 + HB detection); 1-2 days.
3. **Fewer sets**: the 2^k corner sets of an event repeat topologies that existed before (ping-pong of the same pair); a
   set cache keyed on (bond list, geometry) is exact only at the same geometry, i.e. within one call. Low gain.
4. **Corner loop in parallel** (corners are independent; the blend sums in fixed mask order stay bitwise): gain only with
   threads, memory 2^k workspaces.
5. **Iterative EEQ with warm start**: not bitwise, and EEQ is 13-26 % of the corner cost at <= 309 atoms; only relevant
   for N >> 1000, where `auto` already switches to ppcg.
6. **A genuinely local react model** (parameters outside the k-neighbourhood frozen until the next full rebuild): a model
   change with history-dependent parameters; needs an operator decision and a validation of its own (energy jumps at the
   delayed full rebuild).

## 7. Not tested / not done

- n = 1 per system and arm; timing with up to 4 jobs on a shared machine; no GPU run (the R1 hybrid calls the same
  `FFWorkspace::calculate` for k >= 1 on the host, not measured); no periodic cell (react with blend refused there).
- The check regenerates only the slot set of a begin event, not the corner sets of `prepareTransitionCorners` nor the
  revert regeneration of `finishTransition`.
- The locality numbers are bitwise counts; the size of the far q_a changes is reported, their energetic effect is not.
- MD longer than 1 ps, other seeds, thread counts other than 1, `-opt` with react, the frag-charge ensemble with react.
