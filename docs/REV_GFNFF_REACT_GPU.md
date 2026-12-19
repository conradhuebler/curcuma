# revgfnff `topology_mode react` on the GPU: analysis, design, stage R1 (Dec 4, 2026)

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACTSCAN` by `-gfnff.dev_reactscan`, `CURCUMA_REACT_SCAN_CHECK` by `-gfnff.dev_react_scan_check`.

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080, one device, unshared during the runs), **not** human production
tested. Opt-in PARAM `-gfnff.rev_gpu_react` (default `false` = the counted CPU fallback as before). Branch
`agent/react-gpu` on f517d1ea; scripts and raw logs in the session scratchpad `rg/` (`parity.py`, `bitwise.py`,
`mdcmp.py`, `timing.py`). Background: [REV_GFNFF_GPU.md](REV_GFNFF_GPU.md) (hybrid), [GFNFF_REACT_TOPOLOGY.md](GFNFF_REACT_TOPOLOGY.md),
[REV_GFNFF_STAGE1.md](REV_GFNFF_STAGE1.md) (stage-1b corner blend).

## 1. Why react took the CPU fallback

`GFNFFGpuMethodImpl::setMolecule` admitted the rev hybrid only for `topologyMode() != "react"`. Four things stand
behind that rule (found by reading the code and confirmed by the measurements of section 5):

1. **Corner blend.** With a transition in flight (stage 1b) `FFWorkspace::calculate` evaluates 2^k complete
   topology corners (k <= `rev_max_transitions` = 4): each corner is a full `TopologyState` (bonded and non-bonded
   lists, Coulomb parameters, own Phase-2 EEQ charges solved per corner by `GFNFF::installCornerPrepare`), and the
   transition force dE/ds_t needs the full energy of every corner. The device evaluates one topology.
2. **Slot changes without the rebuild flag.** Plain gfnff react rebuilds the device workspace on
   `consumeReactRebuild()`; the end of a transition (`FFWorkspace::endTransition`) and the fading-well
   regeneration (`removeOrphanFadingWells`) change the slot without that flag, and the hybrid configuration
   (`setBondedOnDevice`, repulsion blend, E_over, rev H-bond terms) was applied only once in `setMolecule`.
3. **EEQ inputs.** The CPU react solve takes the slot's inputs (`rev_react_eeq_sync`, `m_react_slot_eeq`) and
   rebuilds chi in every call (dxi from the geometry-perceived hybridisation and the CN, `EEQSolver::calculateDxi`);
   the device kept the values of `getCachedTopology()` at upload time.
4. **Host state the hybrid does not keep.** The 0.5-Bohr full-topology decision came from the device's displacement
   check (other reference geometry), and the host D4 pair list is skipped on the GPU path (WP-A).

## 2. What changes where (react state inventory)

| state | lives | changes | R1 handling |
|---|---|---|---|
| react bond set, scan, refractory, events, dE_jump | host `GFNFF` | per scan (every call, `react_check_every` 1) | unchanged, host |
| bonded terms incl. fading wells, well forms, share, 1,3/1,4 lists | host workspace (hybrid since M1) | at slot generation | host, no upload |
| repulsion partition + blend flags, E_over lists | host lists, device copy | slot generation, skin refresh | device rebuild + re-upload of the host lists |
| D4 pair list | device build (host list kept for host calls) | skin refresh | rebuilt on the device |
| H/X-bond lists, bond HB data, hbcoop/hbq candidates | host detection, device copy | refresh, slot generation | forced upload after a rebuild; candidates by `hbListVersion` |
| Coulomb parameters, BATM/ATM triples | parameter set | slot generation | device rebuild from the slot set |
| Phase-1 qa, alpeeq, fragments (EEQ constraints) | slot capture | slot generation | snapshot `GFNFF::reactSlotGPUEEQ()` taken in `syncReactSlotEEQ` |
| chi (dxi), gam (dgam) of Phase 2 | CPU: rebuilt per call | geometry, CN | per call on the host at the device CN (`EEQSolver::phase2ChiGam`), uploaded when changed |
| corner set, s_t window, per-corner charges | host workspace | per call | **host call** (k >= 1) |
| eeq_phase2_reg, SQE, react frag ensemble, C14, CSR | - | - | counted CPU fallback |

## 3. Design of stage R1 (built)

- **Decomposition.** k = 0 (no transition in flight): the M1-M4 hybrid on the slot topology, unchanged kernels.
  k >= 1: the call is evaluated on the host by the CPU code itself (`GFNFF::Calculation` on the host instance,
  hybrid skips lifted for the call, the react scan of the call suspended because the wrapper already ran it). Such a
  call is bitwise the CPU path given the same state; it is counted (`react hybrid summary` line), not a fallback.
- **Device follows the slot.** `FFWorkspace::topologyGeneration()` (raised by `setInteractionLists`,
  `beginTransition`, `endTransition`) is compared in every k = 0 call; on a change the device workspace is rebuilt
  from the slot parameter set (`initGPUWorkspace`, as plain gfnff react), `configureRevHybridDevice()` re-applies
  the hybrid, the host repulsion lists are uploaded and the H/X-bond lists forced in the HB step.
- **Consistency.** The host takes the 0.5-Bohr topology decision itself (`getTopologyInfo()` once per hybrid call,
  no device decision), so the re-derived cached topology that the next slot generation reads is that of the CPU run.
  Device EEQ inputs = slot snapshot + per-call chi/gam. Gate: CPU = GPU within 1e-10 Eh / 1e-9 Eh/A per call;
  events at the same call.
- **Fallbacks** (counted, `-gpu_strict true` exits 3): `rev_charge_model sqe`, `eeq_phase2_reg`,
  `react_frag_charge_ensemble` (and the single-variant override), `coulomb_14_oo_scale`, `rev_charge_state_ref`
  (its offset change is booked on react events in `calculationSingle`), periodic cell (refused on the CPU too), ROCm
  (`has_rev_hybrid` false). Without `rev_gpu_react` nothing changes (bitwise, section 5).
- **Plugin ABI 34** (new members in `GFNFF` and `FFWorkspace`).

## 4. Cost model and measured costs

CPU phase split (`CURCUMA_GFNFF_PHASE=1`, 1 thread, median per call, ms; 300 K react without events = the scan alone):

| system | N | total | react scan | workspace | prep (CN+EEQ) |
|---|---:|---:|---:|---:|---:|
| aaa-bglc | 117 | 1.6 | 0.29 | 0.92 | 0.37 |
| pep20 | 309 | 7.2 | 1.71 | 3.9 | 1.4 |
| water216 | 648 | 23.2 | 5.7 | 14.1 | 2.9 |
| water432 (2 x 216) | 1296 | 64.8 | 22.3 | 33.0 | 8.0 |
| urea/water, 1500 K (mean, 201 calls) | 197 | 175.6 | 121.8 | 52.5 | 0.7 |
| water216, 800 K (mean) | 648 | 62.4 | 16.1 | 37.4 | 5.5 |

- The scan is O(N^2) and runs on the host in every call: at 1296 atoms it alone (22 ms) is longer than the whole
  static hybrid step (13-16 ms, REV_GFNFF_GPU.md section 9).
- In an event storm the CPU call is dominated by react bookkeeping (scan + parameter regeneration of every new corner,
  O(N^3) topology), 69 % at 197 atoms / 1500 K, and by the corner loop (workspace 52 ms against one corner's kernels
  2.4 ms). Neither moves to the GPU in R1.
- Device rebuild per slot change: 16-19 ms at 117-309 atoms, 30 ms at 648 atoms (allocation, device D4 list, EEQ solver), measured in the MD runs below.
- Per call: t_GPU = (1 - f) (t_hybrid + t_scan) + f t_host + r t_rebuild, f = fraction of calls with a transition in
  flight, r = slot changes per call that leave k = 0. The GPU can only pay when f is small.

## 5. R1 acceptance (measured)

- **Two-frame batch parity** (`-sp -batch -batch_reuse_topology -gradient`, frame 1 displaced by +-0.02 A, so the device
  EEQ runs; 1 thread; `-gpu_strict true`, no fallback): 22 structures of 4-648 atoms (caffeine, glucoside, trisaccharide, aaa-bglc, urea/water 197, pep20, polystyrene20, macrocycle 231, water216, urea3-water8, acetic acid dimer, formic acid/water TS, HF3 TS, NH3-BrF, water8 + far water; q = -1: OH-(H2O)6, F-...H2O, F- + CH3Cl; q = +1: H3O+(H2O), NH4+, C2H2F4H+; q = +2: PDMAEMA 108). 18 run both frames on the hybrid (6 charged): |dE| <= 6.2e-13 Eh, |dg| <= 1.8e-12 Eh/A. In 4 (acetic acid dimer, formic acid/water TS, F-...H2O, urea/water 197) a transition begins at the input geometry, so both calls run on the host: 0.0 difference (bitwise the CPU).
- **react MD, CPU vs GPU** (csvr 10 fs, seed 42, dt 0.25 fs, `rev_dt_cap 0`, 1 ps = 4001 calls, 1 thread, n = 1 per
  system; energies of every call at full precision from `CURCUMA_ENERGY_TRACE=1`):

| system | N | T (K) | host calls (k >= 1) | device rebuilds | first call with dE > 1e-10 Eh (max before) | bond events equal up to | wall CPU / GPU (s) |
|---|---:|---:|---:|---:|---|---|---|
| aaa-bglc | 117 | 1500 | 74.1 % | 28 (16.2 ms) | 820 (8.6e-11) | 73 events, 456 fs | 139 / 124 |
| water216 | 648 | 800 | 66.3 % | 25 (29.9 ms) | 649 (9.8e-11) | 155 events, 530 fs | 313 / 283 |
| urea/water | 197 | 1500 | 84.6 % | 37 (18.8 ms) | 504 (6.4e-11) | 313 events, 316 fs | 104 / 101 |
| pep20 | 309 | 1500 | 96.0 % | 4 (20.8 ms) | 718 (8.3e-11) | 3850 events, 742 fs | 1098 / 870 |

  The deviation grows smoothly from ~1e-13 (first calls) by about a factor 2 per 25 fs (bglc: 3e-13 in calls
  0-100, 1.6e-12 at 200-300, 6.6e-11 at 700-800, 4e-5 at 1400-1600), i.e. chaotic amplification of the rounding
  difference of the device sums, as for the static hybrid; the first different event comes after the energies have
  drifted apart by >= 1e-6 Eh and lies within 0.5 fs of the CPU event. No call-local jump was seen after the fix below.
- **Defect found and fixed on the way** (urea/water 1500 K, 100 fs): the second hybrid call after a device rebuild
  differed by 5.8e-6 Eh in Coulomb only; cause: point 3 of section 1 (dxi of a re-perceived hybridisation). After the
  per-call chi/gam: 401 calls within 2.2e-11 Eh, all 237 events equal.
- **Bitwise without the switch** against a CUDA build of f517d1ea (md5 of energies, gradients and charges of both
  frames, 22 structures): 0 of 198 differ (22 structures x {gfnff CPU 1 and 4 threads, revgfnff CPU 1 and 4 threads, revgfnff react CPU, gfnff GPU, revgfnff hybrid, revgfnff react `-gpu cuda` without the switch = counted fallback, gfnff react on the GPU}); the GPU arms ran on the device in both builds (`GPU_Total` in the batch record).
- **`-gpu_strict true`**: switch on: exit 0 (caffeine, OH-(H2O)6); switch off: exit 3 (react not on the GPU, message names the switch); with the switch, exit 3 and the named reason for `rev_charge_model sqe`, `eeq_phase2_reg`, `coulomb_14_oo_scale 0.9` (methyl glucoside, 6 listed O...O pairs), `rev_charge_state_ref` and `react_frag_charge_ensemble` (OH-(H2O)6); plain gfnff react on the GPU unchanged (exit 0).

- **Time per MD step** (react, 300 K, no bond events = every call on the hybrid; slope 10 -> 40 fs, dt 0.25 fs,
  median (min-max) of n = 3, ms; RTX 5080 idle before the runs):

| system | N | CPU 1 thr | CPU 8 thr | GPU, host 1 thr | GPU, host 8 thr | GPU vs CPU 8 thr |
|---|---:|---:|---:|---:|---:|---:|
| aaa-bglc | 117 | 1.76 (1.76-1.77) | 1.12 (1.04-1.14) | 1.66 (0.73-1.79) | 1.49 (1.43-1.62) | 0.75x |
| pep20 | 309 | 8.02 (8.01-8.09) | 4.34 (4.31-4.36) | 4.78 (4.74-4.88) | 4.38 (4.28-4.39) | 1.0x |
| water216 | 648 | 27.8 (27.7-27.9) | 13.4 (13.3-13.6) | 13.0 (12.8-13.1) | 10.1 (10.0-10.3) | 1.3x |
| water432 | 1296 | 74.6 (74.6-74.9) | 41.1 (40.8-41.2) | 36.8 (36.4-37.0) | 31.1 (30.8-31.5) | 1.3x |

  With events (the 1 ps runs above, 1 thread, wall incl. set-up and output): GPU/CPU 0.90 (bglc), 0.90 (water216),
  0.97 (urea/water), 0.79 (pep20), i.e. 1.03-1.26x. The static revgfnff hybrid is 1.6x at 1296 atoms
  (REV_GFNFF_GPU.md); with react the host scan (22 ms of the 31-37 ms GPU step at 1296 atoms) is the limit.
- **Reading**: R1 pays only from ~600 atoms, by 1.3x against 8 CPU threads, and only while transitions are rare;
  in the hot runs 66-96 % of the calls had a transition in flight and ran the CPU code, so the GPU gain there is
  0-26 %. The stated use case (hot reaction boxes of 100-1000+ atoms) is exactly the regime where R1 gives almost
  nothing; it needs R2 (scan) and R4/R5 (corners, bookkeeping).

## 6. Stages (effort, risk)

| stage | content | effort | risk | expected gain |
|---|---|---|---|---|
| R1 (built) | slot on the hybrid, host calls in transitions, device rebuild per slot change, per-call chi/gam | done | low (host calls are the CPU code) | only when f is small and N large |
| R2 (built, section 8) | react scan on a cell/Verlet list (host, CPU and GPU path alike) | done | low (bitwise-checkable against the O(N^2) scan) | scan 23.4 -> 0.57 ms at 1296 atoms |
| R3 | incremental device update per slot change (re-upload only the changed lists, keep allocations, EEQ solver, CN list) | 1-2 days | medium (stale device tables) | 16 ms -> ~1 ms per slot change |
| R4 | corners on the device: per corner its EEQ charges and the lists that differ (repulsion partition, H/X-bonds, Coulomb parameters of the changed atoms) as corner-indexed device tables; dE/ds from the per-corner sums | 1-2 weeks | high (2^k device evaluations, per-corner Phase-2 solves, memory 16 x) | f -> 0 for the force part; corners still cost 2^k x |
| R5 | react bookkeeping: local (incremental) regeneration of a corner parameter set instead of the full O(N^3) topology | 1-2 weeks, CPU code | high (bitwise equality with the full regeneration must be shown) | the storm limit (69 % of the CPU call at 197 atoms) |
| R5 (Dec 5, 2026, [REV_GFNFF_REACT_R5.md](REV_GFNFF_REACT_R5.md)) | profiled: local regeneration is not bitwise (q_a global, geometry-dependent parameters); spike `react_skip_zero_weight_corners` (opt-in) built; dE_jump diagnostics and a per-event geometry cache are the next levers | spike done | - | see that document |

## 7. Not tested / not done

- ROCm, Vulkan, multi-GPU (counted fallback / not built); periodic cells (refused); charged systems with the react
  frag-charge ensemble, C14, CSR (fallback); `-opt` with react on the GPU; MD longer than 1 ps; unshared-GPU
  assumption (no other job was seen during the runs, not enforced); n = 1 MD per system.
- Per-call equality is gated only on the two-frame batch and on the start of the MD comparisons; after the chaotic
  divergence (section 5) the trajectories are compared statistically by nothing.
- The static hybrid (no react) keeps the device chi of the topology update (dxi frozen between 0.5-Bohr updates, the
  CPU rebuilds it per call): by code reading an existing CPU/GPU difference of the static hybrid whenever a
  geometry-perceived hybridisation flips; not measured there and not changed here (bitwise rule).
- The device rebuild per slot change is a full reconstruction (16-30 ms); R3 is not built. The scan is not on the
  device (R2, section 8, moves it onto a neighbour list on the host). `CURCUMA_ENERGY_TRACE` (diagnostic, `EnergyCalculator`) has no test.

## 8. Stage R2: react scan on a Verlet list (built, Dec 4, 2026)

🤖 AI-generated, ⚙️ machine-tested (CPU Release build, `USE_CUDA=OFF`), not human production tested. Branch
`agent/react-scan-r2` on 06d6ceca. PARAMs `-gfnff.react_scan_neighbor_list` (default `true`; `false` = the O(N^2)
loop) and `-gfnff.react_scan_skin_bohr` (2.0, speed only); fallbacks in the constructor equal the PARAM defaults.
Plugin ABI 35 (new `GFNFF` members). The GPU wrapper calls the same `updateReactiveTopologyIfNeeded()`, so the
hybrid uses the list as well (not run on a GPU here).

**Which pairs the scan must see** (`detectReactiveBondChanges()`, read Dec 4, 2026):

- *Topology bonds* (`m_react_bonds`), at any distance: break test (`b < rev_bo_break`, plain react `r > 2.6x`),
  pre-break (`c < rev_tr_prebreak`) and the valence/neighbour bookkeeping (`valence_used` is a floating sum in visit order).
- *Fading wells* (`m_rev_fading`), at any distance: re-formation at `c > rev_tr_begin` and the silent drop at
  `b < rev_bo_break`; the drop happens at LARGE distance, so a fading well is never filtered by distance.
- *Every other pair* matters only as a formation candidate: 1,3 pair `o > bo13_form` (0.1 -> 1.611x; guard 0.7 ->
  1.31x), ordinary pair `o > rev_bo2_form` (form switch `order`, 1.611x) or `b > rev_bo_form` (`weight`, 2.310x),
  plain react `r < 1.6x`; the metal guard (1.31x), the valence gate, the cooldown and the transition exclusion only
  remove candidates. The revert thresholds (1.74x `rev_tr_begin` on the order switch, `rev_metal_revert_order`,
  `rev_tr_revert`) act on transitions in flight and are read from the transition list, not from the pair loop; no
  non-bonded pair becomes relevant only at a large distance.
- Hence f = max over the formation tests of the largest r/thr that passes (`reactScanReachFactor()`, bisection on the
  same erf switch, widened by 1 % + 0.01; default 1.638), and the list holds every pair with r < f thr_ij + skin at its
  build geometry (cell list, O(N)). Rebuild when an atom moved more than skin/2 since the build, when f or the
  element list changes, or when no list exists. Visited per scan: sorted union of list pairs, bonds (i < j entries
  only, as the full loop) and fading wells, i.e. the same pairs that can act, in the same order as the double loop.
- The full loop stays for a periodic cell (minimum image not built for the list), for the `CURCUMA_REACTSCAN` trace
  and when the switch parameters allow no bound (k >= 0, threshold <= 0).
- `CURCUMA_REACT_SCAN_CHECK=1`: every scan runs list and full loop from the same state, compares all outputs of the
  loop bit for bit (next/broken lists, valence sums, counts, pre-breaks, candidates with r, 1,3 set, fading drops),
  aborts on a difference and keeps the full loop's result; at exit one line `REACT_SCAN_CHECK scans N mismatches 0`.

**(a) Bitwise MD** (csvr 10 fs, seed 42, dt 0.25 fs, `rev_dt_cap 0`, `disp_c6_fused false`, 1 thread; arms: list on,
list off, list on + check, pre-change binary 06d6ceca; compared: trajectory md5 (every 4 steps), md5 of the
`CURCUMA_ENERGY_TRACE` lines (energy and max gradient of every call, 16 digits), CSV without wall columns, event lines):

| system | N | T (K) | time | calls | events | list vs off vs 06d6ceca | checked scans, mismatches | pairs visited |
|---|---:|---:|---:|---:|---:|---|---|---:|
| aaa-bglc | 117 | 1500 | 1 ps | 4001 | 787 | identical | 3950, 0 | 7.1 % |
| aaa-bglc | 117 | 1500 | 5 ps | 20001 | 15978 | identical (no base arm) | 19898, 0 | 6.9 % |
| pep20 | 309 | 1500 | 1 ps | 4001 | 2809 | identical | 3942, 0 | 2.8 % |
| water216 | 648 | 800 | 1 ps | 4001 | 195 | identical | 3920, 0 | 0.56 % |
| urea/water | 197 | 1500 | 1 ps | 4001 | 734 | identical | 3809, 0 | 2.5 % |
| f_w30 (q = -1) | 91 | 1200 | 1 ps | 4001 | 345 | identical | 3857, 0 | 3.4 % |
| fa2 | 12 | 2000 | 1 ps / 5 ps | 4001 / 20001 | 2 / 2 | identical | 4000 / 20000, 0 | 38 % |
| meoh2 | 12 | 2000 | 1 ps | 4001 | 0 | identical | 4001, 0 | 37 % |
| Pt4 + 2 H2 + O2, no wall | 10 | 2000 | 0.78 ps (torn apart, 79 A, MD abort) | 3126 | 88 | identical | 3103, 0 | 41 % |
| Pt4, logfermi wall 4.5 A | 10 | 2000 | 1 ps | 4001 | 165 | identical (no base arm) | 3963, 0 | 57 % |

  The Pt4 input is a constructed one (tetrahedron 2.7 A, 2 H2 and O2 at ~3.2 A), not
  `reactions-doebereiner-pt4.json` (not in this checkout).
- **Stress** (list on vs off, plus check): Pt4 with the wall and `rev_metal_form_guard false` (storm): 944 events, identical,
  3970 scans 0 mismatches; meoh2 at 4000 K without a wall (fragments fly apart, MD abort after 2214 calls): identical,
  2212 scans 0; urea/water 1500 K with skin 0.3 Bohr (rebuild almost every scan) and 8.0 Bohr: identical to the
  full loop, check 3809 scans 0. Variants: `rev_form_switch weight` (f = 2.34) and `rev_bo13_guard true` with
  `rev_bo13_valence false`, 300 fs each (urea/water resp. aaa-bglc, 1500 K): 1865 resp. 63 events, identical, 1165
  resp. 1173 checked scans, 0 mismatches. Plain `-method gfnff` react (form factor path): Pt4 with
  wall 1 ps (33 events), f_w30 2500 K, aaa-bglc 3000 K 300 fs, urea/water 1500 K 500 fs: identical, 0 mismatches.
- **(b) Static**: `-sp -dump_gradient` on 40 structures (`test_cases/structures` clusters, medium, metals, pep20):
  revgfnff react list on = off = 06d6ceca (md5 of the gradient file and of the energy trace, 40/40; 7 events at the
  input geometries; the checked arm 40 scans, 0 mismatches); plain gfnff react and plain gfnff 40/40 = 06d6ceca.

**(c) Time** (`CURCUMA_GFNFF_PHASE=1`, median ms per `GFNFF::Calculation` over calls 6-101 of a 25 fs run, 1 thread,
two runs in parallel on a shared machine, n = 1 per cell; the old and new run follow the same trajectory):

| system | N | react scan old -> new, 300 K | total old -> new, 300 K | react scan old -> new, 1500 K | total old -> new, 1500 K |
|---|---:|---|---|---|---|
| aaa-bglc | 117 | 0.298 -> 0.089 | 1.62 -> 1.44 | 0.306 -> 0.092 | 2.69 -> 2.45 |
| pep20 | 309 | 1.78 -> 0.227 | 7.36 -> 5.71 | 1.77 -> 0.225 | 7.46 -> 5.83 |
| water216 | 648 | 5.79 -> 0.305 | 24.7 -> 19.2 | 5.86 -> 0.298 | 25.0 -> 19.5 |
| water432 | 1296 | 23.4 -> 0.571 | 72.4 -> 49.3 | 23.5 -> 0.552 | 131 -> 107 |

- The remaining 0.09-0.57 ms is linear in N (bond set, settled adjacency, free valence, list union). In 25 fs at
  1500 K only 0-4 events occur; in event-heavy runs the scan was never the bottleneck: the 1 ps wall times above
  (list on vs off, same machine load) are 54.7 -> 53.7 s (bglc), 658 -> 650 s (pep20), 128.5 -> 127.6 s (urea/water),
  362 -> 338 s (water216, 800 K): the rebuilds and the corner loop dominate (sections 4, 6: R4/R5).
- At 300 K (no events) the CPU call gets 1.13x (117) to 1.47x (1296) faster; for the R1 GPU hybrid the host scan of
  22 ms at 1296 atoms drops to ~0.6 ms (not measured on a GPU).

**Not checked**: periodic cells (full loop kept, not timed); GPU runs of any kind; `-opt` with react; MD longer than
5 ps and more than one seed per system; systems above 1296 atoms; thread counts other than 1 (the scan is serial, the
list build too); the real Doebereiner json input; timing on an unloaded machine (n = 1, two jobs in parallel).
The safety argument (no candidate outside the list) rests on `reactScanReachFactor()` covering every formation test
of the loop: a new formation criterion that reaches farther must extend it; `CURCUMA_REACT_SCAN_CHECK=1` detects a miss.
