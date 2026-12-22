# M4: the two defects found in M3 (stale CUDA charge reuse, CPU second-call Phase-2 EEQ) (Dec 22-23, 2026)

AI-generated investigation and fix (Claude), machine-tested only; human review pending. One machine (RTX 5080, sm_120),
so every GPU number is n = 1 machine. Base HEAD b8a24ecf. Builds: `release_m4` (CPU, Release, same options as
`release_m`), `release_m_cuda` (CUDA, plugin ABI 55 unchanged: no class layout change). No commit.
Preregistration: `test_cases/revgfnff_m4/PREREG.md`; scripts and result summaries in the same directory.

## Result

| Defect | Cause | Fixed | Acceptance |
|---|---|---|---|
| 1 CUDA "reusing cached CPU charges" | `GFNFF::storeChargesFromGPU` overwrote `m_charges` with a device solve but left the key `m_last_eeq_geometry` of the last HOST solve; `areEEQChargesCurrent()` then matched at the set-up geometry | yes (`gfnff.h`, key voided on a device store) | f0 -> f0+noise -> f0, CUDA: dE <= 2.8e-13 Eh, dq <= 1.7e-11 e (4 of 4 structures) |
| 2 CPU second-call Phase 2 | the per-call solve in `prepareCNAndEEQ()` took the FINAL hybridisation (after the GEODEP sp2 -> sp3 promotion, gfnff_ini.f90:1024-1032) and no pi list; the set-up Phase 2 and the reference's `gameeq` use the hybridisation BEFORE it and the pre-Hueckel pi list | yes (`gfnff_method.cpp`, 3 places) | diamond 2035: dq 1.8e-12 e, dE 5.7e-14 Eh; P1 2837/2837 and K1 975 x 2 bitwise |

The M3 CPU/CUDA MD split on the 2035-atom crystal is gone: same run as M3 (`runmd.sh`, 5 fs), max dE over the 10 diag
records 1.6e-11 Eh, dq 8.2e-12 e (before: 6.4e-5 Eh, 7.9e-4 e; n = 1 pair).

## Defect 1 (CUDA)

- Location: `gfnff_gpu_method_impl.h` branch "EEQ GPU Phase 2: reusing cached CPU charges (geometry unchanged)" tests
  `GFNFF::areEEQChargesCurrent(geometry)`, i.e. `m_last_eeq_geometry == geometry`. The key is written only by host
  solves (set-up, `prepareCNAndEEQ`); the device paths write `m_charges` through `storeChargesFromGPU()` (two call sites).
  Sequence set-up (host, key = f0) -> f1 (device, `m_charges` = q(f1), key still f0) -> f0: shortcut taken, q(f1) used.
- Fix: `storeChargesFromGPU()` voids the key (`m_last_eeq_geometry.resize(0, 0)`). The next call at any geometry then
  solves on the device. Chosen over "key = current geometry" because it claims nothing about the device charges; cost:
  one device solve where the shortcut was taken wrongly. Inline header function, no layout change, plugin ABI unchanged.
  ROCm shares the template and the header; not run (no device).
- Regression ctest `gfnff_gpu_eeq_reuse` (labels `gfnff_gpu;gpu`, SKIP 77 without plugin/device,
  `test_cases/scripts/check_gfnff_gpu_eeq_reuse.py`, caffeine and water216 from the structure library):
  unfixed build 4 of 6 checks FAIL (caffeine 2.3e-5 Eh / 5.7e-3 e, water216 1.4e-2 Eh / 4.2e-2 e), fixed build 6/6 PASS.

| Structure (N), `selfc.py` f0, f0 + 0.02 A, f0, one reused calculator | CPU dE31 / dq31 | CUDA dE31 / dq31 | CUDA before (M3) |
|---|---|---|---|
| caffeine (24) | 0 / 6.7e-16 | 7.1e-15 / 1.3e-15 | 2.7e-5 Eh |
| peo201-chain (1410) | 1.4e-13 / 1.7e-12 | 1.7e-13 / 6.1e-12 | 1.4e-3 Eh |
| water216-box (648) | 2.8e-13 / 1.4e-11 | 2.8e-14 / 1.7e-11 | 1.45e-2 Eh |
| diamond (2035) | -5.7e-14 / 1.8e-12 | 2.8e-13 / 2.2e-12 | 1.2e-4 Eh |

CPU - CUDA at the noise frame: <= 1.3e-11 Eh, <= 9.2e-12 e (diamond before: 9.6e-6 Eh).

## Defect 2 (CPU)

- Instrumentation (temporary env-gated dump in `EEQSolver::calculateFinalCharges`, removed; `strings` on both binaries
  finds no trace): set-up pass vs third call at f0 on the diamond differ in `hyb` and `pi` of 84 atoms (setup 2/1, per
  call 3/0) and hence `dgam` of those 84; CN differs in 16 atoms in the last bit only; qa, dxi, alpeeq, fragments, itag,
  neighbour lists, radii are equal. H2a (CN) refuted, H2b (topology input) supported.
- The 84 atoms are three-coordinated surface carbons. xtb 6.7.1 and pprcht/gfnff print them as sp3 without pi (24 sp2 pi
  atoms, 84 sp3 three-coordinated C): the GEODEP rule promotes them after the Hueckel section. The reference builds
  `gameeq = gam + dgam` (gfnff_ini.f90:643-672) BEFORE that rule, with hyb = 2 for all 108 three-coordinated C, and the
  energy routine uses the stored `gameeq`. Curcuma's set-up Phase 2 runs before the rule too (same input as the reference);
  the per-call solve read `getCachedTopology().hybridization` after it, and an `m_eeq_topo_cache` without `is_pi`, so
  `EEQSolver::detectPiSystem` fell back to its inference from that array.
- Arbitration (Coulomb energy, n = 5 structures, xtb 6.7.1 `--gfnff`; pprcht on the diamond):

| Structure | xtb electrostat | curcuma set-up (= call 3 after the fix) | call 3 before the fix |
|---|---|---|---|
| diamond 2035 | -0.2549076560 (pprcht -0.2549076573) | -0.2549076457 | -0.2548980683 |
| ALK8/li4_me4 | -0.3052208805 | -0.3052208805 | -0.3051057325 |
| AL2X6/al2me6 | -0.0122402449 | -0.0122402449 | -0.0122342362 |
| BHROT27/methylamine_st | -0.0148014775 | -0.0148014775 | -0.0148014546 |
| YBDE18/nf3-ch2 | -0.0421373637 | -0.0421373652 | -0.0421237467 |

  So the set-up path is the reference behaviour; the per-call path was the deviation. CUDA already used the set-up
  `topo.dgam` (`prepareEEQParametersForGPU`), which is why CUDA was self-consistent.
- Fix (`gfnff_method.cpp`, comments "Claude Generated (Dec 2026, M4)"):
  1. `TopologyInfo::rev_hyb_eeq` (the Phase-1C hybridisation, so far stored only with `rev_sqe_phase1`) is stored on
     every topology build; on a topology-cache hit (Phase 1C skipped) it is taken right before the set-up Phase 2 (not
     with `rev_sqe_phase1`, so `revApplyPhase1Sqe` keeps its former cache-hit input).
  2. The per-call `calculateFinalCharges` calls (gradient and energy-only path) take `rev_hyb_eeq` (fallback: the final
     array) instead of `hybridization`.
  3. `m_eeq_topo_cache.is_pi` is filled from `pi_fragments` exactly as the set-up `eeq_topology_input.is_pi`.
  Not changed: the react slot inputs (`slot_sync`), react corners, `revSolveSplitCharges` (rev SQE).
- Regression ctest `gfnff_eeq_second_call` (labels `gfnff;eeq`, `check_gfnff_eeq_second_call.py`, 235-atom diamond from
  `diamond_generator.py`, without cache, cache write, cache hit): before 6 of 11 checks FAIL (1.72e-6 Eh, 7.54e-4 e),
  after 11/11 PASS; a build with fixes 1-3 but without the cache-hit part of 1 fails the 2 cache-hit checks.

### Who else changes (plain gfnff, CPU, `m4_secondcall.py`, n = 2837: MOR41, GMTKN55, S30L-CI)

One reused calculator per structure, frames f0, f0 + 0.01 A noise, f0, gradient on, 1 thread
(`test_cases/revgfnff_m4/secondcall_before_after.txt`):
- Before: 29 structures with E3 != E1 (> 1e-9 Eh or e). 26 of them are this defect (2.4e-8 to 1.2e-4 Eh, 2.7e-4 to
  1.2e-2 e: ALK8 Li-methyls, AL2X6, YBDE18 CH2 radicals, G21EA, RSE43, IL16, INV24 BN bowls, MB16-43, BHDIV10, NBPRC,
  S30L-CI 29/AB, W4-11 clcn, BHROT27 methylamine, ISOL24 i19e); 3 are MOR41 PR21 (copies) at 2.2e-9 e / 7e-15 Eh,
  unchanged by the fix (solver tolerance, not this defect; PR23 shows 2.4e-10 e, also unchanged).
- After: only the 3 PR21 copies remain. E1 (set-up) unchanged on all 2837 (max 0). E2 (the per-call energy at the noise
  frame, i.e. what MD and optimisations see) changes exactly on the 26 structures, by 1.1e-8 to 1.2e-4 Eh, and nowhere else.
- So the fix changes plain-gfnff results of reused calculators (MD, optimisation, batch) on molecules too, not only on the
  crystal: every changed value moves to the set-up/reference value. Single points (set-up path) are bitwise unchanged:

| Gate (OLD = `release_m` = HEAD, NEW = M4 CPU build) | Result |
|---|---|
| P1 `p1_run.py`, plain gfnff `-sp -dump_gradient`, n = 2837 | energies and gradient text bitwise equal 2837/2837 |
| K1 `q46_k1_bitwise.py`, n = 975 x {revgfnff b2, gfnff} | equal 975 + 975, differ 0, failed 0 |

### FD gate

`fd_reused.py` (reused calculator, noise frame first so the per-call path runs; analytic gradient at f0 vs central
differences h = 1e-4 A of the same calculator; `fd_reused.txt`): al2me6 all 78 coordinates CPU 8.0e-9, CUDA 8.2e-9 Eh/A;
diamond 2035, 12 random coordinates, CPU 8.6e-10, CUDA 1.6e-9 Eh/A. The `-sp` path FD is unaffected (P1 gradients bitwise).

## Not covered / open

- After the last measured builds two comments were reworded (`gfnff.h` rev_hyb_eeq doc, one comment in
  `prepareCNAndEEQ`); comment-only, not rebuilt.

- ROCm: shares the defect-1 fix (header, template) and the CPU fix; not built or run here.
- React mode: the slot (`slot_sync`) and corner Phase-2 inputs carry their own hybridisation arrays; whether they have the
  same GEODEP mismatch was not checked. rev SQE (`revSolveSplitCharges`) still gets the final array; not checked.
- A `.topo.json` written before this change gives a cache hit with the same behaviour as a fresh build (rev_hyb_eeq is
  taken at the set-up Phase 2, not read from the file); checked on al2me6 and the 235-atom diamond only.
- The second-call scan covers single-step returns with 0.01 A noise; no MD of the 26 molecules was compared before/after.
- `ctest -L gfnff -j8` in `release_m_cuda` (built before the cache-hit part, n = 363): 42 red, 40 of them CLI scripts that
  picked the stale `release/curcuma` (no `$CURCUMA`). Re-run with `CURCUMA=release_m_cuda/curcuma` (final build): 40/42
  pass or skip; still red: `cli_gfnff_06_eeq_solver_control` (3 "GPU MD: ... runs on the device" log checks at rc 0, the
  M2/M3 MD-verbosity pattern, not re-run on an old CUDA build) and `eeq_sytrf_cpu` (no LAPACK in this build, M3).
  `cli_simplemd|cli_curcumaopt|md_|gradient_unit_contract|cli_confsearch` (n = 31): only `cli_confsearch_05_seed_cold_bias`
  red, and red with the HEAD binary `release_m/curcuma` too. New ctests `gfnff_gpu_eeq_reuse`, `gfnff_eeq_second_call`
  pass on the final build.
