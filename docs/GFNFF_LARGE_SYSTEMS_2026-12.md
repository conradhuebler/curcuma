# GFN-FF at large N: overview of the Dec 2026 campaign (🤖 AI-generated, ⚙️ machine-tested, not ✅ TESTED)

Entry point for the work on `feature/gfnff-large-systems` (42 commits from `e825de28` to `4976e465` after `79cafb9d`, not pushed). Numbers
come from AI-run measurements on one machine (Ryzen 9 9950X3D, 186 GiB RAM, one RTX 5080 16 GiB), mostly n = 1 per size for the large
systems; no human has reviewed them. Raw data, run commands and every intermediate step: operator vault, note
`Labor/curcuma GFN-FF große Systeme (Zeit und Speicher)` (25 dated entries). Per-feature documents are linked in the tables; the levers
H4 to H19 have no document of their own, they are described in the table "Effect of each change" below.

## Result (default path, `-method gfnff`, CPU, 8 threads; base = `e825de28`, same behaviour as `79cafb9d`)

| System | Step time base -> now | Memory RSS / peak, base -> now | Basis |
|---|---|---|---|
| 7320 atoms (`polymer_2x`) | 193.7 -> 148.0 ms (-23.6 %) | 2033 / 2390 -> 638 / 638 MB | n = 5 (time), n = 1 (memory) |
| 12690 atoms | 607.0 -> 462.6 ms (-23.8 %) | 6244 / 6811 -> 2002 / 2002 MB | n = 5, n = 1 |
| 25380 atoms | 2288 -> 1722 ms (-24.7 %) | 21479 / 24721 -> 5914 / 5914 MB | n = 1 |
| 50760 atoms | base crashes (32-bit index overflow above 46340 atoms) | now 16.2 GB | n = 1 |
| 100110 atoms | base cannot run (crashes above 46340 atoms; a further crash at 460e6 D4 pairs was fixed in `07e148fb`) | 29.0 s per step, 51.5 GB RSS, 52.8 GB peak (the peak was 154 GB before the set-up peak commits `d1e89735`..`008ef1fb`) | n = 1, 3 steps |

1 thread: 7k -24.5 %, 12k -28.4 % (n = 5). Opt-in `eeq_matrix_free`: 12k -49.5 % (8 threads), 100k 14.8 s per step, 13.3 GB RSS,
39.8 GB peak. A clean 50k timing of the latest commit is outstanding (another user loaded the machine during the last attempt);
earlier clean 50k values (n = 1): 9395 ms (`9de4c468`), 7602 ms (`1bc44389`), 7225 ms (`5073898f`).
GPU (RTX 5080, CUDA, `-gpu_strict`): 12k 52.5 ms, 25k 219 ms per step; MD reaches 38070 atoms with FP64 and 54990 with the opt-in
FP32 matrix (VRAM 15480 of 16303 MiB); before: 25k aborted in MD at the first D4 rebuild (`cudaMalloc` out of memory).

## Port fidelity and validation

- Bitwise equal to the base on the gate systems (md5 of energy and gradient, 5-step MD, caffeine 3000 steps at 1500 K, CUDA gate): every
  class A change and LG0/LG1. **Not bitwise in the default path: H7b** (class B, rounding order of the PPCG row kernel): systems of about
  1000 atoms and more differ in gradient bits (peo201-water500 gradient md5 `96678d0d` -> `b611102f`, energy md5 equal); reported
  |dE| <= 7.4e-13 Eh, max |dG| <= 6.1e-16 Eh/Bohr against the previous binary.
- `scripts/refset_regression.py --set mor41 --method gfnff` base vs now: 380 structures, 0 differences. MOR41 uses the direct solver
  (small N), so it does not exercise the PPCG changes. **Not re-run:** GMTKN55, S30L-CI, and any comparison of systems above about
  500 atoms against pprcht/xtb.
- ctest subset `gfnff|structinv|gradient|method_catalog|param`: all pass in every series (386 to 427 tests, depending on the pattern of the
  run; 36 of 36 in my last re-run of the lgfnff, parameter and `pbc_` tests). Full ctest at `4976e465`:
  2271 run, 8 failed, 3 not run. `qm_dh_grad_threads_NH3_b2plyp` and `..._benzene_dsd-pbep86-d3bj` fail identically at `2bbd5675` (verified
  with a build of that commit); four more (`structcomp_aluminium_trichloride_gfn1/gfn2`, `cli_simplemd_08_cg_spheres`,
  `cli_confsearch_05_seed_cold_bias`) fail with the base binary according to the agent run, not re-checked; two GPU tests pass when run alone.
- Behaviour change for non-default parameters (LG0): `coulomb_r_cut > 0`, `eeq_distance_cutoff` at N <= 200 and the automatic EEQ
  cutoff are refused; `-eeq_solver.eeq_distance_cutoff` alone now also cuts the Coulomb pair list.

## Changes that are on by default

| Commit(s) | Change | Class | Document |
|---|---|---|---|
| `e825de28` | timers and memory report at verbosity 3 | A | [GFNFF_GPU_VRAM](GFNFF_GPU_VRAM_2026-12-14.md) |
| `9de4c468` | dead `m_bond_orders` removed, sparse pi bond orders, lazy distance buffer, row-wise Phase-1 matrix, 64-bit triangular indices | A | ff_methods/CLAUDE.md |
| `4369ac34` `77cc6de9` `af9d8824` `f746b8d3` | H6 plausibility test, H4 distances in the matrix build, H5 upper block rows, H11 compact D4 list (CPU) | A | this document, effect table below |
| `1052f8d7` `341595d1` | H7a column-major scratch, **H7b row-streaming PPCG kernel** | A, **B** | same |
| `3d45c2ff` `1bc44389` | H18 compact D4 build (off: `CURCUMA_D4_COMPACT_BUILD=0`), H19 thread pool for the Phase-1 PPCG | A | same |
| `c2ff4898` | FP64 SIMD Coulomb pair loop (AVX-512 / AVX2, scalar fallback kept) | A | [GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE](GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE_2026-12-15.md) |
| `0d689c45` `d1e89735` `3adc17ea` `008ef1fb` | set-up peak: Phase-1 matrix as upper blocks, inline distances, borrowed block storage | A | [GFNFF_SETUP_PEAK_MEMORY](GFNFF_SETUP_PEAK_MEMORY_2026-12-16.md) |
| `f8da8196` .. `4976e465` | lgfnff LG0 (one `GFNFFCutoffs` struct, refused cutoff combinations, CN race fix) and LG1 (ordered cell grids for CN, D4 list, topology CN without a cell) | A | [LGFNFF_LG0_LG1](LGFNFF_LG0_LG1_2026-12-16.md) |
| `e885bf54` `e91ae61c` `e926234c` `0a568534` `1122a55c` `e1041040` | CUDA: VRAM report and estimate, lazy buffers, D4 rebuild without sort temporaries, 8 B per D4 pair (off: `CURCUMA_GFNFF_D4_COMPACT=0`), 64-bit indices | A | [GFNFF_GPU_VRAM](GFNFF_GPU_VRAM_2026-12-14.md) |

## Effect of each change when it was added

Paired against the reference binary of that step (n = 3 reference, n = 5 new, `peo_12k` unless stated; "-" = within the noise of 0.2 to
0.5 %). Cumulative effects are in the first table.

| Change | 8 threads | 1 thread | Memory |
|---|---|---|---|
| `9de4c468` memory commit | -0.9 % (578 -> 573 ms) | - | 25k RSS 21.6 -> 14.2 GB, peak 24.7 -> 15.8 GB |
| H6 plausibility test from upper tiles (`4369ac34`) | -1.3 % | -1.2 % | - |
| H4 distances inside the matrix build (`77cc6de9`) | -8.5 % | -2.4 % | 25k RSS 14.2 -> 11.7 GB |
| H5 Phase-2 matrix as upper 64-row blocks (`af9d8824`) | -12.4 % (cumulative of A) | -11.6 % | 25k RSS -> 9.2 GB |
| H11 D4 pair list 16 B instead of 48 B (`f746b8d3`) | - | -11.7 % (cumulative of A) | 25k RSS -> 5.9 GB, peak 10.8 GB |
| series A in total (H6, H4, H5, H11) | 605.3 -> 528.3 ms (-12.7 %) | 1957.2 -> 1714.4 ms (-12.4 %) | 25k RSS 14.2 -> 5.9 GB |
| H7a column-major scratch (`1052f8d7`) | -1.3 % (ranges overlap) | -3.2 % | - |
| H7b row-streaming kernel (`341595d1`, class B) | -5.7 % with H7a | -16.2 % with H7a | - |
| H18 compact D4 build (`3d45c2ff`) | - | - | 25k peak 10.8 -> 10.1 GB |
| H19 Phase-1 PPCG on the pool (`1bc44389`) | - | - | 25k parameter generation 16.1 -> 12.1 s (n = 2) |
| series B in total against series A | 527.1 -> 502.3 ms (-4.7 %) | 1713.9 -> 1434.0 ms (-16.3 %) | - |
| Coulomb FP64 SIMD (`c2ff4898`) | -5.3 % (term 2.2x faster) | -13.5 % | - |
| set-up peak (`d1e89735` `3adc17ea` `008ef1fb`) | - | - | 25k peak 10045 -> 5708 MB; 50k 39890 -> 16698 MB; 100k 154062 -> 52840 MB |
| LG0/LG1 cell grids (`d3fd89b5` `8b088eba` `c1207ca5`) | per-step CN at 100k 847 -> 217 ms; topology CN 2127 -> 47 ms | - | 50k `-sp` 47.0 -> 43.6 s (n = 2) |
| CUDA GA1, GA2 (`e926234c`, `0a568534`) | 12k 54.2 -> 52.5 ms, 25k 224.2 -> 219.5 ms (n = 3) | - | 25k MD VRAM peak 14644 -> 8876 MiB; MD no longer aborts at the D4 rebuild |

H1 (pinning threads to CCDs) gave no gain and is not implemented; H13, H16, H17 were measured as not worth doing (the large `ws_post` and D4
weight times were artefacts of verbosity 3).

## Opt-in options (default off) and what a default decision still needs

| Option | Effect (measured) | Class | Missing before it could become a default |
|---|---|---|---|
| `-gfnff.eeq_localinv_radius_bohr 10` (default 8) | CPU 12k -12 % (n = 5, re-measured -11.5 %); GPU -1.4 to -3.0 % (n = 3 at 12k and 25k); |dE| <= 1e-11 Eh, |dG| <= 8.4e-13 Eh/Bohr | B | ROCm check, NVE with thermostat, opt/ConfSearch |
| `-gfnff.eeq_matrix_free true` | CPU 12k -35 % at 8 threads (n = 5), 100k -50 %, +33 % slower at 1 thread; RSS 100k 51.5 -> 13.3 GB; |dG| <= 2.2e-15 Eh/Bohr | B | thread-count rule, thermostat/long MD, solvent and matrix-cache cases (fall back, not run) |
| `-gfnff.eeq_fp32 true` (V2m1) | CPU -26 to -34 % at 8 threads; FP64-exact charges (|dG| <= 6.7e-13 Eh/Bohr); superseded by `eeq_matrix_free` where that is faster | C | same as above |
| `-gfnff.cuda_eeq_fp32 true` (V2m1) | GPU MD up to 54990 atoms (FP64: 38070); |dG| <= 1.7e-12 Eh/Bohr; 9-10 % faster at 25-38k | C | NVE with thermostat, 5090 and ROCm; proposal: switch it on automatically only where FP64 would be refused, with a log line |
| `-gfnff.eeq_extrapolation aspc` | -2 to -4 % (n = 5 at 12k); the PPCG already starts from the previous charges | B | opt/ConfSearch not tested |

Documents: [CPU FP32](GFNFF_CPU_EEQ_FP32_2026-12-15.md), [GPU FP32](GFNFF_GPU_EEQ_FP32_2026-12-15.md), [warm start and preconditioner](GFNFF_EEQ_WARMSTART_2026-12-16.md).

## Defects found and fixed on the way

- 32-bit overflow in `FFWorkspace::linearRange` (`t * total / T`, crash at 460e6 D4 pairs): `07e148fb`. Older: `int` triangular
  indices above 46340 / 65535 atoms (`9de4c468`, CUDA `1122a55c`, not executed on a device above 55k atoms).
- CUDA `k_check_dc6dcn_skip` wrote past a 32-slot buffer above 8192 atoms (crash at 28200 atoms): `8bda2007`.
- CUDA D4 rebuild ran out of memory on 16 GiB at 25k atoms in MD: `e926234c`, `0a568534`.
- Data race in the mode-1 CN neighbour list (`neighbors[j].push_back(i)` inside `omp parallel for`): `b03c3b61`; never observable (5 runs, 16
  OpenMP threads, identical md5).
- `ff_methods/CLAUDE.md` claimed zero Phase-1 distance between fragments; the code uses 28.9 Bohr: corrected in `a6cbffe1`.
- Open, not changed: the CPU PPCG starts from the previous charges also for unrelated geometries in one process (opt, Hessian, ConfScan
  workers), so results can depend on the order of calculations at solver-tolerance level.

## Not built or not tested

ROCm and Vulkan plugins (the plugin ABI is now 43; the ROCm plugin must be rebuilt and run before a merge: `/pre-merge-check`), RTX
5090 / H200, multi-GPU, MSVC, periodic cells beyond the existing `pbc_*` tests, `topology_mode auto|react` beyond the existing tests,
charged multi-fragment systems above 1024 atoms, NVE with a thermostat and MD longer than 5 ps for the opt-ins, 100k beyond 3 steps.

## lgfnff (linear scaling variant, next)

Design and pilot: [LGFNFF_DESIGN](LGFNFF_DESIGN_2026-12-16.md), [lgfnff_pilot](lgfnff_pilot_2026-12-16.md). Rule (operator, Dec 16): whatever is
energy-identical goes into plain `gfnff`; only energy-changing cutoffs (LG4, LG5) live in `lgfnff`. Done: LG0, LG1. Open: LG2 to LG8
and seven design decisions (far-field form, thresholds, charged fragments, `coulomb_r_cut`, periodic cells, GPU priority).
