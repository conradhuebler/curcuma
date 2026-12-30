# RI-JK on the GPU brought up to the CPU work of "RI-JK beyond N^4" (Nov 28, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L "qm_gpu|qm_ri"`, section 7). Nothing here is
> ✅ TESTED. One machine: Intel Core Ultra 9 285K (8P+16E, 24 threads), MKL 2026.0 sequential, one NVIDIA RTX 5090
> (sm_120, FP32:FP64 64:1, 32 GB), CUDA 13.4 / cuBLAS 13. `-threads 24` in every run, one heavy job at a time, no other
> process on the GPU (`nvidia-smi`: only the compositor). Human production testing is pending.

Branch `feature/qm-gpu-rijk` on `2b93eb36` (`devel/methods` with `feature/qm` merged). Build: Release,
`-DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=120 -DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON
-DUSE_AVX2=ON`, `MKLROOT` set. Baseline = the binary of `2b93eb36` built the same way. HF/def2-SVP unless stated,
def2-universal-JKFIT, default thresholds, `-verbosity 2`, `-no_bmt`. Geometries: `water40`, `alkane64` from
`scripts/qm_timing/geometries.py` (the generator of the CPU documents), `aaa-bglc.conf76`, `urea3-water8.gfn2-relaxed`,
`peo8-chain.h-capped` from `test_cases/structures`. Raw logs: session scratchpad (not durable).

## 0. Result in short

- **Gap before this work** (section 2, interleaved n = 3): the GPU RI-JK path of `2b93eb36` took 36.7 s on (H2O)40
  (CPU exact 35.0, dense RI-JK 43.1, local RI-K 30.0 s) and 134.9 s on C64H130 (CPU exact 95.4, dense 116.2, local
  54.8 s; the 68 GB packed tensor does not fit the 32 GB card and is streamed in every build). The exact
  integral-direct GPU path (`-gpu cuda`, no RI) took 6.3 and 14.6 s.
- **Ported, opt-in, exact** (defaults unchanged, section 3):
  - `-qm.gpu_ri_kernel compact`: the CPU's column-compact tensor (`-qm.ri_colcompact`) on the device, X step on the
    band of 16-row blocks in kernel order; C64H130 11 GB resident instead of 68 GB streamed.
  - `-qm.gpu_ri_emulation on|auto`: the exchange GEMMs and the rank update with the cuBLAS FP64 fixed-point emulation
    (integer tensor cores). Not a CPU port; the GPU counterpart of "run at the hardware rate". FP64 accuracy, not
    bitwise.
  - `-qm.gpu_ri_fit on` now combines with the compact tensor and the emulation (blocked solve: native TRSM on
    512-row diagonal blocks, emulated GEMM updates).
- **Gain** (interleaved n = 3 medians, section 4), all three switches together: (H2O)40 36.7 -> 17.0 s, C64H130
  134.9 -> 53.0 s; that is 0.57x and 0.97x the CPU local RI-K and 0.49x / 0.56x the CPU exact path, but still 2.7x and
  3.6x slower than the exact GPU path. Energies equal to the CPU RI-JK to all printed digits, same iteration counts;
  finite-difference gate of the assembled surface met (section 5).
- **Not ported**: local RI-K (`-qm.ri_k_local`) stays CPU-only; with `-gpu cuda` it is a counted fallback `qm_ri`
  (`-gpu_strict true` stops), checked by ctest (section 6). Reason and estimate in section 6.
- **b3lyp start density**: the GPU RI-JK path reads the same `-qm.scf_guess_idempotent` switch through the same host
  SCF loop; iterations and energies equal to the CPU (section 1, item b).

## 1. Step 0: inventory of the CPU RI-JK work and what the GPU path had

| CPU work (Nov 2026) | switch | GPU path at `2b93eb36` (`-gpu cuda -qm.ri jk`) |
|---|---|---|
| 3-index integrals, table kernel | `-qm.ri_3c_kernel tables` | shared: the setup always runs on the host (`RIJK::setup`), the device gets the finished tensor. No device 3-index kernel. |
| metric Cholesky beside the integrals | (always) | shared (host, one thread) |
| fit solve on the non-zero columns | `-qm.ri_fit_solve compact` | host solve: shared. `-qm.gpu_ri_fit on` (device DTRSM) ignored it and solved every packed column |
| column-compact tensor, band kernel | `-qm.ri_colcompact auto` | **forced off with `-gpu`** (`ensureRI`: the device uploads the packed tensor). Consequences: packed zero-fill in the setup (C64H130 4.3 s instead of 0.5 s), host RSS 66 GB instead of 12.5 GB, the 68 GB tensor streamed per build on a 32 GB card, the device X step multiplies every zero column |
| blocked kernel, dynamic schedule, rank tiles, band row blocks | `-qm.ri_kernel`, `-qm.ri_schedule`, `-qm.ri_rank_tile`, `-qm.ri_row_blocks` | CPU kernels only; the device unpacks each fit row to n x n and runs one DGEMM + DSYRK per chunk (native FP64) |
| idempotent start density, Kohn-Sham excluded | `-qm.scf_guess_idempotent auto` | the same code: RI runs the host SCF loop on the GPU too (`runSCF`: the device loop is skipped when `riActive()`), so the switch and the start density are the CPU's |
| local RI-K | `-qm.ri_k_local` | no device path; `ensureRI` counts the fallback `qm_ri` and runs the CPU RI builds |
| sparse / occ-RI-K / Q-compression | `-qm.ri_sparse_threshold`, ... | counted fallback `qm_ri` (unchanged) |
| (GPU only) streamed tensor, FP32 mixed precision | `-qm.gpu_ri_stream`, `-qm.ri_mixed_precision` | exist; not touched here |

**(b) b3lyp start density, measured** (baseline binary, `-method b3lyp -qm.ri jk`, default `-qm.scf_guess_idempotent auto`):

| system | CPU iterations | GPU iterations | E_elec CPU / GPU (Eh) |
|---|---|---|---|
| urea3-water8 | 12 | 12 | -3331.9675099881 / -3331.9675099881 |
| aaa-bglc.conf76 | 14 | 14 | -11337.1775412450 / -11337.1775412450 |

The counts are those of the CPU fix (QM_B3LYP_RI_CONVERGENCE_2026-11.md section 6: 12 and 14). Nothing to port.

**(c) local RI-K**: refused for the device in `QMEngine::ensureRI` with a counted fallback (message "-qm.ri_k_local: the
local RI-K has no device path, CPU RI builds"); the run is then the CPU local RI-K with the device used for nothing in
the RI builds. `-gpu_strict true` exits. Now covered by ctest `qm_gpu_ri_localk_refused` (it was only stated in the
code before).

## 2. Gap before the port (baseline binary)

Whole `curcuma -sp` runs, HF/def2-SVP, `-threads 24`, interleaved rounds (section 4 gives the protocol), medians of
n = 3 (the third CPU local RI-K sample on C64H130 was taken after the third round, section 4), R = wall / wall(CPU exact) of the same round set.

| system | CPU exact s | CPU dense RI-JK s (R) | CPU local RI-K s (R) | GPU exact, integral-direct s (R) | GPU RI-JK baseline s (R) | GPU RI-JK baseline: build ms / setup s / peak RSS GB |
|---|---|---|---|---|---|---|
| (H2O)40 (n 960) | 35.0 | 43.1 (1.230) | 30.0 (0.857) | 6.3 (0.181) | 36.7 (1.048) | 2137 / 8.0 / 16.8 |
| C64H130 (n 1546) | 95.4 | 116.2 (1.218) | 54.8 (0.574) | 14.6 (0.153) | 134.9 (1.415) | 9593 (tensor streamed) / 18.5 / 65.9 |

The CPU numbers of the task text (exact 39.8 / 99.7 s, dense 42.7 / 115.9 s, local 30.5 / 54.5 s) are reproduced for
the RI variants; the exact CPU path ran 4-12 % faster in this session (34.9-35.2 s and 95.3-95.7 s, n = 3 each).
So before this work the GPU RI-JK was slower than the CPU local RI-K on both systems and, on C64H130, slower than the
dense CPU RI-JK; and the GPU exact path was 5.8x ((H2O)40) and 9.2x (C64H130) faster than the GPU RI-JK.

Flops of one exchange build (positive factor only, r = n_occ): (H2O)40 (n 960, naux 4520, r 200) X step 1.67e12 dense,
rank update 0.83e12 as SYRK; C64H130 (n 1546, naux 7140, r 257) 8.77e12 and 4.39e12. The baseline device build ran at
about 1.2 TF/s ((H2O)40: 2.5e12 flops in 2.16 s), i.e. the native FP64 DGEMM/DSYRK rate of the card (micro benchmark:
1.28-1.32 TF/s DGEMM, 1.14-1.50 TF/s DSYRK at these shapes) - the same order as the 24-thread CPU (850-1000 GF/s).

## 3. What was built, one idea per step, kept or dropped

Code: `cuda/qm_gpu_ri.cu` (`QmGpuRiCompactCuda`, `stageBand`, `scatterBand`, `rankUpdate`, entry
`curcuma_cuda_create_qm_ri_v2`), `cuda/qm_gpu_emulation.cuh` (one place for the emulation switch),
`cuda/qm_gpu_ri_fit.cu` (`solveChunk`, entry `curcuma_cuda_qm_ri_lower_solve_v2`), `qm_gpu_ri_backend.h`
(`QMGpuRISetup`), `qm_ri.{h,cpp}` (`RIJK::compactLayout/compactWeights/compactUnpackSymmetric`,
`RIOptions::device_solve_compact`, `QMEngine::gpuRIBuild`), `gpu_plugin.{h,cpp}` (`createQmRIv2`,
`qmRiLowerSolve(..., emulation)`), plugin ABI 30 -> 31.

Steps (n = 1 profile runs, average J/K build of the run; "setup" = the RI setup line):

| step | idea | (H2O)40 build ms / setup s / wall s | C64H130 build ms / setup s / wall s | kept |
|---|---|---|---|---|
| 0 | baseline (packed, native) | 2161 / 8.4 / 37.6 | 9807 (streamed) / 22.9 / 149.9 | - |
| 1 | FP64 emulation, packed tensor (`-qm.gpu_ri_emulation on`) | 1095 / 9.5 / 27.3 | not applicable: the packed tensor is streamed there (emulation only on the resident path, warned) | yes (opt-in) |
| 2 | column-compact tensor, band of 128-row blocks, native | 1999 / 7.9 / 36.7 | 5260 / 18.0 / 88.8 | yes (opt-in) |
| 2+1 | compact + emulation, 128-row blocks | 901 / 8.4 / 23.6 | 3722 / 15.2 / 67.0 | yes |
| 3 | emulated rank update in 2 / 4 / 8 lower-triangle column panels | 867 -> 1037 (4) / 1314 (8) | 3722 -> 3825 (2) | **no** (each emulated call converts its operands again; code removed) |
| 4 | band block rows 128 / 64 / 32 / 16 / 8 (compact + emulation) | 867 at 64, 32 and 16 (flat) | 3722 / 3456 / 3153 / 2938 / 2961 | 16 (native compact: C64H130 5260 -> 4798, (H2O)40 1999 -> 1936) |
| 5 | device setup solve on the compact tensor, emulated blocked (`-qm.gpu_ri_fit on`) | setup 6.4 -> 3.7 s, wall 19.9 -> 16.9 | setup 14.9 -> 10.8 s, wall 57.6 -> 53.3 | yes (opt-in) |
| 5' | the same solve native (DTRSM on the compact tensor) | setup 4.9 s | not run | (native stays the `gpu_ri_fit` default arithmetic) |

Micro benchmarks behind the choices (scratchpad `bench/`, RTX 5090): DGEMM at the shape of the X step 1.28-1.32 TF/s
native, 2.49-3.26 TF/s emulated; DSYRK 1.14-1.50 TF/s native and the same with the emulation flag (not emulated);
the rank update as one emulated full DGEMM 2.84-4.40 TF/s effective (twice the flops); strided-batched band GEMMs
(m = 48-192) 760-960 GF/s native but 113-387 GF/s emulated (conversion per call), so the band step stages each row
block into one GEMM of m = nq w rows instead; blocked solve 4.6-6.2 TF/s against 1.48-1.58 TF/s for DTRSM, max
difference 2.7e-15 of 4.7.

Effective rates after step 5: (H2O)40 3.1e12 flops (band 87.3 % of n^2 at 16 rows, rank update as GEMM) in 0.85 s =
3.6 TF/s; C64H130 1.1e13 (band 26.2 %) in 2.92 s = 3.8 TF/s. Of a C64H130 build about two thirds are the dense rank
update, which only a local exchange (section 6) would shrink.

## 4. Wall time, interleaved n = 3

Protocol: rounds of the six variants below, (H2O)40 then C64H130 in each round, three rounds, one heavy job at a time.
Another agent used the machine in the same hours (periodic QM tests and builds of `feature/qm-periodic`), so the
campaign script (scratchpad `gr/campaign4.sh`) waits for 30 s without a foreign process above 50 % CPU before every
run, samples foreign processes every 3 s during the run and DISCARDS and repeats every run that overlapped one (30
runs discarded and repeated; 35 of the 36 runs accepted in the first three campaign passes, the missing C64H130
local RI-K sample was repeated after the third round, 54.76 s, the same as the two in-round samples). Every run in a `systemd-run --scope -p MemoryMax=96G -p MemorySwapMax=0` (after the
OOM kill of Nov 29 2026 by a foreign process). Baseline binary = `2b93eb36` (`build_cuda`), all other rows = the
branch binary (`build_feat`, commit `a6fea559`). "load" = 1-minute average at the start (the tail of the run before).

**(H2O)40** (R = wall / wall(CPU exact))

| variant | wall s (rounds) | median s | R | iterations | build ms (median) | setup s (median) | E_elec Eh | peak RSS GB | load at start | GPU fallback |
|---|---|---|---|---|---|---|---|---|---|---|
| CPU exact (integral-direct) | 34.9, 35.0, 35.2 | 35.0 | 1.000 | 12 | - | - | -10567.0559003988 | 1.2-1.2 | 0.55, 1.22, 0.96 | 0 |
| CPU dense RI-JK | 42.8, 43.1, 43.1 | 43.1 | 1.230 | 12 | 2811 | 6.6 | -10567.0531082739 | 8.0-8.0 | 9.74, 5.28, 6.08 | 0 |
| CPU local RI-K (`-qm.ri_k_local true`) | 29.9, 30.1, 30.0 | 30.0 | 0.857 | 12 | 1738 | 6.3 | -10567.0531082999 | 8.3-8.3 | 8.84, 8.00, 7.60 | 0 |
| GPU exact (`-gpu cuda`, integral-direct) | 6.4, 6.3, 6.3 | 6.3 | 0.181 | 14 | - | - | -10567.0559003988 | 1.0-1.0 | 2.61, 1.84, 2.70 | 0 |
| GPU RI-JK, baseline binary (packed, native) | 36.7, 36.5, 36.7 | 36.7 | 1.048 | 12 | 2137 | 8.0 | -10567.0531082739 | 16.8-16.8 | 4.42, 2.66, 3.02 | 0 |
| GPU RI-JK compact + emulation + `-qm.gpu_ri_fit on` | 17.1, 17.0, 16.9 | 17.0 | 0.487 | 12 | 855 | 3.7 | -10567.0531082739 | 8.5-8.5 | 3.51, 1.54, 1.55 | 0 |

**C64H130** (R = wall / wall(CPU exact))

| variant | wall s (rounds) | median s | R | iterations | build ms (median) | setup s (median) | E_elec Eh | peak RSS GB | load at start | GPU fallback |
|---|---|---|---|---|---|---|---|---|---|---|
| CPU exact (integral-direct) | 95.7, 95.3, 95.4 | 95.4 | 1.000 | 11 | - | - | -8830.4654476101 | 2.3-2.3 | 1.47, 0.86, 1.77 | 0 |
| CPU dense RI-JK | 116.3, 116.0, 116.2 | 116.2 | 1.218 | 11 | 8315 | 14.6 | -8830.4646906521 | 13.0-13.0 | 10.54, 12.50, 12.99 | 0 |
| CPU local RI-K (`-qm.ri_k_local true`) | 54.6, 54.8, 54.8 | 54.8 | 0.574 | 11 | 2713 | 14.8 | -8830.4646906674 | 13.4-13.4 | 12.36, 9.06, 4.44 | 0 |
| GPU exact (`-gpu cuda`, integral-direct) | 14.6, 14.6, 14.7 | 14.6 | 0.153 | 12 | - | - | -8830.4654476100 / -8830.4654476101 | 1.1-1.1 | 2.10, 1.78, 1.10 | 0 |
| GPU RI-JK, baseline binary (packed, native) | 134.9, 135.0, 134.9 | 134.9 | 1.415 | 11 | 9593 | 18.5 | -8830.4646906521 | 65.9-65.9 | 2.40, 10.25, 1.60 | 0 |
| GPU RI-JK compact + emulation + `-qm.gpu_ri_fit on` | 53.0, 53.0, 53.0 | 53.0 | 0.556 | 11 | 2917 | 10.6 | -8830.4646906521 | 13.0-13.0 | 1.17, 0.97, 0.65 | 0 |

- **Final combination** (`-qm.gpu_ri_kernel compact -qm.gpu_ri_emulation on -qm.gpu_ri_fit on`) against the baseline
  GPU RI-JK: (H2O)40 36.7 -> 17.0 s (2.2x; build 2137 -> 855 ms, setup 8.0 -> 3.7 s, RSS 16.8 -> 8.5 GB),
  C64H130 134.9 -> 53.0 s (2.5x; build 9593 -> 2917 ms, setup 18.5 -> 10.6 s, RSS 65.9 -> 13.0 GB).
- Against the CPU: (H2O)40 0.57x the CPU local RI-K (30.0 s), 0.49x the CPU exact path; C64H130 0.97x the CPU local
  RI-K (54.8 s, within 2 s) and 0.56x the CPU exact path.
- **The exact GPU path stays far ahead**: 6.3 s and 14.6 s, 2.7x and 3.6x faster than the best GPU RI-JK. For HF/def2-SVP
  on this card RI-JK is not the fast GPU choice; the gain matters where the integral-direct path is not used
  (`-qm.ri jk` asked for explicitly, RI-MP2/double hybrids that reuse the SCF tensor) or slow (not measured here:
  larger bases with f/g functions, where the device direct kernel is slow, root TODO).
- Energies: identical E_elec in every round of a variant; the RI variants print the CPU RI-JK value to the last digit
  (CPU local RI-K differs by its truncation: -2.6e-08 / -1.5e-08 Eh); iterations equal.
- The other per-idea variants (packed + emulation, compact native, compact + emulation, local RI-K with `-gpu cuda`)
  are n = 1 (section 3) plus one interleaved round of Nov 28 15:28-15:44 that ran before the other agent started but
  WITHOUT the guard (scratchpad `logs/campaign_r1_unguarded.out`): (H2O)40 23.1 / 32.7 / 20.0 / 30.6 s, C64H130 - /
  88.0 / 66.4 / 58.8 s; the same round gave 35.8 / 43.1 / 30.7 / 36.6 / 6.3 / 16.9 s (H2O)40 and 100.6 / 116.4 / 54.8 /
  140.4 / 16.5 / 54.5 s C64H130 for the six variants of the table, close to the guarded medians.

## 5. Accuracy and the finite-difference gate

- Device vs CPU on the J/K of the first build (`CURCUMA_QM_GPU_RI_CHECK=1`): benzene compact 3.7e-14 / 1.7e-14
  (max|dJ| / max|dK|), emulated 3.9e-14 / 1.3e-14; PEO8 compact 2.4e-13 / 8.9e-12, compact + emulation 2.4e-13 /
  3.7e-14; urea3-water8 b3lyp compact + emulation 9.5e-13 / 5.2e-13. Synthetic banded tensors (harness against a plain
  CPU loop, n 157-200, negative factor columns): all four device variants <= 1.2e-9 at max|K| 1.2e5 (1e-14 relative).
- Energies: every GPU variant of section 4 prints the CPU RI-JK E_elec to 10 decimals except a 1e-10 Eh flicker of the
  last digit on (H2O)40 (-10567.0531082737/38/39 across variants and the CPU); iteration counts identical.
- **FD gate of the assembled surface** (root CLAUDE.md rule; `-sp -gradient -dump_gradient` against the four-point
  central difference of the `-sp` energies of the same binary and flags, h = 0.005 Angstrom, `-qm.scf_threshold
  1e-10`, `-qm.scf_energy_threshold 1e-12`), urea3-water8, `-gpu cuda -qm.ri jk -qm.gpu_ri_kernel compact
  -qm.gpu_ri_emulation on -qm.gpu_ri_fit on`: HF max |analytic - FD| 3.6e-9 Eh/Angstrom over 4 coordinates; b3lyp
  1.2e-9 over 2 coordinates; limit 1e-6. No GPU fallback in any of the runs. The RI gradient itself is unchanged code
  (`-qm.gpu_ri_grad`); the gate shows that the SCF on the new device path ends on the surface the gradient differentiates.
- **Default paths unchanged**: md5 of the `SCF iter|E_elec|SCF converged` lines of the baseline (`build_cuda`) and the
  branch binary, rerun Nov 29 (scratchpad `gr/md5check.out`), equal for CPU RI-JK ((H2O)20, C16H34, C8H18: E_elec
  -3840.3398907391, -1642.7307197502, -691.8834000592, the values of QM_RI_LOCALK section 12.1), GPU RI-JK packed
  ((H2O)20, C16H34), GPU b3lyp RI-JK (urea3-water8) and, in this rerun, the exact CPU path ((H2O)20). RI-J (CPU and GPU)
  and the GPU direct path have different md5 between ANY two runs of the same binary (baseline RI-J C16H34: three
  hashes in three runs; baseline GPU direct: two in two), so no md5 statement for them; their E_elec agree to 10
  decimals. The exact CPU path also flickered in the earlier check of Nov 28 (the branch binary reproduced the base
  hash in one of three runs).

## 6. What was not ported, and why

- **Local RI-K on the device** (`-qm.ri_k_local`): not ported; a counted fallback. The CPU kernel is host-oriented
  (row sub-blocks with dynamic column tiers, per-(aux group, AO block) orbital lists, an AVX2 in-place pair kernel for
  block pairs whose common orbitals are not one run; QM_RI_LOCALK sections 12-13). On the GPU it would be many small
  GEMMs (24 x 24 result blocks, k of a few hundred), which the emulation cannot accelerate (113-387 GF/s for batched
  small emulated GEMMs here) and native FP64 runs at about 1 TF/s at best. Estimate for C64H130 (selection: X 15.4 %,
  rank 5.1 % of the dense flops, QM_RI_LOCALK 13.5): X 1.35e12 + rank 0.22e12 at ~1 TF/s = ~1.6 s per build plus
  staging, against 2.92 s now with the dense emulated build: at most ~1.8x per build; on (H2O)40 (X 31.8 %, rank
  40.5 % kept: 0.53e12 + 0.34e12 = 0.87e12 flops at ~1 TF/s, against 0.85 s now) no gain. Needs a new device design (grouped batched GEMMs with an
  orbital-padded layout); stopped here.
- **3-index integrals on the device**: not built. The 3-index kernel is 1.3-2.2 s of the setup on these systems; the
  remaining setup after step 5 is (H2O)40 3.7 s (3-index 1.3, zero-fill 0.4, Cholesky 1.0 on one thread beside the
  integrals, solve with transfers 1.8) and C64H130 10.8 s (3-index 2.1, Cholesky 3.0 s of which ~0.9 s past the
  integrals, solve with transfers ~4.7).
- **Metric Cholesky on the device** (cusolver `potrf`): not built; at most ~0.9 s on C64H130 (the part of the
  one-thread host Cholesky that does not overlap the integrals), changes the bits of L.
- **The streamed and FP32 device paths** keep native arithmetic (emulation warned there); `-qm.gpu_ri_kernel compact`
  makes the C64H130 tensor resident, so streaming is no longer needed up to about 2.5x that size on this card.
- **The host eigensolve** of the RI SCF (C64H130: 5.3 s of the 38.7 s SCF loop) stays on the host: the device SCF loop
  (Q-G4) does not take RI; not part of this task.
- **Defaults**: all three switches stay opt-in (`gpu_ri_kernel packed`, `gpu_ri_emulation off`, `gpu_ri_fit off`),
  following the "bitwise or opt-in" rule of the CPU work; making them the default is an operator decision.

## 7. Verification

- **New ctests** (`test_cases/qm_ri/CMakeLists.txt`, modes `gpu`, `gpu_cpu`, `gpu_localk` of `check_qm_ri.py`):
  `qm_gpu_ri_compact_benzene_jk`, `qm_gpu_ri_emulation_benzene_jk` (device J/K vs CPU <= 1e-10, E vs PySCF 1e-8),
  `qm_gpu_ri_compact_peo8_jk`, `qm_gpu_ri_compact_emulation_peo8_jk`, `qm_gpu_ri_compact_b3lyp_uw_jk`,
  `qm_gpu_ri_fit_compact_emulation_peo8_jk` (device vs CPU RI-JK run: J/K <= 1e-10, |dE| <= 1e-9 Eh/atom, same
  iterations, expected texts, no fallback), `qm_gpu_ri_localk_refused` (counted fallback; `-gpu_strict true` exits).
- `ctest -L "qm_gpu|qm_ri" -j4` in the branch build: **321 of 321 passed** (314 in the baseline build + the 7 new),
  none skipped (22.5 min).
- Full `ctest -j8 --timeout 3000` with `CURCUMA` set to the build's binary, branch build against the baseline build
  of `2b93eb36` (same options, same machine; baseline run Nov 28 under no foreign load, branch run Nov 29 22:15 in a
  96 GB memory scope after a quiet window, 26.8 min): baseline 17 failed of 2198, branch 18 failed of 2205 (3
  disabled each). The 17 baseline failures fail in both: `parameter_io_tests`, `test_string_path`,
  `gfnff_gpu_charge_groups` (not in the known list of the task), `gfnff_charge_groups`, `gfnff_cn_zero_guard`,
  `gfnff_xb_gradient_fd`, `gfnff_order_invariance`, `opt_lbfgs_atom_step_cap`, `cli_confsearch_05_seed_cold_bias`,
  `cli_errors_01`-`06`, `cli_sqm_16_scf_criterion_xtb`, `cli_deltaml_04_label_consistency`.
- The one extra failure, `qm_gpu_dft_scf_benzene_b3lyp_direct` (device-direct b3lyp SCF, not touched here): energies
  equal (diff 0), iterations 22 device / 19 CPU against a tolerance of 2. Repeated alone it passed 3 of 3 times on the
  branch (21/20, 20/19, 19/21) and the baseline binary gives the same spread (21/21, 19/21, 20/19, 21/20): both sides
  of the test vary run to run (integral-direct J/K with atomics), so the test is flaky at tol 2; TODO entry added.
  It passed in the label run of the same build.
- Default paths: md5 statements and the FD gate in section 5; `scripts/check_docs.py` reports no new error.

## 8. Not tested

- Any other GPU (only one RTX 5090): the emulation `auto` rule (FP32:FP64 > 4, cc >= 12) is untested on any other
  device; a card with fast FP64 (A100/H100/H200) was not run, there `auto` keeps native FP64.
- ROCm (Dec 30, 2026): `curcuma_rocm_create_qm_ri_v2` (packed and column-compact tensor, `rocm/qm_hip_ri.hip`) and `curcuma_rocm_qm_ri_lower_solve_v2` exist; rocBLAS has no FP64 emulation, so `-qm.gpu_ri_emulation on|auto` runs native FP64 there and the device name says so; checked on one RX 9060 XT (benzene, PEO8: energy vs CPU below 1e-10 Eh, n = 3-4 timings in AIChangelog). Vulkan: no RI port.
- Multi-GPU: the RI objects use one device (`-gpu_device`).
- def2-TZVP and larger bases (only def2-SVP timed; correctness on benzene/PEO8/urea3-water8 def2-SVP in ctest);
  elements beyond H, C, N, O.
- Open shell (UHF/UKS run two `buildJK` calls; they go through the same device object, not separately measured).
- A density factor with negative columns in a real SCF on the compact device kernel (covered only by the synthetic
  harness with 3 negative columns).
- Systems whose compact tensor does not fit the card (falls back to the packed path with a warning; not run).
- `-qm.ri j` with the compact kernel (mode j keeps the packed path by design).
- Timings: n = 3 for section 4, n = 1 for every step of section 3.

## Per-call selection (`-qm.gpu_ri_emulation auto`, 2026-12-04)

AI-generated, machine-tested on one RTX 5090 (cuBLAS 13.4) only; not tested on other GPUs. `on` still emulates every
call, `off` stays the default.

**Rules** (`qm_gpu_emulation.cuh`):
- Exchange GEMM `Y = A^T V` (inner dimension k, nocc columns): emulate if nocc >= 200 and k >= 512. From a grid benchmark
  (m = 1024-65536) and synchronised per-call timings of 13 molecule/kernel cases. Below these shapes the emulated GEMM
  alone is up to 50x slower. The grid also favours nocc >= 384 with k >= 256; not used (no real case measured).
- Rank update `K += X X^T`: one emulated GEMM only if min(10 x operand + 64 MiB, 7.5 GiB) device memory is free before
  the first emulated GEMM, else native SYRK.

**Cause of the memory dependence** (stand-alone benchmark): without enough free memory for its workspace cuBLAS runs the
emulated GEMM as a native GEMM without an error. For the rank update that is twice the flops of the SYRK. The need
measured 6.5-10x the operand size for small operands and at most 6.4 GiB for the large ones. This is probably also what
made emulated calls of the periodic path depend on free memory (not re-measured there). Free memory must be read before
the first build: during a run it drops (aaa-bglc: 13.3 -> 6.5 GiB) while the emulation keeps working.

**J/K time of all builds** (HF, def2-SVP, `-qm.gpu_ri_fit on`, ms, n = 1; ballast = memory held by a second process):

| case | kernel | ballast MiB | off | on | auto |
|---|---|---|---|---|---|
| (H2O)20 | compact | 0 | 1977 | 1205 | 1290 |
| (H2O)40 | compact | 0 | 23151 | 10300 | 10425 |
| (H2O)40 | packed | 0 | 25584 | 12043 | 12063 |
| C32H66 | compact | 0 | 6785 | 5320 | 3840 |
| C64H130 | compact | 0 | 52608 | 32198 | 30014 |
| aaa-bglc | compact | 0 | 40030 | 17977 | 18173 |
| (H2O)40 | compact | 20000 | 22481 | 24783 | 16300 |
| (H2O)40 | compact | 22000 | 24448 | 24938 | 16515 |
| (H2O)40 | packed | 14000 | 25506 | 18212 | 18212 |
| C32H66 | compact | 22000 | 6791 | 8279 | 6797 |

- Energies equal between off / on / auto to <= 3e-10 Eh; (H2O)20 gradient vs off <= 5.5e-11 (largest component).
- `auto` is up to 7 % behind `on` for (H2O)20. The synchronised per-call timings predicted a larger gain of native Y than
  the unsynchronised runs show (reason not investigated); the thresholds rest on those timings and the table above.
- Not tested: TZVP in the final build, nocc > 400, other GPUs; the streamed, FP32 and batched paths do not use the
  emulation.

**Open shell, Kohn-Sham, nocc up to 400** (same build, J/K ms, n = 1). `Y native` / `Y emul.` force the exchange GEMM
(temporary local switch, not in the code); the rank update follows the memory rule in both. `(H2O)40+O2` is a triplet
(n_alpha 209, n_beta 207, <S^2> 2.03 HF, 2.01 B3LYP). def2-SVP unless noted.

| case | kernel | ballast MiB | off | on | auto | Y native | Y emul. |
|---|---|---|---|---|---|---|---|
| B3LYP (H2O)40 | compact | 0 | 26065 | 14929 | 14063 | 20327 | 13927 |
| B3LYP (H2O)40 | packed | 0 | 27612 | 15804 | 15771 | 23397 | 15781 |
| B3LYP C32H66 | compact | 0 | 8131 | 6949 | 5393 | 5390 | 6944 |
| B3LYP aaa-bglc | compact | 0 | 42542 | 23906 | 24057 | 36803 | 23944 |
| B3LYP (H2O)40 | compact | 20000 | 24437 | 28093 (a) | 19001 | | |
| UHF (H2O)40+O2 | compact | 0 | 99911 | 54269 | 55312 | 81501 | 54257 |
| UHF (H2O)40+O2 | packed | 0 | 109806 | 59050 | 59725 | 90530 | 57385 |
| UHF (H2O)40+O2 | compact | 22000 | 96996 | 107462 | 72773 | | |
| UKS B3LYP (H2O)40+O2 | compact | 0 | 95999 | 51985 | 52540 | 78545 | 53038 |
| HF (H2O)80, SV(P), nocc 400 | compact | 0 | 154579 | 51910 | 52705 | 109177 | 51894 |
| HF C96H194, SV(P), nocc 385 | compact | 0 | 184524 | 71806 | 62666 | 62701 | 71775 |

- `auto` is within 4 % of the fastest column in every row (largest: UHF packed) and the fastest with ballast.
- Energies of the modes agree to <= 2e-10 Eh in each case. Gradients of these cases were not compared.
- (a) one counted fallback in that run: device XC setup could not allocate the grid, XC ran on the CPU (`on` only; the
  J/K time is not directly comparable).
- Open shell: the factorisation of the two densities takes 7.6-9.2 s of the J/K time of the UHF/UKS runs (closed shell
  B3LYP (H2O)40: about 0.1 s). Not investigated.
