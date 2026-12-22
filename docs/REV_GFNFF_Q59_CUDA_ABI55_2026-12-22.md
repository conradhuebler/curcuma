# RWP-Q Q59: CUDA plugin rebuilt for ABI 55 on the merge state, CPU vs CUDA parity of gfnff and revgfnff (2026-12-22)

AI-generated, machine-tested only; human review pending. Repetition of [Q58](REV_GFNFF_Q58_CUDA_ABI54_2026-12-22.md) on HEAD
57ab240c (merge of devel/methods, plugin ABI 55, GPU Coulomb far-field threshold g r >= 6.5 on CPU and device). No `src/` change,
no commit. One machine (RTX 5080, sm_120, CUDA 13.4), so every number is n = 1 machine. Energies Eh, gradients Eh/A.
Pre-registration (written before the runs): `test_cases/revgfnff_q59/PREREG.md`; scripts and small results in the same directory.

## Answer

- Build: `release_m_cuda`, `make -j24` exit 0, 6 min 41 s wall (incremental). `libcurcuma_cuda.so` returns 0x37 = 55 from
  `curcuma_cuda_abi_version` (disassembly). The previous plugin pair was copied to scratch before the build (not needed).
  `-gpu cuda -gpu_strict true` on caffeine, `gfnff` and `revgfnff`: exit 0, GPU workspace and (revgfnff) hybrid announced.
- Parity, 20 structures (n = 19 on the device per arm; the 20th is the SN2 TS with a counted fallback, as in Q45/Q58):
  plain gfnff max |dE| 6.9e-13, |dg| 1.3e-13; revgfnff b2 7.4e-13, 2.2e-13. Limit 1e-10: met. Same values as Q58 to the digits shown.
- Fallbacks: none in b2 hybrid, `skiph_off`, `anion_hyb`, `react`, `dev_d4_compact`; SN2 TS only. Switch matrix as in Q58
  (CPU-only switches: counted fallback, 20 of 20, strict exit 3; thin EEQ forced: strict exit 3 on all 20).
- Large systems (>= 500 atoms, 4 threads, auto thin EEQ on CPU): neutral water216 (648) and peo201-water500 (2910): max |dE| 7.6e-12,
  |dg| 3.3e-12 (gfnff and b2). Charged (new, see 3): peo201-water500 with total charge +2: 7.6e-12 / 1.3e-12 on the device, no fallback (n = 1).
- Tests: `ctest -L structinv -j4`: 834 tests, 829 pass, 5 fail, all 316 `structinv_gpu`/`structcomp_gpu` pass; the 5 failures are
  CPU force-field tests and fail identically (same numbers) in the CPU-only build `release_m` (section 4). GPU ctest: 770 tests, 4 fail,
  6 skipped; two failures are new against Q58 (section 4).

## 1. Method

`q59_parity.py` = `q58_parity.py` (per structure one `-sp -batch true -batch_reuse_topology true -gradient true` run with two frames,
frame 1 displaced +-0.02 A, three runs per arm: CPU, GPU non-strict, GPU strict, `-gfnff.cache_topology false`, 1 thread; large set 4
threads) plus the charged large variants and post hoc arms. The 20 structures are the Q45 draw (seed 45) plus the 4 react structures.

## 2. Small set (n = 20 structures per row)

| arm | acts | max dE, dg (device runs) | counted fallback | strict exit 3 |
|---|---:|---|---:|---:|
| PLAIN | - | 6.86e-13, 1.26e-13 | 1 | 1 |
| B0 (b2) | - | 7.37e-13, 2.16e-13 | 1 | 1 |
| skiph_off / anion_hyb | 2 / 3 | same as B0 | 1 | 1 |
| react (+ rev_gpu_react) | 4 | 7.19e-13, 2.16e-13 (n = 20) | 0 | 0 |
| thin_b0 / thin_plain / thin_soft / thin_c14 | 0 / - / 1 / 0 | 7.3e-13, 1.1e-11 / 4.5e-12 (thin PCG tolerance) | 1 | 20 |
| counterion, hb_basicity, pair_rep, xbond_off, hb_scale_cross | 0, 2, 4, 0, 4 | CPU path (0) | 20 each | 20 each |
| dev_d4_compact 1 | 0 | same as B0 | 1 | 1 |

## 3. Large systems (n = 4 cases, 4 threads) and charged cases

| case | arm | max dE | max dg | device |
|---|---|---|---|---|
| water216 (648), q = 0 | PLAIN / B0 | 6.1e-13 / 5.8e-13 | 3.3e-12 | yes |
| peo201-water500 (2910), q = 0 | PLAIN / B0 | 7.6e-12 / 7.4e-12 | 1.1e-12 | yes |
| peo201-water500, q = +2 (artificial) | PLAIN / B0 | 7.5e-12 / 7.6e-12 | 1.3e-12 / 9.4e-13 | yes |
| water216, q = -2 (artificial) | all | 0 (CPU result) | 0 | NO: counted fallback |

- `thin_soft`, `thin_c14` on the same cases: dE <= 8.1e-12, dg <= 3.3e-12; strict exit 3 (eeq_matrix_free ignored on the device, as Q58).
- The manifest holds no charged structure >= 500 atoms (bulk entries have charge None); the charged cases are the same geometries with an
  artificial total charge (tests the charge constraint and EEQ with q != 0, not ion chemistry).
- Finding: with default `frag_charge_model ensemble`, every charged water216 variant and peo201-water500 with q = -1 takes a counted
  fallback ("blends 6 charge variant(s) ..., single placement only"); strict exits 3. Only peo201-water500 q = +2 ran on the device by default.
  Post hoc (not in PREREG): `-gfnff.frag_charge_model reference` makes the charged cases run on the device, n = 3 (water216 q = +1,
  q = -1, peo201-water500 q = -1): plain 5.9e-12 / 3.4e-12, b2 5.9e-12 / 5.7e-14, no fallback, strict exit 0.
  So charged >= 500 atoms on the device: n = 4 cases (1 default, 3 with the reference model).

## 4. Tests

- structinv (`ctest_structinv.log`, 218 s): 5 fail: `structff_aluminium_trichloride_uff/uff-d3/qmdff`, `structff_plumbane_uff/uff-d3`.
  Baseline (`release_m`, CPU-only build, rebuilt to HEAD 57ab240c with `make -j16`, USE_CUDA=OFF; `ctest_baseline7.log`): the same 5 fail
  with identical numbers (AlCl3 rotation invariance of the gradient 4.482 Eh/A, FD 1.338e-2 Eh/A; compared by `diff` of the failing
  lines for uff, qmdff, plumbane uff). So they are pre-existing CPU failures, independent of the GPU plugin; cause not investigated.
  The 2 Q58 failures `structcomp_aluminium_trichloride_gfn1/gfn2` pass now, in both builds (reason unknown; possibly the merge).
- GPU ctest (`ctest -R "gpu|cuda|cli_gfnff_10" -j1`, `ctest_gpu.log`, 1882 s): 770 tests, 4 fail, 6 skipped.
  Same as Q58: `gfnff_gpu_charge_groups`, `eeq_sytrf_cuda` (report-line checks, "no solver line"); skips `gfnff_gpu_split_equals_single`
  (one GPU), `cli_gfnff_10_gpu_eeq_scope_flags` (still skipped with the right binary).
  NEW against Q58: `gfnff_gpu_eeq_localinv_clamp` (2 of its checks: 235 atoms host build with the clamp, 2035 atoms with the clamp; the
  device PCG converges in 7-11 iterations in both, the expected log lines "(host build)" / "device clamp ... repaired 1 solve" are absent;
  the check without the clamp passes) and `cli_wavefunction_02_scf_state_file_gpu`.
  Cause of the second: CLI ctests resolve the binary via `test_utils.sh`, which takes `release/curcuma` (Nov 16 build) first unless
  `CURCUMA` is set, so the 14 `cli_*` tests in this selection ran the wrong binary. Rerun with `CURCUMA=release_m_cuda/curcuma`
  (`ctest_cli_rerun.log`): 15 tests incl. `cli_gfnff_09_farfield_shortcut`: 14 pass, 1 skipped (`cli_gfnff_10`), 0 fail.
  Q58 probably has the same effect for its `cli_*` entries (not checked). `gfnff_gpu_eeq_localinv_clamp` calls the right binary
  (path argument) and is a real failure of two log-line checks; cause not established (no clamp repair message appears, host or
  device). Not compared with devel/methods.

## 5. Far-field threshold g r >= 6.5 (post-merge)

- `gfnff_gpu_farfield` (1536-atom non-periodic water cluster, shortcut on vs off, both on the device, limit 1e-9): passes (1.1 s).
  `cli_gfnff_09_farfield_shortcut` (CPU bit-identity on/off): passes with the right binary.
- Direct CPU vs CUDA (`q59_farfield.py`, same cluster 8x8x8, 4 threads, two frames): plain gfnff dE 8.3e-12, dg 2.9e-12; b2 8.4e-12, 2.9e-12;
  with `-gfnff.farfield_shortcut false` the same numbers to all digits shown (n = 1 cluster). Limit 1e-10 met.
- Periodic cells: the periodic hybrid does not use these kernels (Ewald), so the threshold is not exercised by `gfnff_gpu_pbc_hybrid`;
  no periodic far-field comparison was run. The water boxes of section 3 are non-periodic xyz.

## 6. Not checked / deviations

- ROCm, Vulkan, multi-GPU, MD with the new switches, FD of the GPU gradient, periodic far field, metals, open shell, `dev_*` sweep.
- Large set ran with 4 threads (1 thread too slow), structinv with `-j4`, small set with `--jobs 4` (Q58: 2); all as stated in PREREG or
  irrelevant to results. Charged large cases are artificial charges. The post hoc `reference` arms were added after seeing the ensemble fallback.
- `release_m` was rebuilt (CPU only) for the baseline; its earlier binary (Dec 21) was not kept.
