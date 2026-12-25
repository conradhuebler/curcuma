# RWP-Q Q61 PREREG: CUDA plugin ABI 57 on the merge state 2c4da429 (devel/methods 12f09780, SYCL techniques), CPU vs CUDA parity (written Dec 25, 2026, before any build or run)

AI-generated, machine-tested only. One machine, one GPU (RTX 5080, sm_120): every number is n = 1 machine.
Protocol = Q60 (`test_cases/revgfnff_q60/PREREG.md`; `q61_parity.py`, `q61_farfield.py` are sed copies of the q60 scripts).

## Criteria (fixed now, same limits as Q60)
1. Build: `release_m_cuda`, `cmake .` then full `make -j24`, exit 0; `libcurcuma_cuda.so` returns 57 from `curcuma_cuda_abi_version`.
   Old plugins saved to `/tmp/claude-1000/q61old/`. `-gpu cuda -gpu_strict true` on caffeine, gfnff and revgfnff: exit 0, workspace (+ hybrid) announced.
2. Parity: max |dE| <= 1e-10 Eh and max |dg| <= 1e-10 Eh/A over both frames on all 20 structures (19 on the device, SN2 TS counted fallback), plain gfnff and b2.
3. Large (>= 500 atoms, 4 threads): water216 (648), peo201-water500 (2910), neutral and charged; >= 3 large systems on the device, one charged; same limits.
4. Fallback behaviour and strict exit codes as Q60 (b2 hybrid, skiph_off, anion_hyb, react: none; CPU-only switches: counted, strict exit 3).
5. NEW rev paths after devel row-list builder / SoA kernels (default on CUDA): b2 with hb_coop_term and qassist active, rev repulsion blend
   (blend list aligned with the device-built list), react hybrid; verified through criterion 2 arms (acts vs plain/B0 reported) plus a dedicated
   check on structures where hb_coop_term / blend is active (E_hbcoop != 0 reported on CPU).
6. NEW >= 4000 atoms: mixture2.xyz (6200 atoms) CPU `-threads 4` (partitions 4 per thread) vs CUDA, plain gfnff and b2:
   |dE| <= 1e-9 Eh (summation order), |dg| <= 1e-10 Eh/A.
7. GPU ctest `-R "structinv_gpu|gfnff_gpu|eeq_sytrf_cuda|cli_gfnff_06|gpu|cuda" -j4 --timeout 900`, CURCUMA=release_m_cuda/curcuma, scripts copied
   with `/usr/bin/cp -f`. Baseline Q60: 779 tests, 777 passed, 2 skipped, 0 failed. Deviations explained; reds touched only for the trivial
   revgfnff-MD verbosity-minus-one cause, else reported.
8. Far field g r >= 6.5 as Q60 (1536-atom cluster, limit 1e-10).
9. `-method revgfnff -gpu cuda -gpu_strict true` on caffeine: ok. `-gpu sycl`: rejected / counted fallback (no SYCL plugin here): reported only.
10. Not run: ROCm, Vulkan, SYCL, multi-GPU, dev_* sweep, MD beyond ctests.

## What would refute
Any |dE| or |dg| above the limits on a device run, a compile error in the merged GPU code, a blend/list misalignment (large dE only for b2, not plain),
an ABI mismatch message, a gpu ctest failing that passed in Q60.
