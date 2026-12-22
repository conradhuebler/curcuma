# RWP-Q Q59 PREREG: CUDA plugin ABI 55 on the merge state 57ab240c, CPU vs CUDA parity (written Dec 22, 2026, before any parity run)

AI-generated, machine-tested only. One machine, one GPU (RTX 5080, sm_120): every number is n = 1 machine.
Protocol = Q58 (`test_cases/revgfnff_q58/PREREG.md`, `q58_parity.py` copied as `q59_parity.py`): per structure one
`-sp -batch true -batch_reuse_topology true -gradient true` run with two frames (frame 1 displaced +-0.02 A),
CPU vs `-gpu cuda -gpu_strict false` vs `-gpu cuda -gpu_strict true`, `-gfnff.cache_topology false`.

## Criteria (fixed now, identical to Q58 unless marked NEW)
1. Plugin and binary report ABI 55 (disassembly of `curcuma_cuda_abi_version` = 0x37); `-gpu_strict true` revgfnff and gfnff on
   caffeine exit 0 with GPU workspace announced.
2. Parity: max |dE| <= 1e-10 Eh and max |dg| <= 1e-10 Eh/A over both frames on all 20 structures (Q45 draw, seed 45, 16
   + 4 react) for plain gfnff and revgfnff b2; structures with a counted fallback reported separately.
3. Large systems (>= 500 atoms, thin EEQ, 4 threads): water216-box.sc-s1 (648) and peo201-water500 (2910), gfnff and
   revgfnff, same limits. NEW: two charged cases (the manifest holds no charged structure >= 500 atoms): the same two
   geometries with total charge -2 and +2. These are artificial charges (no physical ion); they test the charge constraint
   and the thin/device EEQ with q != 0, not chemistry.
4. Counted fallbacks as Q58: none in b2 hybrid, skiph_off, anion_hyb, react; SN2 TS (frag ensemble) counted fallback expected;
   switch matrix arms (counterion, hb_basicity, pair_repulsion, xbond_off, hb_scale_cross, thin_*) as Q58 (CPU-only = counted
   fallback, strict exit 3).
5. `ctest -L structinv -j4` and `ctest -R "gpu|cuda|cli_gfnff_10" -j1` as Q58; expected failures: the 7 CPU failures
   (AlCl3, plumbane) of Q58. NEW: they are compared with a baseline build WITHOUT GPU (`release_m`, CPU build, same
   source HEAD if it is current, else stated) by running the same 7 tests there; same failure + same numbers = pre-existing.
6. NEW: far-field threshold g r >= 6.5 (commits 282bc24b, 44841eb5): run the ctests `gfnff_gpu_farfield*` / `gfnff_gpu_fa*`
   and any water-box/periodic GPU test they cover, report pass/fail and their stated CPU-GPU differences.
7. Not run: `dev_*` sweep, ROCm, Vulkan, multi-GPU, MD.

## What would refute
Any |dE| > 1e-10 Eh or |dg| > 1e-10 Eh/A on a device run, silently ignored switch, ABI mismatch message, a structinv failure
absent in the CPU-only baseline. Post hoc additions are marked "post hoc".
