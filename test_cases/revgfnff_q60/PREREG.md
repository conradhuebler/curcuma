# RWP-Q Q60 PREREG: CUDA plugin ABI 56 on the merge state 8f3f3752 (devel/methods 27b72cc3, skewed cells), CPU vs CUDA parity (written Dec 24, 2026, before any build or run)

AI-generated, machine-tested only. One machine, one GPU (RTX 5080, sm_120): every number is n = 1 machine.
Protocol = Q59 (`test_cases/revgfnff_q59/PREREG.md`; `q60_parity.py`, `q60_farfield.py` are sed copies of the q59 scripts, only names/dates changed).

## Criteria (fixed now)
1. Build: `release_m_cuda` incremental, plugin `libcurcuma_cuda.so` returns 56 from `curcuma_cuda_abi_version`; the merged
   `qm_methods/gfnff_gpu_method_impl.h` and all plugins that can be built here compile (ROCm/Vulkan: only reported if not buildable).
   `-gpu cuda -gpu_strict true` on caffeine, gfnff and revgfnff: exit 0, GPU workspace (and hybrid for revgfnff) announced.
2. Parity: max |dE| <= 1e-10 Eh and max |dg| <= 1e-10 Eh/A over both frames on all 20 device structures (Q45 draw seed 45,
   16 + 4 react) for plain gfnff and revgfnff b2; the structure with a counted fallback (SN2 TS in Q59) reported separately.
3. Large (>= 500 atoms, thin EEQ, 4 threads): water216 (648) and peo201-water500 (2910), neutral and artificially charged
   (+-2), at least 2 large systems on the device of which one charged; same limits. Charged water216 q=-2 may fall back (as Q59: ensemble).
4. Fallback behaviour and strict exit codes as Q59 (b2 hybrid, skiph_off, anion_hyb, react: no fallback; CPU-only switches: counted
   fallback and strict exit 3).
5. NEW skewed cells on CUDA: all ctests in `test_cases/CMakeLists.txt` with triclinic/skew names and the gpu label
   (`gfnff_gpu_pbc_triclinic*`, `gfnff_gpu_md_triclinic*`, `*_cells*`) run once; compared with their target state on devel (pass; exit 77 = skipped).
6. NEW hybrid/ABI check: `-method revgfnff` with a skewed cell is refused at set-up on CPU and with `-gpu cuda -gpu_strict true`
   (not a silent wrong result, not a crash); an orthorhombic box with revgfnff runs on the device (hybrid announced, strict exit 0).
7. GPU ctest `-R "structinv_gpu|gfnff_gpu|eeq_sytrf_cuda|cli_gfnff_06|gpu|cuda" -j4 --timeout 900` with CURCUMA=release_m_cuda/curcuma,
   scripts copied with `/usr/bin/cp -f`; baseline after M4: 231 of 232 passed, 1 skipped. Every deviation explained; red tests touched
   only if the same trivial cause is shown, otherwise reported (revgfnff-MD verbosity-minus-one pattern: not fixed).
8. Far field g r >= 6.5 as Q59 section 5 (1536-atom cluster, limit 1e-10).
9. Not run: ROCm, Vulkan, multi-GPU, dev_* sweep, MD beyond the ctests.

## What would refute
Any |dE| or |dg| > 1e-10 on a device run, a compile error in the merged GPU wrapper, a skewed cell accepted by revgfnff, a
gpu-labelled ctest failing that passes on devel, an ABI mismatch message, a silently ignored switch.
