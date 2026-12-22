# RWP-Q Q58 PREREG: CUDA plugin ABI 54, CPU vs CUDA parity (written Dec 22, 2026, before any parity run)

AI-generated, machine-tested only. One machine, one GPU (RTX 5080, sm_120), so every number is n = 1 machine.
Protocol = Q45 (`test_cases/revgfnff_q45/q45_parity.py`, REV_GFNFF_GPU.md section 10): per structure one
`-sp -batch true -batch_reuse_topology true -gradient true` run with two frames (frame 1 displaced +-0.02 A, so the
device EEQ runs), CPU vs `-gpu cuda -gpu_strict false` vs `-gpu cuda -gpu_strict true`, `-gfnff.cache_topology false`.

## Criteria (fixed now)
1. Plugin and binary report ABI 54; `-gpu_strict true` revgfnff on caffeine exits 0 with the hybrid announced.
2. Parity: max |dE| <= 1e-10 Eh and max |dg| <= 1e-10 Eh/A over both frames, on >= 16 structures each for
   (a) plain `-method gfnff` and (b) `-method revgfnff` (preset b2). The 16 are the Q45 draw (seed 45, same function);
   the 4 react-relevant Q45 structures are added as extra (20 total). Structures with a counted fallback are reported
   separately and are not counted as parity evidence.
3. Large systems (thin EEQ, >= 500 atoms, `eeq_ppcg_min_atoms` 500, auto): at least 2 structures from `test_cases/structures`:
   bulk/water216-box.sc-s1 (648 atoms), bulk/peo201-water500 (2910 atoms), both for gfnff and revgfnff, same limits.
   For these, CPU and GPU run with 4 threads (1 thread would be too slow); this is a deviation from the 1-thread protocol.
4. No counted fallback in the paths that Q45 states as GPU-capable (b2 hybrid, skiph_off, anion_hyb*, react with
   rev_gpu_react without frag ensemble). Q45 known exceptions: SN2 TS (frag ensemble, 3 variants) -> counted fallback.
5. `ctest -L structinv` CPU-vs-CUDA tests: all pass (the label and its CUDA subset are run with the new plugin; failures
   are reported with the reason, no source change).
6. Matrix of switches added since Q45 (only determined and reported, nothing changed): frag_charge_counterion (+_s_max),
   hb_basicity_scale, pair_repulsion, xbond false, hb_scale_inside/cross/outside, thin EEQ forced (`solve_method ppcg`,
   `eeq_matrix_free`) with the hooks soft charge and coulomb_14_oo_scale, a sample of `dev_*` parameters. Expected from
   code reading (to be checked, not assumed): the first six are CPU-only in MethodFactory = counted fallback; thin hooks
   = host EEQ route. `dev_*` parameters are NOT run (about 60 diagnostics); their status rests on the code only.
7. REV_GFNFF_GPU.md section 10 matrix is the yardstick; deviations from its statements are reported as findings.

## What would refute
Any |dE| > 1e-10 Eh or |dg| > 1e-10 Eh/A on a device run, any silently ignored switch (arm acts on CPU, device run
shows no fallback and CPU-GPU differs), any ABI mismatch message. Post hoc additions are marked "post hoc" in the report.
