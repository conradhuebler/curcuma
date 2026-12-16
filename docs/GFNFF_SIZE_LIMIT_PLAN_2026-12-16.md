# Plan: largest GFN-FF systems on one workstation, then lgfnff (Dec 16, 2026)

🤖 AI-written plan (Claude), agreed direction of the operator: first exhaust unmodified `gfnff` on one RTX 5090 (32 GB)
and 256 GB RAM, then `lgfnff`. Sizes marked "expected" are estimates, not measurements.

## Starting point

`baa1d801`, RTX 5090, Core Ultra 9 285K, 16 threads, `-md -gpu cuda -gpu_strict true`, PEO inputs, n = 1, step time from
a 2-step and a 22-step run. Script and raw data: `bench_gfnff_gpu.py` and `results_2026-12-16_rtx5090/` in
`/home/conrad/src/curcuma_large_systems/` (outside the repository).

| atoms | FP64 step / VRAM | `cuda_eeq_fp32` step / VRAM | set-up |
|---:|---:|---:|---:|
| 12690 | 0.030 s / 5.9 GB | 0.030 s / 1.9 GB | 2.6 s |
| 25380 | 0.113 s / 10.4 GB | 0.107 s / 4.5 GB | 9 s |
| 50760 | 0.363 s / 26.1 GB | 0.394 s / 13.2 GB | 36 s |
| 100110 | refused | refused | host peak before the refusal 43 GB |

## Phase A: limits without code changes

- A1 Bisect the largest system that runs MD on the 5090, FP64 and FP32 (new inputs between 50k and 100k).
- A2 CPU with `-gfnff.eeq_matrix_free true`: 100k, then 200k. Time per step, set-up, peak RSS. Expected limit ~240k (dense Phase-1 matrix).

## Phase B: gfnff, code

| Step | Content | Expected result | Size of work |
|---|---|---|---|
| B1 | CUDA EEQ, FP32: matrix as lower-triangle tiles, symmetric matvec with fixed reduction order. Tile layout usable by B4 | 100k runs on the 5090 with a stored matrix; half the bytes per CG iteration | medium |
| B2 | Same storage for FP64 | ~75k in FP64 | small after B1 |
| B3 | Measure what fills the VRAM at 100k after B1 (D4 list, repulsion list, fragment blocks) and reduce the largest | margin above 100k | small to medium |
| B4 | Fallback without a full matrix: tiled Cholesky on the B1 buffer (CUDA: FP32 factor + FP64 refinement) and on the CPU packed blocks. Today a PCG failure needs N x N (CPU: `expandPackedPhase2`, 320 GB at 200k) | a PCG failure at large N is solved or ends with a clear error | large |
| B5 | Phase-1 EEQ without the dense matrix (LG3 of the lgfnff design: exact reformulation, rounding only) | the 4 N^2 host set-up peak is gone (160 GB at 200k); prerequisite for > 240k | medium to large |
| B6 | CUDA PCG matrix-free as a mode beyond the B1 limit (tile kernel for the product exists) | 200k on the 5090; step time open | medium |
| B7 | Remaining N^2 set-up scans (LG2: bond list, torsions, angle helpers) | shorter set-up at 100k-200k, bitwise | medium |

Order: A1, A2, B1, B2, B3, B5, B6, B4, B7. B4 moves forward as soon as a real PCG failure appears.

## Acceptance for every step of phase B

- Default path below the new thresholds bitwise unchanged, or the change is declared as rounding only and measured.
- Charges, energy and gradient against the FP64 full-matrix path at sizes where that runs; FD check of the assembled gradient.
- Two identical GPU runs give identical bits.
- A failure injected into the PCG exercises the fallback (B4).
- Time and memory before/after on the same machine, n >= 3 for any speed claim.
- At the largest size: an MD run of at least 1000 steps, not only 20.

## Phase C: lgfnff (after B)

Base: [LGFNFF_DESIGN_2026-12-16.md](LGFNFF_DESIGN_2026-12-16.md). B5 and B7 already deliver LG3 and LG2.

- C1 LG4 sparse Coulomb/EEQ on the CPU. An uncompiled draft is parked (git stash, and a patch file in the results directory above).
- C2 Lever comparison before fixing defaults: `fsw` against `sfneu`, radii (20/30/40 Bohr), D4 switch and radius (LG5), list skin.
- C3 LG6: no N^2 buffer left.
- C4 LG7: CUDA port.
- C5 LG8: acceptance campaign (conformer energies, NVE, density, R_g against the scatter of gfnff).
- Later, separate decisions: charged fragments, periodic cells (PME), FMM.

## Status (Dec 16, 2026, evening)

- **A1 done** (`baa1d801`, bisection over PEO chains of 1410 atoms, 22 MD steps, n = 1 per size): largest running system
  56400 atoms in FP64 (57810 refused), 81780 with `cuda_eeq_fp32` (83190 refused). Data: `gfnff_cuda_limit_baa1d801.csv`.
- **B1 implemented, uncommitted**, behind `CURCUMA_EEQ_FP32_PACKED=1` together with `-gfnff.cuda_eeq_fp32 true`
  (`cuda/eeq_solver_gpu.cu`, `cuda/gpu_utils.cpp`). Measured, n = 1, 20 steps:

| atoms | FP32 full: step / VRAM | FP32 packed: step / VRAM | set-up packed |
|---:|---:|---:|---:|
| 25380 | 0.107 s / 4.5 GB | 0.103 s / 3.4 GB | 9 s |
| 50760 | 0.394 s / 13.2 GB | 0.399 s / 8.4 GB | 35 s |
| 100110 | refused | **1.54 s / 25.8 GB** | 148 s (host peak 44 GB) |

- No step-time gain at 25k/50k although the matvec reads half the bytes; which part limits the step is not profiled.
- Checked at 25k, 10 MD steps (`check_gfnff_gpu_packed.py` in the measurement directory): same PCG iterations and residual
  as the full FP32 matrix, |d<Epot>| 1.4e-12 Eh, two packed runs bitwise equal (trajectory file and averaged energies).
- Open for B1: gradient/charges at full precision and FD check, MD >= 1000 steps at 100k, a ctest, a PARAM instead of the
  environment variable, behaviour when the PCG fails at a size without a full matrix (B4).
- Next: A2 (CPU matrix-free, 100k and 200k), then B2.

## Decisions (Dec 16, 2026, operator)

- GPU matrix-free EEQ (B6) moves ahead of B2. Behind `CURCUMA_EEQ_GPU_FREE=1|2`; written, not yet compiled or run.
- After B6: hybrid split. Buffers that are large and gain little on the GPU go to the host, first the nfrag^2 buffers
  (`cuda/eeq_solver_gpu.cu` around line 4292, int product). Test with PEO in water; PEO alone does not show them.
- lgfnff targets both periodic cells and isolated droplets: shared short-range part, PME far field with two boundary
  conditions, periodic first (reference: existing Ewald sum), then free space (reference: gfnff up to 100k atoms).
  This replaces the cutoff-only basis of C1. Review: `lgfnff_gutachten_fable_2026-12-16.md` in the results directory.
- Before lgfnff code: offline estimate of the truncation error from gfnff charges, smallest eigenvalue, parameter identity.
