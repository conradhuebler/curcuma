# GFN-FF CPU set-up memory peak (Dec 16, 2026)

Status: 🤖 AI-generated, ⚙️ machine-tested (one Ryzen 9 9950X3D, one RTX 5080 for the CUDA SP gate). Human production
testing pending. Branch `feature/gfnff-large-systems`, commits 0d689c45 (P1), d1e89735 (P2-1), 3adc17ea (P2-2),
008ef1fb (P2-3). All levers are class A: energies, gradients, MD trajectories and the topology cache are bitwise
those of cdca1e06.

## Diagnosis (P1)

`CURCUMA_GFNFF_MEMCP=1` (or verbosity 3) prints `GFNFFMEMCP` lines at both q-loop passes, around the Phase-1 matrix
(`eeq:p1_matrix_built`, `eeq:p1_after_solve`) and the Phase-2 distances, matrix and solve (`eeq:p2_*`), with the
non-empty EEQ buffers in MiB (`EEQSolver::memoryReport()`). Print only.

The set-up peak was the Phase-1 matrix of q-loop pass 2 on top of what pass 1 left behind (peo chains, 8 threads):

| Item at the peak (pass-2 Phase 1) | 25k MiB | 50k MiB | 100k (N^2 scaled, GiB) |
|---|---|---|---|
| Phase-1 matrix, dense (N+nfrag)^2 | 4921 | 19686 | 76.5 |
| Phase-2 matrix of pass 1, packed upper blocks | 2464 | 9843 | 38.2 |
| EEQ own distance buffer of pass 1, N(N+1)/2 | 2457 | 9829 | 38.2 |
| localinv preconditioner | 13 | 25 | ~0.05 |
| PCG scratch (N^2/64 doubles, transient) | ~75 | ~300 | ~1.2 |
| measured VmHWM | 10045 | 39868 | 150.4 (measured 154062 MB) |

Everything else of the set-up (D4 list, repulsion, torsions, workspace) stays below the steady-state RSS.

## Levers

- **P2-1** packed Phase-1 matrix: on the projected-PCG path (N >= 1024) the Phase-1 atom block is stored as
  `PackedUpperBlocks` (as the Phase-2 matrix since H5), the constraint rows as the atom -> fragment map. The CG product
  uses the dense tile kernels on views into the block rows (`m_ppcg_packed_tiles`, address modulo 64 B kept), not the
  fused Phase-2 kernel, so the charges stay bitwise. A direct-solver fallback expands the full A first
  (`m_packed_fallback_expand`; tested with `-gfnff.eeq_ppcg_max_iter 2`). Plugin ABI 40.
- **P2-2** set-up Phase 2 with inline distances: the own distance buffer is gone. The H4 inline form (explicit FMA)
  changed the set-up charges in the last bit (gradient md5 differed, class B, rejected); the inline build now has a
  mode with the buffer's statement `sqrt(dx*dx + dy*dy + dz*dz)` (`setInlineDistancesPlain`). Plugin ABI 41.
- **P2-3** Phase 1 borrows the Phase-2 block storage (same layout) and hands it back; not with `eeq_fp32` or
  `eeq_matrix_free`.
- Rejected: freeing all Phase-2 storage before each Phase 1 (bitwise, 25k HWM 7589 -> 5710 MiB, but set-up param
  12091 -> 12281 ms, n = 3, separate spans: the pages are touched again).

## Measurements (8 threads)

25k SP, n = 3 (median): HWM 10045 -> 7589 (P2-1) -> 5704 (P2-2) -> 5708 MiB (P2-3, = steady state); set-up
topo/param 5398/12106 -> 5390/12091 -> 5120/11555 -> 5001/11279 ms.

50k MD 3 steps, verbosity 3, n = 1: standard HWM 39890 -> 16698 MB (RSS 16149 -> 16145); `eeq_matrix_free`
30048 -> 10376 MB (RSS 6311 -> 6317).

100k MD 3 steps (P2-3 binary, n = 1, MemAvailable 164 GiB before each run): standard HWM 154062 -> 52846 MB
(RSS 51524 -> 51538); `eeq_matrix_free` 116388 -> 39848 MB (RSS 13285 -> 13279). The before values are the runs of
cdca1e06 in `run100k_off` and the C2 notes. The process HWM exceeds the last `GFNFFMEM` line by 0.5-1.3 GB at 50k and
100k (after the last step; not broken down).

## Remaining peak

Standard: the steady state (packed Phase-2 matrix 0.5 N^2 plus D4/repulsion lists). `eeq_matrix_free`: the packed
Phase-1 matrix (0.5 N^2 doubles; 9.8 GB at 50k, ~38 GiB at 100k), above the steady state. A matrix-free Phase 1 would
need the topological distances per product (Dijkstra rows) and is not done.

## Tested / not tested

Tested: 10 gate structures (SP + 5-step MD), peo_12k, polymer_2x, 3000-step caffeine MD, `eeq_matrix_free`,
`eeq_fp32`, PCG fallback, CUDA SP (caffeine, peo201-water500, polystyrene20), ctest
`gfnff|structinv|gradient|method_catalog|param` 386/386. Not tested: ROCm, Vulkan (not built; shared host code only,
device code untouched), RTX 5090, multi-GPU, periodic cells, `topology_mode auto`/react rebuilds during MD beyond the
gate's react case, charged multi-fragment systems above 1024 atoms, `frag_charge_model ensemble` at large N.
