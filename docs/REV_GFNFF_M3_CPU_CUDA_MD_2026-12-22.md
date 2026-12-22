# M3: red GPU ctests from the revgfnff MD verbosity rule, and the CPU/CUDA MD split on the 2035-atom crystal (Dec 22, 2026)

AI-generated investigation (Claude), machine-tested only; human review pending. One machine (RTX 5080, sm_120), so every number is
n = 1 machine. HEAD 89ada453, build `release_m_cuda` (plugin ABI 55). No `src/` change, no commit. Preregistration:
`test_cases/revgfnff_m3/PREREG.md`; scripts and small results in the same directory; run directories in scratch (not kept).

## Part A: tests that read calculator lines from `-md`

Operator decision: revgfnff keeps "SimpleMD runs the calculator one level below the run". Tests adapted (MD verbosity +1, comment
with the reason, no threshold or check changed):

| Script (ctest) | Before | After |
|---|---|---|
| `check_eeq_sytrf.py` (`eeq_sytrf_cuda`), MD runs now `-verbosity 2` | 3 of 6 checks fail, only the "sytrf [GPU CUDA" path lines; charges 8.9e-15 / 3.0e-14 / 6.3e-14 e | 6/6 pass, same dq |
| `check_gpu_charge_groups.py` (`gfnff_gpu_charge_groups`), MD runs now `-verbosity 2` | 4 fail, all "device EEQ path reported (no solver line)"; 24 numeric checks pass | 28/28 pass; the PASS lines of the numeric checks are identical (diff) |

`ctest -R "^(eeq_sytrf_cuda|gfnff_gpu_charge_groups)$"` in `release_m_cuda`: 2/2 pass (`ctest_m3.log`). So the red
`gfnff_gpu_charge_groups` (since Q58) has the same cause; nothing non-trivial.

- `eeq_sytrf_cpu` (same script, not in the GPU selection of Q59) fails 4 SP checks before and after the edit: `release_m_cuda` is
  built without LAPACK ("sytrf needs LAPACK ... falling back to the augmented LU"). Build property, unrelated to the edit.
- Other scripts with the same assumption, not edited (ROCm only, cannot be run here): `check_gfnff_rocm_static_cn.py` checks
  "Static-mode captured" (a `CurcumaLogger::info`, level 2, from the calculator) in an `-md -verbosity 2` run: calculator at 1,
  likely muted. `check_gfnff_rocm_split.py` checks "EEQ matrix + PCG matvec on devices" in `-md -verbosity 2` output: level not
  checked, plausibly the same. The ROCm twins `eeq_sytrf_rocm` and the ROCm mode of `check_gpu_charge_groups.py` get the fix above.
- Checked and not affected: `check_adaptive_step.py`, `check_d4_fused_c6.py`, `check_md_time_axis.py` (MD table rows, run-level
  lines), `check_gfnff_gpu_split.py` (`nvidia-smi` lines), `check_gfnff_gpu_cell_lists.py` (device detection only).

## Part B: CPU vs CUDA MD on the 2035-atom crystal

Case: `test_cases/revgfnff_m2/md_diag_cpu/m.xyz` (C1587H448 diamond nanocrystal, `diamond_generator.py`), plain gfnff, ppcg diag,
5 fs at 0.5 fs, CSVR, seed 7 (`runmd.sh`). Compared: the full-precision `m.diag.jsonl` records (record k is written after k + 1
integration steps).

### Answer

- **Real, not a report quantity.** The difference is a different Coulomb energy and different charges; every other term agrees.
- **Already before the merge, and the CPU side is the same on devel.** Pre-merge host (9c605c99, ABI 54) with the ABI-54 plugin
  (built at e0f86ade; no GPU source changed in between) gives a CPU and a GPU trajectory bit-identical to the merged ones; the devel
  CPU build (0b0c6ce2) gives a CPU MD bit-identical to revgfnff's. Classification: "already before the merge". A devel CUDA build
  was not made (not needed for the classification).
- **Cause, located but not fixed:** at the same geometry, the CPU energy calculator, from its second call on, solves a different
  Phase-2 EEQ than its own set-up Phase 2 (first call) on this crystal: 9.6e-6 Eh, max |dq| 7.5e-4 e. The CUDA path reproduces the
  set-up charges in every call (2.4e-12 e). The MD split is this CPU self-inconsistency plus chaotic growth.
- **Second finding (GPU bug, all four structures tested):** a reused CUDA calculator that returns to the exact geometry of the last
  host EEQ solve takes the "geometry unchanged" shortcut and reuses the charges of the last device solve (another geometry):
  +2.7e-5 Eh (caffeine) to +1.45e-2 Eh (water216). Pre-merge identical. MD never returns exactly; batch series, restarts and
  optimiser backtracking can.

### Measurements (n = 1 run each unless stated)

| Comparison (diag records) | record 0 dE / max dq | record 9 dE |
|---|---|---|
| merged CPU 1 thread vs 8 threads | 9.8e-12 Eh / 5e-15 e | 1.3e-11 |
| merged CUDA run a vs run b | 0 / 0 | 0 |
| merged CPU vs CUDA (1 or 8 threads) | 9.57e-6 / 7.59e-4 | 6.43e-5 |
| pre-merge CPU vs pre-merge CUDA | 9.57e-6 / 7.59e-4 | 6.43e-5 |
| pre-merge vs merged, CPU and CUDA | 0 / 0 | 0 |
| devel CPU vs merged CPU | 0 / 0 | 0 |
| `-gfnff.farfield_shortcut false` vs default, each backend | 0 / 0 | 0 |

- Single points on the CPU MD frames 0, 1, 2, 5, 10 with a fresh calculator each: CPU vs CUDA dE <= 1.6e-11 Eh, dg <= 4.1e-14 Eh/A (n = 5).
- `-sp -batch -batch_reuse_topology true` on frames 0-10 (one reused calculator): frame 0 1.3e-11, frames 1-10 9.6e-6 to 9.8e-6 Eh
  (n = 11). Decomposition (frame 1): Bond, Angle, Dispersion, Repulsion, BATM equal to 1e-10; Coulomb -0.2547051359 (CPU) vs
  -0.2547147025 (CUDA). Independent of the solver on each backend (cholesky vs ppcg: 1e-12 Eh, 2e-12 e) and on the CUDA path
  (WP5-A Cholesky and WP7-E ppcg give the same 9.57e-6).
- Self-consistency, frames f0, f0 + 0.02 A noise, f0 with one reused calculator (`selfc.sh`, `selfconsistency.txt`):

| Structure (N) | CPU E(f0, call 3) - E(f0, call 1) | CUDA same | CUDA with `-gfnff.dev_eeq_no_reuse 1` | CPU - CUDA at frame 1 |
|---|---|---|---|---|
| caffeine (24) | 0 | 2.7e-5 | 0 | 4e-14 |
| peo201-chain (1410) | 1.4e-13 | 1.4e-3 | not run | 4e-12 |
| water216 (648) | 2.8e-13 | 1.45e-2 | not run | 1e-13 |
| diamond (2035) | 9.58e-6 | 1.2e-4 | 3.4e-13 | 9.6e-6 |

  With the reuse shortcut disabled the CUDA path is self-consistent, and its call-3 charges equal the set-up charges (2.4e-12 e);
  the CPU call-3 charges differ from them by 7.5e-4 e. CUDA call-3 charges with the shortcut equal the call-2 charges exactly.

### Hypotheses (PREREG)

- H1 report quantity: refuted. The Coulomb energy differs (9.6e-6 Eh) and the diag charges are the charges that produce it.
- H2 HB/XB list: refuted. All non-Coulomb terms agree; M2 saw the same with the HB update forced every step.
- H3 far-field threshold: refuted. `farfield_shortcut false` changes nothing (bitwise); pre-merge pair identical.
- H4 nondeterminism / threads: refuted (CPU 1 vs 8 threads 1e-11, two CUDA runs bitwise equal).
- H5 state of a reused calculator: supported, with the culprit on the CPU side for the split (fresh calculators agree to 1e-11).

### Not established

- Which input of the CPU per-call Phase 2 differs from the set-up Phase 2 on the diamond. The two call sites differ in the CN
  (`topo_info.coordination_numbers` vs `m_last_cn`) and the topology input (`eeq_topology_input` vs `m_eeq_topo_cache`)
  (`gfnff_method.cpp` around lines 2470 and 15767); the verbose print shows only atoms 0-2 (equal). Localising it needs
  instrumentation (`src/` change, not done). Only 1 of 4 structures shows it; why the diamond does is open.
- Which of the two charge sets is the reference behaviour (xtb recomputes the energy charges each call from frozen topology
  parameters and the current CN); not compared against xtb or pprcht.
- The GPU stale-reuse bug: `areEEQChargesCurrent()` keys on the geometry of the last host solve while `getLastCharges()` holds the
  last device solve (`gfnff_gpu_method_impl.h`, "reusing cached CPU charges"); not fixed (no `src/` change). ROCm not checked.
- Side note: `-md` prints the first table row before the loop, so row t and diag record k are offset by one step; not changed.
