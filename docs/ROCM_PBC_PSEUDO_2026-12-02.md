# ROCm: FP64 pseudo-diagonalisation with a periodic cell (Dec 2, 2026)

AI-generated code and measurement, machine-run (🤖, ⚙️). Follows point 4 of
[ROCM_SCF_CONTROL_2026-11-30.md](ROCM_SCF_CONTROL_2026-11-30.md), where the FP64 pseudo step was switched off with a
cell because it broke the periodic ROCm gradient. Machine: one RX 9060 XT (gfx1200), branch `feature/rocm-potential`,
HEAD `438e2779` plus the change described here, built in a separate build directory (Release, ROCm, hipBLASLt). Every
GPU run held `flock /tmp/claude-1000/rocm-gpu.lock`.

## Cause

The periodic gradient (`XTB::calculateGradientPeriodic`, `xtb_periodic.cpp`) forms the energy-weighted density as
W = C diag(f eps) C^T from the resident eigenvectors and `m_wfn.eps`, in all three of its routes: the device H0/Pulay
stage (`h0PulayGradientPeriodic`, weights `focc * eps`), the device GEMM (`energyWeightedDensity`) and the host GEMM.
This is exact only if the occupied columns of C diagonalise the occupied block G_oo = C_o^T F C_o.

The FP64 pseudo step (`pseudoRotateOrthonormalise`, `rocm/xtb_hip_context.hip`) rotates occupied against virtual
vectors and then S-orthonormalises by a Cholesky factor. The occupied space is right (density and energy are right), but
the occupied columns are mixed among themselves, G_oo is not diagonal, and `dEps` holds Rayleigh quotients of the
vectors before the rotation. The cell-free device gradient covers this with W = C_o (2 G_oo) C_o^T (`w_from_goo`); the
periodic gradient has no such branch.

Evidence (water dimer, 8 A cell, `-scf_threshold 1e-9`, `CURCUMA_PSEUDO_TRACE=1`, n = 1 per method): with the plain
FP64 pseudo step, max |G_oo off-diagonal| is 4.0e-4 Eh (gfn1, 7 steps) and 7.1e-3 Eh (gfn2, 8 steps) and stays at that
value to three digits through every FP64 pseudo step: it comes from the first step, which starts from the FP32
eigenvectors, and nothing later rotates within the occupied block. The energy matches the CPU (|dE| <= 2e-15 Eh), the
gradient does not (2.1e-4 and 4.0e-3 Eh/A), as in the Nov 30 report.

Hypotheses checked and excluded by the same runs: the FP32 pseudo step alone (`-scf_pseudo_diag_fp64 false`) gives
1.1e-10 / 3.1e-11 Eh/A, so the cell-dependent S, Cholesky factor or Fock matrix are not wrong in FP64; the energy is
right, so no `pot_pbc` potential term is missing from the F that the step uses.

## Change

- `pseudoDiagStep64`: with a cell, after the rotation and while F is still in `dF`, `psRitzOccupied` computes G_oo
  (two GEMMs), diagonalises it (`rocsolver_dsyevd`, no x no), sets C_o <- C_o U and the occupied entries of the
  Rayleigh quotients to the eigenvalues of G_oo. Then C_o diag(2 e) C_o^T = C_o 2 G_oo C_o^T, the W of `w_from_goo`,
  and the density is unchanged. Virtual vectors are not touched.
- Switch `-xtb.rocm_pbc_pseudo_fp64 off|raw|ritz` (per context; an environment variable until Dec 3, 2026), default `ritz`. `off` restores the gate of
  Nov 30, 2026 (no FP64 pseudo step with a cell); `raw` runs the step without the rotation (diagnostic, wrong periodic
  gradient; with `CURCUMA_PSEUDO_TRACE` it prints G_oo of the unrotated C). Without a cell the switch has no effect and
  the code path is the former one.
- A failure in the rotation (BLAS, syevd, info != 0) is a failed pseudo step after the rotation (return -1): the full
  FP64 solve of the step runs and pseudo steps are switched off for the run, as for the other pseudo-step failures.

## Results

`test_pbc_xtb_gpu_parity rocm` (10 cases: water dimer 8 and 12 A, water trimer 6.5 A, 216 H2O 18.6 A, caffeine 14 A,
gfn1 and gfn2; `scf_threshold 1e-9`; limits 1e-8 Eh, 1e-8 Eh/A, 1e-7 Eh), worst case over the 10 cases against CPU:

| mode | passes | max abs dE (Eh) | max abs dG (Eh/A) | max abs dXi (Eh) |
|---|---|---|---|---|
| `off` (gate of Nov 30) | 10 of 10 | 3.9e-12 | 2.1e-10 | 1.1e-9 |
| `ritz` (default) | 10 of 10 | 3.6e-12 | 3.4e-10 | 6.5e-10 |
| `raw` | 0 of 10 (20 failed checks) | 6.8e-12 | 1.8e-2 | 6.0e-1 |

The `raw` failures show that FP64 pseudo steps are taken in all 10 cases.

FD gate, caffeine in a 14 A cell, central differences h = 0.005 A of `-sp` energies (`-scf_threshold 1e-10`) against
`-dump_gradient`, atoms 1 to 5, x/y/z (n = 15 components per row):

| method | ROCm `ritz` | CPU | ROCm `raw` |
|---|---|---|---|
| gfn2 | 4.18e-5 | 4.18e-5 | 1.39e-2 |
| gfn1 | 4.10e-5 | 4.10e-5 | not run |

ROCm and CPU residuals agree to three digits; the residual is the truncation error of the difference quotient (as in
ROCM_SCF_CONTROL_2026-11-30.md section 3).

Wall time, 216 H2O in 18.6 A, `-sp -dump_gradient`, default threshold, alternating `off` and `ritz`, one warm-up,
n = 3 each (seconds, median / min / max):

| method | `off` | `ritz` | SCF iterations | off vs ritz |
|---|---|---|---|---|
| gfn2 | 2.29 / 2.28 / 2.29 | 2.25 / 2.19 / 2.25 | 10 and 10 | dE 1.6e-11 Eh, dG 1.3e-7 Eh/A |
| gfn1 | 2.80 / 2.80 / 2.82 | 2.69 / 2.69 / 2.71 | 9 and 9 | dE 2.4e-11 Eh, dG 1.4e-7 Eh/A |

The three gradient files of each mode are byte-identical. The difference between the modes is at the level of the
default SCF threshold. On the water dimer (`-scf_threshold 1e-9`) gfn2 took 16 iterations with `ritz` against 15 with
`off` (n = 1), gfn1 12 and 12.

Former path: with `-xtb.rocm_pbc_pseudo_fp64 off` the `-dump_gradient` files equal those of the plugin built
before the change (same host binary) byte for byte in 8 of 8 cases (caffeine and water dimer without a cell, water
dimer 8 A and caffeine 14 A, gfn1 and gfn2); without a cell the default gives the same bytes (caffeine, 2 of 2).

`ctest -R "rocm|xtb|sqm|scf|pbc" -j1` with the new plugin: 334 run, 332 passed (14 of them skipped, CUDA only), 2 disabled;
failed `gfnff_rocm_charge_groups` (`ModuleNotFoundError: numpy`) and `cli_sqm_16_scf_criterion_xtb` (CPU test), both
known before the change. `pbc_xtb_gpu_parity_rocm`, `pbc_xtb_gpu_fallback_rocm` and `pbc_xtb_gpu_combinations_rocm` pass.

## Not tested

- Cells larger than 648 atoms, open-shell or charged cells (they use the host-driven loop, where the FP64 pseudo step
  is not taken), elements beyond H/C/N/O, `-opt` and MD with a cell, other GPUs.
- Wall time only on the 216 H2O box; whether the extra syevd (no x no) costs more than it saves on large cells is
  not measured.
- The CUDA backend has the same periodic W construction; its FP64 pseudo step is off by default there
  (`-scf_pseudo_diag_fp64` default false) and was not examined.
