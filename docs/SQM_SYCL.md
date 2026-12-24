# gfn1 and gfn2 on Intel GPUs (`-gpu sycl`)

🤖 AI-generated, ⚙️ machine-tested on one machine (2x Intel Arc Pro B70, Ryzen 9 9950X3D, oneAPI 2026.2), Dec 24, 2026.
Human production testing is pending. Build, requirements and GFN-FF: [GFNFF_SYCL.md](GFNFF_SYCL.md).

```bash
./curcuma -sp x.xyz -method gfn2 -gpu sycl      # also gfn1, -opt, -md
```

## Structure

`scripts/cuda2sycl.py` rewrites `qm_methods/cuda/xtb_gpu_context.cu` and `xtb_gpu_integrals_device.cuh` at build time. No kernel is
written a second time.

| File in `src/core/energy_calculators/sycl/` | Content |
|---|---|
| `xtb_sycl.cpp` | device unit: the rewritten CUDA context |
| `xtb_sycl_method.cpp` | host code `xtb_gpu_method.cpp` under SYCL class names (`xtb_sycl_names.h`) |
| `syclrt_mkl.*` | cuBLAS and cuSOLVER calls on oneMKL |

## Tested

`-gpu sycl -gpu_strict true` against the CPU, `ctest -L sycl` (script `test_cases/scripts/check_xtb_sycl.py`):

- 112 structures up to 231 atoms with charge and spin of the manifest, both methods, default SCF threshold: energies equal within
  1e-8 Eh (printed digits), gradients within 1.2e-5 Eh/A. The gradient difference comes from the SCF threshold: with
  `-scf_threshold 1e-9` the 40 checked structures agree within 1.4e-9 Eh/A. Failures: see below.
- ALPB, GBSA and COSMO water, spin polarisation, FP64 only, H0 guess (caffeine, triplet methylene): within 6e-10 Eh/A.
- 64 waters with a cell: within 1.1e-10 Eh/A. MD of two molecules, 5 and 10 steps: equal printed energies.
- Finite differences of the device energy (caffeine, iodomethane, 6 components each): within 5.2e-6 Eh/A, printed digits.

Failures: square H4 with gfn2 (degenerate frontier orbitals) does not converge with mixed precision, it does with
`-scf_mixed_precision false`. `cg-spheres2` and `polymerbuild-fragment-2xx` fail on the CPU too.

## Times

Single point with gradient, SCF time, n = 1, one card against 16 CPU threads:

| Atoms | gfn2 one B70 | gfn2 CPU | gfn1 one B70 |
|---|---|---|---|
| 231 | 0.38 s | 0.69 s | - |
| 648 (water) | 0.74 s | 0.92 s | 1.5 s |
| 1410 | 7.5 s | 7.0 s | 17.5 s |
| 2910 | 56 s | - | - |

80 % of the 1410-atom run is the eigensolver of oneMKL. Alone (FP64 / FP32): n = 2800 2.2 / 1.0 s, n = 5800 21 / 11 s, while a
matrix product of n = 5800 takes 0.29 / 0.018 s.

## Not tested, not implemented

- Two cards for one molecule, large-system modes, long MD, `-gpu_eigen_strategy`, NPT.
- `syevdx` (part of the spectrum) runs the full solver: oneMKL has no divide and conquer for a part.
- Native ab-initio QM. The CUDA source got three explicit `nullptr` arguments and other include paths, not compiled with nvcc.
