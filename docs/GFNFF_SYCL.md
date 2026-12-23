# GFN-FF on Intel GPUs (`-gpu sycl`)

🤖 AI-generated, ⚙️ machine-tested on one machine (2x Intel Arc Pro B70, Ryzen 9 9950X3D, Linux 6.18 `xe`, compute-runtime
26.44, oneAPI 2026.2), Dec 23, 2026. Human production testing is pending.

## Build and use

```bash
cmake -DUSE_SYCL=ON .. && make -j4          # icpx and oneMKL SYCL from /opt/intel/oneapi or -DONEAPI_ROOT=...
./curcuma -md x.xyz -method gfnff -gpu sycl
./curcuma -md x.xyz -method gfnff -gpu sycl -gfnff.gpu_split_devices 0,1   # two GPUs
```

The plugin is `libcurcuma_sycl.so`, loaded at run time like the CUDA and ROCm ones; the rest of curcuma keeps its compiler.
`-DSYCL_GPU_TARGETS` lists the devices compiled ahead of time (default `intel_gpu_bmg_g31,spir64`). Any other Intel GPU uses
the `spir64` form, which the driver compiles in every run (about 6 s). The GPU needs FP64, 64-bit atomics and sub-group size 32.

## Structure

Most kernels have no third copy. `scripts/cuda2sycl.py` rewrites the launch and storage syntax of
`ff_methods/cuda/*.cu` at build time; `src/core/energy_calculators/sycl/` supplies the CUDA names on SYCL and oneMKL.

| File | Content |
|---|---|
| `syclrt.h`, `syclrt.cpp` | runtime API, device helpers, kernel launch, copies between GPUs |
| `syclrt_mkl.*`, `syclrt_algo.h`, `compat/` | cuBLAS, cuSOLVER, cuFFT, thrust and cub subset |
| `gfnff_sycl.cpp`, `gfnff_sycl_method.*`, `gpu_plugin_entry_sycl.cpp` | device unit, wrapper traits, C entry points |

Five hot kernels have their own version for Intel GPUs in `sycl/gfnff_kernels_sycl.cu` (list `SYCL_KERNELS` in the script):
`k_coulomb_tiles`, `k_dispersion_compact_rows`, `k_repulsion`, `k_eeq_build_matrix_f32_tiles`, `k_eeq_matvec_f32_tiles`. Same
arguments, formulas, cutoffs and FP64 arithmetic; a change of a formula in the CUDA version must be repeated there.
A change of any other CUDA kernel changes SYCL as well. Constructs the rewriter does not know fail at compile time.

- `-fp-model=precise` is required: the icpx default is fast-math and removes the NaN checks.
- Every GPU has its own context. The two B70 have no peer access, and a shared context failed or hung; copies between GPUs
  go through pinned host memory.
- The EEQ matrix of the projected PCG is stored as packed lower triangle (4 N^2 bytes in FP64, 2 N^2 in FP32).
- `-gfnff.cuda_eeq_fp32 auto|true|false`: `auto` = FP32 on SYCL, FP64 on CUDA. The residual is checked with an FP64 product.
- `-gfnff.dev_li_threads`: threads per atom block of the local-inverse build, GPU-specific (256 on SYCL, 128 on CUDA, ROCm has
  its own constant). Changes the time only. Arc Pro B70, 7320 atoms: 64: 11.3 ms, 128: 7.4, 192: 6.2, 256: 5.9, 384: 5.6,
  512: 6.0, 1024: 8.7 ms per build; same order at 309 and 1410 atoms. Other Intel GPUs not measured.
  One FP64 product takes 423 instead of 827 microseconds at 7320 atoms, because oneMKL `symv` reads the full matrix.

## Measured

Wall time per MD step from the difference of a 600- and a 100-step run (7320 atoms, 16 CPU threads, n = 2 each, range below
0.5 ms), so list rebuilds and the integrator are included:

| Matrix | before the tuning | after |
|---|---|---|
| FP64 (`cuda_eeq_fp32 false`) | 24.0-24.3 ms | 17.0-17.1 ms |
| FP32, residual checked in FP64 (default) | 22.2-22.3 ms | 15.0 ms |

"Before" already contains the first tuned pair kernels. The CPU needs 145 ms. README numbers for this system: RTX 5090 9.9 ms,
RTX 5080 16.4 ms, Radeon 25.0 ms, RTX A4500 39.1 ms; how they were measured is not recorded, so the comparison is approximate.

Kernel times per step (each launch waited for, FP64), first version against tuned:

| Kernel | before | after | change |
|---|---|---|---|
| Coulomb tiles | 4.7 ms | 1.6 ms | near pairs evaluated together, constants kept in registers, far forces summed per sub-group without atomics |
| D4 dispersion | 4.5 ms | 2.3 ms | pairs within the cutoff collected into full groups of 32, fewer FP64 operations, reordered tables |
| Repulsion | 2.3 ms | 0.5 ms | gradient of atom i added once per sub-group |
| Repulsion list | 1.8 ms | below 0.2 ms | row by row, as with a cell |
| EEQ matrix | 1.7 ms | 0.9 ms | near elements evaluated together |
| EEQ products | 7.1 ms | 7.0 ms (FP32: 4.0) | limited by the memory bandwidth, about 540 GB/s |

Traps found on the way: a default-constructed `sycl::context` costs 2 ms (it was in `cudaFree`, about 30 ms per hydrogen-bond
list), `device_global` constants are read again in every loop pass, FP64 to int64 conversion and FP64 `sqrt` are slow on Xe2.
The large register file (256 GRF) did not help.

Dispersion, steps tried on the list kernel (7320 atoms, about 9.4 million list pairs): one reciprocal instead of two and the
energy rounded once per thread 2.78 -> 2.65 ms; fixed-point rounding with one addition (`v + 1.5`, exact at the scale 2^52)
2.54; W and dgw reordered 2.49; queue of the pairs within 50 Bohr (the list reaches 60) 2.29. Slower and dropped: 128 x 128 atom
tiles (4.7 ms, with a pair mask 6.3) and data packed in blocks of four doubles (2.85). 64 to 256 threads per group are equal,
512 and 1024 slower.

Large water boxes with the FP32 matrix. 41472 atoms: after the tuning, difference of a 60- and a 10-step run, n = 2; the same
energies on one and two cards. 77760 atoms: before the tuning, n = 1.

| Atoms | one B70 | two B70 |
|---|---|---|
| 41472 | 0.26 and 0.33 s | 0.29 and 0.29 s (4.2 + 1.8 GB) |
| 77760 | 1.83 s (23.2 GB) (a) | 1.15 s (10.0 + 6.1 GB) |

The second card adds memory; at 7320 atoms it costs time (17.5 against 16.4 ms, n = 1) and at 41472 atoms it gains nothing.

(a) before the packed storage. Host memory was 32 GB at 77760 atoms and is the next limit on this machine (59 GB); larger
systems were not run.

## Tested

- Energy and gradient against the CPU, `-sp`: 118 structures of `test_cases/structures` (metals included), energies equal to
  the 8 printed decimals, gradient within 1.7e-13 Eh/A. Two more (`polymerbuild-fragment-2xx`, `cg-spheres2`) fail on the CPU too.
- MD of the 7320-atom system, 30 steps: energies equal to the CPU to the 6 printed decimals (FP64 and FP32 matrix), two runs
  give the same output.
- `-opt` (lbfgs): caffeine, pep20, jl22-bgal, fi-pyridine equal to 6 decimals, macrocycle-bgal within 1e-6 Eh. The symmetric
  water8 cluster takes another path than on the CPU and did not converge in 500 steps; the energy at the same geometry is equal,
  and with other settings the CPU does not converge either.
- Cell lists against all-pairs searches, 17496 atoms (`check_gfnff_gpu_cell_lists.py`), Ewald and PME: difference 0.
- `-sp` takes its charges from the CPU set-up. The device EEQ solver is covered by the MD comparison: 5 to 20 steps, energies
  equal to the 6 printed decimals for `cholesky`, `ppcg`, `pcg`, `lu`, FP32 matrix, two GPUs, Ewald and PME.
- Finite differences of the assembled energy (6 structures, 12 components each, 0.005 A): within 1.8e-6 Eh/A.
- ctest: `ctest -L sycl`.

## Not tested

Other Intel GPUs, Windows, more than two GPUs, long MD (energy drift), NPT and the device virial,
CUDA and ROCm after the changes of shared files.
The changes in the shared `.cu` files (first-tile argument, packed matrix, tile split) were **not compiled with nvcc**.

## Not implemented

- gfn1, gfn2 and the native QM methods: calculation on the CPU, counted as GPU fallback.
- `solve_method sytrf` and `ldlt` (oneMKL has no `sytrs` on the device).
- Implicit solvent: CPU fallback, as on CUDA. The segmented sort runs on the host.
- The split of one molecule is off unless `gpu_split_devices` is set. With `cuda_eeq_fp32 false` it uses the FP64 column blocks
  of CUDA, which made two B70 slower than one (93 against 36 ms at 7320 atoms) and saved no memory.

`solve_method batched` is disabled on every backend (it dropped the Coulomb coupling between fragments).

## Known problem: several processes on one card

With 4 to 9 processes at a time some hung at their first copy, and the kernel log showed `VM job timed out` and resets of
the copy engine (`bcs`). The plugin sets `UR_L0_V2_FORCE_DISABLE_COPY_OFFLOAD=1` (a value set by the user wins): 48 of 48 parallel
runs then finished, but one later parallel series hung again with kernel resets. Run one process per card.
