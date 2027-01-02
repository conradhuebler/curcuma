# gfn1/gfn2 on the CPU with localised occupied orbitals (`-large_system_mode local`)

Dec 28, 2026. 🤖 AI-generated, ⚙️ machine-tested on one machine; human production testing is pending.
Code: `xtb_local_density.{h,cpp}`, `xtb_pieces.{h,cpp}` in `src/core/energy_calculators/qm_methods/`. Test: `ctest -R xtb_local_density`.

```
curcuma -sp big.xyz -method gfn2 -large_system_mode local                                # reach 12 Bohr
curcuma -sp big.xyz -method gfn2 -large_system_mode local -large_system_reach_bohr 14    # closer to the full result
```

## Idea

Divide-and-conquer after Yang (the former `-large_system_mode dc`, removed on Dec 29, 2026) takes the density of each core from its own sub-system and adds the parts up.
The result is not idempotent, and its error falls only slowly with the buffer. Here the sub-systems give the start only:

1. The molecule is cut at single bonds into pieces of about 80 functions; the occupied orbitals of the pieces are the first guess of C.
2. For each Fock matrix of the SCF the first-order correction X of all occupied orbitals together is solved by conjugate gradients,
   `F X - S X G + sigma S C (C^T S X) = -(F C - S C G)`, `G = C^T F C`, with the orbitals of the pieces as the preconditioner.
3. The density is `P = 2 C (C^T S C)^-1 C^T`, idempotent up to the cut of the orbitals.

Each orbital has coefficients only on blocks of about 100 functions that come closer than the reach to its own block. This reach is the
one approximation. Error of the band energy at a fixed Fock matrix (1410 atoms, numpy prototype):

| reach or buffer | Yang | + coupled second order | one coupled rotation, orbitals not cut |
|---:|---:|---:|---:|
| 6 Bohr | 41 mEh | -0.12 mEh | 0.0005 mEh |
| 10 Bohr | 4.5 mEh | -0.00002 mEh | 0 |
| 14 Bohr | 0.16 mEh | 0 | 0 |

Details that were needed:

- Orbitals cut at the reach are not orthonormal at the minimum of the energy. The metric is kept (`Inv`) instead of orthonormalising them.
- Mixing occupied orbitals with each other leaves a small force because of the cut, and the orbitals drifted for hundreds of steps. Once
  the corrections are small (below 3e-4, or no longer falling) the reference orbitals stay, and the density depends on F only.
- Residuals are made in FP64, the conjugate-gradient steps run in FP32 (2910 atoms: 12.1 s to 6.6 s, together with the looser limit of the
  steps, 0.02 to 0.1).

## Accuracy

gfn2 unless noted, against the eigensolves of the same binary. dG: largest difference of a gradient component, Eh/Angstrom.

| system | reach 8: dE / dG | reach 12: dE / dG |
|---|---|---|
| 1410 atoms, polymer | -222 uEh / 1.9e-4 | 3.4 uEh / 6.7e-6 |
| 2910 atoms, polymer in water | -220 uEh / 1.7e-4 | 3.5 uEh / 6.4e-6 |
| 648 atoms, water (0 K) | 0.1 uEh / 2.5e-7 | 0.2 uEh / 2.5e-7 |
| polypeptide, 20 units | 6.0 uEh / 7.4e-5 | 0.2 uEh / 2.0e-6 |
| polystyrene, 20 units | -45 uEh / 1.4e-4 | 0.0 uEh / 6.0e-6 |
| `complex`, 231 atoms (0 K) | 0.0 uEh / 2.3e-7 | 0.0 uEh / 2.3e-7 |

- 1410 atoms by reach 6, 7, 8, 9, 10, 12 Bohr: -980, -612, -222, -96, -39, 3.4 uEh. The energy is not variational: it can lie below the full one.
- 3000 atoms of water at the default thresholds: 0.6 uEh, dG 1.6e-5 (SCF threshold, not the reach).
- gfn1, 1410 atoms, reach 12: 14.6 uEh, dG 6.3e-6.
- **The orbitals are filled as at 0 K.** The normal SCF smears at 300 K, which matters for a small gap: `complex` (0.32 eV) differs by
  12.8 uEh and dG 4.9e-4 from the run at 300 K and by 0.02 uEh and 2.3e-7 from the run with `-electronic_temperature 0`.
- **The gradient is not the exact derivative of the approximate energy where the reach cuts.** Difference quotients, 1410 atoms, three
  components: up to 1.4e-5 Eh/Angstrom off at 12 Bohr, 2.1e-4 at 7 Bohr; below 4e-6 where nothing is cut. Energy conservation in long NVE runs is therefore open.

## Time

gfn2, 8 threads, single point with gradient, one run each, wall time.

| atoms | eigensolves | local, reach 12, before | local, reach 12, now | peak memory now |
|---:|---:|---:|---:|---:|
| 1410 (polymer) | 1.6 s | 2.6 s | 1.1 s | 0.60 GB |
| 1500 (water) | 1.3 s | - | 1.9 s | 0.69 GB |
| 2910 (polymer in water) | 8.5 s | 6.6-7.7 s | 3.3 s | 1.25 GB |
| 3000 (water) | 7.8 s | 8.4 s | 3.9 s | 1.54 GB |
| 10200 (water) | not measured | 46 s | 20 s | 6.9 GB |
| 11280 (polymer) | not measured | 22.5 s | 10.7 s | 4.9 GB |
| 12900 (water) | not measured | 62 s | 27 s | 9.2 GB |
| 15000 (water) | not measured | 82 s | 35 s | 11.6 GB |

It pays from about 1400 (polymer) to 2000 atoms (water). Below that the eigensolves are faster and exact. "Before" = the state before the
changes of the next section (Dec 28, 2026). In water 12 Bohr is still a large part of the box at 3000 atoms: 5 times the atoms take 9 times as long.

### Time per SCF step (Dec 28, 2026)

The block products ran at 400 (FP64) and 900 Gflop/s (FP32) on 8 cores, about half of what the cores can do. What was changed:

- **Own kernel for the block products** (`tile_products.h`) instead of Eigen's: a block is copied to aligned panels once and multiplied with all
  blocks that meet it. This needs the products ordered by the rows of the result; ordered by columns, every block of the left factor is
  loaded again for each column. FP64 400 to 1050, FP32 900 to 2000 Gflop/s, the density 2.1 times as fast.
- **The shift of the occupied orbitals acts on the rows within the reach only** (`apply()`): C^T S D and S C (..) take half the time or less. The operator
  stays symmetric, the solution of the linear equations is the same, the number of steps too.
- **S C after a step from S C before it plus S X in FP32**, X = the small correction, instead of a new FP64 product.
- **Start charges by conjugate gradients on an FP32 matrix** (`D4ChargeModel::startCharges`), only with `local`: 2300 to 540 ms before the SCF at 11280
  atoms, charges within 1.3e-5 e of the factorisation, which is still used when the steps fail.

Energies agree with the state before within 1e-7 Eh, gradients within 1e-8 Eh/Angstrom (3000 and 11280 atoms), same number of SCF steps.

**Processors without AVX-512**: `local` ran only where the eigensolve in parts runs (then AVX-512 on AMD). It now runs on every x86-64 Linux build and picks the kernel at
run time: AVX-512, AVX2 with FMA, or plain loops. Measured on the same processor (Ryzen 9 9950X3D, 8 threads) with the other kernels switched on by
`CURCUMA_AVX512_PRODUCT=0 CURCUMA_SIMD=avx2|plain`; **not run on a processor that has no AVX-512**:

| atoms | eigensolves, LAPACK | local, AVX2 | local, plain loops | local, AVX-512 |
|---:|---:|---:|---:|---:|
| 648 (water) | 0.5 s | 1.1 s | - | - |
| 1410 (polymer) | 6.8 s | 2.5 s | - | 1.1 s |
| 1500 (water) | 4.9 s | 4.8 s | - | 1.9 s |
| 3000 (water) | 36.9 s | 9.2 s | 15.1 s | 3.9 s |
| 11280 (polymer) | not measured | 20.1 s | 30.7 s | 10.6 s |

The eigensolve in parts runs with AVX2 too since the same day (1410 atoms 2.4 s, 1500: 1.9 s, 3000: 12.4 s, [SQM_THREADING.md](SQM_THREADING.md#avx2-kernels-dec-28-2026)): with
AVX2 `local` pays from about 2500 atoms.

AVX2 and AVX-512 gave the same gradient to the last printed digit. macOS and Windows builds have no kernel for the blocks of atom pairs
(`xtb_gradient_shellpair.h` is Linux only): there `local` still falls back to the eigensolves with a warning.

Peak memory, first version and after the changes of Dec 28, 2026 (energies and gradient files are the same to the last digit, in both modes):

| atoms | first version | now |
|---:|---:|---:|
| 1410 | 0.93 GB | 0.60 GB |
| 5640 | 6.05 GB | 2.53 GB |
| 11280 | not measured | 5.2 GB |
| 10200 (water) | more than 12 GB | 7.4 GB |
| 15000 (water) | more than 12 GB | 11.6 GB |

The figures for 11280 and 10200 atoms were taken before the last of the steps below.

- The overlap is made as a full matrix only when an eigensolve needs it (`m_s_pairs`, `completeOverlap()`).
- The pair table of the three-body dispersion comes from `calloc` without huge pages: pages without a pair inside the cutoff take no memory.
- `H0Data::hscale`, a full matrix of zeros that nobody read, is gone; this saves its memory in every mode and on the GPU path as well.
- Of the shell-resolved Coulomb matrix only the upper triangle is stored (`m_gamma_upper`), all that `gammaTimes()` reads: 1.6 GB at 15000
  atoms. The other matrix that grows with the square of the size is that of the EEQ start charges (8 bytes per pair of atoms), freed before the SCF.
- Matrices of the solver that are not needed at the same time share their memory (`TilesT::shape`, argument `with`).
- After the SCF the solver keeps only what the energy-weighted density needs (`LocalDensity::release()`).

**Molecular dynamics: `-scf_extrapolation local` saves SCF steps, orbitals of the geometry before would not.** 1410 atoms, gfn2, 8 threads,
14 steps of 1 fs without a thermostat, one run each, whole run:

| density | `-scf_extrapolation` | SCF steps per geometry (from the 5th) | time |
|---|---|---:|---:|
| local | none | 9 | 29.5 s |
| local | gauss | 7 to 10 | 30.9 s |
| local | aspc | 7 to 8 | 28.0 s |
| local | local | 6 to 7 | 25.1 s |
| eigensolves | local | 5 to 6 | 15.9 s |

- With the default settings `local` and the eigensolves take the same number of SCF steps at each of 11 geometries (1410 and 231 atoms): the
  charges decide it, not the orbitals. A start from the orbitals of the geometry before could save only the orbitals of the pieces and the
  first orthonormalisation, 76 of 1600 ms per geometry (5 %), and the drift of the cut orbitals could add up. Not built.
- Total energy after 14 fs: the four extrapolations agree within 0.03 mEh; the eigensolves are 0.2 mEh lower. All of them lose 88 mEh in these
  14 fs, from an unrelaxed start with a step of 1 fs. No long run was made.
- `CURCUMA_LOCAL_ACCURACY` 0.2 and 0.35 instead of 0.1 take more SCF steps and save no time (25.1 and 26.7 s).

Threads, before the changes of the time per step (gfn2, energy only, one thread per core, one run each, wall time; speed-up against the fewest threads of the row):

| system | 1 | 2 | 4 | 8 |
|---|---:|---:|---:|---:|
| 1410 atoms, local | 15.6 s | 8.0 s | 4.3 s | 2.4 s (6.6x) |
| 1410 atoms, eigensolves | 9.1 s | 4.9 s | 2.7 s | 1.7 s (5.4x) |
| 2910 atoms, local | 46.4 s | 23.8 s | 12.6 s | 7.2 s (6.5x) |
| 2910 atoms, eigensolves | - | 29.9 s | 16.8 s | 10.4 s (2.9x of 4x; local 3.3x) |

## Subnormal numbers in the CPU kernels (Dec 31, 2026)

The blocks far from an orbital hold numbers below the smallest normal float (1.2e-38). The CPU takes a microcode assist for each operation on them
(2910 atoms: 862 million `fp_assist.any`, after the change 487), and the FP32 tile kernel ran at about a fifth of the peak rate. The OpenMP threads of
`LocalDensity` now set FTZ and DAZ (`FlushSubnormals` in `xtb_local_density.cpp`) and restore the state afterwards. x86 only.

`local` on the CPU, gfn2 unless named, single point with gradient, 8 threads (i9-10980XE), wall seconds of the whole run, the two binaries alternating, 3 runs each:

| atoms | before | with the flush | energy | largest gradient difference |
|---:|---:|---:|---|---:|
| 1410 (polymer) | 2.22 | 2.19 | equal to 1e-8 Eh | 2e-14 Eh/Angstrom |
| 1410, gfn1 | 2.37 | 2.37 | equal | 7e-14 |
| 2910 (polymer in water) | 12.05 | 6.52 | equal | 4e-10 |
| 7320 (polymer) | 44.0 | 17.3 | equal | 4e-10 |

With `-gpu cuda` (one A4500, same setup) the whole run hardly changes: 2910 atoms 6.33 to 6.27 s, 7320 atoms 16.4 to 16.2 s. At these sizes `local`
on the CPU (6.5 and 17.3 s) is now close to `local` with the card; the GPU table below gives its CPU column without the flush. What is left of the
CPU run at 7320 atoms (one run): conjugate gradients 5.1 s, residuals (FP64) 4.4 s, orthonormalisation 2.2 s, density 1.7 s, pieces and overlap 0.8 s.

The CPU times in the sections above and below, up to the GPU table, were taken without the flush and were not re-measured, except where named.

## Correction steps on an NVIDIA GPU (Dec 30, 2026)

`-gpu cuda -large_system_mode local` runs the conjugate-gradient steps (FP32) on one card (since the section "Residual on the card" also the residual); integrals, Fock matrix, residuals (FP64), orthonormalisation,
density and gradient stay on the CPU. No device eigensolver and no resident SCF loop are set up. Code: `cuda/xtb_gpu_local.cu` behind `xtb_local_device.h`,
plugin ABI 72; it must stay the loop of `LocalDensity::Impl::rotate`.
`-gpu sycl` (Dec 31, 2026) uses the same file through `sycl/xtb_local_sycl.cpp`. First version, batched products by oneMKL: one Arc Pro
B70, 8 threads, median of 3 with the flush (merged tree of Dec 31), whole run, CPU steps / card: 1410 atoms 1.15 / 1.56 s, 2910 atoms
3.28 / 3.36 s, 7320 atoms 8.70 / 8.28 s (the same as measured before the flush, one run each); energies within 3e-8 Eh, gradient within 2e-9 Eh/Angstrom. Before this the combination warned "it has no GPU path" and ran the exact solve on the GPU.

**Own block-product kernel (Dec 31, 2026).** The products are now an ESIMD kernel (`sycl/xtb_local_kernel_sycl.cpp`, the host side
`sycl/xtb_local_product_sycl.h`; CUDA keeps cuBLAS): one launch per product, a hardware thread sums all terms of a piece of one result
tile in registers; transposed products get their fixed A tiles (pieces U, S C) transposed once per solve. Micro benchmark, 110 x 72 tiles
with 64 terms: 9.4-10.7 TF/s against 5.4-6.3 TF/s with `oneapi::mkl` `gemm_batch`, 13 x 7 tiles 1.6 against 0.44 TF/s; 128 and 150 rows
are slower than oneMKL (6.2/7.2 against 7.5/8.3). In a real run (one B70, gfn2, 8 threads, 2 runs) the correction steps took
196 / 530 / 1212 ms against 377 / 609 / 1210 ms with oneMKL at 1410 / 2910 / 7320 atoms; whole run 1.23-1.38 / 3.31 / 8.31 s against
1.56 / 3.36 / 8.28 s (CPU steps 1.14 / 3.32 / 8.76 s). No gain at 7320 atoms. Device against CPU steps
(`CURCUMA_LOCAL_DEVICE_CHECK`, gfn1 and gfn2 1410 atoms, gfn2 2910): largest difference of the correction 1.1e-7.
A global size that is not a multiple of 16 makes the SYCL runtime wrap a kernel in its range-rounding variant, which fails to build
for an ESIMD kernel ("Internal linker error"); the kernel rounds its size itself.

gfn2, single point with gradient, 8 threads (i9-10980XE), one RTX A4500, wall seconds of the whole run, median of 3 (spread at most 0.4 s):

| atoms | `-gpu cuda` (exact) | local, CPU | local, `-gpu cuda` |
|---:|---:|---:|---:|
| 1410 (polymer) | 2.5 | 2.2 | 2.7 |
| 2910 (polymer in water) | 7.5 | 12.1 | 6.4 |
| 7320 (polymer) | fails (one run) | 44.0 | 16.5 |

- Correction steps alone, one run each: 2910 atoms 7.6 to 1.4 s, 7320 atoms 31.5 to 3.4 s; 1410 atoms no gain.
- GPU against CPU steps: energy within 5e-8 Eh, largest gradient component difference 1.6e-8 Eh/Angstrom (gfn2 1410, 2910, 7320; gfn1 1410: 4.8e-8).
  `CURCUMA_LOCAL_DEVICE_CHECK=1` runs both on the same input and prints the largest difference of the correction (1410 atoms: 1.5e-8 at most).
- The blocks are padded with zeros to the largest one and multiplied by `cublasSgemmBatched`.
- Not done: more than one card, Vulkan (warns and uses the CPU; SYCL and ROCm: sections below); residuals, orthonormalisation and density (FP64) on the CPU. No ctest for
  the device path. Not run: molecular dynamics, charged systems, cards other than the A4500.

## Residual on the card (Dec 31, 2026)

The device now makes the right-hand side of the steps too (`C^T F C`, `(C^T S C)^-1` twice, `S C H - F C (C^T S C)^-1`) in FP32, and keeps `S`, the orbitals
of the pieces and the block lists of a geometry. `LocalCgInput` gets `C`, `Inv`, `S_id`, `U_id`; without `C` it takes `G`, `R`, `g` as before. Plugin ABI 74.

- FP32 changes the correction by about 6e-7 (`CURCUMA_LOCAL_DEVICE_CHECK=1`). The default SCF threshold (2e-5) and 1e-6 converge, **1e-7 does not** (2910 atoms,
  1350 steps). The device makes the residual only with `scf_threshold` >= 1e-5, not with `-scf_criterion xtb`, and for at most 25 SCF steps of a geometry;
  otherwise the host makes it in FP64 and the card does the steps only.
- One A4500, 8 threads, gfn2 single point with gradient, wall seconds, 3 runs: 1410 atoms 2.7 to 2.2, 2910 atoms 6.3 to 4.8, 7320 atoms 15.9 to 12.3.
- Energies within 5e-8 Eh of the CPU, largest gradient component difference 4e-7 Eh/Angstrom (gfn2 1410, 2910, 7320; gfn1 1410); with thresholds 1e-7 to 1e-9
  and a +2 charge at 1e-8: 1.5e-8. MD, 20 steps at 1410 atoms: same Epot to 6 decimals, coordinates within 1e-6 Angstrom.
- Probe on the CPU (FP32 block products and sums): orthonormalisation and density in plain FP32 are wrong by 5e-5 to 7e-5 Eh at 2910 atoms, so both stay
  on the host. An incremental form is untested.
- Not run in this section: more than one card, other cards than the A4500, longer MD.

**On an Intel GPU (Jan 1, 2027).** The same kernels through `scripts/cuda2sycl.py`, the products with the ESIMD kernel above. With the block lists
resident, `upload()` runs once per geometry, but `S C` and `C` change in every SCF step: the transposed copies of the ESIMD path were those of an
earlier step (device check 1.2e-3; energies and all ctests passed). `solve()` now resets them (`turned`), the check is 2e-6 again.

One Arc Pro B70, 8 threads, gfn2 single point with gradient, wall seconds of the whole run, one run each:

| atoms | local, CPU | local, `-gpu sycl` | `-gpu sycl` before the residual |
|---:|---:|---:|---:|
| 1410 | 1.17 | 1.23 | 1.23-1.38 |
| 2910 | 3.34 | 2.67 | 3.31 |
| 7320 | 8.68 | 6.74 | 8.31 |

Energies agree to the 8 printed digits, largest gradient component difference below 7e-7 Eh/Angstrom. A tiny molecule takes 0.36 s with `-gpu sycl`
against 0.02 s without (3 atoms, start of the card). Ctest `xtb_local_device_{sycl,cuda}` runs the device check on the 1410 atoms (limit 5e-5); the CUDA
one was not run yet.

## Orthonormalisation and density on the card (Jan 2, 2027)

The state that made the increments of the next section too slow on the card stays there now (FP64): `S C`, `E = C^T S C - 1` and the density `P`. The device
gets no new data for them; it adds the FP32 changes (`S X`, `dE`, `dP`), makes `(C^T S C)^-1` by the same series and returns it with `P`. Plugin ABI 76,
`LocalCgDevice::residentState()`; a solver without it (SYCL, ROCm) runs as before. Same rule as the FP32 residual (`scf_threshold` >= 1e-5, at most 25 SCF
steps). **The density on the card is opt-in** (`CURCUMA_LOCAL_DEVICE_DENSITY=1`), the metric is the default. A metric of 1e-2 or more, or a failure of the card, falls back to the host, which rebuilds `S C` from `C`.

| A4500, 8 threads, single point with gradient, wall seconds, n = 3 | before | metric on the card | metric and density |
|---|---:|---:|---:|
| gfn2, 2910 atoms | 5.07 | 4.55 | 4.35 |
| gfn2, 7320 atoms | 12.58 | 11.27 | 10.87 |

- Energy differences to the host path: metric alone <= 4e-7 Eh; with the density 0.8e-6 to 2.1e-6 Eh (1410, 2910, 7320 atoms; gfn1 2910: 3.5e-7), n = 1-3.
  Largest gradient component difference 2.7e-7 Eh/Angstrom. Compared elementwise at 1410 atoms, `P` of card and host differ by at most 2.4e-8, made in the
  first step on the card and not growing afterwards; **its cause is not found**.
- MD, 10 steps at 1410 atoms: same energies as the host path to 1e-5 K in T. Both fallbacks were forced once with the card (2910 atoms). A too large metric
  with a fixed reference was not forced.
- Default: metric on the card, density on the host. `CURCUMA_LOCAL_DEVICE_DENSITY=1`: density on the card too (opt-in). `CURCUMA_LOCAL_HOST_ORTHO=1`: both on the host.
- Not run: other cards, more than one card, longer MD or optimisations, SYCL: compiles without changes, local device ctests 19/19 and GFN-SYCL 39/39 on two Arc Pro B70 (reported by the Intel session,
  Jan 2); ROCm not compiled with these changes.
- Tried and dropped: size classes for the block products instead of padding to the largest block. cuBLAS needs almost the same time for a product of
  96x48x96 as of 110x72x110 (0.24 against 0.29 us, batches of 2000), and more batches cost more than the saved flops: 7320 atoms, all steps 2.1 s padded,
  2.3 to 3.8 s with classes.

## Orthonormalisation and density in FP32: increments only (Dec 31, 2026)

Written as a change on the FP64 state of the step before, both phases tolerate FP32 (CPU probe, 2910 atoms, error against FP64): `E = E0 + X^T (S C) + (S C0)^T X`
9e-8 Eh and 9e-8 Eh/Angstrom, `P = P0 + 2 [dC W C^T + C0 W dC^T + C0 dW C0^T]` 1e-6 Eh and 1e-6 Eh/Angstrom; same SCF steps, also at threshold 1e-7.

- **On the card it does not pay (A4500, PCIe 3).** Device `S X` and `E` at 7320 atoms: 1.39 s (0.87 s transfers, `S C` alone is 192 MB per step, about 6.5 GB/s)
  against 1.04 s on 8 CPU threads; dropping the second upload of `S C` would give about the CPU time (computed from the parts, not run). Not merged. The density
  was not built on the device; an estimate from the same transfer rate puts its gain below 1 s at 7320 atoms. Resident FP64 state would remove most transfers.
- **Kept: the inverse metric in FP32** (`V = Inv - 1`, `invert()`), on the CPU. Alternating, 3 runs each: 2910 atoms 6.49 to 6.40 s, 7320 atoms 17.20 to
  17.00 s; energy within 6e-8 Eh, largest gradient component difference 6e-8 Eh/Angstrom.

## Correction steps on an AMD GPU (Jan 1, 2027)

`-gpu rocm -large_system_mode local` runs the same steps as CUDA (residual in FP32 with `scf_threshold` >= 1e-5, then the conjugate-gradient
steps) on one card. Code: `rocm/xtb_hip_local.hip` (HIP port of `cuda/xtb_gpu_local.cu`, entry `curcuma_rocm_create_xtb_local_cg`), hook in
`XtbHipComputationalMethod`; no ABI change. 🤖, ⚙️ one RX 9060 XT (gfx1200), 8 of 10 threads, gfn2 single point with gradient, 0 K filling.

- Block products: own kernel (one launch per product, one work group per 64-row piece of a result tile over all its terms, the whole
  width of up to 96 columns in registers). rocBLAS `sgemm_batched` in layers (`CURCUMA_LOCAL_HIP_GEMM=rocblas`) is slower: correction
  steps (trace, n = 1 each) 2910 atoms 1.84-1.90 s (n = 2) against 2.38-2.39 s (n = 2), 7320 atoms 4.28 against 5.52 s, 1410 atoms 0.69 against 0.70 s.
- Wall seconds of the whole run, median of 3 (spread at most 0.19 s; one of the three ROCm runs at 309 atoms took 0.37 s):

| atoms | local, CPU | local, `-gpu rocm` |
|---:|---:|---:|
| 309 (peptide) | 0.58 | 0.78 |
| 1410 (polymer) | 3.25 | 2.01 |
| 2910 (polymer in water) | 9.18 | 5.58 |
| 7320 (polymer in water) | 21.82 | 12.45 |

- Card against CPU steps, one run each: energy within 0.07 uEh, largest gradient component difference 6.7e-7 Eh/Angstrom, same number of
  conjugate-gradient steps (gfn2 309, 1410, 2910, 7320 atoms; gfn1 309, 325, 1410, 2910). Exception polystyrene (325 atoms, gfn2): the SCF
  ends one iteration later (12 against 11), energy within 0.01 uEh, gradient 8.5e-6, CG steps 24 against 21; that is the SCF threshold.
- `CURCUMA_LOCAL_DEVICE_CHECK=1`: largest difference of the correction 0.9e-6 to 2.0e-6 (gfn2 325, 1410, 2910; gfn1 1410), about 2-3 times the CUDA value.
- A refusal (tested with `CURCUMA_LOCAL_DEVICE_MAX_MB=50` at 1410 atoms) prints "GPU steps failed ... CPU from here on" and the CPU takes
  all steps; same energy as the CPU run. It is not counted as a GPU fallback (the same holds for CUDA).
- Not run: MD, charged systems, other cards, thresholds below 1e-5, more than one card. No ctest for the device path.

## Charged systems

Dec 28, 2026. The solver needs to know how many electron pairs belong to each piece (`planPieces()`):

- Ammonium and carboxylate are known by their bonds. For everything else an odd number of electrons marks a charged piece, the EEQ start
  charges give the sign, and what is then missing to the total charge goes in pairs to the pieces whose start charge fits best (Mg2+).
- A wrong place would leave an occupied level above an empty one. This is tested at the start and once more near convergence; the
  eigensolves take over then, with a warning.
- With formal charges the solver takes orbital pairs up to 2 Bohr beyond the reach. Without them Mg2+ with OH- in water was off by -220 uEh and
  1.6e-4 Eh/A. Neutral molecules do not gain from them.
- The density now contains every pair of the metric (`density()`); before, the rows of the product C W were cut at the reach. This also
  changes neutral molecules, by less than 0.4 uEh in the systems tested.

Against eigensolves, both filled as at 0 K, reach 12 Bohr:

| system | charge | method | energy | largest difference in the gradient, Eh/A |
|---|---:|---|---:|---:|
| Na+ and Cl- in 214 H2O | 0 | gfn2 | -15 uEh | 2.1e-5 |
| Mg2+ in 215 H2O | +2 | gfn2 | -24 uEh | 1.3e-5 |
| Mg2+ and OH- in water, 645 atoms | +1 | gfn2 | 25 uEh | 2.3e-5 |
| the same | +1 | gfn1 | 15 uEh | 1.6e-5 |
| OH- in 215 H2O | -1 | gfn2 | 10 uEh | 1.1e-5 |
| H3O+ in 215 H2O | +1 | gfn2 | 9 uEh | 9.1e-6 |
| two trioses, one proton less each | -2 | gfn2 | 0.01 uEh | 5.6e-7 |
| two trioses with a proton on an ether or hydroxyl oxygen | +1 | gfn2 | 0.00 uEh | 4.7e-7 |
| polymer with ammonium groups, 108 atoms | +2 | gfn2 | 0.17 uEh | 6.0e-7 |
| polymer, 1410 atoms, with a proton on an ether oxygen | +1 | gfn2 | 5.1 uEh | 6.0e-6 |
| polymer in water, 2910 atoms, the same | +1 | gfn2 | 5.9 uEh | 7.4e-6 |
| H3O+ in 999 H2O | +1 | gfn2 | 1.4 uEh | 8.3e-7 |

- The additional pairs cost time: with a threshold of 1e-8 and 8 threads 13.0 s against 14.4 s with eigensolves for the 2910 atoms, but 16.5
  against 12.6 s for the 3001 atoms of water. With ions the gain starts above 3000 atoms.
- Difference quotients of the energy (Mg2+ and OH-, 6 components, among them the ion and its first shell): within 7.4e-6 Eh/A.
- Not usable as a test, because the eigensolves do not converge either: a peptide (309 atoms) with a protonated or deprotonated amide in vacuum,
  and 18 ions in a droplet of 3002 atoms that was hardly relaxed.
- Not tested: transition metal ions, long molecular dynamics with ions, proton transfer (the pieces change with the bonds).

## Limits

- CPU (Linux, x86-64), closed shell, no unit cell, Broyden SCF, at least 200 basis functions. Everything else gives a warning
  and the eigensolves; the result is then the normal one. The same holds when the steps fail (gap too small, no bond to cut).
- No orbital energies, no HOMO-LUMO gap, no orbitals: the getters return nothing, the output says so.
- A small gap is noticed only when the steps fail. For a system with an unknown gap compare a smaller piece with the normal SCF.
- Only started, not validated: two trioses (132 atoms), geometry optimisation ends 2 uEh from that with eigensolves; 100 steps of NVE ran
  without a refusal. Each geometry starts again from the pieces.
- Not tested: transition metals, solvation, long molecular dynamics, optimisation of a molecule larger than the reach by much, conjugated or
  metallic systems, more than 15000 atoms.
- Diagnostics: `CURCUMA_LOCAL_TRACE=1` (times and steps), `CURCUMA_LOCAL_PIECE`, `CURCUMA_LOCAL_EXTRA`, `CURCUMA_LOCAL_ACCURACY`, `CURCUMA_LOCAL_HOST_ORTHO`, `CURCUMA_LOCAL_DEVICE_DENSITY`, `CURCUMA_SIMD=avx2|plain`.

## Checks

`xtb_local_density` (energy and gradient against the eigensolves for gfn2 and gfn1, kernels for AVX2 and without vectors, difference quotients, open shell, charge, wrong reach),
`large_system_modes`, `gpu_plugin_abi*` (ABI 62), all 16 `xtb_sycl_*` tests on two Arc Pro B70 after the move of `xtb_pieces`, `nvcc` compiles
`xtb_gpu_context.cu`. Not run: CUDA and ROCm devices.
