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
| `syclrt_eig.h` | symmetric eigensolver, see below |
| `syclrt_warmup.cpp` | creates the oneMKL kernels in the background, see Start-up |

## Tested

`-gpu sycl -gpu_strict true` against the CPU, `ctest -L sycl` (script `test_cases/scripts/check_xtb_sycl.py`):

- 112 structures up to 231 atoms with charge and spin of the manifest, both methods, default SCF threshold: energies equal within
  1e-8 Eh (printed digits), gradients within 1.2e-5 Eh/A. The gradient difference comes from the SCF threshold: with
  `-scf_threshold 1e-9` the 40 checked structures agree within 1.4e-9 Eh/A. Failures: see below. For three of them (trajectory files) only the energy was
  compared.
- ALPB, GBSA and COSMO water, spin polarisation, FP64 only, H0 guess (caffeine, triplet methylene): within 6e-10 Eh/A.
- 64 waters with a cell: within 1.1e-10 Eh/A. MD of two molecules, 5 and 10 steps: equal printed energies.
- Finite differences of the device energy (caffeine, iodomethane, 6 components each): within 5.2e-6 Eh/A, printed digits.

Failures: square H4 with gfn2 (degenerate frontier orbitals) does not converge with mixed precision, it does with
`-scf_mixed_precision false`. `na2cl2-isolated-ions` with gfn2 needs 90 to 150 of at most 151 iterations and converges by chance: with
24 random displacements of 1e-7 A, 16 converge on the card (former and new integral kernels alike) and 11 on the CPU. `cg-spheres2` and `polymerbuild-fragment-2xx` fail on the CPU too.

## Times

Single point with gradient, SCF time, one card (8 host threads, last of 3 runs) against 16 CPU threads (n = 1):

| Atoms | gfn2 one B70 | gfn2 CPU | gfn1 one B70 | gfn1 CPU |
|---|---|---|---|---|
| 231 | 0.25 s | 0.63 s | 0.19 s | 0.43 s |
| 648 (water) | 0.24 s | 0.75 s | 0.28 s | 1.08 s |
| 1410 | 1.1 s | 7.3 s | 1.0 s | 8.5 s |
| 2910 | 3.7 s | 40.6 s | 4.9 s | 82.7 s |

## Start-up

oneMKL creates its GPU kernels at the first call of a routine in a process, 4 to 70 ms per routine and size class, and stores
them nowhere. Own kernels are compiled ahead of time and do not have this cost. Two measures (Dec 24, 2026):

- **Background threads** (`syclrt_warmup.cpp`): when the basis is known, four threads call the oneMKL routines of the SCF on
  scratch matrices of the real size (at most 4096 in FP32, 2100 in FP64) on low-priority queues, once per process, for 300 to
  12000 basis functions. Up to about 0.8 GB of device memory (computed, not measured) until they are done. `CURCUMA_SYCL_WARMUP=0` switches them off;
  the gradients are bitwise the same.
- **Cholesky on the host** up to 2000 basis functions (512 with fewer than 4 threads), gfn1/gfn2 only, not the EEQ solver of GFN-FF.
  This changes the last digits of the gradient against earlier builds.

| Wall time of `-sp` with gradient, before / after | 231 atoms | 648 | 1410 | 2910 |
|---|---|---|---|---|
| gfn2 | 0.56 / 0.47 s | 1.01 / 0.77 s | 2.75 / 2.28 s | 5.78 / 5.60 s |
| gfn1 | 0.47 / 0.38 s | 0.80 / 0.68 s | 2.42 / 2.19 s | 7.07 / 7.00 s |

(median of three, 8 threads). MD: 25 steps at 231 to 1410 atoms are 0.1 to 0.7 s shorter in total, the time per
step is unchanged (gfn1, 231 atoms, 120 steps, three runs: 50 against 52 ms).

## Eigensolver

oneMKL's `syevd` took 80 % of the 1410-atom run. Replacement, chosen by the number of basis functions n:

- n <= 2000 (512 with fewer than 4 threads): LAPACK of the executable (`qm_methods/host_lapack.*`), with the thread count of `-threads`.
- larger: `sycl/syclrt_eig.h`. Blocked Householder reduction and back-transformation on the card, divide and conquer of the tridiagonal
  matrix on the host. Only the wanted eigenvectors are back-transformed (`syevdx`).
- without a host LAPACK (no `USE_BLAS`/`USE_MKL`): oneMKL as before.

| Time in ms, FP64 / FP32 | n = 1300 | 2800 | 5800 |
|---|---|---|---|
| oneMKL `syevd` | 225 / 117 | 2239 / 1022 | 21300 / 10800 |
| `syclrt_eig.h` | 56 / 33 | 304 / 139 | 1907 / 854 |
| host, 8 threads | 54 / 27 | 345 / 177 | 5051 / 2237 |

The reduction multiplies the trailing matrix with one vector per column, which is most of its time. Above 2000 rows `symvLower` reads only
the lower triangle (n = 5800: FP32 160 us, gemv 239; FP64 370, gemv 467). The limit 2000 belongs to this host CPU.

Measured, not built (FP32, 8 host threads, best band width 64, Dec 24, 2026):

| Time in ms | n = 6222 (gfn2) | 8028 (gfn1) |
|---|---|---|
| Reduction / tridiagonal problem on the host / back-transformation | 647 / 385 / 57 | 1262 / 682 / 107 |
| Two-stage reduction instead of the first number (sum of its parts, lower bound) | 689 | 1144 |
| - of it band to tridiagonal on the host (MKL `ssytrd_sb2st`) / second back-transformation | 485 / 144 | 785 / 258 |
| Tridiagonal problem with the last merge on the card (built, below) | 170 to 210 | 300 |

The two-stage reduction does not pay on this machine and was not built.

Last merge of the divide and conquer on the card (`sycl/syclrt_eig_dc.h`): LAPACK solves the two halves, deflation and secular equation
run on the host (`-threads`), the matrix products on the card. Fewer than three remaining eigenvalues, no memory or an error: plain `stedc`.
FP64 at n = 6222: 655 to 440 ms. Checked against LAPACK with 576 small cases (n = 8 to 1000: equal and nearly equal eigenvalues,
decoupled halves, Wilkinson, low rank, norms 1e-30 to 1e30) and n up to 6222; FP64 orthogonality 5e-14 at n = 6222 (plain `stedc` 1e-14).
In the SCF: 2910 atoms 0.12 s (gfn2) and 0.23 s (gfn1), as the first solve of a process costs 0.3 to 0.45 s more than later ones
(n = 2990: 618 against 143 ms); 1410 atoms with full solves in every step (`-scf_pseudo_diag false`, 1e-9) 10.0 to 8.9 s and 12.5 to 11.0 s.

The matrix is scaled by a power of two when its largest element is far from 1, and remainders far below the rounding error are dropped in the
reduction: matrices of rank 1 gave vectors that were not orthogonal (up to 0.2 in FP32, now 3e-5).

## Integrals and gradient by shell pairs

The CUDA kernels treat every pair of basis functions on its own: nine times the same exponentials for two p shells, and for gfn2 all
derivatives of the dipole and quadrupole integrals per function pair. On this backend (Dec 24, 2026) S, H0 and the H0/Pulay gradient run
over shell pairs. In the gradient the weights are contracted first, so that one operator of second order around atom B is left per
shell pair; the formulas are at `k_grad_h0_shellpair` in `xtb_gpu_context.cu`. The pair list is built on the host with the screening
cutoffs, sorted by angular momentum and number of primitives. Not changed: cells. The multipole integrals followed on Dec 27 ([below](#integrals-pair-sums-and-dispersion-second-round)).
The tables in this section are from Dec 24.

| Time in ms, before / after | 231 atoms | 648 | 1410 | 2910 |
|---|---|---|---|---|
| S and H0, gfn2 | 9 / 3 | 20 / 3 | 35 / 5 | 83 / 7 |
| S and H0, gfn1 | 21 / 5 | 80 / 6 | 216 / 12 | 397 / 20 |
| H0/Pulay gradient, gfn2 | 27 / 3 | 144 / 5 | 324 / 39 | 460 / 54 |
| H0/Pulay gradient, gfn1 | 7 / 2 | 36 / 6 | 223 / 23 | 156 / 34 |

(`CURCUMA_GPU_PROFILE=1`, one card.) MD, time per step, 25 minus 5 steps, one run each: 648 atoms gfn2 458 to 279 ms, gfn1 391 to 303; 1410 atoms
1399 to 1092 and 1303 to 907; 231 atoms 99 to 88 and 49 to 48.

The gradient kernel alone changes the gradient by at most 3e-13 Eh/A. The last digits of S and H0 also change the path of the FP32 steps: up
to 1.2e-7 Eh/A at the default threshold (1410 atoms, gfn2; distance to the converged CPU gradient 4.0e-7, before 4.2e-7), 5.5e-11 with
`-scf_threshold 1e-9`. A molecule with s, p and d shells on nine atoms: 1.2e-14 against the former kernels, 1.5e-10 against the CPU.
`CURCUMA_GPU_GRAD_AO=1` and `CURCUMA_GPU_INTS_AO=1` select the former kernels.

## Orbitals of the previous geometry

In MD and optimisation the first SCF step of every geometry was a full FP32 eigensolve, 190 ms (gfn2) and 290 ms (gfn1) at 1410 atoms, a
quarter to a third of the time on the card. Since Dec 24, 2026 the converged FP32 orbitals stay on the card (n^2 floats), are made
orthonormal for the new overlap matrix (Cholesky of C^T S C) and rotated twice with the new Fock matrix. The gates of an early
rotation step decide (gap above 0.05 Eh, angle below 0.05), otherwise the full solve runs. Since Dec 25, 2026 there is one rotation with coupled
angles instead of two ([below](#coupled-angles-in-the-first-scf-step)). A full solve is forced after 200 geometries (20 until the true gap was tested in every geometry, see [below](#homo-lumo-and-gap-with-carried-orbitals-wrong-until-dec-25-2026)) and after an SCF with more than 4 extra steps.
`CURCUMA_GPU_CARRY=<n>` sets the 20, 0 switches it off.

Used from 250 basis functions on (1000 until Dec 27, 2026), closed shell, resident loop. Not used with a cell or spin polarisation (other loop).

| MD, ms per step, before / after | 648 atoms | 1410 | 2910 |
|---|---|---|---|
| gfn2 | 301 / 276 | 1112 / 881 | 3397 / 2751 |
| gfn1 | 299 / 250 | 914 / 724 | 4742 / 3981 |

(one run each; 6 to 20 steps; includes the product W below.) NVE, 648 atoms, 40 fs, against an MD with `-scf_threshold 1e-9`: the potential energy
differs by at most 93 micro-Eh (gfn1) and 44 (gfn2), without the reuse 119 and 88; with the tight threshold the
trajectories with and without reuse agree in all printed digits. 200 steps of 0.5 fs: 10 instead of 201 full solves.

The energy-weighted density W is symmetric, only its lower triangle is computed: 30 to 15 ms (gfn2), 73 to 24 ms (gfn1) at 1410 atoms. W carries FP32
corrections after the last SCF step, so the gradient changes by up to 1.8e-8 Eh/A (distance to the CPU unchanged, 3.8e-7 and 1.7e-7).

## Short cuts in the rotation steps

Three products per SCF step are cut down once the rotation is small (Dec 24, 2026; `CURCUMA_GPU_STEP_SHORT` is a bit mask, default 7, 0 = off):

- **1, F C in FP32**: only the occupied columns below max|dq| = 5e-2 (`CURCUMA_GPU_GV_DQ`; 1e-2 until Dec 28, 2026: same number of steps at 2820 and 7320 atoms, F C 4 to 7 % shorter). The virtual Rayleigh quotients only divide in theta; those of an earlier
  step are taken. HOMO and LUMO are computed as eigenvalues in the last step.
- **2, orthonormalisation**: after a rotation theta below 3e-3 the overlap of the occupied orbitals is 1 + theta^T theta, no product with L.
- **4, density**: P changes by D S^T + S D^T with D = C - C_old, S = C + C_old. D is small, so FP32 is enough. One FP64 density per
  geometry is left (first step below max|dq| = 3e-4); a change above 1e-2 in a coefficient takes the full product.

| MD, ms per step | none | 1 | 2 | 4 | all |
|---|---|---|---|---|---|
| gfn2, 1410 atoms | 699 | 702 | 691 | 666 | 629 |
| gfn1, 1410 atoms | 590 | 578 | 585 | 543 | 504 |
| gfn2, 2910 atoms | 2555 | 2589 | 2530 | 2413 | 2297 |
| gfn1, 2910 atoms | 3738 | 3674 | 3716 | 3350 | 3112 |

(one run each, 10 and 4 steps; numbers of iterations unchanged.) Gradient against the CPU, 1410 atoms: at `-scf_threshold 1e-9` 4.6e-10 (gfn2) and 9.4e-10
Eh/A (gfn1), at the default 3.9e-7 and 1.7e-7, as before. Against the former build at 2910 atoms 2.7e-7 and 1.5e-7. Repeats are bitwise equal.

Broyden history kept over geometries (1410 atoms, tried and dropped): gfn2 565 to 555 ms, gfn1 402 to 438 ms per MD step.

F and S by blocks do not help: at 2910 atoms 22.8 % (gfn1) and 15.8 % (gfn2) of the entries are in the pattern, but with tiles of 256
functions 87 % of the area is occupied even after sorting the atoms in space (computed from the geometry, not run).

## Wrong band energy in MD until Dec 25, 2026 (oneMKL `dot`)

**gfn1/gfn2 energies of MD and optimisation runs with `-gpu sycl` from before this date can be wrong**; gradients were not affected at the
geometries checked. oneMKL's `dot` (2026.2, Arc Pro B70) reads behind the end of long vectors: 240 of 789 lengths in a test without curcuma,
the first at 1.68 million elements, none of 2677 lengths up to 260000. The band energy Tr(P H0) is such a sum over the pair pattern.
A single point has buffers of the exact size; in a series they are larger and hold old values behind the end. gfn2 at 1410 atoms:
0.16 to 0.42 Eh too low in 4 of the first 12 geometries, 231 and 648 atoms without a deviation in 20. No existing test compared a
series with fresh calculations.

`dot` and the norm are now own sums with a fixed order (`dotSum`, `syclrt_mkl.cpp`). 20 geometries, 1410 atoms, series against fresh
calculators: 2.3e-8 Eh (gfn1 and gfn2). `axpy`, `scal`, `copy`, `gemv`, `symv` showed no error in 246 calls. GFN-FF uses `dot` with one element
per atom, far below the lengths that failed.

## Gradient along a series: coupled angles in the last SCF step

Orbitals carried over from earlier geometries mix among themselves. The last SCF step (FP64, occupied orbitals only) took the rotation
angles from the diagonals of C^T F C alone, theta = -G_ov / (g_a - g_i), and the gradient lost accuracy with the age of the orbitals. Since
Dec 25, 2026 the step solves **G_vv theta - theta G_oo = -G_ov** (`solveAngles`: conjugate gradients in FP32, preconditioned with the
diagonal, 1 to 3 steps down to 1 % of the residual). `CURCUMA_GPU_OCC_CORR=0` restores the diagonals.

Largest gradient deviation per geometry against a fresh SCF at `-scf_threshold 1e-9`, 1410 atoms, two series of 20 geometries, Eh/A:

| | gfn2 median | gfn2 largest | gfn1 median | gfn1 largest |
|---|---|---|---|---|
| diagonals only (before) | 1.1e-6 | 7.1e-6 | 1.3e-6 | 5.2e-6 |
| coupled angles | 3.0e-7 | 9.6e-7 | 3.0e-7 | 6.0e-7 |
| coupled angles, full solve at every geometry | 4.0e-7 | 8.4e-7 | 3.4e-7 | 5.4e-7 |

A third series (the ctest, 16 geometries): median 5.9e-7 (gfn2) and 3.6e-7 (gfn1), largest 1.4e-6 and 7.8e-7; before, gfn1 reached 4.3e-5. 2910 atoms, one series, 7 geometries (gfn2) and 7 (gfn1) checked: largest 9.8e-7 and 1.25e-6;
before, gfn1 had one geometry at 2.8e-5. The energy was never affected (3e-8 Eh). MD step, before / after, one run each: gfn2 593 / 599 and
1917 / 1921 ms, gfn1 438 / 430 and 2464 / 2508 ms (1410 and 2910 atoms). A full solve every 6 instead of every 20 geometries costs up to 9 %
(gfn2, 2910 atoms) and did not remove the outliers of gfn1 at 2910 atoms.

Small gaps, polyene C400H402 with three bond alternations, 20 geometries: at 0.87 and 1.34 eV the results with and without carried orbitals are
equal in all printed digits (the longest series of the first cut off at 14 and 17 geometries); at 0.87 eV the gradient at the default threshold is off by up to 6.6e-6 Eh/A
either way. With 1.33/1.53 A (gap not printed, larger) the largest deviation is 6.8e-7 against 3.5e-7 (gfn2), 1.9e-7 against 1.7e-7 (gfn1).

NVE, 1410 atoms, 0.5 fs, 0.4 ps (gfn2) and 0.5 ps (gfn1), run in blocks of 80 and 100 steps that each start with a cold SCF, one run each: slope of the total energy
3.27e-3 with and 3.13e-3 Eh/ps without carried orbitals (gfn2), 1.08e-3 and 1.05e-3 (gfn1). The common part comes from the unrelaxed start
(300 to about 500 K) and the time step, not from the orbitals.

Not tested: more than 2910 atoms, NVE beyond 0.5 ps or without the restarts.
Test: ctest `xtb_sycl_series_gfn2`, `_gfn1` (one calculator over 16 geometries against fresh ones, energy and gradient).

## Coupled angles in the first SCF step

The rotation of the carried orbitals also took its angles from the diagonals, and some geometries then needed up to 23 SCF iterations (gfn1, 2910
atoms). Since Dec 25, 2026 it uses `solveAngles` as well (`CURCUMA_GPU_CARRY_CORR=0`: diagonals) and one rotation suffices
(`CURCUMA_GPU_CARRY_ROT`, before 2). MD, 1 fs, mean / largest number of iterations and ms per step, two seeds (40 steps at 1410 atoms, 20 at 2910):

| | before | coupled angles | and `-scf_extrapolation local` |
|---|---|---|---|
| gfn2, 1410 | 9.9/13 496, 9.5/12 490 | 9.4/12 487, 9.3/12 487 | 7.7/12 454, 7.4/12 450 |
| gfn1, 1410 | 8.2/12 423, 8.5/12 438 | 8.0/10 425, 7.7/10 414 | 6.9/10 410, 6.3/10 391 |
| gfn2, 2910 | 9.6/12 1725, 9.9/12 1763 | 9.5/12 1699, 9.4/12 1679 | 8.0/12 1564, 8.5/12 1620 |
| gfn1, 2910 | 9.5/23 3049, 9.7/22 3037 | 8.0/10 2410, 8.0/10 2427 | 7.0/10 2278, 7.0/10 2280 |

## Cholesky factor of S on demand

With carried orbitals no SCF step needs L (S = L L^T): `gramWithS` forms C^T S C from S itself. The factorisation (161 ms gfn1, 86 ms gfn2 at 2910
atoms) runs only when a full solve or an FP64 step asks for it (`ensureFactor`), about every 200 geometries or after a rejected
rotation. `CURCUMA_GPU_LAZY_CHOL=0` factorises every geometry. After the first rotation the overlap follows from the angles, 1 + theta^T theta
(occupied) and 1 + theta theta^T (virtual), because the carried orbitals were made orthonormal just before (`CURCUMA_GPU_CARRY_GRAM=0`: product with S).
Time on the card per geometry at 2910 atoms: gfn1 1719, 1606, 1536 ms, gfn2 1221, 1158, 1121 ms (before, on demand, with the angles); same iterations,
40 geometries of 1410 atoms: energy within 2.3e-8 Eh, gradient median 3.4e-7 (gfn1), 3.2e-7 Eh/A (gfn2). An overlap matrix that is not positive
definite is now reported by the solver step instead of the integrals when the factor was left out.
Rejected rotations: polyene C400H402 (0.28 eV gap with gfn1), 9 geometries, 56 to 92 rejected steps, the factor is then computed for
every geometry; energies and iteration counts equal in all printed digits with and without both changes.

## Norms only after small rotations, G_vv kept within an SCF

Two products less since Dec 25, 2026:

- **Orthonormalisation of FP32 steps** (`normaliseOccF`): after a rotation theta the overlap of the occupied orbitals is 1 + theta^T theta. Only its
  diagonal is applied, C_i (1 - t_i/2), which keeps the number of electrons; the rest is at most max t. Allowed while the sum of these rests stays below
  1e-4 max|dq| (`CURCUMA_GPU_ORTH_NORMS`, 0 = off), measured 1e-11 to 1e-6; the FP64 step removes it. With 1e-2 or 1e-3 the first SCF of a run took three
  more iterations.
- **FP64 step**: takes G_vv = C_v^T F C_v from the first step of the same SCF (`CURCUMA_GPU_OCC_GVV=0`: new). No product F C_v is left there.
  Works with carried orbitals; after a full solve G_vv is computed as before.

| MD, ms per step, `local`, before / after | 1410 atoms | 2910, seed 1 | 2910, seed 2 |
|---|---|---|---|
| gfn2 | 401 / 389 | 1254 / 1170 | 1299 / 1230 |
| gfn1 | 326 / 309 | 1703 / 1574 | 1658 / 1564 |

(one run each, 8 to 23 steps; seed 1 before and after over 8 and 10 steps; mean iterations equal within 0.1.) 40 geometries of 1410 atoms: gradient median 3.5e-7
(gfn1) and 3.2e-7 Eh/A (gfn2), largest 7.2e-7 and 8.6e-7; before 3.4e-7, 3.2e-7, 7.3e-7, 7.3e-7. Polyenes C400H402 with a small gap: potential energy after 8 steps within 1e-6 Eh.

**Tried and dropped: G_vv of an earlier geometry in the first step.** Kept for one geometry the mean number of iterations rises from 7.2 to 8.2 (gfn1) and
8.4 to 8.9 (gfn2), kept for four to 11.4 and 10.7; the MD step gets slower (gfn1 1574 to 1699 and 3181 ms).

## FP32 products on the matrix units (XMX)

Since Dec 25, 2026 oneMKL computes the FP32 products of the SCF with bf16 numbers on the matrix units of the card: each factor is written as a sum of 1, 2 or
3 of them (`compute_mode`, class `SyclrtParts`). One Arc Pro B70, n x n times n x 3900, random matrices:

| | 7700, ms | TFLOP/s | relative error (rms) |
|---|---|---|---|
| FP32 | 21.8 | 21 | 1.6e-6 |
| 3 parts | 17.4 | 26 | 9e-7 |
| 2 parts | 9.9 | 47 | 7e-6 |
| 1 part | 5.2 | 89 | 2e-3 |

Sums of terms of one sign show no larger systematic error than FP32 (2 and 3 parts). `CURCUMA_GPU_PARTS` has one digit per kind of product (order: `enum Product`), default
`321233323223`, a single 0 = plain FP32 for all:

- 3 parts: F C, overlaps, orthonormalisation series, density, W. With 2 parts for F C in the early steps, the series or the density the SCF takes 1 to 3 more iterations.
- 2 parts: rotations, density changes, corrections of the FP64 step. With 1 part for the rotations and several others together the SCF needed up to 35 iterations.
- 1 part: products of the coupled angles, which are solved to 1 % only.
- Plain FP32: products that are exact on a power-of-two grid (whether they stay exact in parts was not established), the eigensolver, everything below 1000 basis functions.

| MD, ms per step, `local`, before / after | 648 atoms | 1410 | 2910, seed 1 | 2910, seed 2 |
|---|---|---|---|---|
| gfn2 | 187 / 199 | 389 / 377 | 1170 / 1003 | 1231 / 1023 |
| gfn1 | 232 / 219 | 309 / 286 | 1572 / 1234 | 1560 / 1243 |

(one run each, 10 to 23 steps, mean iterations within 0.3; "after" contains the eigenvalues of the next section, a few percent.)

Accuracy, 40 geometries of 1410 atoms against `-scf_threshold 1e-9`: the systematic part of the energy error falls from 1.4e-8 and 1.6e-8 to 3e-9 and -2e-9 Eh (gfn1, gfn2),
the largest single deviation rises from 2.4e-8 to 1.2e-7 Eh; gradient median 2.7e-7 and 3.7e-7, largest 8.8e-7 and 8.1e-7 Eh/A. MD, 648 atoms, 25 steps, last energy against the run
with 1e-9: 6.8e-6 instead of 6.8e-5 Eh (gfn1), 1.5e-6 instead of 7.9e-6 Eh (gfn2).

Other hardware: on a Ryzen 9 9950X3D bf16 products reach 1.9 times the rate of FP32 with own kernels ([SQM_THREADING.md](SQM_THREADING.md)). Not tried on NVIDIA or AMD cards.

## HOMO, LUMO and gap with carried orbitals (wrong until Dec 25, 2026)

From about 2000 basis functions on, the printed HOMO, LUMO and gap of MD and optimisation runs with `-gpu sycl` were wrong when orbitals were carried over from earlier geometries
(Dec 24 and 25, 2026): the places of HOMO and LUMO held Rayleigh quotients of orbitals that mix among themselves. 1410 atoms after 15 geometries: gfn2 9.21
instead of 7.04 eV, gfn1 4.97 instead of 4.31 eV. Energies and gradients do not use these values. The gap test before a rotation used the outermost
quotients, which can only overestimate the gap.

`edgeEigenvalue` now computes both as eigenvalues of C_o^T F C_o and C_v^T F C_v (block Krylov space, 32 columns, 6 and 9 blocks): within 1 meV of full solves;
the same values with 5 blocks decide whether carried orbitals may be used. Since then a full solve is forced after 200 instead of 20 geometries
(`CURCUMA_GPU_CARRY`): 1410 atoms, 90 MD steps gfn2 386 to 370 ms per step (7.3 to 6.9 iterations), gfn1 288 to 276 ms, last energies within 9e-7 Eh. The other orbital energies are still quotients, so a list of all orbitals from
such a run is not a list of eigenvalues.

Tried and dropped (Dec 27, 2026): starting the search from the vectors of the last call. LUMO: up to 2.8e-3 Eh wrong, the start can miss the lowest orbital and the last block does not show it.
HOMO alone: within 1e-5 Eh, 2 of 260 ms per MD step at 1410 atoms (n = 2); not worth the same risk.

## Charge prediction per atom

`-scf_extrapolation local` ([SQM_SCF_EXTRAPOLATION.md](SQM_SCF_EXTRAPOLATION.md)), opt-in, last column above. Largest gradient deviation per
geometry (1410 atoms, 40 geometries, against `-scf_threshold 1e-9`), median / largest in Eh/A: gfn2 3.6e-7 / 9.2e-7 with `aspc`, 3.5e-7 / 6.1e-7 with `local`; gfn1
3.3e-7 / 5.2e-7 and 3.2e-7 / 6.9e-7.

Not worth it: extrapolating the orbitals. With exact orbitals the first step starts from the same max|dq| (5e-3 to 1e-2), the
start error is that of the charges.

## GFN2 atom-pair sums

Dec 25, 2026, FP64 as before, same formulas (`k_*_short`; `CURCUMA_GPU_PAIR_SHORT=0` = old kernels). One sub-group per atom instead of one thread
(the old kernels started only as many threads as atoms), damping exponents 3 and 4 as products instead of `pow`, no stored tensors, the D4
reference C6 contracted with the weights of atom i once per element (up to 8 elements), the moments in one pass over the pattern.

| ms per SCF iteration, 2910 atoms | before | after |
|---|---|---|
| D4 dE/dq | 12.0 | 3.7 |
| multipole potential | 7.3 | 1.9 |
| multipole moments | 7.1 | 1.1 |
| multipole energy | 5.7 | 2.0 |

MD step gfn2: 600 to 501 ms (1410 atoms), 1925 to 1615 ms (2910), one run each, same number of iterations. Gradient against the CPU at 1410 atoms: 4.6e-10
Eh/A at `-scf_threshold 1e-9`, 4.3e-7 at the default, both as before. Also compiled for CUDA, see [the switch](#pair-kernels-on-cuda).

## Wrong gradient with a cell and FP64 rotation steps (until Dec 27, 2026)

The periodic gradient (`h0PulayGradientPeriodic`) builds W from the orbital energies and needs eigenvectors. After an FP64 rotation step the occupied
orbitals are mixed; the cell-free gradient takes that into account (W from C_o^T F C_o), the periodic one does not: 1.6e-2 (gfn2) and 2.0e-2 Eh/A
(gfn1) for 64 waters, energies right. Affected, from commit `4ded3678` (Dec 24, 2026) on: gfn1/gfn2 with `-gpu sycl`, **a cell and at least 2000 basis
functions** (gradient, MD, optimisation, virial), below that only with `-scf_pseudo_diag_fp64 true`. On CUDA by the same code only with that option
(not run). The limit of 2000 follows from the code; a cell of that size was not run with the old build. Such results have to be repeated. The test box had
384 basis functions and could not show it. **Fixed**: W now comes from the rotated orbitals (`rotatedWeightedDensity`), as without a cell, and the step
is used with a cell. ROCm rotates the occupied block back to eigenvectors and was not affected.

## With a cell

Dec 27, 2026. The shell pair kernels of S/H0 and of the gradient run over the images too (`k_overlap_h0_shellpair<..., PBC>`, `k_grad_h0_shellpair<..., CELL>`),
the D4 three-body term is FP32 as without a cell. 216 waters, 18.65 A box, one Arc Pro B70, ms per MD step (n = 1 to 2): gfn2 399 to 137, gfn1 353 to 107.
Gradient against the CPU for seven kernel combinations: within 5.7e-10 Eh/A (gfn2) and 8.1e-11 (gfn1); virial within 3e-8 Eh. Compiled with
nvcc 13.5, not run on CUDA. A cation of 64 waters with a cell: CPU and card within 6.1e-10 Eh/A.

Second round (Dec 27, 2026, plugin ABI 58), same box: **gfn2 137 to 83 ms per step, gfn1 107 to 71** (medians of three runs).

- **Only translations that can count** go to the card (`pbcReachable`): the Klopman-Ohno remainder of this box needs one instead of 27.
- **Klopman-Ohno gradient, one block per shell** (gfn1 12 to 0.4 ms): with one atomic addition per shell pair, neighbouring pairs collided on the same atoms.
- **Ewald sums over images** with r_cut = shortest edge (`ewaldOverImages`): 823 instead of 6602 k vectors. A backend without it keeps the nearest image.
- **Multipole integrals by shell pairs over the images** (13.4 to 4.2 ms); multipole gradient in closed form with half of the k vectors (20 to 5.5);
  interaction matrices with tabulated phases, written in place (10.7 to 6.9; the rest is mostly `erf`/`exp` of the 27 translations of the model).
- **Neighbour list of the three-body term** in 16 sub-groups per atom (count 7.4 to 1.9 ms).
- **P and C stay on the card**; the gradient asks for the diagonal of P (`densityDiagonal`) and downloads them only for a stage on the host.

Checks: gradient against the CPU for seven kernel combinations within 5.7e-10 Eh/A (gfn2) and 8.3e-11 (gfn1), virial 1.6e-8 Eh, cation of 64 waters 5.9e-10,
central differences of three components (error falls with the square of the step, CPU and card alike). One box size, orthorhombic; not run on CUDA.
Left: HOMO/LUMO search (gfn1, 10 ms per step; Cholesky factor on the host brought nothing, starting from the vectors of the previous step not tried).

## Integrals, pair sums and dispersion, second round

Dec 27, 2026, molecules without a cell; dense or screened storage.

- **Multipole integrals by shell pairs** (`k_multipole_ints_shellpair`): moments about atom B, the transposed element by the shift of the origin.
  The nine components of a pair lie side by side in the screened storage (`d_mp_at`); written to nine separate arrays, the two stores took 20 of 33 ms.
- **Primitive pairs with an exponent factor below exp(-52) are skipped** in S, H0, their gradient and the multipole integrals; pairs of similar
  distance are neighbours in the list, so that a sub-group skips them together.
- **Pair list kept over geometries**: built with a skin of 1 Bohr, renewed when an atom has moved by half of it. `CURCUMA_GPU_PATTERN_SKIN=<Bohr>`, 0 = every geometry.
- **One sub-group per atom** instead of one thread (`GATHER_*`, `k_grad_repulsion_short`, `k_grad_coulomb_short`): repulsion, Coulomb gradient, CN, D3, D4 pairs and their CN terms.
- **D4 dE/dq** with FP32 terms and FP64 sums (`k_d4_dedq_tables`).
- **GFN2 multipole matrices are never stored** (`preferOnTheFlyMultipole`, plugin ABI 56): computing them in every iteration is faster on this card
  at 173 to 1410 atoms (first measurement: 32 to 28.5, 65 to 56 and 395 to 354 ms per MD step). `-gpu_multipole_otf off` stores them.
- **Rotation steps, carried orbitals and (without a cell) FP64 steps without a full solve from 250 basis functions on.** 231 atoms: gfn1 33 to 25 ms per step, gfn2
  about 5 %; 173 atoms: 10 and 4 %. Below about 300 basis functions not measured.

| ms per step at 1410 atoms, gfn2 | before | after |
|---|---|---|
| set-up of the integrals (of it multipole integrals) | 75 | 25 (19) |
| H0/Pulay, Coulomb and repulsion gradient | 51 | 10 |
| dispersion after the SCF | 13 | 6 |
| multipole potential, per iteration | 3.9 | 0.4 |

| MD, ms per step, before / after | 173 atoms | 231 | 1410 |
|---|---|---|---|
| gfn2 | 32 / 20 | 65 / 41 | 395 / 260 |
| gfn1 | 24 / 18 | 38 / 25 | 288 / 236 |

(8 host threads, medians of three runs.) For comparison, gfn2 on the CPU of this machine with 8 threads: about 15, 34 and 820 ms. **Below some hundred atoms
the CPU is as fast or faster.**

Gradient against the CPU at `-scf_threshold 1e-9`: at most 4.7e-10 Eh/A (231 and 1410 atoms, both methods); at the default threshold 4.3e-7 (1410 atoms) and
3.4e-6 (231 atoms, the same with the former thresholds). NVE over 0.5 ps (231 atoms, 0.5 fs, both methods) and 60 fs (1410 atoms, gfn2): drift and
scatter of the total energy as without the skin and the new thresholds (n = 1). `CURCUMA_GPU_PAIR_SHORT=0` selects the former pair kernels where both exist,
`CURCUMA_GPU_EARLY_MIN=<n>` the limit of the FP32 steps. Not measured: 2910 atoms, heavy elements in MD.

## Open shell

AI-generated, machine-tested, Dec 27, 2026, two Arc Pro B70. The rotation steps knew only doubly occupied orbitals: with `-spin` > 0 every iteration was a full
eigensolve, 8 of 13 in FP64, 80 % of the time. `fractionalStep()` is the device form of the CPU steps ([SQM_THREADING.md](SQM_THREADING.md), "Rotation steps with
fractional occupations"): the orbitals next to the gap are solved exactly (host), the others turned. Used on the resident loop from 250 basis functions and
max|dq| = 0.05 on (0.5 since the [fewer full solves](#fewer-full-solves-with-an-open-shell)), without a cell and without spin polarisation; once begun, every iteration is such a step.

- In the FP32 phase F C_o is a split FP32 product; S C_o is formed once per phase and follows the rotations.
- C_v is made orthogonal to C_o again when the squared angles add up to 1e-7 (FP64 phase). Without it the gradient was off by up to 2e-7 Eh/A at an SCF threshold of 1e-9.
- The guard for a stalled FP32 phase counts below max|dq| = 1e-2 only (open shell, every GPU backend; before, it switched to FP64 at 0.3).

| ms per MD step, 8 threads, n = 2 | before | now | closed shell | CPU |
|---|---|---|---|---|
| 173 atoms, cation, gfn2 / gfn1 | 87 / 77 | 27 / 20 | 20 / 18 | |
| 173 atoms, triplet, gfn2 / gfn1 | 99 / 105 | 31 / 24 | | |
| 325 atoms, cation, gfn2 / gfn1 | 268 / 326 | 63 / 58 | 35 / 26 | 62 / 69 |
| 325 atoms, triplet, gfn2 / gfn1 | 170 / 177 | 65 / 54 | | 52 / 55 |
| 1410 atoms, cation, gfn2 / gfn1 (n = 1) | | 1297 / 1485 | 264 / | 2776 / 3644 |

At 1410 atoms the number of iterations and the FP32 eigensolves before the first step (16 of 34 iterations in a single point) are what is left.
Gradient against the CPU without rotation steps, threshold 1e-9, cation, anion, triplet of 173 and 325 atoms and cation of 1410 atoms: at most 1.3e-9 Eh/A; default threshold: 4.1e-6.
Compiled with nvcc 13.5, no error.
NVE 0.5 ps, cation of 173 atoms: drift -2.0e-5 (gfn2) and -7e-7 Eh/ps (gfn1), CPU -3.3e-5 and -9.8e-6, n = 1. Test: ctest `xtb_sycl_open`.
Not tested: more than two unpaired electrons, d elements, metals. The energies of the virtual orbitals are those of the last eigensolve of the SCF (as on the CPU): one
that fell below the Fermi level from more than 0.03 Eh or 24 levels above it would not be noticed; not seen in these runs. CUDA and ROCm keep full eigensolves; the step uses helpers of the SYCL build.

### Spin polarisation

AI-generated, machine-tested, Dec 27, 2026, one Arc Pro B70. With `-xtb.spin_polarization true` each spin runs as a closed shell with 2 n_s electrons in its own Fock
matrix (as on the CPU, [SQM_THREADING.md](SQM_THREADING.md)): `XtbGpuContext::spinChannelSolve` exchanges the orbitals, the density and the state of the rotation steps
of that spin (`Impl::SpinChannel`) with those of the context and runs the SCF step of a molecule without polarisation. A spin with a gap above 0.04 Eh and 40 kT takes the
steps for doubly occupied orbitals, else `fractionalStep()`. P, Pm and W are put together after the SCF; density and orbitals reach the host when something reads them
(orbitals after rotation steps by one more eigensolve per spin). Spin potential and mixing stay on the host, see also the next section. From 250 basis functions on, at least one electron per spin;
`CURCUMA_GPU_SPIN_CHANNELS=0` selects the former path (two eigensolves per iteration), the one of CUDA and ROCm.

| ms per MD step (steps 14 to 44), cation, 8 threads, gfn2 / gfn1 | before (n = 1) | now (n = 2) | without polarisation | CPU, with polarisation |
|---|---|---|---|---|
| 173 atoms | 121 / 144 | 58 / 41 | 26 / 20 | 55 / 63 |
| 231 atoms | 260 / 324 | 100 / 72 | 45 / 43 | 107 / 133 |
| 325 atoms | 455 / 584 | 140 / 103 | 64 / 55 | 107 / 133 |

gfn2 is not faster than the CPU at 173 and 325 atoms. Newer times: [below](#fewer-full-solves-with-an-open-shell).
Gradient against the CPU at a threshold of 1e-9, 173, 231 and 325 atoms, cation and triplet, both methods: at most 2.3e-9 Eh/A; screened and dense storage, FP64 only, ALPB: 2.4e-9; O2, OH
(former path): 1.1e-10; default threshold 2.0e-5. Differences of the printed energy: 1.1e-6 at a resolution of 1.5e-6. The central
differences of the ctest are off by 5.5e-6 at h = 0.002 A, growing with h^2 and the same on the CPU (error of the formula). ctest `xtb_sycl_spin` fails when no rotation step runs; it also compares the gradient made on the host
from the density and orbitals of the card (`CURCUMA_GPU_HOST_GRADIENT=1`). nvcc 13.5: no error.
Not tested: more than 325 atoms, more than two unpaired electrons, d elements, NVE, optimisations, two GPUs.

### Fewer full solves with an open shell

AI-generated, machine-tested, Dec 27, 2026, one Arc Pro B70. Three changes of the rotation steps:
- `fractionalStep()` begins at max|dq| <= 0.5 instead of 0.05, also without spin polarisation. Some geometries never came below 0.05 early and took 10 to 34 full solves.
  A series begun above 0.05 is renewed by one full solve below it: without that an anion of 173 atoms stopped at max|dq| = 1.7e-9 (threshold 1e-9).
- Spin polarisation, spin with a gap: at most 40 rotation steps between full solves instead of 12 (a `-scf_pseudo_diag_max_steps` below 12 is taken as it is).
- Spin polarisation: C_o^T S C_o is measured again when max|dq| has fallen to a tenth. Predicted from the angles alone its error grew to 2e-4 within 20 steps; the FP64 step
  removed it at once, which moved the charges and cost some SCFs 20 more iterations. Now about 5e-6, no SCF above 26 iterations in 40 geometries (two seeds).

| ms per MD step (14 to 44), n = 2, before / now | gfn2 | gfn1 |
|---|---|---|
| 231 atoms, cation, spin polarisation | 88 / 80 | 72 / 60 |
| 231 atoms, triplet, spin polarisation | 136 / 96 | - |
| 325 atoms, cation, spin polarisation | 131 / 125 | 103 / 107 |
| 231 atoms, cation | 44 / 43 | 44 / 36 |
| 231 atoms, triplet | 70 / 58 | 64 / 45 |
| 325 atoms, cation | 66 / 65 | 57 / 57 |
| 173 atoms, anion | 24 / 24 | 22 / 20 |

Left: one full solve per spin at the start of an SCF. **Tried and dropped:** carrying the orbitals of the previous geometry over, as for closed shells. The orbitals mix among
themselves, `fractionalStep()` takes its angles from the diagonals and then converges slowly (up to 150 iterations); for the spin with a gap alone one SCF in 40 took more than 50
iterations, coupled angles in every step doubled its time, a limit of 5 geometries gained nothing.
gfn1, triplet of 231 atoms with spin polarisation: the SCF of the sixth geometry failed on the CPU too, solved by [cooling](SCF_MODES.md#failure-handling-sep-27-2026).

### Potential of the card with terms of the host

AI-generated, machine-tested, Dec 27, 2026, one Arc Pro B70. gfn2 with spin polarisation, COSMO or CPCM: the card builds Coulomb, third order, multipoles and D4
(`residentPotential`), the host adds the spin or solvent part. gfn1 with ALPB or GBSA: resident loop with v_at += B q + B cm5 (`beginSolvationGfn1`, as on ROCm).
`CURCUMA_GPU_HOST_POTENTIAL=1`: the former path. Not used on CUDA (`deviceHostTerms()`).

| ms per MD step (14 to 34), 231 atoms, cation, n = 2 | before | now |
|---|---|---|
| gfn2, spin polarisation | 92 | 83 |
| gfn1, ALPB water | 140 | 47 |

COSMO and CPCM: the solver on the host dominates (above 450 ms per step), gain not measured reliably. Gradient against the CPU at 1e-9, 173 atoms: ALPB (water, CHCl3), GBSA, COSMO, CPCM,
cation, spin polarisation, both methods: at most 3.4e-9 Eh/A. gfn2 with COSMO and an open shell does not converge at 1e-9 (cation: neither on the CPU; triplet with spin polarisation:
only on the CPU, the former path of the card fails as well); at the default threshold 6.7e-6.
MD of 12 steps, gfn1 in water, 231 atoms, neutral and cation: energies as on the CPU in every printed digit. ctest `xtb_sycl_options`, `xtb_sycl_md`.

## Pair kernels on CUDA

`-gpu_pair_kernels auto|on|off` selects the integrals and the H0 gradient by shell pairs, the atom-pair sums `k_*_short`, the FP32 D4
three-body term, the pair list kept over geometries and the multipole matrices computed on the fly. `auto` = **on**, on CUDA since Dec 27, 2026.

**Measured on an RTX A4500 (one card, driver 610.57.04, Dec 27, 2026).** `check_xtb_sycl.py` with `-gpu_pair_kernels on`
(`sp`, `open`, `options`, `periodic`, `md`, `fd`) passes. MD step in ms, steps 15-44, 0.5 fs, 8 threads, median of 3:

| system | gfn2 off | gfn2 on | gfn1 off | gfn1 on |
|---|---|---|---|---|
| 231 atoms | 156 | 81 | 142 | 87 |
| 1410 atoms | 2881 | 2042 | 4808 | 3153 |
| 2910 atoms | 6650 | 5157 | 11695 | 8947 |
| 216 waters with a cell | 668 | 290 | 862 | 420 |

Not measured: other cards, multi-GPU, ROCm (no effect there). Not carried over: rotation steps for occupied orbitals only, split
products, carried orbitals.

## Own tiled density kernel on CUDA

Dec 30, 2026, AI-generated, machine-tested. Opt-in `CURCUMA_GPU_DENSITY_TILES=1`, off by default. With screened pair storage
`k_density_sp_sym` forms every stored entry of P as one dot product over the occupied columns, about 140 GFlop/s on an RTX A4500
(2910 atoms). `k_density_sp_tiles` forms 4 x 4 tiles with the rows of one block in shared memory, about 310 to 340 GFlop/s. It also
computes the entries of a tile that are not stored: stored share 92 % (gfn2, 1410 atoms), 76 % (gfn2, 2910), 94 % (gfn1, 2910).
The tile list is built on the host once per pair list (20 ms at 1410 atoms, 40 ms at 2910, n = 1).

One RTX A4500, 8 threads. Density build from `CURCUMA_GPU_PROFILE` (synchronised, mean of 10 geometries after the first, n = 1 run);
MD step without profile (0.5 fs, median of 3, run of 21 steps minus run of 1; 1410 atoms: 41 minus 1, fixed seed):

| system | density, ms: default / tiles | MD step, ms: default / tiles |
|---|---|---|
| gfn2, 1410 atoms | 33 / 30 | 959 / 977 |
| gfn2, 2910 atoms | 186 / 107 | 3401 / 3021 |
| gfn1, 2910 atoms | 450 / 191 | 6202 / 4974 |

P is equal to the default kernel to the last bit (`check`: max |dP| 0 in these three cases); single point energy and gradient are
identical. Not measured: other cards, two or more cards (the distributed density does not use it), cells, open shell, ROCm, SYCL (not
compiled in). No ctest.

The same profiles for the library route of the other products, density per call: at 2910 atoms dense DGEMM 849 / 1397 ms and DSYRK
(`CURCUMA_GPU_DENSITY_SYRK=1`) 442 / 718 ms (gfn2 / gfn1), both slower than the pattern kernels. Where the storage is dense (gfn1,
1410 atoms) DSYRK takes 102 ms against 173 ms for the DGEMM default; at 231 atoms gfn1 it is slower (1.7 against 1.1 ms). No own
kernel was tried for the eigensolver, the Fock products, the rotation or the split products.

## FP64 pseudo steps for the occupied orbitals on CUDA

Since Dec 28, 2026 CUDA runs the FP64 pseudo steps by default from 250 basis functions on (`-scf_pseudo_diag_fp64`), and in them the
occupied orbitals only (`pseudoDiagStepOcc64`, W from the kept F C_o), as Intel GPUs do. `CURCUMA_GPU_OCC_STEP=0` = full FP64 pseudo
steps, `-scf_pseudo_diag_fp64 false` = the former eigensolves. Without 16-bit parts and triangle GEMMs: plain FP32 and full products.
Closed shell; with `-scf_threshold` below 1e-6 the occupied-only step is off.

RTX A4500, one card, MD step in ms (steps 15-44, median of 3, pair kernels on):

| system | gfn2 before | gfn2 now | gfn1 before | gfn1 now |
|---|---|---|---|---|
| 231 atoms | 81 | 74 | 93 | 73 |
| 1410 atoms | 2045 | 995 | 3158 | 2113 |
| 2910 atoms | 5171 | 2901 | 8942 | 4509 |
| 216 waters with a cell | 289 | 262 | 422 | 383 |

Single point at the default SCF threshold against the CPU at 1e-9: gradient max 2-5e-7 Eh/A at 1410 and 2910 atoms (before 9e-6 to
1.4e-5), energy within 2e-8 Eh; 64 and 216 waters with a cell, a cation and ALPB (173 atoms) no worse than before. The series tests
(`xtb_cuda_series_*`, 16 geometries, 1410 atoms) pass: median 4.4e-7 (gfn2) and 3.1e-7 Eh/A (gfn1). Not tested: other cards,
several GPUs, long NVE, systems above 2910 atoms.

## Split products in the FP64 step and in W

The last SCF step (FP64, occupied orbitals only, from 2000 functions) and the energy-weighted density W use FP32 products where the error
does not enter in first order (Dec 25, 2026). Only at the default SCF threshold; a tighter one keeps FP64.

- **F C_o and S C_o**: C_o comes from FP32 steps and is exact in FP32. diag(A) C_o in FP64, the rest in FP32 blocks of 1024 rows summed in
  FP64. `CURCUMA_GPU_OCC_FP64=1` restores the FP64 products.
- **S C_o and C_o^T S C_o without rounding in the large part** (`exactOverlapTimesC`, `exactGram`, Dec 25, 2026; the grids of `densitySplit`, see Density): rows of S and columns
  of C_o and S C_o are rounded to power-of-two grids, FP32 adds those products exactly, two small FP32 products bring the rest; the norms are
  FP64 sums over C_o and S C_o. 2910 atoms, per geometry: 303 to 108 ms (gfn1, sum on the card 1935 to 1721), 211 to 75 ms (gfn2, 1359 to 1219). Energy at 2910 atoms
  1e-8 Eh from the way below, both 2e-7 Eh from the FP64 products; 40 geometries of 1410 atoms: energy within 2.6e-8 Eh, gradient median
  3.0e-7 (gfn1) and 3.4e-7 Eh/A (gfn2), as before.
- `CURCUMA_GPU_OCC_EXACT=0`, the way before: **C_o^T S C_o** from the split S C_o and theta^T theta, its **diagonal in FP64 from L^T C_o**. The norms enter the energy in first order: from
  the split product the energy was 1.5e-6 Eh (gfn2) and 1.3e-6 Eh (gfn1) too low at 2910 atoms. Smaller blocks and the remainder S - FP32(S)
  did not remove that; FP32 off-diagonal elements shifted it by up to 6e-7 Eh.
  L^T C_o costs 114 ms (gfn2) and 192 ms (gfn1) per geometry at 2910 atoms; the norms from S on its pattern (FP64, half of the matrix, rows of an
  atom together) took 98 and 210 ms and were dropped.
- **W = C (2 G - s) C^T + (s/2) P** with s = twice the mean occupied orbital energy: the large part is the FP64 density, the rest FP32.
  `CURCUMA_GPU_W_FP64=1` restores the FP64 products.

| ms | gfn2, 1410 atoms | gfn1, 1410 | gfn2, 2910 | gfn1, 2910 |
|---|---|---|---|---|
| FP64 step before / after | 115 / 62 | 153 / 88 | 634 / 319 | 1023 / 499 |
| W before / after | 37 / 13 | 47 / 15 | 201 / 54 | 349 / 74 |
| MD step before / after | 617 / 548 | 484 / 420 | 2267 / 1857 | 3071 / 2312 |

(one run each.) Energy of a single point against the FP64 products: 1e-8 Eh. Gradient against the CPU at 1410 atoms: 4.3e-7 (gfn2) and 3.4e-7 Eh/A
(gfn1, 1.7e-7 before) at the default threshold, 4.6e-10 and 9.4e-10 at 1e-9. 40 MD steps without thermostat: total energy equal to 1e-6 Eh.

MD step since then, mean of two seeds (Dec 25, 2026), `aspc` (default until Dec 28, 2026) / `-scf_extrapolation local`: 1410 atoms gfn2 454 / 420 ms, gfn1 371 / 354;
2910 atoms gfn2 1497 / 1399 ms, gfn1 2051 / 1916. With the Cholesky factor on demand: 434 / 401, 345 / 329, 1405 / 1308, 1877 / 1742.

## After the SCF

- **D4 three-body term** (`k_atm32_triples`): it took 113 of the 122 ms of the dispersion at 1410 atoms. The triples are now FP32, the
  sums over the first neighbour FP64, the pair data are stored per list entry, eight sub-groups work on one atom. Against the FP64 kernel
  (`CURCUMA_GPU_ATM_FP64=1`): gradient within 4.5e-10 Eh/A, energy within 2e-8 Eh (2910 atoms, growing with the size). Only for alpha = 16.
- **Density and orbitals stay on the card** for every size (before: from about 5300 basis functions on). Nothing in a single point, MD or
  optimisation reads them on the host; `getDensity`, `getMOCoefficients` and `getMolecularOrbitals` download them on demand. Before, `getMolecularOrbitals`
  returned an empty matrix for large systems, on every backend. The rebuild of the host potentials, needed only for the Fock matrix of debug
  output, is gone with it; `getFock` is empty. CUDA and ROCm keep the old limit (`lazyHostWavefunction`, plugin ABI 49).

| ms after the SCF, before / after | 231 atoms | 648 | 1410 | 2910 |
|---|---|---|---|---|
| gfn2 | 13 / 4 | 68 / 8 | 284 / 20 | 182 / 34 |
| gfn1 | 9 / 6 | 35 / 11 | 125 / 20 | 35 / 35 |

Single points, one run each. gfn1 gradients are bitwise unchanged. gfn2 against the CPU at `-scf_threshold 1e-9`: 4.6e-10 Eh/A (1410 atoms),
1.2e-10 (s, p, d shells on nine atoms). Orbitals and density fetched after a gradient agree with the CPU (231 atoms, density within 7.3e-6 at the
default threshold). Systems above 4000 atoms, where the pair data are freed after each call, were not run with this version.

| MD, ms per step, before / after | 648 atoms | 1410 | 2910 |
|---|---|---|---|
| gfn2 | 278 / 227 | 952 / 714 | 2718 / 2623 |
| gfn1 | 268 / 250 | 714 / 609 | 3972 / 3997 |

(one run each, 6 to 25 steps, energies equal to 1e-6 Eh.)

## FP64 steps without a full solve

`-scf_pseudo_diag_fp64` (one rotation between occupied and virtual orbitals in FP64, started from the FP32 vectors) is on by default from
250 basis functions on (2000 until Dec 27, 2026); an explicit value holds for every size. 2910 atoms: gfn1 14.1 to 10.9 s, gfn2 7.9 to 5.9 s; the gradient then builds
its energy-weighted density from the occupied block of the Fock matrix (next paragraph). 1410 atoms, default threshold, against the CPU at
`-scf_threshold 1e-9`: 2.2e-7 (gfn1) and 3.5e-7 Eh/A (gfn2), with full solves 5.1e-6 and 7.0e-6.

**Energy-weighted density, W = C_o (2 C_o^T F C_o) C_o^T** (Dec 24, 2026): the product F C_o of the FP64 step is kept. The rotation of the
orbitals and the change of the potentials after the last iteration (max|dv| 4e-6 to 6e-5 Eh in the timed runs) are added with FP32
products, F being linear in the potentials; from max|dv| = 1e-2 on, or without a stored product, F is rebuilt as before. C_o^T (F C_o) is
symmetric, only its upper triangle is computed (`gemmt`, half the time). 2910 atoms: gfn1 557 to 145 ms, gfn2 378 to 110 ms; gradient against
the rebuilt form within 4e-10 Eh/A. With the switch forced on, 75 (gfn2) and 73 (gfn1) of the 112 structures take this path, within
1e-6 Eh/A of the CPU. A cell and COSMO do not take it in the tested cases (gradients bitwise as before). With `-scf_threshold` below
1e-6 it is not used.

Checked with the switch forced on for the 112 structures. This found a defect of the shared CUDA code, corrected here: with a gap between
30 kT and about 55 kT the gradient took the LUMO as occupied (CsI, Cl2 with gfn1, up to 0.27 Eh/A). ROCm was not affected.

In FP32 the same kind of step now replaces the full solves of iterations 1 and 2 as well: from 250 basis functions on (1000 until Dec 27, 2026), up to max|dq| = 1.5
(`-scf_pseudo_diag_max_dq`, 0.3 on the other backends), if the gap is above 0.05 Eh and all rotation angles are below 0.05. One full solve
is left at the start; the iteration counts of the timed systems do not change. 2910 atoms: gfn1 10.9 to 7.4 s, gfn2 5.9 to 4.9 s. Tested for
all sizes on the 112 structures: same energies, iterations +1 % in sum, one case 13 to 20. Without the two extra conditions
`na2cl2-isolated-ions` (gap below 0.01 Eh, 147 iterations anyway) did not converge. An explicit limit is used without the extra conditions.

The FP64 step (`pseudoDiagStepOcc64`) treats only the occupied orbitals in FP64: the residual `F C_o - S C_o diag(g)` is small, so its product
with the virtual orbitals and the rotation are FP32. `C_o` is orthonormalised by `1 - E/2 + 3/8 E^2` (E = C^T S C - 1, column sums below
3e-3, else Cholesky). 2910 atoms: step 2.8 to 1.0 s (gfn1), 1.4 to 0.65 s (gfn2). Rotations above 1e-3 and the complement density of
periodic cells use the step with all orbitals. The virtual orbitals handed back are FP32 (error about 1e-7).

With `-scf_threshold` below 1e-6 all orbitals and the energy-weighted density stay in FP64: the short form shifts the fixed point by 2e-8
to 1e-7 in max|dq| (1410 atoms, 1e-9: 33 instead of 22 iterations for gfn2, 28 instead of 18 for gfn1) and limits the gradient to about
1e-8 Eh/A. 1410 atoms at 1e-9: 22 and 18 iterations, within 9.6e-11 (gfn2) and 9.4e-10 Eh/A (gfn1) of the CPU.

FP32 steps with rotations below 1e-2 orthonormalise only the occupied orbitals, by the same series (`orthonormaliseOccF`): 2910 atoms gfn1
5.7 to 5.2 s, gfn2 4.2 to 4.0 s; sum of the iterations over the 112 structures unchanged within 0.5 %.

## Two cards

**Wrong default until Dec 27, 2026:** with two visible cards and at least 4000 basis functions the density was spread over both (`-gpu_density_devices`, made for CUDA). That path uses the
FP64 pattern kernel, about 130 ms per density at 2820 atoms, the block products of one card take 11 to 14. Now only on request. MD step, 2820 atoms (two 1410-atom molecules), 10 steps, 8 threads:
gfn2 1556 to 956 ms, gfn1 2117 to 1141. The large systems of this document may have been measured with it; not repeated. The setting of the eigensolver makes no difference.

Largest parts of a geometry there (gfn2 / gfn1, mean of 5, profile with synchronisation, 819 / 1010 ms): F C of the rotation step 174 / 249, orthonormalisation 104 / 94,
carried orbitals 69 / 119, rotation 61 / 89. MD hardly
runs full eigensolves any more, so the estimate below only holds for the first geometry.

Measured, not built: one column of the reduction with half of the product on each card, exchange 17 to 40 us, pays from about 3000 rows on.
Estimate for gfn1 at 2910 atoms with full solves: 1.3 to 1.7 s of 13.9 s. A shared SYCL context of the two cards fails (out of device memory).

Exchange through pinned host memory included (7320 atoms gfn2: n = 15444, 9626 occupied, ms, FP32 products alone, best of 3, bf16 parts as in the SCF):

| product | n = 6000, one / two cards | n = 15444, one / two cards |
|---|---|---|
| density, lower triangle, 3 parts | 6.0 / 8.9 | 100 / 87 |
| F C_occ, 3 parts | 9.5 / 10.3 | 171 / 117 |
| F C_occ, 2 parts | not measured | 96 / 81 |

So the second card begins to pay between these sizes, for F C first. Not built.

## 7320 atoms on one card (Dec 27, 2026)

**gfn2 did not converge at this size before**, two causes:

- oneMKL's FP32 `trsm` (2026.2, Arc Pro B70) returns wrong results when B has about 14000 rows or more and their number is not a multiple of 32, for a lower factor with left/transposed
  and right/plain: right up to 13500, errors up to 100 % at 14000, 14500, 18000, 3 % at 15444, right at 14336, 15200, 16000. The orbitals after a full solve were wrong, the SCF ended
  with an error, no wrong energy was returned in the case seen. `trsm` in `syclrt_mkl.cpp` now splits into at most 8192 rows; 6000 to 20001 rows: at most 1e-7 in all eight variants.
  FP64 `trsm` (14500, 15444), FP32 `potrf`, `trmm`, `syrk` are right. No ctest covers this size.
- Not an error, only slow: above 16384 electrons empty orbitals got occupations just above 1e-12 from the rounding of the electron count, and the density was computed in FP64. The limit now
  grows with the number of electrons (Intel GPUs only).

`polymer_2x`: single point -11784.87804495 Eh in 20 s of SCF, CPU reference -11784.87804452 ([MULTI_GPU.md](MULTI_GPU.md)). MD, 5 geometries, 1 fs: 9 to 10 iterations and 9 to 10 s per SCF (16 to 20 s before the second change),
card memory 20.5 GB, host 1.6 GB. Largest parts of one geometry (9.7 s with profile): F C of the rotation step 2.3,
orthonormalisation 1.5, carried orbitals 0.7, rotation 0.7, FP32 density 0.7.

Near the memory limit of one card (32 GB), one run of two geometries each, no reference at these sizes:

| | basis functions | card, GB | SCF, first geometry | SCF, second geometry |
|---|---|---|---|---|
| gfn2, 7320 atoms | 15444 | 20.5 | 12 iterations, 20 s | 10 iterations, 10 s |
| gfn2, 9000 atoms (cut from bulk water, 3000 molecules) | 18000 | 28.3 | 11, 32 s | 10, 16 s |
| gfn1, 7320 atoms | 20056 | 28.8 | 10, 36 s | 8, 15 s |

Host memory 1.6 to 2.7 GB. Less card memory since Dec 28: [below](#less-card-memory-near-the-limit-dec-28-2026). F C of the rotation step is the largest part: gfn1, 7320 atoms 4.6 of 16 s per geometry, gfn2,
9000 atoms 4.3 of 17.4 s.

### Products on the pair pattern in spatial order (Dec 27, 2026)

F and S vanish outside the screened pair pattern (6.9 % of the pairs at 7320 atoms), but the products with the orbitals were full ones. `buildPatternBlocks` sorts the basis functions
by place (recursive bisection of the atoms) and lists, per block of 512 rows, the spans of columns it couples to (gaps up to 256 are filled: many short products are slower).
`patternTimes` (F C, S C) multiplies these spans only, `patternOuter` (densities, W) forms only the pairs of blocks with stored entries, each once. Exact up to rounding and the pattern.

| | share of F C | share of the density (triangle: 50 %) | geometry with profile, before / after |
|---|---|---|---|
| gfn2, 7320 atoms | 50 % | 26 % | 9.8 / 8.5 s |
| gfn1, 7320 atoms | 51 % | 26 % | 16.2 / 14.2 s (second geometry) |
| gfn2, 9000 water atoms | 67 % | 35 % | 17.4 / 16.6 s |

Without profile: MD step gfn2, 7320 atoms 9.8 to 8.6 s (run of 3 minus run of 1 step, n = 1). Energies equal to all printed digits (1e-6 Eh). The FP32 density at 9000 atoms does not gain (1.10 / 1.18 s).
Used from 8000 basis functions on and for at most 80 % (F C) or 42 % (density) of the full square; at 6222 functions there is no gain. Scratch up to about 1 GB, without that memory the
full product runs. `CURCUMA_GPU_PATTERN_PRODUCTS=0` switches it off, `=1` uses it at any size.
The ctests `xtb_sycl_pattern_gfn2|gfn1` (2910 atoms) force it and fail when it does not run: energies within 5e-8 Eh, gradients within 1e-10 Eh/A of the full products. The other
`xtb_sycl_*` tests have dense patterns except one and say nothing about it (the commit message of 81be5629 claims more).
Not used in `splitProduct` (FP64 step, blocks of 1024 rows for the rounding), open shell and FP64 products. Not on CUDA/ROCm (candidate).

### Norms instead of the series below the rounding (Dec 28, 2026)

After the third iteration theta^T theta is 1e-8 to 1e-11, below the FP32 rounding of the orbitals (6e-8), and still the full series 1 - E/2 + 3/8 E^2 ran in each step because its limit
falls with max|dq|. It knows the angles of the running step only and cannot remove an older rest. Below 3e-8 (`CURCUMA_GPU_ORTH_FLOOR`, 0 = as before) `normaliseOccF` now always
restores the norms only.

| 1 fs steps, 1410 / 2820 / 7320 atoms | before | now |
|---|---|---|
| SCF steps gfn2, 20 / 6 geometries | 190 / 70 | 190 / 70 |
| SCF steps gfn1 | 160 / 56 | 159 / 57 |
| of them with the series, gfn2 | 86 / 39 | 4 / 4 |
| largest abs(C^T S C - 1) in the FP64 step, gfn2 | 1.0e-5 / 8.7e-6 | 9.0e-6 / 8.7e-6 |
| MD step gfn2, 7320 atoms (n = 1) | 8.6 s | 7.5 s |

Energies at the end of the runs equal within 1e-6 Eh (1410, 2820) and 2e-8 Eh (7320 atoms). Longer trajectories were not compared.

### Second card for one molecule (Dec 28, 2026, opt-in)

Matrices split over the cards, no dense matrix, 12900 atoms (`CURCUMA_GPU_SPLIT=2`): [SQM_DISTRIBUTED_2026-12.md](SQM_DISTRIBUTED_2026-12.md).

`CURCUMA_GPU_TWO_CARDS=1` (two cards visible, pattern products in use). The second card holds the orbitals too and repeats rotation and norms, so per FP32 rotation step only the
stored entries of F, half of G_ov = C_v^T F C_o, the quotients and the angles cross the bus (`twoStart`, `twoRotate`); the FP32 density is split by blocks of the pattern (`twoDensity`).
The orbitals are copied only after a step the second card did not follow. Copies: `syclrtPeerCopy`, pieces of 8 MB through one pinned buffer.

| | one card | two cards |
|---|---|---|
| F C_o + G_ov, n = 15444, products alone with exchange | 191 ms | 98 ms |
| the same, n = 18000 / 6222 | 361 / 16 ms | 179 / 10 ms |
| MD step gfn2, 7320 atoms | 7.3 s | 6.8 s |
| run of 1 step (2 geometries and start) gfn1, 7320 atoms | 50.7 s | 48.6 s |
| the same, gfn2, 9000 water atoms | 49.4 s | 47.1 s |
| run of 4 steps, gfn2, 2820 atoms | 6.94 s | 6.95 s |

One run each. A gain of 7 % for a whole card: two independent calculations use it better, hence off by default. The rest of a step runs on one card: carried orbitals, FP64 step, density
change, W, series, integrals, gradient. Memory per card is not reduced by the second card. A second card that fails is reported on stderr and left out.
ctest `xtb_sycl_pattern_*` tests it when two cards are visible.

With two visible cards curcuma also asked for the multi-GPU eigensolver of CUDA by default, a counted fallback and an error with `-gpu_strict true`; on Intel GPUs now only on request.

### Less card memory near the limit (Dec 28, 2026)

The peak was in the FP64 step of the occupied orbitals: 11 matrices of n^2 or n x n_occ next to the pair lists. For molecules whose full set (about 100 bytes per n^2) exceeds half of
the card (`tightMemory`; `CURCUMA_GPU_TIGHT_MEMORY=1|0` always|never)

- the scaled density columns and FP32 density factors are released before the FP64 step, its own scratch after it;
- the Cholesky factor (8 n^2 bytes) is dropped after the first full solve: the FP32 steps take S from the pair list (`factorOrOverlapF`), as they already did with carried orbitals. A
  full solve or a full FP64 rotation step builds the factor again; the scratch of the rotation steps is released first.

| | before | now |
|---|---|---|
| gfn2, 9000 water atoms, MD step | 29.5 GB, 50.1 s | 23.2 GB, 50.1 s |
| gfn1, 7320 atoms | 29.5 GB (MD step) | 23.0 GB (single point with gradient) |
| gfn2, 10200 water atoms (n = 20400), single point with gradient | - | 28.0 GB, 49 s |
| gfn2, 10800 water atoms (n = 21600), single point with gradient | - | 57 s, two cards 55 s, same energy to 1e-8 Eh |

Times are whole program runs (MD with 1 step: 2 geometries), one run each. No reference at these sizes; energies at 9000 atoms equal to the old path within 2e-8 Eh. 10800 atoms are close to
the limit of 32 GB (memory not recorded there; 31 GB by scaling); MD at that size not run. ctest `xtb_sycl_tight` (648 atoms, both paths, also with forced full solves): energies within 2e-8 Eh,
gradients within 1e-10 Eh/Angstrom.

### First SCF step from the orbitals of the single molecules (Dec 28, 2026)

The full solve of the first step took 20 of 47 s at 10200 atoms. A system of this size is a set of molecules: atoms closer than 1.3 (r_i + r_j) belong together, each molecule is
diagonalised in its block of F and S (up to 400 basis functions on the host, larger ones on the card), all occupied orbitals come first (`fragmentOrbitals`). They then take the way of
the carried orbitals: orthonormalisation, one rotation with coupled angles, the same tests of gap and angle (limit 0.15 here); a refusal leads to the full solve as before.

- The empty orbitals are far from eigenvectors; F is diagonalised among them once (`canonicalVirtuals`). Without it the later angles were poor: 14 instead of 10 steps (648 atoms).
- S among the rotated orbitals is measured, not taken from the angles: the diagonalised empty orbitals are orthonormal to 1e-5 only, which left 1e-5 between occupied and empty ones;
  FP32 and FP64 steps then had different fixed points and the SCF took 13 to 39 steps.
- From 2000 basis functions on (`CURCUMA_GPU_FRAG_START=n`, 0 = off), closed shell, no cell, every molecule neutral with an even number of electrons, none above 60 % of all functions.
- Molecules above 400 functions are cut into pieces first ([SQM_DISTRIBUTED_2026-12.md](SQM_DISTRIBUTED_2026-12.md)); the limit of 60 % holds only where that is not possible.
  Not used for a single molecule, ions, or water cut into pieces.

| single point, s (program run) | full solve | from molecules | SCF steps |
|---|---|---|---|
| 3000 water atoms, gfn2 / gfn1 | 2.7 / 3.9 | 1.9 / 2.7 | 11 / 10, both |
| peo201-water500, 2910 atoms | 3.2 / 4.1 | 2.9 / 3.6 | 12 / 10, both |
| peo201x2-water1500, 7320 atoms | 20.6 / 37.2 | 13.2 / 23.0 | 12 / 10, both |
| 10800 water atoms with gradient, gfn2 | 57 | 34 | 11, 12 |

One run each. Energies equal within 2.1e-7 Eh. Later geometries of an MD are not faster, they started from the previous orbitals already. urea400-water1000: the gap closes during the SCF, full
solves are needed with either start (not finished within 25 s). ctest `xtb_sycl_molecules`.

### Fix: HOMO and LUMO of water (Dec 28, 2026)

The last step without a full solve printed Rayleigh quotients as HOMO and LUMO when G_oo did not fit into the scratch space (more than about 62 % of the orbitals occupied, as in water) or when a
second FP64 step followed. gfn2, 1500 water atoms: gap 4.91 instead of 4.37 eV, 3000 atoms 4.95 instead of 4.12 eV. Energy and gradient were right. Now both are always
eigenvalues (`edgeEigenvalue`), within 3e-3 eV of the CPU (648 and 1500 atoms). Present since the FP64 step of the occupied orbitals was added; Intel GPUs only.

Two calculations at the same time on one card: once in one attempt `UR_RESULT_ERROR_DEVICE_LOST` (gfn1, 2910 atoms, while a gfn2 run used the same card; the xe driver logged an engine reset). The
same runs alone on a card passed. Cause not established.

## Density

- FP32 products while the eigenvectors are FP32 and the previous step had max|dq| > 3e-4 (`CURCUMA_GPU_DENSITY_FP32_DQ`). At 2910 atoms
  the FP32 density changes max|dq| by about 1e-5; used up to the end it cost one more FP64 step. The last steps are FP64.
- One FP64 product per geometry was left, the base of the later changes: 205 (gfn1) and 91 ms (gfn2) at 2910 atoms. Since Dec 25, 2026 it is
  split (`densitySplit`): row i of C rounded to multiples of a power of two h_i >= 2^-12 |C_i| gives G, and **2 C C^T = 2 G G^T + D S^T + S D^T** with
  D = C - G, S = C + G. FP32 adds the terms of G G^T without rounding (multiples of h_i h_j, sums below 2^24 h_i h_j), D is
  small, the diagonal is computed in FP64: 47 and 32 ms. `CURCUMA_GPU_DENSITY_SPLIT=0` restores the FP64 product, which is also used
  below max|dq| 1e-6.

  | energy error, 40 geometries, 1410 atoms, Eh, mean / largest | gfn1 | gfn2 |
  |---|---|---|
  | FP64 product | -2e-9 / 2.4e-8 | 2e-9 / 2.3e-8 |
  | split, grid per row | 1.2e-8 / 3.1e-8 | 1.6e-8 / 3.9e-8 |
  | split, one grid 2^-11 | 5.8e-8 / 9.9e-8 | 5.3e-8 / 7.6e-8 |
  | FP32 products over 128 orbitals, added in FP64 (rejected) | 3.9e-5 / 4.5e-5 | 2.4e-5 / 2.8e-5 |
  | one FP32 product (rejected) | 5.5e-4 / 5.9e-4 | 3.6e-4 / 3.9e-4 |

  MD step with `-scf_extrapolation local`, before / after, two seeds: 1410 atoms gfn2 453/441 and 452/435 ms, gfn1 408/392 and 389/374; 2910 atoms gfn2
  1566/1500 and 1620/1566, gfn1 2278/2122 and 2282/2125.

  The FP32 sum of squares always errs to the same side, so the energy shows it long before the gradient does (median 3.2e-7 Eh/A with
  either product).
- Screened storage: block products of which only the stored pairs are kept (`densityPatternBlocks`), in FP64 only above 20 % stored
  pairs, else the kernel of the CUDA backend. Dense storage: `syrk` instead of `gemm`.
- Density and populations of the whole SCF at 2910 atoms: gfn1 2.3 to 0.8 s, gfn2 1.1 to 0.5 s.
- 2910 atoms against the CPU at the default SCF threshold: gradients within 3.0e-5 Eh/A (gfn1), 8.2e-6 (gfn2); 1410 atoms with
  `-scf_threshold 1e-9`: 1.8e-9 and 1e-10.

## Reproducibility

Three runs each of 231, 648 and 1410 atoms (both methods, mixed precision and FP64 only) give bitwise equal gradient files. Some
oneMKL routines change their last bits from run to run on this card (oneAPI 2026.2, six repeats each): `gemv` without transposition,
`symv`, `nrm2`. The runtime uses its own `gemv` and `dot` for `nrm2`; `symv` only serves the solver checks here. The host `ssyevd` of MKL
depends on the alignment of its arrays, which are therefore aligned to 64 bytes. `gemm`, `syrk`, `trsm`, `trmm`, `potrf`, `dot` and
transposed `gemv` repeated bitwise.

## Not tested, not implemented

- Large-system modes, long MD, `-gpu_eigen_strategy`, NPT.
- Builds without a host LAPACK, periodic cells above 192 atoms.
- Native ab-initio QM has its own page: [QM_SYCL.md](QM_SYCL.md). The CUDA source got three explicit `nullptr` arguments and other include paths, not compiled with nvcc.

## Pattern density tiles on Intel (Jan 2, 2027)

`CURCUMA_GPU_DENSITY_TILES=1` (own 4 x 4 tile kernel, a gain on an RTX A4500) gives none on one Arc Pro B70: polymer.xyz
SP with gradient, gfn2 1.43 / 1.44 s, gfn1 1.70 / 1.70 s off / on (two runs each, first cold run dropped). Same energies.
