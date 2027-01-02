# Native QM on Intel GPUs (`-gpu sycl`)

🤖 AI-generated, ⚙️ machine-tested on two Intel Arc Pro B70 (Dec 2026). Human production testing is pending.

`hf`, `hf-3c`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan`, the double hybrids, `mp2` and `ri-mp2` run with `-gpu sycl` in a build with
`-DUSE_SYCL=ON`. The parts are those of the CUDA backend ([QM_GPU_ROADMAP.md](QM_GPU_ROADMAP.md)): stored and integral-direct J/K,
the resident SCF loop, one- and two-electron gradients, V_xc and its gradient, RI-J, RI-JK, MP2, RI-MP2, ECP, open shell.
`scripts/cuda2sycl.py` rewrites `qm_methods/cuda/qm_gpu_*.cu` at build time; `sycl/qm_sycl.cpp` compiles one file per object.

## What differs from CUDA

- **Compiled ahead of time.** The J/K and gradient kernels take more than 50 s in the just-in-time compiler. The build therefore
  contains machine code for `intel_gpu_bmg_g31` (Arc Pro B70); other Intel GPUs translate the `spir64` image at the first start.
  Add their name to `-DSYCL_GPU_TARGETS`. The files with one kernel per class are split into 7 parts (`QM_MD_PART`).
- **J/K kernels** (`qm_gpu_direct_md_impl.cuh`, `USE_SYCL` branches): 16 lanes with 256 registers, Boys function without division
  and exp, J of the bra pair summed over the sub-group before one atomic addition, fewer slices, quartets sorted by contraction length.
- **Two-electron gradient** (`sycl/qm_gpu_grad_md_sycl.cu`): one lane per quartet instead of one sub-group, the density is folded in
  before the Hermite recursion, each unordered class pair once. Formulas at the head of the file. Used up to d functions; f and g
  functions and the MP2 gradient keep the shared kernels.
- **V_xc** (`qm_gpu_xc.cu`): the AO values stay on the card between the SCF steps (`-qm.gpu_xc_ao_cache`, share of the free memory, 0.3 on
  SYCL; `-qm.gpu_xc_max_memory_mb` limits it further); in the early SCF steps (until `||dP|| < -qm.gpu_fp32_switch`, from 150 functions on, no warm start)
  the matrix products of V_xc are FP32, with direct, stored and RI J/K. The last steps are FP64. `-qm.gpu_xc_fp32 on|off|auto`;
  `on` also works below 150 functions, `auto` is off with `-qm.gpu_eri_precision fp64`.
  Closed shell with AO screening only.
- **Integral-direct from 110 functions on** (`-qm.gpu_direct auto`, s, p, d shells): faster than filling the stored tensor. Basis sets
  with f functions keep the stored tensor as long as it fits, except for functionals without exact exchange (J engine, below). `-qm.gpu_direct off` or `-qm.scf_direct off` restores the tensor.
- **Coulomb matrix without exchange** (`qm_gpu_direct_j.cu`, `-qm.gpu_j_engine auto|on|off`): functionals without exact exchange (lda, pbe,
  tpss, scan) need no K, so the density is folded into the Hermite basis once per primitive pair and no shell quartet is formed (J engine).
  s to g shells and cartesian d functions (then FP64 only). Pairs of Hermite classes with La + Lb + Lc + Ld <= 8 have a compile-time
  kernel, the others kernels with loops, as the largest ones took 22 minutes to compile. The lists are cut into short segments: a few long
  tasks left most of the card idle (benzene/def2-TZVP 3.3 against 0.35 s for the J builds). Contributions below 1e-7 Eh are computed in FP32 in every
  build, with a smaller bound for a strict SCF. The source is shared with CUDA and off there (not compiled, not measured).
- `eriThreadKernel` (thread per quartet, stored tensor) gives wrong integrals on SYCL, cause not found; it is switched off there and the
  block kernel does its classes (benzene: 234 against 210 ms in total).
- **Short launches**: the `xe` driver resets the engine when a kernel does not yield within 640 ms and a second process wants the
  card. The weight derivative of peo201 (1410 atoms) ran 13 s in one launch and failed that way when other tests shared the card.
  It is now split by points (`kWgradPairsPerLaunch`, Intel only); the summation order, and so the result, is unchanged. Other
  long kernels were not checked for this.
- **Open: occasional engine resets.** The kernel log shows single `xe` engine resets since Dec 26, 2026 also with short kernels and one
  process per card; cause unknown. 903 short test runs on Dec 30 gave 6 resets and no failure, but one test
  (`qm_gpu_dft_xc_nh3_lda_vwn5`) failed once in a full group run at the time of a reset and passed 50 repeats.

## Measurements

Dec 29, 2026, def2-SVP, whole `-sp` run in seconds, one run each, 8 threads. CPU: same machine, exact integrals unless RI is named.
"First port" is the state with the J/K kernels above but without the gradient, V_xc and integral-direct points.

| Molecule | Run | CPU | first port | now |
|---|---|---|---|---|
| caffeine (246 functions) | hf | 6.2 | 3.0 | 1.1 |
| | hf, gradient | 11.3 | 9.7 | 2.2 |
| | pbe | 9.6 | 4.9 | 1.4 |
| | b3lyp | 9.3 | 4.7 | 2.2 |
| | b3lyp, gradient | 15.1 | 12.1 | 3.7 |
| | hf, `-qm.ri jk` | 0.92 | 0.75 | 0.76 |
| | pbe, `-qm.ri j` | 3.0 | 4.1 | 1.3 |
| | ri-mp2 | 7.8 | 3.6 | 1.8 |
| C18H32O16 (636 functions) | hf | 53.5 | 7.6 | 7.7 |
| | hf, gradient | - | - | 16.2 |
| | pbe | - | - | 8.2 |
| | pbe, `-qm.ri j` | 16.0 | 14.5 | 7.9 |
| | b3lyp | - | - | 15.0 |
| | b3lyp, `-qm.ri jk` | - | 23.5 | 18.9 |

FP32 products in V_xc against FP64 throughout (pbe, tpss, b3lyp with RI, both molecules): same energy in all 8 printed decimals, same
number of iterations (one more at a threshold of 1e-9 and for tpss on C18H32O16).

Meta-GGA, `-qm.ri j`, FP64 against FP32 products, whole run (Dec 30, 2026, one run each): caffeine tpss 4.6 / 2.6 s, scan 3.6 / 2.4 s;
C18H32O16 tpss 32.5 / 18.2 s (V_xc 29.8 / 15.5 s).

J/K builds of the pbe SCF with and without the J engine (Dec 30, 2026, one run each): caffeine 1.03 / 0.15 s, C18H32O16 8.16 / 0.95 s (whole
run 16.6 / 8.2 s). With f and g shells, whole run: benzene/def2-TZVP 14.0 / 1.2 s (stored tensor 3.3 s), benzene/def2-QZVPP 8.9 s with
(stored tensor: not finished after 60 s), caffeine/def2-TZVP 5.3 s with (`-qm.ri j` 3.6 s). Largest deviation of J from the CPU tensor in the first build, benzene: 3.4e-10 (J/K kernels: 1.6e-9).

Two-electron gradient of caffeine alone: 7.57 s with the shared kernel, 0.82 s with the new one (12.1 million quartets), largest
difference 2.4e-12 Eh/A. HF on 117 atoms (1080 functions): 47 s.

## Tested

- All 111 registered GPU tests of the native QM methods with `CURCUMA_TEST_GPU=sycl` (set by CMake in a build with SYCL and without
  CUDA): J/K, SCF, gradients against the CPU (1e-9 Eh/Bohr) and against finite differences, V_xc, RI, MP2, ECP, open shell, f and g
  functions; the 25 tests of `ctest -L sycl` (GFN-FF, gfn1, gfn2), one of them on both cards.
- Molecules up to 117 atoms by hand; optimisations only of formaldehyde and water.

## Not tested, not implemented

- Periodic cells: `qm_gpu_pbc.cu` runs on SYCL since Jan 2, 2027 (translated like the other files; exchange-correlation
  on the CPU as with CUDA). One Arc Pro B70: `qm_periodic_gpu_*` 9/9, card against CPU <= 6e-13 (Eh, Eh/A) on four cells,
  FD gates pass. By default the SCF J/K stays on the CPU (counted `qm_pbc_jk`): the device path needs
  `-qm.pbc_k_screen > 0` (water 2x2x2, 24 atoms: SCF loop 707 -> 169 ms with 1e-10, same energy). The gradient is slower with
  the card at the default share (`-qm.gpu_pbc_real_share` 0.4: 7.6 s, 0: 5.5 s, 1: 20.3 s):
  [INTEL_LEVERS_2027-01.md](INTEL_LEVERS_2027-01.md). Cells above 36 atoms not measured.
- At an SCF threshold of 1e-10 the integral-direct SCF of benzene needs more iterations than the CPU run with the stored tensor (pbe 17
  against 15, b3lyp 19 against 14), same energy.
- Other Intel GPUs, Windows, two GPUs for one QM calculation, long MD and long optimisations.
- CUDA: the changed `.cu` files were not compiled with nvcc. Both V_xc levers are off there by default, so its numbers should not change.
  To measure them: `-qm.gpu_xc_fp32 on`, `-qm.gpu_xc_ao_cache 0.3`, stage times with the environment variable `CURCUMA_QM_GPU_XC_PROFILE=1` and
  `-verbosity 2`; tests `qm_gpu_dft_scf_benzene_*_fp32xc`. On an RTX 5090 the matrix products take 93 % of V_xc for a meta-GGA (another
  session, one 28-atom complex, 319 functions, FP64).
- J with K (HF, hybrids): f and g functions run the generic kernel (one sub-group per quartet): benzene/def2-TZVP direct 9.1 s, stored 2.6 s.

## Incremental V_xc (Jan 1, 2027)

`-qm.gpu_xc_incremental 1e-3` (default 0 = off). After the FP32 phase one FP64 build is kept on the card (rho, grad rho,
the coefficients per point, P, W); the next builds compute `phi dP` and `phi^T dY` in FP32 and add them, while `max|dP|`
stays below the value. Density sums, functional and energy sums stay FP64. Closed shell, LDA/GGA (and their hybrids)
with AO screening; 64 bytes per grid point and three matrices of extra card memory.

One Arc Pro B70, one run each, aaa-bglc (117 atoms, 1080 functions), def2-SVP; SCF loop off / on, difference of the
total energy:

| Run | SCF loop | energy difference |
|---|---|---|
| pbe energy | 31.6 / 23.4 s | below 1e-8 Eh (printed digits) |
| pbe energy, `-qm.gpu_xc_ao_cache 0.9` | 26.7 / 18.5 s | below 1e-8 Eh (printed digits) |
| pbe `-qm.scf_threshold 1e-7` | 51.9 / 32.0 s | below 1e-8 Eh (printed digits) |
| pbe energy and gradient | 46.9 / 30.5 s | 3e-11 Eh, gradient 9e-11 Eh/A |
| b3lyp energy and gradient | 72.6 / 62.6 s | 1.2e-10 Eh, gradient 2e-10 Eh/A |

`-opt` (acetic acid dimer, pbe): 82 steps identical to the printed digits, then the paths drift apart in the flat region,
final energies 4e-8 Eh apart (106 / 105 steps). ctest `qm_gpu_xc_incremental_sycl` compares energy and gradient.

Not tested: other systems, LDA, charged or metallic systems, `-md`, CUDA (not compiled with nvcc).

## V_xc beside the CPU J/K (`-qm.gpu_xc_overlap on`) on Intel (Jan 2, 2027)

The switch of the CUDA work works unchanged. One Arc Pro B70, 8 threads, two runs each way: urea3-water8 (48 atoms,
500 functions), gqc-rxn-3c `-qm.ri jk`, SCF loop 14.5 / 14.4 s off and 13.3 / 13.4 s on, same energy in the printed digits.
Default stays off. 117 atoms with this setting need more than 14 GB of host memory.

## V_xc over occupied orbitals (Dec 30, 2026)

The resident SCF loop hands the occupied orbitals to the V_xc kernels (`P = (sqrt(2) C)(sqrt(2) C)^T`). Meta-GGA runs
`[phi, d_k phi] W` instead of `[..] P`, LDA/GGA `X = (phi W) W^T`. Switch off: `CURCUMA_QM_GPU_XC_ORB=0`.

One Arc Pro B70, one run each, SCF loop, same energy and iteration count:

| System | Functions | off | on |
|---|---|---|---|
| C18H32O16 tpss def2-SVP | 636 | 14.4 s | 12.0 s |
| benzene tpss def2-SVP | 114 | 0.48 s | 0.38 s |
| caffeine pbe def2-TZVP | 494 | 4.24 s | 3.98 s |
| C18H32O16 pbe def2-SVP | 636 | 6.2 s | 6.1 s |

Not compiled with nvcc.

## J/K with f shells: slots of the generic kernel (Dec 30, 2026)

Classes with f/g shells run in the generic kernel, whose number of concurrent quartets is `blocks per SM * sms * 4`.
SYCL uses 16 blocks per SM instead of 4 (CUDA unchanged). Caffeine b3lyp/def2-TZVP, one Arc Pro B70, one run each,
SCF loop with 4 / 8 / 16 / 32: 146 / 86 / 64 / 62 s, scratch 63 / 90 / 143 / 250 MB, energy -680.25624240 Eh in all.
Before the change the generic kernel took 92 of 98 s of the J/K kernel time (25 % of the quartets).

### Fixed kernels for the classes with one f shell (Dec 30, 2026)

SYCL compiles the McMurchie-Davidson templates for the 54 classes with exactly one f shell and no g shell
(`cuda/qm_gpu_direct_md_f.cu`, FP64, also in the FP32 phase); g shells and two or more f shells stay generic.
Same case, one run each: these classes 44.0 -> 13.9 s of kernel time (all 54 faster), SCF loop 64.7 -> 37.4 s,
energy -680.25624240 Eh with and without (`CURCUMA_QM_GPU_DIRECT_MD_F=0`). Split thresholds (`kMdState1/2`) for these classes: 700/400 gives 81 s, 200/120 15.5 s,
so the d values 340/200 stay. ROCm: [QM_ROCM.md](QM_ROCM.md); CUDA: opt-in, [QM_GPU_ROADMAP.md 4.5a](QM_GPU_ROADMAP.md#45a-fixed-jk-kernels-for-classes-with-one-f-shell-cuda-opt-in-jan-1-2027-ai-one-rtx-5090).

## Two-electron gradient with f shells (Dec 31, 2026)

`sycl/qm_gpu_grad_md_sycl.cu` also covers all 54 classes with one f shell; classes with two or more f shells stay in the
kernel of `qm_gpu_grad.cu`. The plugin needs `--offload-compress` for this (566 MB; uncompressed it did not link, past the
2 GiB reach of the x86 relocations). f-pair tables are only built if all tables stay below 2 GiB;
`CURCUMA_QM_GPU_GRAD_MD_F=0` switches the f kernels off.

Caffeine pbe/def2-TZVP, one Arc Pro B70, one run each: two-electron gradient 62.5 -> 32.9 s (one-f classes 42.7 -> 7.6 s),
largest difference of a component 1.1e-9 Eh/Angstrom. Unexplained: the two-f classes, which run in the old kernel in both
cases, take 17.8 s with the f kernels switched on and 12.3 s without.

## Chunked density kernel (Jan 2, 2027, AI-generated, opt-in)

`densityXCKernel` starts one work item per point (2048 per block), each summing over all functions. With
`CURCUMA_QM_GPU_XC_CHUNKS=<n>` (32) `densityPartKernel` sums chunks of n functions, one work item per (point, chunk),
and the kernel adds the chunk sums. One Arc Pro B70, pbe/def2-SVP with gradient, n = 2, same energy to 8 decimals:

| Molecule | Functions | "density+XC" off / 32 / 64 (ms) | SCF loop off / 32 (ms) |
|---|---|---|---|
| caffeine | 246 | 420 / 155 / 183 | 1550 / 1298 |
| C18H32O16 | 636 | 2186 / 593 / 637 | 9902 / 8330 |

Closed-shell LDA/GGA/hybrid; meta-GGA and UKS keep their kernels. ctest `qm_gpu_xc_chunks_sycl` (energy < 1e-10 Eh,
gradient < 1e-9 Eh/A), `qm_gpu_dft_*`, `grad` and incremental tests pass with the switch on (51). Not checked: CUDA
(source changed, not compiled with nvcc), two cards, molecules above 636 functions. Default off.

