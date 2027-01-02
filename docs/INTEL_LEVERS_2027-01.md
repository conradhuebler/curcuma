# Intel GPU levers for a single system (Arc Pro B70, SYCL), Jan 2, 2027

AI-generated (Claude). Branch `feature/qm-sycl-parity`, binary and plugin copied from `release/` at 13:01 on Jan 2, 2027
(build of the coordinating session, uncommitted merge included). One machine: Ryzen 9 9950X3D, two Arc Pro B70, oneAPI 2026.2,
Level Zero v2 adapter. Nothing in the repository was changed, nothing committed. Scripts, outputs and the standalone
benchmarks are in `/tmp/claude-1000/s/142323593927/scratchpad/il/` (`mb*.cpp`, `b*.sh`, `out/`).

Evidence codes used below:

- **M** = measured in this session (one card, 8 host threads, under the shared GPU lock; n = 1 unless stated).
- **P** = measured here with a standalone prototype or mock of the kernel, not inside curcuma.
- **D** = taken from an existing document of the repository, not re-measured.
- **E** = estimate from measured parts; nobody has run it.
- **W** = from vendor documentation (web), URL given.

All times are wall times. Runs overlapped at times with tests of the coordinating session and with my own private
plugin link (niced); where that matters it is said. CPU numbers in this report are therefore less reliable than card numbers.

---

## 0. The card in numbers (M, standalone SYCL programs `il/mb.cpp`, `mb2.cpp`, `mb5.cpp`, `mb6.cpp`)

| Quantity | Value | Consequence |
|---|---|---|
| Kernel launch + wait, in-order queue | 4.9 us; without wait 1.4 us | launch latency is not a lever; the v2 adapter is already cheap |
| Copy host <-> card, 8 B to 64 kB | 5-8 us (USM host), 10-14 us (pageable) | small read-backs cost about one launch |
| Copy 64 MB | 28.5 GB/s | transfers are not a bottleneck below GB sizes |
| Memory traffic on the card | 265 GB/s copy, about 530 GB/s read+write | V_xc is not bandwidth-bound (section 2.1) |
| FMA chain FP64 / FP32 (best sub-group) | 331 / 3135 Gop/s, ratio 9.5 | |
| FP64 division, sqrt, erf, exp, pow(x, 4/3) | 30-49, 48-51, 23, 54, 14 Gop/s; FP32:FP64 = 30, 29, 26, 10 | FP64 div/sqrt/pow are 7-20 times slower than an FP64 FMA |
| FP64 1/x from an FP32 reciprocal + 2 Newton steps | 64 Gop/s (2.1x the division) | pattern of `syclrt::m_rsqrt`, not yet used for divisions |
| FP64 sqrt from FP32 rsqrt + 1 step | 79 Gop/s (1.6x) | |
| 256 registers (`grf_size<256>`), sub-group 16 | no gain on a kernel that does not spill (319 vs 301-331 Gop/s) | only for kernels that spill, as already used |
| oneMKL gemm FP64 / FP32, n >= 1000 | 1.3-1.4 / 15-22 TF/s | ratio 11-16 |
| oneMKL gemm bf16 x1 (`float_to_bf16`) | 110-116 TF/s at n = 2048-4096 | as in `docs/SQM_SYCL.md` |
| **oneMKL `gemm_bias` (int8 x uint8 -> int32)** | **250-300 Tops/s at n = 2048-4096**, 200 entries checked against the host, 0 wrong | integer products are about 200 times the FP64 gemm rate: an exact FP64 product from integer slices is possible (lever Q4) |
| Device gemm call, n = 64-128 | 10-16 us including the call | device BLAS beats the host from n = 64 on; call overhead is not the reason small systems are slow |

Vendor facts (W, collected by a web search on Jan 2, 2027):

- BMG has native FP64 (`aspect::fp64`); the driver emulation switches are for older parts.
  https://raw.githubusercontent.com/intel/llvm/sycl/llvm/include/llvm/SYCLLowerIR/DeviceConfigFile.td
- Sub-group sizes on BMG are 16 and 32 only (no 8). Same source. (My SIMD8 test crashed with a segmentation fault instead of an error.)
- oneMKL compute modes (`float_to_bf16`, `_bf16x2`, `_bf16x3`, `float_to_tf32`) exist for gemm, gemmt/gemmtr, syrk, syr2k
  in real single precision; there is no double-precision alternate mode and no integer emulation mode in oneMKL.
  https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-dpcpp/2026-3/compute-modes.html
- Large register file: 256 registers halve the hardware threads per EU (documented for the Max series; BMG not named);
  Intel's own case study found SIMD16 with default registers faster than SIMD32 with large registers.
  https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/small-register-mode-vs-large-register-mode.html
- The Level Zero v2 adapter (immediate command lists only) is the default on Xe2. The batch-size variables belong to the
  old adapter. https://raw.githubusercontent.com/intel/llvm/sycl/sycl/doc/EnvironmentVariables.md
- `xe` driver: preempt timeout 640 ms, job timeout 5 s, both at most 10 s through sysfs.
  https://raw.githubusercontent.com/torvalds/linux/master/drivers/gpu/drm/xe/Kconfig.profile
- `joint_matrix` lists BMG (int8 with int32 accumulator, bf16/fp16 with fp32 accumulator); ESIMD has `xmx::dpas`.
  Xe2 combinations are not listed in the ESIMD page.
  https://raw.githubusercontent.com/intel/llvm/sycl/sycl/doc/extensions/experimental/sycl_ext_matrix/sycl_ext_oneapi_matrix.asciidoc
- AOT builds emulate specialisation constants through a buffer: no constant folding, so they are no lever here.
  https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/specialization-constants.html

Environment switches tried on gfn2/caffeine, single point with gradient, 2-3 runs (M): default 0.253 s;
`SYCL_CACHE_PERSISTENT=1` 0.264-0.275 s; `SYCL_UR_USE_LEVEL_ZERO_V2=0` 0.277-0.283 s; `UR_L0_V2_FORCE_BATCHED=1`
0.295-0.298 s; `NEO_CACHE_PERSISTENT=0` 0.436-0.439 s. **No switch is faster than the default.** The driver's own kernel cache
(`~/.cache/neo_compiler_cache`, 274 MB here) is on by default and saves 0.18 s per process; the sentence in
`docs/SQM_SYCL.md` that oneMKL "stores them nowhere" no longer holds on this machine (a run with an empty cache
directory took 0.438 s, the next two 0.259-0.266 s).

---

## 1. What was tried and why it did not pay off

### 1.1 V_xc "density tiles" / V_xc is the largest item on SYCL (TODO 2026-12-30)

Real cause found (M + P). For a pure GGA the V_xc build is not bound by the matrix products in the early steps and not by memory
traffic. Three things add up, measured with a private plugin that times every launch site of `qm_gpu_xc.cu`
(C18H32O16, pbe/def2-SVP, 636 functions, 640200 points, 314 groups of <= 2048 points, 21 builds, 8.47 s):

| Part | Time | Cause |
|---|---|---|
| FP64 gemm of the last 9-10 builds (`X = phi P`, `W = phi^T Y`) | about 4.8 s (E from 240 ms per product per build, P) | FP64 gemm runs at 0.7-1.4 TF/s |
| `densityXCKernel` | 2.30 s, 6908 launches of 333 us (M) | one launch has only 2048 work items, each with a loop over all functions: the card is mostly idle |
| casts FP64 <-> FP32, combine, gather, scatter | 0.27 + 0.23 + 0.14 s (M) | AO cache is FP64, every FP32 product converts its operands |
| FP32 gemm of the early builds | about 0.35 s (P: 16 ms per product per build) | |

- Mock of the density loop with the same sizes (P, `il/mb3.cpp`): 100 groups x 2048 points x 448 functions take 34.4 ms as coded
  and 7.6-8.0 ms when one work item handles a (point, chunk of 32-64 functions) pair (4.3-4.5x); 5.0-5.3 ms with FP32 AO values.
  The same data in 15 launches of 16384 points: 4.6 against 19.8 ms (caffeine sizes). FP32 storage alone does not help
  (21.6 against 19.8 ms).
- Larger groups (`-qm.gpu_xc_block_points`, M): caffeine V_xc 959 / 793 / 720 / 699 / 717 ms for 2048 / 4096 / 8192 / 16384 /
  32768 points (SCF loop 1136 -> 900 ms at 8192); C18H32O16 gets slower (5.6 / 6.2 / 7.3 / 7.1 / 7.8 s) because the
  AO screening of a large group keeps more functions and the cache no longer holds every group. So the fixed value 2048 is right
  for large molecules and wrong for small ones; the kernel shape is the real fix.
- Without AO screening (`-qm.xc_ao_threshold 0`): 1.83 s (caffeine), 18.1 s (C18H32O16). Screening is worth 2-3x and must stay.
- The CUDA tile kernel addresses gemm rate; on this card the FP32 gemm is not what is slow.

### 1.2 `-qm.gpu_xc_overlap` (V_xc beside CPU RI-JK): small gain

Plausible from 1.1: it only hides the V_xc time behind the host J/K; it does not shorten V_xc. D: 14.5 -> 13.3 s. Not re-measured.

### 1.3 Periodic HF/DFT on SYCL: "no gain at 24 atoms"

Real cause (M, water 2x2x2 of the 6 A cell, 24 atoms, HF with gradient, 13.3 s on the card, 13.4 s on the CPU):

- **The SCF J/K does not run on the card at all by default**: counted fallback `1 x qm_pbc_jk` ("the device path needs
  -qm.pbc_k_screen > 0"). SCF loop 707.0 ms with and without `-gpu sycl`. With `-qm.pbc_k_screen 1e-10` the loop takes 169 ms
  on the card (4.2x), same energy to the printed digits. The loop is 5 % of the run.
- **The gradient gets slower with the card.** Real-space 3-centre derivatives: CPU alone (`-qm.gpu_pbc_real_share 0`) 5.49 s,
  default share 0.4: 7.58 s, share 0.7: 14.95 s, card alone (1.0): 20.3 s. The device kernel is 3.7 times slower than 8 CPU
  threads; the default 0.4 was chosen for another card. Balanced share from these two rates: about 0.2 (E: 4.3 s).
- The setup (3-index integrals, real 2.4 s + reciprocal 1.7-1.9 s) is host work.
- 36 atoms (3x2x2): 30.1 s card, 31.1 s CPU, same pattern. Larger cells not run (time).

### 1.4 FP64-heavy paths ("B70 FP64 is weak")

Confirmed and quantified (section 0): FMA 9.5x, gemm 11-16x, division/sqrt/erf 26-30x behind FP32. Where the code already
avoids FP64 (gfn1/gfn2 rotation steps, split density, FP32 V_xc phase, FP32 J contributions) it is fast. What is left in FP64
and shows in the profiles: V_xc final builds, RI-JK contractions ("cuBLAS FP64"), RI-MP2 GEMM (198 of 217 ms of the energy at
caffeine), the RI-J/RI-JK gradient kernel, the quartet gradient kernel, the periodic derivative kernel, `weightGradKernel`.

### 1.5 Two-f integral classes, two-f gradient classes slower with the f kernels on

Not investigated (needs def2-TZVP runs of 40-150 s each and a per-class profile; time went to the SVP cases). D only.
One hint from section 0: large register mode halves the threads and gains nothing unless the kernel spills; a generic kernel that
shares the card with 54 large-register kernels was not examined.

### 1.6 FP64 emulation / int8 variants exist only for CUDA

The CUDA path uses cuBLAS' fixed-point emulation and an own int8 split (`-qm.gpu_xc_int8`, `qm_gpu_emulation.cuh`). oneMKL
has no such mode (W), which is why the SYCL BLAS layer has none. But the integer product itself exists and is fast (M, section 0):
36 `gemm_bias` products of the shape 2048 x 448 x 448 take 0.27 ms against 1.23 ms for one FP64 gemm (4.5x);
448 x 448 x 2048: 3.3x; 1080^3: 4.4x; 3000^3: 4.9x; 6222 x 3900 x 6222: 1.9x; **2048 x 215 x 215: 0.2x** (4 Tops/s,
an odd dimension falls off the fast path: pad to a multiple of 16 or 32, not tested which). Splitting and recombining
were not built or timed. See lever Q4.

### 1.7 `CURCUMA_GPU_DENSITY_TILES` for gfn1/gfn2 on Intel: no gain (D, Jan 2)

Consistent with the profile (M): at 2910 atoms the pattern density is 6 % + 5 % + 3 % of a geometry and already uses block
products; the largest item is F C of the rotation step (16-18 %), which runs at the FP32 rate of the card
(4.1e11 flops in 18.3 ms = 22 TF/s). There is no single slow kernel left; see 2.3.

### 1.8 Small systems on the card (gfn1/gfn2)

Not a failed experiment but the standing result "below some hundred atoms the CPU is as fast or faster" (D). Measured again (M),
gfn2, MD step in ms (25 minus 5 steps), CPU 8 threads / one card:

| atoms | CPU | card | single point with gradient, whole run, CPU / card |
|---:|---:|---:|---|
| 24 (caffeine) | 1.7 | 6.7 | 0.02 / 0.26 s |
| 58 | 4.3 | 8.5 | 0.03 / 0.29 s |
| 90 | 5.7 | 11 | 0.03 / 0.32 s |
| 173 | 13.6 | 19.1 | 0.06 / 0.33 s |
| 231 (gap 0.32 eV) | 27 | 39 | 0.09 / 0.40 s |
| 309 (peptide, gap 1.36 eV) | 166 | 35 (17 in a second series) | 0.37 / 0.43 s |
| 325 (polystyrene) | 32 | 32 | 0.09 / 0.34 s |
| 648 (water) | 96 | 63 | 0.20 / 0.58 s |

Causes (M, `CURCUMA_GPU_PROFILE=1`, difference of the cumulative profiles of geometry 4 and 14):

- A step at 24 atoms is about 120 device operations of 0.1-1 ms each (66 basis functions): every one is latency, none is
  compute. There is no kernel to tune; the CPU does the whole step in 1.7 ms.
- Start of a process: gfn2 0.33 s for 3 atoms against 0.017 s on the CPU; GFN-FF and HF on the same plugin 0.13 and 0.12 s.
  So gfn1/gfn2 pay about 0.2 s more than the plugin load: first calls of oneMKL routines (with a warm driver cache) in the
  FP32 steps, split density and rotation (44, 31, 30, 20 ms in the first profile of a 6-function molecule). The background
  warm-up only starts at 300 functions.
- 309 atoms: the HOMO/LUMO search of the FP64 step (4.9 ms) and the gap test before the carried rotation (2.2 ms) are 26 % of a
  synchronised geometry (27.6 ms). Both are block-Krylov loops of about 30 tiny products with a stream synchronisation and a
  `potrf` info download per pass. Share at 1410 atoms: 7 %, at 2910 atoms: 5 %.
- 231 atoms, gap 0.012 Eh: 84 full FP32 eigensolves in 26 geometries (33 % of the time), because the gates of the rotation
  steps (gap above 0.05 Eh) refuse. Small-gap systems fall back to the host eigensolver on the card as on the CPU.

### 1.9 `-large_system_mode local` on the card: small gain

M (gfn2, single point with gradient): 2910 atoms 2.65 s card / 3.35 s CPU; 7320 atoms 6.35 / 8.03 s; exact solve on the
card at 7320 atoms 13.9 s. Trace at 7320 atoms (card): conjugate gradients 2.48 s (device steps 1.28, pack and upload 0.45,
residual 0.41), orthonormalisation on the host 1.02 s, density on the host 0.58 s, pieces 0.50 s, F to blocks 0.16 s; the
remaining 1.6 s are integrals, Fock matrix and gradient on the CPU. Only a fifth of the run is on the card, so the card cannot
gain more than that. The CUDA track moved the metric and (opt-in) the density to the card (D: 12.6 -> 11.3 -> 10.9 s on an A4500);
SYCL has no `residentState()` yet.

### 1.10 Things reported as tried and dropped that I did not re-open

Broyden history over geometries, G_vv of an earlier geometry, orbital extrapolation, two-stage tridiagonalisation, F and S by
blocks below 8000 functions, start of the edge search from old vectors, carried orbitals for open shells (all D,
`docs/SQM_SYCL.md`). The profiles of 2.3 give no reason to doubt them.

---

## 2. Where the time goes now (M)

### 2.1 Native QM, def2-SVP, one card, single point with gradient

| Run | wall | SCF loop | of it V_xc | of it J or J/K | 2e gradient | XC gradient | rest |
|---|---:|---:|---:|---:|---:|---:|---:|
| caffeine hf (CPU 11.4 s) | 2.45 s | 1.06 | - | 1.07 (20 builds) | 0.75 | - | 0.6 |
| caffeine pbe (CPU 16.9 s) | 3.09 | 1.54 | 1.28 | 0.22 (J engine) | 0.74 | 0.34 | 0.5 |
| caffeine b3lyp (CPU 15.2 s) | 3.83 | 2.19 | 1.18 | 1.07 | 0.75 | 0.34 | 0.5 |
| caffeine pbe, `-qm.ri j` (CPU 5.3 s) | 2.58 | 1.39 | 1.29 | 0.05 | 0.48 (kernel 0.41) | 0.28 | 0.4 |
| caffeine hf, `-qm.ri jk` (CPU 2.6 s) | 1.89 | 0.42 | - | 0.37 | 0.97 (densities 0.27, 3-index 0.69) | - | 0.5 |
| C18H32O16 pbe | 21.6 | 9.85 | 8.43 | 1.78 (21 builds) | 6.98 | 2.02 | 2.8 |
| C18H32O16 pbe, `-qm.ri j` | 19.4 | 9.34 | 8.61 | 0.58 | 4.95 (kernel 3.74, host prep 0.88) | 1.82 | 3.3 |

Findings:

1. **Pure functionals: V_xc is 83-92 % of the SCF loop.** Cause in 1.1.
2. **The two-electron gradient of a pure functional runs the full quartet kernel** (`gpuGradientTwoElectron` with the exchange
   factor 0): 0.74 s (caffeine) and 6.98 s (C18H32O16), the same time as for HF, while one Coulomb build of the J engine
   takes 9.5 ms and 85 ms. The gradient costs 78-82 J builds. A third of the wall time at 636 functions.
3. **The RI-J gradient costs 100-180 RI-J builds**: 3-index derivative kernel 3.74 s on the card against 0.84 s for the
   undifferentiated 3-index integrals on 8 CPU threads, plus 0.88 s host preparation with 2.1 GB of per-task weights.
4. With RI-JK the gradient (0.97 s) is 2.3 times the SCF loop (0.42 s) at caffeine.
5. XC gradient: 0.34 s and 2.0 s, i.e. 6 V_xc builds; `weightGradKernel` alone 0.73 s at 66 atoms (O(points x atoms^2),
   FP64 with divisions).
6. Setup outside the loop at 636 functions: grid 0.46 s (host), J/K tables 0.30 s, gradient tables 0.37 s.

Opt-in switches that exist and were measured here (M, energies and |g| equal to the printed digits):

| Run | default | with switch |
|---|---|---|
| C18H32O16 pbe, `-qm.gpu_xc_incremental 1e-3` | wall 21.5 s, SCF 9.85 s, V_xc 8.42 s | 18.1 s, 6.85 s, 5.03 s |
| caffeine pbe, `-qm.gpu_xc_incremental 1e-3` | 3.30 s, 1.55 s, 1.29 s | 2.87 s, 1.34 s, 1.06 s |
| caffeine pbe, incremental + `-qm.gpu_xc_block_points 8192` | | 2.49 s, 0.97 s, 0.70 s (|g| differs in the 7th digit) |
| `-qm.gpu_xc_ao_cache 0.9` on top | | no change at these sizes |

### 2.2 Periodic HF: see 1.3.

### 2.3 gfn1/gfn2, MD step on one card (per geometry, synchronised profile, geometries 4 to 14)

Unsynchronised step: gfn2 236 ms (1410 atoms), 839 ms (2910); gfn1 227 and 1080 ms.

| Part | gfn2 1410 | gfn2 2910 | gfn1 2910 |
|---|---:|---:|---:|
| F C, diag(G), G_ov of the FP32 rotation steps (6-7 per geometry) | 10 % | 16 % | 19 % |
| orbitals of the previous geometry (orthonormalise + rotate) | 9 % | 9 % | 12 % |
| multipole integrals | 9.5 % | 3.4 % | - |
| densities (FP32, change, split) | 12 % | 14 % | 11 % |
| FP64 step of the occupied orbitals (S C_o, C_o^T S C_o, F C, rotation, orthonormalisation) | 12 % | 14 % | 15 % |
| HOMO/LUMO + gap test | 7 % | 5 % | 5 % |
| rotation of the FP32 steps | 3 % | 5 % | 7 % |
| W, H0/Pulay gradient | 9 % | 6 % | 5 % |
| everything else, each below 3 % | 28 % | 28 % | 26 % |

The profile is flat. The largest item already runs at the FP32 rate of the card in three bf16 parts. What remains is the number
of SCF steps per geometry (6-8) and the second card.

---

## 3. Remaining levers, ranked

Gain = expected change of the total wall time of the named run. "Risk" = risk to accuracy.

| # | Lever | Method, size | Expected gain | Evidence | Effort | Risk |
|---|---|---|---|---|---|---|
| Q1 | `densityXCKernel` (and `densitySpin*`, `densityPair`, `gradRow`) as (point, function chunk) work items or several groups per launch | all KS-DFT on the card, every size; largest for pure functionals | kernel 4.3x (P); V_xc -21 % alone, -35 % together with Q2a; pbe SCF loop -18 to -30 % | P (mock with real sizes) + M (launch profile) | small to medium: one kernel pair, same arithmetic | none beyond summation order (FP64 sums) |
| Q2a | `-qm.gpu_xc_incremental 1e-3` as default on Intel | closed shell LDA/GGA/hybrid with AO screening | SCF loop -30 % at 636 functions, -13 % at 246 (M); D: -26 to -38 % at 1080 | M + D | none (decision of the operator; doc lists what is untested) | bounded by the switch, energies equal to 1e-8 Eh in 2 + 5 cases |
| Q2b | group size by molecule size: larger V_xc groups while every group still fits the AO cache and the screening share stays | small molecules (below about 300 functions) | V_xc -25 %, SCF loop -21 % at caffeine (M); harmful at 636 functions (M) | M | small (rule instead of the constant `kScreenGroupPoints`) | none (rounding, screening error as documented) |
| Q3 | Coulomb gradient through the J engine (density folded into the Hermite basis once, derivative on the Hermite side), exact and RI-J | pure functionals, `-opt`, `-md`; grows with size | 2e gradient 0.74 -> about 0.05 s and 7.0 -> about 0.4 s (E: 4-5 J builds); wall -20 % (caffeine), -30 % (636 functions) | E from M (J build time against gradient time) | medium to large: new derivative kernels beside `qm_gpu_direct_j.cu` | none if done in FP64 like the J build; FD gate needed |
| Q4 | FP64 products from integer slices (`gemm_bias`, 7-bit digits) in the SYCL BLAS layer: V_xc final builds, RI-JK exchange, RI-MP2, MP2 gradient intermediates, SCF-loop products | products with FP64 gemm above about 400 per dimension, dimensions padded | 2.5-4.9x on the product itself without split/recombine (M); net 1.5-3x on FP64-gemm-bound parts (E) | M for the product rate, E for the rest | medium: port of `qm_gpu_emulation.cuh` / `ozSplit*` to `syclrt_mkl.cpp`, one unsigned operand | exact to the chosen bits (44 bits: 1e-11 Eh on CUDA, D); not bitwise |
| Q5 | Periodic: (a) device J/K without the screened-exchange switch or default `pbc_k_screen` on the card; (b) `gpu_pbc_real_share` from measured rates, about 0.2 on this card; (c) derivative kernel in the shape of `qm_gpu_grad_md_sycl.cu` | periodic HF/hybrids | (a) SCF loop 4.2x, run -4 % (M); (b) gradient 7.6 -> about 4.3 s, run -25 % (E from M); (c) unknown | M for (a) and the two rates, E for (b) | (a), (b) small; (c) large | (a) approximation of the switch (doc), (b) none |
| Q6 | RI-J / RI-JK gradient: 3-index derivative kernel with the measures of the J/K kernels (lanes, Boys without division, FP32 for small terms), weights on the card | `-qm.ri j|jk` with gradient | RI-J gradient 4.9 -> 1-2 s at 636 functions (E: should be a small multiple of the 0.84 s host integral build); for RI-J better Q3 | M (times), E (gain) | medium | none in FP64 |
| Q7 | `weightGradKernel`: neighbour cut (Stratmann cells are exactly 0/1 beyond a radius), divisions by Newton steps | DFT gradients, grows with atoms^2 | XC gradient -30 % at 66 atoms (0.73 of 2.0 s), more for larger molecules (D: 13 s at 1410 atoms) | M (time), E (gain) | medium | cut is exact for Stratmann, not for Becke |
| S1 | gfn1/gfn2: HOMO/LUMO and gap test without per-pass synchronisation (CholQR on the card or a host solve of the small Krylov matrix only at the end), gap test reused by the FP64 step | 250 functions to about 3000 atoms | step -15 to -25 % at 300 atoms, -7 % at 1410, -5 % at 2910 (E from M shares; half of the share assumed removable) | M (share), E (gain) | small to medium | none (same values) |
| S2 | CPU below a size threshold with `-gpu sycl` (opt-in or `auto`): gfn1/gfn2 below about 300 atoms for MD/opt, any single point below about 650 atoms | small systems | MD step 4x at 24 atoms, 1.4x at 173-231; single points 3-10x up to 650 atoms (M) | M | small | none |
| S3 | gfn1/gfn2 start: warm-up of the oneMKL routines also below 300 functions, or host BLAS for n below about 64 | single points, first geometry | about 0.1-0.2 s per process (M: 0.33 s against 0.12 s for HF on the same plugin) | M (difference), E (what is removable) | small | none |
| S4 | `-large_system_mode local` on SYCL: `residentState()` (metric, then density on the card), packing of F on the card, device integrals and gradient | above about 5000 atoms | metric + density: -10 to -14 % (D, CUDA); host part is 80 % of the run (M) | D + M | medium (port exists on CUDA) | as on CUDA: metric <= 4e-7 Eh, density up to 2e-6 Eh (D) |
| S5 | second card for F C and the density of the rotation steps | above 6000 functions | -7 % at 7320 atoms (D); F C share 16-19 % at 2910 atoms (M), exchange pays from n about 6000 (D) | D | exists (opt-in) | none |
| S6 | fewer SCF steps per geometry: `-scf_extrapolation local` as default for MD on the card | MD | -5 to -8 % (D) | D | none | D: gradient deviations as with aspc |
| S7 | FP64 divisions and sqrt by FP32 estimate + Newton in remaining FP64 kernels (`aoKernel` is exp-bound: 1.1 ms per launch) | FP64 kernels with divisions | 2.1x per division, 1.6x per sqrt (P); run gain unknown | P | small per kernel | last-bit changes; needs the CPU comparison tests |

Not levers on this card (M): launch latency, environment switches of the runtime, FP32 AO storage alone, 256 registers for
kernels that do not spill, the persistent SYCL cache.

---

## 4. Implementation plans for the top levers

### Q1. V_xc point kernels that fill the card

Files: `src/core/energy_calculators/qm_methods/cuda/qm_gpu_xc.cu` (`densityXCKernel` line 183, `densityXCMetaKernel` 287,
`densityPairKernel` 726, `densitySpinKernel` 897, `gradRowKernel` 379; launch sites in `groupDensity` near line 2040),
`scripts/cuda2sycl.py` only if a kernel gets an own SYCL version.

1. Split `densityXCKernel` into (a) `densityPartKernel`: grid `(chunks, points)`, one work item sums `phi X` and the three
   derivative planes over one chunk of 32 or 64 functions into a scratch array `[chunk][point][4]` (for a meta-GGA 5 values);
   (b) the existing kernel without its loop, reading the chunk sums in fixed chunk order. Scratch: 4 x 8 x B x nchunk bytes
   (0.9 MB for 2048 points and 448 functions).
2. Keep the old kernel behind `USE_SYCL` off, or select by an environment switch for one release (`CURCUMA_QM_GPU_XC_2D=0`),
   so that CUDA keeps its bits.
3. The sum order changes (chunk sums first): FP64, rounding level. Tests: `qm_gpu_dft_*`, `qm_gpu_xc_incremental_sycl`,
   FD gate on one molecule. Measure with `CURCUMA_QM_GPU_XC_PROFILE=1` (stage "density+XC": 106 ms per build at 636 functions now;
   target about 25 ms).
4. Second step, only if the profile still shows it: FP32 copy of plane 0 of the AO cache for the FP32 phase (removes
   2 of 3 casts per product: 30 -> 21 ms per product per build in the mock), and the products of consecutive groups without
   `wait()` in between (16 -> 14 ms).

### Q2. Defaults for V_xc on Intel

File: `src/core/energy_calculators/qm_methods/qm_scf.cpp` (where `gpu_xc_fp32` and `gpu_xc_ao_cache` get their SYCL defaults,
near lines 1521 and 1834), `qm_gpu_xc.cu` line 1930 (`kScreenGroupPoints`).

- `gpu_xc_incremental`: the PARAM default stays 0; an `auto` value (e.g. -1 = 1e-3 on SYCL with closed shell, LDA/GGA,
  AO screening) follows the pattern of `gpu_xc_ao_cache`. Operator decision; the open points of `docs/QM_SYCL.md` (LDA, charged,
  metallic, `-md`) remain.
- Group size: `target = 8192` when the whole AO cache fits (`points x kept functions x planes x 8` below the cache budget) and
  the molecule has fewer than about 300 functions; else 2048. Needs two more molecule sizes between 246 and 636 functions to set
  the limit (not measured).

### Q3. Coulomb gradient through the J engine

Files: `cuda/qm_gpu_direct_j.cu`, `cuda/qm_gpu_direct_j.cuh` (J engine), `qm_engine.cpp` line 1373 (`gpuGradientTwoElectron`
call with `kx`), `qm_ri.cpp` (`riGradientTwoElectron`), new `cuda/qm_gpu_grad_j.cu`.

1. Formula: E_J = 1/2 sum (ab|cd) P_ab P_cd. With the Hermite densities D_p of every primitive pair (the J engine builds them
   once per build), dE_J/dR_A = sum_p dD_p/dR_A V_p where V_p is the Hermite potential the J kernel already accumulates
   (order raised by one), plus the Hermite-centre term. No shell quartet is formed.
2. Stage 1: bra-side derivative only, ket via translational invariance per pair; reuse `jKernel`/`jLoopKernel` with
   `LP + 1` and a per-pair accumulation of the three components (the compile-time kernels exist up to La + Lb + Lc + Ld <= 8;
   the derivative needs the tables for one order more).
3. Route: `kx == 0` and no range separation -> J gradient; hybrids keep the quartet kernel for K and could take J from here
   (the K-only quartet contraction is then cheaper, not estimated).
4. RI-J: the same kernel with the fitted density as the ket distribution replaces the 3-index derivative kernel and its 2 GB of
   host weights.
5. Gates: `-dump_gradient` against central differences of the fully assembled energy (mandatory rule), device against CPU at
   1e-9 Eh/Bohr as the existing `qm_gpu_grad*` tests, f and g shells.

### Q4. FP64 products from integer slices

Files: `src/core/energy_calculators/sycl/syclrt_mkl.cpp` / `syclrt_mkl.h` (the cuBLAS layer), source of the method:
`cuda/qm_gpu_emulation.cuh` and `ozSplitRows`/`ozSplitCols`/`ozCombine` in `cuda/qm_gpu_xc.cu` (lines 1095-1175).

1. Standalone first (as `il/mb6.cpp`): full emulated product with row/column scaling, d digits of 7 bits, one operand
   shifted to unsigned (the correction is a rank-1 term from the row sums), recombination in FP64; measure time and error
   against FP64 gemm for 2048 x 448 x 448, 1080^3, 3000^3 with dimensions padded to 32. Decide on d(d+1)/2 against d^2 products.
   Go on only if the whole product is at least 2x faster.
2. Then one entry `syclrtDgemmEmulated(...)` and its use behind the existing switches (`-qm.gpu_xc_emulation`,
   `-qm.gpu_ri_emulation`, `-qm.gpu_pbc_emulation`), which are CUDA-only today.
3. Limits to respect: int32 accumulation (k x 127 x 255 below 2^31: k <= 66000), the slow path for odd dimensions
   (measured 4 Tops/s at 215), rate falling at 6222 x 3900 x 6222 (89 Tops/s).

### Q5. Periodic

Files: `qm_periodic.cpp` (fallback message "the device path needs -qm.pbc_k_screen > 0", share `m_gpu_pbc_real_share`),
`qm_engine.h` line 474, `cuda/qm_gpu_pbc.cu`.

- (b) first: measure the two rates in the first gradient of a run (the code already splits by home shells) and set the share
  from them; or a backend default of 0.2 for SYCL. One-line change plus a doc line; test `qm_periodic_gpu_*`.
- (a): the device J/K path exists behind `pbc_k_screen`; either give the unscreened contraction a device form or document that
  `-gpu sycl` without the switch leaves the SCF on the CPU (today it is only visible as a counted fallback).
- Then profile the setup (4.6 s of 13 s) before touching the derivative kernel.

### S1. Edge eigenvalues with fewer round trips

File: `cuda/xtb_gpu_context.cu`, `edgeEigenvalue` (line 7209), callers at 7456 and 9231.

1. Count: per call `blocks` x 2 passes x (3 gemm + potrf + info download + synchronise + trsm), two calls per test,
   two tests per geometry.
2. Replace the two-pass Gram-Schmidt + Cholesky with one device kernel per block (CholQR on k = 32 columns with the info
   kept on the card and read once at the end), or build the whole Krylov basis without orthogonalisation checks and solve the
   generalised K x K problem on the host (K <= 288).
3. Let the FP64 step reuse the HOMO/LUMO of the gap test of the same geometry when no FP32 step rotated in between.
4. Gate: the printed HOMO/LUMO against full solves (1 meV, as in the doc), `xtb_sycl_series_*`, `xtb_sycl_molecules`.

### S2. Size threshold

File: `src/core/energy_calculators/method_factory.cpp` (where `-gpu` selects the plugin) or `xtb_gpu_method.cpp`. A
parameter such as `-gpu_min_atoms` (default 0 = as now) that routes a smaller system to the CPU with one info line; no default
change. Thresholds from 1.8; they depend on the host CPU and on the gap.

---

## 5. What I did not check

- Basis sets with f functions (two-f classes, the unexplained slowdown of the two-f gradient classes), def2-TZVP in general.
- HF and hybrid J/K kernels (53 ms per build at caffeine, 10 FP32 builds): no class profile taken; K is the part with no
  cheap replacement. MP2, RI-MP2 beyond the one line above, double hybrids, ECP, open shell, meta-GGA V_xc.
- The RI-JK variants (`-qm.ri_mixed_precision true`, `-qm.gpu_ri_fit on`) and any RI-JK number at 636 functions: the run was
  killed three times by the 14 GB memory limit of the shared-machine rule (defect 9); only the iteration time before the kill is
  known (590 ms per SCF iteration on the card, RI setup 4.0 s of which the host solve 2.5 s).
- Periodic cells above 36 atoms, periodic DFT, the periodic setup.
- gfn1 small systems, periodic gfn1/gfn2, solvation, open shell, 7320 atoms and above for the exact path, two cards for anything.
- GFN-FF (side note only): not touched.
- No lever of section 3 was implemented in curcuma. Q1 is a mock of the loop, Q4 a product rate; the emulation, the J gradient
  and S1 are estimates.
- The integer product was verified on 200 entries per size, not exhaustively; its behaviour for dimensions that are not
  multiples of 16/32 was seen at one shape only.
- Run-to-run scatter: most numbers are single runs. The MD step of the 309-atom peptide on the card was 17 ms in one series
  (13 minus 3 steps) and 35 ms in two others (25 minus 5 steps); the cause (later geometries with more full solves, or load) is open.
- CPU reference numbers were taken while other sessions used the machine; they are upper bounds.

---

## 6. Defects and surprises noticed on the way

1. **`SYCLRT_PROFILE` measures nothing for launches on the default stream** (`sycl/syclrt.h`, `launch`): `t1` is taken after
   `finish(stream)`, which has already waited. Every site reports about 0.1 us. Fix: take the time before the submit
   (done in my private copy `il/pb/src/syclrt.h`).
2. **Periodic HF with `-gpu sycl` runs its SCF on the CPU by default** (counted fallback `qm_pbc_jk`) and its gradient is slower
   with the card than without at the default `gpu_pbc_real_share` 0.4 (7.6 against 5.5 s).
3. **Two-electron gradient of pure functionals forms every quartet** although the exchange factor is 0 (CPU path
   `gradientTwoElectronScaled` not looked at; on the card 6.98 s against 85 ms per J build).
4. **gfn2 on the CPU: the 309-atom peptide (gap 1.36 eV = 0.0501 Eh) takes 166 ms per MD step, polystyrene with 325 atoms 32 ms.**
   Verbosity 3: "eigensolve branch calls: lapack 2, native 0, fp32 12" and no rotation step for the peptide, "fp32 5" and 6
   rotation iterations for polystyrene. A gap at the gate of 0.05 Eh loses the whole fast path. Not an Intel matter.
5. Device memory "in use" is 850-1560 MiB for a water molecule and 1.4 GB for caffeine with gfn2 on the card
   (`CURCUMA_GPU_PROFILE`, column mem). Not traced; relevant when several small jobs share a card.
6. A kernel with `reqd_sub_group_size(8)` crashes the process (segmentation fault) on this card instead of raising an error;
   BMG has only 16 and 32 (W).
7. `docs/SQM_SYCL.md`, Start-up: oneMKL kernels are in fact cached on disk by the driver (`~/.cache/neo_compiler_cache`);
   switching that cache off costs 0.18 s per process.
8. The endpoint link of both cards reads "2.5 GT/s, width 1" in sysfs while 64 MB copies run at 28.5 GB/s: the sysfs value of the
   card's own endpoint is not the bus link and must not be used as a diagnostic.
9. **HF with `-qm.ri jk -gradient -gpu sycl` on C18H32O16/def2-SVP (636 functions) needs more than 14 GB of host memory**: the
   kernel killed the process at 14.6 GB resident in SCF iteration 11 (three runs, journal "Memory cgroup out of memory"). The
   packed tensor B alone should be about 5 GB (E: 3100 auxiliary functions x 202000 pairs x 8 bytes); where the rest goes was
   not traced. The exact-integral run of the same molecule stays far below the limit.
