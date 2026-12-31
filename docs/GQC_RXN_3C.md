# GQC-Rxn-3c (native, stages 1 and 2)

`-method gqc-rxn-3c`: the density functional GQC-Rxn-3c v1.3 of the repository
[jinzhezenggroup/gqc-rxn-3c](https://github.com/jinzhezenggroup/gqc-rxn-3c) (MIT licence), implemented natively.

> AI-generated (🤖), machine-tested (⚙️). **Human production testing is pending.** Not ✅ TESTED.

## What it is

Sum of three parts, as in the reference implementation:

1. Range-separated hybrid meta-GGA of the omega-B97M-V type without VV10: omega = 3/10 Bohr^-1, exact exchange 1/10 at short
   and 1 at long range; exchange with Gill-type erf attenuation, Stoll split of PW92 (modified, libxc constants) correlation,
   16 rational polynomial coefficients (`gqcRxn3cFunctional()`, kernels `GQC_X`/`GQC_C` in `qm_xc_kernels.h`).
2. DFT-D4, own parameters (s6 1, s8 217/771, a1 9/20, a2 9/2, s9 1; row in `d4DftParameters()`), EEQ(2019) charges.
3. 1-SRB: pairwise short-range basis correction (`gqc_srb.{h,cpp}`), radii of Pyykko and Atsumi.

Basis: `ma-def2-SVP-pol` (built in, default of the method; name case-sensitive): def2-SV(P) with def2-SVP on H, plus one
diffuse s and one diffuse p primitive (exponent/3) on Z >= 2, def2-ECP for Rb-Rn. The recipe is the minimal augmentation of
Zheng, Xu, Truhlar; it reproduces the primitive exponents of PySCF's `ma-def2-svp` (differences: rounding at the 7th decimal).
The set is derived in `scripts/qm_basis_export_tables.py` (`ma_def2_svp_pol`).

## How the range separation is done

E_x^HF = a_SR K[1/r] + a_LR K[erf(omega r)/r]. All Fock and energy code multiplies K by `exact_exchange` (a_SR), so
`buildJKExact` returns K' = K + (a_LR/a_SR) K_erf (linear in P: incremental direct builds stay valid). The erf integrals use
the McMurchie-Davidson kernels with rho -> rho omega^2/(omega^2 + rho) in the Boys argument and the R recursion and the
prefactor times sqrt(omega^2/(omega^2 + rho)) (`mdQuartet`, `mdQuartetT`, `quartetGradientMD`). The gradient adds
`gradientTwoElectronErfExchange` (K part only, weighted by `exact_exchange_lr`).

## What was tested

Reference: PySCF 2.15.1 with the plugin of the repository, density fitting replaced by exact integrals, unpruned grid
(99,590) = `-qm.grid sg3`, `small_rho_cutoff` 0 (script `scripts/qm_gqc_pyscf_reference.py`, values in
`test_cases/qm_gqc/reference.json`). `ctest -L qm_gqc`:

| System | Probes | Energy vs reference | Gradient vs reference |
|---|---|---|---|
| H2O | basics | 4e-10 Eh (5e-9 first run, 8 printed digits) | 6.5e-9 Eh/Bohr |
| CH3Cl | Cl, 3rd row | 2.6e-9 Eh | 2e-9 Eh/Bohr |
| NH4+ | charge +1 | 6e-10 Eh | < 1e-9 Eh/Bohr |
| HI | def2-ECP on I | 4e-10 Eh | 1e-8 Eh/Bohr |

Finite-difference gate on the fully assembled surface (H2O, `-dump_gradient` vs central differences of `-sp` energies, two
step sizes, Richardson): O z and H y agree to better than 1e-7 Eh/Bohr (test `qm_gqc_fd`).
Refused with an error (test `qm_gqc_refuse`): `-qm.exchange_method cosx`, `-qm.gpu_scf true`, `-qm.gpu_jk true`, periodic cell.

## GPU (stage 4, closed shell only, XC on the device)

`-gpu cuda` runs V_xc and the XC gradient (closed shell) on the device through the shared kernel header `qm_xc_kernels.h` (`GQC_X`, `GQC_C` are in the device switch); J/K, the SCF loop, RI, the 2e gradient and ECP stay on the host because the erf exchange has no device kernel (`QMEngine::rangeSeparated()` turns the other device paths off, `gpuDeviceRequested()` keeps the XC one). UKS keeps its XC on the host (no spin meta kernels on the device). Energies and gradients equal the host ones in the tests (`qm_gqc_gpu_*`, RTX 5090, six molecules; ED10 of MOR41, 28 atoms: -620.63107941 Eh both). Measured on one RTX 5090 (FP64 throughput 1/64 of FP32): V_xc build 1.83 s on the device against 2.45 s on 24 host cores (TPSS on the device: the same 1.84 s, B3LYP 0.53 s), total 51 s against 66 s. The XC part therefore stays the main cost; a card with full FP64 rate (H200) was not tried. With `-qm.ri jk` the RI contractions run on the device too, for the main fit and for the erf fit (`QMEngine::gpuRIBuildErf`, `QMGpuRI::exchange` on the erf tensor B; test `qm_gqc_gpu_energy_ri_*`, `-gpu_strict true`); ED10: 137 ms per J/K build with both fits, 3.4 s of 51 s in total, so the device XC product stages remain the bottleneck (profile on the 5090, 30 V_xc builds: X = phi P 19.9 s, W = phi^T Y 31.6 s, point kernel 2.4 s; B3LYP 3.0 / 4.5 / 0.8 s). The gradient still uses the host RI. Intel: the same 18 `qm_gqc_gpu` tests are registered for `USE_SYCL` builds (`CURCUMA_TEST_GPU=sycl`, `-gpu_strict true`) and pass on one Arc Pro B70 (merged tree of Dec 31, 2026; no timings measured). Not done: erf exchange for the exact (non-RI) direct J/K on the device (the direct kernels belong to the Intel/CUDA work on `devel/methods`), UKS on the device, ROCm/Vulkan not tested.

## Open shell (UKS, stage 3)

`-spin N` runs UKS: spin-resolved point kernel `evaluatePointSpinMeta` (`qm_xc_spin.cpp`) after `evaluate_b97m_rsh_xc_vxc` of the reference repository (variables rho_a, rho_b, sigma_aa, sigma_bb, tau_a, tau_b; exchange and same-spin correlation per spin channel, opposite-spin part from PW92 with zeta and the mean of the reduced variables). Meta V_xc and gradient (tau term, second AO derivatives) extend `buildVxcSpin`/`buildXCGradientSpin`; the erf exchange is added per spin (`buildJKSpin`; gradient with P = 2 P_s). Against PySCF with the plugin (same grid, exact integrals): planar CH3 doublet and O2 triplet, energies and forces (`qm_gqc_energy_ch3`, `_o2`, `qm_gqc_gradient_*`); FD gate for CH3 (`qm_gqc_fd_uks`). CPU only. OH (degenerate Pi state) is not used as a test: its SCF lands in different symmetry-broken states at neighbouring geometries. Not tested: other multiplicities, charged radicals, GPU (refused).

## Density fitting (stage 2)

`-qm.ri jk` fits J and K with `def2-universal-JKFIT` as the reference plugin does (PySCF DF). The long-range exchange is fitted
separately: 3-index integrals (P|mn) and metric (P|Q) both of erf(omega r)/r (`RIOptions::omega`, `QMEngine::ensureRIErf`,
`pairBlock`; plain stored setup, reference 3-index kernel), as PySCF's range-separated DF does. Energies with `-qm.ri jk` against the
plugin's own DF (same grid, `energy_df` in `reference.json`): H2O, CH3Cl, NH4+, HI within 3e-8 Eh (limit = the 8 printed decimals);
so the DF numbers of the plugin are reproduced, not the paper's (not compared). `-qm.ri j` (fitted J, exact K incl. erf) also works.
The gradient with `-qm.ri jk` (stage 3) differentiates the erf-fitted energy: `derivBlock` and the metric derivative carry the erf operator (`Pair::omega`, rho -> rho w^2/(w^2+rho), prefactor sqrt(w^2/(w^2+rho))); `QMEngine::riGradientErf` forms D_erf(P, a_LR) - D_erf(P, 0). FD gate with `-qm.ri jk`: H2O (6e-11 Eh/Bohr) and CH3 UKS (`qm_gqc_fd_ri`, `qm_gqc_fd_ri_uks`); not compared with PySCF DF forces. With `-qm.ri j` it is the exact-K one.

## Comparison with published numbers (MOR41, Dec 30, 2026)

The authors' repository ships per-reaction predictions of v1.3 for MOR41 (`manifests/v13/MOR41_v13.json`, MIT licence, plugin with grid level 3 and density fitting). `scripts/gqc_mor41_compare.py` computes the same reaction energies with `-qm.ri jk` (sg3, closed shell, TM complexes with def2-ECP from Rb on) and compares. 22 of the 41 reactions (all with structures of up to 39 atoms: ids 1-6, 10-13, 15, 18-21, 23, 29, 32, 36, 37, 39, 40): curcuma minus published MAE **0.019 kcal/mol**, max 0.052, mean difference +0.008. Against the DLPNO reference both give 1.97 kcal/mol MAE on this subset (the paper's full-set MAE is 1.98). Not computed: the 19 reactions with structures of 46-120 atoms (30-60 min per structure at 6 threads in the native code); full-set MAE, maximum and the open-shell sets (ROST61) are not compared. Published MAEs of other sets (BH9, GMTKN55, CYCLO70, MOBH28) were not reproduced. The data in the repository are the authors' own results, so this checks the implementation against the plugin on 22 more reactions, not the plugin against experiment.

All 41 reactions (Dec 31, 2026, same set-up, 24 threads, whole run in one session): curcuma minus published MAE **0.059 kcal/mol**, max 0.591 (reaction 25: -0.59, 24: -0.38, 9: +0.23), mean difference -0.014; 31 of 41 within 0.05, 38 of 41 within 0.15. Against the DLPNO reference curcuma has 1.985 and the published predictions 1.958 kcal/mol MAE. The causes of the three largest differences are not investigated (grid, density fitting or SCF state not separated); the paper's own numbers were not read.

## CUDA: CPU and card in parallel, what else was tried (Dec 31, 2026)

`-qm.gpu_xc_overlap off|on|auto` (default off; host SCF loop, closed shell, `-qm.ri jk`, one device): `fockFromDensity` (`qm_scf.cpp`) starts V_xc of the density in a second host thread (`xcFor`, device) while the first thread builds the RI J/K of the main fit and the erf fit on the CPU (`m_ri_host_only` makes `gpuRIBuild`/`gpuRIBuildErf` return false for that time). Reason: the card runs V_xc at 95 % load, the device RI J/K only waits behind it in the default stream. `auto` times two builds each way per grid (coarse and fine stage) and keeps the faster. RTX 5090, 24 threads, `-qm.gpu_xc_emulation on`, one run each, final energies equal to 8 decimals (ED10 -620.63107941, ED14 -2557.32059421 Eh): ED14 18.6 s to 15.3 s (`auto` 16.0 s), ED10 11.8 s to 10.4 s; per iteration 311 to 222 ms (coarse grid) and 763 to 600 ms (sg3). Not active for UKS (`qm_uscf.cpp` has its own loop), the device SCF loop, a device index other than 0, or `ri_mixed_precision`. ctest `qm_gqc_gpu_energy_ri_overlap_*` (the open-shell molecules ch3 and o2 do not take the path there). Not tried: more than one device.

K_erf on the device (`-qm.gpu_ri_emulation on` needed): the erf tensor was created without the emulation, so its exchange GEMMs ran in native FP64 (1/64 rate): that was why moving it to the card was slower (280 instead of 222 ms per coarse iteration). With the emulation (`createQmRIv2`, same switch as the main tensor) and only while the card has slack (`auto`: K_erf goes to the device when the last overlapped build did not wait for V_xc, back to the host when it waited more than 30 % of the build) the coarse stage gains about 0.5 s; on the fine grid V_xc is the longer part (about 450 ms against 200 ms of host J/K), so K_erf stays on the host there.

Own int8 products, `-qm.gpu_xc_int8 off|on|auto` (default off; CUDA 13, closed-shell meta-GGA, compute capability >= 8, `auto` = with `-qm.gpu_xc_emulation`): nsys showed 48 % of the device time of ED14 in the cuBLAS splitting kernels (`prolog_mod_dfma`), which run on the FP64 units. `qm_gpu_xc.cu` now splits the operands into 7-bit digits by integer operations on the IEEE bit pattern (row/column exponent of the maximum, sign-magnitude digits, `ozSplitRows`, `ozSplitCols`), multiplies digit groups on the int8 tensor cores (`cublasGemmEx` 8I to 32I, one GEMM per group over the concatenated inner index, B digits stored in reverse order) and recombines in FP64 (`ozCombine`). It replaces the forward products `[phi, d_k phi] P` (and the orbital form) and the four-plane sum `W += phi_k^T Y_k` of the meta-GGA V_xc; the energy-weighted pieces (density, functional, gradient kernels) are unchanged. Digits = ceil(`-qm.gpu_xc_emulation_bits` / 6): 44 bits = 8 digits (default), 36 = 6. Microbenchmark (2048 x 290 x 290, four planes): cuBLAS emulation 1.63 ms, own 0.51 ms at 8 digits with max error 2.2e-15, the same as the cuBLAS emulation (7 digits 5.8e-14, 6 digits 6e-12). Slicing scheme: Ozaki, Ogita, Oishi, Rump, Numer. Algorithms 59, 95-118 (2012), doi:10.1007/s11075-011-9478-1 (bibliographic data checked against Crossref, the paper not read; the code follows the scheme as known and was checked numerically). ED14, RTX 5090, 24 threads, two runs each, final energy -2557.32059421 Eh in all: native FP64 41.7 s, `-qm.gpu_xc_emulation on` 18.7 s, plus `-qm.gpu_xc_overlap auto -qm.gpu_ri_emulation on` 15.0 s, plus `-qm.gpu_xc_int8 on` 13.0 s (8 digits) and 12.1 s (`-qm.gpu_xc_emulation_bits 36`, 6 digits; E_elec differs by 4e-10 Eh). V_xc of the fine grid 7.2 s to 5.0 s. Water gradient int8 against native: 4e-14 Eh/Bohr. ctest `qm_gqc_gpu_energy_ri_int8_*` (all six molecules, including HI and the open-shell ones, which do not take the path). Not covered: GGA/LDA, open shell, the FP32 phase, SYCL/ROCm (compiled out), blocks above about 4000 points (int32 headroom, falls back to cuBLAS for the four-plane sum).

Measured and not worth it: (1) `-qm.gpu_xc_emulation_bits` 44 to 32 with the cuBLAS emulation: 15.5 to 15.1 s (splitting, not the products, was the cost). (2) Several CUDA streams for the independent group GEMMs of the four-plane sum (4 and 8 streams): 17.9 and 16.7 s against 15.3 s, removed; the host launch work and the event synchronisation cost more than the overlap gains. (3) After the int8 change the device is about 80 % busy in the fine stage; the remaining gaps are host work between the builds (70 to 100 ms per iteration: eigensolve, DIIS, density), and in the coarse stage the CPU J/K (about 230 ms against 100 ms V_xc).

## CPU speed (Dec 30, 2026)

Profile of the host run (24 cores, `-qm.ri jk`): the V_xc build is the cost, 2.5 s per iteration for a 28-atom Ru complex (319 basis functions, 1.6 million points) and 4 s for a 51-atom one (403 functions, 3 million points, ED14 of MOR41); the RI-JK setup is 0.6 s. The V_xc build is dense matrix products at close to the peak of the cores, so only fewer expensive iterations help. `-qm.scf_pre_grid` (default `auto` = `sg1` for `gqc-rxn-3c` from 200 basis functions on) converges first on the coarse grid to ||dP|| 3e-2 (`-qm.scf_pre_threshold`) and continues from that density on the real grid. ED14: 144 s to 82 s, energy equal to 8 digits (-2557.32059421 Eh); the hand-over threshold was scanned (1e-1: 90 s, 3e-3: 84 s, 3e-4: 92 s), `-qm.scf_level_shift 0.3` and `-qm.scf_guess sad` gave no gain (n = 1 molecule). Tests `qm_gqc_pre_*` (energy and gradient against PySCF with the option set). `-qm.xc_orbital_products` (auto = on for gqc-rxn-3c): rho, grad rho and tau from the orbital values phi W (W: pivoted-Cholesky factor of P, 53 of 319 columns on ED10) instead of phi P, and the backward step as one product with k = 4 x points; V_xc 2.6 s to 2.3 s per build on ED10, energy unchanged. `-qm.xc_block_points` (auto = 32 for gqc-rxn-3c, 128 otherwise): smaller blocks keep the block matrices in cache, 2.3 s to 1.7 s (scan 16: 1.76, 24: 1.67, 32: 1.70, 48: 1.92, 64: 2.03, 128: 2.31, 256: 2.93, 384: 3.51 s). Together with the pre-SCF ED14 takes 63 s (144 s at the start of the day), the 8-digit energies of six MOR41 structures computed before the changes (`/tmp` regression script, AcCl, Bz, COD, ED01, ED10, PR10) are unchanged. `-qm.xc_ao_cache_mb` (auto = 12 % of the available memory, at most 32 GB, used only when all blocks fit) keeps the AO values between iterations (V_xc 1.55 to 1.44 s per build on ED10, bitwise equal); the tau term of the backward step as two rank updates (SYRK, split by the sign of v_tau; half the flops of a general product): 1.44 to 1.12 s. The scatter of the block matrices into the chunk matrix (15 % of a build) adds only the lower triangle in runs of consecutive functions and forms X + X^T + T on the way: 1.12 to 1.03 and 0.93 s; `-qm.xc_ao_threshold` for gqc-rxn-3c 1e-10 instead of 1e-12 (ED10: energy 2e-11 Eh, gradient 6e-12 Eh/Angstrom, 9 %): 0.87 s per build, 2.6 s at the start. RI exchange of the main fit and the erf fit share one factor of the density (pivoted Cholesky, 3 ms instead of the 62 ms eigensolve), J/K per iteration 307 to 266 ms. ED14 (51 atoms, 403 functions) in total: 144 s at the start of the day, 43 s now (24 cores; V_xc 66 %, RI-JK 25 %). Tried without gain and removed: a coarse-grid SCF with the grid difference frozen at the stage-1 density (the final-grid SCF still needs 8 iterations from a nearly converged density because DIIS restarts), mixed-precision RI (slower on this CPU), level shift, `sad` guess, ADIIS, DIIS subspace 4 and 12, grid blocks above 32 points. The fine stage still needs about 10 iterations because of the tight criterion (orbital gradient 3e-6). Own-kernel check of the V_xc build (Dec 30, 2026, ED14 sg3, 24 threads, one machine, n = 1): thread time per build psi product 30 %, X product 20 %, tau SYRK 26 %, scatter 21 %; a one-thread benchmark of the X + X^T + T block on a P core gives MKL 63 GF/s (about 80 % of the core peak) against 48 GF/s for an own AVX2 8x6 register kernel with K = 160 (0.75x at 228 functions, 1.0x at 160), so the lower in-situ rate (26-31 GF/s per thread) comes from the hybrid cores and shared caches, not from MKL packing; summing blocks with an equal function set (34 % of the blocks) before one scatter, a tiled X + X^T, and an index scatter instead of runs gave no gain (V_xc 22.8 s against 21.5-22.2 s). Nothing of this was kept. Not done: symmetric products (SYRK) for the tau term (at most 19 % of the XC cost, sign of v_tau needs a split), AO screening is already on.

## CUDA: orbital products in the meta-GGA V_xc (Dec 30, 2026)

`qm_gpu_xc.cu` (`prepareOrbitalProducts`, `gatherRowsKernel`, `factorDensityRankHost`): in the host entry `vxc()` of a meta-GGA the density is factored P = W W^T (pivoted Cholesky on the host, r ~ n_occ), and the forward products run as [phi, d_k phi] W (n x r) instead of [phi, d_k phi] P (n x n); `densityXCMetaKernel` is reused with ao = X = the orbital planes. Used when r <= 0.6 n and not in the FP32 phase; `CURCUMA_QM_GPU_XC_ORB=0` switches it off. RTX 5090, ED10, gqc-rxn-3c, `-qm.ri jk`: forward stage 15.7 s to 4.5 s, total 48.9 s to 36.9 s, energy -620.63107941 Eh unchanged, 24 SCF iterations both; tests `qm_gpu_dft_*` tpss/scan/gqc 42/42. The backward product (W = phi^T Y, 25 s) is unchanged.

## CUDA: open-shell meta-GGA V_xc (Dec 30, 2026)

The spin-polarised GQC kernel (`gqcChannel`, `evaluatePointSpinMetaTerms`) moved from `qm_xc_spin.cpp` into `qm_xc_spin_kernels.h` (host and device from one source); `qm_gpu_xc.cu` has `densitySpinMetaKernel` and `vxcSpinMeta` (per block [phi, d_k phi] Pa and Pb, then the four DGEMMs per spin as in the closed shell). UKS V_xc of GQC now runs on the device; the XC gradient of open-shell meta-GGAs stays on the host (`gradientSpin` returns false, `qm_uscf.cpp` keeps its host gate). O2 triplet (`-spin 2`, sg3): -151.91933924 Eh on the device and on the CPU; `ctest -L "qm_gpu_uhf|qm_uks|qm_gqc"` 96/96 (RTX 5090). Not measured: speed on a large radical, no AO screening or orbital products for open shell.

## CUDA: FP64 products by fixed-point emulation (Dec 31, 2026, opt-in)

`-qm.gpu_xc_emulation on|auto` (default `off`; plugin ABI 73) sets the cuBLAS handle of the device V_xc to fixed-point emulation of DGEMM (CUDA 13, integer tensor
cores; consumer cards run FP64 at 1/64 of FP32); `auto` = FP32:FP64 above 4 and compute capability >= 12, as `-qm.gpu_ri_emulation auto`. Fixed 44 mantissa bits (the cuBLAS
dynamic choice needs many slices on AO data and was slower than native FP64: ED10 68 s). RTX 5090, `-qm.ri jk -qm.grid sg3
-threads 24`, one run each: ED10 12.9 s (native device 27.3 s, CPU 22.1 s), ED14 20.6 s (native 43.5 s, CPU 42.0 s). The
final E_elec equals the native device value to 1e-11 Eh at 40 and 44 bits (ED10, ED14); 32 bits differs by 6e-9 Eh, 24 bits by
1.6e-6 Eh. Only the V_xc handle is switched; the RI-JK products, the tau rank update and the host parts are unchanged
(a quarter of the remaining device kernel time of ED14 is the lower-triangle update kernel). `ctest -L "qm_gqc_gpu|qm_gpu_dft|qm_gpu_uhf"`
with the switch (set as an environment variable of the first version): 125 of 126 at 44 bits (the one red test, `qm_gpu_dft_scf_benzene_pbe_jengine`, fails in 3 of about 12 runs with 23 instead of 17 SCF iterations at an equal energy,
natively 0 of 9; both are not bitwise reproducible between runs, 1e-11 Eh in dE, so an SCF path near a threshold can flip; the Intel-Support session saw the same test take 22 instead of 17 iterations once on SYCL without emulation, so the flip is not specific to the emulation; cause open); at 40 bits two double-hybrid gradient tests missed their 1e-11 limit (F_xc build 1.07e-11). Gradient ED10 (`-gradient`, `-qm.ri jk`, `-qm.gpu_ri_emulation auto`): 2.2e-11 Eh/Bohr from the CPU, native card 2.6e-11 (one run); the 18 `qm_gqc_gpu` tests incl. CH3 and O2 pass with it. Not on by default (operator
decision), not compiled with SYCL, not run on other cards or CUDA versions.

With `-qm.gpu_ri_emulation on|auto` (existing switch of the RI-JK products, [QM_RI_GPU_2026-11.md](QM_RI_GPU_2026-11.md)) on top: ED14 19.5 s (`on`)
and 19.2 s (`auto`) against 20.6 s with the V_xc switch alone, ED10 unchanged at 12.4-12.8 s; E_elec equal to the native value
to 1e-11 Eh in all runs. Profile of that ED14 run (nsys, one run): 13.7 s of device kernels in 19 s; the largest block is
the operand splitting of the emulation (27 %), then the integer products (16 %); the remaining AO evaluation and density kernels
are 1.7 s. The FP32 phase of V_xc (`-qm.gpu_xc_fp32 on`) covers 4 of the 22 coarse-stage builds and none of the 12 main builds
(it is skipped on a warm start): 43.5 to 42.2 s native, one run. `-qm.gpu_xc_ao_cache 0.3`: 42.9 s native, one run.

Further small levers on top of `-qm.gpu_xc_emulation on -qm.gpu_ri_emulation auto` (ED14, RTX 5090, `-threads 24`, energy unchanged in every run):
`-qm.gpu_xc_ao_cache 0.6` 19.2 to 18.5 s (3 runs each, spread 0.1 s); `-qm.gpu_xc_block_points` 4096 / 8192: 18.1 / 17.8 s against 18.5 s at the
default 2048 (one run each; 1024: 21.8 s; 16384 and 32768 not faster in the verbosity 3 runs); `-qm.gpu_xc_fp32 on` no change.
Timeline of the device kernels (nsys, one run): the card is 85-95 % busy from second 4 to the end; before that about 4 s of host work
(grid, two RI setups, one-electron integrals) with an idle card, so about a fifth of the 19 s is host setup. `-qm.gpu_ri_fit on` did not
shorten it (first iteration 3.5 against 3.8 s).

Host setup of the erf fit (Dec 31, 2026, CPU and device): the erf-attenuated metric is singular, its Cholesky factorisation fails and the
code takes the eigen branch; `factor/B` was 2.55 s of the 2.8 s setup on ED14 with Eigen's own single-thread solver. The eigen branch
now calls the threaded LAPACK `dsyevd` of the executable (`host_lapack.h`; Eigen's solver stays as the fallback), and the 3-index
tables kernel of the main fit handles `omega` (`block3c`, as the reference kernel's attenuation) in place of the slower reference kernel.
ED14: card 19.2 to 17.3 s, CPU 42.0 to 39.2 s (`-threads 24`, one run each); energies unchanged (ED14 E_elec -4347.7338148861 Eh, ED10 final
-620.63107941 Eh; the six cached MOR41 structures of the regression equal to 8 decimals); `ctest -L "qm_gqc|qm_ri"` 190 of 190. Not
measured: the effect on the gradient of larger systems, the other functionals with an erf fit, a build without LAPACK (Eigen fallback untested).

## What was not tested

- Other grids than sg3 (99,590); molecules beyond these four; elements beyond Cl and I; Z 57-72 (guarded); anions; larger systems and timings.
- Agreement with the **paper's** numbers (only the plugin's DF energies were compared); exact and fitted energies differ by about 2.2e-5 Eh for H2O.
- RI-JK on larger systems, timings and memory of the erf fit (it is a second, unoptimised tensor).
- Geometry optimisation, MD, Hessian with this method.

## Not implemented

CUDA/ROCm/Vulkan, periodic cells, COSX, the exchange part on the
reference kernel `quartetGradient` (only the Hermite-matrix kernel carries the erf operator), the `qm_xc_fxc` second-derivative
jets (no double-hybrid or response use).

## References

Each entry below was checked for existence (title, authors, journal, DOI) against Crossref; the content of the papers was **not**
read, so that the attribution of a formula to a paper is not confirmed by this document.

- GQC-Rxn-3c v1.3: repository above (parameters, form, PySCF plugin). The preprint named in the repository was not found; the
  `arXiv:submit/...` string there is a submission number, not an arXiv identifier. **Reference unchecked.**
- N. Mardirossian, M. Head-Gordon, J. Chem. Phys. 144, 214110 (2016), DOI 10.1063/1.4952647 (omega-B97M-V)
- N. Mardirossian, M. Head-Gordon, J. Chem. Phys. 142, 074111 (2015), DOI 10.1063/1.4907719 (B97M-V)
- P. M. W. Gill, R. D. Adamson, J. A. Pople, Mol. Phys. 88, 1005 (1996), DOI 10.1080/00268979609484488 (Coulomb attenuation)
- J. P. Perdew, Y. Wang, Phys. Rev. B 45, 13244 (1992), DOI 10.1103/PhysRevB.45.13244 (PW92)
- S. Lehtola et al., SoftwareX 7, 1 (2018), DOI 10.1016/j.softx.2017.11.002 (libxc constants)
- J. Zheng, X. Xu, D. G. Truhlar, Theor. Chem. Acc. 128, 295 (2011), DOI 10.1007/s00214-010-0846-z (ma-def2)
- F. Weigend, R. Ahlrichs, Phys. Chem. Chem. Phys. 7, 3297 (2005), DOI 10.1039/B508541A (def2)
- P. Pyykko, M. Atsumi, Chem. Eur. J. 15, 186 (2009), DOI 10.1002/chem.200800987 (radii)
- E. Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019), DOI 10.1063/1.5090222 (D4)
- K. Ozaki, T. Ogita, S. Oishi, S. M. Rump, Numer. Algorithms 59, 95-118 (2012), DOI 10.1007/s11075-011-9478-1 (error-free slicing of matrix products, `-qm.gpu_xc_int8`; paper not read). All entries above are in `src/core/citation_database.cpp` and printed at the end of a run (`qmcite::gqcRxn3c()`, the Ozaki entry only with `-qm.gpu_xc_int8`, def2 Weigend/Ahlrichs since Dec 31, 2026 because ma-def2 is derived from it); not yet in the author's literature repository (`litref.py`).
- The link of the 1-SRB form to the HF-3c SRB (Sure, Grimme 2013) is **not checked**; the formula is taken from the repository.
- Code origin: functional constants, SRB radii table and D4 parameters were copied from the repository (MIT); the ma-def2 data
  derive from the Basis Set Exchange def2 sets (docs/THIRD_PARTY_NOTICES.md).
