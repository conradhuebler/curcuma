# GFN-FF on ROCm: techniques of the SYCL kernels (Dec 24, 2026)

Status: 🤖 AI-generated, ⚙️ machine-tested on one Radeon RX 9060 XT (gfx1200). The ROCm files add no member to a shared class; the plugin ABI went 49 to 50 on this branch for the CPU change (`FFWorkspace::m_num_parts`). Not run on CUDA, not run on
two GPUs, no human production testing. Source of the techniques: [GFNFF_SYCL.md](GFNFF_SYCL.md), section "Candidates for CUDA and
ROCm" (measured there on an Intel Arc Pro B70). Code: `rocm/gfnff_rocm.hip`, `rocm/eeq_solver_hip.hiph`, `rocm/xe_pair_hip.h`.

## Result: time per MD step

Water lattices without a cell (3.1 A spacing, random orientation), `-md`, no thermostat, `-gfnff.cache_topology false`, step
time from two run lengths (40 and 160 steps; 30 and 90 at 41472 atoms), one GPU. Baseline = `feature/sycl-backend` (`0ef70554`)
with the two compile fixes below, built for ROCm. The lattice is not equilibrated (it heats up and expands), so lists are
rebuilt about every seventh step; the list gains grow with the rebuild rate.

| Atoms | baseline | this branch | n |
|---|---|---|---|
| 6591 | 35, 27 ms | 17, 17 ms | 2 |
| 20577 | 173, 172 ms | 108, 107 ms | 2 |
| 20577, `-gfnff.rocm_eeq_no_matrix true` | 207, 207 ms | 97, 97 ms | 2 |
| 41472, `-gfnff.rocm_eeq_no_matrix true` | 727, 746 ms | 316 ms | 2 / 1 |
| 41472, default (stored FP64 matrix) | CPU fallback (GPU memory) | CPU fallback (GPU memory) | 1 |

Kernel time per step at 20577 atoms (rocprofv3, `-gfnff.dev_rocm_single_stream true` so that kernels do not overlap, 41 calls,
`k_*` as listed; the sum of all kernels per step: baseline 220 ms, this branch 126 ms, with no matrix 108 ms):

| Kernel | baseline | this branch | + no matrix |
|---|---|---|---|
| D4 gradient, compact list | 41.0 | 16.0 (`k_dispersion_halfgather_pairs_hip`) | 10.9 |
| Coulomb tiles | 31.4 | 8.5 (`k_coulomb_tiles_pairs_hip`) | 8.4 |
| H bonds | 7.8 | 3.9 (`k_hbonds_c12`) | 3.9 |
| CN pair list (count + write), per step | 15.5 | 1.2 (`k_cn_pairs_spheres`) | 1.2 |
| repulsion list (count + build), per step | 6.4 | 3.2 (`k_rep_rows_*_sph`) | 3.3 |
| FP64 EEQ matrix build | 49.6 | 24.3 | no matrix |
| FP64 EEQ matrix product (`rocblas_hemvn`) | 26.8 | 26.8 | no matrix |
| FP64 product without matrix | no matrix | no matrix | 34.2 (`k_eeq_nm_matvec_tiles<true>`; the FP64 kernel took 96.6 in an earlier profile, another GPU state) |

Of the 94 ms by which the kernel sum falls (220 to 126), 25.3 ms are `k_eeq_build_matrix_hip`, whose code did not change (cause not investigated); the step-time gain of the table is therefore not entirely the ported techniques.

Kernel times move with the state of the GPU: `k_eeq_build_matrix_hip` was 49.6 ms before and 24.3 ms after changes in other
kernels, its own code unchanged (cause not investigated). The wall-clock step times above are the figure to quote.

## Ported

All switches are developer options (`-gfnff.dev_rocm_*`, empty = on, `0` = off). With the four switches `hb_light`, `spheres`, `coul_pairs`, `d4_pairs` off the gradient of 20577 atoms
is bitwise the baseline (`nm_pairs` has no bitwise comparison of its own; it acts only with `rocm_eeq_no_matrix`) (md5 `26218e623b`).

| Technique (SYCL) | ROCm | Switch | Same bits as before |
|---|---|---|---|
| H bonds, cases 1 and 2: every root and exponential once (`k_hbonds_sycl`) | `k_hbonds_c12` (slot mode, no cell); the other cases stay in `k_hbonds` (`skip_fast`) | `dev_rocm_hb_light` | no, rounding (1e-14 Eh/A) |
| Pair lists: spheres around 32 consecutive atoms (`k_spheres_sycl`, `xe_near`) | CN pairs (`k_cn_pairs_spheres`), non-bonded repulsion rows (`k_rep_rows_*_sph`), no cell, 256 atoms and more | `dev_rocm_spheres` | same lists; sums in another order (4e-16 Eh/A; the order is the stated reason, not measured) |
| Coulomb far pairs in FP32 pairs, near pairs queued | `k_coulomb_tiles_pairs_hip`, 128 x 128 tiles, no cell, no cutoff | `dev_rocm_coul_pairs` | no, rounding (2e-13 Eh/A) |
| D4 C6 sums, damping and forces in FP32 pairs | `k_dispersion_halfgather_pairs_hip` (+ `k_d4_pair_prep`), compact list, no cell | `dev_rocm_d4_pairs` | no, rounding (2e-13 Eh/A) |
| FP64 check product of the CG in FP32 pairs | `k_eeq_nm_matvec_tiles<true>` (far entries and their sums in pairs), only with `-gfnff.rocm_eeq_no_matrix true` | `dev_rocm_nm_pairs` | no, charges 1e-11 e |

The pair arithmetic is `rocm/xe_pair_hip.h` (`XePair`, h + l, about 46 bits). FP64 is slower than FP32 on gfx1200 (the rate of 1/32 is the usual figure for consumer GPUs, not measured here). Kernel gains here: Coulomb 3.7x, D4 2.6x, product without matrix 2.8x against the earlier profile (another GPU state; a ratio at equal state was not kept). Not compared with the B70 beyond the table of `GFNFF_SYCL.md`, where the check product gained 2.5x and Coulomb 4.4x over all its steps. Coordinates are taken
relative to an atom of the tile or of the system before the split; `#pragma clang fp contract(off)` keeps the operation order.

## Not ported, and why

- Already on ROCm in another form: row kernels for D4, repulsion and donor-acceptor lists (`k_disp_rows_*`, `k_rep_rows_*`,
  `k_hb_ab_rows`), H-bond forces without atomics (slot gather), repulsion gradient once per atom (`k_repulsion_gather_shfl`),
  one reciprocal for both D4 damping terms, FP32 CG product without a stored matrix (`rocm_eeq_matfree`, default), Coulomb far
  forces on j without atomics (LDS slot per lane).
- Forces on the atoms j in three separate arrays (D4 compact kernel): tried, gradient bitwise equal, kernel time 1694 ms against
  1701 ms over 41 calls. Dropped; the ROCm kernel is limited by FP64 arithmetic, not by atomics.
- Not ported, not measured: the one-addition fixed-point rounding (`xe_fix_half`; the pair kernels convert the two parts with
  `__float2ll_rn` instead), the 50 Bohr queue of the D4 kernel, the repulsion bond-key lookup, spheres for `k_disp_rows_*`,
  `k_hb_detect_rows` and `k_hb_ab_rows`, the local-inverse techniques (FP32 blocks, neighbour spheres), fragment projection in
  one kernel, loads in flight. Each is below 3 % of the step at 20577 atoms except the D4 rows and `k_hb_detect_rows`
  (3.7 ms per step on average over 6 rebuilds).
- FP32 pairs for the stored FP64 EEQ matrix (49.6 ms per build): the matrix is used bitwise by `rocblas_dsymv` and the local
  inverse; changing it changes the default charges.
- `rocm_eeq_no_matrix` stays opt-in. At 20577 atoms, the one size measured with both, it is faster than the stored matrix (97 against 108 ms, n = 2); 6591 atoms were not measured with it. It is the only way to run 41472 atoms in 16 GB, but it changes charges at 1e-11 e.

## Checks

- Compile: the baseline branch did not build for ROCm. Fixed here: `EEQSolverHip(.., bool packed)` (throws when true),
  `setCoulombSplitDevices(.., bool split_dispersion)`, trait `eeq_packed_matrix = false` in `gfnff_hip_method.h`.
- `-sp`, all switches on against the baseline: 20577 atoms dE 2.5e-11 Eh, max |dg| 2.1e-13 Eh/A; 6591 atoms dE 3.1e-12 Eh, max |dg| 9.7e-14 Eh/A. All four off: bitwise equal (20577 atoms gradient md5, and the `m.diag.jsonl` of a 12-step MD).
- 46 structures of `test_cases/structures` (the directory holds more, up to 7320 atoms, not in this selection) (`-sp`, switches on against off): max dE 5.7e-14 Eh, max |dg| 9.2e-15 Eh/A. Only
  `pep20` (309) and `polystyrene20` (325) reach the spheres (256 atoms and more); none reaches the Coulomb kernel (2000 atoms and
  more). Whether they contain H-bond cases 3 and 4 was not counted.
- MD, 12 steps, 20577 atoms, `-md_diagnostics`, largest difference over all frames against the baseline (charges in e,
  gradient norm in Eh/A): all switches on 5.0e-12 and 1.9e-12; `rocm_eeq_no_matrix` with pairs 1.3e-11 and 4.9e-12; without
  pairs 3.4e-12 and 1.6e-12; no matrix with pairs against without 9.7e-12 and 3.7e-12. Epot after 40 steps equal to the 6
  printed decimals in the four profiled variants.
- ctest (RX 9060 XT): 24 selected `gfnff`/ROCm tests, 22 passed and two failed: `gfnff_rocm_charge_groups` needs numpy (not installed here);
  `gfnff_rocm_split_one_device` (passes after the change below) compared the split against the single device bitwise and now runs the single device with
  `-gfnff.dev_rocm_coul_pairs 0 -gfnff.dev_rocm_d4_pairs 0` (the split helpers form the pairs in FP64), then passes. 40 of 40
  `structinv_rocm_*_gfnff` passed; these are molecules of up to about 12 atoms and reach neither the spheres (256 atoms) nor the Coulomb pairs (2000). No GPU fallback in any run of the table.
- The FD gate was not repeated on the new kernels. Their gradients equal those of the former kernels to the numbers above, which
  carry the earlier FD results over only to that accuracy.

## Limits

One GPU, one machine, n = 1 to 2 per figure, water lattices only, 160 steps, not equilibrated. Cell (PBC) paths, the virial and
the multi-GPU split use the former kernels, except that `k_hbonds` (all instances, also with a cell) gained the parameter `skip_fast`; bitwise equality is shown without a cell only. The sphere and pair kernels assume wave32 (gfx12, Known Issue #37). CUDA and SYCL were not compiled or run with these changes (all changes are in the
ROCm files, the test script and the dev-option list). The three kernels with pair arithmetic are the default; their results
differ from the FP64 kernels at the rounding level listed above.
