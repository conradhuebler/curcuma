# GFN-FF with skewed (triclinic) periodic cells

Status: 🤖 AI-generated, ⚙️ machine-tested on constructed water/caffeine cells (single points to MD and isotropic NPT), CPU and CUDA (one RTX 5090, one machine, 24 threads);
ROCm (one RX 9060 XT gfx1200) runs the same tests as CUDA; Dec 23, 2026.
Human production testing pending. Plan and decisions: [GFNFF_TRICLINIC_PLAN_2026-12.md](GFNFF_TRICLINIC_PLAN_2026-12.md); analysis:
[GFNFF_TRICLINIC_ANALYSIS_2026-12.md](GFNFF_TRICLINIC_ANALYSIS_2026-12.md).

## What works (Dec 23, 2026)

| Stage | Content | State |
|---|---|---|
| 0a | lattice vectors are the columns of the cell matrix everywhere; 90 degrees give exact zeros | done |
| 0 | `PBCUtils::CellGeometry` (`src/tools/cell_geometry.{h,cpp}`): reduction, minimum image, widths | done |
| 1 | CPU short-range terms (CN, D4 pair term and tail, repulsion, bonded terms, HB/XB, topology) in skewed cells | done |
| 2 | CPU Ewald Coulomb, periodic EEQ (dense and matrix-free), virial | done (default `coulomb_ewald true` works) |
| 3 | CPU PME (`-gfnff.pme true`) | done |
| 4 | GPU: CUDA hybrid (`-gpu cuda -gfnff.gpu_periodic true`), device Ewald, PME, virial | done for CUDA and ROCm (`-gpu rocm -gfnff.gpu_periodic true`); Vulkan has no GFN-FF |
| 5 | MD (NVE/NVT), pressure, isotropic NPT (Berendsen, C-rescale) | done for CPU, CUDA and ROCm (section "MD and NPT") |

Input: `unitcell a b c alpha beta gamma` on the XYZ comment line (Angstrom, degrees) or a CIF. Atoms, trajectory and restart keep the
input cell; only the engine works in the reduced cell.

revgfnff (merge M6, Dec 23, 2026, [REV_GFNFF_M6_MERGE_DEVEL_TRICLINIC_2026-12-22.md](REV_GFNFF_M6_MERGE_DEVEL_TRICLINIC_2026-12-22.md)):
skewed cells are validated for plain `gfnff` only. `-method revgfnff` and the rev-gfnff extensions on plain gfnff
(`hb_cooperativity`/`hb_anticooperativity`, `hb_coop_term on`, `hb_qassist on`, `ion_q2_k`, `rev_cation_nonbonded`) are
refused at set-up with a skewed cell (`GFNFF::initializeForceField`); boxes behave as before.

## Design

- **Convention**: `r = A s`, the columns of `A` are the lattice vectors; `Ainv` rows are the reciprocal vectors without 2 pi.
- **Orthorhombic cells** (also a rectangular box written skewed, e.g. `(a, b + a, c)`) take the code of Nov 2026 (`CellGeometry::ortho`,
  embedded `OrthoCell`); their results are bitwise those of the previous commit (gate B below).
- **Reduction**: greedy reduction of the direct basis and of the reciprocal basis (A^-T); the candidate with the larger smallest
  perpendicular width `w_min` wins (direct only when within relative 1e-12). Direct-only reduction (the plan) gave a smaller `w_min` than
  the input in 56 of 10^4 random cells. Integer matrix `M` with `A_red = A_user M`, `det M = +-1`; an already reduced basis gives `M = I`.
  Reference for greedy reduction in low dimension: P. Q. Nguyen, D. Stehle, "Low-dimensional lattice basis reduction revisited",
  ACM Trans. Algorithms 5 (2009) 46, doi:10.1145/1597036.1597050 (bibliographic data checked; the statement that greedy reduction is
  Minkowski reduction up to dimension 4 is quoted from memory, not checked against the text).
- **Minimum image**: `s = Ainv d; s -= rint(s); d = A s` (statement order of the device `applyMIC`). Exact for `|d| < w_min/2`, therefore
  every cutoff must be below `w_min/2` (`checkCutoffsAgainstCell`); a lattice vector is never shorter than `w_min`, so at most one image lies
  within such a cutoff. `PBCUtils::minimumImageExact()` searches the images when the rounded vector is longer (D4 list build, whose
  radius exceeds `w_min/2`: the list's skin argument needs the true distance).
- **Cell list**: `SpatialCellList::build(coords, cutoff, CellGeometry)` bins wrapped fractional coordinates, `n_a = floor(w_a / cutoff)`.
- **D4 radius**: the default evaluation radius is capped just below `w_min/2` of the engine cell (homogeneous tail beyond it), so the D4
  pair energy depends on the engine cell's widths; compare cells of different width with a fixed `-gfnff.dispersion_cutoff_bohr`.
- **Ewald sum** (`EwaldSum(CellGeometry, ...)`): k = 2 pi Ainv^T n for all integers n with |n_a| <= k_max |a_a| / (2 pi)
  (n_a = k . a_a / (2 pi)) and |k| <= k_max; phase tables from the fractional coordinates s = Ainv r, so the reciprocal loops,
  the dense matrix and the virial are unchanged; real-space pairs by a linked-cell search over wrapped fractions
  (n_a = floor(w_a m / r_cut) cells); r_cut <= w_min/2; V = |det A|. The virial formulas hold as they are: under
  r -> (1 + eps) r every lattice gives k -> (1 - eps) k for symmetric eps. An orthorhombic CellGeometry builds the former
  OrthoCell sum. The EEQ block preconditioner uses the same minimum image.
- **PME** (`PmeHostOps`, skewed branch): mesh axis a along the reduced lattice vector a_a with K_a = fftSize(ceil(|a_a| / spacing)),
  u_ia = K_a s_ia, k = 2 pi Ainv^T m (non-separable k^2 in the influence function), gradient dE/dr_i = sum_a dE/du_ia K_a Ainv(a, :),
  virial from the Cartesian k of each mesh point. Smooth PME: Essmann et al., J. Chem. Phys. 103, 8577 (1995),
  doi:10.1063/1.470117 (as cited in `pme.h`; that it covers triclinic cells is not checked against the text). The orthorhombic
  statements are kept in separate branches. The PME energy depends on the basis of the mesh: a cell with a reduction tie
  (two equally short choices) gets another mesh after a fresh reduction, so a running cell must keep its M
  (`rescaleCellGeometry`, as `GFNFF::updateCell` does).
- **Developer switches**: `-gfnff.dev_cell_general true` runs a rectangular cell through the skewed code; `-gfnff.dev_cell_reduce false`
  keeps the input basis (the cutoff check then uses its widths). Verbosity 1 prints the engine cell and `M`.
- **Code-generation trap**: a run-time cell-shape branch inside the HB and XB kernels moved the last bits of the orthorhombic gradient
  (gate B, 1e-17 Eh/A); these kernels are templates `calcHydrogenBondsImpl<VIRIAL, SKEW>`, `calcHalogenBondsImpl<VIRIAL, SKEW>`, whose
  `SKEW = false` instantiation is the former statement. Other kernels use `wsMinimumImage()` (branch, gate B bitwise).

## GPU (stage 4, Dec 22, 2026)

- **Wrapper** (`GFNFFGpuMethodImpl`): uploads the reduced engine cell `CellGeometry::A`/`Ainv` (`GFNFF::engineCellBohr()`) when the cell is
  skewed or reduced; an orthorhombic cell with `M = I` keeps the former upload. D4 tail volume `|det A|`. The D4 pair list of a skewed cell
  comes from the host generator (exact minimum image beyond `w_min/2`) when a backend's trait `skew_d4_pairs_on_device` is `false`; on ROCm and, since Dec 23, 2026, on CUDA (`true`, G6 below: bitwise equal to the host list on three cells, one RTX 5090, n = 1) the device builder runs. ROCm measurement: two water boxes in an 80/85/75 deg cell (1536 atoms, `w_min/2` = 22.8 Bohr below the pair-generation radius 32.8 Bohr; 8232 atoms), `-sp`, one RX 9060 XT, n = 1 cell shape: energy equal to the host list on all printed digits, gradient 1 of 4608 / 24696 components differs, by 4.2e-16 Eh/A; wall time of the 8232-atom `-sp` 8.85 s (3 runs) against 12.5 to 13.1 s (3 runs) with the host list. A skewed cell needs `coulomb_ewald
  true` (the S1 minimum-image Coulomb would be wrong beyond `w_min/2`). Without `gpu_periodic` the counted CPU fallback of boxes applies.
- **Local terms**: the device `applyMIC` is already the general rounding of `A`, `Ainv`; the orthorhombic float pre-filters and the
  CN/repulsion cell lists are off for a non-diagonal lattice (`FFWorkspaceGPU::setUnitCell`); the H-bond detection has its own skewed
  cell lists and pre-screen since stage 6 (section "GPU performance").
- **Device Ewald** (`cuda/ewald_gpu.cu`): copies of the cell-dependent kernels with suffix `_skew` (`SkewArgs`: A, Ainv, r_cut^2): pair search
  with an exact FP64 test (since stage 6 behind a fractional cell list and an FP32 pre-screen), `PBCUtils::minimumImageKernel`, fractional phases `s = Ainv r`, PME weights `u = K_a s_a`, PME k = 2 pi Ainv^T m,
  PME gather through Ainv, and `k_ew_kpass_grad_skew`. The orthorhombic kernels are unchanged: normalised SASS of all 715 former functions
  of `libcurcuma_cuda.so` identical to `2e715ac9`, 12 new functions.
- **Defect found by the strong-skew cell**: `k_ew_kpass<true>` shares k_x, k_y over a structure-factor group (same n_x, n_y, consecutive
  n_z), exact only when the third reciprocal vector has no x, y components. Energy and virial (per-k values) were right, the gradient's y
  component was 3.4e-2 Eh/A off; the skew pass takes all three components per k.
- **ROCm** (`rocm/ewald_hip.hip`, stage 4c, run Dec 23, 2026 on one RX 9060 XT): the same copies with the HIP differences of that file
  (GRP shuffles, 32-lane ballot, double2 mesh, `k_pme_energy_blocks_skew`); trait `has_triclinic_cells = true`, no switch. The code compiled
  at the first attempt. One defect, found by the PME run: the ROCm PME mesh is the full complex spectrum and `k_pme_mul` read the influence
  function of a plane z > K_z/2 from the entry (x, y, K_z - z); that is right for an orthorhombic cell (G is even per component) and wrong when
  k = 2 pi Ainv^T m mixes components, where only the joint inversion holds. Before the fix (all four PME cells): charges 1.5e-2 e, energy
  1.6e-3 Eh, gradient 3.8e-3 Eh/A, virial entries up to 1.6e-2 Eh, 47 FAIL; `k_pme_mul_skew` reads (-x, -y, K_z - z), the orthorhombic kernel is
  unchanged. `gfnff_rocm.hip` was not changed (`applyMIC` is the same general rounding of `A`, `Ainv`; the cell-list and float pre-filter
  switches of `setUnitCell` are off for a non-diagonal lattice, the D4 list of a skewed cell is the device list since Dec 23, 2026, see Wrapper).
- No plugin ABI change (no interface or shared class layout change; `engineCellBohr()` is an inline accessor).

ctest `gfnff_gpu_pbc_triclinic` and `gfnff_gpu_pbc_triclinic_pme` (stage 4) (`test_cases/unit/test_gfnff_gpu_pbc_triclinic.cpp`, label `gpu`, 77
without CUDA), RTX 5090. Cells (Bohr): mild 52/54/56, 78/82/68 deg (384 atoms); strong (48,0,0),(76.8,50,0),(0,0,48), reduced by b - 2a (324
atoms); the mild cell given as (a, b, c + a); a charged mild cell with one H3O+ (334 atoms, neutralising background). Ewald alpha 0.32, r_cut
19, tolerance 1e-14; PME spacing 1 Bohr, order 6.

| Test | Ewald | PME | Limit |
|---|---|---|---|
| G1 CUDA vs CPU, max over the four cells: energy | 4.3e-13 Eh | 8.4e-13 Eh | 1e-9 |
| G1 gradient | 1.3e-13 Eh/A | 5.4e-13 Eh/A | 1e-9 |
| G1 each of the 9 virial components (shears included) | 7.1e-13 Eh | 1.5e-11 Eh | 1e-7 |
| G1 charges (dense EEQ, host Ewald matrix) | 0 | 1.6e-12 e | 1e-9 |
| G1 device Ewald/PME used, no GPU fallback counted | yes | yes | |
| G1 mild cell with the matrix-free pcg EEQ (`eeq_ewald_dense_max_atoms 0`): energy, gradient, charges; device operator called | 5.7e-14 Eh, 9.8e-14 Eh/A, 0 e | 3.6e-14 Eh, 3.3e-13 Eh/A, 1.2e-12 e | 1e-9 |
| G1 (a, b, c + a) vs (a, b, c) on the GPU | 3.6e-14 Eh | | 1e-9 |
| G2 skewed cell vs box with two copies on the GPU (174 / 348 atoms) | 8.5e-14 Eh, 1.9e-14 Eh/A, 1.1e-14 e | not run (different meshes) | 1e-9 |
| G3 Richardson FD of the assembled GPU gradient, 300 atoms, 30 coordinates at the faces | 3.3e-9 Eh/A (h 1e-4 A) | 3.5e-9 Eh/A (h 5e-4 A) | 1e-8 |
| G4 GPU virial vs strain FD, xx yy zz xy xz yz (fresh instance per strain) | 1.3e-9 to 9.9e-8 relative | not run (mesh may change) | 1e-6 |
| G5 two GPU instances, two steps: E, gradient, charges, virial | bitwise | bitwise | bitwise |
| G6 D4 pair list on the device vs host generator, three cells with generation radius above `w_min/2` (ROCm and CUDA): between the lists | 0 (bitwise: E, gradient, virial); E 1.0e-12 Eh against the CPU | 0 (bitwise: E, gradient, virial) | 1e-10 Eh, 1e-10 Eh/A, 1e-9 Eh |

- PME FD step: the device PME spreads charges in fixed point (2^40 / max\|q\|); its energy carries noise of about 2e-12 Eh. At h = 1e-4 A the
  GPU FD error was 1.9e-8 Eh/A on the skewed cell and 2.2e-8 on an orthorhombic box through the unchanged kernels (CPU 5e-10 / 5.9e-10);
  3.5e-9 at 5e-4 A, 2.4e-9 at 1e-3 A. A property of the existing GPU PME, not of the skew code; G3 uses h = 5e-4 A under PME.
- Negative controls (made, shown to fail, reverted; mild cell): per-axis Cartesian rounding instead of the general minimum image in the
  skew Ewald pair kernels: energy 3.4e-3 Eh, gradient 5.8e-3 Eh/A, virial up to 8.8e-3 Eh, FAIL (charges stay equal: dense host EEQ);
  off-diagonal terms of the skew PME reciprocal virial dropped: Xi_xy, Xi_xz, Xi_yz FAIL (4.4e-2, 4.4e-4, 3.1e-2 Eh), the rest passes.
  The k_ew_kpass defect above was a third, unplanned one (G1 strong cell, 3.4e-2 Eh/A).
- `--diag` prints the strong-cell diagnosis (device vs host Ewald, FD at the worst atom); `--g3box` the orthorhombic FD control.

ROCm (Dec 23, 2026, one RX 9060 XT gfx1200, same source and cells: `test_gfnff_rocm_pbc_triclinic`, ctest `gfnff_rocm_pbc_triclinic` and
`..._pme`, label `rocm`, 77 without a HIP device; enabled by `-gfnff.dev_rocm_triclinic` before it was run, the switch is removed). Largest value of
the PASS lines of G1/G2 (four cells, one run each): Ewald energy 9.2e-13 Eh, gradient 1.3e-13 Eh/A, virial 3.6e-13 Eh, charges 0; PME energy 1.0e-12 Eh,
gradient 5.4e-13 Eh/A, virial 1.5e-11 Eh, charges 1.6e-12 e (limits as in the table). G3 FD: 3.3e-9 (Ewald), 3.7e-9 Eh/A (PME); G4 virial vs strain FD
relative 1.8e-9 to 4.1e-7 (limit 1e-6); G5 bitwise (two instances). No GPU fallback counted. The negative control is the failed first PME run
(`k_pme_mul` on the skewed mesh, see above); no further control was made on ROCm.

## GPU performance (stage 6, Dec 23, 2026)

Water lattices of equal atom count in a cube and in an 80/85/75 deg cell (box edge 3.4 A per molecule), 300 K MD, dt 0.5 fs, D4 radius
20 Bohr, `hb_update_force_every 1`, one RTX 5090, 24 threads. Profile: CUPTI activity trace (scratch injection library, no Nsight on the
machine), kernel time per step = (120-step run - 20-step run) / 100.

Profile before the change, 8232 atoms, ms per step:

| Kernel or phase | box, direct | skew, direct | box, PME | skew, PME |
|---|---|---|---|---|
| wall time per step | 37.9 | 75.0 | 17.6 | 53.3 |
| sum of GPU kernels and copies | 33.4 | 68.9 | 11.9 | 47.0 |
| H-bond detection (`k_hb_detect_pbc`) | 2.7 | 32.3 | 2.7 | 32.3 |
| H-bond AB pairs (cells / all pairs) | 0.16 | 1.0 | 0.16 | 1.0 |
| Ewald pair search (cells + row sort / FP64 all pairs) | 0.5 | 5.8 | 0.2 | 5.8 |
| Ewald reciprocal and real-space kernels, D4, bonded, FFT | unchanged between box and skew (within 0.1 ms per kernel) | | | |

Cause: a skewed cell switched off the float minimum-image pre-filters (they used the box edges), so every AB pair of the H-bond detection
tested all 5488 HB hydrogens in FP64 (the RTX 5090 runs FP64 at 1/64 of FP32), and the Ewald pair search tested all N^2 pairs in FP64.
Hypotheses not confirmed: PME spreading/gather/mesh (equal within 0.1 ms), host work per step (equal within the phase-timer resolution).

Changes (skewed cells only; box kernels untouched, normalised SASS of all 727 former functions identical):
- H-bond detection: cell lists in wrapped fractional coordinates of the reduced cell (`k_hb_cell_id_skew`, `k_hb_ab_pairs_cells_skew`,
  `k_hb_hnb_cells_skew`), n_a = floor(w_a / edge) >= 3; a pair within the radius r has |s_a(d)| <= r / w_a < 1 / n_a, so the 27 neighbour
  cells hold it. FP32 pre-screen (`HbSkewF`): wrapped fractional floats, d = A (ds - rint(ds)), threshold thr2 + 8 delta sqrt(thr2) + 1e-4
  thr2 with delta = sqrt(3) max_c sum_a |A_ca| 3e-7 (float error bound of d), a component within 1e-6 of ds = 1/2 is never rejected.
  `k_hb_detect_skew` (`hb_detect_body<true, true>`) applies the pre-screen before the FP64 tests and takes the float strength decision
  (1 % band, as for boxes) from the FP64 minimum-image r^2 of the triple.
- Ewald pair search: the same fractional cell list (`k_ew_cell_id_skew`, `k_ew_cells_skew`, edge r_cut + 0.10 Bohr) and FP32 pre-screen
  (`SkewF`, rcf2 = (r_cut + 0.05 + 4 delta)^2) in front of the exact FP64 test, also in the all-pairs kernels (cells with n_a < 3); the rows are
  sorted afterwards, so the pair list equals the former list entry by entry.

Profile after, 8232 atoms: H-bond detection 2.05 ms + hydrogen lists 0.62 ms + AB pairs 0.17 ms; Ewald search 2.0 ms (direct) / 0.85 ms (PME);
GPU sum 34.4 (direct) / 11.5 (PME) ms per step.

MD step time (ms, median of 3, `perf.py` of the session; reference build of `1186ef83` and the new build run back to back):

| Atoms | Case | box | skew before | skew after |
|---|---|---|---|---|
| 1536 | direct Ewald | 5.8 | 7.7 | 5.6 |
| 1536 | PME | 4.2 | 6.0 | 3.9 |
| 8232 | direct Ewald | 39.0 | 74.8 | 40.4 |
| 8232 | PME | 17.4 | 53.1 | 16.2 |
| 17496 | direct Ewald | 104.3 | 243.9 | 108.0 |
| 17496 | PME | 36.7 | 177.5 | 37.0 |

Checks (n = 1 per case, one RTX 5090):
- Skewed results bitwise equal to the former all-pairs path (md5 of the `-dump_gradient` file, of `.md.csv` and `.diag.jsonl`): 16 of 16 cases
  (1536, 8232 atoms 80/85/75 deg, 8232 atoms 70/100/110 deg, 17496 atoms; direct and PME; 40-step NVE and C-rescale NPT at 1536 and 8232).
- CPU vs CUDA on the same cells (unchanged, since bitwise equal): energy 1.9e-12 to 6.6e-11 Eh (|E| up to 1.97e3 Eh), gradient 2.5e-14 to
  1.3e-12 Eh/A.
- Negative controls (made, shown to differ from the reference, reverted): Ewald cell edge 0.6 r_cut: energy 1.2e-4 to 1.6e-3 Eh; Ewald FP32
  threshold (0.9 r_cut)^2: 4e-6 to 1.5e-5 Eh; H-bond cell edge 0.6 sqrt(thr): 4.6e-2 to 7.7e-2 Eh; H-bond FP32 threshold 0.8 thr2: 9e-3 to
  1.9e-2 Eh.
- Box path: gate B CPU 23/23 and CUDA 14/14 md5 identical to `1186ef83`; ctest `-R "pbc|ewald|^gfnff_|pme|cell_geometry|method_catalog|cif|gpu|triclinic"`
  630 of 632 passed in parallel (two native-QM GPU tests that pass alone), `-L structinv -R gfnff` 80 of 80.
- ROCm: the same changes mirrored in `rocm/gfnff_rocm.hip` (copy `k_hb_detect_rows_skew` of the periodic row kernel, fractional
  `k_pcell_count_skew`) and `rocm/ewald_hip.hip` (same `> 27` cells rule as for boxes). Compiled and run on an RX 9060 XT gfx1200 (Dec 23, 2026): build exit 0; ctest `triclinic` (`-E drift`) 10 tests, 6 passed, 4 CUDA tests skipped; CLI md5 before/after (build of `18e6c9c2`, stage-6 mirror absent from the plugin, against `b7c54529`) over 5 water lattices (1536, 8232 and 17496 atoms at 80/85/75 deg, 8232 atoms at 70/74/64 and 60/70/105 deg), `-sp` direct and PME `-dump_gradient`: 10 of 10 identical; `-md` 50 steps with `-md_diagnostics` (`m.diag.jsonl`, 50 lines) on two cells, direct and PME: 4 of 4 identical; a repeat of the old build gives the same md5. MD wall time 28.6 to 18.1 s (direct) and 23.4 to 12.3 s (PME) at 8232 atoms, n = 1. The cell-list counters exist only in the CUDA code, so there is no ROCm ctest of the lists themselves (the CUDA test `gfnff_gpu_pbc_triclinic_cells` is not registered for ROCm); the md5 identity of large cells is the substitute.

Left: Ewald pair search with three cells per axis still tests the whole box in FP32 (about 1.5 ms per step at 8232 atoms, direct sum);
the CPU skew path stays about 10 % slower than a box (general minimum image, not addressed).

### ctest G7: the skewed cell lists (Dec 23, 2026)

The cells of G1-G6 have at most two search cells per axis, so the stage-6 lists ran there only through their all-pairs fallback.
A list is active when n_a = floor(w_a / edge) >= 3 on every axis of the reduced cell (w_a = 1 / |row a of Ainv|): H-bond AB pairs
edge sqrt(hbthr1) 1.001 + 0.05 = 15.88 Bohr (w_min >= 47.6), hydrogen lists sqrt(hbthr2) 1.001 + 0.05 = 21.28 Bohr (w_min >= 63.9),
Ewald pair search r_cut + 0.10 Bohr (r_cut 19: w_min >= 57.3); all three also need `list_fast_rebuild` true (default), the Ewald one
`dev_ewald_cells` not 0. Read-only counters report the route: `FFWorkspaceGPU::hbSearchStats()`, `GfnffEwaldGPU::searchInfo()` (host
side, no kernel change, no plugin ABI change: both classes live only in the plugin and keep their layout, the counters sit in the
pimpl structs).

ctest `gfnff_gpu_pbc_triclinic_cells` and `..._cells_pme` (`test_gfnff_gpu_pbc_triclinic --cells [--pme]`, label `gpu`, 77 without
CUDA; 3.2 s and 2.9 s wall on one RTX 5090). 450 waters and 2 caffeines (1398 atoms) per cell, 14 oxygens exactly on corners, edges
and faces (fractions 0, 1/2, +-1e-12), every atom wrapped into the cell (torn molecules), a fifth then moved by one or two lattice
vectors; Ewald alpha 0.22, r_cut 19 Bohr; `hb_min_pair_energy_eh` at its default 1e-9 (FP32 strength decision of `k_hb_detect_skew`
runs). Cells (Bohr): 70/72/74, 80/85/75 deg (widths 67.5/68.7/72.8); (70,0,0), (112,72,0), (0,0,70), reduced by b - 2a
(65.2/72/70); the first given as (a, b, c + a); the first once more with `hb_min_pair_energy_eh 0`. Search cells per axis in every
case: Ewald 3, AB 4, hydrogen lists 3.

| Check (each of the four cases, Ewald and PME) | Measured | Limit |
|---|---|---|
| route from the counters: Ewald, AB and hydrogen lists by the skewed cell lists; reference by all pairs | yes | must |
| Ewald list entries: cell list = all pairs = host count (FP64, 5^3 images) | 158796 / 159294, difference 0 | 0 (pairs within 1e-9 Bohr of r_cut: none) |
| AB pairs and H-bond triples: cell list = all pairs (`list_fast_rebuild false`: no cells, no FP32 pre-screen) | 5030 / 23539 (mild; 75404 triples with threshold 0), difference 0 | 0 |
| CUDA cell lists vs CUDA all pairs: energy, gradient, charges, virial | bitwise | bitwise |
| CUDA vs CPU, Ewald: energy, gradient, charges, 9 virial components | 6.5e-13 Eh, 1.4e-13 Eh/A, 0 e, 1.7e-12 Eh | 1e-9, 1e-9, 1e-9, 1e-7 |
| CUDA vs CPU, PME | 9.7e-13 Eh, 4.5e-13 Eh/A, 1.2e-12 e, 2.7e-12 Eh | same |

Negative controls (made in `release/`, both new ctests run, reverted; values of the mild cell, every case fails alike; each control
fails both ctests with 21 to 29 FAIL lines, the older ctests could not see any of them):

| Defect | Fails by |
|---|---|
| Ewald cell edge 0.6 r_cut | list 16740 entries short (vs all pairs and host); energy 1.4e-5 Eh, gradient 2.0e-5 Eh/A, charges 2.0e-5 e vs CPU; not bitwise |
| H-bond cell edge 0.6 sqrt(thr) | 592 AB pairs and 3056 triples short; energy 3.1e-4 Eh, gradient 6.3e-5 Eh/A vs CPU; not bitwise |
| Ewald FP32 threshold (0.9 r_cut)^2 | list 42930 entries short of the host count (the all-pairs kernels share the pre-screen, so cells = all pairs stays true); energy 3.2e-8 Eh, charges 3.6e-8 e, virial 9.6e-7 Eh vs CPU |
| H-bond FP32 threshold 0.8 thr2 | 1407 triples short; energy 6.6e-5 Eh, gradient 2.3e-6 Eh/A vs CPU; not bitwise |

Orthorhombic paths unchanged: normalised SASS of all 741 functions of `libcurcuma_cuda.so` identical to `65ab0d71` (worktree build,
options of `release/`); gate B CPU 23/23, CUDA 14/14 md5 identical to `65ab0d71`.

Not covered by G7: an MD run through the lists (rebuild with moving atoms; only the stage-6 CLI md5 runs), more than four search cells
per axis, charged cells, ROCm (G7 needs the CUDA counters; the ROCm binary prints a skip, no ROCm ctest is registered).

## MD and NPT (stage 5, Dec 23, 2026)

- `SimpleMD` accepts skewed GFN-FF cells on the CPU and with `-gpu cuda -gfnff.gpu_periodic true` (the stage-1 refusal is gone).
  Atoms, wrap (whole fragments by their fractional centre of mass, `PBCUtils::wrapFragmentsIntoCell`), trajectory frames
  (`unitcell a b c alpha beta gamma`, 6 decimals) and restart (`cell`, 9 numbers) carry the user cell; only the engine works in
  the reduced cell.
- Barostats: Berendsen and C-rescale scale cell and positions isotropically; the pressure is `P = (2 K + tr Xi)/(3 V)` with the
  trace of the full 3x3 virial (shear components are computed but enter no coupling). Isotropic scaling keeps the shape, so
  `GFNFF::updateCell` applies the stored `M` (`rescaleCellGeometry`) and never re-reduces mid-run.
- PME mesh rule: `K_a = fftSize(ceil(|a_a| / pme_spacing))` along the reduced vectors, re-evaluated at each cell change (as for
  boxes); M, hence the mesh basis, stays. Ewald alpha, r_cut, k_max stay at their set-up values, the k set follows the cell.
- Cutoff limit: every cutoff below `w_min/2` of the reduced cell, checked at every cell change (`checkCutoffsAgainstCell`); the
  abort message reports `w_min`. Pair lists, HB/XB detection and the host-built D4 list are rebuilt after every cell change.
- Refused: anisotropic or shape-changing barostat names (`aniso*`, `semi*`, `parrinello*`, `mttk`, `flexible`), rect walls
  (also `wall_potential pbc`) with a skewed cell. Not changed: GPU code (the wrapper uploads `engineCellBohr()` every call).

ctest `pbc_md_triclinic` (CPU), `gfnff_gpu_md_triclinic` (CUDA, 77 without), `gfnff_rocm_md_triclinic` and `gfnff_rocm_md_triclinic_drift` (ROCm, `test_pbc_md_rocm_triclinic`, same source), `pbc_md_triclinic_drift` and
`gfnff_gpu_md_triclinic_drift` (label `long`), all in `test_cases/unit/test_pbc_md_triclinic.cpp`. Ewald alpha 0.30, r_cut 18 Bohr,
tolerance 1e-14, D4 radius 20 Bohr, `hb_update_force_every 1`, dt 0.5 fs, seed 7.

| Test | System | Measured | Limit |
|---|---|---|---|
| U updated instance vs fresh instance, mu 1.004, (a, b, c + a) input (M != I) | 128 H2O, 52/54/56 Bohr, 78/82/68 deg | Ewald 0 / 0 / 0; PME 7.1e-15 Eh, 1.3e-14 Eh/Bohr, virial 2.0e-14 Eh; M kept | 1e-11, 1e-11, 1e-10 |
| U cell below w_min/2 | same | refused, message names w_min, instance unchanged | |
| U-tie reduction tie (a = 50, b = c = 60 Bohr, b.a = -a^2/2, input (a, 2a + b, c)) | 120 H2O, PME | a fresh reduction flips M at mu = 1.000014 (1073 of 2000 scale factors for another tie cell); updated = old basis kept 3.6e-14 Eh; a re-reduction would move the PME energy by 3.9e-9 Eh | 1e-11; > 1e-9 |
| E1 NVE (a, b, c) vs (a, b, c + a), 40 steps, same start velocities | 128 H2O | positions mod lattice 9.5e-14 A, Epot 9.2e-14 Eh | 1e-8, 1e-9 |
| E2 NVE skewed cell vs box (Lx, 2Ly, Lz) with two copies, 40 steps | 174 / 348 atoms (caffeine + 50 H2O) | positions of both copies 7.2e-14 A, E_box - 2 E_skew 6.4e-14 Eh | 1e-8 |
| E2 Berendsen NPT, same construction, 40 couplings | | positions 1.1e-13 A, energy 6.4e-14 Eh, scale factor 6.7e-16 (scale 1.001089 after 40 couplings) | 1e-8, 1e-8, scale 1e-12 |
| E3 two CPU runs, 4 threads, 40 steps | 128 H2O | bitwise | bitwise |
| P1 tr Xi vs -dE/d(eps) of an isotropic strain (Richardson, h = 1e-6, updateCell) | 128 H2O | 3.2e-8 relative (Xi_aa - tr/3 up to 0.42 Eh, off-diagonal 6.3e-3 Eh) | 1e-6 |
| P1 SimpleMD reads tr Xi of the tensor | | 1.4e-14 relative | 1e-9 |
| P2 shape under Berendsen / C-rescale, 30 couplings every step | 128 H2O | angles 2.1e-14 deg, ratios 6.7e-16, C - s C0 5.5e-16 (CPU and CUDA) | 1e-10, 1e-13, 1e-13 |
| P3 direction: 512 H2O lattice in 80/85/75 deg, 200 fs CSVR, P_ref = mean of 40 NVE steps (-2559 bar); s = 0.97 / 1.03, 40 couplings with P0 = P_ref | 1536 atoms | Berendsen +4.40 % / -2.75 % volume, C-rescale +4.92 % / -2.23 %; CPU and CUDA identical to the printed digits | sign |
| P4 collapse (P0 = 2e5 bar) | 1536 atoms | CellLimit after 7 steps at w_min 42.73 Bohr (start 45.47; HB radius 21.21) | |
| R restart (Berendsen, 20 + 20 steps) | 128 H2O | cell exact; continued run 1.4e-4 Eh, 3.9e-5 A (box control 1.5e-4 Eh, 3.8e-5 A: the 6-decimal restart geometry) | 1e-3, 1e-4 |
| R last trajectory frame read back by FileIterator | | 2.7e-7 A, same M | 5e-6 |
| C1 CPU vs CUDA NVE, 40 steps, Ewald / PME | 128 H2O | 3.4e-13 / 2.4e-12 A, 2.5e-13 / 1.9e-12 Eh | 1e-8 |
| C2 CPU vs CUDA NPT Berendsen / C-rescale, 30 couplings | 1536 atoms | 6.8e-13 / 6.3e-13 A, 5.5e-12 / 5.1e-12 Eh, cell 3.5e-13 / 3.4e-13 A | 1e-7, 1e-7, 1e-9 |
| C3 two CUDA C-rescale runs | 1536 atoms | bitwise; no GPU fallback counted | bitwise |
| Drift CPU: 250 fs CSVR, 1 ps NVE, slope of Etot | 512 H2O, skewed vs cube of the same volume | -7.9e-7 vs -8.6e-7 Eh/atom/ps (block s.e. 1.3e-7 / 1.0e-7), rms 1.6e-7 / 1.3e-7 Eh/atom | skew <= cube + 3 s.e. + 1e-7 |
| Drift CUDA | same | -8.1e-7 vs -8.7e-7 Eh/atom/ps (block s.e. 1.3e-7 / 1.0e-7), rms 1.7e-7 / 1.3e-7 Eh/atom | same |
| C1 CPU vs ROCm NVE, 40 steps, Ewald / PME | 128 H2O | 3.4e-13 / 2.4e-12 A, 4.9e-13 / 1.9e-12 Eh | 1e-8 |
| C2 CPU vs ROCm NPT Berendsen / C-rescale, 30 couplings | 1536 atoms | 6.5e-13 / 7.0e-13 A, 5.1e-12 / 4.5e-12 Eh, cell 3.4e-13 / 3.7e-13 A | 1e-7, 1e-7, 1e-9 |
| C3 two ROCm C-rescale runs | 1536 atoms | bitwise; no GPU fallback counted | bitwise |
| Drift ROCm | same | -7.9e-7 vs -9.4e-7 Eh/atom/ps (block s.e. 1.1e-7 / 1.2e-7), rms 1.4e-7 / 1.5e-7 Eh/atom | same |

Negative controls (made, shown to fail, reverted): `updateCell` with a fresh `makeCellGeometry` instead of `rescaleCellGeometry`:
U-tie FAIL (-3.85e-9 Eh); SimpleMD pressure from `3 Xi_xx` instead of `tr Xi`: P1 FAIL (8.9e-2 relative). Both pass again after the
revert.

Demo (n = 1 each, CUDA, RTX 5090, not a ctest): the 512-water lattice in the 80/85/75 deg cell and in the cube of the same volume
(start 1.004 g/cm^3), C-rescale + CSVR (T 300 K, coupling 100 fs, tau_p 1000 fs, every 10 steps), `dispersion_cutoff_bohr 20`, 20 ps
(5 ps, then a restart). Angles stayed 80/85/75 to the printed 6 decimals. Density: skewed 1.004 -> 1.045 (2.3 ps) -> 1.027 +- 0.005,
cube 1.004 -> 1.127 (2.3 ps) -> 1.040 +- 0.003 (mean over 10-20 ps, block standard error of four 2.5 ps blocks, which understates the
correlation); the last 2 ps still drift (-0.021 and -0.007 g/cm^3/ps). The two lattice starts relax differently and neither run is
equilibrated, so the 1.3 % difference is not a statement about the cell shape; the exact equivalence evidence is E2 (NPT supercell).
5 ps took 136 s. With the default D4 radius (frozen at the start, 15 % density margin) the cube run stopped at 0.46 ps with CellLimit
(density 1.153), the skewed one ran 5 ps (mean 1.048, standard deviation 0.004 over 3-5 ps).

Gate B against `7ba91cf1` (worktree build with the options of `release/`): CPU 23/23 identical (7 structures and two boxes at 1 and 16
threads; MD NVE, NPT crescale, NPT Berendsen, PME NVE, PME NPT crescale: `.md.csv` and `.diag.jsonl`), CUDA 14/14 identical
(the same `-sp` set at 1 thread and all five MD cases; the gate script's note that the barostat refuses a GPU energy was out of date).
No kernel or engine source changed in stage 5. Timing, 512-water cube, 500 NVE steps, wall clock including start-up, three
interleaved runs each: CPU 16 threads 9.38 s (stage 5) vs 9.40 s (`7ba91cf1`), CUDA 2.57 vs 2.58 s; differences within the spread
of the runs (0.1 s CPU, 0.03 s CUDA).

## Tests (stage 1)

ctest `cell_geometry` (stage 0): 10^4 random cells skewed by random unimodular matrices, 25064 vectors below `w_min/2`:
max |minimum image - brute force over 5^3 images| = 2.9e-11 A; `minimumImageExact` on 40000 vectors at any distance: lengths equal to
1.5e-11 A (rounding alone was not the shortest image in 3618 of them); worst `w_min` / shortest vector 0.8195; hexagonal 0.866025, fcc
primitive 0.816497; 4/4 sheared boxes reduce to the exact box.

ctest `pbc_triclinic` (`test_cases/unit/test_pbc_triclinic.cpp`), CPU, `coulomb_ewald false`:

| Test | System | Measured | Limit |
|---|---|---|---|
| T1 box written `(a, b + a, c)` | 41 molecules, 46.5 x 48 x 47 Bohr | every term and gradient bitwise equal | bitwise |
| T1 `dev_cell_general` on the box | same | 1.1e-19 Eh (D4 tail), gradient 0 | 1e-10 Eh, 1e-9 Eh/Bohr |
| T1 `(a, b, c + a)` with `dev_cell_reduce false` vs reduced | 204 atoms, 54/54/130 Bohr, 84/86/76 deg, D4 radius 22 | 7.1e-15 Eh, 3.3e-16 Eh/Bohr | 1e-10, 1e-9 |
| T1 box `(a, b + a, c)` with `dev_cell_reduce false` | | refused (`w_min/2` = 16.7 Bohr < 20) | refusal |
| T2 skewed cell `(Lx,0,0),(Lx/2,Ly,0),(0,0,Lz)` vs box `(Lx,2Ly,Lz)` with two copies, `coulomb false`, D4 radius 22 | 174 / 348 atoms | 5.7e-14 Eh per term, 1.2e-14 Eh/Bohr per copy (all pairs, cell list, 1 and 4 threads) | 1e-10, 1e-9 |
| T2 negative control: general minimum image replaced by per-axis rounding | | FAIL, 8.4e-3 Eh (non-bonded repulsion), 5.1e-3 Eh/Bohr | must fail |
| T3 `dev_cell_general` on orthorhombic boxes (water box with cell list, caffeine on a corner) | | 0 (bitwise) | 1e-11 relative |
| T4 FD of the assembled gradient (plain Coulomb), 10 atoms nearest a face, 30 coordinates | 300 atoms, 52/54/56 Bohr, 78/82/68 deg | Richardson 1.4e-9 Eh/A; plain 8.5e-8 (h 2e-4 A) -> 2.1e-8 (h 1e-4 A) | 1e-8 Eh/A, quadratic |
| T5 molecules moved by lattice vectors, `coulomb false` | 264 atoms | 7.1e-15 Eh, 1.4e-14 Eh/Bohr | 1e-10, 1e-9 |
| T5 atom-wise wrap (torn molecules), all terms but BATM | | 2.1e-14 Eh, 1.0e-14 Eh/Bohr | 1e-10, 1e-9 |
| T5 cell list vs all pairs | | same 2120 HB triples, 1.2e-17 Eh | 1e-10, 1e-9 |

T3 is bitwise because the general kernel `d - A rint(Ainv d)` of a diagonal `A` performs the same operations as the per-axis form.

## Tests (stage 2)

Same file, parts E1, T6, T7 (`test_pbc_triclinic E1|T6|T7`). EwaldSum alone (E1, tolerance 1e-15):

| Test | Measured | Limit |
|---|---|---|
| NaCl as 2-ion fcc primitive cell (general code) vs 8-ion cube (orthorhombic code), E_cube = 4 E_prim | 5.3e-14 rel | 1e-12 |
| Madelung constant from the primitive cell vs 1.747564594633 (value of `test_ewald.cpp`, source not re-checked) | 1.6e-13 rel | 1e-9 |
| 300 random charges in (80,0,0),(40,76,0),(0,0,72) Bohr vs box (80,152,72) with two copies, linked cells on both sides, point and Gaussian charges | E 0, gradient 2.5e-14, potentials 7.0e-15 (relative) | 1e-11 |
| alpha independence (0.49, 0.29, 0.18 1/Bohr) | 1.66e-11 rel (box, orthorhombic code: 1.66e-11) | 1e-10 |
| independent long-double sum over images and the full k sphere in the non-reduced basis (M = [1 0 -1; 0 1 1; 0 0 1]) | 1.2e-12 rel | 1e-11 |
| matrix() q vs potentials(); diagonal() vs diag(matrix()) | 3.0e-13; 2.4e-11 (box: 7.3e-11) | 1e-12; 1e-10 |
| Richardson FD of the energy vs gradient | 4.0e-10 Eh/Bohr (box: 7.2e-10) | 1e-9 |

Full GFN-FF with `coulomb_ewald true` (fixed alpha 0.30, r_cut 18 Bohr, tolerance 1e-14, D4 radius 20 Bohr):

| Test | Measured | Limit |
|---|---|---|
| T6a skewed cell vs box with two copies (174 / 348 atoms), 1 and 4 threads, `dgam_pi_membership true` | 7.8e-14 Eh per term, 1.1e-14 Eh/Bohr, charges 1.4e-14 e | 1e-9 each |
| T6a with the default `dgam_pi_membership false` | 1.2e-4 Eh Coulomb, charges 1.5e-3 e, the same in a rectangular cell (control `T6RECT`) | (Known Issue #34: the nitrogen hardness correction depends on the atom numbering, the second copy has other indices) |
| T6b (a, b, c + a) reduced vs `dev_cell_reduce false`; vs (a, b, c) | 3.6e-15 / 1.1e-14 Eh, 1.4e-15 Eh/Bohr | 1e-9 |
| T6c Richardson FD of the assembled gradient, 300 atoms, 30 coordinates at the faces | 7.4e-10 Eh/A | 1e-8 |
| T6d `dev_cell_general` on a box | 2.9e-15 relative terms, 9.5e-14 gradient | 1e-11 |
| T7 virial vs strain FD (Richardson of h = 1e-5, 2e-5), skewed water cell, xx yy zz xy xz yz | 9e-11 to 1.6e-8 relative | 1e-6 |
| T7 the three shears on an orthorhombic 44 Bohr box | 7.9e-9 to 1.3e-8 | 1e-6 |
| T7 negative control: off-diagonal k_a k_b term of the reciprocal virial dropped | the three shears FAIL in both cells (rel 0.03-1.5), the diagonal passes | must fail |

The negative control shows that the isotropic strain of `pbc_virial` cannot see an error in the off-diagonal virial; T7 can.

## Tests (stage 3)

`test_pbc_triclinic T8`:

| Test | Measured | Limit |
|---|---|---|
| T8a PME vs direct Ewald, 300 Gaussian charges in (60,0,0),(30,56,0),(0,0,54) Bohr, order 8, spacing 1.0 / 0.5 Bohr | E 2.1e-6 / 2.6e-9, G 6.3e-6 / 2.3e-8, Xi 1.1e-4 / 1.1e-7 (relative) | at 0.5: within 3x the box |
| same on the box (60,112,54) with two copies (orthorhombic PME) | E 1.7e-6 / 2.3e-9, G 6.8e-6 / 1.5e-8, Xi 8.4e-5 / 9.0e-8 | reference |
| T8a 4 threads vs 1 | 0 | 1e-12 |
| T8b PME gradient vs Richardson FD of the PME energy (spacing 1, order 6) | 7.5e-12 Eh/Bohr | 1e-9 |
| T8c PME virial vs strain FD of the PME energy, six strains, spacing 0.97, M kept | 1e-10 to 1.6e-9 relative | 1e-7 |
| T8d full GFN-FF, 300 atoms skewed water: pme vs direct Ewald | 1.2e-6 Eh, 5.5e-8 Eh/Bohr | 1e-5 Eh |
| T8d pme 4 threads vs 1 | 4.3e-14 Eh, 1.1e-16 Eh/Bohr | 1e-12 |
| T8d Richardson FD of the assembled gradient with pme, 24 coordinates at the faces | 6.1e-10 Eh/A | 1e-8 |

Two first-run failures of T8c were test set-up, not code: the strained cell length crossed a step of ceil(|a|/spacing) (mesh
changed, spacing 1.0 -> 0.97), and a fresh reduction of a tie cell switched the basis between +h and -h (now `rescaleCellGeometry`).

## Gate B (bitwise identity of everything that is not skewed)

Reference builds from `git worktree` at the pre-stage commit with the CMake options of `release/` (MKL, march native, CUDA sm_120).
md5 of `-dump_gradient` (energy and gradient, 17 digits) at 1 and 16 threads for benzene, caffeine, methyl glucopyranoside, water8,
hydronium-water2, urea-water197, peo201-water500 (no cell) and two orthorhombic water boxes (wbox8: cube 24.8 A, 1536 atoms; wrect:
24.8 x 27.9 x 31.0 A, 2160 atoms); md5 of `.md.csv` (without the wall-clock columns) and `.diag.jsonl` of 200-step MD on wbox8 (NVE, NPT
crescale, PME NVE; seed 7, 8 threads). CUDA: the same `-sp` set at 1 thread and NVE/PME MD with `-gpu cuda -gfnff.gpu_periodic true`.

| Stage | Reference | CPU | CUDA |
|---|---|---|---|
| 0a | `2aab5904` | 18/18 `-sp` identical; MD nve/npt/pme differ (orthorhombic cells now exact zeros: charges 4.3e-14, Coulomb 3.9e-13 Eh after 200 steps) | no-cell 7/7 identical; boxes |dE| 0, |dG| 4.2e-16 Eh/A; MD differs; normalised SASS identical |
| 0 | `3ff1783e` | 21/21 identical | 11/11 identical |
| 1 | `3ff1783e` (stage 0 = 0a in every md5) | 21/21 identical (first attempt: wbox8/wrect gradients 1e-17 Eh/A off, see the code-generation trap) | 11/11 identical |
| 2 | `3ff1783e` | 21/21 identical (Ewald loops, pair search, EEQ preconditioner as `SKEW` templates from the start) | 11/11 identical |
| 3 | `3ff1783e` | 21/21 identical (PME skewed branches outside the orthorhombic loops, gather loop as a generic-lambda template) | 11/11 identical |
| 4 | `2e715ac9` | 21/21 identical | 11/11 identical; 200-step CUDA NPT crescale on wbox8 (cell 24.8 -> 24.41 A) identical by hand (`8650455b`; the gate script skips it with an out-of-date note); normalised SASS of all 715 former kernels identical |

Stage-0a md5 after the change (CPU, reference for later stages): MD nve `c7f42a93`, npt `2f345d4b`, pme `5536bc7b`; `-sp` wbox8 t1
`21d74cf8`, wrect t1 `cb67b8a4`, benzene t1 `65450b05` (full lists in the gate logs of the session, not kept in the repository).

Timing, orthorhombic (wbox8, 1536 atoms, 50 MD steps of 0.5 fs, same machine, no other load): stage 1, n = 5: 1 thread 6.60 s
before, 6.66 s after (+0.9 %), 16 threads 1.155 / 1.149 s. After stage 3, interleaved runs of `3ff1783e` and the stage binaries
(n = 3 each): 1 thread 6.51-6.67 s before, 6.54-6.79 s after; 16 threads 1.15-1.17 s before, 1.14-1.15 s after; with `pme true`
1 thread 5.40-5.41 / 5.46 s (+1 %), 16 threads 1.72-1.73 / 1.73-1.76 s. No change beyond the run-to-run spread of about 2 %.

ctest runs (release build, `ctest -j12 -R "pbc|ewald|^gfnff_|pme|cell_geometry|xyz_comment|method_catalog|cif"`): 140 of 140 passed
(1 skipped, `gfnff_gpu_split_equals_single`, one GPU) after stage 2 and after stage 3; `ctest -L structinv -R gfnff` 80 of 80 after
stage 3. After stage 4: `ctest -j12 -R "pbc|ewald|^gfnff_|pme|cell_geometry|method_catalog|cif|gpu"` 628 of 628 passed (1 skipped,
`gfnff_gpu_split_equals_single`), `ctest -L structinv -R gfnff` 80 of 80. Timing after stage 4 (wbox8, 50 NVE steps, interleaved, n = 3):
CPU 16 threads 1.15-1.17 s before, 1.14-1.15 s after; CUDA 0.65-0.76 s before, 0.65 s after. The full ctest was not run.

## Not tested / not implemented

- Vulkan: no GFN-FF backend.
- CUDA: one GPU (RTX 5090), ctests on constructed cells below 400 atoms; the CN/repulsion cell lists and the multi-GPU EEQ split were not
  run with a skewed cell (the cell lists are off for it by construction). Stage 6 (skewed H-bond/Ewald cell lists and pre-screens): water
  lattices of 1536 to 17496 atoms in two cell shapes only, bitwise equal to the former all-pairs path; ctest G7 covers the cell lists in
  single points (1398 atoms, three cell shapes, 3 to 4 search cells per axis), list rebuilds during MD only the stage-6 CLI runs.
- ROCm stage 6 mirror (`rocm/gfnff_rocm.hip`, `rocm/ewald_hip.hip`): compiled and run on one RX 9060 XT (see Box path above); no counter of
  cells or pre-screen hits on ROCm, so whether the cell lists were taken is inferred from the MD time, not counted; list rebuilds and cell shapes beyond the five above not run.
- MD and NPT in skewed cells (stage 5): constructed water cells only (lattice starts, 2 ps at most in a test, one 5 ps demo), no
  liquid equilibrium property compared with a box beyond the drift; ROCm run on constructed cells with the CUDA test; restart of a cell with a
  reduction tie re-reduces (M not in the restart file; with `pme` the mesh may differ at the PME discretisation level); restart
  files keep positions and velocities with 6 decimals (also for boxes); `GetFragments` finds bonds by fractional rounding in the
  user cell, exact only below half the user cell's smallest width (an extremely non-reduced input basis was not run); NPT with
  RATTLE, charged skewed cells, `topology_mode react` not run.
- BATM (and ATM) use plain distances in every cell shape: a molecule torn across a face changes BATM (1.8e-3 Eh for 8 wrapped
  coordinates in T5); whole-fragment wraps keep it right. Pre-existing for orthorhombic cells, out of scope of the plan.
- Charged skewed cells: one cell with one H3O+ (G1, CPU = CUDA); not otherwise checked. The matrix-free pcg EEQ was run once by CLI (375 atoms, 78/82/68 deg,
  `eeq_ewald_dense_max_atoms 0`): E_EEQ and the total energy equal to the dense path to the printed digits (1e-10 / 1e-8 Eh); no ctest.
- No external triclinic GFN-FF reference exists; correctness rests on T1-T5, FD, supercell equivalence and the negative control.
- Real crystal structures (molecular crystals from CIF) were not run; only constructed cells.
- `topology_mode auto|react` with a skewed cell not run.
