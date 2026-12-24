# GFN-FF with non-orthorhombic cells: implementation plan (Dec 22, 2026)

Status: **plan, nothing implemented.** Made by a Fable planning agent from a read-only pass over the code (no build, no run), decisions by
the operator on Dec 22, 2026. Claims about code sites were NOT re-checked by the author of this file; the implementer checks each
before relying on it. Background: [GFNFF_TRICLINIC_ANALYSIS_2026-12.md](GFNFF_TRICLINIC_ANALYSIS_2026-12.md) (its row "diagonal strain
only" is wrong, see section 1).

## Decisions (operator, Dec 22, 2026)

| # | Question | Decision |
|---|---|---|
| Q1 | Orthorhombic matrix bytes | B: clean to exact zeros, as its own first step (stage 0a); new reference md5 recorded before and after, later stages compare to the state after 0a |
| Q2 | Cutoff bound | A: `r_cut < w_min/2` (w = perpendicular widths) everywhere; neighbour-image search stays a possible later extension |
| Q3 | Reduction | A: greedy Minkowski reduction (not Krivy-Gruber Niggli), internal only |
| Q4 | Output cell | A: trajectory, restart and screen show the user's cell; the reduced cell and `M` are printed once at verbosity 1 |
| Q5 | CUDA with a skew cell before device Ewald | A: local terms on the GPU, Ewald on the CPU as a counted fallback (`-gpu_strict true` stops there) |
| Q6 | Cell within 1e-10 of rectangular | A: silently takes the orthorhombic path (as today) |

## 1. Findings that change the analysis

1. Lattice convention is inconsistent: rows in `PBCUtils::buildLatticeVectors` (`src/tools/pbc_utils.h:56`), `xyz_comment_parser.cpp:73`,
   `formats.h:435/509/573`, SimpleMD edge norms (`simplemd.cpp:1204, 7037, 7059, 7075`); columns in `cif.cpp`, `applyMinimumImage`,
   `getLatticeParameters`, `isValidUnitCell`, SimpleMD wrap (`simplemd.cpp:4736`), `Molecule::GetFragments` (`molecule.cpp:1887`), GPU upload
   (`gfnff_gpu_method_impl.h:3481`, `d_lattice[3*col+row]`). Target: columns everywhere (`r = A s`).
2. Device minimum image `applyMIC` (`cuda/gfnff_kernels.cu:189`) is already a general fractional-rounding wrap; correct for skew once the
   uploaded matrix has columns as vectors. ROCm: same names, body not read.
3. The virial is already a full 3x3 tensor (`virialPair`, `EwaldSum::reciprocalVirialRange`, `pme.cpp:231`); only a shear-strain FD test is missing.
4. Device cell-list kernels (`k_hb_cell_id`, `k_hb_ab_pairs_cells`, `k_rep_pairs_cells`, `k_generate_cn_pairs_cells`, `k_hb_hnb_cells`), device
   Ewald/PME (`ewald_gpu.cu`, `ewald_hip.hip`, about 40 per-axis sites each) and the GPU D4 tail volume (`gfnff_gpu_method_impl.h:3402`) are per-axis.
5. PME spline coordinate is Cartesian per axis (`pme.cpp:175, 318`); needs fractional coordinates and the chain rule through `Ainv`.
6. `applyMinimumImageOrtho` has about 110 call sites (`gfnff_method.cpp` ~40, `ff_workspace_gfnff.cpp` ~14 plus helpers, `cn_calculator.cpp` 6,
   `ewald.cpp` 6, one each in `ff_workspace.cpp:1134`, `eeq_solver.cpp:7542`, `d4param_generator.cpp:2283`, `gfnff.h:1917`, `spatial_cell_list.h`).

## 2. Design: `PBCUtils::CellGeometry` (new `src/tools/cell_geometry.{h,cpp}`, `cell_mic_kernel.h`)

- Columns are lattice vectors; `Ainv` rows are the reciprocal vectors without 2 pi. Fields: `active`, `ortho`, `OrthoCell oc` (filled by
  `makeOrthoCell` when ortho), `A[9]`, `Ainv[9]` (column-major), `len[3]`, `width[3]` (= 1/|b_a| = V/|a_b x a_c|), `volume`, integer `M[9]`
  (`A_red = A_user M`), `minWidth()`. `makeCellGeometry(cell_user, error)` and `rescaleCellGeometry(old, new_user, error)` (applies the stored `M`,
  no re-reduction; isotropic NPT scaling keeps reducedness).
- Orthorhombic input (also a rectangular box written skewed): `ortho = true`, the existing `OrthoCell` statements verbatim.
- Reduction: greedy Minkowski, replace the longest vector by the best integer combination (2D closest-vector solve), stop below relative 1e-12,
  100 passes at most; exact integer `M`; final normalisation chooses permutation and signs so an axis-aligned result is exactly diagonal.
  Cite the reduction paper only after checking it (from memory otherwise marked as such).
- Minimum image: `s = Ainv d; s -= rint(s); d = A s` (same statement order as device `applyMIC`). Valid for `|d| < w_min/2`; therefore every
  cutoff must be `< w_min/2` (replaces `L_min/2` in `checkCutoffsAgainstCell`, `dispersionRadiiBohr`, Ewald `r_cut`, HB closure `sqrt(3 hbthr2) < w_min`).
- One inline `minimumImage(c, dx, dy, dz)`: ortho branch verbatim, general body out of line in `cell_mic_kernel.h` (host and device).
- Atoms are not touched; only the engine sees `A_red`. `Molecule::m_unit_cell`, wrap, restart, trajectory keep the user cell.
- Members change type (`m_cell_bohr_ortho`, `FFWorkspace::m_cell_bohr`, `EwaldSum::m_cell`, CN arguments, `D4ParameterGenerator::m_cell`,
  `EEQSolver::m_ewald_cell`, `SpatialCellList::m_pbc`); `OrthoCell` stays for xTB/QM. Class layouts change: `CURCUMA_GPU_PLUGIN_ABI_VERSION` 48 -> 49.
- New developer options (PARAM + method catalog group): `-gfnff.dev_cell_general` (force the general path, test hook), `-gfnff.dev_cell_reduce 0`.

## 3. Stages (dependency order)

**Gate B (every stage):** old build from a `git worktree` at the pre-stage commit with identical CMake options; md5 of `-dump_gradient`
(17 digits) and 16-digit `-sp` energy at 1 and N threads on the 7 structures without a cell plus two orthorhombic water boxes; md5 of `.md.csv` and
`.diag.jsonl` of a 200-step NVE and a 200-step NPT (crescale, fixed seed); CUDA the same set with `-gpu cuda -gfnff.gpu_periodic true` plus
`cuobjdump -sass` identity of every untouched kernel. Record the md5 lists in the doc.

- **0a** Clean the orthorhombic matrix to exact zeros and switch `buildLatticeVectors` and its row users to columns. Record md5 before and after
  and the size of any last-bit change (this is the only stage allowed to move orthorhombic bits). Writers print angles with at least 6 decimals;
  `molecule.cpp:1584` and `trajectoryComment` write the real parameters.
- **0** `CellGeometry`, reduction, MIC, widths, wrap; no GFN-FF change. Test `test_cell_geometry` (ctest `cell_geometry`): (a) 10^4 random cells and pairs
  vs brute force over 5^3 images below `w_min/2`; (b) `det M = +-1`, same lattice, `w_min` not smaller, idempotent; (c) `(a, b+a, c)` etc. reduce to an exact
  diagonal; (d) orthorhombic input equals `makeOrthoCell`; (e) `unitcell` line round trip and CIF = XYZ for the same triclinic cell; extend
  `test_xyz_comment_unitcell`. Measure the worst `w_min` / shortest-vector ratio of reduced cells (not verified: hexagonal 0.866, fcc primitive 0.816).
- **1** CPU short-range terms and set-up: type swap, `configurePeriodicCell`/`updateCell`, `minWidth()`/`volume`, `SpatialCellList` in fractional
  coordinates (ortho branch verbatim), topology cache key extended only for skew cells. Skew requires `coulomb_ewald false` here; GPU and barostat refuse
  skew. Tests (`test_pbc_triclinic`, ctest `pbc_triclinic`): T1 box vs `(a, b+a, c)` (bitwise through reduction) vs `dev_cell_general`/`dev_cell_reduce 0`
  (1e-10 Eh, 1e-9 Eh/Bohr); T2 supercell equivalence with real skew (`(Lx,0,0)`, `(Lx/2,Ly,0)`, `(0,0,Lz)` = 2x1x1 replica) energy per term, gradient (virial
  from stage 2) to 1e-10 Eh / 1e-9 Eh/Bohr; T3 `dev_cell_general` on existing orthorhombic tests to 1e-11 relative; T4 central FD of the assembled
  gradient on a genuinely triclinic water cell (about 300 atoms, 30 coordinates, gate of `pbc_bonded_repulsion`/`pbc_hbond`); T5 lattice translation of
  single fragments, `-gfnff.dev_listhash` equal between cell list and all-pairs. Acceptance: T1-T5, gate B at 1 and N threads, no slowdown of the
  orthorhombic step.
- **2** CPU Ewald, periodic EEQ, virial: `n_max_a = floor(k_max |a_a| / 2 pi)`, `k = 2 pi sum_b n_b b_b`, fractional phase table (per-axis recursion kept),
  fractional `PairSearch`, volume; ortho branch verbatim; cache keys with the 9 elements for skew. Tests: Ewald vs brute-force lattice sum and fcc
  primitive vs cubic Madelung, alpha independence (1e-9 Eh, also for the Gaussian-width variant), gradient FD, `matrix()` consistency, T1/T2/T4 with the full
  method (dense and pcg, `eeq_ewald_tol 1e-14`), **T6 virial by cell strain**: FD under all 6 symmetric strains (3 diagonal, 3 shear) at fixed fractional
  coordinates, also 3 shears on an orthorhombic cell. Acceptance: all above, gate B incl. `.diag.jsonl`, `pbc_virial`, `pbc_eeq_ewald`, `pbc_coulomb_ewald`, `pbc_npt*` unchanged.
- **3** CPU PME: fractional spline coordinates, mesh from `|a_a|/h`, influence function with `k = 2 pi sum m_a b_a`, gradient chain rule through `Ainv`.
  Tests: PME vs direct Ewald on the triclinic box (energy, gradient, virial, 2.5e-11 Eh PME-part figure), T2 with PME, FD, mesh convergence.
- **4** GPU, section 4.
- **5** MD and NPT: lift the refusals, cutoff-limit message with `w_min`, `freezeCutoffsForCellChanges` with widths. Tests: cell-update test (updated instance = fresh
  instance, difference 0), 2 ps NVE drift and first 100 steps of the T2 cell vs the rectangular supercell, NPT crescale density within error (state length and
  error bar), restart round trip with a triclinic cell, frames carry the user cell. `-md.wall_type pbc` with a skew cell is refused.
- **6** Documentation: `docs/GFNFF_TRICLINIC.md` (design, bound, tests with numbers, md5 lists, not tested), `ff_methods/CLAUDE.md`, `src/tools/CLAUDE.md`,
  `docs/NPT.md`, `docs/GFNFF_PME.md`, PARAM help, one AIChangelog line. Status wording: AI-generated, machine-tested; ROCm written, not run.

## 4. GPU split

- **CUDA (run here):** G1 local terms: upload `A_red`/`Ainv` for skew, tail volume from `cellVolumeBohr3()`, host gates the device cell-list kernels off for skew
  (row/all-pair builders with `applyMIC`), check every `!ok` float-filter branch equals the exact double path, Coulomb on the CPU Ewald as a counted fallback (Q5 = A);
  expected kernel diff none, proven with `cuobjdump -sass`; tests `gfnff_gpu_pbc_terms/_hybrid/_virial` gain a triclinic case and the T2 pair, `gpu_hb_detect_verify`.
  G2 device Ewald: new kernels or `template <bool TRI>` with the `false` branch the old statements, shared `cell_mic_kernel.h`, float prefilter off for skew;
  test `gfnff_gpu_pbc_ewald` triclinic vs CPU. G3 device PME vs CPU PME at 2.5e-11 Eh. G4 (optional) `_tri` cell-list kernels if G1 timing demands.
- **ROCm (written, not compiled, not run):** mirror G1-G3 in `rocm/gfnff_rocm.hip`, `rocm/ewald_hip.hip` and the HIP method header in the same commits; skew code in
  copies, cell-less/ortho kernels keep their source; a skew cell with `-gpu rocm` is a hard error unless `-gfnff.dev_rocm_triclinic 1`. Hand-over checklist: build,
  `ctest -R "gfnff_rocm_pbc_(terms|hybrid|ewald|virial|refuse)|gfnff_rocm_pme"` with the triclinic cases, orthorhombic md5 against the pre-change ROCm build, then remove the guard.
  Label everywhere: "ROCm: code written, not compiled, not tested".

## 5. Risks and scope

- R1 stage 0a moves orthorhombic last bits on purpose (Q1 = B); record before and after. R2 the extra branch in the inlined MIC can change CPU codegen (FMA,
  vectorisation): detect with gate B at stage 1, fallback per-kernel `template <bool SKEW>` instantiation with a verbatim `false` form. R3 the out-of-line general
  MIC costs a call per pair; measure. R4 D4 radius cap at `w_min/2` shortens the pair term on anisotropic cells; report `rad.eval` and the tail. R5 no external
  triclinic GFN-FF reference: correctness rests on T1/T2, FD, alpha independence, CPU = CUDA. R6 a molecule bonded to its own image stays refused (earlier for
  small reduced cells). R7 ROCm cannot be run here. R8 `.topo.json` key must not change for orthorhombic cells.
- Out of scope: slabs and 1D periodicity, anisotropic or flexible barostat (cell shape changes would need re-reduction), xTB/QM periodic, uff-d3/D3 cells,
  periodic ATM/BATM, cells smaller than twice the cutoffs, implicit solvent with a cell, `-md.wall_type pbc` with a skew cell, 9-number lattice input.
