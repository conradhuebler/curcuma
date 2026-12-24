# GFN-FF with non-orthorhombic cells: analysis (Dec 22, 2026)

Status: **analysis only, nothing implemented.** Read from the code (grep and reading, nothing run); statements not
checked say so. Input for a plan (Fable) and an implementation (Opus).

## Today

- Native GFN-FF accepts only orthorhombic cells: `PBCUtils::makeOrthoCell` (`src/tools/pbc_utils.cpp`) returns an error for any
  off-diagonal element; the input parser (`xyz_comment_parser.cpp`, `unitcell a b c [alpha beta gamma]`) and `buildLatticeVectors`
  already build triclinic matrices.
- The cell is carried everywhere as `PBCUtils::OrthoCell` (`L[3]`, `inv_L[3]`): `gfnff.h` `m_cell_bohr_ortho`, `FFWorkspace::m_cell_bohr`,
  `EwaldSum`, `PME`, `CNCalculator`, `SpatialCellList`, EEQ solver, D4, CUDA and ROCm Ewald kernels.
- Known convention trap in the old general helpers: `buildLatticeVectors` stores lattice vectors as ROWS, `applyMinimumImage(r, cell)`
  uses `cell_inv * r` as if they were columns (text of the error message); unused by GFN-FF, wrong for triclinic.

## Places that assume a rectangular box (use counts from grep, not a complete audit)

| Part | Assumption | Files (sites) | Work |
|---|---|---|---|
| Minimum image | per-axis `d - L round(d/L)`; for a skewed cell this is NOT the minimum image | `applyMinimumImageOrtho`, 38 sites in `gfnff_method.cpp`, 14 in `ff_workspace_gfnff.cpp`, 10 in `cn_calculator.cpp` | replace by one `CellGeometry::minimumImage` (fractional wrap, then search the 27 neighbouring images or reduce the cell first, Minkowski/Niggli) |
| Cutoff check | `L_min/2 > r_cut` | `checkCutoffsAgainstCell` | use perpendicular widths `V / |a_i x a_j|` instead of L |
| Image lists (D4 tail, CN, HB) | `makeLatticeImageList`, per-axis image counts | `pbc_utils.h` | count along the reciprocal directions (perpendicular widths) |
| Cell list | grid over `L/cutoff`, wrap by index | `spatial_cell_list.h` | bin in fractional coordinates, cell size >= cutoff in perpendicular width |
| Ewald real space | pair search with MIC | `ewald.cpp` `PairSearch` | images over the reciprocal-based bounds |
| Ewald reciprocal | `k = 2 pi (nx/Lx, ny/Ly, nz/Lz)`, phase recursion per axis (`ewald.cpp` 72, 274) | `ewald.cpp`, `cuda/ewald_gpu.cu`, `rocm/ewald_hip.hip` | `k = 2 pi B n` with `B = A^-T`; phase factors per lattice index are unchanged (`k.r = 2 pi n.s`), only the weights `|k|^2` and the k set change |
| Virial / strain | diagonal strain only (`ewald.cpp` 541: `k -> (1-eps)k`) | Ewald, PME, repulsion, D4, CN | full 3x3 strain tensor; the diagonal code already differentiates `k.r`, extend to off-diagonals |
| PME | grid per axis `nx,ny,nz` of `L/h`, B-splines in fractional coordinates | `pme.cpp` | fractional coordinates are already natural; k-vectors and the influence function need `B`; `h` from perpendicular widths |
| Barostat | isotropic scaling of the diagonal, `P = (2K + tr Xi)/(3V)` with orthorhombic V | `simplemd.cpp`, `gfnff.h` volume | scaling of the whole matrix (isotropic keeps the shape); V = det(A); tensor pressure only for an anisotropic barostat (not required) |
| MD wrap, trajectory | wrap into the box per axis | SimpleMD, TrajectoryWriter | wrap in fractional coordinates; unit cell line already supports angles |
| GPU | `L[3]` uploaded as constants (CUDA/ROCm Ewald, cell lists, HB, D4 tail, repulsion) | `cuda/*.cu`, `rocm/*.hip` | upload 3x3 cell and inverse; same MIC function on the device; CUDA and ROCm identical (project rule) |
| xTB/QM | own orthorhombic checks (`xtb_periodic.cpp`, `qm_method.cpp`) | separate | out of scope here |

## Risks

- Bitwise reproducibility: the orthorhombic path must stay bitwise identical (acceptance method of Dec 22, 2026: md5 of gradient,
  `.md.csv`, `.diag.jsonl` against the old build with the same CMake options). A general MIC replaces the per-axis rounding;
  keep the orthorhombic fast path (`isOrthorhombic` branch) so existing results do not move.
- A general minimum image is exact only up to cutoff < half the smallest perpendicular width of the REDUCED cell; strongly skewed
  cells need a reduced basis (Niggli) or explicit image search; decide one rule.
- Hydrogen-bond and CN image logic (`hbImageNear`, A4b) assume at most one image per pair.
- Test references: no triclinic GFN-FF reference exists. Self-checks: (1) a rectangular cell written as a skewed supercell
  (e.g. a, b + a) must give the rectangular energy; (2) FD gate on the fully assembled gradient and on the virial (cell strain FD);
  (3) Ewald energy independent of alpha and of the cell choice; (4) CPU = CUDA, ROCm on the AMD machine.
- Not tested anywhere today: charged triclinic boxes, slab or 1D periodicity (not part of this task).

## Suggested stages (for the plan)

1. `CellGeometry` (3x3 A, B, V, perpendicular widths, fractional wrap, MIC with the orthorhombic fast path), unit test against brute force
   over images; keep `OrthoCell` as an alias or fill it from it.
2. CPU energy and gradient: MIC sites, cell lists, CN, D4, repulsion, HB; Ewald real and reciprocal; EEQ; FD gate; supercell
   equivalence test. Barostat refused for skewed cells until stage 4.
3. PME (CPU), then CUDA, then ROCm (code written here, run on the AMD machine).
4. Virial with the full strain tensor, then the isotropic barostat on skewed cells; NPT water in a skewed supercell as check.
5. Documentation, parameter text, `CLAUDE.md` of `ff_methods`, AIChangelog line.

Open decision: reduce the cell (Niggli) at set-up, or accept any cell and check the cutoff against perpendicular widths only.
