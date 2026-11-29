# Periodic native ab-initio QM (Gamma point, orthorhombic cell), Nov 2026

Branch `feature/qm-periodic`, base `devel/methods` 2b93eb36. All work here is 🤖 AI-generated; a stage is ⚙️
machine-tested only where its section says so. No human production testing anywhere in this document.

Goal: the native `QMEngine` (`-method hf|lda|pbe|b3lyp ...`, def2 bases, RI available) with a periodic cell, staged like
the periodic GFN2 ([WP-PERIODIC-XTB.md](WP-PERIODIC-XTB.md)): first a refusal, then a formulation proven against a
reference (PySCF 2.14 `pyscf.pbc`), then the energy.

## P0 refusal (2026-11-28, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

**Before (verified with a build of 2b93eb36, `-DUSE_BLAS=ON`, MKL sequential, CPU):** a unit cell in the XYZ comment
(`unitcell 8.0 8.0 8.0`) is parsed (`Mol::m_has_pbc`; `gfn2` gives -5.07079168 Eh with the cell and -5.07036982 Eh
without), but `QMMethod::setMolecule` copied the `Mol` and `QMEngine` never read the cell: `-sp` with the cell returned
the vacuum energy of the cell contents, exit code 0, no warning. Water (registry `water.xyz`), 8 A cubic cell:

| method | with cell | without cell |
|---|---|---|
| hf | -75.96100896 | -75.96100896 |
| b3lyp | -76.32097341 | -76.32097341 |
| mp2 | -76.16457378 | -76.16457378 |
| ri-mp2 | -76.16459776 | -76.16459776 |
| lmp2 | -76.16434427 | -76.16434427 |
| ccsd | -76.17392544 | -76.17392544 |
| hf-3c | -75.51170196 | -75.51170196 |
| b2plyp | -76.28919240 | -76.28919240 |

**After:** `QMMethod::refusePeriodicCell(mol, method, why)` is called first in `setMolecule` of every native QM wrapper
(`QMMethod`: hf, lda, pbe, b3lyp, tpss, scan and their -d4 names; `HF3CMethod`; `MP2Method`: mp2, ri-mp2 and the SCS/SOS
names; `LMP2Method`; `CCSDMethod`; `DoubleHybridMethod`). With a cell the wrapper logs the error, `setMolecule` returns
false, and `-sp`, `-opt`, `-md` stop with exit code 1 and no energy line. The method catalog (`curcuma -help hf`) names
the restriction (`kQmNoCell` in `method_catalog.cpp`).

Test: `ctest -R cli_errors_07_qm_periodic_refused` (hf, b3lyp, mp2, ri-mp2, lmp2, ccsd, hf-3c, b2plyp with the cell:
exit != 0, refusal text, no energy; hf without the cell: energy, exit 0). Checked by hand in addition: lda, pbe, tpss,
scan, dsd-blyp, pbe-d4 (`-sp`), hf with `-opt` and `-md`.

Not covered: callers that build a `QMEngine` without one of these wrappers (none found by `grep` in `src/`); a cell
given by another route than the XYZ comment (it ends in the same `Mol::m_has_pbc`, not tested separately).

## P1 study: which formulation (2026-11-28, Claude Generated)

Reference: PySCF 2.14 `pyscf.pbc` (`/home/conrad/.venvs/qmref`), Gamma point, RHF/def2-SVP, water of the registry
(O at the origin, H at (+-0.757, 0.586, 0)) in cubic cells, `cell.precision` 1e-12 unless stated. Probe scripts:
scratch only; the reference generator kept in the tree is `scripts/qm_periodic_pyscf_reference.py`.

### What PySCF's GDF computes

`pbc.scf.RHF(cell).density_fit()` builds `_RSGDFBuilder` (`pbc/df/rsdf_builder.py`): the 3- and 2-centre integrals
with the periodic Coulomb kernel whose G = 0 component is removed, by a range separation at an internal omega:
real-space lattice sums of the erfc part, the erf part in reciprocal space, and the explicit subtraction
`vbar = pi / omega^2 / V * q_aux` times the overlap (3-centre) or `pi / omega^2 / V q_P q_Q` (metric). The same
convention holds for the nuclear attraction (`_RSNucBuilder`, `nucbar`) and the nuclear repulsion (`Cell.ewald`, with
the charged-cell term). The metric is Cholesky-decomposed, an eigen decomposition with threshold 1e-10 if that fails.
`exxdiv='ewald'` adds `madelung * S P S` to K (`tools.pbc.madelung` = -2 x Ewald energy of one unit charge per cell);
for RHF it shifts the occupied orbital energies and lowers the energy by `madelung * N_occ`, the orbitals do not change.
These quantities are well defined mathematically; any correct implementation of them reproduces PySCF up to its
lattice-sum precision, independent of the range-separation parameter.

### Proof by an independent prototype

A numpy prototype (formulation (a) below, its own omega, its own SCF; libcint lattice sums of the erfc integrals via
`with_short_range_coulomb`, Fourier transforms of the AO pairs via `ft_ao`, G = 0 terms as above, point nuclei as
s functions of exponent 1e16) against PySCF GDF, water in the 8 A cell:

| omega (Bohr^-1) | exxdiv | E prototype | E PySCF GDF | difference |
|---|---|---|---|---|
| 0.5 | ewald | -75.968403226395 | -75.968403226395 | -1.7e-13 |
| 0.5 | None | -75.030007497181 | -75.030007497181 | -1.4e-13 |
| 1.0 | ewald | -75.968403226395 | -75.968403226395 | -5.7e-14 |
| 1.0 | None | -75.030007497181 | -75.030007497181 | -8.5e-14 |

Nuclear attraction matrix of the prototype vs `with_df.get_nuc()`: max 2.7e-13. So formulation (a) with these G = 0
conventions IS PySCF's GDF, and the result does not depend on omega.

### PySCF numbers (Gamma point, def2-SVP, water)

| cell | GDF exxdiv ewald | GDF exxdiv None | E_nn (Ewald) | precision 1e-8 vs 1e-12 |
|---|---|---|---|---|
| vacuum (molecular) | exact -75.96100895757, RI-JK -75.96095309209 | | 9.193913160623 (Coulomb sum) | |
| 6 A cubic | -75.978342558658 | -74.727148253040 | -3.230408415075 | 1.5e-10 |
| 8 A cubic | -75.968403226395 | -75.030007497181 | -0.153194027946 | 1.2e-11 |
| 12 A cubic | -75.963169905328 | -75.337572752519 | 2.948835904709 | 1e-12 |
| two waters, 5.0 x 5.5 x 6.0 A | -151.967422645728 | -149.253277673750 | -9.138455857070 | |

- **exxdiv**: without the Madelung correction (None) the energy is 1.25 Eh (6 A) to 0.63 Eh (12 A) above the
  corrected one: the Gamma-point exchange with G = 0 dropped converges like 1/L. With `ewald` the 12 A value is 2.2e-3
  Eh below the molecular RI-JK energy (Gamma-point finite-size error of the exchange and image dipoles). Decision:
  implement exxdiv ewald only (the PySCF default); None is not offered.
- **DF error**: PySCF's mixed density fitting (MDF, closer to exact Coulomb) differs from GDF by -3.44e-5 (6 A) and
  -3.42e-5 Eh (8 A), the size of the molecular RI-JK error (-5.6e-5 Eh vs exact). The periodic energy is therefore an
  RI-JK energy, like `-qm.ri jk` in vacuum; exact periodic 4-index HF is not available (see below).
- **Lattice-sum convergence**: `cell.precision` 1e-8 vs 1e-12 moves the energy by <= 1.5e-10 Eh; the image cutoff of
  the prototype (rcut 60 Bohr) is far beyond convergence.
- **Basis diffuseness (def2-SVP only)**: smallest eigenvalue of the Gamma-point overlap S(k=0): 3.8e-2 (6 A), 4.1e-2
  (5 A, 4 A), 7.1e-3 (3 A): no linear dependence down to 3 A for water/def2-SVP; diffuse sets (def2-SVPD, aug) were
  not probed.
- The operator's value -75.96838120921 (8 A, `density_fit()` default) was not reproduced: the default auxiliary basis
  (`def2-svp-jkfit` = def2-universal-JKFIT) gives -75.96840322638 (2.2e-5 Eh lower) for the registry geometry; the
  geometry or settings of that run are not known here.

### Candidates

| formulation | exact vs PySCF? | effort | decision |
|---|---|---|---|
| (a) image-summed 1e integrals + Ewald E_nn + range-separated periodic 3c/2c Coulomb (G = 0 removed) + RI-JK, exxdiv ewald | yes: prototype 1e-13 | new Hermite kernels with erfc attenuation, lattice-image loops, reciprocal sum over AO-pair Fourier transforms; SCF unchanged | **implemented (P2)** |
| (b) supercell / cluster with vacuum engine and boundary correction | no: a cluster has a surface; the Gamma-point energy is a different quantity | small | oracle only (supercell convergence test) |
| (c) real-space image sum with the molecular code, short-range parts only | only for the erfc part; the long-range part and G = 0 conventions are still needed, i.e. (a) | | part of (a) |
| exact 4-index periodic HF (no DF) | PySCF has no all-electron exact reference: FFTDF needs a plane-wave mesh for 1s core functions (see below) | very large | not done |

FFTDF (plane-wave density) for the all-electron water/def2-SVP: a run at ke_cutoff 200/800/3200 Eh was started and
stopped unfinished (machine shared with another campaign); not measured. The argument against it as the reference is
the mesh an O 1s exponent of 2266 Bohr^-2 needs, not a number from this study.

### Decision and gate

(a) with the PySCF conventions: G = 0 removed in every Coulomb term, Ewald nuclear repulsion with the charged-cell
term, density-fitted J and K with the Cholesky (fallback eigen, 1e-10) metric, exxdiv ewald. Gate for P2: HF energy
equal to PySCF GDF with the same auxiliary basis to 1e-8 Eh (target in the task: 1e-6). Not exact by design: the DF
error against exact periodic HF (about 3.4e-5 Eh here), the Gamma-point finite-size error (the physics, tested by the
supercell series), and the CODATA difference of the Bohr radius (PySCF 0.52917721092, curcuma 0.529177210903;
2e-11 relative).

## P2 periodic HF energy (2026-11-28, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`-sp -method hf` on an XYZ with `unitcell a b c` (orthorhombic) runs the Gamma-point closed-shell RHF of P1 (a).

- **Code**: `qm_methods/qm_periodic.{h,cpp}` (namespace `qmpbc`): own Hermite-Gaussian kernels (overlap, kinetic,
  Coulomb with erfc attenuation, point charges, Fourier transform of a Hermite distribution), orbital shell pairs over
  lattice images, aux and nuclear images within the erfc reach, reciprocal half space, G = 0 terms, spherical
  transforms, Cholesky fit (eigen fallback, 1e-10), Ewald `ewaldEnergy`, `madelungConstant`, `buildJK` (fixed chunks
  over the aux index). Engine glue in the same file: `setPeriodicCell`, `setupPeriodic` (after the molecular 1e
  integrals, replaces S, T, V, H), `periodicRefusal`, `periodicBuildJK` (first branch of `QMEngine::buildJK`),
  `periodicNuclearRepulsion` (first branch of `calculateCoreRepulsionEnergy`); `runSCF` treats the cell like RI-JK
  (no exact tensor, no device loop), `riActive()` is false with a cell. `QMMethod::setMolecule` passes the diagonal of
  an orthorhombic `Mol::m_unit_cell` (hf without D4 only); every other wrapper keeps the P0 refusal.
- **Parameters** (`qm` module, catalog group `qm_pbc`): `-qm.pbc_omega` (0 = automatic, 1.7 (n_aux/V^2)^(1/6) in
  [0.1, 1]; speed only), `-qm.pbc_precision` (1e-14). The aux basis is `-qm.ri_aux` (auto = def2-universal-JKFIT);
  `-qm.ri off|jk` give the same periodic RI-JK, `-qm.ri j` is refused.
- **Refused with a cell** (error, no energy): Kohn-Sham and every functional other than hf, hf-3c, the correlated
  methods and double hybrids (P0), UHF (`-spin > 0`), a charged cell, the gradient (until G1, see below),
  ECP atoms, `-qm.ri j`, `-qm.exchange_method cosx`, `-qm.scf_stability`, triclinic cells. `-gpu cuda` runs on the CPU
  (counted fallback `qm_pbc`).

### Agreement with PySCF (ctest -L qm_periodic, reference.json from scripts/qm_periodic_pyscf_reference.py)

| case | cell (A) | n_bf | E curcuma (Eh) | E PySCF GDF (Eh) | difference |
|---|---|---|---|---|---|
| water_c6 | 6 cubic | 24 | -75.9783425587 | -75.978342558658 | -4.2e-11 |
| water_c8 | 8 cubic | 24 | -75.9684032264 | -75.968403226395 | -5.1e-12 |
| water_c12 | 12 cubic | 24 | -75.9631699053 | -75.963169905328 | 2.8e-11 |
| water_c8_cart (`-qm.cartesian_d true`) | 8 cubic | 25 | -75.9696588623 | -75.969658862359 | 5.9e-11 |
| water_dimer_ortho | 5.0 x 5.5 x 6.0 | 48 | -151.9674226458 | -151.967422645728 | -7.2e-11 |
| ammonia_ortho | 5.5 x 6.0 x 6.5 | 29 | -56.1700506051 | -56.170050605115 | 1.5e-11 |
| water_c6_super2 (2x2x2 of water_c6) | 12 cubic | 192 | -607.7104366080 | -607.710436607915 | -8.5e-11 |
| water_dimer_ortho, `-qm.pbc_omega 0.3` / `1.0` | | | same 10 digits | | -7.2e-11 |

Curcuma's total is E_elec + E_nn as printed with 10 decimals; the E_nn differ from PySCF by up to 8e-10 Eh (24
atoms: the Bohr constants, P1), the totals by <= 8.5e-11 Eh. Gate (1e-8 Eh) passed.

Kernel test `qm_periodic_kernels` (`test_qm_periodic.cpp`): vacuum S, T, V, (P|Q) of the own kernels vs qmint/qmri
<= 1.4e-14; Ewald E_nn and Madelung constant vs PySCF <= 6e-12; V, (P|Q), (P|ij) for omega 0.3/0.5/1.0 equal to
<= 7.8e-14; precision 1e-16 vs 1e-14 <= 7.3e-14; 1 vs 4 threads bitwise.

### Supercell convergence (physics, not an implementation check)

Water in the 6 A cell: E(1x1x1) = -75.978342558658, E(2x2x2)/8 = -75.963804575989 Eh (PySCF and curcuma agree on both,
table above): 1.45e-2 Eh per molecule. The Gamma-point energy of a 6 A cell is far from the k-converged limit (exchange
finite-size error with exxdiv ewald, Bloch dispersion); a 3x3x3 supercell was not run (curcuma's dense tensors would
need about 25 GB). Gamma-point results of small cells are therefore model numbers, not crystal energies.

### Cost (one machine, 8 threads, shared with another campaign: indicative only)

Setup (integrals + fit) with automatic omega: water 8 A 0.16 s, water dimer 5 x 5.5 x 6 A 2.2 s, water 2x2x2
supercell (192 functions, 904 aux) 11.3 s (98.5 s at omega 0.5: the reciprocal part grows with omega^3, the real-space
part with 1/omega^3). The SCF is cheap (supercell: 1 s for 10 J/K builds). Memory is dense: naux x n^2 for B plus
the cartesian j3c (n_cart^2 x n_aux_cart) during the setup, so the path is for small cells only.

### Bitwise gate (no cell)

`-sp` of water, methanol, ethene with hf and b3lyp, `-qm.ri off` and `jk`, 4 threads: the SCF iteration lines,
E_elec, E_nn and the energy are identical to the 2b93eb36 binary (12/12); `-dump_gradient` files of water and
methanol (hf, b3lyp; off, jk) md5-identical (8/8).

### Not implemented / not tested

- Not implemented: Kohn-Sham (needs the periodic XC grid), UHF, charged cells, the virial (gradient: G1), ECP atoms,
  triclinic cells, k-point sampling, exxdiv None/vcut, exact (non-DF) periodic J/K, GPU, MP2 and other correlated
  methods, D3/D4 dispersion with a cell, screening of the dense tensors (memory naux x n^2).
- Not tested: elements other than H, N, O; bases other than def2-SVP (diffuse sets may make S(k=0) singular: no
  canonical orthogonalisation is done beyond the engine's Loewdin step); cells smaller than 5 A edges or with atoms
  outside [0, L) (the lattice sums do not need wrapping, untested); more than 24 atoms; SCF convergence on metallic or
  small-gap cells; thread counts other than 1, 4 and 8.
- Known side issue (pre-existing, fixed in G1): `-md` exited 0 after a calculator error.
- Human production testing pending.

## G1 periodic RHF gradient (2026-11-28, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`qmpbc::buildGradient` (`qm_periodic.cpp`, called by `QMEngine::periodicGradient` from `Calculation(true)`): the
analytic derivative of the P2 energy, Eh/Bohr internally, Eh/Angstrom at `getGradient()`.

- dE/dR = sum Gamma (ij|P)' - sum M (P|Q)' + D (T' + V') - W S' - (m/2) (D S D) S' + E_nn', with W = D F D / 2 (F the
  SCF Fock matrix incl. the Madelung term), Gamma_P = c_P D - (D C^P D)/2, M = c c^T / 2 - <C^P, D C^Q D> / 4,
  c = (P|Q)^-1 (P|D), C^P = (P|Q)^-1 (Q|.) (from the stored fit matrix: (P|Q)^-1 = fit^T fit, exact for the Cholesky
  metric; with the eigen fallback it is the derivative of the truncated fit only if no eigenvalue is near the cut).
- Integral derivatives: derivative Hermite distributions (d/dA x_A^i = 2a x_A^(i+1) - i x_A^(i-1)) through the same
  erfc real-space kernels and Fourier transforms; every lattice-summed integral is invariant under a common
  translation, so the aux / nuclear centre derivative of each real-space block is minus the orbital-centre part, and
  in reciprocal space the aux and nuclear centres move by their phase factor (-iG); the G = 0 terms enter through S'.
  `ewaldGradient` for E_nn. Same image and G-vector sets as the energy; fixed per-shell accumulators (1 and 4 threads
  give the same `-dump_gradient` md5 on water 8 A).
- PySCF 2.14 has no reference: `pbc.scf.RHF(...).density_fit().nuc_grad_method()` raises "pbc-RHF must be computed
  with MultiGridNumInt2", the KRHF gradient with GDF raises NotImplementedError in `get_hcore`. The gate is the FD
  check of the assembled surface only.

### FD gate (ctest qm_periodic_fd_*, test_cases/qm_periodic/fd_qm_periodic.py)

`-sp -dump_gradient` against central differences of `-sp` energies (17 digits from the dump header), every Cartesian
coordinate, Angstrom displacements, cell fixed, SCF energy threshold 1e-12:

| case | h (A) | max abs(analytic - FD) (Eh/A) | sum of the gradient |
|---|---|---|---|
| water 8 A | 1e-3 / 5e-4 / 2.5e-4 | 9.6e-7 / 2.4e-7 / 6.0e-8 | 2e-15 |
| water 8 A, cartesian d | 2.5e-4 | 6.0e-8 | 2e-15 |
| ammonia 5.5 x 6.0 x 6.5 A | 2.5e-4 | 9.4e-8 | 1e-14 |
| water dimer 5.0 x 5.5 x 6.0 A | 2.5e-4 | 6.0e-8 | 2e-14 |

The deviation falls with h^2 (factor 4 per halving): it is the FD truncation, the analytic gradient is below it.
Gate (1e-6 Eh/A) passed.

### What it enables

- `-opt` with a cell (hf): water in the 8 A cell, 5 steps to -75.968662 Eh (registry geometry; default optimiser).
- `-md` with a cell: `QMMethod::hasPeriodicEnergy()` is true for periodic hf, so SimpleMD wraps molecules and drops 3
  DOF; 20 fs NVE water run without error (energy conservation not evaluated).
- Not available: the virial / cell gradient (`-compute_pressure`, barostats are refused: "no atomic virial for method
  hf"); `-hessian` analytic (the numerical Hessian from the periodic gradient was not tried).
- SimpleMD fix: a run stopped as unstable (calculator error or NaN) now ends with exit code 1 ("MD aborted ...",
  `executeSimpleMD` in `src/main.cpp`); before it printed "Simulation got unstable" and returned 0.

### Not tested (G1)

Elements other than H, N, O; more than 6 atoms in the FD gate (the 24-atom supercell gradient was not FD-checked);
the eigen-fallback metric; geometry optimisation to a tight minimum against an external reference (none exists);
MD energy drift.

## K1/K2 periodic Kohn-Sham: lda, pbe, b3lyp energy and gradient (2026-11-28, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **Grid** (`qmpbc::buildPeriodicGrid`): the atomic grids of the home atoms (radial x Lebedev of `-qm.grid`, as the
  molecular grid, no pruning) with a smooth local fuzzy-cell partition over all atom images:
  P_A(r) = g(|r - R_A|) prod_{B != A} [1 - g(|r - R_B|)(1 - s_AB)], s_AB Becke's cell function with the
  `-qm.grid_radii_adjust` size adjustment, g a quintic switch from 1 (14 Bohr) to 0 (18 Bohr). It is a partition of unity
  at every point and covariant under lattice translations, so summing the home-atom grids integrates a periodic function
  over one cell; points beyond 18 Bohr of their atom are dropped. It is NOT PySCF's `BeckeGrids` (PySCF folds the
  atomic grids of image atoms into the cell and partitions over the atoms that have points there); the switch makes
  the weights smooth, so the grid response is exact. Only `-qm.grid_partition becke`.
- **AO values**: `qmpbc::blochEvaluator` builds an `AOEvaluator` over the image shells that reach a point (the
  evaluator's own cut a_min r^2 > 80) with a stacked transform, so every active function is its Gamma-point Bloch sum;
  the existing `qmxc::buildVxc`, `buildXCGradient` and the KS SCF run unchanged on it (AO screening and the device XC
  are off with a cell). J (and K for B3LYP, scaled by a_x, Madelung term included) from the periodic RI of P2.
- **Gradient**: `buildGradient` with the exchange share kx = a_x, plus the XC basis and point parts of
  `qmxc::buildXCGradient` on the Bloch AOs and `qmpbc::periodicWeightGradient` (derivative of the switched partition,
  every image moves with its home atom, points with their owner).
- `CURCUMA_QM_PBC_GRID_DUMP=<file>` writes the grid (x y z w, Bohr) for the PySCF comparison.

### Agreement with PySCF on the same grid (ctest qm_periodic_ks_*, reference_ks.json, scripts/qm_periodic_ks_pyscf_reference.py)

PySCF `pbc.dft.RKS(...).density_fit()` with curcuma's JKFIT, exxdiv ewald, and curcuma's grid points/weights set into
a `BeckeGrids` object (PySCF rebuilds a grid object inside `kernel()` unless its `build`/`reset` are disabled; the
script does that). xc strings as the molecular tests (LDA_X,LDA_C_VWN; GGA_X_PBE,GGA_C_PBE; HYB_GGA_XC_B3LYP5), grid sg1.

| case | points | E curcuma (Eh) | E PySCF (Eh) | difference |
|---|---|---|---|---|
| water 8 A, lda | 29100 | -75.7955038272 | -75.795503827253 | 5.3e-11 |
| water 8 A, pbe | 29100 | -76.2722956156 | -76.272295615684 | 8.4e-11 |
| water 8 A, b3lyp | 29100 | -76.3227293043 | -76.322729304320 | 2.0e-11 |
| ammonia 5.5 x 6.0 x 6.5 A, pbe | 38800 | -56.4315237550 | -56.431523755000 | -2.8e-14 |
| water dimer 5.0 x 5.5 x 6.0 A, b3lyp | 58200 | -152.6550983022 | -152.655098302150 | -5.0e-11 |

The grid integrates 9.9999974 electrons for water (sg1): its accuracy is that of a molecular sg1 grid; grid
convergence of the periodic energies was not studied.

### FD gate of the KS gradient (grid response on, 2.5e-4 A)

| case | max abs(analytic - FD) (Eh/A) |
|---|---|
| water 8 A, pbe | 5.9e-8 |
| water 8 A, b3lyp | 5.8e-8 |
| ammonia, lda | 9.5e-8 |
| water dimer, b3lyp | 5.9e-8 |

Same h^2-limited level as the HF gate (G1). Gate passed.

### Not implemented / not tested (K)

Meta-GGAs (tpss, scan) and the `-d4` names refuse a cell; `-qm.grid_partition stratmann`; the device XC; AO
screening; grid convergence; elements other than H, N, O; `-qm.grid_response false` (then the gradient is not the
derivative of the energy, as in vacuum).

## U1 periodic open shell (UHF/UKS) and charged cells (2026-11-29, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `buildJKSpin` with a cell: periodic RI J of Pa + Pb, K per spin from `periodicBuildJK` (each with its Madelung
  term, as PySCF adds `madelung S P_s S` per spin); `runUSCF` keeps full builds (no incremental direct path).
- Gradient: `buildGradient` with the spin densities, exchange terms through X(A) = sum_s Ds A Ds (closed shell:
  D A D / 2), W = sum_s sum_occ eps c c^T; UKS adds `qmxc::buildXCGradientSpin` on the Bloch AOs and the periodic
  weight derivative of the total energy density.
- Charged cells: `-qm.pbc_charged refuse` (default, error) | `background`: the convention already in every Coulomb term
  (G = 0 dropped = uniform neutralising background; Ewald E_nn with -pi Q^2 / (2 eta^2 V)), as PySCF. No Makov-Payne or
  other finite-size correction: the energy of a charged cell converges slowly with the cell size.

### Agreement with PySCF (ctest qm_periodic_ks_amidogen_*, qm_periodic_ks_hydronium_*)

| case | E curcuma (Eh) | E PySCF (Eh) | difference | <S^2> curcuma / PySCF |
|---|---|---|---|---|
| NH2 (-spin 1) 8 A, UHF | -55.5256484293 | -55.525648429335 | 3.5e-11 | 0.757742 / 0.757742 |
| NH2 8 A, UKS-PBE (same grid) | -55.7559752887 | -55.755975288687 | -1.3e-11 | |
| NH2 8 A, UKS-B3LYP (same grid) | -55.7997558301 | -55.799755830092 | -7.7e-12 | 0.752725 / 0.752725 |
| H3O+ 8 A, RHF, background | -76.3518166727 | -76.351816672732 | 3.2e-11 | |

OH (2Pi) was tried first and dropped: PySCF's UHF drifts along the degenerate pi pair (|g| 1.3e-6 after 300
cycles, energy still moving by 9e-13 per cycle), so it is no reference.

### FD gate (2.5e-4 A, ctest qm_periodic_fd_amidogen_*, qm_periodic_fd_hydronium_*)

| case | max abs(analytic - FD) (Eh/A) | sum of the gradient |
|---|---|---|
| NH2 8 A, UHF | 4.2e-8 | 2e-15 |
| NH2 8 A, UKS-PBE | 4.1e-8 | 4e-15 |
| NH2 8 A, UKS-B3LYP | 4.1e-8 | 1e-14 |
| H3O+ 8 A, RHF, background | 1.2e-7 | 1e-14 |

Gate (1e-6 Eh/A) passed; ctest runs the UHF, UKS-PBE and H3O+ gates (B3LYP once by hand).

### Memory incident (Nov 28, 2026): PySCF reference for the charged cell

The first uncapped run of `scripts/qm_periodic_ks_pyscf_reference.py` with the charged H3O+ cell (8 A, def2-SVP,
all electron) reached a 245 GB resident set and the kernel OOM killer ended the whole tmux session, including other
agents. Cause, located afterwards under a cap: the SCF itself converges (H3O+ at 6 A: 0.8 s); the memory goes into
PySCF's `SCF._finalize -> makov_payne_correction`, which PySCF runs for every charged cell and which evaluates the
density on a uniform grid with the plane-wave cutoff of the all-electron basis (O 1s exponent 2266 Bohr^-2). At 6 A it
still exceeded an 8 GB cap. The script now disables that post-analysis (it is printed only, not part of the energy;
peak 0.4 GB afterwards) and every run of it is wrapped in
`systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0`. Rule for further references: cap every PySCF or
large curcuma run, estimate the dense tensors first (curcuma: naux x n^2 x 8 B for B plus n_cart^2 x n_aux_cart x 8 B
during the setup), small cells first.

### Bitwise gate (no cell, U1)

Against the 2b93eb36 binary: closed-shell hf/b3lyp SCF lines 12/12 and `-dump_gradient` 8/8 identical (as before);
open-shell molecular runs (NH2 and CH3 radical, `-spin 1`, hf/pbe/b3lyp, `-qm.ri off|jk`): `-dump_gradient` (energy to 17
digits and gradient) md5-identical 12/12.

### Not implemented / not tested (U1)

ROHF; open-shell meta-GGA and double hybrids (refused as without a cell); charged cells with Kohn-Sham were not
compared with PySCF (only charged RHF); spin contamination beyond comparing <S^2>; charged-cell convergence with the
cell size; open-shell -opt/-md runs (only the FD gate).

## V1 virial, pressure and barostats (2026-11-29, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`QMEngine::periodicVirial` gives Xi = -dE/d eps for the diagonal strains of the orthorhombic cell (the off-diagonal
elements are 0 = not computed: a shear makes the cell triclinic, which the integrals refuse). Method, **semi-numerical**:
the SCF energy is stationary in the orbitals under the orthonormality constraint, so
dE/d eps = dE/d eps|_(D fixed in the AO basis) - Tr(W dS/d eps); the first term is the central difference of E[D] with
every integral rebuilt at eps = +-h (`-qm.pbc_virial_step`, default 1e-4): S, T, V, the RI tensor and metric, E_nn,
the Madelung constant, the periodic XC grid with its images and the Bloch AO values; W as in the gradient. Six extra
integral builds per call (water dimer cell: about 13 s of the 20 s of an NPT step at 8 threads). An analytic strain
derivative was not written: it would be a second copy of `buildGradient` with lattice-vector derivatives of every
kernel; the semi-numerical form uses `buildSystem` as it is and its error falls with h^2.

- `-qm.pbc_virial true` computes and prints it after the SCF; `-compute_pressure` and `-barostat berendsen|crescale`
  ask for it through `EnergyCalculator::setWantVirial` and change the cell through `setUnitCell` -> `QMMethod::updateCell`
  (dynamic_cast on the core class `QMMethod`, the plugin ABI is unchanged). Meta-GGAs have no virial (refused).

### Cell-scaling FD gate (test_cases/qm_periodic/fd_virial_qm_periodic.py, ctest qm_periodic_virial_*)

Each axis strained by (1 +- 2e-4) (cell edge and every coordinate of that axis), SCF energies at 17 digits, and the
isotropic strain (all axes, compared with -trace(Xi)):

| case | max abs(FD + Xi) (Eh) | of which isotropic |
|---|---|---|
| water 8 A, HF | 1.6e-7 | 1.6e-7 (axes <= 3.6e-8) |
| water dimer 5.0 x 5.5 x 6.0 A, HF | 3.9e-7 | 3.9e-7 |
| water 8 A, B3LYP | 1.6e-7 | 1.6e-7 |
| ammonia, PBE | 2.2e-7 | 2.2e-7 |
| NH2, UHF | 1.5e-7 | 1.5e-7 |
| NH2, UKS-B3LYP | 1.5e-7 | 1.5e-7 |
| H3O+, RHF, background | 2.2e-7 | 2.2e-7 |

Gate (1e-6 Eh) passed. The isotropic difference is the largest because the isotropic FD carries the cross terms of
all three axes at O(h^2) (FD side; the per-axis differences are 4e-8 and less on water).

### NPT smoke runs (Berendsen, tau_p 50 fs, pcoupl every 10 steps, dt 0.5 fs, 5 fs, water dimer cell, 8 threads)

| method | wall | P range (bar) | V 0 -> 5 fs (A^3) |
|---|---|---|---|
| HF | 209 s | -6170 .. 16074 | 165.000 -> 164.141 |
| B3LYP | 547 s | 2783 .. 19443 | 165.000 -> 167.066 |

Runs without error; two molecules in 165 A^3 give the large instantaneous pressures of a tiny cell, no physics is
claimed. ctest `qm_periodic_npt_smoke_{hf,b3lyp}`: 2 fs of water in the 8 A cell with pcoupl every step, exit 0 and a
moving volume.

### Not tested (V1)

Off-diagonal virial (not computed); crescale beyond the smoke test; NPT equilibration or density of a real water box
(cost: about 7 integral builds per step); the virial of a charged cell carries no finite-size correction; the
virial-step error above h = 1e-4 was not mapped.

## T1 packed, block-built tensors (2026-11-29, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`-qm.pbc_storage auto|dense|packed` (`qmpbc::buildSystemPacked`, `buildJKPacked`, packed branch of `buildGradient`):

- The 3-index tensor is built per shell pair (a >= b): real-space erfc part over that pair's images, reciprocal part
  from the aux Fourier transforms cached for all G, G = 0 term; then active basis, aux transform and fit, scattered
  into the packed lower triangle. The cartesian j3c, its active copy and the dense B of the old path never exist; the
  pair distributions are built per block (not stored).
- Column compaction: columns of shell pairs that have no lattice image within the overlap reach are not stored
  (`System::col`, -1 = zero); exact, the screen is the one the pair loop already used.
- Gradient: C^P, Z^P, Gamma and the aux-index Gamma in the packed layout, Gamma rows of one home shell rebuilt per shell
  (`gammaRows`), all G at once; the dense path runs the same restructured loop (one parallel loop per home shell: S/T',
  real space and reciprocal space; the pair images are built there, not stored).
- `auto` keeps dense when the estimated dense setup peak (8 (n_cart^2 n_aux_cart + n_aux_cart n^2 + 2 n_aux n^2) B)
  is below `-qm.ri_max_memory_mb` (default: MemAvailable minus max(8 GB, 15 %)), else packed. NOTE: this limit is
  the machine's, not a cgroup cap; under `systemd-run -p MemoryMax` pass `-qm.pbc_storage packed` or a matching
  `-qm.ri_max_memory_mb`.

### Exactness against the dense path

| case | dE packed - dense (Eh) | max abs(dgrad) (Eh/A) |
|---|---|---|
| water dimer 5.0 x 5.5 x 6.0 A, HF | -4.8e-13 | 7.2e-13 |
| water dimer, B3LYP | -3.7e-13 | 6.3e-13 |
| 2x2x2 water supercell (24 atoms), HF | 8.0e-13 | 8.3e-13 |

Well below the 1e-8 Eh/atom target; packed also matches PySCF and the FD gate (ctest `qm_periodic_packed_*`).

### Size and memory (16 threads, `systemd-run -p MemoryMax=48G`; other agents' jobs possible, times indicative)

| system | n | naux | dense estimate | packed B | peak RSS | wall (energy) | wall (energy + gradient) |
|---|---|---|---|---|---|---|---|
| 2x2x2 water (24 atoms, 12 A) | 192 | 904 | 1.2 GB | 58 MB (1944 of 4656 blocks without an image) | 1.73 GB | | 8.8 s (dense: 20.7 s, 1.97 GB) |
| 3x3x3 water (81 atoms, 18 A) | 648 | 3051 | 45.7 GB | 1.35 GB (31698 of 52650 blocks not stored) | 2.65 GB / 11.6 GB with gradient | 133 s (setup 83 s) | 315 s (gradient 167 s) |

3x3x3 water, HF/def2-SVP: E = -2050.98287782 Eh (-75.96232881 per molecule). The dense path was not run for 3x3x3
(estimate 46 GB plus the gradient copies, over the 48 GB cap). Reference by Bloch equivalence: PySCF `KRHF` of the 6 A
cell on a Gamma-centred 3x3x3 k-mesh (GDF, same aux, exxdiv ewald; 30 s, 1.2 GB) gives -75.9623288080 Eh per cell, the
packed 3x3x3 supercell -75.96232880815 per molecule: agreement to 1e-10 Eh (also 2x2x2: KRHF -75.9638045759, supercell
-75.963804575989).

### Not tested (T1)

Packed with cartesian d (`-qm.cartesian_d true`), with the eigen-fallback metric, with f/g shells; packed virial beyond
the code path (the virial builds packed systems when the SCF system is packed); systems above 81 atoms; the K build per
SCF iteration is still naux x n^3 (no screening of the exchange): the next cost limit.

## M1 periodic meta-GGAs tpss, scan (2026-11-29, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

No new kernel: the molecular meta-GGA paths (`buildVxcMeta`, `buildXCGradientMeta`, AO derivatives to order 2 for tau
and its gradient) run unchanged on the periodic grid and the Bloch AO evaluator; tau is a sum over the same Bloch sums,
so the image sum of the AO derivatives is already inside the evaluator. The refusals of tpss/scan with a cell were
lifted (closed shell only, as without a cell; the -d4 names still refuse a cell).

| case | grid | E curcuma (Eh) | E PySCF same grid (Eh) | difference | gradient FD (Eh/A) | virial FD (Eh) |
|---|---|---|---|---|---|---|
| water 8 A, TPSS | sg1 | -76.3603283382 | -76.360328338287 | 8.7e-11 | 5.8e-8 | 1.6e-7 |
| water 8 A, SCAN | 75x302 | -76.3268212710 | -76.326821271083 | 8.3e-11 | 5.4e-8 | 1.5e-7 |
| ammonia, TPSS | sg1 | -56.5112599154 | -56.511259915319 | -8.1e-11 | 9.3e-8 | 2.2e-7 |

PySCF xc `MGGA_X_TPSS,MGGA_C_TPSS` / `MGGA_X_SCAN,MGGA_C_SCAN`. Not tested: open-shell meta-GGA (refused), SCAN on
coarse grids (SCAN needs fine grids, molecular WP11), tau of image functions far outside the cell beyond these cells.
