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
finite-size error with exxdiv ewald, Bloch dispersion). Gamma-point results of small cells are therefore model
numbers, not crystal energies; 3x3x3 (T1) and the k-mesh convergence with extrapolation are in section K.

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

## K physical numbers: grid and k-point convergence (2026-11-29, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

A study, no new code. Scripts in the session scratchpad (not in the repository): curcuma runs with
`-qm.scf_threshold 1e-9`, PySCF 2.14.0 `KRHF`/`KRKS` with GDF (curcuma's def2-universal-JKFIT), exxdiv ewald, def2-SVP,
every PySCF run under `systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0` (peak RSS <= 3.9 GB).

### (a) Grid convergence of the periodic KS energy

Energy error per atom (Eh) against 150 x 974 (unpruned, Becke partition, Treutler radial grid), the periodic cell
(water 8 A, ammonia orthorhombic cell of `reference_ks.json`) next to the same geometry without a cell:

| system | method | sg0 | sg1 | sg2 | sg3 | 99x974 | E(150x974) (Eh) |
|---|---|---|---|---|---|---|---|
| water 8 A, cell | pbe | -1.9e-04 | 8.3e-07 | -5.5e-08 | -4.3e-09 | 6.7e-11 | -76.2722981070 |
| water, no cell | pbe | -1.9e-04 | 8.3e-07 | -5.5e-08 | -4.3e-09 | 6.7e-11 | -76.2719707008 |
| water 8 A, cell | b3lyp | -5.9e-05 | 6.7e-07 | -5.9e-08 | -2.6e-09 | -1.0e-10 | -76.3227313210 |
| water, no cell | b3lyp | -5.9e-05 | 6.7e-07 | -6.0e-08 | -2.4e-09 | 1.0e-10 | -76.3209754280 |
| water 8 A, cell | scan | 1.7e-03 | -7.0e-04 | 2.9e-04 | 5.6e-06 | 6.0e-06 | -76.3276998053 |
| water, no cell | scan | 1.7e-03 | -7.0e-04 | 2.9e-04 | 5.5e-06 | 5.9e-06 | -76.3273507691 |
| ammonia, cell | pbe | 9.6e-05 | 1.1e-06 | 8.3e-09 | 4.0e-10 | 1.0e-09 | -56.4315282690 |
| ammonia, no cell | pbe | 9.5e-05 | 1.1e-06 | 1.8e-09 | -1.1e-09 | 2.5e-11 | -56.4325773020 |
| ammonia, cell | b3lyp | 1.9e-05 | 8.6e-07 | 2.2e-08 | 4.5e-09 | 6.5e-09 | -56.4762198498 |
| ammonia, no cell | b3lyp | 1.9e-05 | 8.5e-07 | 1.2e-08 | -8.8e-10 | 0.0 | -56.4728062918 |
| ammonia, cell | scan | -1.2e-03 | -2.8e-04 | -1.6e-04 | 2.0e-05 | 2.1e-05 | -56.4783663241 |
| ammonia, no cell | scan | -1.2e-03 | -2.8e-04 | -1.6e-04 | 2.0e-05 | 2.1e-05 | -56.4792903529 |

Points (water / ammonia cell): sg0 11730 / 15640, sg1 29100 / 38800, sg2 67950 / 90600, sg3 175230 / 233640,
99x974 289278 / 385704, 150x974 438300 / 584400. Findings:

- The periodic partition (home grids, quintic switch over images) adds no grid error of its own: the cell and no-cell
  errors agree to 1e-8 Eh/atom for pbe/b3lyp on every grid. The cell minus no-cell difference (-3.3e-4 Eh for water
  pbe) is the physical image interaction, constant from sg1 on.
- pbe/b3lyp: sg1 gives about 1e-6 Eh/atom, sg2 1e-7, sg3 1e-8 (energy). SCAN: not converged below sg3 (2e-5 Eh/atom
  even between 99x974 and 150x974, radial), as for molecules (WP11); use at least sg3 and quote the radial grid.
- Sum of weights minus cell volume (water): 87.8 (sg0), 14.2 (sg1), 11.0 (sg2), 1.4 (sg3), -0.01 (99x974), 0.12
  (150x974) Bohr^3 of 3455 Bohr^3; it integrates the volume, not the density, and does not show in the energy.
- Euler-Maclaurin radial grid (water pbe, cell): sg1 8.4e-7, sg2 -6.6e-8, sg3 -5.8e-9 Eh/atom against its own
  150x974 (-76.2722981068, 2e-10 from Treutler); same convergence.
- `-qm.grid_partition stratmann` is refused with a cell (only becke is implemented for the periodic grid).

### (b) k-point convergence: Gamma supercells and k-meshes

Bloch equivalence (a Gamma-centred n x n x n k-mesh of the cell equals the Gamma point of the n x n x n supercell)
was checked between curcuma supercells and PySCF k-meshes: water 6 A n = 2, 3 (<= 1e-10 Eh, T1) and methane 5 A
n = 2 (-40.17495851083 vs -40.1749585108) and n = 3 (curcuma 135 atoms packed, -40.1709479794 vs -40.1709479793,
7e-11 Eh; 1224 s on 8 threads, 9.25 GB peak). So the k-mesh numbers below are also curcuma's supercell numbers.

Cells: water in a 6 A cube (0.14 g/cm3), methane in a 5 A cube (C-H 1.0896 A, 0.21 g/cm3), one molecule per cell;
model cells for convergence, not crystal structures. E per molecule (Eh):

| cell, method | n = 1 | n = 2 | n = 3 | n = 4 | E(inf) | error n = 1 / 2 / 3 / 4 |
|---|---|---|---|---|---|---|
| water, HF | -75.9783425587 | -75.9638045759 | -75.9623288080 | -75.9619696353 | -75.9617075 | -1.7e-2 / -2.1e-3 / -6.2e-4 / -2.6e-4 |
| methane, HF | -40.2055494228 | -40.1749585108 | -40.1709479793 | -40.1699583705 | -40.169236 (2e-5) | -3.6e-2 / -5.7e-3 / -1.7e-3 / -7.2e-4 |
| water, B3LYP | -76.3619741026 | -76.3592134856 | -76.3589156782 | -76.3588431495 | -76.3587902 | -3.2e-3 / -4.2e-4 / -1.3e-4 / -5.3e-5 |
| water, PBE | -76.2724205117 | -76.2726271982 | -76.2726273445 | -76.2726273451 | -76.2726273451 | 2.1e-4 / 1.5e-7 / 6e-10 / 0 |
| methane, PBE | -40.4062432979 | -40.4149181737 | -40.4149848646 | -40.4149854596 | -40.414985460 | 8.6e-3 / 6.7e-5 / 6e-7 / 0 |

(KS rows: PySCF's own Becke grid level 3, so the KS energies are not curcuma's grid; only the k dependence is used.)

- Semilocal DFT converges exponentially with n (density matrix of an insulator): n = 2 to 1e-4 Eh, n = 3 to 1e-6 Eh.
- With exact exchange (exxdiv ewald) the residual is algebraic, E(n) - E(inf) = A / n^3 = A / N_k: the ratio
  (E2 - E3)/(E3 - E4) is 4.108 for water HF (n^-3 gives 4.108), 4.053 for methane HF, 4.106 for water B3LYP. The
  B3LYP error is 0.19 of the HF error: the exchange share (0.20). Gamma energies lie below the limit.
- Extrapolation E(inf) = E3 + (E3 - E2) * 27^-1/(8^-1 - 27^-1) from n = 2 and 3 alone reproduces the 3-4 extrapolation
  to 1e-7 Eh (water HF), 6e-8 (water B3LYP) and 2.3e-5 Eh (methane HF; a free exponent fit gives p = 2.96 and moves
  E(inf) by 1.4e-5). Error estimate of E(inf) per molecule: 1e-7 (water) to 2e-5 Eh (methane).

### Feasibility of true k-point sampling and recommendation (not implemented)

What it would take on top of the Gamma code: complex Bloch sums of S, T, V and the 3-index tensor per k pair (phase
e^{ik.T} on the existing image sums, G -> G + k - k' in the reciprocal part, one fit metric per q = k - k'), a
complex SCF loop per k (Hermitian eigenproblems, DIIS, shared occupation; insulators only, metals need smearing), the
exxdiv term unchanged, complex Bloch AOs on the grid for KS (cost x N_k), and then the complex gradient and virial.
None of the real-matrix SCF code (`qm_scf.cpp`, `qm_uscf.cpp`) carries over; it is a separate loop like the UHF one.
Rough size: energy HF+KS comparable to P2 + K1 together, the gradient about as much again. Exact gate available:
own k-mesh vs own Gamma supercell to 1e-10 Eh, plus PySCF KRHF/KRKS.

Cost per SCF for N_k = n^3: k-points need N_k^2 naux n_bf^2 complex numbers and N_k^2 naux n_bf^3 for K; the Gamma
supercell needs (packed, column compaction) about N_k^2 naux n_bf^2 real numbers but N_k^4 naux n_bf^3 for the
unscreened K. Measured at n = 3: curcuma packed supercell 133 s / 2.65 GB (water, 16 threads), 1224 s / 9.25 GB
(methane, 8 threads), PySCF KRHF 35 s / 1.2 GB and 54 s / 1.5 GB (8 threads, other loads possible).

Recommendation (for the operator to decide): do not implement k-points now. For the systems this code targets
(molecular crystals and liquid boxes, insulators) semilocal DFT is converged at n = 2-3 supercells and HF/hybrids
are extrapolated from n = 2, 3 to 1e-7-2e-5 Eh per molecule with the A/N_k law shown above; a molecular-crystal unit
cell of 10-15 A with Z = 4 is already near n = 2-3 of these model cells. The next cost limit is the unscreened K build
of large supercells (N_k^4), so screening the exchange (T1 "not tested") gives more per effort. k-points pay off for
small dense cells (covalent solids, few atoms per cell), band structures and metals; if those become a goal,
implement energy-only KRHF/KRKS for insulators first, with the supercell-equivalence gate.

## S1 factorised, screened exchange for large supercells (2026-11-30, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`-qm.pbc_k_screen <t>` (default 0 = off, the previous per-aux-function loop unchanged): `qmpbc::buildKFactorised`.

- P = L L^T by a pivoted Cholesky decomposition (`qmpbc::pivotedCholesky`, stop at 1e-14 max P_ii, check
  max|P - L L^T| <= 1e-10 max P_ii; an indefinite P falls back to the old loop with a warning). An SCF density has rank
  n_occ (per spin), so K = sum_Q (B^Q L)(B^Q L)^T costs about 3 n^2 n_occ per aux function instead of 2 n^3.
- Y(mu, Q, k) = sum_nu B^Q_{mu nu} L_{nu k} is built from the stored packed columns only (column compaction of T1) for
  a chunk of aux functions (Y about 32 MB), then K += Y Y^T in fixed 64-row blocks (thread-count independent sums).
- Screening with t: L entries below t are set to zero, a shell block (a, b) is skipped when max_Q|B_ab| max|L_b| < t
  (`System::bmax`, computed once after the tensor build).
- Gradient: the exchange contractions Z^P = X(C^P) use the same factorisation, W_s^P = L_s^T C^P L_s, and the exchange
  part of M becomes Wm Wm^T (naux^2 sum r_s^2 instead of naux^2 n_col, no scaled copy of C); Gamma is formed in place.
  No screening in the gradient (only the factorisation). The virial rebuilds with the same setting.
- `-qm.pbc_k_screen > 0` selects the packed storage (with `-qm.pbc_storage dense` it is an error).

### Accuracy (HF/def2-SVP, 16 threads, `systemd-run -p MemoryMax=48G`; raw logs in the session scratchpad `s1/camp`)

Against the unscreened packed build of the same binary:

| system | t | E (Eh) | dE (Eh) | max dgrad (Eh/A) | SCF iterations |
|---|---|---|---|---|---|
| 3x3x3 water (81 atoms) | 0 | -2050.9828778235 | | | 15 |
| | 1e-12 | -2050.9828778235 | < 1e-10 | | 15 |
| | 1e-10 | -2050.9828778235 | -4.5e-13 | 8.5e-11 | 15 |
| | 1e-8 | -2050.9828778240 | -5e-10 | | 77 |
| | 1e-6 | not converged (100) | | | |
| | 1e-4 | -2050.9828667895 | 1.1e-5 (1.4e-7/atom) | | 17 |
| 3x3x3 methane (135 atoms) | 0 | -1084.6155954430 | | | 13 |
| | 1e-10 | -1084.6155954430 | -6.6e-12 | 3.4e-11 | 12 |
| | 1e-8 | -1084.6155954396 | 3.4e-9 | | 17 |
| | 1e-6 | not converged (100) | | | |
| 2x2x2 water (24 atoms, 8 threads, load from other jobs) | 1e-12, 1e-10 | -607.7104366080 | < 1e-10 | | 14 |
| | 1e-8 | -607.7104366081 | -1e-10 | | 14 |
| | 1e-6 | -607.7104364617 | 1.5e-7 | | 14 |
| | 1e-4 | -607.7104334288 | 3.2e-6 | | 15 |

The truncation of L and the block skip make K a discontinuous function of P: from t = 1e-8 on the SCF needs many more
iterations or does not converge. Use t = 1e-10: the energy and gradient equal the unscreened build to 1e-10 Eh and
1e-10 Eh/A; the gain at this size comes from the factorisation, not from the screening.

Gates with t = 1e-10 (ctest `qm_periodic_kscreen_*`): 2x2x2 water vs PySCF -8.5e-11 Eh; amidogen UB3LYP vs PySCF
-7.7e-12 Eh (<S^2> 0.752725 = PySCF); gradient FD water dimer 6.2e-8, water B3LYP 5.8e-8, amidogen UHF 4.2e-8 Eh/A
(gate 1e-6); virial FD water HF 1.6e-7, amidogen UHF 1.5e-7 Eh (gate 1e-6).

### Time and memory (runs without overlapping foreign load, sampler every 5 s; one machine, n = 1 per entry)

| system | quantity | t = 0 | t = 1e-10 |
|---|---|---|---|
| 3x3x3 water (n 648, naux 3051, r 135) | J/K, 16 builds | 79.8 s | 19.2 s |
| | energy wall (setup 82 s) | 163.2 s | 104.3 s |
| | energy + gradient wall | 329.8 s | 257.3 s |
| | gradient (of which densities/Gamma/M) | 166.6 s (33.6 s) | 153.5 s (20.6 s) |
| | peak RSS energy / energy + gradient | 2.64 / 11.74 GB | 2.64 / 11.48 GB |
| 3x3x3 methane (n 918, naux 3969, r 135) | J/K, 13 / 12-13 builds | 239.5 s | 49.6 s |
| | energy wall (setup 568-586 s) | 828.2 s | 620.4 s |
| | energy + gradient wall | 1586.2 s | 1269.6 s |
| | gradient (of which densities/Gamma/M) | 737.8 s (220.6 s) | 633.4 s (113.9 s) |
| | peak RSS energy / energy + gradient | 9.31 / 29.98 GB | 9.32 / 28.48 GB |

The exchange build is 4.2x (water) and 4.8x (methane) faster; the whole run 1.3-1.6x, because the tensor setup
(per-block aux fit, `out.fit * J3b`, naux^2 per stored block) and the real/reciprocal-space part of the gradient now
dominate. Memory is unchanged: B and the gradient's Cfit/Gamma copies set the peak, not K. K still scales as
naux n^2 r (cubic in the supercell size): a local exchange (localised L and sparse Y) would need cells larger than
3x3x3 of these model cells, where the overlap reach is a small part of the cell; at 18-15 A the support of B^Q L
covers most of the cell.

Threads: 2x2x2 water, t = 1e-10, 1 / 4 / 8 threads: SCF iteration lines and -dump_gradient file md5-identical.

### Not tested (S1)

Supercells above 135 atoms; KS hybrids other than B3LYP and UHF/UKS on supercells (only the small-cell gates);
densities from damping or level shifts (fallback on an indefinite
P is implemented, never triggered in the tests); `-opt`/`-md` with the screening.

## S2 faster packed tensor setup (2026-12-02, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Packed path only (`buildSystemPacked`, used with `-qm.pbc_storage packed`, by `auto` for large cells and by
`-qm.pbc_k_screen`); the dense path is unchanged. Profile hook: `CURCUMA_QM_PBC_PROFILE=1` at verbosity >= 2 prints
the wall time of the setup phases and the thread-summed time of the parts of the block loop (timers only).

### Profile before the change (3x3x3, HF/def2-SVP, packed, 16 threads)

| phase (wall ms) | water 81 atoms | methane 135 atoms |
|---|---|---|
| (P\|Q) metric integrals | 3236 | 5826 |
| metric Cholesky + L^-1 | 2617 | 5511 |
| 3-index blocks | 79471 | 573370 |
| setup total | 85685 | 586031 |

| block loop part (thread-summed) | water | methane |
|---|---|---|
| reciprocal GEMM C += (w rp) ra^T + G=0 | 56.9 % | 53.9 % |
| cartesian -> active and aux transform | 20.1 % | 21.6 % |
| fit B = L^-1 J3 | 16.1 % | 18.1 % |
| real-space (ij\|P) erfc | 4.8 % | 4.7 % |
| pair Fourier transforms | 1.9 % | 1.5 % |
| nuclear erfc, pair images, store | < 0.4 % | < 0.4 % |

Per block (shell pair a >= b) the aux-sized matrices (ra: n_aux,cart x 2 n_G, L^-1) were streamed for a few rows each.

### Change

- Reciprocal part and G = 0 term directly in the fitted aux basis: A_rec = L^-1 Qa^T ra and f_0 = L^-1 Qa^T q once,
  then B_rec = A_rec (T rp_w)^T and B_0 = -g0 f_0 (T s)^T, T the cartesian -> active transform of the pair.
- Real-space part: J3 = Qa^T (T C)^T per aux shell (block diagonal Qa), fit with L^-1 as a lower-triangular factor.
- The blocks of one shell row are collected in batches of 512 active pair columns; per batch two GEMMs
  (B = A_rec RP^T + L^-1 J3 - g0 f_0 s^T). The batch layout depends only on the basis, not on the thread count.
- (P|Q) GEMM, L^-1 (triangular solve) and A_rec in fixed 128-column chunks on the OpenMP threads.
- A first version (fitted reciprocal part per block, real-space aux columns gathered per block) was slower (water setup
  313 s) and was replaced; an Ewald-omega scan was not completed (rebuilt binary during the scan) and not used.

### Result (energy + gradient, `-qm.pbc_k_screen 1e-10`, 16 threads, no foreign load, `timeout`, MemoryMax 48G)

| | water old (0bef66b8) | water new | methane old | methane new |
|---|---|---|---|---|
| setup | 83.4 s | 12.7 s | 584.2 s | 68.6 s |
| run wall | 257.3 s | 186.3 s | 1269.6 s | 751.5 s |
| peak RSS | 11.36 GB | 11.76 GB | 28.48 GB | 28.58 GB |
| dE new - old | | -1.8e-12 Eh | | 4.5e-13 Eh |
| max dgradient | | 6.3e-11 Eh/A | | 3.2e-11 Eh/A |

Setup 6.6x (water) and 8.5x (methane) faster. New profile: water blocks 8.9 s, metric 2.3 s (Cholesky, sequential),
(P|Q) 0.65 s; inside the blocks real-space erfc 36 %, reciprocal GEMM 35 %, pair Fourier transforms 15 %, fit 6 %,
store 5 % (methane: store 19 %). The gradient (153 s water, 630 s methane) now dominates a run with forces; it was not
changed. Peak memory +0.4 GB (water: batch buffers, A_rec n_aux x 2 n_G).

Gates and the no-cell md5 gate: see the changelog line; not tested: cartesian d, f/g shells and the eigen-fallback
metric (general GEMM instead of the triangular one) in the new packed setup; systems above 135 atoms.

## G2 faster periodic gradient (2026-12-02, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

`buildGradient`, dense and packed storage. Profile hook as S2 (`CURCUMA_QM_PBC_PROFILE=1`, verbosity >= 2).

### Profile before the change (3x3x3, HF/def2-SVP, packed, `-qm.pbc_k_screen 1e-10`, 16 threads)

| part (wall) | water 81 atoms | methane 135 atoms |
|---|---|---|
| before the shell loop (densities/Gamma/M 21 / 114 s, Qaux Zk, tables) | 40.6 s | 232.8 s |
| shell loop | 114.4 s | 393.6 s |
| 2-centre real / reciprocal | 0.3 / 3.3 s | 0.4 / 5.9 s |
| gradient total | 158.5 s | 632.8 s |

| shell loop part (thread-summed) | water | methane |
|---|---|---|
| aux/nuclear phases R = Ga^T rp | 40.0 % | 28.7 % |
| field Fp = Ga ra | 35.4 % | 25.4 % |
| real-space 3-centre derivatives | 14.8 % | 30.8 % |
| pair Fourier transforms + contraction | 7.6 % | 12.1 % |
| gamma rows, nuclear, S/T', pair dists | 2.3 % | 3.0 % |

(The water profile run overlapped another job; shares indicative. Methane without foreign load.)

### Changes

- The large GEMMs before the shell loop (C = L^-T B, M = Wm Wm^T or C Zk^T, GamC = Qaux Zk, U = Mc ra) run in fixed
  128-column chunks on the threads (they were single sequential BLAS calls).
- Ga, rp and Fp of a home shell a hold only the rows (i in a, j in a partner shell b): b with a lattice image within
  the overlap reach, the same test as the pair loop, so the dropped rows were exactly zero. Smaller GEMMs and less
  memory per thread.
- Real-space 3-centre derivatives: the Gamma weights of the aux shell are contracted inside the kernel
  (`distDistContract`), not after forming the full (6 nA nB x n_aux,shell) block.
- Removed again (no gain, 58.2 vs 58.1 s): reusing the kernel scratch vectors instead of allocating per call.
- Ewald omega (parameter only, no code change): larger is slower (more G vectors); smaller is 5-10 % faster on these
  cells. The automatic rule was not changed.

### Result (energy + gradient, no foreign load, `timeout`, MemoryMax 48G; old = e05cc32b, MKL sequential both)

| | water old | water new | methane old | methane new |
|---|---|---|---|---|
| gradient | 158.5 s | 56.9 s | 632.8 s | 324.9 s |
| run wall | 186.1 s | 90.2 s | 754.2 s | 447.4 s |
| peak RSS | 12.17 GB | 7.84 GB | 27.91 GB | 24.59 GB |
| dE / max dgradient vs old | | 0 / 2.8e-15 Eh/A | | 0 / 6.5e-15 Eh/A |

Methane "old" is the profiling binary (old code plus timers). New shell-loop shares (methane): real space 37 %,
Ga^T rp 24 %, Ga ra 20 %, pair FT 16 %. Omega scan with the new binary:

| | omega | G vectors | setup | gradient | run wall | peak RSS |
|---|---|---|---|---|---|---|
| water | 0.15 | 1943 | 12.7 s | 51.8 s | 84.7 s | 5.92 GB |
| water | 0.196 (auto) | 4354 | 12.9 s | 56.9 s | 90.2 s | 7.84 GB |
| water | 0.25 | 9018 | 18.4 s | 87.3 s | 126.1 s | 13.39 GB |
| water | 0.30 | 15719 | 28.6 s | 151.2 s | 200.0 s | 20.04 GB |
| methane | 0.20 | 2724 | 69.4 s | 303.4 s | 425.5 s | 24.29 GB |
| methane | 0.244 (auto) | 4885 | 69.3 s | 324.9 s | 447.4 s | 24.59 GB |
| methane | 0.30 | 9018 | 89.1 s | 429.7 s | 578.7 s | 30.03 GB |

Energies and gradients independent of omega to <= 4.4e-11 Eh / 1.3e-10 Eh/A.

Not tested: cartesian d, f/g shells, open shell and KS on supercells with the new gradient (only the small-cell FD
gates); systems above 135 atoms; whether a smaller automatic omega is faster on small cells too.

## GPU periodic HF/DFT on CUDA (2026-12-04, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested on one RTX 5090)

Branch `feature/qm-periodic-gpu` (from `feature/qm-periodic-gradient` 2eeed069). `-gpu cuda` with a cell now uses the
device; without `-gpu` nothing changed (md5 gate below). Code: `qm_gpu_pbc_backend.h` (seam), `cuda/qm_gpu_pbc.cu`
(plugin entries `curcuma_cuda_create_qm_pbc_recip`, `_create_qm_pbc_exchange`, `_create_qm_pbc_fit`,
`_qm_pbc_densities`; plugin ABI 32), the `-gpu` branches of `buildSystemPacked`, `buildJKPacked` and `buildGradient`.
Machine: Core Ultra 9 285K, MKL sequential, `-threads 16`, RTX 5090 (sm_120, FP32:FP64 64:1). **A foreign LLM server held
28.6 of the 32.6 GB device memory during all runs, so about 3.2 GB were free**; every device object sizes its chunks
from the free memory, the numbers below are for that state (a free card keeps the SCF tensor B resident, not measured
for methane). HF/def2-SVP, packed, `-qm.pbc_k_screen 1e-10`, energy + gradient, `timeout`, MemoryMax 48G, one run at a
time; raw logs in the session scratchpad `gpu/`.

### Profile before (2eeed069, CPU, 3x3x3 methane, 135 atoms, n 918, naux 3969, 4885 G vectors)

run 448.6 s = setup 69.0 + SCF 48.4 (J/K 46.8, 13 builds) + gradient 326.9 (before the shell loop 35.7, shell loop 289.7,
2-centre 1.3). Shell loop (thread-summed): real-space 3-centre derivatives 36.7 %, Ga^T rp 24.0 %, Ga ra 19.4 %, pair FT
+ contraction 16.1 %. Setup blocks (thread-summed): real-space (ij|P) 35 %, reciprocal GEMM 27.5 %, store 19 %, pair FT
11 %, fit 5.6 %.

GEMM micro benchmark at the gradient shapes (scratchpad `gpu/gemmbench.cu`): native FP64 DGEMM 1.6-1.7 TF/s, cuBLAS
FP64 emulation 10-15 TF/s at 2048 result columns (max deviation from native 8e-13 of 146); at 9770 columns with 1.4 GB
free the emulation ran at the native rate (workspace), hence the chunking. FP64 kernels (Hermite integrals, Fourier
transforms) run at the native FP64 rate of this card, about the rate of 16 CPU threads.

### Plan by expected gain (estimated before, measured after)

| candidate | estimate | measured |
|---|---|---|
| gradient reciprocal part: Ga ra, Ga^T rp (GEMMs), pair FTs + derivative contraction, phases | ~170 s | gradient 326.9 -> 154.8 s |
| gradient real-space 3-centre derivatives (FP64 kernel) | 0-90 s (FP64 bound) | all on the device: no gain (106 s device = 104 s CPU); shared with the CPU: shell loop 123 -> 72-75 s |
| SCF factorised J/K (B streamed) | ~35 s | SCF 48.4 -> 16.9 s |
| setup batch fit (A_rec RP^T + fit J3 on the device, stored by row runs) | ~20 s | setup 69.0 -> 44.3-48.5 s |
| gradient densities (Cfit = fit^T B, W, Z per aux function) | ~25 s | before the loop 35.7 -> 14.7 s |

### What runs where with `-gpu cuda`

| part | device | CPU |
|---|---|---|
| setup | batch fit B = A_rec RP^T + fit J3 - g0 f0 s^T (emulated GEMMs) | S/T, aux FT, metric, block integrals (real-space erfc, pair FTs) |
| SCF (`-qm.pbc_k_screen > 0`) | J and K of every build (B streamed per build, or resident when it fits) | Cholesky factor, eigensolve, XC (KS) |
| gradient | Cfit, W_s^P, Z^P; per home shell: Ga ra, pair FTs, derivative contraction, Ga^T rp, phases; real-space 3c' of a fixed share of shells | M, Gamma, S/T', nuclear erfc', real-space 3c' of the other shells, 2-centre |

- Real-space share `-qm.gpu_pbc_real_share` (default 0.4): fixed assignment of home shells by a cost estimate (images x
  primitive pairs x functions x Hermite terms), greedy in shell order: independent of threads and timing. The device
  kernel (one warp per pair image and aux shell, combined erfc Hermite recursion in place, M = sign R, V = M U) mirrors
  `distDistContract`. The shell loop runs 4 extra OpenMP threads while threads wait for the device.
- `-qm.gpu_pbc_emulation off|on|auto` (default auto = emulated GEMMs on this card); kernels are FP64.
- Counted fallbacks (`-gpu_strict true` stops): `qm_pbc_setup`, `qm_pbc_jk` (also when `-qm.pbc_k_screen` is 0, the
  device J/K needs the factorisation), `qm_pbc_grad`, `qm_pbc_grad_dens`, `qm_pbc_xc` (KS grid on the CPU), `qm_pbc`
  (rocm/vulkan: no periodic port). A device error inside a running loop is an error of that step, never a partial result.
- Device memory: every object plans its buffers from `cudaMemGetInfo` (cap `-qm.gpu_max_memory_mb`) with 512 MB reserve
  and halves its chunk until it fits, else the counted fallback; peak device use 3.5 GB in all runs here.
- Diagnostics: `CURCUMA_QM_PBC_GPU_CHECK=1` compares the device reciprocal job of the first shells with host loops;
  `CURCUMA_QM_PBC_GPU_TIMING=1` prints device phase times (with syncs).

### Steps (methane 3x3x3, n = 1 each unless noted)

| step | run | setup | SCF | gradient |
|---|---|---|---|---|
| base (CPU) | 448.6 s | 69.0 s | 48.4 s | 326.9 s |
| + gradient reciprocal part | 277.4 s | 70.9 s | 47.5 s | 154.8 s |
| + SCF J/K on the device | 248.8 s | 69.2 s | 17.0 s | 160.6 s (build overlapped) |
| + real-space 3c' all on the device | 246.2 s | 67.7 s | 17.0 s | 159.6 s |
| real-space share 0.5 | 212.1 s | 70.4 s | 17.0 s | 122.9 s |
| + setup fit on the device, share 0.3 | 190.3 s | 44.9 s | 16.8 s | 126.7 s |
| + gradient densities on the device, share 0.4 | 162.9 s | 46.2 s | 16.8 s | 98.0 s |
| + 4 waiting threads | 151.4 s | 44.3 s | 16.9 s | 88.3 s |
| final binary (CPU loop split off, resident-B option; median of 3) | 158.4 s | 48.3 s | 16.8 s | 91.4 s |

### Result (before = 2eeed069 CPU; after = branch with `-gpu cuda`; after: median of n = 3)

| | methane before | methane after | water before | water after |
|---|---|---|---|---|
| setup | 69.0 s | 48.3 s | 12.8 s | 10.6 s |
| SCF (J/K) | 48.4 s (46.8) | 16.8 s (15.0) | 18.9 s (18.1) | 9.95 s (9.10) |
| gradient | 326.9 s | 91.4 s (before the loop 14.7, shell loop 75.2) | 57.9 s | 21.0 s (5.7, 14.4) |
| run wall | 448.6 s | 158.4 s (155.5-158.6; 2.83x) | 91.0 s | 42.5 s (42.4-42.5; 2.14x) |
| peak RSS | 24.25 GB | 24.61 GB | 8.11 GB | 5.92 GB |
| peak device memory (incl. context) | - | 3.54 GB | - | 3.56 GB |

Water 3x3x3 (81 atoms, n 648, naux 3051, 4354 G vectors; B 1.35 GB resident on the device). Before: n = 1 each (G2
measured 447.4 s and 90.2 s for the same runs). The step run at 151.4 s was not reproduced by the final binary (3 runs
155.5-158.6 s; shell loop 72 vs 75 s); not resolved. Water with share 0.25: 43.1 s (device-bound; the reciprocal jobs
dominate there: emulated phase GEMM 6.2 s, field GEMM 3.2 s, Fourier kernels 1.1 s, real3c 4.2 s of 16 s device).

### Accuracy

- Device vs CPU of the same binary (ctest `qm_periodic_gpu_*`, `gpu_cpu_qm_periodic.py`, limit 1e-9 Eh and Eh/A):
  2x2x2 water HF (k_screen) dE 1.0e-12 Eh, max dgrad 5.6e-13 Eh/A; water dimer HF packed / dense (J/K on the CPU)
  0 / 1.9e-13 and 0 / 9.7e-14; water b3lyp (8 A) 0 / 1.9e-14; amidogen UHF 2.1e-14 / 5.0e-14; memory cap
  (`-qm.gpu_max_memory_mb 1`): the four fallbacks counted, result = CPU; `-gpu_strict true` with the cap: exit 3.
- 3x3x3 against the base binary: methane dE -9.6e-12 Eh, max dgrad 4.9e-11 Eh/A (max |g| 3.7e-4; SCF 13 instead of 12
  iterations: the device J/K uses every stored column, the CPU skips blocks below the screen); water dE -4.5e-12 Eh,
  max dgrad 6.3e-11 Eh/A.
- FD gate of the assembled surface with `-gpu cuda -qm.pbc_k_screen 1e-10` (fd_qm_periodic.py, 2.5e-4 A): water dimer
  HF 6.1e-8 Eh/A, amidogen UHF 4.2e-8 Eh/A (limit 1e-6; the CPU gates give the same values).
- CPU path unchanged: md5 of `-dump_gradient` and of the SCF lines, base vs branch, `-threads 4`, no `-gpu`: water
  without cell (hf, b3lyp), water dimer cell hf dense and packed, 2x2x2 water hf k_screen, water b3lyp k_screen,
  amidogen UHF k_screen: 7 of 7 equal. (A first version shared the CPU shell loop with the device branches: same code,
  other code generation, last-bit differences in the gradient; the CPU loop is now the unchanged G2 loop.)
- `ctest -L qm_periodic` (59 tests incl. the 9 new, -j4): 59 passed on commit 10a0942e; after the later plugin changes
  (resident B, timing marks) `ctest -L qm_periodic_gpu`: 9 of 9 passed; `method_catalog_consistency` passed.

### Dropped or without gain

- Real-space 3c' entirely on the device: 106 s device vs 104 s CPU (FP64 bound); kept only as the shared part.
- First real-space kernel (one thread per task, private arrays): device 7.0 s against 3.2 s for the warp kernel on the
  2x2x2 water; replaced.
  Simplex tables in shared instead of constant memory and a host-screened task list: no measurable change, kept (the
  task list removes empty tasks on larger cells).
- Phase GEMM as NN with a column-major rp instead of NT: not faster (inner dimension m: the emulated GEMM is output
  bound, about 2x the field GEMM of equal flops); reverted to NT.

### Not tested

Other GPUs (one RTX 5090, with 3.2 GB free); a free card (B resident for methane, larger chunks); ROCm/Vulkan (no port,
not built); f/g orbital shells (refused: counted fallback), cartesian d, the eigen-fallback metric (general GEMM, not
run); open shell and KS on supercells (only the small-cell gates); `-qm.pbc_k_screen 0` timings; `-opt`/`-md`/virial
with `-gpu cuda` (the virial rebuilds its systems on the CPU); systems above 135 atoms; whether the 0.4 share suits
other cells (water: the device is the bottleneck, 0.25 was not faster). Human production testing pending.

### Repeat on a free card (2026-12-04, Claude Generated; unexplained difference)

Same machine, branch at 1040bc17, no other compute process on the RTX 5090, 3x3x3 HF/def2-SVP, 3 runs each (median):

| | wall | setup | J/K builds | peak device memory |
|---|---|---|---|---|
| water, other process holding 28.6 GB (above) | 42.5 s | 10.6 s | 9.6 s | 3.56 GB |
| water, free card | 46.7 s | 10.3 s | 14.1 s | 6.95 GB |
| methane, other process holding 28.6 GB (above) | 158.4 s | 48.3 s | 15.9 s | 3.54 GB |
| methane, free card | 175.6 s | 48.5 s | 30.2 s | 25.6 GB |

The J/K builds were 1.5x (water) and 1.9x (methane) slower on the free card. Cause found afterwards, see the next
subsection (the guess of a power or clock state was wrong: sampled clocks were the same). `ctest -L qm_periodic` 59/59.

### Which calls stay native (2026-12-04, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

cuBLAS FP64 fixed-point emulation is not a gain for every call, and the time of some emulated calls depends on the free
device memory (why is unknown). Water J/K by free memory (ballast process holding memory, n = 1): 31.5 to 8.5 GB free
14.1 s, 5.5 GB 15.2 s, 4.0 to 2.9 GB 11.3 s, 2.5 GB 9.55 s. Per call site, summed ms, synchronised, free card, water /
methane 3x3x3 (n = 1):

| call | emulated | native | choice |
|---|---|---|---|
| J/K Coulomb GEMVs | 7057 / 31493 | 35 / 159 | native |
| J/K X = U L | 10086 / 21792 | 4325 / 10360 | native |
| J/K K += Y Y^T | 5923 / 5384 | 5769 / 9838 | emulated |
| setup batch fit | 4273 / 19416 | 2622 / 14041 | native |
| density GEMV | 44 / 193 | 1 / 6 | native |
| density factor GEMMs (four) | 1361 / 2507 | 622 / 1439 | native |
| density fit^T B | 639 / 1779 | 625 / 4350 | emulated |
| gradient reciprocal GEMMs (two) | 9196 / 16147 | 9733 / 55028 | emulated |

Result (`NativeScope` in `cuda/qm_gpu_emulation.cuh`; free card median of 3, "full" = 29 GB held, n = 1):

| 3x3x3 | J/K before, free | J/K free / full | wall before, free | wall free / full |
|---|---|---|---|---|
| water | 14.1 s | 9.77 / 9.57 s | 46.7 s | 41.4 / 41.2 s |
| methane | 30.2 s | 16.2 / 16.1 s | 175.6 s | 157.9 / 160.7 s |

Energies unchanged to the printed 1e-10 Eh, gradient against the previous binary <= 5.8e-11 Eh/A, no GPU fallback,
`ctest -L qm_periodic` 59/59.

GPU RI-JK (`qm_gpu_ri.cu`, measured, not changed): its GEMVs already run native. The exchange product U^T V has no
uniform answer (free card, summed ms, emulated / native): (H2O)40 compact 12076 / 13346, packed 13168 / 15047; C64H130
compact 30081 / 18131. Not tested: other GPUs, other cells and bases, open shell, KS.

