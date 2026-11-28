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
| (a) image-summed 1e integrals + Ewald E_nn + range-separated periodic 3c/2c Coulomb (G = 0 removed) + RI-JK, exxdiv ewald | yes: prototype 1e-13 | new Hermite kernels with erfc attenuation, lattice-image loops, reciprocal sum over AO-pair Fourier transforms; SCF unchanged | **chosen for P2** |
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

