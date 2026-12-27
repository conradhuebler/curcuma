# WP: Periodic native GFN1/GFN2 (orthorhombic cell, Gamma point, CPU and CUDA)

**Status (2026-11-23): P0-P5 and T done on the CPU; the CUDA port G (G1-G6, E1/A1/M1/M2/C1, H1-H5, D1, A1r, B1, R2-R5)
done: every periodic stage on the device, closed-shell neutral SCF device-resident, open shell and charged cells on the
host-driven device loop; stage fallbacks counted (`-gpu_strict`); ROCm (Nov 24, 2026, [ROCM_PARITY_A3.md](ROCM_PARITY_A3.md)):
host-driven device loop with every stage except the device integral build (G1b) and the resident periodic loop (R2-R5);
Vulkan: counted CPU fallback. Open items:
[GPU_PERIODIC_GAPS.md](GPU_PERIODIC_GAPS.md). AI-generated, machine-tested; human production testing pending.**
`-method gfn1|gfn2` with an orthorhombic unit cell gives the periodic Gamma-point energy, gradient and atomic virial
(gfn1: 3-7e-11 Eh, 8.6e-7 Eh/Bohr and 1.8e-6 Eh virial from tblite on the water dimer; gfn2: tblite's periodic multipole
Ewald is not alpha-consistent, curcuma uses the consistent form and differs from tblite by up to 1e-3 Eh at 8 A, see P2b;
`-xtb.pbc_multipole_tblite_factors true` reproduces tblite), so `-opt`, NVT/NVE and NPT `-md` with a cell run (SimpleMD
wraps fragments, -3 DOF, `-compute_pressure`, `-barostat berendsen|crescale`). Without a cell nothing changes (bitwise
gate in every stage).
Branch `feature/periodic-xtb`, base `feature/bulk` 957afab7. All work here is 🤖 AI-generated; stages are ⚙️ machine-tested
only when the stage section says so. No human production testing anywhere in this document.

Goal: the same periodic treatment GFN-FF got in [WP-PERIODIC-NONBONDED.md](WP-PERIODIC-NONBONDED.md) (A0-A6b, B0-B3, N1/N2,
V-LRC) for the native GFN1/GFN2, so that a water box without surface can be run with GFN2 (density, later NPT). Motive:
GFN2 water droplets in vacuum come out about 40-45 % too dense (to be verified; `GFN-FF-Wasser/06_gfn2/BERICHT.md`).

Reference: **tblite 0.4.0** (`external/tblite`, built in `release_tblite/`), which does periodic GFN1/GFN2 at the Gamma
point only (no k-point sampling; the C API takes `lattice` and `periodic`). Checked in P0: `tblite_periodic_reference`
(`test_cases/sqm_reference/tblite_periodic_reference.c`, build line in its header, linked against the static libraries of
`release_tblite/_deps`, no network) gives for the registry water dimer GFN2 vacuum -10.1346829493237554 Eh, cubic cell 30 A
-10.1346783862059819 (difference 4.6e-6 Eh: tin-foil boundary of a dipolar cell plus the Klopman-Ohno switch, see P0.4),
cell 8 A -10.1324596572071250; GFN1 cell 8 A -11.5308428959022216, gradient and virial are returned. tblite is therefore a
usable reference for energy, gradient and (P4) virial.

## P0 survey: where the geometry enters the native xTB (read 2026-11-14 on 957afab7)

All in `src/core/energy_calculators/qm_methods/`. Every pair loop below uses plain `r_ij = x_i - x_j`; none reads
`Mol::m_has_pbc`/`m_unit_cell` (`NativeXtbMethod::setMolecule` copies the `Mol` but passes no cell to `XTB`).

| Term | Function | Geometry dependence | tblite 0.4.0 periodic treatment (reference) |
|---|---|---|---|
| CN for H0 self-energies | `cn_exp` (GFN1) / `cn_gfn` (GFN2), `parameters/xtb_params_extra.hpp`, called from `XTB::computeCoordinationNumbers` (`xtb_h0.cpp`) | all pairs, cutoff 25 Bohr | sum over lattice images (j, T) != (i, 0) within 25 Bohr; self images count (`ncoord/type.f90:167-182`) |
| Overlap S, H0 | `XTB::getHamiltonianH0` (`xtb_h0.cpp:184`), dense nao x nao, every shell pair, no cutoff; on-atom block `h_factor = 1`, `S_diag = 1` | distance in `shpoly`, `hscale`, CGTO overlap | S(Gamma) = sum_T S(T), same for H0 (`xtb/h0.f90:196-290`): images of the same atom (T != 0) use the off-site formula with Z_i = Z_j; the T = 0 on-atom block separately (`:290-336`); adjacency list within `min(sqrt(2 intcut/min_alpha), 40)` Bohr, intcut 25 at accuracy 1 (`basis/type.f90:166-199`) |
| GFN2 dipole/quadrupole AO integrals | `XTB::setupMultipole` (`xtb_multipole.cpp:137`), origin at the column atom, traceless | same pairs as S | same image sum, `shift_operator` per image (`h0.f90`) |
| Isotropic Coulomb gamma (Klopman-Ohno) | `coulomb::build_gamma_matrix` (`xtb_coulomb.hpp:98`) via `XTB::buildGammaMatrix` | nsh x nsh, `1/(r^2 + gam^-2)^(1/2)` for every shell pair on different atoms | Ewald: real space over images of `fcut*KO + (1-fcut)/r - erf(a r)/r`, `fcut` switches KO to 1/r between 9 and 10 Bohr (`rcut = 10`, `fsmooth`), reciprocal `(4pi/V) sum_k exp(-k^2/4a^2)/k^2 cos(k.r)`, self `-2a/sqrt(pi)` on the diagonal, on-atom hardness added as in 0d; **no** background term `-pi/(a^2 V)`; Wigner-Seitz image weights (`coulomb/charge/effective.f90:300-447`) |
| Third order | `xtb_thirdorder.cpp`, `xtb_coulomb.hpp:188-279` | none (on-site) | unchanged |
| GFN2 multipole electrostatics (AES) | `XTB::buildMultipoleInteractionMatrices` (`xtb_multipole.cpp:68`): `amat_sd`, `amat_dd`, `amat_sq` nat x nat, damped `1/r^3`, `1/r^5` kernels, `mrad` from the GFN2 CN | all atom pairs, no cutoff | Ewald of the bare multipole kernels plus the damped-minus-bare remainder in real space, reciprocal `sin`/`cos` sums with k-vector tensors, self terms `-2/3 a^3/sqrt(pi)` (dipole) and `4/9 a^3/sqrt(pi)` (quadrupole trace, zero for traceless), conv = 100 eps (`coulomb/multipole.f90:478-640`) |
| Repulsion | `XTB::calcRepulsionEnergy` (`xtb_h0.cpp:369`), all pairs | `Z_i Z_j / r^rexp exp(-sqrt(a_i a_j) r^kexp)` | images within 25 Bohr incl. self images, each (i, j, T) once with 1/2 per atom (`repulsion/effective.f90:159-178`) |
| Halogen bond (GFN1) | `calcHalogenBondEnergy`, `buildHalogenBondList` (`xtb_h0.cpp:476-579`): X = Cl/Br/I/At, A = N/O/P/S, B = nearest neighbour of X | X-A pairs within 20 Bohr, B over the whole molecule | X-A pairs over images within 20 Bohr, B over atoms and images (`classical/halogen.f90:149-245`) |
| D3 (GFN1) | `D3ParameterGenerator::prepareForEnergyGradient` / `getEnergyAndGradient` (`ff_methods/d3param_generator.*`), own CN (exp counting, 25 Bohr), pair sum without cutoff, s9 = 0 | all pairs | s-dftd3 through tblite: CN 25, pair cutoff 50 Bohr (`disp/d3.f90:59`), images |
| D4 (GFN2) | `D4ParameterGenerator::GenerateParameters` (reference weights from the EN-weighted covalent CN, `dispersion/d4_ncoord.*`, 30 Bohr), `D4Evaluator::computeEnergyAndGradient` (pairs i < j, charge-scaled C6 from the SCF Mulliken charges), `computeATM` (triples, 25 Bohr), `addD4CovalentCNGradient`; in-SCF potential `computeD4PotentialDedq` | all pairs / triples | dftd4 through tblite: CN 30, pair cutoff 50, ATM 25 Bohr (`disp/d4.f90:82`), images in CN, pairs and triples |
| Gradient | `XTB::calculateGradient` (`xtb_gradient.cpp:51`): sections 1 repulsion, 1b XB, 2a/2b H0/Pulay (atom pairs iat < jat, `dS`, `shpoly`, multipole integral Pulay), 3 Coulomb (`dgamma/dr` per shell pair), 5 multipoles, 3b D4 (cached), 4 CN chain rule | every section is a plain pair loop | tblite `get_hamiltonian_gradient` over the adjacency list with `trans`, Ewald gradients (`get_multipole_gradient_3d`), dftd4/s-dftd3 image gradients |
| SCF guess / mixer / eigensolver / preconditioner / CPSCF | `seedEEQGuess` (non-periodic EEQ, guess only), Broyden, `solveEigen`, `xtb_precond.cpp`, `xtb_response.cpp` | guess and preconditioner only change the path, not the fixed point; CPSCF only with `d4_charge_source cpscf` (not default) | unchanged |
| Not combinable with a cell | implicit solvation (`m_solvation`), `-large_system_mode fragments|dc|sparse` (`FragmentScfDriver`), GPU wrappers (`XtbGpuComputationalMethod`, HIP, Vulkan) | | error (solvation, large-system) or counted CPU fallback (GPU, P5) |

## P0 decisions (physics and numerics)

1. **Gamma point only, orthorhombic cell, CPU.** The Gamma-point approximation sums the Bloch phases with k = 0: every AO
   interacts with every image of every other AO with phase 1. For a cell that is small against the electronic coherence
   length (a few molecules) the band dispersion is sampled by one point and the energy per cell carries an error that
   decays with the cell size; the test is the supercell convergence E(n x n x n)/n^3. tblite has the same limitation, so the
   agreement test (<= 1e-6 Eh) checks the implementation, the supercell test checks the physics. Triclinic cells are
   refused like in GFN-FF (`PBCUtils::makeOrthoCell`).
2. **Image sums, not minimum image, for every short-range term** (S/H0, CN, repulsion, XB, D3/D4 pairs and triples, the
   Klopman-Ohno remainder, the multipole remainder): the lattice vectors T with `|r_ij + T| < R_c` are summed explicitly,
   so `R_c < L/2` is **not** required; a self image (i, i, T != 0) counts. The cutoffs follow tblite 0.4.0 so that the
   reference comparison is a check of the code, not of a model choice: integral cutoff `min(sqrt(50/min_alpha), 40)` Bohr
   (`-xtb.pbc_integral_cutoff_bohr`, 0 = this rule), CN 25 (H0), repulsion 25, XB 20, D3 CN 25 / pairs 50, D4 CN 30 /
   pairs 50 / ATM 25 Bohr. Without a cell every one of these loops keeps its present (cutoff-free) form.
3. **Long-range Coulomb by Ewald summation**, reusing `curcuma::ewald::EwaldSum` (B0/B2): the point-charge Ewald matrix
   `A_pt(i, j)` (real space erfc(a r)/r under the minimum image with `r_cut <= L_min/2`, reciprocal, self, background) with
   `alpha`, `k_max` from `chooseEwaldParameters(cell, pbc_ewald_tolerance = 1e-10, r_cut)`. The Ewald real-space part is the
   one place where the minimum image is used; the tolerance makes the neglected images (erfc(a r_cut) < 1e-10) irrelevant
   and the result alpha-independent (test).
4. **Klopman-Ohno is not Gaussian: exact split into Ewald and a short-range remainder, following tblite.**
   `KO(r) = 1/sqrt(r^2 + gam^-2) = 1/r + [KO(r) - 1/r]`; the remainder behaves as `-gam^-2/(2 r^3)`, and a lattice sum of
   `r^-3` diverges logarithmically, so the periodic Klopman-Ohno **needs a cutoff by construction**. tblite switches the
   kernel to 1/r with the quintic `fsmooth` between 9 and 10 Bohr (`rcut = 10`); the remainder `fcut (KO - 1/r)` is then a
   short-range image sum (within 10 Bohr) and `gamma_pbc(is, js) = A_pt(at(is), at(js)) + sum_T fcut(r) [KO_gam(r) - 1/r]
   + on-atom terms as in 0d`. Consequence: the periodic energy of a cell larger than the molecule equals the vacuum energy
   only when every pair is below 9 Bohr (water dimer: yes); for larger molecules the KO -> 1/r switch beyond 9 Bohr is a
   model difference to the vacuum GFN2 of a few 1e-5 Eh per pair at 10 Bohr (3 % of 1/r). This is tblite's definition of
   periodic GFN-xTB and is kept as `-xtb.pbc_coulomb_switch_bohr` (default 10; change = no tblite agreement).
   **It is a model constant, not a convergence parameter**: energy and pressure of a liquid grow with ln(rc) without
   limit (measured in "Klopman-Ohno switch radius" below).
   The background term `-pi/(a^2 V)` (missing in tblite) is included so that charged cells are alpha-independent; a
   charged cell therefore differs from tblite by `-pi Q^2/(2 a^2 V)` (documented, tested neutral only).
5. **GFN2 multipoles with Ewald** (tblite's split: damped kernel minus Ewald-screened bare kernel in real space, bare
   kernel in reciprocal space, dipole self term). The self-consistent D4 potential and the third order are local in the
   charges and stay as they are. If the multipole Ewald does not fit into P2, GFN2 with a cell aborts with an error, never
   silently.
6. **No-cell path bit for bit**: every periodic branch is a separate function (`*Periodic`) chosen by `if (m_pbc)` at the
   call site, outside the arithmetic; the FMA-contraction trap of WP-PERIODIC-NONBONDED S1/N1 applies. Gate: `-sp` energy
   (16 digits) and md5 of `-dump_gradient` for gfn1 and gfn2 on several registry structures at 1 and 4 threads against
   the binary built from 957afab7 (kept outside the tree).
7. **Energy per term is kept**: `getEnergyDecomposition()` reports the same containers; the P1 tests read them.

## Stages and effort (estimates of 2026-11-14)

| Stage | Content | Estimate |
|---|---|---|
| P0 | survey, tblite check, plan (this section) | done |
| P1 | lattice-image helper in `XTB`; periodic CN, repulsion, XB, D3, D4 (CN, pairs, ATM) energies; tests: supercell scaling, vacuum limit, tblite classical terms where separable | 1 day; D4/ATM images are the largest part |
| P2a | GFN1 electronic: S/H0 image sums, gamma by Ewald + KO remainder, SCF unchanged; tblite <= 1e-6 Eh | 1 day |
| P2b | GFN2: periodic AO multipole integrals (image sum with origin shift), multipole Ewald matrices, D4 potential | 1-2 days |
| P3 | gradients of every term incl. images and Ewald (point-charge Ewald gradient of `EwaldSum`, KO remainder, multipole Ewald gradient port), FD gate of the assembled surface, tblite forces | 1-2 days |
| P4 | atomic virial (strain derivative at fixed fractional coordinates) for every term, `-compute_pressure`, barostat hookup; without it SimpleMD refuses gfn1/gfn2 + barostat | 1-2 days |
| P5 | `hasPeriodicEnergy()` for gfn1/gfn2 with a cell, SimpleMD wrap/DOF, GPU guard (counted CPU fallback), tests | 0.5 day |

Cost note for the water-box target (432 H2O, 1296 atoms, GFN2 nsh = 1728, nao = 2592): the dense Gamma-point matrices are
those of the vacuum calculation; the image sums add a factor of the number of images per pair within the cutoffs
(a few at L ~ 25 A); the Ewald matrix via `EwaldSum::matrix` is nat x nat (13 MB); the multipole reciprocal sums must be
factorised over k vectors (rank updates), a per-pair k loop would be O(nat^2 N_k). Measured numbers follow in P2/P3.

## P1 periodic classical terms (2026-11-14, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

**Scope.** `XTB::setPeriodicCell()` (orthorhombic, Angstrom in, Bohr inside; refuses triclinic cells and, for GFN2,
`d4_charge_source` other than `mulliken`) and the image-sum twins of the classical kernels in
`qm_methods/xtb_periodic.cpp`, each reached by `if (m_pbc)` at the entry of the cell-free kernel:
`computeCoordinationNumbersPeriodic` (H0 CN, 25 Bohr), `calcRepulsionEnergyPeriodic` (25), `calcHalogenBondEnergyPeriodic`
(20; X-A over images, B the nearest atom or image of X), `calcD3DispersionPeriodic` (GFN1: CN 25, pairs 50, CN chain rule over
images; `D3ParameterGenerator::prepareForEnergyGradientWithCN`, `getEnergyAndGradientPeriodic`), `calcD4DispersionPeriodic`
(GFN2: `computeD4CovalentCNPeriodic` 30 pushed into the generator, `D4Evaluator::computeEnergyAndGradientPeriodic` 50,
`computeATMPeriodic` 25, `addD4CovalentCNGradientPeriodic`), and the in-SCF `computeD4PotentialDedq` with images. Shared
helper `PBCUtils::LatticeImageList` / `forEachImage` in `src/tools/pbc_utils.h` (minimum image first, then the translations
`|n_a| <= (R + L_a/2)/L_a`; a self image (i, i, T != 0) counts; convention `d = x_i - x_j - T` as in tblite).
**Not yet wired to the CLI**: `NativeXtbMethod` does not forward the cell until the electronic part is periodic (P2), so
`-method gfn1|gfn2` with a unit cell is still the vacuum energy; the P1 code is reached only through the `XTB` object.

- **Counting rules** (dftd4/s-dftd3/tblite): pairs j <= i, every image, `dE/2` to i and (i != j) to j, so a self-image
  pair (i, i, T) counts half per translation (T and -T are both visited) and has no direct Cartesian gradient;
  `dE/dCN_i -= dC6_ii/dCN_i(first argument) edisp` once per translation. The D3 generator's `computeDC6DCN()` now also
  fills the diagonal (dC6_ii/dCN_i), read only by the periodic self-image sum; the cell-free loops use i < j.
- **Finding, dftd4 periodic ATM gradient**: `get_atm_dispersion_derivs` (dftd4 3.x, `damping/atm.f90`) applies the
  `triple_scale` to the energy and the virial but not to `dGij/dGik/dGjk`. In a molecule every triple has three distinct
  atoms (scale 1), with lattice images the self-image triples (iat = jat, 1/2; iat = jat = kat, 1/6) are double counted
  in the force. Found by the FD gate below (periodic ATM gradient 10 % off FD on the 8 A water-dimer cell, pair term
  exact); `computeATMPeriodic` scales the gradient with `triple`. Code reading of dftd4 plus the FD here; not confirmed
  against a dftd4 run. Energies are unaffected, so tblite energies remain the reference; tblite periodic *forces* would
  carry this error for small cells (to be checked with `tblite_periodic_reference --gradient` against its own FD in P3).

Tests (`ctest -R pbc_xtb_classical`, `test_cases/unit/test_pbc_xtb_classical.cpp`, registry water dimer, GFN1 and GFN2, test
charges O -0.6 / H +0.3 for the D4 zeta weighting):

| Check | Result |
|---|---|
| vacuum limit: 60 A cube vs no cell (repulsion, XB, CN, dispersion, dispersion gradient) | 0 / 0 / 0 / 0 / 7e-21 |
| 2x1x1 supercell (16 x 8 x 8 A) vs 8 A cube: repulsion and dispersion per cell, CN and dispersion gradient per atom | 1.4e-16, 2e-17, 1.1e-15, 3e-20 (gfn1), 1.4e-16, 2e-17, 1.1e-15, 1e-19 (gfn2) |
| second molecule shifted by (L, -L, 2L); dimer moved and wrapped atom-wise into [0, L) | repulsion 1.8e-16 / 4e-17, dispersion 1e-19 / 0, CN 4e-16 / 0, gradient 3e-20 / 2e-20 |
| repulsion in the 8 A cube vs a 13^3-image brute-force sum written in the test | 1.4e-17 (gfn1), 4.2e-17 (gfn2) |
| dispersion gradient (pairs + ATM + CN chain rule) vs central FD, h 1e-4 A, fixed charges | no cell 4.3e-13 / 5.4e-13 Eh/Bohr; 8 A cube 5.6e-13 / 5.9e-13 (max gradient 7.6e-6 / 2.9e-5) |
| images are seen in the 8 A cube | E_disp -7.254e-4 vs free -5.475e-4 (gfn1), -9.006e-4 vs -7.384e-4 (gfn2); CN(O) 1.98897 vs 1.98881; GFN1 repulsion identical to 12 digits (exp(-a r^1.5) at 15 Bohr), GFN2 2e-8 |

- **Without a cell**: `-sp` energy and `-dump_gradient` md5 on benzene, caffeine, water8, hydronium-water2 (+1), methanol,
  urea3-water8 for gfn1 and gfn2 at 1 and 4 threads: 24/24 identical to the binary built from 957afab7.
- **Not tested**: the halogen bond with a cell (no registry structure with Br/I; code mirrors tblite `get_xbond_list` and the
  vacuum kernel, vacuum limit on water is trivially 0), elements beyond H/O, charged cells, the self-image half weights for
  cells so small that `L < 2 r_cov` (bond to the own image), threads (the periodic kernels are serial), tblite agreement of
  the individual terms (not separable through the C API; total energies in P2).

## P2a periodic GFN1 energy: S/H0 image sums and Ewald Coulomb (2026-11-14, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **S and H0 at the Gamma point** (`XTB::getHamiltonianH0Periodic`, chosen by `if (m_pbc)` at the entry of
  `getHamiltonianH0`): every shell pair over the lattice images within `pbcIntegralCutoffBohr()` = tblite's
  `min(sqrt(2 * 25 / min_alpha), 40)` Bohr (`-xtb.pbc_integral_cutoff_bohr`, 0 = this rule); the image block uses the
  off-site `hscale * shpoly(r)` of the image distance (also for the self images, Z_i = Z_j); the T = 0 on-atom block is the
  vacuum one (`h_factor` 1, exact diagonal). Same `parallelStripes` over the first shell as the vacuum kernel.
- **gamma by Ewald summation** (`XTB::buildGammaMatrixPeriodic`): `gamma(is, js) = A_pt(at_i, at_j) + sum_T fcut(r)
  [KO_gam(r) - 1/r] + on-atom hardness`, `A_pt = EwaldSum::matrix(positions)` (point charges: erfc(a r)/r under the
  minimum image, reciprocal, self, background `-pi/(a^2 V)`), `alpha`/`k_max` from `chooseEwaldParameters(cell,
  pbc_ewald_tolerance = 1e-10, r_cut = L_min/2)`; the Klopman-Ohno remainder over images within
  `pbc_coulomb_switch_bohr` = 10 with tblite's quintic `fsmooth` over the last Bohr (P0 decision 4). Reported at
  verbosity 3 as alpha and the number of k vectors.
- **Wrapper** (`NativeXtbMethod::setMolecule`): `Mol::m_has_pbc` -> `XTB::setPeriodicCell(m_unit_cell)`; errors (never a
  silent vacuum energy) for gfn2 (P2b pending), implicit solvation, a non-orthorhombic cell, `d4_charge_source` other
  than `mulliken`; `-large_system_mode` with a cell is an error (its drivers are cell-free; refused since Nov 23, 2026, ctest `pbc_xtb_tblite`). `hasPeriodicEnergy()`
  is true with a cell. A gradient request with a cell is refused until P3 (`calculateEnergy(true)` sets an error).
- **tblite agreement** (water dimer `water-dimer.roo2.8`, `tblite_periodic_reference gfn1 ... L L L`, tblite 0.4.0
  accuracy 1, curcuma `-sp -method gfn1`, cubic cells):

| L (A) | E curcuma (Eh) | E tblite (Eh) | dE (Eh) |
|---|---|---|---|
| 8 | -11.530842895860 | -11.530842895902 | +4.2e-11 |
| 10 | -11.531571559511 | -11.531571559541 | +3.0e-11 |
| 12 | -11.531722031160 | -11.531722031225 | +6.6e-11 |
| 30 | -11.531825251411 | -11.531825251444 | +3.3e-11 |

  tblite's own run-to-run scatter is 1e-14 (OpenMP reductions); tblite converges the energy to 1e-6 * accuracy and the
  charges to 2e-5 * accuracy (`xtb/singlepoint.f90`), at `--accuracy 0.001` its L = 8 energy moves by 5e-11, so the
  3-7e-11 above is the SCF convergence of both codes. Charges: curcuma at `scf_threshold` 1e-9 against tblite at
  accuracy 0.001 agree to 2.5e-10 e (at accuracy 1 tblite's charges are 1e-5 off their converged values). The 8 A cell
  differs from vacuum by 1.0e-3 Eh, the 30 A cell by 1.9e-5 (tin-foil dipole term of the dipolar cell; the Klopman-Ohno
  switch does not act below 9 Bohr).
- **Without a cell**: 24/24 `-sp`/`-dump_gradient` md5 identical to the 957afab7 binary (6 structures x gfn1/gfn2 x 1/4
  threads).
- ctest `pbc_xtb_tblite` (`test_cases/unit/test_pbc_xtb_tblite.cpp`): the three energies 8/10/12 A against the tblite
  values above (tolerance 1e-9 Eh), charges against tblite (1e-6 e), `hasPeriodicEnergy()`, gfn2 + cell refused,
  gradient request refused.
- **Not tested**: charged cells (tblite has no background term, see P0.4), open shell, d-shell elements, Ewald r_cut other
  than L_min/2 (`-xtb.pbc_ewald_r_cut_bohr`), threads > 1 with a cell (the Ewald matrix and the KO remainder are serial),
  cells so small that S(Gamma) becomes ill-conditioned (Cholesky fallback path), anything beyond H/O.

## P2b periodic GFN2 energy: multipole electrostatics by Ewald summation (2026-11-14, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **AO dipole/quadrupole integrals** (`XTB::setupMultipolePeriodic`, chosen by `if (m_pbc)` in `setupMultipole`): the
  same image sum as S/H0 (integral cutoff); every image block is shifted to the image position of its column atom
  (origin at atom(nu) + T, the periodic form of tblite's `shift_operator`), the traceless transform is applied to the
  sum. The damping radii `mrad` use the periodic GFN2 CN (`computeCoordinationNumbers()`).
- **Interaction matrices** (`buildMultipoleInteractionMatricesPeriodic`, port of tblite `get_multipole_matrix_3d` with
  tblite's Ewald parameters: `search_alpha` with the multipole terms, `search_cutoff` at conv = 100 eps, box-shaped
  translation lists; `alpha` 0.156 at L = 8 and 10 A, 0.141 at 12 A, 0.070 at 30 A): per atom pair the direct sum
  of damped kernel minus Ewald-screened bare kernel over the translation box, the reciprocal sums, the self terms.
  The direct box also truncates the damping remainder `(fdmp - 1) r^-3` (~ r^-6), which is why tblite's cutoffs are
  kept (a different direct cutoff is a different, converging, value; conv 1e-10 instead of 1.5e-6 moves the L = 12
  energy by 6e-8 Eh). Matrices are stored (anti)symmetric by construction (pairs j <= i mirrored).
- **Finding: tblite 0.4.0's periodic multipole matrices are not Ewald-consistent.** In `get_amat_sdq_rec_3d`
  (`coulomb/multipole.f90`) the charge-dipole reciprocal term is `2 k sin(k.r) w_k` and the charge-quadrupole term
  `+k_a k_b cos(k.r) w_k` over the full k set. The kernels are derivatives of the Coulomb kernel: charge-dipole
  `v/r^3 = -grad(1/r)`, dipole-dipole `delta/r^3 - 3 v v/r^5 = -grad grad(1/r)`, charge-quadrupole (traceless)
  `v_a v_b/r^5 = (1/3) d_a d_b (1/r)`. With `phi_rec = (4 pi/V) sum_k e^{-k^2/4a^2}/k^2 cos(k.r)` the reciprocal
  parts are `+k sin w` (factor 1), `+k_a k_b cos w` (as in tblite) and `-(1/3) k_a k_b cos w`; tblite's direct
  parts are exactly the matching `-grad erfc(ar)/r`, `-grad grad`, `(1/3) grad grad` (checked term by term, the
  `e1`/`e2` expressions). Measured with the probe `CURCUMA_PBC_MP_DEBUG` (rebuild at 1.5 alpha, L = 12): with
  tblite's factors the charge-dipole block changes by 1.1e-2 (of 7.3e-2) and the charge-quadrupole block by 6.6e-3
  (of 3.3e-2); with the factors 1 and -1/3 all three blocks change by <= 3.3e-7 (the conv level). Energies: with
  tblite's factors the port reproduces tblite at L = 8 to 2.1e-10 Eh (so the port itself is exact), with the
  consistent factors the total energy is alpha independent (0.14 vs 0.3: 5.5e-8 Eh at L = 12) and converges
  smoothly to vacuum; tblite's own L series does not (table). Decision: **the consistent factors are used**
  (`CURCUMA_PBC_MP_ALPHA`, `CURCUMA_PBC_MP_CONV` are kept as diagnostic environment switches, defaults tblite alpha and
  100 eps; the factor switches `CURCUMA_PBC_MP_SD_FACTOR`/`SQ_FACTOR`, defaults 1 and -1/3, were removed Nov 23, 2026). Consequence: **periodic GFN2 energies
  differ from tblite 0.4.0 by up to 1e-3 Eh at L = 8 A** (3.6e-5 at 16 A, 5e-5 at 20 A, 2.9e-6 at 30 A) and the
  stop rule of the task (1e-5 against tblite) is formally violated with the cause located in the reference; not
  confirmed against a corrected tblite or an independent periodic GFN2 code. The dipole-dipole constant `fac/6` (a
  `2 pi/(3V) |M|^2` term, tblite convention) and the self terms are kept as in tblite.

| L (A) | E curcuma consistent (Eh) | E tblite 0.4.0 (Eh) | curcuma - vacuum | tblite - vacuum | GFN1 periodic - vacuum (tblite = curcuma) |
|---|---|---|---|---|---|
| 8 | -10.133473316 | -10.132459657 | 1.21e-3 | 2.22e-3 | 9.8e-4 |
| 10 | -10.134288580 | -10.133111595 | 3.9e-4 | 1.57e-3 | 2.5e-4 |
| 12 | -10.134522049 | -10.133359079 | 1.61e-4 | 1.32e-3 | 1.0e-4 |
| 16 | -10.134644660 | -10.134562075 | 3.8e-5 | 1.2e-4 | |
| 20 | -10.134670320 | -10.134618108 | 1.3e-5 | 6.5e-5 | 8.4e-6 |
| 30 | -10.134681289 | -10.134678386 | 1.7e-6 | 4.6e-6 | 1.1e-6 |

  Vacuum: GFN2 -10.134682949 (curcuma = tblite -10.1346829493), GFN1 -11.531826377. The periodic-minus-vacuum
  difference of a dipolar cell is dominated by the tin-foil dipole term and vanishes with the cell; the consistent
  GFN2 series follows GFN1's, tblite's GFN2 series does not.
- **Tests** (`ctest -R pbc_xtb_tblite`): gfn1 as in P2a; gfn2 (a) tblite factors reproduce tblite at L = 8 (1e-9),
  (b) alpha 0.14 vs 0.3 at L = 12 within 5e-7, (c) L = 30 within 5e-6 of vacuum, (d) regression values L = 8 / 12,
  charge neutrality. `pbc_xtb_classical` unchanged. Without a cell 24/24 bitwise (6 structures x gfn1/gfn2 x 1/4
  threads).
- **Cost**: the reciprocal part is a per-pair k loop, O(nat^2 N_k) (342 k vectors at L = 8-12 A; 1296 atoms x 342 is
  5.7e8 trig evaluations per geometry, a few seconds); a structure-factor factorisation is open (P-perf).
- **Not tested**: d-shell elements with a cell (the d block uses `sphericalMultipoleBlock` per image), charged and
  open-shell cells, cells smaller than 8 A, more than two molecules, threads > 1 with a cell (matrices built with
  `parallelStripes`, not compared across thread counts).

## P3 periodic gradient and FD gate (2026-11-14, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `XTB::calculateGradientPeriodic()` (chosen by `if (m_pbc)` at the entry of `calculateGradient`), every section of the
  vacuum gradient over the lattice images: repulsion (pairs j < i, images within 25 Bohr), GFN1 halogen bond
  (`addHalogenBondGradientPeriodic`, B over atoms and images), H0/Pulay per image with the image's own overlap block
  (the shpoly and dE/dCN terms need `S_T`, not the Gamma-point sum) and the multipole-integral Pulay term at the image
  position (origin shift `dR = x_j + T - x_i`), the self images (i, i, T != 0) only through dE/dCN (their Cartesian
  derivative is zero), isotropic Coulomb as `EwaldSum::gradient(positions, q_at)` (point charges, the same
  alpha/r_cut/k_max as the energy) plus the Klopman-Ohno remainder `d/dr [fcut (KO - 1/r)]` over images within the
  switch radius, GFN2 multipoles (`addMultipoleGradientPeriodic`: tblite `get_multipole_gradient_3d` with the P2b
  reciprocal factors 1 and -1/3, direct part verbatim, `dE/d(mrad)` into dE/dCN), the cached periodic dispersion
  gradient (D3/D4 of P1, CN chain rule already folded), and the CN chain rule of the H0 coordination number over
  images. `NativeXtbMethod` no longer refuses a gradient with a cell.
- **Not implemented with a cell**: d-shell elements (`setPeriodicCell` refuses them: the periodic gradient of the d
  multipole integrals would need the per-image spherical blocks); threads > 1 only in the H0/Pulay stripes.
- **Gate** (`ctest -R pbc_xtb_gradient`, `test_cases/unit/test_pbc_xtb_gradient.cpp`; water dimer, `scf_threshold`
  1e-9, central differences with h = 1e-4 A in Angstrom through `EnergyCalculator`; CLI gate
  `-dump_gradient` vs `-sp` differences with the same h): max |analytic - FD| 8.1e-9 (gfn1) / 8.9e-9 (gfn2) Eh/A at
  L = 8 A, 8.1e-9 / 8.9e-9 at 12 A, against max |g| 3.1e-2 / 2.8e-2; forces sum to zero (6e-16); GFN1 forces at L = 8
  within 8.6e-7 Eh/Bohr of tblite's (tblite accuracy 1, its charges converged to 2e-5). CLI gate gfn1 8.1e-9, gfn2
  8.9e-9 Eh/A. Without a cell 24/24 bitwise (6 structures x gfn1/gfn2 x 1/4 threads) to the 957afab7 binary.
- **Not compared**: GFN2 forces with tblite (tblite's periodic multipole gradient carries the factor-2 / +1 terms of
  P2b and the dftd4 ATM `triple_scale` issue of P1); forces of charged, open-shell or d-shell cells; thread-count
  independence of the periodic gradient.

## P4 atomic virial, pressure and barostat (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **Definition**: Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates (positions and cell scaled together), as
  `GFNFF::virial()` (N1); P = (2 K + tr Xi)/(3 V). Computed in `XTB::calculateGradientPeriodic()` when
  `setWantVirial(true)` (one gradient call; `virialValid()`), symmetrised.
- **Rule used everywhere**: a term that depends on an image pair vector d = x_i - x_j - T contributes -(dE/dd) (x) d,
  i.e. every per-image gradient vector of P3 contracted with its vector; **the self images (i, i, T != 0) now
  enter** (|T| scales with the cell) although their Cartesian derivative is zero: repulsion and D3/D4 pairs with weight
  1/2 per translation, the H0/Pulay self-image blocks with weight 1/2 (the loop visits both AO orderings; P3 had added
  their dE/dCN with weight 1, corrected here, 1e-7-level), the Klopman-Ohno remainder of on-site shell pairs (1/2 for
  is = js), the CN chain rules of the H0 CN, the D3 CN and the D4 CN (dE/dCN_i f'(r) d (x) d / r once per translation),
  the ATM through its three edge vectors (dG_ij (x) v_ij + ...), the halogen bond through its three vectors.
  Point-charge Ewald: `EwaldSum::realSpaceVirialRange`, `reciprocalVirialRange`, `backgroundVirial` (N1) at q_at.
  Multipole Ewald (`addMultipoleGradientPeriodic`): direct images -g (x) vec (self 1/2); reciprocal with k_a ->
  k_a - eps_ba k_b, w_k -> w_k [1 - tr eps + k_a k_b eps_ab (2/k^2 + 1/(2 alpha^2))], k.r invariant: charge-dipole
  E = sd_f sin w A (A' = -(mu_i,a q_j - mu_j,a q_i) k_b), dipole-dipole E = DDw cos w (k.mu_i)(k.mu_j), charge-quadrupole
  E = sq_f cos w B (B' = -2 [q_i (theta_j k)_a + q_j (theta_i k)_a] k_b), the 1/V constant fac/6 of the dipole-dipole
  block (-(fac/6) mu_i.mu_j delta_ab), alpha held fixed (the energy is alpha independent to conv). The strain
  derivative of the AO multipole integrals is the P3 Pulay term at the image position contracted with d (translation
  invariance: d/dd = d/dA at fixed B). Third order and on-site terms: no strain dependence.
- **Interfaces**: `XTB::setWantVirial/virial/virialValid`, `XTB::updateCell` (= `setPeriodicCell`: image lists, Ewald
  parameters and boxes are rebuilt from the cell at every call, nothing frozen, no cutoff limit);
  `EnergyCalculator::setWantVirial/virialValid/virial/largestActiveCutoffBohr` dispatch to GFN-FF (`gfnffInstance()`)
  or the native xTB engine through the new virtual `ComputationalMethod::xtbInstance()` (G1: a `dynamic_cast` to
  `NativeXtbMethod` does not resolve for the GPU adapters compiled into the plugins; plugin ABI 7 -> 8), `setUnitCell`
  accepts gfn1/gfn2; SimpleMD `-compute_pressure` and `-barostat berendsen|crescale` accept a periodic gfn1/gfn2
  (`readVirial` via `EnergyCalculator`), the GFN-FF cutoff freeze stays GFN-FF only.
- **Cell changes (barostat)**: the image lists adapt, the point-charge Ewald uses r_cut = L_min/2 with alpha, k_max
  from the tolerance (smooth in L), the multipole Ewald uses tblite's alpha search and box counts (`ceil(cut/L)`), which
  jump with L at the conv level (1.5e-6 in matrix elements, ~1e-7 Eh): continuous enough for MD, visible in a
  cell-scaling FD at h = 1e-5 only through the energy, not through the analytic virial (which is at fixed alpha).
- **Gate** (`ctest -R pbc_xtb_virial`, `test_cases/unit/test_pbc_xtb_virial.cpp`; water dimer, `scf_threshold` 1e-9,
  central differences of the energy under eps_xx, eps_yy, eps_zz and the isotropic strain, h = 1e-5, positions and
  cell scaled): gfn1 L = 8 A: 4e-11 / 1.2e-10 / 3e-11 Eh, trace 4.9e-10; gfn2 L = 8 A: 2.5e-10 / 9e-11 / 2.7e-10,
  trace 1.2e-9; gfn2 L = 12 A: 1.6e-10 / 1.9e-10 / 1.2e-11, trace 6.5e-10 (target 1e-7). Term isolation (probes
  `dispersionVirialNow`, `multipoleEnergyProbe`/`multipoleVirialProbe` at fixed moments, radii and alpha): D3/D4 incl.
  ATM 1e-13, dipole-dipole and charge-quadrupole 1e-13, charge-dipole 1e-13 after a sign fix found by this probe (the
  reciprocal charge-dipole energy is +sd_f sin(k.v0) w A with v0 = x_j - x_i). gfn1 virial against tblite's sigma
  (`virial_eh`, Xi = -sigma): max 1.8e-6 Eh (tblite accuracy 1); gfn2 not compared (P2b). Without a cell 24/24 bitwise.
- **Smoke**: `-md w27 (27 H2O lattice, 9.3 A) -method gfn1 -barostat berendsen -compute_pressure true -thermostat
  berendsen`, 40 steps: runs, pressure and density columns, cell updated (n = 1, no physics claim).
- **tblite factors as a registered switch** (`-xtb.pbc_multipole_tblite_factors`, Bool, default false): true sets the
  reciprocal charge-dipole / charge-quadrupole factors to tblite 0.4.0's 2 / +1 (energy, gradient and virial; the env
  variables `CURCUMA_PBC_MP_SD_FACTOR`/`SQ_FACTOR` overrode both until they were removed on Nov 23, 2026); `pbc_xtb_tblite` check (a) uses it. The
  default stays the Ewald-consistent 1 / -1/3 (operator decision pending, P2b).
- **Not tested**: off-diagonal strains (a sheared cell is not orthorhombic and is refused), the virial of charged or
  open-shell cells, d-shell elements (refused), thread-count independence of the virial, NPT densities (a water box
  run is the operator's campaign), the barostat cell-limit path (no limit for xTB).

## P5 integration (2026-11-14, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `NativeXtbMethod::hasPeriodicEnergy()` is true once the engine holds a cell; SimpleMD then applies the A6/A6b rules
  (fragment wrap into the cell, translation-only COM removal, -3 DOF). Smoke run: `-md dimer_L8.xyz -method gfn1
  -MaxTime 10 -dt 0.5 -thermostat none`: `COM/rot removal (mode 1): -3 DOF | effective DOF = 15`, 20 steps, no error
  (energy conservation not evaluated, n = 1).
- GPU with a cell: `EnergyCalculator::setMolecule()` swaps a `-gpu cuda|rocm|vulkan` gfn1/gfn2 request with a cell to
  the CPU method with a counted GPU fallback (`native xTB: periodic cell set, GPU path has no lattice images,
  calculation on the CPU`, same pattern as the GFN-FF A3b guard); `XTB::Calculation()` additionally refuses a cell
  with an attached device backend (`setHardError`). Checked only in a build without the plugin (the plugin fallback
  fires first, the periodic guard second, energy = CPU periodic energy, test in `pbc_xtb_tblite`); not run on a GPU.
- External methods (`xtb-*`, `tblite-*`, Ulysses) unchanged (a cell is still ignored there, A6b rules).

## Water-box cost (2026-11-14, one shared 32-core machine, `-threads 4`, `-sp` with `-dump_gradient`, wall incl. start-up)

Cubic water lattices at 0.997 g/cm^3 (scratch `make_water_box.py`, random orientations, 3.10 A spacing; not liquids,
timing only), energy + gradient:

| box | atoms | L (A) | gfn1 (s) | gfn2 (s) | gfn2 split (verbosity 3) |
|---|---|---|---|---|---|
| 3^3 = 27 H2O | 81 | 9.3 | 0.15 | 0.38 | |
| 4^3 = 64 H2O | 192 | 12.4 | 0.30 | 1.1 | |
| 6^3 = 216 H2O | 648 | 18.6 | 2.5 | 11.0 | setup 0.45 (gamma Ewald 0.12, multipoles 0.25), SCF 10 iterations 1.3, post-SCF 8.0 of which periodic D4 (pairs + ATM over images, serial) 7.98 |

The periodic D4 (`computeEnergyAndGradientPeriodic`, `computeATMPeriodic`) is serial and dominates; for 432 H2O
(1296 atoms, L ~ 23.5 A) a factor 4 on the N^2 parts gives an estimate of 35-45 s per energy+gradient at 4 threads,
i.e. a GFN2 NVT step of about half a minute until the periodic D4 is threaded and the ATM gets a neighbour list (the
vacuum `computeATM` has both). GFN1 (D3, no ATM) is 4-5x cheaper. NPT needs P4.

## Follow-up stages (operator decision of 2026-11-14): T threading, P4 virial, G CUDA port

Interim status 2026-11-15: **T done** (below), **P4 done** (section above), **G0 design written, G1-G7 see the G
status below**. The tblite multipole finding stays open; the factors remain switchable
(`-xtb.pbc_multipole_tblite_factors`, default consistent = Ewald-correct).

### T threading of the periodic loops (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **Scheme** (deterministic reduction): the periodic D4 pair term, the periodic ATM (`D4Evaluator::runBlocks`) and the
  periodic multipole gradient (`addMultipoleGradientPeriodic`) split their row loop into `NB = min(nat, 32)` fixed blocks
  (`iat % NB == blk`), each block has its own energy/gradient/dE/dCN/dE/dq accumulators, and the blocks are reduced in
  block order. The block count depends only on the atom count, so these terms give the same bits for 1, 4 or 8
  threads (and run to run); worker t takes the blocks t, t + T, ... on the `CxxThreadPool` of the evaluator /
  `parallelStripes`, gated by `effectiveIntraThreads` (serial under molecule-level parallelism and for small systems,
  docs/SQM_THREADING.md). The in-SCF periodic dE/dq (`computeD4PotentialDedq`) uses the same blocks.
- **ATM neighbour list**: the images of every partner are collected once per `iat` (O(N) per atom) instead of once per
  (iat, jat, kat) triple; the triple loop runs over the partners with images in the same (iat, jat, kat) and image
  order, so the ATM sum is unchanged bit for bit (the plain O(N^3) image collection was the hot spot: 8.0 s of 11.0 s
  at 216 H2O).
- **Unchanged (still serial or per-thread partials)**: periodic CN and D3 (0.26 s at 216 H2O/8 threads, GFN1 only),
  the Klopman-Ohno remainder of gamma, the AO multipole-integral image sum (`parallelStripes`, disjoint rows), the
  H0/Pulay gradient (`parallelStripes` with per-thread partials as in vacuum: thread-count dependent at the last bit),
  the reciprocal multipole matrices (`parallelStripes` over `iat`, every element written once: deterministic).
- **Remaining thread dependence** of the total: energy 2e-12 Eh, gradient 1e-7 Eh/A between 1 and 4/8 threads (w64
  gfn2, w216 gfn1), the same for gfn1 (no D4 blocks involved), i.e. from the SCF (MKL eigensolver threads) and the
  per-thread partials of the H0/Pulay gradient as in vacuum (root CLAUDE.md: bit-identical only at a fixed thread count).
- **Timing** (water lattices as above, `-sp` + `-dump_gradient`, wall incl. start-up, s):

| box | method | threads | before T | after T |
|---|---|---|---|---|
| 64 H2O | gfn1 | 1 / 4 / 8 | 0.66 / 0.28 / 0.22 | 0.70 / 0.33 / 0.28 |
| 64 H2O | gfn2 | 1 / 4 / 8 | 1.42 / 1.10 / 1.07 | 1.45 / 0.60 / 0.64 |
| 216 H2O | gfn1 | 1 / 4 / 8 | 6.6 / 2.45 / 1.88 | 6.9 / 2.65 / 2.06 |
| 216 H2O | gfn2 | 1 / 4 / 8 | 13.6 / 11.0 / 10.7 | 7.9 / 3.7 / 2.5 |

  216 H2O gfn2 at 8 threads: setup 0.37, SCF (10 it.) 1.14, post-SCF 0.71 (D4 pairs 0.016, ATM 0.61, CN fold 0.04),
  total 2.2 s of the 2.5 s wall. Estimate for 432 H2O: 6-10 s per energy+gradient at 8 threads (the SCF eigensolve
  grows as nao^3). The gfn1 numbers are the start-up and SCF (the 0.1-0.2 s differences are machine noise, shared node).
- Gates: `pbc_xtb_classical`, `pbc_xtb_gradient` (FD 8e-9 Eh/A) and `pbc_xtb_tblite` green; the 216 H2O gfn2 gradient
  before/after the ATM restructuring agrees to 7e-13 Eh and 6e-8 Eh/A (both runs at 8 threads, i.e. within the
  run-to-run scatter of the threaded SCF; a 1-thread comparison of the old binary was not kept); without a cell 24/24
  bitwise to 957afab7.

### G0 design: CUDA port of the periodic gfn1/gfn2 paths (2026-11-15, Claude Generated; design only, nothing ported)

What runs on the device today (CUDA plugin `libcurcuma_cuda.so`, `XtbGpuComputationalMethod` in `xtb_gpu_adapter.h`,
`XtbGpuContext` in `qm_methods/cuda/`, stages 0-6 of [SQM_GPU.md](SQM_GPU.md)): S/H0/CN/gamma/multipole integrals
(`beginComputed`), the resident GFN1 and GFN2 SCF loops (Fock, eigensolve, populations, Broyden, in-SCF D4 and
multipole potentials), the nuclear gradient (repulsion, H0/Pulay, Coulomb, multipole Pulay), post-SCF D4 (pairs, ATM,
CN fold) and D3; all **without lattice images or Ewald sums**. With a cell the P5 guard swaps to the CPU (counted
fallback) and `XTB::Calculation()` refuses an attached backend; the GPU is used by the periodic path nowhere.

| G sub-stage | device work | host today | estimate | note |
|---|---|---|---|---|
| G1 | image-summed S/H0 and multipole AO integrals: the device integral kernels get a per-pair translation list (`LatticeImageList` upload) and accumulate `sum_T` into the same nao x nao matrices; the on-atom T = 0 block as today | `getHamiltonianH0Periodic`, `setupMultipolePeriodic` (0.03 + 0.17 s at 216 H2O) | 2-3 days | the SCF loop then runs unchanged on the device (Gamma point = same dense matrices) |
| G2 | periodic gamma: point-charge Ewald matrix on the device (real pairs under MIC, reciprocal as structure-factor rank updates `C W C^T + S W S^T`, self/background) plus the Klopman-Ohno remainder over images | `buildGammaMatrixPeriodic` (0.13 s) | 1-2 days | reuse the B0/B2 formulas; `EwaldSum::matrix` is the reference |
| G3 | periodic multipole interaction matrices (direct box + reciprocal with the P2b factors, tblite alpha/cutoffs) | `buildMultipoleInteractionMatricesPeriodic` (0.25 s, O(nat^2 N_k)) | 1-2 days | the k loop maps well to one thread per (pair, k block) |
| G4 | periodic D4/D3 (pairs, ATM, CN fold) with images; the existing device D4 kernels take a translation list | `calcD{3,4}DispersionPeriodic` (0.6 s at 8 threads) | 1-2 days | self-image weights 1/2 and the ATM `triple_scale` in the gradient as on the CPU |
| G5 | periodic gradient: image loops of H0/Pulay (incl. multipole Pulay at the image position), repulsion, KO remainder, Ewald gradient (device), multipole gradient, CN chain | `calculateGradientPeriodic` (~1 s) | 2-3 days | the self-image dE/dCN terms and the 1/2 weights of P4 |
| G6 | virial (P4 formulas: -G (x) d per image, Ewald/multipole strain terms) | `m_virial` accumulation | 1 day | after G5 |
| G7 | lift the P5 guard for CUDA only when G1-G6 exist; ROCm/Vulkan keep the CPU fallback (not ported, documented); every new `GpuScfBackend` virtual raises `CURCUMA_GPU_PLUGIN_ABI_VERSION` (S0 pattern) | | 0.5 day | parity gate: CPU vs CUDA energy/gradient/virial <= 1e-8 Eh resp. Eh/A on the dimer cells and a water lattice; bitwise CUDA run to run ([GPU_REPRODUCIBILITY.md](GPU_REPRODUCIBILITY.md)) |

Order of benefit: G1 (enables the resident SCF with a cell, the SCF is 1.1 of 2.2 s at 216 H2O and grows as nao^3)
before G4/G5 (the CPU image loops are already threaded), G2/G3 last (cheap on the CPU). Build: `release_cuda/` of the
main checkout holds a CUDA build (`-DUSE_CUDA_XTB=ON -DCMAKE_CUDA_ARCHITECTURES=120`), the RTX 5080 was idle (0 %)
on 2026-11-15; no GPU run was made in this session. **Status: G0 written; G1 done in the reduced form below
(host-built periodic matrices, device-resident SCF); of G2-G6 done: G3 (multipole matrices), G4a (ATM), G4b (in-SCF
D4 dE/dq), G5a (multipole gradient + virial pair loop), G2 (Ewald gamma), G5b-d (W, CN chain, repulsion), see the
sections below; G1 device integral kernels, H0/Pulay, Ewald/KO gradient, periodic D3 and the remaining virial terms
open; G7 lifted for CUDA in the G1 form.**

### G1 (reduced): device-resident SCF with host-built periodic matrices, CUDA only (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Revision of the G0 design after reading the code: the `GpuScfBackend` already has an upload path next to the
device integral build (`begin(H0, S, L)`, `beginMultipole(dp_int, qp_int)`, Stage 2 of [SQM_GPU.md](SQM_GPU.md)) and a
host-driven loop in which the host assembles the potential and the device does Fock/eigensolve/density/moments. With a
cell this path needs no new device kernel: the host builds the periodic S/H0/L (image sums), the Ewald gamma and the
periodic multipole integrals/matrices as on the CPU and uploads them once per geometry; the device-resident SCF
(`solve`/`density`/`atomicCharges`/`multipoleMoments`) is linear in the uploaded matrices and therefore periodic by
construction (Gamma point = dense matrices). Everything that has no lattice images on the device stays on the host
and is gated with `!m_pbc` in `XTB::Calculation`: the device integral build (`beginComputed`), the device CN, the
device potential (`beginPotential*`, the fully resident loops for GFN2 and GFN1), the device multipole potential
(`beginMultipolePotential`), the in-SCF device D4 dE/dq (`dispersionDedq`), the device D3 and post-SCF D4, and the
device gradient (`calculateGradientGpu`); the P3/P4 host gradient and virial run on the downloaded density. The CUDA
wrapper alone enables this (`XTB::setPeriodicDeviceScf(true)` in `XtbGpuComputationalMethod`); ROCm/Vulkan keep the
P5 swap to the CPU (`EnergyCalculator::setMolecule`, `gpu != cuda`) and `XTB::Calculation` refuses a cell with any
other backend (hard error). `CURCUMA_GPU_PLUGIN_ABI_VERSION` 7 -> 8 (`XTB` gained data members in P4 and here; the
class is shared with the wrappers compiled into the plugins).

What this buys: the SCF eigensolve (the nao^3 part, 1.1 of 2.2 s at 216 H2O on 8 CPU threads, the dominant term for
432 H2O) runs on the device; the host keeps the O(nat^2) image sums, the Ewald/multipole matrix builds and the
periodic D4 (threaded, stage T). Not ported (G1 device kernels, G2-G6): image-summed device integrals, device Ewald
gamma, device multipole Ewald matrices, device periodic D3/D4, device periodic gradient and virial; the host-driven
loop transfers v_ao and the charges/moments per iteration (the fully resident loop is off with a cell).

Gate (`ctest -R pbc_xtb_gpu_parity`, `test_cases/unit/test_pbc_xtb_gpu_parity.cpp`; water dimer 8 and 12 A, gfn1 and
gfn2, `scf_threshold` 1e-9, `-gpu cuda` through `EnergyCalculator` against the CPU; the test SKIPs when the GPU
request fell back; RTX 5080, CUDA plugin of `release_cuda/` in the worktree, 2026-11-15): |dE| 5e-15 / 0 / 5e-15 /
5e-15 Eh, max |dG| 3.9e-11 / 4.2e-11 / 1.3e-10 / 9.0e-11 Eh/A, max |dXi| 5.2e-11 / 5.8e-11 / 2.3e-10 / 1.2e-10 Eh for
gfn1 8 A / gfn1 12 A / gfn2 8 A / gfn2 12 A; the second CUDA run is bitwise identical in energy, gradient and
virial in all four cases (n = 1 repeat each). Verbosity 2 shows `SCF: device-resident GFN2 path (H0/S/L + multipole
integrals uploaded)` with the cell. `pbc_xtb_tblite` keeps its `-gpu cuda` check (1e-8 instead of 1e-10: device
eigensolver rounding) and passes in the CUDA build. Without a cell the CUDA path is untouched (every new gate is
`!m_pbc`); the CPU binary without a cell is 24/24 bitwise to 957afab7 (6 structures x gfn1/gfn2 x 1/4 threads).

Water lattice 216 H2O (648 atoms, 18.6 A, `-sp` + `-dump_gradient`, wall incl. start-up, same binary, one run each):

| method | threads | SCF threshold | CPU (s) | `-gpu cuda` (s) | E (8 printed decimals) | max dG cuda - cpu (Eh/A) |
|---|---|---|---|---|---|---|
| gfn2 | 8 | default | 2.35 | 2.14 | identical | 9.2e-7 |
| gfn1 | 8 | default | 1.85 | 1.52 | identical | 1.1e-6 |
| gfn2 | 1 | 1e-9 | 10.53 | 3.13 | identical | 9.1e-11 |

  The 1e-6 Eh/A at 8 threads with the default threshold is the SCF convergence level plus the per-thread partials of
  the host H0/Pulay gradient (stage T: 1e-7 between thread counts); with a tight SCF at one thread the two paths agree
  to 9e-11. At 8 host threads the device eigensolve saves little (the host still builds every periodic matrix and the
  threaded MKL eigensolve is already fast at nao = 2592); at one host thread the GPU run is 3.4x faster. For 432 H2O
  (nao 5184, 8x the eigensolve work) the device eigensolve is the lever; the host matrix builds (O(nat^2) image sums,
  multipole k loop) then dominate the GPU run and are the next items (G1 device integrals, G3).

SimpleMD: `setupBarostat()` refused every `-gpu` request (N2 rule for the GFN-FF hybrid); it now refuses only when the
method has no native xTB engine (`xtbInstance()`), so `-md ... -gpu cuda -barostat berendsen -compute_pressure true`
runs with gfn1/gfn2 (virial and cell update on the host). Smoke (27 H2O lattice 9.31 A, gfn1, 20 steps of 0.5 fs,
Berendsen thermostat and barostat, `-threads 2`): CUDA and CPU both run, P/V/rho/L columns present, cell moves
(9.3105 -> 9.3102 A on CUDA, -> 9.3119 A on the CPU; the two runs start from different unseeded velocities, so their
pressures differ from step 0 on; n = 1, no physics claim).

Not tested: MD with a cell on the GPU beyond the 20-step smoke (no energy conservation or seeded CPU/CUDA
trajectory comparison), `-gpu cuda` with a cell and threads > 1 beyond the 8-thread lattice single points, open-shell
or charged cells on the device, d-shell elements (refused with a cell anyway), the ROCm/Vulkan refusal on a machine
with those plugins.

### G2-G6 profile: host time per step in CUDA mode (2026-11-15, Claude Generated)

Water boxes of `build_waterbox.py` (operator project GFN-FF-Wasser; 216 H2O built with `--n 216 --seed 1`, L 18.64 A;
432 H2O = `box432_s1.xyz`, L 23.49 A, nao 5184), gfn2, `-sp` + `-dump_gradient`, `-gpu cuda`, `-threads 8`, RTX 5080,
binary of G1 plus verbosity-3 timers (no numerical change), one run each on a shared machine (repeat scatter of single
items 10-20 %):

| item (ms) | 216 H2O | 432 H2O | stage |
|---|---|---|---|
| CN / overlap + H0 / orthonormalizer | 17 / 29 / 22 | 56 / 78 / 143 | G1 integrals |
| gamma: Ewald matrix / Klopman-Ohno remainder | 118 / 15 | 396 / 59 | G2 |
| multipoles: AO dp/qp image sums / interaction matrices | 81 / 104 | 334 / 728 | G1 / G3 |
| pre-SCF upload (H0/S/L, multipole ints) | 55 | 143 | - |
| SCF 11 it: total / device eigensolve / host D4 dE/dq | 540 / 284 / 220 | 1758 / 1062 / 532 | G4 (dE/dq) |
| post-SCF D4: pairs / ATM / CN fold | 21 / 768 / 41 | 42 / 1415 / 102 | G4 |
| gradient: W / repulsion+XB / H0-Pulay / Ewald / KO / multipole / CN chain | 58 / 23 / 63 / 9 / 16 / 124 / 37 | 331 / 70 / 136 / 34 / 59 / 894 / 133 | G5 |
| TOTAL (`Timing breakdown`) / wall | 2284 / 2710 | 7284 / 7610 | |

Order of benefit at 432 H2O: ATM (1.4 s), multipole gradient (0.9 s), multipole matrices (0.7 s), in-SCF D4 dE/dq
(0.5 s), Ewald gamma (0.4 s), AO multipole image sums and W (0.33 s each). The virial is not part of this table (`-sp`
requests none); its extra cost is in the MD measurements below. `CURCUMA_PBC_GPU_HOST=<tokens>` (diagnostic env,
`atm`, `mpmat`, `mpgrad`, `d4dedq`, `all`) keeps a ported stage on the host in the same binary.

### G4a periodic D4 ATM on the device (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::dispersionATMPeriodic` (CUDA: `XtbGpuContext::dispersionATMPeriodic`, kernels `k_atm_pbc_nb<FILL>`,
  `k_d4_atm_pbc_w`): image neighbour list of every atom on the device (candidates atom x translation in ascending
  order, warp-ballot compaction, two passes), then a warp-per-atom gather over the unordered pairs of list points;
  every translation class of triples appears once per member, so E = 1/3 sum e_atom, the gradient and dE/dCN of an
  atom take the derivative with respect to the centre only, and the virial is 1/3 of the per-atom sum (the
  `triple_scale` weights of `computeATMPeriodic` are the multiplicities of this gather). No atomics; the host adds
  the per-atom results in atom order. The q = 0 C6 matrices come from `buildAtmC6Flat` (host, 10 ms at 432 H2O).
  Per list entry the kernel stores r, 1/r^2, r0_aX, sqrt(C6_aX) and dC6_aX/dCN_a / C6_aX, so the triple loop has one
  sqrt, two divisions and one cbrt (FP64 sqrt/div are slow on consumer GPUs; 490 -> 240 ms at 432 H2O).
- G1 repair found here: with a cell `beginBasis` was skipped, so the device lacked the CSR offsets of the fixed-order
  charge/moment sums and used the atomic kernels; the CUDA run of 216 H2O was not bitwise reproducible (dE 2e-13 Eh
  between two runs, the dimer cells of the G1 gate were). `XTB::Calculation` now uploads the (geometry-free) basis with
  a cell as well; 216 H2O gfn2 and gfn1, 1 and 8 threads: second run md5-identical.
- Plugin ABI 8 -> 9 (new `GpuScfBackend` virtual). Diagnostic `CURCUMA_PBC_GPU_HOST=atm` keeps the host loop.
- Gates: `pbc_xtb_gpu_parity` (now also the water trimer in a 6.5 A cube; virial limit 1e-7 as specified) gfn1/gfn2:
  |dE| <= 5.3e-15 Eh, max |dG| <= 1.3e-10 Eh/A, max |dXi| <= 2.3e-10 Eh, second CUDA run bitwise in 6/6; 216 H2O gfn2
  (`-scf_threshold 1e-9`, 8 threads) device ATM vs `CURCUMA_PBC_GPU_HOST=atm` in the same binary: dE 2.3e-13 Eh,
  max dG 4e-15 Eh/A; `pbc_xtb_*` 5/5 in `release/` and `release_cuda/`; CPU without a cell 24/24 md5 to 957afab7,
  CUDA without a cell 24/24 md5 to a 957afab7 build with the `release_cuda/` configuration (AVX2/AVX512/MKL/march native).

### G3 periodic multipole interaction matrices on the device (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::multipoleMatricesPeriodic` (CUDA kernel `k_mp_amat_pbc`): the pair body of
  `buildMultipoleInteractionMatricesPeriodic` statement for statement (host k list with weights and P2b factors, direct
  box translations), one thread per pair jat <= iat writing both mirrored elements (each element once, deterministic);
  the 18 nat x nat blocks are downloaded into the host matrices (the potential and energy stay on the host), the
  diagonal self terms are added by the host as before. `CURCUMA_PBC_GPU_HOST=mpmat` keeps the host loop. Plugin ABI 10.
- Time (`interaction mats`, 8 threads, one run each, same binary with and without the env switch): 216 H2O 95 -> 22 ms,
  432 H2O 719 -> 108 ms (the 18 x 13 MB download is most of the device time).
- Gates: `pbc_xtb_gpu_parity` 6/6 unchanged within 1e-15 (gfn2 trimer |dE| 4.4e-15 Eh), second CUDA run bitwise in 6/6;
  device vs host matrices in the same binary: 216 H2O dE 2.3e-13 Eh (1 ulp of E), max dG 3.8e-15 Eh/A; 432 H2O dE 0,
  max dG 4.9e-15 Eh/A; `pbc_xtb_*` 5/5 in both builds; without a cell CPU 24/24 and CUDA 24/24 md5 to 957afab7.

### G5a periodic multipole gradient on the device (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::multipoleGradientPeriodic` (CUDA kernel `k_mp_grad_pbc<WANT_V>`): the pair body (`pairTerms`) of
  `addMultipoleGradientPeriodic` statement for statement, one thread per pair jat <= iat; gradient and dE/d(mrad)
  added with `gfix_add` (64-bit fixed point, 2^-52, order independent, the GFN1/GFN2 gradient scheme of
  [GPU_REPRODUCIBILITY.md](GPU_REPRODUCIBILITY.md)), the virial (-dE/d(eps)) as a fixed-order block tree per 256
  threads then one fixed-point add per block; a non-finite or out-of-range contribution (`g_gfix_bad`) fails the call
  and the host blocks run. The dE/d(mrad) -> dE/dCN fold stays on the host. `CURCUMA_PBC_GPU_HOST=mpgrad`. ABI 11.
- Time (`multipole` in `periodic gradient`, 8 threads, without virial): 216 H2O 135 -> 18 ms, 432 H2O 901 -> 110 ms.
- Gates: `pbc_xtb_gpu_parity` 6/6 unchanged (incl. the virial, max |dXi| 2.3e-10 Eh, set by the SCF), bitwise run to
  run; device vs host in the same binary: 216 H2O dE 0, max dG 1.1e-14 Eh/A, 432 H2O dE 0, max dG 1.8e-14 Eh/A; 216 H2O
  second device run md5-identical; MD 216 H2O gfn2 20 steps of 0.5 fs, `-seed 7 -compute_pressure true`, all stages
  on the device vs `CURCUMA_PBC_GPU_HOST=all`: after 20 steps E_pot identical to 6 decimals, T 458.811166 / 458.811149 K,
  P 15331.03 / 15331.03 bar (lattice start, not equilibrated); `pbc_xtb_*` 5/5 in both builds; without a cell CPU 24/24
  and CUDA 24/24 md5 to 957afab7.

### G4b periodic in-SCF D4 dE/dq on the device (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- The BJ factor of a pair does not depend on the charges, so `GpuScfBackend::beginDispersionImages` (after the existing
  `beginDispersion` upload, once per geometry) builds D(i, j) = sum_T [s6/(r^6 + R0^6) + s8 r4r2_ij/(r^8 + R0^8)] over the
  images of the 50 Bohr pair cutoff (kernel `k_d4_pbc_dmat`, one thread per element); per SCF iteration
  `dispersionDedqPeriodic` (kernel `k_d4_dedq_pbc`, one thread per atom, fixed j order) contracts the host-built
  W/dWq with D, the terms of `computeEnergyAndGradientPeriodic`'s dE/dq. `XTB::m_pbc_d4_dev_ready` follows
  `m_d4_prepared`; `CURCUMA_PBC_GPU_HOST=d4dedq`. Plugin ABI 12. The post-SCF D4 pair term (42 ms at 432 H2O) stays
  on the host.
- Time (`potential build - of which D4`, 8 threads): 216 H2O 13.6 -> 2.5 ms per iteration, 432 H2O 45.9 -> 10.2 ms per
  iteration (the rest is the host `buildRefWFlat`).
- Gates: `pbc_xtb_gpu_parity` 6/6 (gfn2 |dE| <= 8.9e-15 Eh, gradient and virial as before), bitwise run to run; device
  vs host in the same binary: 216 H2O dE 0, max dG 4.6e-15 Eh/A, 432 H2O dE 0, max dG 4.2e-15 Eh/A; second 216 H2O
  device run md5-identical; `pbc_xtb_*` 5/5 in both builds; without a cell CPU 24/24 and CUDA 24/24 md5 to 957afab7.

### G2-G6 status and timing after G4a/G3/G5a/G4b (2026-11-15, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Same binary (`release_cuda/`, ABI 12), RTX 5080, `-threads 8`, gfn2; "before" = `CURCUMA_PBC_GPU_HOST=all` (every
ported stage on the host, i.e. the G1 split), "after" = default. `-sp` wall with `-dump_gradient` (no virial); MD:
`-md -time_step 0.5 -max_time 10` (20 steps) `-seed 7 -compute_pressure true` (gradient + virial every step), mean of
the per-step wall column over the 20 steps; one run each, machine shared (load 1-7):

| box | `-sp` before (s) | `-sp` after (s) | MD step before (s) | MD step after (s) |
|---|---|---|---|---|
| 216 H2O (648 atoms) | 2.18 | 1.38 | 1.75 | 0.99 |
| 432 H2O (1296 atoms, nao 5184) | 6.39 | 4.09 | 6.90 | 3.73 |

One 432 H2O MD step with the virial after G4b (verbosity 3, ms): TOTAL 3753 = setup 918 (gamma: Ewald matrix 348 +
KO remainder 55, AO multipole image sums 175, multipole matrices 104 on the device, orthonormalizer 115, S/H0 68) +
pre-SCF 120 + SCF 8 it 1007 (device eigensolve 786, D4 dE/dq 107) + post-SCF 656 (ATM 309 on the device, CN fold 94,
D4 pairs 48) + gradient 1048 (W 287, multipole + virial 293 on the device, H0/Pulay 143, CN chain 126, Ewald 67, KO 56,
repulsion 68). Not ported (largest first): Ewald gamma matrix (G2, 0.35-0.40 s; reciprocal part is a rank update
C C^T + S S^T over 6602 k vectors, a cuBLAS dsyrk candidate), W = C f eps C^T (0.29 s, could use the device C), AO
multipole image sums and S/H0 image sums (G1 device integral kernels, 0.24 s), H0/Pulay and CN-chain image loops
(G5 rest, 0.27 s), KO remainder (0.11 s), periodic D3 (GFN1), Ewald gradient/virial (0.07 s); G6 (virial) is ported
only where its pair loop is (ATM, multipole), the other virial terms stay on the host.

Regression after G4b (2026-11-15, test selection of the regression run below, `-j1`): `release/` 367 of 368 passed,
`release_cuda/` 638 of 639 passed; the only failure in both is the pre-existing `xtb_cpscf`; 3 tests `Not Run
(Disabled)` as before.

### G2-G6 continuation: profile at the start (2026-11-20, Claude Generated)

Binary of 45c9358c (`release_cuda/`, ABI 12), gfn2, `-gpu cuda -threads 8`, RTX 5080 idle, `-sp` + `-dump_gradient`
at verbosity 3 (no virial), one run each (ms):

| item | 216 H2O | 432 H2O |
|---|---|---|
| gamma: Ewald matrix / KO remainder | 105 / 14 | 351 / 55 |
| CN / S+H0 / orthonormalizer | 20 / 43 / 22 | 53 / 86 / 118 |
| multipole: AO dp/qp image sums / interaction matrices (device) | 54 / 21 | 184 / 96 |
| SCF 11 it: total / device eigensolve / D4 dE/dq (device) | 332 / 260 / 37 | 1256 / 984 / 112 |
| post-SCF: D4 pairs / ATM (device) / CN fold; repulsion+XB energy | 15 / 108 / 35; 34 | 37 / 217 / 95; 124 |
| gradient: W / rep+XB / H0-Pulay / Ewald / KO / multipole (device) / CN chain | 40 / 21 / 53 / 8 / 15 / 16 / 35 | 291 / 65 / 124 / 34 / 56 / 101 / 125 |
| TOTAL / wall | 1077 / 1420 | 3699 / 3949 |

MD baseline (same binary, `md.sh`: `-md -time_step 0.5 -max_time 10 -seed 7 -compute_pressure true`, wall of the
whole run / 20, incl. start-up and step 0): 216 H2O 1.04 s, 432 H2O 3.81 s per step.

Bitwise base (gate d): the system compiler and CUDA were upgraded on 2026-11-17 (gcc 16.1.1 -> 16.2.1, CUDA 13.3.1
-> 13.4.2), after the builds of 45c9358c; a rebuild of unchanged sources then differs from those binaries in the last
bits of the gfn1/gfn2 CUDA results without a cell (methanol gfn2: 15828dc5 vs 58f8f966, each run to run stable). The
base of the G2-G6 continuation is therefore 45c9358c (`git archive`) rebuilt with the current toolchain and the
`release`/`release_cuda` configuration (MKL, BLAS, march native, CUDA host compiler g++-15; without them the cell-free
gfnff results differ as well). Check: gfnff/gfn1/gfn2 x 6 structures (methanol, benzene, HCN, ammonia, caffeine,
butane) x 1/4 threads, `-sp` energy line + `-dump_gradient` file, md5 per run (36 runs per binary).

### G2 periodic Ewald gamma on the device (2026-11-20, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::ewaldGammaPeriodic` (CUDA: `XtbGpuContext::ewaldGammaPeriodic`, kernels `k_ewald_phase`,
  `k_ewald_finish`, `k_gamma_pbc`): the reciprocal part of `EwaldSum::matrix` as `A += M M^T` with
  M(i, k) = sqrt(2 w_k) [cos k.r_i | sin k.r_i] in blocks of k vectors (`cublasDsyrk`, phases by `sincos` instead
  of the host recursion table), then per atom pair i >= j the real-space erfc(a r)/r (minimum image, r < r_cut), self
  and background terms, then per shell pair the Klopman-Ohno remainder over the images and the on-atom hardness, the
  statements of `buildGammaMatrixPeriodic`. Every element is written by one thread (no atomics), cuBLAS dsyrk is
  deterministic; the nsh x nsh result is downloaded into `m_gamma` (the energy and the G1 upload use it as before).
  k vectors from the new `EwaldSum::kVectorTable()`. `CURCUMA_PBC_GPU_HOST=gamma` keeps the host loop. Plugin ABI 13.
- Time (`Coulomb gamma matrix`, 8 threads, gfn2, same binary with and without the env switch): 216 H2O 116 -> 51 ms,
  432 H2O 417 -> 80 ms (the FP64 dsyrk, about 44 GFLOP at 432 H2O, is most of it on the RTX 5080).
- Gates: `pbc_xtb_gpu_parity` extended by the 216 H2O box (structure library `water216-box.sc-s1`, registry
  `water216_box`, 4 host threads): 8/8 cells pass, gfn1 box |dE| 2.3e-13 Eh, max |dG| 2.9e-10 Eh/A, max |dXi|
  1.0e-9 Eh; gfn2 box 6.8e-13 / 7.9e-11 / 3.7e-10; the small cells as before (<= 1.4e-14 Eh, <= 1.3e-10 Eh/A,
  <= 2.3e-10 Eh); second CUDA run bitwise in 8/8. Device vs host gamma in the same binary (`-scf_threshold 1e-9`):
  216 H2O dE 0 (15 printed digits), max dG 4.4e-15 Eh/A; 432 H2O dE 0, max dG 7.6e-15 Eh/A; second device run
  md5-identical (216 and 432). Without a cell: CUDA 36/36 and CPU 36/36 md5-identical to the rebuilt base.

### G5b/G5c/G5d W, CN chain and repulsion on the device (2026-11-20, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- G5b `GpuScfBackend::energyWeightedDensity` (CUDA `residentEnergyWeightedDensity`): W = C diag(focc eps) C^T of
  `calculateGradientPeriodic` from the eigenvectors that stay on the device after the resident SCF (`k_scale_cols` +
  `cublasDgemm`, the statements of the cell-free device gradient), downloaded into the host W. Used only when the
  host C came from the device finalize of the same SCF (`XTB::m_pbc_dev_wfn`, reset per `Calculation`).
  `CURCUMA_PBC_GPU_HOST=wmat`.
- G5c `cnChainGradientPeriodic` (kernel `k_cnchain_pbc<WANT_V>`): section 4 (CN chain rule of the H0 CN over the
  images, 25 Bohr), one thread per pair, image sum in registers, gradient by `gfix_add`, virial by the fixed-order
  block tree of G5a. `CURCUMA_PBC_GPU_HOST=cnchain`.
- G5d `repulsionPeriodic` (kernels `k_rep_pbc<GRAD, WANT_V>`, `k_rep_rows`): the repulsion energy
  (`calcRepulsionEnergyPeriodic`, pair sums written per element, rows summed in j order, rows added in atom order on
  the host) and section 1 of the gradient (fixed point, virial with the self images at weight 1/2).
  `CURCUMA_PBC_GPU_HOST=rep`. The GFN1 halogen bond stays on the host (no XB system in the tests).
- Plugin ABI stays 13 (G2, G5b-d in one ABI step, uncommitted in between).
- Time (8 threads, gfn2, `-scf_threshold 1e-9`, same binary with and without `CURCUMA_PBC_GPU_HOST=wmat,cnchain,rep`):

| item (ms) | 216 H2O host -> device | 432 H2O host -> device |
|---|---|---|
| W | 39 -> 8 | 286 -> 41 |
| repulsion energy (post-SCF `entropy/repulsion/halogen bond`) | 35 -> 2 | 125 -> 4 |
| repulsion gradient (+XB) | 22 -> 2 | 73 -> 4 |
| CN chain | 19 -> 1 | 59 -> 3 |

- Gates: `pbc_xtb_gpu_parity` 8/8 (gfn2 216 H2O |dE| 1.4e-12 Eh, max |dG| 7.9e-11 Eh/A, max |dXi| 3.7e-10 Eh; gfn1
  box 2.3e-13 / 2.9e-10 / 1.0e-9; small cells unchanged), second CUDA run bitwise 8/8; device vs host in the same
  binary: 216 H2O dE 7e-13 Eh, max dG 1.1e-14 Eh/A, 432 H2O dE 2.7e-12 Eh (1e-15 relative), max dG 1.4e-14 Eh/A,
  second device run md5-identical; FD of the assembled surface on the device (water dimer, 8 A cube, -gpu cuda,
  h = 1e-4 A, all 18 coordinates): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A (the CPU FD gate level of P3); `pbc_xtb_*`/`ewald*`
  9/9 in `release/` and `release_cuda/`; without a cell CPU 36/36 and CUDA 36/36 md5 to the rebuilt base.
- MD (216 H2O, 20 steps of 0.5 fs, `-seed 7 -compute_pressure true`, all stages on the device vs
  `CURCUMA_PBC_GPU_HOST=all`): default SCF threshold: E_pot -1096.551628 / -1096.551629, T 462.483528 / 462.483513 K,
  P 14765.51 / 14765.52 bar (the default SCF convergence, about 1e-6 Eh/A in the forces, carries the rounding
  difference of the two paths into the trajectory); with `-scf_threshold 1e-9`: E_pot -1096.551628 both, T 462.483544
  both, P 14765.49 both (6 printed decimals). n = 1 run each.

### G2-G6 timing after G2/G5b-d (2026-11-20, Claude Generated)

MD step = wall of the 20-step run / 20 (`md.sh`, as at the start), RTX 5080, 8 threads, machine shared (load 5-7), one
run each:

| box | base 45c9358c | after G2 + G5b-d | same binary, every ported stage on the host (`all`) |
|---|---|---|---|
| 216 H2O | 1.04 s | 0.81 s | 1.78 s |
| 432 H2O | 3.81 s | 3.13 s | - (`gamma,wmat,cnchain,rep` on the host: 4.23 s, noise of the shared machine) |

Remaining on the host (432 H2O `-sp`, ms): device eigensolve 0.98 s of the SCF (device), AO multipole image sums 184
and S/H0 86 (G1 device integrals), H0/Pulay gradient 124-132 (needs the image-shifted CGTO overlap and multipole
derivative kernels; not started), orthonormalizer 118, Ewald gradient 33 and KO gradient 34, D4 CN fold 95, periodic D3
(GFN1), halogen bond (GFN1), the virial terms of the H0/Pulay, Ewald and dispersion loops.

Regression after G2/G5b-d (2026-11-20, test selection of the regression run below, `-j1`): `release/` 379 of 380,
`release_cuda/` 650 of 651 passed; the only failure in both is the pre-existing `xtb_cpscf`.

### G2-G6 continuation 2: profile at the start (2026-11-21, Claude Generated)

Binary of dcedbfbd (`release_cuda/`, ABI 13), gfn2, `-gpu cuda -threads 8`, RTX 5080 idle, verbosity 3, one run each
(ms). `-sp` = `-sp` + `-dump_gradient` (no virial); MD = one step of `-md ... -compute_pressure true` (with virial).

| item | 432 `-sp` | 432 MD step |
|---|---|---|
| CN / S+H0 / orthonormalizer (host Eigen LLT) | 55 / 94 / 142 | 55 / 75 / 115 |
| gamma (device) / AO dp/qp image sums (host) / multipole matrices (device) | 79 / 254 / 115 | 48 / 256 / 110 |
| pre-SCF upload of H0/S/L + 9 multipole matrices | 187 | 164 |
| SCF: total / device eigensolve / D4 dE/dq | 1241 (11 it) / 985 / 117 | 954 (8 it) / 740 / 109 |
| post-SCF: ATM (device) / CN fold / D4 pairs; host Fock | 219 / 103 / 39; 55 | 287 / 101 / 69; 50 |
| gradient: H0/Pulay / multipole (device) / Ewald / KO / W | 128 / 102 / 34 / 35 / 54 | 128 / 272 / 72 / 35 / 52 |
| TOTAL | 3046 | 2910 |

Device eigensolve (`CURCUMA_GPU_PROFILE`, 432 `-sp`): 10 FP32 solves (strsm reduction about 34 ms, ssyevd 33 ms,
back-transform 1.6 ms each) and one FP64 solve (dtrsm reduction 100 ms, dsyevd 176 ms, back-transform 24 ms). The
device pseudo-diagonalisation (on for the cell-free resident loop) is off in the host-driven periodic loop
(`in_resident_step` gate); enabling it there needs the host occupation and convergence logic to accept unsorted
virtual eigenvalues (not done). The host-side integral chain (S/H0, Cholesky, AO multipole sums, upload, about
0.65 s per 432 step) was the largest block that could move without touching the eigensolver, hence G1b first.

### G1b periodic S/H0, AO multipole integrals and Cholesky on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::beginComputedPeriodic` (CUDA `XtbGpuContext::computeIntegralsPeriodic`, kernels `k_overlap_h0_pbc`,
  `k_multipole_ints_pbc`): one thread per AO pair, the statements of `getHamiltonianH0Periodic` and of steps 1 + 2 of
  `setupMultipolePeriodic` (on-atom block first, then the images in the `LatticeImageList` order, minimum image and
  r2 without FMA as the other periodic kernels, origin shift with the block's own overlap, traceless transform at
  the end); then L = chol(S) by cuSOLVER dpotrf with the probe of the cell-free build. Dense storage, one device,
  s/p shells only (a cell refuses d shells). The host keeps the periodic CN/self-energies (input) and the gamma.
- Host side: `XTB::m_pbc_sx_deferred` defers the host S/H0/L (downloaded by the first consumer, otherwise the
  periodic host build); gamma-only consumers check `ensureHostGamma`; the periodic AO multipole integrals are
  deferred (`setupMultipolePeriodic(true)`), the host-driven device loop reads neither; the post-SCF band energy is
  the device Tr(P H0) of the last step; m_F is not built. Two cell leaks of the device-integral flag were closed on
  the way (gamma download from the device, GFN1 resident loop); both are now `!m_pbc`/`!pbc_dev_ints`.
  `CURCUMA_PBC_GPU_HOST=ints` keeps the host build and upload; `CURCUMA_PBC_INTS_CHECK=1` prints max |dS|, |dH0| of
  device vs host (water dimer 8 A: 1.3e-15, 6.9e-16). Plugin ABI 13 -> 14.
- Device time (432 H2O, `CURCUMA_GPU_PROFILE`): S/H0 43 ms, multipole 26 ms, Cholesky 52 ms (FP64 dpotrf).
- Gates: `pbc_xtb_gpu_parity` 8/8 (gfn2 216 H2O |dE| 4.1e-12 Eh, max |dG| 7.9e-11 Eh/A, max |dXi| 3.7e-10 Eh; gfn1
  box 3.6e-12 / 2.9e-10 / 1.0e-9; small cells <= 1.2e-14 / 1.3e-10 / 2.3e-10), second CUDA run bitwise 8/8; device vs
  `ints` on the host in the same binary (`-scf_threshold 1e-9`): 216 H2O dE 2.7e-12 Eh, max dG 1.1e-14 Eh/A, 432 H2O
  dE 1.1e-11 Eh (5e-15 relative), max dG 1.5e-14 Eh/A, second device run md5-identical (216 and 432); GPU FD of the
  assembled surface (water dimer 8 A, h = 1e-4 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; `pbc_|ewald` ctests 28/28
  (`release/`) and 29/29 (`release_cuda/`); without a cell CPU 36/36 and CUDA 36/36 md5 to the rebuilt base; MD
  216 H2O 20 steps `-scf_threshold 1e-9`: E_pot -1096.551628, T 462.483544 K, P 14765.49 bar, identical to the
  `CURCUMA_PBC_GPU_HOST=all` run and to the G5b-d result.
- Time (RTX 5080 idle, 8 threads, one run each): 432 `-sp` TOTAL 3046 -> 2359 ms (same binary with `ints`: 2770 ms);
  432 MD step TOTAL 2910 -> 2258 ms; MD wall per step (`md.sh`, 20 steps incl. start-up): 216 H2O 0.79 -> 0.70 s,
  432 H2O 2.84 -> 2.40 s (before = same binary with `ints`; the 0.81/3.13 s of G5b-d were on a loaded machine).

Remaining at 432 H2O (MD step, ms): device eigensolve 740 (8 it), multipole gradient + virial on the device 274
(102 without the virial), ATM on the device 287, H0/Pulay gradient 122 (host), D4 CN fold 101 (host), interaction
matrices 92 (device, mostly the 18 x 13 MB download), Ewald gradient + virial 68, CN 55 (host), Cholesky 52, KO 33.

### G1c device pseudo-diagonalisation in the host-driven periodic loop (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- The periodic CUDA SCF is the host-driven device loop; the device pseudo-diagonalisation (`-scf_pseudo_diag`, CUDA
  default on: one first-order occupied-virtual rotation of the previous FP32 eigenvectors plus Cholesky
  re-orthonormalisation instead of the full FP32 solve) was gated to the fully resident loop. New
  `GpuScfBackend::setHostLoopPseudo` hands the gates (closed shell, n_elec, nocc, T_el, max|dq| of the previous step)
  to the device for each step of that loop with a cell; the device gates are unchanged (gap > 30 kT, step size,
  `scf_pseudo_diag_max_dq`, `max_steps`). Convergence is accepted only on FP64 steps (`!m_eig_fp32`), which are
  full solves; the host Fermi filling does not need sorted virtual eigenvalues. Open shell: off.
  `CURCUMA_PBC_GPU_HOST=pseudo` keeps every step a full solve. Cell-free paths unchanged (the flag is set only with
  a cell and reset before and after every SCF). Plugin ABI 14 -> 15.
- 432 H2O `-sp` (`CURCUMA_GPU_PROFILE`): 7 of 9 FP32 steps were pseudo steps; solve eigen 977 -> 713 ms, SCF 11 -> 10
  iterations, TOTAL 2359 -> 2017 ms. MD step (432, verbosity 3): solve eigen 740 -> 568 ms, TOTAL 2258 -> 2079 ms.
- Gates: `pbc_xtb_gpu_parity` 8/8 (gfn2 216 H2O |dE| 4.1e-12 Eh, max |dG| 1.0e-10 Eh/A, max |dXi| 1.3e-9 Eh; gfn1 box
  3.9e-12 / 1.3e-10 / 4.9e-10), second CUDA run bitwise 8/8; device vs `pseudo` (full solves) in the same binary
  (`-scf_threshold 1e-9`): 216 H2O dE 0 (17 iterations vs 18), max dG 1.1e-10 Eh/A; 432 H2O dE 4.5e-13 Eh (17 vs 19),
  max dG 7.9e-11 Eh/A; second device run md5-identical; GPU FD (dimer 8 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; without
  a cell CUDA 36/36 md5 to the base; MD 216 H2O 20 steps with `-scf_threshold 1e-9`: E_pot -1096.551628, T
  462.483544 K, P 14765.49 bar (as G1b and the host path). With the default threshold the 20-step MD differs from
  the full-solve run in the last printed digits (E_pot -1096.551629 / -1096.551628, T 462.483435 / 462.483511 K,
  P 14765.55 / 14765.50 bar), the known SCF-convergence level (n = 1 each).
- MD wall per step (`md.sh`, one run each, load 1.4): 216 H2O 0.70 -> 0.65 s, 432 H2O 2.41 -> 2.20 s (before = same
  binary with `pseudo`).

Regression after G1b/G1c (2026-11-21, test selection of the regression run below, `-j1`): `release/` 379 of 380,
`release_cuda/` 650 of 651 passed; the only failure in both is the pre-existing `xtb_cpscf`; without a cell CPU
36/36 md5 to the rebuilt base after G1c as well.

### G2-G6 continuation 3: profile at the start (2026-11-21, Claude Generated)

Binary of 058ab45f (`release_cuda/`, ABI 15), gfn2, `-gpu cuda -threads 8`, RTX 5080 idle, verbosity 3 with
`CURCUMA_GPU_PROFILE=1`, second step of a `-md -compute_pressure true` run (ms):

| item | 216 H2O | 432 H2O |
|---|---|---|
| SCF 8 it: total / solve eigen (Fock + eigensolve + density + moments) | 179 / 116 | 797 / 568 |
| post-SCF D4: pairs / ATM (device) / CN fold (host) | 27 / 145 / 35 | 59 / 285 / 93 |
| gradient: W / H0-Pulay / Ewald / KO / multipole incl. virial (device) | 7 / 51 / 18 / 10 / 33 | 40 / 123 / 67 / 33 / 272 |
| TOTAL | 597 | 2096 |

Eigensolve split (432, `-sp`, stream-synchronised profile marks added for this): the FP64 GEMM of the density
P = C occ C^T is 28 ms per SCF iteration (water: nocc = 1728 = 2/3 of nao = 2592), more than a whole pseudo step
(about 7 ms); one FP64 full solve per SCF (dtrsm reduction 51, dsyevd 175, back-transform 24 ms). Occupied-subspace
ideas for the FP64 step (syevdx, subspace/Chebyshev iteration, Rayleigh-Ritz in the occupied block) do not pay
here: with nocc = 2/3 nao every occupied-space GEMM costs about as much as the full solve (T = F C_o alone is
2 nao^2 nocc = 23 GFLOP FP64, 30 ms at the 0.75 TFLOP/s measured for cuBLAS FP64 on the RTX 5080), and the gradient
needs exact occupied eigenpairs (W). Measured but not used: `-scf_gpu_partial_diag` does not shorten the FP64 dsyevd
with a cell (175 ms either way); the FP64 pseudo step (`-scf_pseudo_diag_fp64`) costs 98 + 109 ms (n x n GEMMs),
not exact eigenvectors. Hence E1 below (density) instead of a new eigensolver.

### E1/A1/M1/M2 density complement, ATM per triple class, multipole k sums by structure factors (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **E1** (eigensolver step): closed-shell density of the host-driven periodic loop as P = 2 (S^-1 - C_v C_v^T)
  (`Impl::densityComplement`, dsyrk over the nv = nao - nocc virtual columns, n^2 nv instead of 2 n^2 nocc flops),
  taken only when every occupied orbital has occ = 2.0 exactly and all n columns of C are eigenvectors (full or
  pseudo step, not a partial solve); S^-1 by dpotri once per Cholesky factor (`l_generation`). Any failure takes
  the GEMM. New `GpuScfBackend::setHostLoopDensityComplement` (set per step with a cell, reset before/after the
  SCF), `CURCUMA_PBC_GPU_HOST=dcompl` keeps the GEMM; `CURCUMA_PBC_DENSITY_CHECK=1` prints max |dP| and Tr(PS) of
  both forms: FP64 step 1.3e-14, FP32 steps 1e-6 (both forms then carry the FP32 rounding of C^T S C = I, electron
  count off by 1e-4 in opposite directions; the converged FP64 step is unaffected). 432 H2O: 28 -> 11 ms per
  iteration. Plugin ABI 15 -> 16.
- **A1** (ATM): `k_d4_atm_pbc_u` takes each translation class of triples once, in the views of its members with the
  smallest atom index (list suffix x >= a, weight 1/(1 + [x = a] + [y = a])), gradient and dE/dCN of all three
  members (outer entry in registers, inner entry by a fixed-order warp sum, gfix_add), sqrt(C6) and dC6/dCN ratios
  read [y][x] (coalesced), one rsqrt instead of sqrt + two divisions; e_atom and the virial are returned x3 so the
  caller's 1/3 stays. Not bitwise to the per-member kernel (order), integer atomics only. `CURCUMA_PBC_GPU_HOST=
  triview` keeps `k_d4_atm_pbc_w`. Triple kernel (432, MD step with virial): 249 -> 150 ms; the FP64 algebra of
  the triple (cbrt, damping, three angle derivatives) is the remaining cost.
- **M1/M2** (multipole gradient): the reciprocal part of the multipole Ewald gradient and strain derivative in
  closed form over structure factors (`k_mp_sf`: Q, D = sum (k.m) e, T = sum (k Theta k) e, M_a, U_a = sum
  (Theta k)_a e per k; `k_mp_kvir`: per-k strain terms; `k_mp_kgrad`: per-atom gradient, both fixed-order block
  sums), O(N N_k) instead of O(N^2 N_k); the pair kernel `k_mp_grad_pbc<WANT_V, KV, KG>` then runs only the direct
  sum (the old instantiations unchanged); the constant dipole term (fac/6) |sum m|^2 / 2 on the virial diagonal is
  added on the host. `CURCUMA_PBC_GPU_HOST=mppair` keeps the pair kernel. 432: 272 -> 41 ms with virial,
  102 -> 40 ms without.
- Gates (one binary, new vs `CURCUMA_PBC_GPU_HOST=dcompl,triview,mppair` = the code of 058ab45f): `pbc_xtb_gpu_parity`
  8/8 (gfn2 216 box |dE| 4.1e-12 Eh, max |dG| 1.0e-10 Eh/A, max |dXi| 1.7e-9 Eh; gfn1 box 3.6e-12 / 6.2e-11 /
  1.0e-9; small cells <= 9e-15 / 1.2e-10 / 1.2e-10), second CUDA run bitwise 8/8; `pbc_|ewald` 29/29 in
  `release_cuda/`; `-sp -scf_threshold 1e-9` (E1 against `dcompl`): 216 H2O dE 0, 432 H2O dE 4.5e-13 Eh, same 17
  iterations, max dG 5.9e-11 / 4.8e-11 Eh/A; A1 against `triview` max dG 3.5e-14 Eh/A, M2 against `mppair` 2.3e-14
  Eh/A, second device run md5-identical (216, 432); GPU FD (dimer 8 A, h = 1e-4 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A;
  NVE 216 H2O, 100 steps of 0.5 fs, `-thermostat none -scf_threshold 1e-9`, E_pot per step (`CURCUMA_XTB_ETRACE=1`,
  new diagnostic, full precision) new vs old: max |dE_pot| 8.8e-10 Eh over 101 energies; MD 216 H2O 20 steps
  `-scf_threshold 1e-9`: E_pot -1096.551628, T 462.483544 K, P 14765.49 bar (as G1c and the host path); without a
  cell CPU 36/36 and CUDA 36/36 md5 to the rebuilt base.
- Time (RTX 5080, 8 threads, load 1.5, same binary): MD wall per step (`md.sh`, 20 steps incl. start-up) 216 H2O
  0.66 -> 0.58 s, 432 H2O 2.20 -> 1.74 s; 432 MD step at verbosity 3: TOTAL 2096 -> 1629 ms (solve eigen 568 -> 444,
  ATM 285 -> 189, multipole gradient 272 -> 41).

### C1 periodic D4 CN chain rule on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::d4CnFoldPeriodic` (CUDA `k_d4cnfold_pbc<WANT_V>`): `addD4CovalentCNGradientPeriodic` (dE/dCN of the
  D4 EN-weighted covalent CN over the images of the 30 Bohr D4 CN cutoff) with the layout of the G5c CN chain kernel
  (one thread per pair, image sum in registers, gradient by gfix_add, virial by the fixed-order block tree, self
  images only in the virial), the constants from `d4CovalentCNTables`. `CURCUMA_PBC_GPU_HOST=cnfold` keeps the
  host loop. Plugin ABI 16 -> 17.
- Time (432 H2O): CN fold 95 -> 3.3 ms; 216 H2O 35 -> 1.1 ms.
- Gates: device vs `cnfold` (`-scf_threshold 1e-9`): 216 H2O dE 0, max dG 4.9e-16 Eh/A; 432 H2O dE 0, max dG
  4.0e-16 Eh/A; second device run md5-identical; `pbc_xtb_gpu_parity` 8/8 (values as E1/A1/M1/M2, the D4 CN fold
  enters below 1e-15), second CUDA run bitwise 8/8, `pbc_|ewald` 29/29 (`release_cuda/`), GPU FD gfn1 8.1e-9, gfn2
  8.9e-9 Eh/A, NVE 216 H2O 100 steps (`-scf_threshold 1e-9`) against `cnfold`: max |dE_pot| 1.9e-11 Eh, MD 216 H2O 20
  steps tight: E_pot -1096.551628, T 462.483544 K, P 14765.49 bar; without a cell CPU 36/36 and CUDA 36/36 md5 to the
  rebuilt base.
- MD wall per step (`md.sh`, load 1.8): 216 H2O 0.58 -> 0.54 s, 432 H2O 1.74 -> 1.65 s.
- Not ported, with the reason: the H0/Pulay gradient (123 ms at 432 H2O, host) needs image-shifted CGTO overlap and
  multipole-integral derivative kernels plus the periodic self-energy CN chain; the largest remaining port, not
  started in this continuation (effort against the remaining budget). Also open: Ewald gradient + virial (67 ms
  with virial, host), KO remainder (33 ms, host), CN (53 ms, host), the ATM triple algebra (FP64-bound, 150 ms).

Regression after E1/A1/M1/M2/C1 (2026-11-21, test selection of the regression run below, `-j1`): `release/` 379 of
380, `release_cuda/` 650 of 651 passed; the only failure in both is the pre-existing `xtb_cpscf`.

### G2-G6 continuation 4: profile at the start (2026-11-21, Claude Generated)

Binary of 87214d0d (`release_cuda/`, ABI 17), `-gpu cuda -threads 8`, RTX 5080 idle, verbosity 3 with
`CURCUMA_GPU_PROFILE=1`, second step of a `-md -compute_pressure true` run (ms, n = 1 each):

| item | gfn2 216 H2O | gfn2 432 H2O | gfn1 432 H2O |
|---|---|---|---|
| setup: CN (host) / S+H0 / gamma / multipole setup + matrices | 16 / 31 / 18 / 37 | 53 / 79 / 47 / 182 | 51 / 226 / 53 / - |
| SCF: total / solve eigen | 158 / 101 | 660 / 440 | 970 / 952 |
| post-SCF: D4 pairs / ATM (device) / D3 (host, gfn1) | 43 / 119 / - | 56 / 186 / - | - / - / 855 |
| gradient: W / H0-Pulay (host) / Ewald (host) / KO (host) / multipole / CN chain | 7 / 52 / 18 / 10 / 11 / 1 | 40 / 123 / 67 / 33 / 41 / 4 | 83 / 161 / 68 / 83 / - / 3 |
| TOTAL | 510 | 1540 | 2632 |

1 % of the step: 5 ms (gfn2 216), 15 ms (gfn2 432), 26 ms (gfn1 432). Above it on the host: H0/Pulay gradient
(8-10 %), Ewald gradient + virial (3-4 %), KO remainder (2-3 %), CN (3 %), and for gfn1 the periodic D3 (32 % of
the gfn1 step); the W download is part of the W item (54 MB at 432 H2O). Halogen bond: no XB atoms in water
(0 ms), measured separately on its own cell.

### H1 periodic H0/Pulay gradient on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `GpuScfBackend::h0PulayGradientPeriodic` (CUDA `k_grad_h0_pulay_pbc<WANT_V, MP>`): section 2b of
  `calculateGradientPeriodic`, one thread per AO pair with atom(mu) <= atom(nu), per image the image overlap and its
  derivative at x_i - d, the shpoly term, with MP the GFN2 multipole-integral Pulay term (statements of
  `d_grad_h0_pulay_pair`, dR = -d), images and r2 as `k_overlap_h0_pbc`; same atom with weight 1/2, dE/dCN always,
  the derivative only for the virial. Gradient and dE/dCN by gfix_add, virial by the fixed-order block tree. P is the
  resident dP, W is built on the device from the resident dC (dsyrk W = -Cs Cs^T when every focc eps < 0, else the
  dgemm) and is no longer downloaded; on a failed call the host builds W and runs its loop. Token `h0grad`.
  The on-site CN term (2a) stays on the host (O(nao)). Plugin ABI 17 -> 18.
- Time (432 H2O, MD step, `CURCUMA_GPU_PROFILE`): W 40 + H0/Pulay 123 ms (host) -> W 17 + kernel 60 ms.
- Gates (one binary, new vs `CURCUMA_PBC_GPU_HOST=h0grad`): `pbc_xtb_gpu_parity` 8/8 (gfn2 216 box |dE| 4.1e-12 Eh,
  max |dG| 1.0e-10 Eh/A, max |dXi| 1.7e-9 Eh; gfn1 box 3.6e-12 / 6.2e-11 / 1.0e-9), second CUDA run bitwise 8/8;
  `pbc_|ewald` 29/29 (`release_cuda/`); `-sp -scf_threshold 1e-9`: 216 H2O dE 0, max dG 1.5e-14 Eh/A; 432 H2O dE 0,
  max dG 1.9e-14 Eh/A; second device run md5-identical (216, 432); GPU FD (dimer 8 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A;
  NVE 216 H2O 100 steps (`-scf_threshold 1e-9`) against `h0grad`: max |dE_pot| 2.6e-11 Eh; MD 216 H2O 20 steps tight:
  E_pot -1096.551628, T 462.483544 K, P 14765.49 bar (unchanged); without a cell CPU 36/36 and CUDA 36/36 md5 to the
  rebuilt base.
- MD wall per step (`md.sh`, load 1.0-1.7, before = same binary with `h0grad`): 216 H2O 0.56 -> 0.51 s, 432 H2O
  1.63 -> 1.53 s.
- Open: the kernel recomputes the shell-pair primitive work for every AO of a p shell (9x for p-p); a shell-pair
  blocked variant would cut the 60 ms further (not done).

### H2/H3 periodic Ewald and Klopman-Ohno gradient, periodic CN on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **H2** `GpuScfBackend::ewaldGradientPeriodic`: point-charge Ewald gradient and real + reciprocal strain derivative
  at q_at (`k_ewg_real` per pair under the minimum image, `k_ewg_sf` structure factor per k by a block tree,
  `k_ewg_kvir`, `k_ewg_kgrad` per atom in k order; the formulas of `EwaldSum::realSpaceRange/reciprocalRange/
  *VirialRange`, phases by sincos instead of the recursion table); the background virial stays on the host (O(1)).
  `koGradientPeriodic` (`k_ko_grad_pbc`): the Klopman-Ohno remainder loop per shell pair js <= is over the images of
  the switch radius, weights and self images as the host loop. Tokens `ewgrad`, `kograd`.
- **H3** `GpuScfBackend::cnPeriodic` (`k_cn_pbc`, one block per atom, threads over j and its images, fixed-order
  block tree): `computeCoordinationNumbersPeriodic` (GFN1/GFN2 counting). Token `cn`. Plugin ABI 18 -> 19.
- Time (432 H2O, MD step): Ewald 67 -> 7.5 ms, KO 33 -> 2.5 ms, CN 53 -> 6 ms (a first version with one thread per
  atom took 52 ms on the device: 1296 threads do not fill the card).
- Gates (one binary, new vs `CURCUMA_PBC_GPU_HOST=ewgrad,kograd,cn`): `pbc_xtb_gpu_parity` 8/8 (values as H1),
  second CUDA run bitwise 8/8; `pbc_|ewald` 29/29 (`release_cuda/`); `-sp -scf_threshold 1e-9`: 216 H2O dE 0, max dG
  1.4e-14 Eh/A; 432 H2O dE 4.5e-13 Eh, max dG 1.8e-14 Eh/A; second device run md5-identical (216, 432); GPU FD (dimer
  8 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; NVE 216 H2O 100 steps (`-scf_threshold 1e-9`): max |dE_pot| 2.2e-11 Eh; MD
  216 H2O 20 steps tight: E_pot -1096.551628, T 462.483544 K, P 14765.49 bar (unchanged); without a cell CPU 36/36
  and CUDA 36/36 md5 to the rebuilt base.
- MD wall per step (`md.sh`, before = same binary with the three tokens): 216 H2O 0.51 -> 0.47 s, 432 H2O 1.55 ->
  1.39 s.

### H4/H5 periodic GFN1 D3 and periodic D4 pair term on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **H4** `GpuScfBackend::d3DispersionPeriodic`: `calcD3DispersionPeriodic` + `D3ParameterGenerator::
  getEnergyAndGradientPeriodic` with the tables of `buildDeviceTables` (`k_d3_cn_pbc` one block per atom over the CN
  images, `k_d3_weights` unchanged, `k_d3_pairs_pbc` one thread per pair j <= i over the pair images with energy,
  gradient, virial and dE/dCN in fixed point, `k_d3_fold_pbc` the CN chain rule); host path with an element without
  D3 data. Token `d3`.
- **H5** `GpuScfBackend::d4PairsPeriodic` (`k_d4_pairs_pbc`): the pair term of `D4Evaluator::computeEnergyAndGradient
  Periodic` (energy, gradient, dE/dCN, dE/dq, virial; dftd4 weights) from the host reference weights
  (`buildRefWFlat` with dWc, O(N)) and the resident reference C6 cache of `beginDispersion`. Token `d4pair`.
  Plugin ABI 19 -> 21.
- Halogen bond with a cell: not ported and not portable as a test case: the GFN1 donors Br and I (and Cl) carry a d
  shell, and a cell refuses d shells, so `addHalogenBondGradientPeriodic` never has a donor (0 ms in every run).
  `pbc_xtb_gpu_parity` gained caffeine in a 14 A cube (four element types in the D3/D4 tables) instead.
- Time (432 H2O, MD step): gfn1 D3 855 -> 18 ms; gfn2 D4 pairs 56 -> 5 ms.
- Gates (one binary, new vs `CURCUMA_PBC_GPU_HOST=d3,d4pair`): `pbc_xtb_gpu_parity` 10/10 (new caffeine cell: gfn1
  |dE| 0, max |dG| 3.7e-10 Eh/A, max |dXi| 2.1e-9 Eh; gfn2 7.1e-15 / 6.9e-10 / 4.1e-9; the other cells as H1),
  second CUDA run bitwise 10/10; `pbc_|ewald` 29/29; `-sp -scf_threshold 1e-9`: gfn2 216 H2O dE 0, max dG 1.1e-14
  Eh/A, 432 H2O dE 0, 1.7e-14 Eh/A; gfn1 216 H2O dE 0, 1.6e-14 Eh/A, 432 H2O dE 0, 2.2e-14 Eh/A; second device run
  md5-identical (all four); GPU FD (dimer 8 A): gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; NVE 216 H2O 100 steps tight: gfn2 max
  |dE_pot| 2.2e-11 Eh, gfn1 3.3e-10 Eh; MD 216 H2O 20 steps tight: gfn2 unchanged (E_pot -1096.551628, T 462.483544
  K, P 14765.49 bar), gfn1 new = old (E_pot -1247.843278, T 385.040039 K, P 8768.74 bar); without a cell CPU 36/36 and
  CUDA 36/36 md5 to the rebuilt base.
- MD wall per step (`md.sh`, before = same binary with the tokens): gfn2 216 H2O 0.47 -> 0.45 s, 432 H2O 1.41 -> 1.35
  s; gfn1 216 H2O 0.63 -> 0.52 s, 432 H2O 1.99 -> 1.68 s.

### D1 in-SCF periodic D4 dE/dq, one block per atom; A2/E2 measured and not taken (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **D1** `k_d4_dedq_pbc_b`: the G4b gather with one block per atom (threads over j, fixed-order block tree) instead of
  one thread per atom (1296 threads left most of the card idle). Token `dedq1` keeps the old launch. No interface
  change (ABI 21). D4 share of the potential build (432 H2O, MD step): 15.5 -> 12.0 ms per iteration.
  Gates (new vs `dedq1`): parity 10/10 (gfn2 caffeine |dE| 1.4e-14 Eh, the rest as H4/H5), bitwise 10/10, `pbc_|ewald`
  29/29, `-sp -scf_threshold 1e-9` 216 / 432 H2O dE 0, max dG 1.2e-14 / 1.1e-14 Eh/A, run to run md5-identical, GPU FD
  8.1e-9 / 8.9e-9 Eh/A, NVE 100 steps max |dE_pot| 2.3e-11 Eh, MD 20 steps tight unchanged, no-cell 36/36 + 36/36 md5
  to the base. MD wall per step: 216 H2O 0.450 -> 0.438 s, 432 H2O 1.354 -> 1.345 s (n = 1 each).
- **A2 (ATM cbrt), not taken**: q^(16/3) = q^5 cbrt(q) in `k_d4_atm_pbc_u`. An FP32 cbrt seed plus one FP64 Newton
  step gave ATM 190 ms against 187 ms with the FP64 cbrt (432 H2O, MD step, n = 1); replacing cbrt by nothing at all
  (ceiling test, wrong physics, not committed) gave 179 ms, i.e. at most 8 ms = 0.6 % of the step. Below the 1 %
  threshold; the FP64 algebra of the three angle derivatives and the damping is the rest.
- **E2 (FP64 eigensolver), not taken**: cuSOLVER on the RTX 5080, n = 2592 (the 432 H2O nao), random symmetric
  matrix, FP64, n = 2-3 repetitions: dsyevd 180 ms, Xsyevd 180 ms (identical eigenvalues), syevdx all 180 ms, syevdx
  lowest 2/3 (= nocc) 168 ms, syevj 905 ms, dsytrd alone 79 ms (44 % of dsyevd). No variant is shorter by more than
  7 %, and the partial one does not give the virtual vectors that the complement density E1 and the pseudo steps
  need. Rayleigh-Ritz / subspace iteration: as continuation 3 (nocc = 2/3 nao, every occupied-space GEMM costs about
  a full solve). Stream overlap of the gradient kernels: each of the large ones (H0/Pulay 6.7 M threads, multipole,
  ATM) fills the device; overlap of host and device work inside the host-driven SCF iteration is not possible without
  changing the iteration (the host potential needs the density of the same step). Program: scratchpad
  `eig/bench_eig.cu` (not in the repository).

### Continuation 4: result and what stays on the host (2026-11-21, Claude Generated)

MD wall per step (`md.sh`, 20 steps incl. start-up, 8 threads, RTX 5080, n = 1 each; "before" of every stage = same
binary with the stage's tokens):

| stage | gfn2 216 H2O (s) | gfn2 432 H2O (s) |
|---|---|---|
| start (87214d0d, C1) | 0.54-0.56 | 1.63-1.65 |
| H1 H0/Pulay gradient | 0.56 -> 0.51 | 1.63 -> 1.53 |
| H2/H3 Ewald, KO, CN | 0.51 -> 0.47 | 1.55 -> 1.39 |
| H4/H5 D3 (gfn1), D4 pairs | 0.47 -> 0.45 | 1.41 -> 1.35 |
| D1 D4 dE/dq gather | 0.450 -> 0.438 | 1.354 -> 1.345 |

gfn1 (H4): 216 H2O 0.63 -> 0.52 s, 432 H2O 1.99 -> 1.68 s. Profile of the 432 H2O gfn2 MD step after D1 (verbosity 3,
`CURCUMA_GPU_PROFILE`): TOTAL about 1240 ms; device: eigensolve 440 ms (8 it), ATM 187, H0/Pulay 60 + W 17, multipole
gradient 41, S/H0 43, multipole integrals 27, Cholesky 57.

Still on the host (432 H2O gfn2 MD step):

| item | ms | why it stays |
|---|---|---|
| host-driven SCF iteration ("host gap" of the device profile: potential from the downloaded multipole matrices, D4 reference weights, Broyden mixing, energies) | about 37 per iteration, 26 % of the step | the periodic SCF is the host-driven device loop (G1); moving it needs the fully resident loop with a cell (multipole potential on the device from the G3 matrices instead of their 18 x 13 MB download, device Broyden); not started, the largest remaining item |
| multipole interaction matrices download (G3) | about 90 | consumer is the host potential above |
| on-site CN term (2a), Ewald background virial, constant dipole virial term | < 1 | O(N) |
| D4 reference weights and ATM C6 (`buildRefWFlat`, `buildAtmC6Flat`) | about 6 | O(N) / O(N^2 49), < 1 % |
| halogen bond | 0 | cannot run with a cell (donors Br/I carry d shells, a cell refuses them) |
| remaining virial terms (G6) | 0 | every term of `calculateGradientPeriodic` now has its virial on the device (H1, H2, H4, H5 with G5a-d, C1, A1) |

Regression after H1-H5/D1 (2026-11-21, test selection of the regression run below, `-j1`): `release/` 379 of 380,
`release_cuda/` 650 of 651 passed; the only failure in both is the pre-existing `xtb_cpscf`.

### R0 profile of the host-driven periodic SCF iteration (2026-11-21, Claude Generated)

Binary of ade60896 (`release_cuda/`, ABI 21), gfn2, `-gpu cuda -threads 8`, RTX 5080 idle, second step of a
`-md -compute_pressure true` run, verbosity 3 with `CURCUMA_GPU_PROFILE=1` (ms, n = 1 each):

| item | 216 H2O | 432 H2O |
|---|---|---|
| SCF (8 iterations) | 160 | 671 |
| iteration wall: first (FP32 full solve) / middle (FP32 pseudo steps) / last (FP64 full solve) | 51 / 7.8 / 61 | 202 / 32.6 / 272 |
| host potential build per iteration (gamma q_sh, third order, multipole potential from the host matrices, D4 dE/dq incl. host W/dWq and the device gather) | 4.6 (D4 3.5) | 19.7 (D4 14.1) |
| host moments download + charges per iteration | 1.4 | 3.0 |
| host SCC energies per iteration (Coulomb, multipole from the host matrices) | 1.1 | 5.6 |
| per geometry: multipole matrices on the device + 18 nat^2 download / gamma on the device + nsh^2 download | 18 / 12 | 92 / 47 |

Per iteration the host uploads v_ao (nao), v_dp (3 nat), v_qp (6 nat) and downloads eps (nao), pop_ao (nao) and the
moments (9 nat); the Broyden mix (N = nsh + 9 nat) runs on the host. Of a middle iteration at 432 H2O (32.6 ms)
about 28 ms are host work; the first and the last iteration are dominated by the full eigensolves (FP64: reduce 50,
dsyevd 174, back-transform 24 ms).

### R1 design: device-resident periodic SCF loop (2026-11-21, Claude Generated)

- Reuse the cell-free resident loop (`residentScfStep`: D4 weights, potential, Fock, eigensolve with the FP32/FP64
  switch and the pseudo steps, occupations, density, charges/moments, SCC energies, device Broyden, max|dq|) with
  periodic data: gamma = the G2 Ewald/KO matrix, the multipole matrices = the G3 matrices (both kept resident by
  their builders), D4 dE/dq = the G4b/D1 periodic gather (`k_d4_dedq_pbc_b`, damping matrix of
  `beginDispersionImages`) instead of `k_d4_dedq`, the D4 reference weights from the periodic covalent CN (the
  exported tables of the geometry). Cell-free kernels and cell-free calls are not changed; the periodic choice is
  the device flag `pot_pbc`, set only by the new `beginPotentialPeriodic`.
- Convergence as the host loop: dq = max|x_out - x_in| over [q_sh; dp; qp], accepted only on FP64 steps with
  dq < thresh and |dE| < 100 thresh; the FP64 acceptance solve is unchanged (full dsyevd).
- Stages: R2 device potential in the host-driven loop (host keeps occupations, moments download, Broyden,
  energies); R3 the resident loop (charges/moments, energies, Broyden and convergence on the device, the complement
  density E1 in the resident density); R4 no download of the multipole matrices when the resident loop consumes them.
- Refused (old loop): open shell, charged cell, solvation, GFN1 (until its own stage), non-Broyden modes. Any device
  failure before or during the loop falls back to the host-driven loop of the same SCF. `CURCUMA_PBC_GPU_HOST=
  resloop` keeps the host-driven loop with the device potential, `devpot` also the host potential (the code of
  ade60896).

### R2/R3 periodic device potential and device-resident periodic GFN2 loop (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **R2** `GpuScfBackend::beginPotentialPeriodic`: `ewaldGammaPeriodic` keeps a copy of the periodic gamma in the
  resident `dGamma`, `multipoleMatricesPeriodic` keeps the 18 blocks in `dMpAmat*` (below 2 GB) and adds the on-site
  self terms on the device (`k_mp_pbc_self`, the additions the host makes after the download; a first version without
  them was 1.4e-3 Eh off); `buildDevicePotentialOnly` takes the periodic D4 gather `k_d4_dedq_pbc_b` when `pot_pbc`.
  The host-driven loop then uploads q_sh/dp/qp and the host D4 weights only; a failed device solve continues with
  the host potential (with a cell always allowed). Token `devpot`.
- **R3** the cell-free resident loop (`beginResidentLoop`/`residentScfStep`) runs on that potential: device D4 weights
  from the exported periodic covalent CN, occupations, density, charges/moments, energies, Broyden and max|dq| on the
  device; per step only dq and four energy scalars (plus ncol) come back. New for the cell: the complement density
  E1 inside the resident density (`k_occ_all_two` checks occ = 2 on the device), warp-per-atom multipole potential and
  energy kernels over column reads (`k_multipole_potential_cw`, `k_energy_multipole_cw`; the one-thread-per-atom
  kernels took 3.9 + 4.3 ms per iteration at 432 H2O, now 0.4 + 0.4). A failed resident step restarts the SCF on the
  host-driven loop (with a cell always). Token `resloop`. Plugin ABI 21 -> 22.
- Gates (one binary; old = `CURCUMA_PBC_GPU_HOST=resloop,devpot`): `pbc_xtb_gpu_parity` 10/10 (gfn2 216 box |dE|
  4.1e-12 Eh, max |dG| 1.5e-10 Eh/A, max |dXi| 4.1e-9 Eh; caffeine 0 / 5.2e-10 / 3.5e-9; gfn1 unchanged path),
  second CUDA run bitwise 10/10; `pbc_|ewald` 29/29 (`release_cuda/`); `-sp -scf_threshold 1e-9`: 216 H2O R3, R2 and
  old all 17 iterations, E identical to the 15 printed digits, max dG 1.2e-10 Eh/A (old vs R3); 432 H2O 17 / 17 / 17
  iterations, E identical, max dG 2.8e-11 Eh/A; second device run md5-identical (216, 432); GPU FD (dimer 8 A): gfn1
  8.1e-9, gfn2 8.9e-9 Eh/A; NVE 216 H2O 100 steps tight, new vs old: max |dE_pot| 1.9e-10 Eh; MD 216 H2O 20 steps
  tight: E_pot -1096.551628, T 462.483544 K, P 14765.49 bar (unchanged); without a cell CPU 36/36 and CUDA 36/36 md5
  to the rebuilt base.
- Time (RTX 5080, 8 threads, n = 1 each; second step of the MD run, verbosity 3): 432 H2O SCF 671 -> 479 ms, iteration
  first / middle / last 202 / 32.6 / 272 -> 81 / 22.5 / 263 ms (the D4 warm-up of about 110 ms moved from iteration 0
  into the pre-SCF block), 216 H2O SCF 160 -> 121 ms, middle iteration 7.8 -> 6.5 ms. MD wall per step (`md.sh`):
  216 H2O 0.437 (old) / 0.437 (R2) / 0.433 s (R3), 432 H2O 1.345 / 1.308 / 1.265 s.
- Device time of a middle iteration at 432 H2O after R3 (ms): density (complement dsyrk) 9.0, pseudo step about 7,
  moments 3.0, Fock 1.6, occupations 1.0, potential 0.4, energies 0.4, Broyden 0.3.

### R4 periodic multipole matrices without a host copy (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- `buildMultipoleInteractionMatricesPeriodic(host_copy)`: when the resident periodic loop will consume them (closed
  shell, neutral, no solvation, device integrals, tokens below not set) the 18 blocks are built on the device only
  (`multipoleMatricesPeriodic(..., out18 = nullptr)`), the host copies stay empty and deferred
  (`ensureHostMultipoleMatrices` rebuilds them with a copy for any host consumer, e.g. a fallback to the host-driven
  loop). The converged potentials of the periodic gradient come from the device (`GpuScfBackend::
  downloadConvergedPotentials`: `convergedPotentials` at the output charges/moments, then v_sh/v_at/v_dp/v_qp) instead
  of the host rebuild (variational D4 only, as the host rebuild). Tokens `mpdl` (download), `potdl` (host rebuild).
  ABI stays 22 (R2-R4 in one commit).
- Gates (old = `mpdl,potdl` = R3): parity 10/10 (values as R3), bitwise 10/10, `pbc_|ewald` 29/29; `-sp -scf_threshold
  1e-9`: 216 and 432 H2O 17 / 17 iterations, E identical, max dG 4.2e-16 / 8.4e-16 Eh/A (device vs host potentials);
  run to run md5-identical; GPU FD gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; NVE 216 H2O 100 steps tight: max |dE_pot| 6.7e-11
  Eh; MD 20 steps tight unchanged; no-cell CPU 36/36 and CUDA 36/36 md5 to the base.
- Time (432 H2O `-sp`, verbosity 3): multipole setup 102 -> 65 ms, gradient potential rebuild 17 -> 0.5 ms. MD wall
  per step: 216 H2O 0.431 -> 0.418 s, 432 H2O 1.266 -> 1.219 s.

### R5 device-resident periodic GFN1 loop (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- The cell-free GFN1 resident loop (`beginResidentLoopGfn1`: v_sh = gamma q_sh, atom third order on site, no
  charge-dependent dispersion) runs with a cell on the periodic gamma that `ewaldGammaPeriodic` kept resident
  (`GpuScfBackend::periodicGammaResident`), closed shell and neutral only, with the complement density; token
  `resloop` keeps the host-driven loop. Plugin ABI 22 -> 23.
- Gates (old = `resloop`): parity 10/10 (gfn1 216 box |dE| 3.6e-12 Eh, max |dG| 6.2e-11 Eh/A, max |dXi| 1.0e-9 Eh;
  caffeine 1.4e-14 / 3.7e-10 / 2.1e-9), bitwise 10/10, `pbc_|ewald` 29/29; `-sp -scf_threshold 1e-9` gfn1: 216 H2O 15
  / 15 iterations, E identical, max dG 1.1e-14 Eh/A; 432 H2O 15 / 15, dE 4.5e-13 Eh, max dG 1.7e-14 Eh/A; run to run
  md5-identical; GPU FD gfn1 8.1e-9, gfn2 8.9e-9 Eh/A; NVE 216 H2O gfn1 100 steps tight: max |dE_pot| 3.9e-10 Eh
  (gfn2 R4 vs R2: 1.7e-10 Eh); MD 216 H2O 20 steps tight: gfn1 E_pot -1247.843278, T 385.040039 K, P 8768.74 bar
  (new = old), gfn2 unchanged; no-cell CPU 36/36 and CUDA 36/36 md5 to the base.
- Time: the host part of the GFN1 periodic iteration was small (no multipoles, no D4): 432 H2O MD step, middle
  iteration 45.3 -> 44.1 ms, SCF 975 -> 965 ms (7 iterations); MD wall per step (`md1.sh`) 216 H2O 0.517 -> 0.519 s,
  432 H2O 1.678 -> 1.667 s (equal within the scatter, n = 1).

### R-series result and what stays on the host (2026-11-21, Claude Generated)

| stage | gfn2 216 H2O (s per MD step) | gfn2 432 H2O (s per MD step) | 432 middle SCF iteration (ms) |
|---|---|---|---|
| start (ade60896, host-driven loop) | 0.437 | 1.345 | 32.6 |
| R2 device potential, host-driven loop | 0.437 | 1.308 | - |
| R3 resident loop | 0.433 | 1.265 | 22.5 |
| R4 no matrix download, device gradient potentials | 0.418 | 1.219 | 22.5 |

Per SCF iteration the host now receives dq, four energy scalars and ncol (the occupation count that sizes the
density). Per geometry it still downloads the periodic gamma (nsh^2, 24 MB at 432 H2O; read by the host potential
rebuild of the GFN1 gradient and the host fallbacks), the converged charges, moments, eigenvalues, P and C (the
`finalize` download, 23 ms; P/C feed the host-side public accessors and the gradient fallbacks) and the converged
potentials. Still on the host per geometry: the D4 reference set (`GenerateParameters`, periodic covalent CN, about
110 ms of pre-SCF time at 432 H2O, the largest host item of the SCF block), the Fermi occupations after the loop
and the per-step convergence decision. Not covered by the resident loop (host-driven loop as before): open shell,
charged cells, `-scf_mode` other than Broyden, `-d4_charge_source cpscf`. The FP64 acceptance solve is the
unchanged full dsyevd (263 ms of the 479 ms SCF at 432 H2O).

Regression after R2-R5 (2026-11-21, test selection of the regression run below, `-j1`): `release/` 379 of 380,
`release_cuda/` 650 of 651 passed; the only failure in both is the pre-existing `xtb_cpscf`. Not tested: the
fallback paths of R2-R5 (failed device potential, failed resident step, failed device matrices) were not triggered
by any run (no fault injection); open-shell or charged cells (refused, host-driven loop).

### A1r FP64 eigensolve by FP32 solve + FP64 refinement, selectable per device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Starting point (432 H2O, gfn2, R4): one full FP64 solve (dtrsm reduction + dsyevd + back-transform) per FP64 SCF step,
about 263 ms of the 479 ms SCF of an MD step. Measured in the standalone program `eig/bench2.cu` ... `bench5.cu`
(scratchpad, not in the repository), RTX 5080, CUDA 13.4, n = 2592, then in the code:

| idea | measurement | taken |
|---|---|---|
| cuBLAS FP64 fixed-point emulation (`CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH`, strategy EAGER) | dgemm n^3 41.7 -> 6.7 ms; max \|dC\| vs native 2.4e-14 at max \|C\| 4.6 (FP64 level), run to run bitwise; only gemm is emulated: dsymm 42.7, dsyrkx 20.6, dsyrk 21.9, dtrmm 21.0 ms (native speed) | yes, inside the refinement |
| emulated solve (strategy `emulated`): cuSOLVER `CUSOLVER_FP64_EMULATED_FIXEDPOINT_MATH` + emulated dtrsm | dsyevd 179 -> 159 ms, 2 dtrsm 50 -> 27 ms (random matrix); in the code `-sp` 216 H2O SCF 564 -> 648 ms (slower), 432 H2O 2430 -> 2283 ms | selectable, never chosen by auto |
| FP32 solve + Ogita-Aishima refinement (strategy `fp32_refine`) | 432 H2O dump of the FP64 step: FP32 start (strsm, ssyevd, strsm) 36 ms, 4 emulated GEMMs per pass 25 ms; two updates + acceptance pass + orthonormalisation: residual max\|F c - eps S c\|/max\|F\| 2.8e-15 (dsyevd 4.3e-15), max\|C^T S C - I\| 7.3e-15 (dsyevd 9.1e-15), max\|dP\| vs dsyevd 1.6e-14, max\|deps\| 1.0e-15 | yes (auto on cc >= 12 with emulation) |
| refinement without cluster solves (plain RefSyEv) | diverges from the FP32 start (eigenvalue spacing down to 2.3e-7 Eh, below the FP32 error): orthonormality 1.2e-1 | no |
| refinement started from the previous SCF vectors (`dCprev32`, pseudo-step vectors) | max\|T_off\| 2.6e-2 (the pseudo steps do not diagonalise inside the occupied block): one cluster of all 2592 vectors | no |
| refinement with native FP64 GEMMs | 15 GEMMs x 42 ms = 630 ms > 263 ms of the direct solve | no (fp32_refine on a device without emulation is allowed explicitly, auto does not take it) |

- Algorithm (`XtbGpuContext::Impl::refineEigenFP64`): FP32 generalized solve of F; per pass T = X^T F X and
  M = X^T S X (4 emulated GEMMs), lam_i = T_ii / M_ii; clusters of consecutive lam closer than dc = 100 (max\|T_off\| +
  max\|lam\| max\|R\|) get the exact eigenvectors of their small pencil (T_cc, M_cc) (host Cholesky + cyclic Jacobi,
  at most 256 per cluster), the rest the first-order correction E_ij = (T_ij + lam_j R_ij)/(lam_j - lam_i), X <- X Z (I + E).
  Accepted when max\|T_off\| <= 1e-11 max(1, max\|lam\|), max\|R\| <= 1e-10 and lam ascending (at most 3 updates, two
  suffice in every water step seen), then X <- X (1.5 I - 0.5 M). Not accepted: dC still holds F and the direct solve
  runs (counted, `CURCUMA_EIG_REFINE_MAX_UPDATES=0` forces it; `CURCUMA_EIG_REFINE_TRACE=1` prints the passes).
- Selection (`XtbGpuContext::selectEigenStrategy`, parameter `-xtb.gpu_eigen_strategy auto|fp64_direct|fp32_refine|
  emulated`, env `CURCUMA_GPU_EIGEN_STRATEGY` wins; acts only in the SCF with a cell, `CURCUMA_PBC_GPU_HOST=eigref`
  keeps the direct solve). auto reads only device attributes (deterministic, no timing probe), verbosity 2 names the
  choice and the attributes:

| device class (criterion) | auto | measured |
|---|---|---|
| full-rate FP64 (cc 6.0/7.0/8.0/9.x/10.x or FP32:FP64 <= 4; A100, H100/H200, B200) | fp64_direct | not measured (expectation: the native solve is not slower there; a datacenter test is pending) |
| FP64-weak, cuBLAS FP64 emulation accepted, cc >= 12 (RTX 50xx, RTX PRO Blackwell) | fp32_refine | RTX 5080 only |
| FP64-weak without emulation or cc < 12 (RTX A4500 cc 8.6, RTX 40xx, GTX 1660 cc 7.5) | fp64_direct | not measured (whether the emulation pays on these architectures is open) |

- Plugin ABI 23 -> 24 (`GpuScfBackend::setEigenRefinement`).
- Gates (one binary; new = auto = fp32_refine, old = `eigref` or `fp64_direct`): `pbc_xtb_gpu_parity` 10/10 for each of
  auto, `fp64_direct` and `emulated` (gfn2 216 box |dE| 4.3e-12 / 4.1e-12 / 4.3e-12 Eh, max |dG| 1.5e-10 Eh/A, max
  |dXi| 4.1e-9 Eh; gfn1 box 3.6e-12 / 6.2e-11 / 1.0e-9; caffeine gfn2 1.4e-14 / 5.2e-10 / 3.5e-9), second CUDA run
  bitwise 10/10 for each; `pbc_|ewald` 29/29; `-sp -scf_threshold 1e-9` new vs old: gfn2 216 H2O dE 2.3e-13 Eh, max dG
  2.9e-14 Eh/A, 432 H2O 4.6e-13 / 3.5e-14, 17 / 17 iterations; gfn1 216 H2O 4.6e-13 / 2.3e-14, 432 H2O 9.1e-13 /
  2.6e-14, 15 / 15; `emulated` vs old 216 / 432 dE 2.3e-13 / 4.6e-13, dG <= 1.1e-14; forced fallback
  (`CURCUMA_EIG_REFINE_MAX_UPDATES=0`) md5-identical to `fp64_direct`; run to run md5-identical for auto (gfn1, gfn2,
  216, 432) and `emulated` (216, 432); GPU FD (dimer 8 A): gfn1 8.07e-9, gfn2 8.87e-9 Eh/A (auto; 8.09e-9 / 8.86e-9
  with the other two); NVE 216 H2O 100 steps tight, new vs old: max |dE_pot| 5.2e-11 Eh; MD 216 H2O 20 steps tight:
  E_pot -1096.551628, T 462.483544 K, P 14765.49 bar (unchanged); without a cell CPU 36/36 and CUDA 36/36 md5 to the
  rebuilt base.
- Time: `-sp -scf_threshold 1e-9` (17 iterations, 8 FP64 steps) SCF 216 H2O 564 -> 424 ms, 432 H2O 2430 -> 1587 ms;
  MD wall per step (`md.sh`, 20 steps, n = 1 each): 216 H2O 0.424 -> 0.395 s, 432 H2O 1.211 -> 1.110-1.125 s.

### B0/B1 per-geometry D4 reference setup: split and periodic covalent CN on the device (2026-11-21, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

- **B0** split (new profile line `D4 setup:` with `CURCUMA_GPU_PROFILE` or verbosity 3; 432 H2O MD step, n = 3 geometries):
  periodic covalent CN (host, serial `computeD4CovalentCNPeriodic`, 30 Bohr images) 81-101 ms, `GenerateParameters`
  (weights, reference C6) 4.8-5.3 ms, device upload (`beginDispersion`, images) 5.3-5.8 ms. The CN is the whole item;
  threading or a neighbour list with skin was therefore not needed.
- **B1** `GpuScfBackend::d4CovalentCnPeriodic` (CUDA `k_d4_cn_pbc`, layout of `k_cn_pbc`: one block per atom, threads
  over j and its images, fixed-order block tree, device erf): 81-101 -> 6.5 ms (kernel 6.5 ms incl. uploads);
  host loop on failure, token `d4cn`. pre-SCF block 92-111 -> 17-32 ms.
- Gates (with A1r, old = `eigref,d4cn`): parity 10/10 and bitwise 10/10 as A1r, `pbc_|ewald` 29/29; `-sp -scf_threshold
  1e-9` B1 vs `d4cn`: 216 H2O dE 0, max dG 6.3e-15 Eh/A; 432 H2O 4.6e-13 Eh / 1.0e-14 Eh/A, 17 / 17 iterations; run to
  run md5-identical; GPU FD 8.07e-9 / 8.87e-9 Eh/A; NVE 216 H2O 100 steps tight against `eigref,d4cn`: max |dE_pot|
  5.5e-11 Eh; MD 20 steps tight unchanged; no-cell CPU 36/36 and CUDA 36/36 md5 to the base.

### A1r/B1 result (2026-11-21, Claude Generated)

gfn2, `-gpu cuda -threads 8`, RTX 5080; old = same binary with `CURCUMA_PBC_GPU_HOST=eigref,d4cn` (= f51b54b0). Another
session shared the machine (load 2-6, its GPU jobs intermittent; each run waited for GPU utilisation < 30 %), so the
MD walls are alternating pairs, n = 2, the better pair given:

| item | 216 H2O old -> new | 432 H2O old -> new |
|---|---|---|
| MD wall per step (`md.sh`, 20 steps incl. start-up) | 0.437 -> 0.377 s (first pair 0.614 -> 0.429) | 1.270 -> 1.034 s (first pair 1.344 -> 1.078) |
| SCF iteration wall, second MD step (first / middle / last FP64) | - | 81.2 / 22.5 / 262.6 -> 81.3 / 22.5 / 190.8 ms |
| FP64 solve (profile, per call) | - | reduce 51 + dsyevd 173 + back 24 = 248 -> FP32 start 36 + refinement 122 = 158 ms |
| pre-SCF block (D4 setup) | - | 92-111 -> 17-32 ms |
| step TOTAL (verbosity 3 profile, n = 3 steps) | - | 1182-1407 -> 957-1179 ms |

What stays: the refinement is 3 passes of 4 emulated GEMMs (25 ms each) plus 3 update GEMMs; the emulation covers only
gemm (symm/syrk/trmm run at native FP64 speed), so the symmetric structure cannot be used. The FP32 start (36 ms) is
needed because the previous SCF vectors (pseudo steps) are not near-diagonal (max\|T_off\| 2.6e-2). The first SCF
iteration of a step (81 ms, FP32 full solve) and the middle iterations (22.5 ms) are unchanged.

Regression after A1r/B1 (2026-11-22, test selection of the regression run below, `-j1`, after a full rebuild of both
trees): `release/` 379 of 380, `release_cuda/` 650 of 651 passed (the same 5 skipped as before); the only failure in
both is the pre-existing `xtb_cpscf`. Not tested: the `emulated` and `fp32_refine` strategies on any device but the
RTX 5080; a cluster of more than 256 near-degenerate eigenvalues (refinement refused, direct solve; never seen in water).

## CPU threading pass (2026-11-22, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Input: the thread-scaling measurement `GFN-FF-Wasser/07_cpu_skalierung/BERICHT.md` (Ryzen 9 9950X3D, 16 cores / 32
threads, shared). Operator order: (1) periodic D4 ATM, (2) the serial periodic blocks, (3) eigensolver behaviour above 8
threads (measurement, at most a configuration change), (4) GFN-FF CPU phase timers. CPU paths only, no GPU code touched.
Commits: stage 1 `8d0a0df0`, stage 2 `f2d1239a` + 2b `333cb898`, stage 3 `ee37a60d`, stage 4 `f5b208d3`.

**Stage 1, periodic ATM** (`D4Evaluator::computeATMPeriodic`). Every translation class of triples was already taken once
(`jat <= iat`, `kat <= jat`, all images, `atm_triple_scale`), the cutoff (25 Bohr) is unchanged. The serial part was not
the C6 set-up (1-3 ms once threaded) but **false sharing**: each block accumulated its energy (and virial) in an element
of a shared `std::vector`, i.e. 8 blocks per cache line; one block took 47 ms at 1 thread, 70 ms at 2 and 100 ms at 8
(216 H2O, per-block timer, pinned or not). Energy and virial now accumulate in locals and are stored once per block, in
the ATM, the periodic D4 pair term (also the in-SCF dE/dq) and the periodic multipole gradient. Also: reference weights
and C6 matrix on the fixed blocks (each element written once), one flat image buffer per block instead of a heap vector
per (iat, jat), `pow` once per triple, the dC6/dCN ratios hoisted out of the image loops. ATM 216 H2O `-sp`: 1.72 s / 0.53
s (1 / 8 threads) -> 1.67 / 0.22 s, 0.15 s at 16. Parity: energies bitwise at every thread count, ATM gradient within
3.5e-18 Eh/Bohr of the base (restructured loop, the compiler's FMA choice; not located further), MD 20 steps identical.

**Stage 2, serial periodic blocks.** Symmetric pair loops `for i, for j <= i: out[i] += c, out[j] += c'` (H0 CN, D3 CN,
pair term and chain rule, D4 covalent CN and CN fold, repulsion gradient, H0 CN chain rule) run in a gather form
(`src/tools/pbc_gather.h`, `PBCGather::gatherSymmetricPairs`): atom a visits its own row, then the pairs (i, a) of the
later rows, in exactly the order in which the serial loop adds to a; atoms in contiguous ranges per thread; with one
thread the plain serial loop (`Side::Both`). Energies and virials (one running sum in the serial loop) are recorded per
row (`RowRecords`, the factors of each term) and replayed in the serial order on one thread. Result: these terms keep
the bits of the serial loop for every thread count. Trap found on the way (measured): with `-march=native` GCC fuses a
product into its addition only inside one basic block; a visit that chose `+g`/`-g` by a branch changed the D3 gradient
by 1e-19, so the two update statements stay verbatim and the end that is not atom a points at a scratch value.
Elementwise blocks: KO remainder of gamma (shell rows), real-space part of `EwaldSum::matrix` (optional runner, distinct
pairs; the phase-block fill stays serial because a threaded fill changed the FMA choice of the complex products),
energy-weighted density W as a GEMM in fixed row blocks (block count from nao only). Threaded BLAS with a cell only
(`MklThreadScope`): the Ewald rank-k updates and the overlap Cholesky (`buildOrthonormalizer`); these two are thread-count
dependent at the last bit like the eigensolver; `CURCUMA_PBC_SERIAL_BLAS=1` keeps them serial (diagnostic: with it and
`CURCUMA_EIG_MAX_THREADS=1` the gfn1 energies of the 216 H2O box and caffeine are bitwise equal at 1, 2, 8, 16
threads). `CURCUMA_XTB_ETRACE=1` now also prints the periodic virial (`ETRACE_VIRIAL`, full precision).
Not threaded (left serial): the Ewald point-charge gradient and virial (68 ms at 432 H2O), the KO gradient (34 ms), the
phase table and the H0/Pulay partials (unchanged, already threaded).

**Parity** (`-sp -scf_threshold 1e-9 -dump_gradient`, caffeine in a 14 A cube and the 216 H2O box, gfn1 and gfn2, t = 1,
2, 4, 8, 16, each stage against the previous one at the same thread count; gradient in Eh/A):

| gate | stage 1 vs base | stage 2/2b vs stage 1 | stage 3 vs 2b |
|---|---|---|---|
| energy | bitwise | t = 1 bitwise, t >= 2 <= 4.6e-13 Eh (threaded BLAS) | t <= 16 md5-identical; t = 32 <= 6.8e-13 Eh |
| gradient | gfn1 md5-identical, gfn2 <= 3.5e-18 | <= 1.6e-14 (W row blocks) | t = 32 <= 4.2e-12 |
| virial, first MD step (`ETRACE_VIRIAL`) | - (no trace in the base) | <= 3.9e-14 Eh | - |
| MD 216 H2O, 20 steps, gfn2 and gfn1, t = 8 | Epot, T, P identical on every printed digit, 21 energies bitwise | printed Epot, T, P identical; energies <= 6.8e-13 Eh, virial <= 3.8e-10 Eh after 20 steps (trajectories drift apart) | - |
| repeat at t = 8 | md5-identical | md5-identical | - |
| without a cell (`bit3.sh`, gfnff/gfn1/gfn2, 6 structures, 1 and 4 threads) | 36/36 md5 to the base | 36/36 | 36/36 |
| ctest `pbc_|ewald|d4|xtb_gradient` (FD gates `pbc_xtb_gradient`, `pbc_xtb_virial`) | green | green | green |

Thread-count spread at a fixed stage is unchanged in size (216 H2O: <= 1.1e-12 Eh, <= 1e-11 Eh/A between t = 1 and 2-16;
caffeine gfn1 3.2e-10 Eh/A at t >= 4 as in the base), from the eigensolver, threaded BLAS and the H0/Pulay partials.

**Timing** (MD, `-compute_pressure true -time_step 0.5 -thermostat csvr`, median s per step over 3 runs x 4-5 steps, step
0 dropped; scripts adapted from `07_cpu_skalierung/skripte/`; every run started with < 1.5 busy cores (216 H2O final
column: < 0.5); the machine was shared and two earlier stage-2 series that overlapped other users' builds and timing
runs were discarded; S = T(1)/T(t)):

| case | t | base | stage 1 | stage 2b (final, t <= 16) |
|---|---|---|---|---|
| gfn2 216 H2O | 1 / 4 / 8 / 16 | 7.34 / 2.81 / 2.01 / 1.95 | 7.10 / 2.37 / 1.61 / 1.39 | 7.17 / 2.20 / 1.40 / 1.19 (S16 6.05) |
| gfn1 216 H2O | 1 / 4 / 8 / 16 | 5.02 / 1.94 / 1.46 / 1.36 | 5.02 / 1.94 / 1.47 / 1.40 | 5.07 / 1.73 / 1.18 / 1.05 (S16 4.83) |
| gfn2 432 H2O | 1 / 4 / 8 / 16 | 39.8 / 13.27 / 9.16 / 7.67 | 39.6 / 12.48 / 8.13 / 6.47 | 39.7 / 11.82 / 7.32 / 5.33 (S16 7.45) |

At -threads 32 (stage 2b -> stage 3): gfn2 216 H2O 1.50 -> 1.23 s, gfn1 216 H2O 1.52 -> 1.03 s, gfn2 432 H2O 6.22 -> 5.08 s.
Profile at t = 8 (verbosity 3, one run, 432 H2O gfn2, ms per MD step, base -> final): TOTAL 9126 -> 7159; ATM 1367 -> 594;
Ewald matrix 351 -> 69; KO remainder 55 -> 10; overlap Cholesky 115 -> 28; D4 covalent CN 91 -> 38, CN fold 97 -> 33;
entropy/repulsion 126 -> 18; gradient W 288 -> 57, repulsion 67 -> 29, CN chain 61 -> 26; in-SCF potential build 365 -> 169;
eigensolve 2717 -> 2690 (unchanged, now 38 %). gfn1 216 H2O at t = 8: TOTAL 1670 -> 1408, D3 259 -> 196, gamma 135 -> 29.

**Stage 3, eigensolver above 8 threads** (gfn2 432 H2O `-sp`, n = 3 runs each, eigensolve ms): the "cap min(t, 8)" of
docs/SQM_THREADING.md is gone since Sep 2026 (`-threads` decides, `-eigensolver_max_threads` caps). -threads 16:
16 MKL threads 3362, cap 8 3826, cap 16 3382; -threads 32: 32 MKL threads 4829 (dsyevd 3124), cap 16 3506 (2140), cap 8
3864. The slowdown at t = 32 is MKL on SMT siblings. `OMP_PLACES=cores OMP_PROC_BIND=close` makes the eigensolve faster
(3052 at t = 16) but the whole run 2.6x slower (14.2 s): the bound master thread passes its affinity to the CxxThreadPool
workers it creates; not usable. Change taken (periodic only): without an explicit cap the eigensolve uses at most the
physical cores (`physicalCoreCount()`, Linux sysfs; unchanged elsewhere). Not changed: the cell-free path (same SMT effect
in the base report's 648-atom vacuum point, operator decision).

**Stage 4, GFN-FF CPU phase trace** (`CURCUMA_GFNFF_PHASE=1`, one `GFNFFPHASE` line per call; timing only, md5-identical
gradients with and without it). Mean ms per call over 2 x 29 MD steps:

| system, t | total | prepareCNAndEEQ (EEQ) | workspace (partitions) | HB/XB refresh | largest term CPU sums |
|---|---|---|---|---|---|
| 432 H2O, 1 / 8 / 16 | 82.5 / 20.2 / 16.5 | 41.5 (37.3) / 9.9 (8.1) / 7.6 (6.1) | 37.5 (35.0) / 8.6 (5.6) / 7.5 (4.4) | 3.1 / 1.4 / 1.3 | HB 13.7, Coulomb 8.4, dispersion 7.3, repulsion 5.4 (t = 1) |
| 3456 H2O, 1 / 8 / 16 | 1718 / 315 / 246 | 927 (893) / 172 (161) / 127 (118) | 760 (739) / 131 (109) / 108 (84) | 25 / 9 / 8 | dispersion 388, Coulomb 195, HB 112 (t = 1) |

The periodic EEQ is half of the call and scales S8 = 4.6 (432) / 5.5 (3456); the workspace part outside the partitions
(HB coordination numbers, Ewald set-up) is about 2 ms (432) / 16-22 ms (3456) and serial. Not attempted: the EEQ itself
(the trace does not split the matrix-free PCG further; no cheap, clearly risk-free change visible), documented in TODO.md.

**What stays:** eigensolve (38 % of the 432 step at t = 8); multipole gradient and setup (threaded, S ~ 7); the Ewald
point-charge gradient and virial and the KO gradient (serial, ~100 ms at 432 H2O); the periodic D3 pair term scales
poorly (276 -> 179 ms at 1 -> 8 threads, gfn1 216 H2O; the gather evaluates each pair twice, the record replay and
`computeDC6DCN` are serial; not profiled further); GFN-FF EEQ.

Regression after the CPU pass (2026-11-22, `release/`, test selection of the regression run below, `-j1`, full rebuild):
379 of 380 passed (7 skipped/disabled as before), the only failure is the pre-existing `xtb_cpscf`; `release_cuda/`
rebuilt, `ctest -R pbc_xtb` 5/5 (incl. `pbc_xtb_gpu_parity`). Not tested: other CPUs (core-count detection only on
Linux sysfs), charged or open-shell cells, cells with Br/I (XB), ROCm/Vulkan builds.

## CPU sums eight at a time (2026-12-27, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

The loops of `pbc_gather.h` described above are replaced on the CPU by the kernels of `cell_sums.h`, except the D4 covalent CN and halogen bonds. The
results are no longer the bits of the serial loops (2e-10 Eh/A). The Ewald real-space sum includes images; its cutoff is the shortest edge by default.
Times and checks: [SQM_THREADING.md](SQM_THREADING.md), section "Periodic cells: pair blocks and vectorised image sums".

**Kink of the gfn2 multipole sum at half an edge** (found 2026-12-27, not new): the direct sum of the multipole matrices runs over a fixed list of
translations around the nearest image, without a spherical cutoff. For a pair exactly half an edge apart the energy is continuous, the gradient is
not, and rounding decides between its two values: 2e-5 Eh/A for 64 waters on a perfect grid (12.4 A), CPU and GPU on different sides, central differences
in between. 1e-4 A off the grid they agree to 6e-10. Not changed, crystals in an ideal geometry are affected. gfn1 has no such term.

## Regression run (2026-11-14, `release/`, `ctest -R 'gfn|xtb|sqm|gfnff|pbc|ewald|simplemd|restart|md_|gpu|plugin|molecule|xyz|parser|curcumaopt|structinv' -j1`)

369 tests selected, 2 failed before the fix below: `pbc_md_nonperiodic_cell` (its check (a) assumed gfn2 + cell to be
non-periodic; now uses `eht` there and checks gfn2 + cell as periodic with DOF 3N-3 in a new (d), green) and `xtb_cpscf`
(checks (C), 8e-5 .. 3e-4 against 1e-6 .. 1.5e-4; fails identically with the executable of the main `release/` build of
Nov 9, i.e. pre-existing and unrelated to this work; not changed). 3 tests `Not Run (Disabled)` as before. The
WP-PERIODIC-NONBONDED A6b statement "native gfn1/gfn2 have no periodic energy" is superseded by P5.

## Klopman-Ohno switch radius: model constant, not a convergence parameter (2026-11-16, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

Question from the GFN2 water box (density 1.31 g/cm^3 at rc = 10 Bohr, pressure shifts of 10^4 bar with rc): is the
rc dependence of `-xtb.pbc_coulomb_switch_bohr` a bug or the model? Answer: the model (tblite's definition); no code
change. Measurements and scripts: project folder GFN-FF-Wasser, subfolder 06_gfn2/switch (operator's scratch, not in the repo).

- **Code = tblite statement by statement**: kernel `f KO + (1 - f)/r - erf(a r)/r` per image (`effective.f90:404-412`),
  quintic `fsmooth` over [rc - 1, rc] (`:449-466`), `rcut = 10` hard-coded (`:114`); `buildGammaMatrixPeriodic` and
  the gradient/virial loop (`xtb_periodic.cpp`, `koSwitch`) are the same. The CUDA path uses the host gamma.
- **Why it cannot converge**: `KO - 1/r = -1/(2 gbar^2 r^3) + O(r^-5)` with `gbar` the shell-pair hardness average.
  For two neutral molecules the r^-3 term does not cancel because `gbar` differs per shell pair: point model
  `u(R) = -C/R^3`, `C = sum_{a in A, b in B} q_a q_b / (2 gbar_ab^2)`. GFN1 (harmonic mean) gives `C = D_A D_B / 4`,
  `D = sum_a q_a / g_a`, i.e. orientation-independent and attractive between equal molecules; GFN2 (arithmetic mean)
  is not separable but behaves alike. GFN2 water shell charges (64-H2O box image, rc 10): O s +0.24, O p -0.90,
  H +0.32 e, giving `C` = 0.135 Eh Bohr^3. A lattice sum of R^-3 in 3D diverges logarithmically:
  `dE/dln rc = -2 pi rho C N`, `dP/dln rc = -2 pi rho^2 C` (-10200 bar per e-fold at 1.29 g/cm^3).
- **Measured** (1-step MD, CPU, `-scf_threshold 1e-9`, n = 1 image each; 64 H2O GFN2 box end image, rho 1.29; 432 H2O
  GFN-FF box image, rho 1.02):

| rc (Bohr) | 6 | 8 | 10 | 12 | 15 | 20 | 25 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|
| 64: E - E(10) (Eh) | -0.066 | +0.212 | 0 | +0.042 | -0.049 | -0.150 | -0.232 | -0.295 | -0.404 | -0.490 |
| 64: P_vir - P_vir(10) (bar) | -8690 | +9216 | 0 | -4988 | -1720 | -11909 | -10535 | -13623 | -20552 | -23269 |
| 432: E - E(10) (Eh) | +0.075 | +0.616 | 0 | -0.246 | -0.646 | -1.124 | -1.514 | -1.843 | -2.362 | |
| 432: P_vir - P_vir(10) (bar) | -14940 | +4679 | 0 | +948 | -1448 | -4031 | -6354 | -7940 | -10753 | |

  For rc >= 8 E(rc) - E(10) is reproduced by the remainder sum at fixed rc = 10 shell charges to within 6.2 % on both
  images (e.g. 64: +0.223 / +0.044 / -0.469 Eh at 8 / 12 / 50); the rest is the SCF response (larger at rc = 6:
  16 % and 49 %, where the switch reaches the first neighbour shell). Beyond 15 Bohr E falls
  linearly in ln rc (64: -0.37 Eh per e-fold, point model -0.35; 432: -1.79, point model -1.69). P falls by
  -10^4 bar per e-fold (64) and -6000 to -10000 bar (432); below 15 Bohr it oscillates by +-10^4 bar with the
  pair structure in the 1-Bohr switch window (the fixed-charge estimate of dP has the measured sign at every rc of both images; magnitude mostly within a factor 2, at 432/15 Bohr a factor 10).
- **Consistency**: `fsmooth` has zero first and second derivatives at both ends, so E is C2 in the geometry and in rc.
  Cell-scaling FD (central, isotropic, h = 1e-4 / 2e-4, scf_threshold 1e-10, 64 image) minus analytic virial:
  +31.2 / +20.7 bar at rc 8, 10 and 12 alike (spread 0.07 bar), so the KO term is virial-consistent. The offset is the
  hard D4 ATM cutoff (25 Bohr, energy discontinuous, FD h-dependent): with `-xtb.d4_atm_cutoff 40` -1.2 / -5.1 bar,
  60: -7.9 bar (h = 1e-4); remaining scatter from the other hard cutoffs (D4 pairs 50, CN). Not a code error.
- **Consequence**: a periodic GFN2 (and GFN1) liquid density is defined only together with rc; there is no rc -> inf
  limit, and the vacuum GFN2 of a cluster corresponds to an rc of the cluster size (expected denser; not measured).
  A larger default would not be "more converged". Proposal, not implemented: keep 10 (tblite parity) and report rc with
  every periodic GFN density; a larger value only as an explicitly named model variant. NPT 64-H2O runs at rc = 8 and
  12 are queued in the project folder (density response, pending).
- Not tested: GFN1 numbers (only the analytic form), other liquids, cells below 2 rc (image sums are exact there too).

## Stage tokens, fallback counting and fault injection (Nov 23, 2026)

Two diagnostic environment variables take a list of exact tokens (separated by comma, space, colon or semicolon; `all`
matches every token; until Nov 23, 2026 the host side matched substrings, so `d4cn`, `cnchain` and `cnfold` also
switched `cn`):

- `CURCUMA_PBC_GPU_HOST=<tokens>` keeps the named stage on its host path (comparison and timing in one binary).
- `CURCUMA_PBC_GPU_FAIL=<tokens>` makes the named stage skip its device call and take its failure path (test only).

Every failure path of a stage in the table calls `pbcGpuStageFallback` -> `curcuma::reportGpuFallback` with the
category `xTB periodic device stage <token>: host loop` (counted in the end-of-run summary; `-gpu_strict true` exits with
code 3 at the first). ctest `pbc_xtb_gpu_fallback` injects every token of the table on the water dimer (8 A, gfn1 and
gfn2) and checks count, energy/gradient/virial against the `CURCUMA_PBC_GPU_HOST` variant and the strict exit.

| Token | Stage | Kind |
|---|---|---|
| `ints` | periodic S/H0/L and AO multipole integrals on the device (G1b, `beginComputedPeriodic`) | fallback counted |
| `devpot` | periodic GFN2 device potential (R2, `beginPotentialPeriodic`) | fallback counted |
| `resloop` | resident SCF loop with a cell, set-up (R3/R5) | fallback counted |
| `resstep` | a failed resident SCF step with a cell restarts on the host-driven loop | fallback counted (FAIL only, no HOST token) |
| `potdl` | download of the converged periodic device potentials (R4) | fallback counted |
| `d4dedq` | in-SCF periodic D4 dE/dq (G4b, also the image upload) | fallback counted |
| `gamma`, `mpmat` | periodic Ewald gamma (G2), periodic multipole matrices (G3) | fallback counted |
| `cn`, `d4cn`, `d3`, `d4pair`, `atm`, `cnfold`, `rep` | CN (H3), D4 covalent CN (B1), GFN1 D3 (H4, also an element without device table), D4 pairs (H5), ATM (G4a), D4 CN chain rule (C1), repulsion (G5d) | fallback counted |
| `mpgrad`, `h0grad`, `wmat`, `ewgrad`, `kograd`, `cnchain` | gradient and virial stages G5a, H1, G5b, H2, H2, G5c | fallback counted |
| `mpdl`, `eigref`, `dcompl`, `pseudo` | switches of device options (keep host download, full FP64 solve, plain density GEMM, full solves) | HOST only, no failure path on the host side |
| `triview`, `mppair`, `dedq1` | superseded comparison kernels inside the CUDA plugin (INACTIVE, TODO.md "Loeschkandidaten") | HOST only |

Removed on Nov 23, 2026: `CURCUMA_PBC_MP_SD_FACTOR` / `CURCUMA_PBC_MP_SQ_FACTOR` (the PARAM
`-xtb.pbc_multipole_tblite_factors` is the only switch); `CURCUMA_PBC_MP_ALPHA` / `CURCUMA_PBC_MP_CONV` stay as diagnostic
overrides and print a warning when used. Invalid `pbc_*` values (`pbc_ewald_tolerance` outside (0, 1),
`pbc_coulomb_switch_bohr` <= 1, negative cutoffs) are an error instead of being replaced silently by the default.

## Not implemented / not tested (updated per stage)

- k-point sampling, non-orthorhombic cells, slab/1D periodicity, the vacuum (dipole) boundary term, off-diagonal
  strains (a sheared cell is refused), threading of the periodic CN/D3, Klopman-Ohno and Ewald matrix builds, the
  structure-factor factorisation of the multipole k sums of the energy matrices (G3; the gradient and virial use it
  since M1/M2), d-shell elements with a cell (refused), implicit solvation
  with a cell (refused), `-large_system_mode` with a cell (refused since Nov 23, 2026; before, its driver ignored the cell and returned a
  vacuum energy), GPU with a cell: CUDA with the device stages G1b/G2/G3/G4a/G4b/G5a-d, E1/A1/M1/M2/C1, H1-H5, D1, A1r and B1
  (the closed-shell neutral SCF is device-resident since R3/R5; open shell and charged cells keep the host-driven loop); ROCm
  (Nov 24, 2026) with the stages G2-G5, H1-H5, B1, C1, D1 on the host-driven device loop, without G1b (host S/H0/L and multipole
  integrals, uploaded) and R2-R5 (no resident periodic potential or loop), see [ROCM_PARITY_A3.md](ROCM_PARITY_A3.md); Vulkan CPU fallback (not planned).
- Not tested: open shell, charged cells (background term differs from tblite), halogen bond with a cell (cannot run:
  the GFN1 donors Br/I carry d shells, which a cell refuses), thread-count independence of the periodic energy and gradient, MD energy conservation with a cell,
  the GPU fallback on a machine with a GPU plugin, anything beyond H/O, real liquid boxes (only a water dimer and
  water lattices were run). Human production testing pending for everything in this document.

## Moved from TODO.md (Nov 23, 2026)

Verbatim TODO.md entries (German) shortened there to <= 600 characters; status as of the date in each entry.

- **Periodisches natives GFN1/GFN2 (WP-PERIODIC-XTB, Stand P5 + T + P4, 2026-11-15):** `-method gfn1|gfn2` mit orthorhombischer Zelle: periodische Gamma-Punkt-Energie, Gradient (FD-Gate 8e-9 Eh/A) und Virial (Zellskalierungs-FD 1e-9 Eh), SimpleMD NVT/NVE/NPT (`-compute_pressure`, `-barostat`; nur Rauchtest, keine Dichte-Kampagne); gfn1 3-7e-11 Eh zu tblite, gfn2 bis 1e-3 Eh (8 A) von tblite entfernt, weil tblites `get_amat_sdq_rec_3d` alpha-abhaengig ist (Faktor 2 Ladung-Dipol, +1 statt -1/3 Ladung-Quadrupol; nicht gegen ein korrigiertes tblite geprueft, Entscheidung des Betreibers offen); CUDA (G1, reduziert): `-gpu cuda` mit Zelle nutzt die auf dem Host gebauten periodischen Matrizen und den geraeteresidenten SCF (Eigenloeser), Potential/Dispersion/Gradient/Virial bleiben auf dem Host (Paritaets-ctest `pbc_xtb_gpu_parity`); G3/G4a/G4b/G5a (Multipolmatrizen, ATM, D4 dE/dq, Multipolgradient+Virial) auf dem Geraet, 432 H2O MD-Schritt 6,9 -> 3,7 s; G2 (Ewald-gamma), G5b-d (W, CN-Kette, Repulsion) auf dem Geraet, 432 H2O 3,13 s; G1b (S/H0-, Multipol-Integral-Bildsummen, Cholesky) auf dem Geraet, 432 H2O 2,40 s je MD-Schritt; G1c Pseudo-Diagonalisierung auch in der hostgefuehrten periodischen Schleife, 2,20 s; E1/A1/M1/M2 (Komplement-Dichte, ATM je Tripelklasse, Multipol-k-Summen von Gradient/Virial ueber Strukturfaktoren) 1,74 s; C1 (D4-CN-Faltung) 1,65 s; H1 (H0/Pulay-Gradient) 1,53 s; H2/H3 (Ewald/KO-Gradient, CN) 1,39 s; H4/H5 (periodisches D3, D4-Paare) 1,35 s; D1 (D4 dE/dq) 1,34 s; XB mit Zelle unerreichbar (Br/I haben d-Schalen); offen: hostgefuehrte periodische SCF-Iteration (26 % des Schritts, braucht die residente Schleife mit Zelle), ROCm/Vulkan nicht geplant (CPU-Rueckfall), Strukturfaktor-Faktorisierung der Multipol-k-Summe der Energiematrizen (G3, O(nat^2 N_k)), Schub-Dehnungen im Virial-Gate (nicht orthorhombisch); Stufe T (2026-11-15): periodische D4-Paare/ATM/dE/dq und Multipolgradient blockweise parallel und thread-deterministisch, 216 H2O gfn2 10.7 -> 2.5 s (8 Threads); nicht getestet: XB mit Zelle (keine Br/I-Struktur), geladene Zellen, offene Schale, GPU-Rueckfall auf echter GPU, Energieerhaltung in der MD; d-Schalen mit Zelle abgelehnt. [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md) Befund: dftd4 `get_atm_dispersion_derivs` ohne `triple_scale` im Gradienten (Selbstbild-Tripel doppelt), hier korrigiert, gegen dftd4 selbst nicht geprueft. [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md)
