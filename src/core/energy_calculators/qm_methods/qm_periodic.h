/*
 * <Native QM engine -- periodic Gamma-point integrals (orthorhombic cell), QM_PERIODIC P2>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Closed-shell Gamma-point RHF in a Gaussian basis with density-fitted J and K (the formulation of PySCF's
 * range-separated GDF, docs/QM_PERIODIC_2026-11.md P1). Every AO and every auxiliary function is a Bloch sum
 * over the lattice at k = 0; the Coulomb kernel is the periodic one with its G = 0 component removed,
 *
 *   v(r) = (4 pi / V) sum_{G != 0} exp(i G r) / G^2 ,
 *
 * which is finite for every integral below. It is evaluated by an Ewald split at omega (Bohr^-1):
 *
 *   v = [ sum_T erfc(omega |r + T|) / |r + T| ]  +  (4 pi / V) sum_{G != 0} exp(-G^2 / 4 omega^2) / G^2 exp(i G r)
 *       - pi / (omega^2 V)
 *
 * (real-space lattice sum, reciprocal sum of the smooth part, and minus the G = 0 component of the erfc part,
 * which the real-space sum contains). The result does not depend on omega (checked in the tests). Quantities:
 *
 *   S_ij  = sum_T <i | j(T)>,  T_ij = sum_T <i | -1/2 nabla^2 | j(T)>
 *   V_ij  = -sum_A Z_A (ij | v | delta_A)                     nuclear attraction, G = 0 removed
 *   (ij|P), (P|Q)                                             3- and 2-centre integrals with v
 *   B^Q   = L^-1 (.|ij), (P|Q) = L L^T                        fit (eigen decomposition if Cholesky fails)
 *   J_ij  = sum_Q B^Q_ij (B^Q . P),   K = sum_Q B^Q P B^Q + m S P S
 *   E_nn  = Ewald sum of the core charges (charged-cell term -pi Q^2 / (2 eta^2 V) included, as PySCF)
 *
 * m is the Madelung constant of the cell (exxdiv = 'ewald' of PySCF: the G = 0 term of the exchange of a
 * Gamma-point calculation is replaced by the Ewald probe-charge correction). F = H + J - K/2.
 *
 * Literature: P. P. Ewald, Ann. Phys. 369, 253 (1921); McMurchie-Davidson Hermite integrals (Helgaker, Jorgensen,
 * Olsen, ch. 9.9); erf-attenuated Coulomb integrals (P. M. W. Gill, R. D. Adamson, Chem. Phys. Lett. 261, 105
 * (1996)); Gaussian density fitting for crystals: Q. Sun, T. C. Berkelbach, J. D. McClain, G. K.-L. Chan,
 * J. Chem. Phys. 147, 164119 (2017); range-separated GDF: H. Ye, T. C. Berkelbach, J. Chem. Phys. 154, 131104 (2021);
 * exchange divergence: F. Gygi, A. Baldereschi, Phys. Rev. B 34, 4405 (1986), J. Paier et al., J. Chem. Phys. 122,
 * 234102 (2005).
 *
 * Own Hermite/Boys code (readable form, not the tuned kernels of qm_integrals.cpp/qm_ri.cpp); cartesian, the
 * spherical transforms Q (orbitals) and harmonicTransform (aux) are applied at the end.
 *
 * Claude Generated (Nov 2026). AI-generated, machine-tested against PySCF 2.14 (see the doc); human production
 * testing pending.
 *
 * This program is free software under GPL-3.0
 */

#pragma once

#include "src/core/global.h"

#include "GTOIntegrals.hpp"
#include "qm_grid.h"  // qmgrid::MolecularGrid, AOEvaluator
#include "qm_ri.h"  // qmri::Shell

#include <memory>
#include <string>
#include <vector>

namespace qmpbc {

class QMGpuPbcExchange;  // qm_gpu_pbc_backend.h (QM_PERIODIC GPU, Dec 2026)

/// Orthorhombic cell, edge lengths in Bohr.
struct Cell {
    double L[3] = { 0.0, 0.0, 0.0 };
    double volume() const { return L[0] * L[1] * L[2]; }
};

/// Numerical settings of the lattice sums (Claude Generated, Nov 2026).
struct Options {
    double omega = 0.0;        ///< Ewald split of the Coulomb kernel (Bohr^-1), <= 0 = automatic; the result does not depend on it
    double precision = 1e-14;  ///< cutoff of every lattice / reciprocal sum (Gaussian factor below this is dropped)
    double lindep = 1e-10;     ///< eigenvalue threshold of the metric if its Cholesky decomposition fails (PySCF)
    int threads = 1;
    bool packed = false;       ///< T1: block-built packed lower-triangle tensor (exact, less memory) instead of dense n^2
    double k_screen = 0.0;     ///< S1: > 0 = factorised, screened exchange (buildKFactorised; needs packed), 0 = per-Q n^3 loop
    // QM_PERIODIC GPU (Claude Generated, Dec 2026): device offload, empty backend = CPU only
    std::string gpu_backend;   ///< "cuda" with -gpu cuda (the plugin entry points of qm_gpu_pbc_backend.h)
    int gpu_device = 0;
    int gpu_emulation = 2;     ///< -qm.gpu_pbc_emulation: 0 off, 1 on, 2 auto (cuBLAS FP64 emulation of the GEMMs)
    double gpu_max_mb = 0.0;   ///< -qm.gpu_max_memory_mb (> 0: assume at most this much free device memory)
    double gpu_real_share = 0.4;  ///< -qm.gpu_pbc_real_share: share of the gradient real-space 3-centre work on the device
};

/// Everything the Gamma-point SCF needs, in the active basis (spherical if Q is not empty).
struct System {
    Matrix S, T, V;              ///< overlap, kinetic, nuclear attraction (G = 0 removed)
    Matrix B;                    ///< naux x n*n fitted 3-index tensor (row-major), row Q = B^Q as a row-major n x n
    double e_nn = 0.0;           ///< Ewald nuclear repulsion
    double madelung = 0.0;       ///< probe-charge Madelung constant (exchange G = 0 correction)
    double omega = 0.0;          ///< Ewald split actually used (Bohr^-1)
    Matrix fit;                  ///< B = fit * (P|ij): L^-1 (Cholesky) or Lambda^-1/2 V^T (eigen); (P|Q)^-1 = fit^T fit
    bool packed = false;         ///< T1: B (and j3c) hold the packed lower triangle, column i(i+1)/2 + j for i >= j
    long zero_pair_blocks = 0;   ///< T1: shell-pair blocks without any significant image (their columns are not stored)
    std::vector<Eigen::Index> col;  ///< T1: packed pair index -> stored column of B, -1 = zero (column compaction)
    std::vector<int> sh0, shn;   ///< T1/S1 (packed): first active function and count of every orbital shell
    double k_screen = 0.0;       ///< S1: copy of Options::k_screen (buildJK dispatches on it)
    // QM_PERIODIC GPU (Claude Generated, Dec 2026): device of the factorised exchange (copy of the Options fields; the
    // device object is created at the first build and lives with the system, which owns the host tensor B it streams)
    std::string gpu_backend;
    int gpu_device = 0, gpu_emulation = 2;
    double gpu_max_mb = 0.0;
    mutable std::shared_ptr<QMGpuPbcExchange> gpu_k;
    mutable bool gpu_k_failed = false;
    std::vector<double> bmax;    ///< S1: max_Q |B| of shell block (a >= b), index a(a+1)/2 + b, 0 = not stored
    Matrix Qaux;                 ///< cartesian -> active aux transform (n_aux_cart x naux)
    int n = 0, naux = 0;
    bool metric_eigen = false;   ///< metric was not positive definite: eigen decomposition with lindep
    int metric_dropped = 0;
    // statistics
    long pair_images = 0;        ///< orbital shell pairs (incl. lattice image) kept
    long gvectors = 0;           ///< reciprocal vectors (half space)
    double setup_ms = 0.0;
    // raw cartesian/active blocks for the tests (filled when keep_raw is set)
    Matrix j2c;                  ///< (P|Q), active aux basis
    Matrix j3c;                  ///< naux x n*n raw (P|ij), active basis
};

/// @brief Build all periodic integrals of a closed-shell Gamma-point RHF.
/// @param basis   flat cartesian orbital basis (Bohr centres in the home cell)
/// @param Q       cartesian -> spherical transform of the orbitals (empty: cartesian)
/// @param aux     auxiliary shells (cartesian, qmri::auxiliaryShells)
/// @param spherical_aux  apply qmri::harmonicTransform to aux shells with L >= 2
/// @param Z       core charges of the atoms (point nuclei), posBohr their positions
/// @return false with `why` on failure
bool buildSystem(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                 bool spherical_aux, const std::vector<int>& Z, const Matrix& posBohr, const Cell& cell,
                 const Options& opt, System& out, std::string& why, bool keep_raw = false);

/// @brief T1 (Claude Generated, Nov 2026): buildSystem with opt.packed: block-built packed lower-triangle tensor.
bool buildSystemPacked(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                       bool spherical_aux, const std::vector<int>& Z, const Matrix& posBohr, const Cell& cell,
                       const Options& opt, System& out, std::string& why, bool keep_raw = false);
void buildJKPacked(const System& sys, const Matrix& P, Matrix& J, Matrix& K, int threads);

/**
 * @brief S1 (Claude Generated, Nov 2026): factorised, screened exchange K = sum_Q (B^Q L)(B^Q L)^T + m S P S.
 *
 * P = L L^T by a pivoted Cholesky decomposition (Cholesky "orbitals", H. Koch, A. Sanchez de Meras, T. B. Pedersen,
 * J. Chem. Phys. 118, 9481 (2003); F. Aquilante, T. B. Pedersen, R. Lindh, J. Chem. Phys. 126, 194106 (2007)): the
 * rank r is the occupied count of an SCF density, so the cost per aux function drops from 2 n^3 to about 3 n^2 r.
 * Screening with t = sys.k_screen: L entries below t are dropped, a shell block (a, b) of B^Q L is skipped when
 * max_Q|B_ab| max|L_b| < t. Packed storage only. Returns false (K untouched) when P is not positive semidefinite
 * to 1e-10 (P - L L^T checked); the caller then uses the unfactorised loop.
 * Fixed row blocks and chunk order: the result does not depend on the thread count.
 */
bool buildKFactorised(const System& sys, const Matrix& P, Matrix& K, int threads, int* rank = nullptr);

/// @brief Pivoted Cholesky P ~ L L^T (stops when the largest residual diagonal is <= tol); false if P - L L^T has an
/// element above check (P not positive semidefinite). Claude Generated (Nov 2026, S1).
bool pivotedCholesky(const Matrix& P, double tol, double check, Matrix& L);

/// @brief J and K of a density P (spin summed): J = sum_Q B^Q (B^Q . P), K = sum_Q B^Q P B^Q + m S P S.
/// Fixed chunks over Q, so the result does not depend on the thread count.
void buildJK(const System& sys, const Matrix& P, Matrix& J, Matrix& K, int threads);

/**
 * @brief Analytic nuclear gradient (Eh/Bohr, natoms x 3) of the Gamma-point RHF energy of buildSystem/buildJK.
 *
 * Claude Generated (Nov 2026, QM_PERIODIC G1; U1 open shell). Converged total density D and energy-weighted density W
 * (RHF: D F D / 2 with the SCF Fock matrix incl. the Madelung term; UHF/UKS: sum_s sum_occ eps c c^T); Da, Db the spin
 * densities of an open-shell reference (null: closed shell). Exchange terms use X(A) = sum_s Ds A Ds (closed: D A D / 2). dE/dR = sum Gamma (ij|P)' - sum M (P|Q)' + D (T' + V') - W S' - m/2 (DSD) S' + E_nn',
 * W = D F D / 2, Gamma_P = c_P D - kx (D C^P D)/2, M = c c^T/2 - kx <C^P, D C^Q D>/4 (kx = exact-exchange share,
 * 1 for HF; the Madelung term is scaled alike; K2: the XC part is added by the engine), c = (P|Q)^-1 (P|D), C^P = (P|Q)^-1 (Q|.);
 * every lattice-summed integral is invariant under a common translation, so the aux / nuclear centre derivatives of the
 * real-space blocks are minus those of the orbital centres; the reciprocal parts move by their phase (-iG).
 */
bool buildGradient(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const std::vector<qmri::Shell>& aux,
                   const std::vector<int>& Z, const Matrix& posBohr, const Cell& cell, const Options& opt, const System& sys,
                   const Matrix& D, const Matrix& W, Matrix& grad, std::string& why, double kx = 1.0,
                   const Matrix* Da = nullptr, const Matrix* Db = nullptr);

// =====================================================================================================================
// Periodic DFT grid (Claude Generated, Nov 2026, QM_PERIODIC K1)
// =====================================================================================================================

/// Atom images that take part in the partition of the periodic grid.
struct PeriodicGridInfo {
    Matrix pos;               ///< cluster atom positions (Bohr): the home atoms first (index = home index), then images
    std::vector<int> Z, home; ///< element and home atom of every cluster atom
    Matrix a;                 ///< size-adjustment a_ij per cluster pair (Becke / Treutler, as qmgrid)
    double R1 = 0.0, R2 = 0.0;///< smooth atom switch g(d): 1 below R1, 0 above R2 (Bohr)
    bool valid = false;
};

/**
 * @brief Periodic quadrature grid: the atomic grids of the home atoms (radial x Lebedev, as qmgrid::buildMolecularGrid)
 * with a smooth local fuzzy-cell partition over all atom images,
 *   P_A(r) = g(|r - R_A|) prod_{B != A} [1 - g(|r - R_B|) (1 - s_AB(r))],  w_p = W_p P_owner(r_p) / sum_C P_C(r_p),
 * s_AB the Becke cell function with the size adjustment of opt.radii_adjust and g a quintic switch between R1 and R2.
 * sum_A over the home atoms of int w_A f = int_cell f for every lattice-periodic f (the partition is a partition of unity
 * at every point and covariant under lattice translations). Points with g(owner) = 0 are dropped. Atoms beyond R2 of a
 * point do not enter it, so the cost per point is set by the atoms within R2. Not PySCF's BeckeGrids (which folds the
 * atomic grids of image atoms into the cell): the PySCF comparison feeds this grid to PySCF.
 */
bool buildPeriodicGrid(const std::vector<int>& Z, const Matrix& posBohr, const Cell& cell, const qmgrid::GridOptions& opt,
                       qmgrid::MolecularGrid& grid, PeriodicGridInfo& info, std::string& why, int threads = 1);

/// @brief Derivative of sum_p f_p w_p with respect to the home atoms (Eh/Bohr, natoms x 3) for the grid of
/// buildPeriodicGrid: points move with their owner, every image moves with its home atom.
bool periodicWeightGradient(const qmgrid::MolecularGrid& grid, const PeriodicGridInfo& info, int natoms, const Vector& f,
                            Matrix& grad, std::string& why, int threads = 1);

/// @brief AO evaluator of the Gamma-point Bloch sums phi_m(r) = sum_T phi_m(r - T) in the active basis (Q, empty =
/// cartesian): the images of every shell that reach a point within R2 of a home atom (AOEvaluator's own cut
/// a_min r^2 > 80), mapped onto the home function by a stacked transform.
qmgrid::AOEvaluator blochEvaluator(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const Matrix& posBohr,
                                   const Cell& cell, double reach, long* nimages = nullptr);

/// @brief Gradient (Eh/Bohr) of ewaldEnergy.
Matrix ewaldGradient(const std::vector<double>& q, const Matrix& posBohr, const Cell& cell, double precision);

/// @brief Ewald energy 1/2 sum'_{ijT} q_i q_j / |r_ij + T| of point charges (Bohr), with the G = 0 (background)
/// convention of PySCF's Cell.ewald() (term -pi Q^2 / (2 eta^2 V) for a charged cell).
double ewaldEnergy(const std::vector<double>& q, const Matrix& posBohr, const Cell& cell, double precision);

/// @brief Madelung constant of PySCF (tools.pbc.madelung at the Gamma point): -2 x Ewald energy of one unit charge.
double madelungConstant(const Cell& cell, double precision);

/// @brief Test hook: cartesian vacuum blocks with the kernels of this file (no images, full 1/r): S, T, V, (P|Q),
/// (ij|P) as naux_cart x ncart^2. Used by the unit test against qmint/qmri. Claude Generated (Nov 2026).
void vacuumBlocks(const std::vector<GTO::Orbital>& basis, const std::vector<qmri::Shell>& aux, const std::vector<int>& Z,
                  const Matrix& posBohr, Matrix& S, Matrix& T, Matrix& V, Matrix& j2c, Matrix& j3c);

}  // namespace qmpbc
