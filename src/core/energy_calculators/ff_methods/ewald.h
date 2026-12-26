/*
 * < Ewald summation for point charges in an orthorhombic periodic cell >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (Nov 2026, work package B0 of the periodic box plan): a stand-alone
 * direct Ewald sum for point charges. Not connected to GFN-FF or the EEQ yet (B2/B3).
 * Status: AI-generated, machine-tested (test_cases/unit/test_ewald.cpp), no human testing.
 *
 * ---------------------------------------------------------------------------------------
 * What is computed (atomic units: positions in Bohr, charges in e, energy in Eh, no 4 pi eps0)
 * ---------------------------------------------------------------------------------------
 * Periodic Coulomb energy of N point charges q_i at r_i in a box L_x x L_y x L_z (V = volume):
 *
 *   E = 1/2 sum_n' sum_i sum_j q_i q_j / |r_ij + n L|      (n = image vector, ' = no i=j at n=0)
 *
 * The sum is only conditionally convergent. Ewald (1921) splits 1/r = erfc(a r)/r + erf(a r)/r
 * (a = alpha, the splitting parameter, 1/Bohr) and sums the short-range part in real space and
 * the smooth part in reciprocal space (Allen & Tildesley, "Computer Simulation of Liquids",
 * 2nd ed. 2017, Sec. 6.2; Frenkel & Smit, "Understanding Molecular Simulation", 2nd ed.,
 * Sec. 12.1 -- section numbers from memory, unverified; the formulas below are re-derived
 * and checked by the unit tests, not taken from a page):
 *
 *   E_real  = sum_{i<j} q_i q_j erfc(a r_ij) / r_ij                    (minimum image, r_ij < r_cut)
 *   E_recip = (1/(2V)) sum_{k != 0} (4 pi / k^2) exp(-k^2/(4 a^2)) |S(k)|^2,
 *             S(k) = sum_j q_j exp(i k.r_j),  k = 2 pi (n_x/L_x, n_y/L_y, n_z/L_z)
 *   E_self  = -(a / sqrt(pi)) sum_i q_i^2
 *   E_bg    = -pi Q^2 / (2 a^2 V),  Q = sum_i q_i  (uniform neutralising background; 0 if Q = 0)
 *
 * Boundary condition: "tin-foil" (the infinite lattice is embedded in a conductor, eps' = inf).
 * The surface term 2 pi |sum_i q_i r_i|^2 / ((2 eps' + 1) V) of de Leeuw, Perram & Smith (1980)
 * is therefore zero and NOT added; the k = 0 term is dropped (from memory, unverified citation).
 *
 * Real space under the minimum image only: requires r_cut <= L_min/2. Contributions of further
 * images (including an atom with its own images at distance >= L) are neglected; with the
 * parameter choice below a r_cut = sqrt(-ln eps), so they are below eps.
 *
 * Potentials phi_i = dE/dq_i. E is a quadratic form in q, E = 1/2 q^T A q, so phi = A q and
 * E = 1/2 sum_i q_i phi_i. A is the Ewald matrix the periodic EEQ needs (B3):
 *   A_ij = erfc(a r_ij)/r_ij [i != j, MIC, r < r_cut]
 *        + (4 pi / V) sum_{k != 0} exp(-k^2/(4a^2))/k^2 cos(k.(r_i - r_j))
 *        - (2 a / sqrt(pi)) delta_ij - pi / (a^2 V)
 *
 * ---------------------------------------------------------------------------------------
 * B2 (Nov 2026): Gaussian charges (GFN-FF EEQ), optional per-atom width alp_i (Bohr^2)
 * ---------------------------------------------------------------------------------------
 * GFN-FF interacts its EEQ charges as Gaussian clouds, pair term q_i q_j erf(g_ij r)/r with
 * g_ij = 1/sqrt(alp_i + alp_j) (alp_i = alpeeq_i = (alpha_i + ff q_i)^2, gfnff_ini.f90:718-725), and keeps
 * the Gaussian self-energy q_i^2/sqrt(2 pi alp_i) in its EEQ self term. With erf = 1 - erfc the periodic
 * pair energy of the clouds, for the same tin-foil / k = 0-dropped convention as the point charges, is
 *
 *   E_G = E_pt(real + reciprocal + self + background)
 *         - sum_{(i,j,n) != (i,i,0)} 1/2 q_i q_j erfc(g_ij |r_ij + n|)/|r_ij + n|        (short range, MIC)
 *         + (pi Q / V) sum_i q_i alp_i                                                   (Q != 0 only)
 *
 * Derivation (Poisson summation of the absolutely convergent correction h_ij(r) = -erfc(g_ij r)/r with
 * h_ij(k = 0) = -pi (alp_i + alp_j)): the k != 0 part of the correction is exactly the difference
 * between the Gaussian and the point-charge reciprocal sums, the k = 0 part, -(pi Q/V) sum_i q_i alp_i,
 * is NOT in the convention "k = 0 dropped" and has to be added back; it is the interaction of the
 * neutralising background with the difference between a cloud and a point (space average of
 * -q erfc(r/sqrt alp)/r is -pi q alp). For Q = 0 it vanishes, and E_G -> sum_{i<j} q_i q_j erf(g r)/r
 * for L -> infinity (the point-Ewald sum tends to sum_{i<j} q_i q_j / r, the correction to
 * -sum_{i<j} q_i q_j erfc(g r)/r; the (i,i,0) term of the correction is the Gaussian minus the point
 * self-energy, which both sides exclude, and the images (i,i,n != 0) carry erfc(g L) < 1e-16).
 * The correction is applied only for g_ij r < GAUSSIAN_CORRECTION_XMAX (erfc(6) = 2e-17, below one
 * ulp of the 1/r it corrects); the real-space loop radius r_cut must therefore reach
 * gaussianCorrectionRadius(alp) = XMAX / g_min, g_min = 1/sqrt(2 max_i alp_i), and stay below L_min/2.
 * Derivation and tests: docs/WP-PERIODIC-NONBONDED.md, section B2.
 *
 * Not implemented: PME/particle-mesh (cost here is O(N^1.5) at best), triclinic cells, the dipole (vacuum)
 * boundary term, slab correction. Threading is done by the caller over the range functions (FFWorkspace,
 * per-partition accumulators, deterministic order). The atomic virial of the sum (N1, Nov 2026) is in
 * realSpaceVirialRange() / reciprocalVirialRange() / backgroundVirial(), derivation in ewald.cpp, FD-tested
 * in ctest pbc_virial (docs/WP-PERIODIC-NONBONDED.md, section N1).
 */

#pragma once

#include "src/tools/pbc_gather.h"
#include "src/tools/pbc_utils.h"
#include "src/tools/cell_geometry.h"

#include <Eigen/Dense>

#include <complex>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace curcuma {
namespace ewald {

/// B2: the Gaussian correction -erfc(g r)/r is applied for g r < XMAX; erfc(6) = 2.2e-17 (Claude Generated, Nov 2026)
constexpr double GAUSSIAN_CORRECTION_XMAX = 6.0;

/*! \brief Radius beyond which every Gaussian correction is below XMAX: XMAX * sqrt(2 max_i alp_i) - Claude Generated (Nov 2026, B2) */
double gaussianCorrectionRadius(const Eigen::VectorXd& alp);

/*! \brief Per-atom, per-axis phase factors exp(i 2 pi n x_a / L_a), n = 0..nmax - Claude Generated (Nov 2026, B2)
 * Built once per geometry (phaseTable), read by reciprocalRange() from any thread.
 * P1 (Nov 2026): structure of arrays, n-major (re[a][n * natoms + i] = cos, im = sin), so that the atom loop
 * of reciprocalRange() reads contiguous memory and vectorises; negative n is the complex conjugate.
 */
struct EwaldPhaseTable {
    int natoms = 0;
    int nmax[3] = { 0, 0, 0 };
    std::vector<double> re[3]; ///< [n * natoms + atom], n = 0..nmax: cos(2 pi n x_a / L_a)
    std::vector<double> im[3]; ///< [n * natoms + atom]: sin(2 pi n x_a / L_a)
};

/*! \brief Geometry data of one Ewald evaluation, shared by every consumer of the same geometry - Claude Generated (Nov 2026, P1)
 *
 * The periodic EEQ applies the Ewald matrix 15-25 times per geometry (CG iterations) and the workspace evaluates
 * the Coulomb energy and gradient once more at the same geometry. Everything that depends only on the geometry
 * and the widths alp is built once here: the minimum-image pair list, the real-space kernel
 * K_ij = erfc(a r)/r - erfc(g_ij r)/r and its derivative dK/dr per pair, and the phase table. The kernel arrays
 * are left empty when they would exceed the memory cap (buildGeometryCache), and the range functions then
 * evaluate the kernel per call as before. Lifetime: until the next geometry (validFor() compares positions,
 * widths and the Ewald parameters bit for bit).
 */
struct EwaldGeometryCache {
    Eigen::MatrixXd pos;                     ///< N x 3 positions (Bohr), column-major copy; part of the key
    Eigen::VectorXd alp;                     ///< Gaussian widths (Bohr^2), empty = point charges; part of the key
    double alpha = 0.0, r_cut = 0.0, k_max = 0.0; ///< Ewald parameters the data belong to; part of the key
    std::vector<std::pair<int, int>> pairs;  ///< minimum-image pairs i < j with r < r_cut
    std::vector<double> kernel;              ///< K_ij per pair (empty: over the memory cap, evaluated per call)
    std::vector<double> dkernel;             ///< dK_ij/dr per pair (same length as kernel)
    EwaldPhaseTable table;                   ///< phase factors of pos
    bool valid = false;
    double build_ms = 0.0;                   ///< wall time of the last build
    double pairs_ms = 0.0, kernel_ms = 0.0, table_ms = 0.0; ///< its split (pair search, kernel values, phase table)
    long builds = 0, reuses = 0;             ///< statistics (profile, tests)
    bool hasKernel() const { return valid && kernel.size() == pairs.size() && !pairs.empty(); }
    /// Bytes held by the pair list, kernel arrays and phase table
    size_t bytes() const;
};

/// Parallel runner for the cache build: calls f(t) for t = 0 .. T-1 (any order, any thread) and returns when all are done.
using EwaldParallelFor = std::function<void(int T, const std::function<void(int)>& f)>;

/*! \brief Ewald parameters (atomic units) - Claude Generated (Nov 2026) */
struct EwaldParameters {
    double alpha = 0.0; ///< splitting parameter a (1/Bohr)
    double r_cut = 0.0; ///< real-space cutoff (Bohr), <= L_min/2
    double k_max = 0.0; ///< reciprocal-space cutoff |k| <= k_max (1/Bohr)
};

/*! \brief Choose alpha and k_max for a target tolerance eps at a given real-space cutoff - Claude Generated (Nov 2026)
 * \param cell      active orthorhombic cell (Bohr)
 * \param tolerance eps, e.g. 1e-8; the largest neglected term relative to its prefactor
 * \param r_cut     real-space cutoff (Bohr); <= 0 selects L_min/2
 *
 * Derivation (per-term criterion, not a rigorous bound on the total error):
 *  - Real space: the first neglected pair term is q_i q_j erfc(a r_cut)/r_cut. For x > 1,
 *    erfc(x) < exp(-x^2)/(x sqrt(pi)) < exp(-x^2). Requiring exp(-(a r_cut)^2) = eps gives
 *        a = sqrt(-ln eps) / r_cut.
 *  - Reciprocal space: the k-terms carry the Gaussian factor exp(-k^2/(4 a^2)) (times
 *    4 pi/k^2 |S|^2/V, which decays as well). Requiring exp(-k_max^2/(4 a^2)) = eps gives
 *        k_max = 2 a sqrt(-ln eps).
 *  Refined error estimates exist (Kolafa & Perram 1992, from memory, unverified); the unit
 *  tests measure the actual error against tighter settings instead.
 */
EwaldParameters chooseEwaldParameters(const PBCUtils::OrthoCell& cell, double tolerance, double r_cut = -1.0);
/// Claude Generated (Dec 2026, triclinic stage 2): any cell shape; an orthorhombic cell takes the OrthoCell
/// overload above, a skewed one the same formulas with r_cut <= 0 -> w_min/2 (smallest perpendicular width).
EwaldParameters chooseEwaldParameters(const PBCUtils::CellGeometry& cell, double tolerance, double r_cut = -1.0);

/*! \brief Energy split into the four Ewald terms (Eh) - Claude Generated (Nov 2026) */
struct EwaldEnergyTerms {
    double real = 0.0;
    double reciprocal = 0.0;
    double self = 0.0;
    double background = 0.0;
    /// B2: (pi Q/V) sum_i q_i alp_i for Gaussian charges in a charged cell; 0 for point charges or Q = 0
    double gaussian_background = 0.0;
    double total() const { return real + reciprocal + self + background + gaussian_background; }
    EwaldEnergyTerms& operator+=(const EwaldEnergyTerms& o)
    {
        real += o.real;
        reciprocal += o.reciprocal;
        self += o.self;
        background += o.background;
        gaussian_background += o.gaussian_background;
        return *this;
    }
};

/*! \brief Everything one evaluation can return - Claude Generated (Nov 2026) */
struct EwaldResult {
    EwaldEnergyTerms terms;
    Eigen::MatrixXd gradient;  ///< N x 3, dE/dr_i (Eh/Bohr); empty unless requested
    Eigen::VectorXd potentials; ///< N, phi_i = dE/dq_i (Eh/e); empty unless requested
};

/*! \brief Direct Ewald sum for point charges in an orthorhombic cell - Claude Generated (Nov 2026)
 *
 * Positions: N x 3 matrix (Bohr, rows are atoms, need not be wrapped into the box).
 * Charges: N-vector (e). Every call is independent (no cached geometry).
 */
class EwaldSum {
public:
    /*! \brief Set up the cell, alpha, r_cut and the list of k vectors
     * \throws std::invalid_argument for an inactive cell, alpha <= 0, r_cut > L_min/2 or k_max <= 0
     */
    EwaldSum(const PBCUtils::OrthoCell& cell, double alpha, double r_cut, double k_max);
    EwaldSum(const PBCUtils::OrthoCell& cell, const EwaldParameters& p)
        : EwaldSum(cell, p.alpha, p.r_cut, p.k_max)
    {
    }
    /*! \brief Any cell shape - Claude Generated (Dec 2026, triclinic stage 2)
     *
     * An orthorhombic CellGeometry builds exactly the OrthoCell sum above (same k list, same code paths, same bits).
     * A skewed (reduced) cell: k = 2 pi Ainv^T n (rows of Ainv are the reciprocal vectors without 2 pi), all integer n
     * with |n_a| <= k_max |a_a| / (2 pi) (n_a = k.a_a / (2 pi)) and |k| <= k_max; phases from the fractional
     * coordinates s = Ainv r; real space with the general minimum image, r_cut <= w_min/2; V = |det A|.
     * The real-space, reciprocal and background virial formulas hold unchanged (they only use the Cartesian pair
     * vector d, the Cartesian k and V; under r -> (1 + eps) r, k -> (1 - eps) k for symmetric eps in any lattice).
     */
    EwaldSum(const PBCUtils::CellGeometry& cell, double alpha, double r_cut, double k_max);
    EwaldSum(const PBCUtils::CellGeometry& cell, const EwaldParameters& p)
        : EwaldSum(cell, p.alpha, p.r_cut, p.k_max)
    {
    }
    /// True for a skewed cell (general code path); cell() is then an inactive OrthoCell (the GPU refuses such cells).
    bool isSkewed() const { return m_skew; }
    const PBCUtils::CellGeometry& cellGeometry() const { return m_geom; }

    /// Total energy E (Eh). gaussian_alp (B2): per-atom alp_i (Bohr^2) of Gaussian charges, nullptr = points.
    double energy(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        const Eigen::VectorXd* gaussian_alp = nullptr) const;
    /// Gradient dE/dr_i (N x 3, Eh/Bohr; the force is its negative, as everywhere in curcuma).
    Eigen::MatrixXd gradient(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        const Eigen::VectorXd* gaussian_alp = nullptr) const;
    /// Potentials phi_i = dE/dq_i = (A q)_i without building A (what an iterative EEQ solver needs).
    Eigen::VectorXd potentials(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        const Eigen::VectorXd* gaussian_alp = nullptr) const;
    /// Energy terms plus, on request, gradient and potentials in one pass over pairs and k vectors.
    EwaldResult evaluate(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        bool want_gradient, bool want_potentials, const Eigen::VectorXd* gaussian_alp = nullptr) const;
    /// Dense Ewald matrix A (N x N, symmetric), A q = phi. O(N^2 N_k) flops (reciprocal part as rank-k updates
    /// in blocks of k vectors, B3): the dense EEQ matrix of a periodic cell up to ~1000 atoms, and tests.
    /// With gaussian_alp: A_ij -= erfc(g_ij r)/r (pairs, g r < XMAX) and A_ij += (pi/V)(alp_i + alp_j) (all i, j).
    /// run (Claude Generated, Nov 2026, CPU stage 2 of WP-PERIODIC-XTB): optional thread runner for the real-space
    /// pair kernels (every element written once, same bits with and without it). The phase blocks stay serial (a
    /// threaded fill changed the FMA choices of the complex products), the rank-k updates are BLAS calls whose
    /// threads follow the caller's BLAS setting.
    Eigen::MatrixXd matrix(const Eigen::MatrixXd& positions, const Eigen::VectorXd* gaussian_alp = nullptr,
        const PBCGather::StripeRunner* run = nullptr) const;
    /// Reciprocal-space diagonal A_ii = sum_{k != 0} (4 pi/V) exp(-k^2/(4a^2))/k^2, the same for every atom
    /// (|e^{ik r}|^2 = 1); with the self and background terms it gives the diagonal of A for a Jacobi
    /// preconditioner without the matrix (B3, Claude Generated Nov 2026).
    double reciprocalDiagonal() const;
    /// Diagonal of the Gaussian-charge Ewald matrix, A_ii = reciprocalDiagonal() - 2a/sqrt(pi) - pi/(a^2 V)
    /// + 2 pi alp_i / V (the last term only with gaussian_alp). No pair term: real-space pairs have i != j.
    Eigen::VectorXd diagonal(int natoms, const Eigen::VectorXd* gaussian_alp = nullptr) const;

    /*! \brief Real-space pair kernel erfc(a r)/r and its r-derivative (point charges) */
    static double realSpaceKernel(double r, double alpha, double& dkernel_dr);

    // ---- Range interface (B2, Claude Generated Nov 2026): the same four pieces evaluate() is made of,
    // callable per index range from several threads. Every function ADDS into `acc` (terms, and
    // gradient / potentials when they have size N x 3 / N); the caller allocates and reduces.

    /// Pairs (i < j) with minimum-image distance < r_cut; linked cells when every axis has >= 3 cells.
    std::vector<std::pair<int, int>> realSpacePairs(const Eigen::MatrixXd& positions) const;
    /// Phase factors per atom and axis for reciprocalRange().
    EwaldPhaseTable phaseTable(const Eigen::MatrixXd& positions) const;
    /// Real-space terms of pairs[begin, end): point kernel, minus the Gaussian correction when gaussian_alp is given.
    void realSpaceRange(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        const std::vector<std::pair<int, int>>& pairs, int begin, int end, const Eigen::VectorXd* gaussian_alp,
        bool want_gradient, bool want_potentials, EwaldResult& acc) const;
    /// Reciprocal terms of the k vectors [k_begin, k_end) (indices into the stored half-space list).
    void reciprocalRange(const EwaldPhaseTable& table, const Eigen::VectorXd& charges, int k_begin, int k_end,
        bool want_gradient, bool want_potentials, EwaldResult& acc) const;
    /*! \brief P1: build (or keep) the shared geometry data for positions/gaussian_alp - Claude Generated (Nov 2026)
     * Returns true when the cache was rebuilt, false when it already held this geometry. max_kernel_bytes caps the
     * kernel arrays (16 bytes per pair); above it only the pair list and the phase table are stored. T > 1 with a
     * runner splits the pair search (by linked-cell slabs, concatenated in slab order: the list is the same for every
     * T) and the kernel evaluation (linear pair ranges).
     */
    bool buildGeometryCache(const Eigen::MatrixXd& positions, const Eigen::VectorXd* gaussian_alp, EwaldGeometryCache& cache,
        size_t max_kernel_bytes, int T = 1, const EwaldParallelFor& run = nullptr) const;
    /// True when cache holds the data of exactly these positions, widths and this sum's parameters.
    bool cacheValidFor(const EwaldGeometryCache& cache, const Eigen::MatrixXd& positions, const Eigen::VectorXd* gaussian_alp) const;
    /// realSpaceRange() over cache.pairs[begin, end) with the stored kernel (bitwise the same numbers as the per-call
    /// kernel); falls back to realSpaceRange() when the kernel arrays are empty.
    void realSpaceRangeCached(const EwaldGeometryCache& cache, const Eigen::VectorXd& charges, int begin, int end,
        bool want_gradient, bool want_potentials, EwaldResult& acc) const;

    /// Self, neutralising background and (with gaussian_alp) the Gaussian background term; O(N), one call.
    void selfAndBackground(const Eigen::VectorXd& charges, const Eigen::VectorXd* gaussian_alp,
        bool want_potentials, EwaldResult& acc) const;

    // ---- Atomic virial Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates (Claude Generated, Nov 2026, N1).
    // Separate passes, so the energy/gradient loops above stay as they are. Derivation in ewald.cpp.
    /// Real space over cache.pairs[begin, end): Xi_ab -= q_i q_j (dK/dr / r) d_a d_b (stored dK, else per call).
    void realSpaceVirialRange(const EwaldGeometryCache& cache, const Eigen::VectorXd& charges, int begin, int end,
        Eigen::Matrix3d& virial) const;
    /// Reciprocal space over [k_begin, k_end): Xi_ab += E_k [delta_ab - 2 k_a k_b (1/k^2 + 1/(4 a^2))], E_k = w_k |S(k)|^2.
    void reciprocalVirialRange(const EwaldPhaseTable& table, const Eigen::VectorXd& charges, int k_begin, int k_end,
        Eigen::Matrix3d& virial) const;
    /// Background terms: E_bg and E_gbg are proportional to 1/V, so Xi_ab = (E_bg + E_gbg) delta_ab; the self term is 0.
    static Eigen::Matrix3d backgroundVirial(const EwaldEnergyTerms& terms)
    {
        return (terms.background + terms.gaussian_background) * Eigen::Matrix3d::Identity();
    }

    const EwaldParameters& parameters() const { return m_par; }
    int numberOfKVectors() const { return static_cast<int>(m_kvectors.size()); }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G2): the half-space k vectors as kx ky kz weight (4 per k, the
    /// weight already doubled for the -k partner), for a device build of matrix().
    std::vector<double> kVectorTable() const
    {
        std::vector<double> t;
        t.reserve(4 * m_kvectors.size());
        for (const KVector& kv : m_kvectors) {
            t.push_back(kv.k[0]);
            t.push_back(kv.k[1]);
            t.push_back(kv.k[2]);
            t.push_back(kv.weight);
        }
        return t;
    }
    double volume() const { return m_volume; }
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3): the cell, the integer indices n of the half-space k
    /// vectors (3 per k, the order of kVectorTable()) and the largest |n_a| per axis, for the device Ewald.
    const PBCUtils::OrthoCell& cell() const { return m_cell; }
    std::vector<int> kVectorIndices() const
    {
        std::vector<int> t;
        t.reserve(3 * m_kvectors.size());
        for (const KVector& kv : m_kvectors) {
            t.push_back(kv.n[0]);
            t.push_back(kv.n[1]);
            t.push_back(kv.n[2]);
        }
        return t;
    }
    int nmax(int axis) const { return m_nmax[axis]; }

private:
    // Dec 2026 (triclinic stage 2): the loops with a minimum image are templates on the cell shape; the SKEW = false
    // instantiation keeps the Nov 2026 statements (a run-time branch inside such loops moved last bits in stage 1).
    template <bool SKEW> void realSpaceRangeT(const Eigen::MatrixXd& positions, const Eigen::VectorXd& charges,
        const std::vector<std::pair<int, int>>& pairs, int begin, int end, const Eigen::VectorXd* gaussian_alp,
        bool want_gradient, bool want_potentials, EwaldResult& acc) const;
    template <bool SKEW> void realSpaceRangeCachedGradT(const EwaldGeometryCache& cache, const Eigen::VectorXd& charges,
        int begin, int end, bool want_potentials, EwaldResult& acc) const;
    template <bool SKEW> void realSpaceVirialRangeT(const EwaldGeometryCache& cache, const Eigen::VectorXd& charges,
        int begin, int end, Eigen::Matrix3d& virial) const;
    template <bool SKEW> void fillPairKernelsT(EwaldGeometryCache& cache, const Eigen::VectorXd* gaussian_alp, size_t npairs,
        int T, const std::function<void(const std::function<void(int)>&)>& parallel) const;
    template <bool SKEW> void matrixRealSpaceT(const Eigen::MatrixXd& positions, const Eigen::VectorXd* gaussian_alp,
        const std::vector<std::pair<int, int>>& pairs, Eigen::MatrixXd& A, const PBCGather::StripeRunner* run) const;
    EwaldPhaseTable phaseTableSkew(const Eigen::MatrixXd& positions) const;

    /// One reciprocal vector of the half space (n and -n give the same term; only one is stored).
    struct KVector {
        int n[3];      ///< integer indices
        double k[3];   ///< 2 pi n_a / L_a (1/Bohr)
        double weight; ///< (4 pi / V) exp(-k^2/(4 a^2)) / k^2; already doubled for the -k partner
    };

    PBCUtils::OrthoCell m_cell;
    bool m_skew = false;                ///< Dec 2026: skewed cell, general minimum image and fractional phases
    PBCUtils::CellGeometry m_geom;      ///< the cell (also filled for an orthorhombic CellGeometry)
    EwaldParameters m_par;
    double m_volume = 0.0;
    int m_nmax[3] = { 0, 0, 0 };
    std::vector<KVector> m_kvectors;
};

/*! \brief Device back end of the Ewald pair terms of Gaussian charges - Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2, S3)
 *
 * Implemented in the CUDA plugin (cuda/ewald_gpu.cu, GfnffEwaldGPU), called by the CPU code that owns the algorithm:
 * EEQSolver::calculateFinalChargesPeriodic (matrix-free pcg: one potentials() per operator call) and
 * FFWorkspace::evaluateEwaldCoulomb (energy, gradient, virial at fixed charges). The device computes exactly the parts
 * EwaldSum::realSpaceRangeCached + reciprocalRange (+ realSpaceVirialRange + reciprocalVirialRange) compute on the CPU:
 * the real-space pairs (i != j, minimum image, r < r_cut, kernel erfc(a r)/r - erfc(g_ij r)/r) and the k != 0 sum.
 * Self, background and Gaussian background (O(N)) stay with the caller (EwaldSum::selfAndBackground).
 * Every call returns false on a device failure (message in lastError()); the caller then takes the CPU path and
 * reports a counted GPU fallback. Results are deterministic (fixed-order reductions, no atomic additions).
 */
class EwaldDeviceOps {
public:
    virtual ~EwaldDeviceOps() = default;
    /// Make the device hold pair list, kernel values and phase table of (ew, positions, alp); a no-op when it already
    /// holds them (bitwise key on positions, alp, cell and parameters, as EwaldSum::cacheValidFor).
    virtual bool prepare(const EwaldSum& ew, const Eigen::MatrixXd& positions, const Eigen::VectorXd& alp) = 0;
    /// y = (A_real + A_recip) x of the prepared geometry (the potentials of realSpaceRangeCached + reciprocalRange).
    virtual bool potentials(const Eigen::VectorXd& x, Eigen::VectorXd& y) = 0;
    /// Pair energy terms.real / .reciprocal of charges q (other fields untouched); gradient N x 3 (Eh/Bohr, resized)
    /// when grad != nullptr; virial (real + reciprocal pair part, Eh) when virial != nullptr.
    virtual bool evaluate(const Eigen::VectorXd& q, EwaldEnergyTerms& terms, Eigen::MatrixXd* grad, Eigen::Matrix3d* virial) = 0;
    /// Reciprocal part by smooth PME (PARAMs pme, pme_spacing, pme_order). Before the first prepare(). False: not available.
    virtual bool configurePme(bool on, double spacing, int order) { (void)spacing; (void)order; return !on; }
    virtual std::string lastError() const = 0;
    /// Milliseconds of the last prepare() that rebuilt the device data (0 on a key hit), for the step profile.
    virtual double lastPrepareMs() const = 0;
};

} // namespace ewald
} // namespace curcuma
