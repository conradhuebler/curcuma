/*
 * < EEQ (Electronegativity Equalization) Charge Solver >
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * This file contains a standalone EEQ (Electronegativity Equalization) solver
 * extracted from GFN-FF implementation for reusability across force field methods.
 *
 * References:
 * - S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665-15673
 *   (GFN-FF with EEQ charge model)
 * - R. T. Sanderson, Chemical Bonds and Bond Energy, Academic Press, 1976
 *   (Original electronegativity equalization concept)
 */

#pragma once

#include "src/core/global.h"
#include "src/core/config_manager.h"
#include "src/core/parameter_macros.h"
#include "src/core/charge_extrapolation.h"
#include "src/core/energy_calculators/ff_methods/gfnff_param_tables.h"  // Claude Generated (Sep 2026): runtime EEQ tables

#include <Eigen/Dense>
#include <deque>
#include <functional>
#include <string>
#include <vector>
#include <memory>
#include <optional>

class CxxThreadPool;  // Forward declaration for pool-based parallelisation

/**
 * @brief Distance mode for EEQ matrix construction
 *
 * Controls which type of interatomic distances are used in the EEQ Coulomb matrix:
 * - Topological: Floyd-Warshall bond path distances (for Phase 1 topology charges)
 * - Geometric: Euclidean xyz distances (for Phase 2 energy charges)
 *
 * CRITICAL FIX (January 17, 2026): The Fortran reference uses DIFFERENT distance modes
 * for Phase 1 vs Phase 2:
 * - Phase 1 (goedeckera): Topological distances (`pair(ij)` from Floyd-Warshall)
 * - Phase 2 (goed_gfnff): Geometric distances (`r(ij)` from xyz coordinates)
 *
 * Claude Generated - January 17, 2026
 */
enum class EEQDistanceMode {
    Topological,  ///< Phase 1: Floyd-Warshall bond path distances
    Geometric     ///< Phase 2: Euclidean xyz distances
};

/**
 * @brief Linear solve method for EEQ system
 *
 * Controls the algorithm used to solve the augmented EEQ linear system:
 * - LU: PartialPivLU on full augmented matrix (baseline, always works)
 * - SchurCholesky: Exploit SPD structure of NxN Coulomb sub-matrix via Cholesky,
 *   then Schur complement for constraint rows (~2x faster than LU)
 * - PCG: Preconditioned Conjugate Gradient with Schur complement constraint
 *   handling. O(N²·k) where k << N for warm-started MD/optimization (~10-30x for N>500)
 * - Auto: First-call benchmark chooses fastest method (SchurCholesky or PCG),
 *   then caches decision for subsequent calls. Default for optimal performance.
 *
 * Claude Generated - March 2026 (Performance optimization)
 */
enum class EEQSolveMethod {
    LU,             ///< PartialPivLU on full augmented system (baseline)
    SchurCholesky,  ///< Cholesky on NxN SPD block + Schur complement for constraints
    LDLT,           ///< Bunch-Kaufman LDL^T on NxN block (indefinite-capable) + Schur; LLT-fail fallback
    Batched,        ///< Per-fragment Cholesky (GPU only); CPU falls back to SchurCholesky
    PCG,            ///< Preconditioned Conjugate Gradient with warm start
    ProjectedPCG,   ///< Constraint-projected PCG on A_nn: ONE iterative solve for any number of fragments
    Auto            ///< Threshold rule: ProjectedPCG for N >= eeq_ppcg_min_atoms and nfrag >= eeq_ppcg_min_nfrag, else SchurCholesky. Resolved by EEQSolver::resolveMethod (CPU and GPU share it).
};

/**
 * @brief Local-inverse preconditioner for the projected PCG of the EEQ system (opt-in,
 *        `-eeq_solver.eeq_ppcg_precond localinv`). Claude Generated (Oct 2026).
 *
 * **Problem.** The fragment-constrained EEQ system is the KKT system
 *     A q + C^T lambda = b,   C q = d,
 * A = A_nn (N x N, SPD: hardness diagonal + erf(r_ij/sqrt(a_i+a_j))/r_ij), C the 0/1 fragment
 * membership (nfrag x N). The projected CG (EEQSolver::solveWithProjectedPCG) iterates on the
 * tangent space null(C): residuals are projected with P = I - C^T (C C^T)^-1 C.
 *
 * **Constraint preconditioner** (Gould, Hribar, Nocedal, SIAM J. Sci. Comput. 23 (2001) 1376;
 * Keller, Gould, Wathen, SIAM J. Matrix Anal. Appl. 21 (2000) 1300). For any SPD G ~ A^-1 the
 * preconditioned residual is the solution z of
 *     [G^-1 C^T; C 0] [z; mu] = [r; 0]   =>   z = P_G r,
 *     P_G = G - G C^T S^-1 C G,   S = C G C^T  (nfrag x nfrag, SPD).
 * Properties used by the CG: (i) C P_G = 0, so z and every search direction stay in null(C) and
 * q keeps satisfying C q = d; (ii) P_G is symmetric, P_G C^T = 0, and for r in null(C), r != 0,
 *     r^T P_G r = |G^1/2 r|^2 - |G^1/2 C^T S^-1 C G r|^2 > 0
 * (Cauchy-Schwarz in the G inner product; equality only for r in range(C^T), which is orthogonal
 * to null(C)) - P_G is positive definite on the tangent space exactly when G is SPD. (iii) For
 * G = A^-1, P_G = (P A P)^+ on null(C): the ideal preconditioner. The Jacobi path is the special
 * case G = diag(A)^-1, where S is diagonal (fragments are disjoint).
 *
 * **G = local inverse** (a sparse approximate inverse built from local dense inverses; cf.
 * Benzi, J. Comput. Phys. 182 (2002) 418, section 5). A is long-ranged, A^-1 is short-ranged
 * (screening by the hardness diagonal). For each atom i: E_i = atoms within R_ext of i, invert
 * the dense block A[E_i,E_i] (here: Cholesky + one solve for the column of i), keep the entries
 * of row i with r_ij <= R. G_ij = (Gl_ij + Gl_ji)/2. Symmetrising does not guarantee
 * definiteness, so G is checked with a sparse Cholesky; S is factorised the same way. Any
 * failure (or rz <= 0 / pAp <= 0 during the CG) means Jacobi is used instead - never a wrong M.
 *
 * Cost: build O(N n_ext^3 / 3) with n_ext ~ atoms within R_ext (independent per atom, parallel,
 * the result does not depend on the thread count); per CG iteration two sparse products and
 * one nfrag-size sparse triangular solve pair, against one dense N^2 matvec.
 */
struct LocalInversePreconditioner {
    bool ok = false;           ///< false: build failed (G or S not SPD) - use Jacobi
    std::string why;           ///< reason of a failed build
    int natoms = 0;
    int nfrag = 0;
    std::vector<int> frag;     ///< fragment index of every atom (from C)
    Matrix geometry;           ///< geometry (Bohr) of the build, for the rebuild criterion
    Eigen::SparseMatrix<double, Eigen::RowMajor> G;  ///< symmetric local inverse, N x N
    Eigen::SparseMatrix<double, Eigen::RowMajor> H;  ///< G C^T, N x nfrag
    Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> S_llt;  ///< factor of S = C G C^T
    Matrix S_inv;              ///< dense S^-1 (nfrag x nfrag) when the GPU applies it (else empty)
    double nnz_per_row = 0.0;  ///< mean stored entries per row of G
    double mean_block = 0.0;   ///< mean dense block size n_ext
    double build_ms = 0.0;
    double blocks_ms = 0.0;    ///< part of build_ms: neighbour lists + dense block inverses
    double check_ms = 0.0;     ///< part of build_ms: sparse Cholesky of G (definiteness check)
    double sinv_ms = 0.0;      ///< part of build_ms: dense S^-1 (GPU path only)

    /// z = P_G r = G r - H S^-1 C G r. Deterministic (fixed summation order).
    void apply(const Vector& r, Vector& z, Vector& t) const;
};

/**
 * @brief EEQ (Electronegativity Equalization) charge solver
 *
 * Standalone utility for calculating atomic partial charges using the EEQ method.
 * Implements the two-phase algorithm from GFN-FF:
 * - Phase 1: Topology charges (quick initial charges from augmented linear system)
 * - Phase 2: Final charges (iterative refinement with environmental corrections)
 *
 * Usage:
 *   ConfigManager config("eeq_solver", json{});
 *   EEQSolver solver(config);
 *   Vector charges = solver.calculateCharges(atoms, geometry_bohr, total_charge);
 *
 * Claude Generated - December 2025
 */
class EEQSolver {
public:
    /// Read-only view of a (row-major) Matrix block, e.g. A.topLeftCorner(n, n), without copying.
    using MatrixCRef = Eigen::Ref<const Matrix, 0, Eigen::OuterStride<>>;

    /**
     * @brief Topology information for EEQ Phase 1
     *
     * Used to compute topological distances via Floyd-Warshall algorithm
     * instead of geometric (line-of-sight) distances.
     *
     * Topological distances represent shortest paths through the bond graph,
     * where each bond has length = sum of covalent radii. This matches the
     * XTB implementation in gfnff_ini.f90:431-461.
     *
     * Claude Generated December 2025
     */
    struct TopologyInput {
        std::vector<std::vector<int>> neighbor_lists;  // neighbor_lists[i] = atoms bonded to i
        std::vector<double> covalent_radii;            // Covalent radii in ANGSTROM (NOT Bohr!)
        int nfrag = 1;                                 // Number of molecular fragments
        std::vector<int> fraglist;                     // fraglist[i] = fragment ID for atom i (1-indexed)
        std::vector<double> qfrag;                     // qfrag[f] = target charge for fragment f
        // Fortran itag (gfnff_ini2.f90): +1 carbene C / NO2 N, -1 eta-coordinated, 0 otherwise.
        // Supplied so the dxi corrections can test the REAL tag instead of re-deriving it from
        // geometry: the stored tag has already been through the aryne rule and the qa < -0.4
        // override, and re-deriving it silently skips both. Empty = fall back to the heuristic.
        std::vector<int> itag;
        // Fortran piadr as the EEQ section sees it: the PRE-Hückel pi-candidate list
        // (gfnff_ini.f90:312-336), i.e. GFNFF::detectPiSystems()'s output, nonzero for a
        // candidate. Supplied so the dgam / amide rules use the SAME array as the rest of
        // the force field instead of EEQSolver::detectPiSystem()'s own older inference,
        // which has neither the NR3-X / SO3 vetoes nor B/Cl/S in its element lists.
        // Empty = fall back to that inference.
        std::vector<char> is_pi;
    };

    /**
     * @brief One bond-graph pair of the split-charge (SQE) model
     *
     * rev-gfnff stage 2 (Claude Generated, Sep 2026, docs/REV_GFNFF_STAGE2.md).
     * A pair carries a split charge p_ij (p_ji = -p_ij); the atomic charge is
     * q_i = q0_i + sum_j p_ij. Its hardness is kappa_ij(b) = kappa0_ij / b_ij, i.e.
     * the harder the weaker the bond: a pair with b -> 0 cannot move any charge and
     * the two sides fall back to their reference charges q0.
     *
     * `b` is the bond order of the E_over switch (RevSettings::R2 / bo2_width) at the
     * CURRENT geometry, `kappa0` the element mixing 1/2 (kappa_Z(i) + kappa_Z(j)) in Eh.
     * The mixing is done by the caller (GFNFF) because the very same list also feeds the
     * workspace hardness kernel — see the note on calculateSplitCharges().
     */
    struct SqePair {
        int i = -1;         ///< first atom of the pair
        int j = -1;         ///< second atom (p_ij flows i -> j: q_i += p, q_j -= p)
        double b = 0.0;     ///< bond order of the pair at the current geometry
        double kappa0 = 0.0;///< 1/2 (kappa_Z(i) + kappa_Z(j)) in Eh
        /// rev-gfnff P3 (Claude Generated, Sep 23, 2026): a FLAT extra hardness in Eh, added to
        /// kappa(b) after the form is applied, so it has no b-derivative. It is x_ij kappa_x,
        /// with x_ij the per-pair "excess electron" perception (GFNFF::revExcessElectrons) and
        /// kappa_x a PARAM; 0 for every pair of a neutral fragment, so the term is inert there.
        double kappa_x = 0.0;
        /// rev-gfnff P3 alternative "frac" (Claude Generated, Sep 23, 2026,
        /// _log/P2P3_ALTERNATIVES_STATUS.md): fractional-charge correction factor c in [0, 1).
        /// Adds E_x = 1/2 lambda q_i q_j with lambda = c (A_ii + A_jj - 2 A_ij) to the functional,
        /// i.e. removes the fraction c of the pair's EEQ curvature WITHOUT localising: the
        /// minimum of a symmetric pair stays at q_i = q_j and does not depend on q0. 0 = inert.
        double frac_c = 0.0;
        /// rev-gfnff P3 alternative "harris" (Claude Generated, Sep 24, 2026,
        /// _log/P2P3_HARRIS_STATUS.md): the pair's topological excess-electron count x_ij. It is
        /// CARRIED only (to the workspace, which adds E = x_ij g(r)); the SQE solve ignores it by
        /// design, so the charges of a harris pair are those of kappa_x = 0.
        double harris_x = 0.0;
        /// rev_excess_bond_extend (Claude Generated, Sep 27, 2026): b is evaluated at r / b_scale,
        /// so an extended 2c-3e pair stays live (b > bmin) out to the end of its ensemble window.
        /// 1 = every ordinary pair (bit-identical). Only the solve's activity gate and kappa(b)
        /// read b; at kappa_Z = 0 (the harris setting) that leaves the gate alone.
        double b_scale = 1.0;
    };

    /**
     * @brief Functional form of the split-charge bond hardness kappa(b)
     *
     * rev-gfnff stage 2 "B2" (Claude Generated, Sep 2026, docs/REV_GFNFF_STAGE2.md).
     * The original form kappa0/b is flat in the chemically interesting window: it separates a
     * real single bond (b ~ 0.97) from a stretched/partial one (b ~ 0.6) by only a factor 1.6,
     * so any kappa_Z large enough to damp a half-broken pair also damps genuine intramolecular
     * delocalisation (carboxylate resonance, nitro anions). The two alternatives below are
     * steeper; `Inverse` stays the default so every existing result is bit-identical.
     *
     * b is the erf switch RevGFNFF::bondOrder(r, R2, bo2_width) and lives strictly in (0, 1)
     * (1 inside the switching radius, 0 outside), so `Vanishing` never goes negative in
     * practice; it is clamped at b >= 1 anyway.
     */
    enum class SqeKappaForm {
        Inverse = 0,   ///< kappa0 / b            (stage-2 original)
        Power = 1,     ///< kappa0 / b^n          (n = exponent, steeper for n > 1)
        Vanishing = 2  ///< kappa0 (1 - b) / b    (exactly 0 at b = 1, diverges as b -> 0)
    };

    /**
     * @brief kappa(b) and, optionally, dkappa/db for the selected form
     *
     * Shared by the SQE solve (EEQSolver::solveSplitChargeSystem, which needs only the value)
     * and the workspace hardness kernel (FFWorkspace::calcSqeHardness, which needs both) so
     * that the p the solver produces is stationary for exactly the kappa the kernel
     * differentiates — the envelope-theorem gradient depends on that.
     *
     * @param kappa0   1/2 (kappa_Z(i) + kappa_Z(j)) in Eh
     * @param b        bond order in (0, 1]; the callers clamp it at bmin first
     * @param form     SqeKappaForm as an int
     * @param exponent n of the Power form (ignored otherwise)
     * @param dkdb     optional out: dkappa/db
     */
    static double sqeKappa(double kappa0, double b, int form, double exponent, double* dkdb = nullptr)
    {
        if (!(b > 0.0)) {
            if (dkdb)
                *dkdb = 0.0;
            return 0.0;
        }
        switch (form) {
        case static_cast<int>(SqeKappaForm::Power): {
            const double n = (exponent > 0.0) ? exponent : 1.0;
            const double k = kappa0 * std::pow(b, -n);
            if (dkdb)
                *dkdb = -n * k / b;
            return k;
        }
        case static_cast<int>(SqeKappaForm::Vanishing): {
            if (b >= 1.0) {
                if (dkdb)
                    *dkdb = 0.0;
                return 0.0;
            }
            if (dkdb)
                *dkdb = -kappa0 / (b * b);
            return kappa0 * (1.0 - b) / b;
        }
        default: {
            if (dkdb)
                *dkdb = -kappa0 / (b * b);
            return kappa0 / b;
        }
        }
    }

    /**
     * @brief Construct EEQ solver from configuration
     * @param config ConfigManager with eeq_solver parameters
     */
    explicit EEQSolver(const ConfigManager& config);

    /**
     * @brief Default destructor
     */
    ~EEQSolver() = default;

    /// Claude Generated (Sep 2026, rev-gfnff): EEQ element tables (chi, gam, alpha, cnf) to evaluate with
    void setTables(std::shared_ptr<const GFNFFTables> tables) { m_tables = std::move(tables); }

    // ===== Convergence Statistics =====

    /**
     * @brief Print summary of PCG convergence statistics since last reset.
     *
     * Prints one line: "EEQ PCG: X/Y converged (worst |r|=Z.ZeZZ)" if any
     * calls did not converge, or nothing if all converged.
     * Resets statistics after printing.
     */
    void printConvergenceSummary();

    /**
     * @brief Reset convergence statistics counters.
     */
    void resetConvergenceStats();

    // ===== Main API =====

    /**
     * @brief Calculate atomic partial charges using two-phase EEQ algorithm
     *
     * @param atoms Atomic numbers (Z) for each atom
     * @param geometry_bohr Cartesian coordinates in Bohr (natoms x 3)
     * @param total_charge Total molecular charge (default 0)
     * @param cn_hint Optional pre-calculated coordination numbers (nullptr to calculate internally)
     * @param hyb_hint Optional pre-calculated hybridization states (nullptr to use defaults)
     * @param topology Optional topology information for Floyd-Warshall topological distances
     *                 If provided, uses topological distances (more accurate, matches XTB)
     *                 If omitted, falls back to geometric distances (deprecated)
     * @return Vector of atomic partial charges in elementary charge units (e)
     *
     * Automatically uses two-phase algorithm for better accuracy:
     * - Phase 1: Solve augmented EEQ system for topology charges
     * - Phase 2: Iterative refinement with dxi, dgam, dalpha corrections
     *
     * @note CRITICAL FIX (Dec 28, 2025): Added topology parameter to enable Floyd-Warshall
     *       topological distances in Phase 1, matching XTB reference implementation.
     *       Without topology, geometric distances produce charges 4-5× too large!
     */
    Vector calculateCharges(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge = 0,
        const Vector* cn_hint = nullptr,
        const std::vector<int>* hyb_hint = nullptr,
        const std::optional<TopologyInput>& topology = std::nullopt
    );

    // ===== Advanced API (two-phase workflow) =====

    /**
     * @brief Phase 1: Calculate initial topology charges
     *
     * Solves augmented EEQ linear system:
     * - A_{ii} = gam_i + sqrt(2/π)/sqrt(alpha_i)
     * - A_{ij} = erf(γ_ij * r_ij) / r_ij
     * - Constraint row/column for charge conservation
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param total_charge Total molecular charge
     * @param cn Coordination numbers (for chi corrections)
     * @param topology Optional topology information (neighbor lists, covalent radii)
     *                 If provided, uses Floyd-Warshall topological distances
     *                 If omitted, falls back to geometric distances (deprecated)
     * @return Vector of topology charges (qa)
     *
     * @note Topological distances computed via Floyd-Warshall algorithm match XTB reference
     *       and produce charges ~4-5× smaller than geometric distances.
     *       Reference: XTB gfnff_ini.f90:431-461
     */
    Vector calculateTopologyCharges(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt,
        bool use_corrections = false,  // CRITICAL FIX (Jan 4, 2026): default false to match gfnff_final.cpp
        CxxThreadPool* pool = nullptr,  // Claude Generated (WP2, May 2026): pool forwarded to dispatchSolve for Stage-4 batched parallelisation
        int num_threads = 1
    );

    /**
     * @brief Phase-1 topology charges for several fragment-charge assignments (A1, Jul 2026)
     *
     * The augmented Phase-1 matrix A depends on dxi, chi/gam/alpha, the topological
     * distances and `fraglist` — but NOT on `qfrag`, which enters only the constraint
     * RHS `x(natoms+f)`. The GFN-FF ipis block (gfnff_method.cpp) re-solves Phase 1
     * once per pi-system with a different qfrag each time, so it was rebuilding a
     * bit-identical matrix (Dijkstra + N x N erf fill) for every solve.
     *
     * This builds the system once and then solves it for each supplied qfrag,
     * patching only the constraint rows of the RHS. Each solve calls the same
     * dispatchSolve() with the same A and the same x as the per-call path, so the
     * returned charges are bit-identical to calling calculateTopologyCharges() in a
     * loop.
     *
     * @param qfrag_variants One qfrag vector per desired solve (size nfrag each).
     * @return One charge vector per variant, in order.
     */
    std::vector<Vector> calculateTopologyChargesMultiRHS(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& cn,
        const std::optional<TopologyInput>& topology,
        const std::vector<std::vector<double>>& qfrag_variants,
        bool use_corrections = false,
        CxxThreadPool* pool = nullptr,
        int num_threads = 1
    );

    /**
     * @brief Phase 2: Calculate final EEQ charges with environmental corrections
     *
     * Single linear solve (matches XTB gfnff_ini.f90:699-706) with corrected parameters:
     * - chi' = chi + dxi(environment)
     * - gam' = gam + dgam(charge-dependent, uses topology_charges)
     * - alpha' = alpha_base² (BASE VALUE, NOT charge-corrected!)
     *
     * CRITICAL (Jan 7, 2026): Alpha uses BASE values in Phase 2, unlike Phase 1c which
     * applies alpha' = (alpha_base + ff*qa)². This is the key difference between topology
     * and energy charge calculations. The dxi/dgam corrections are applied, but alpha
     * remains constant to maintain numerical stability.
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param total_charge Total molecular charge
     * @param topology_charges Phase-1 charges (qa) used for dgam calculation (NOT for alpha!)
     * @param cn Coordination numbers
     * @param hybridization Hybridization states (1=sp, 2=sp2, 3=sp3)
     * @param topology Optional topology information for integer neighbor counts in CNF calculation
     * @param alpeeq Optional charge-dependent alpha values (squared) from Phase 1
     *               If provided, these pre-computed alpeeq values are used instead of base alpha
     *               Formula: alpeeq(i) = (alpha_base + ff*qa(i))²
     *               Reference: Fortran gfnff_ini.f90:718-725
     * @return Vector of final EEQ charges
     */
    Vector calculateFinalCharges(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& topology_charges,
        const Vector& cn,
        const std::vector<int>& hybridization,
        const std::optional<TopologyInput>& topology = std::nullopt,
        bool use_corrections = false,  // CRITICAL FIX (Jan 4, 2026): default false to match gfnff_final.cpp
        const std::optional<Vector>& alpeeq = std::nullopt,  // Claude Generated (January 2026): Charge-dependent alpha
        CxxThreadPool* pool = nullptr,  // Claude Generated (Mar 2026): Pool-based parallelisation
        int num_threads = 1
    );

    /**
     * @brief Split-charge (SQE) charges on a bond graph — rev-gfnff stage 2
     *
     * Claude Generated (Sep 2026), docs/REV_GFNFF_STAGE2.md.
     *
     * Replaces the hard per-fragment charge constraint of EEQ by a per-bond hardness.
     * With q = q0 + B p (B the pair incidence matrix, B_{i,k} = +1, B_{j,k} = -1) the
     * energy is
     *
     *     E(p) = 1/2 q^T A q - chi^T q + 1/2 sum_k kappa_k p_k^2,   kappa_k = kappa0_k / b_k
     *
     * with A the Phase-2 corrected EEQ matrix and chi its right-hand side. dE/dp = 0 gives
     * the symmetric positive definite system of the design:
     *
     *     (B^T A B + K) p = -B^T (A q0 - chi),     K = diag(kappa_k)
     *
     * sum_i q_i = sum_i q0_i holds identically, so no fragment constraint and no fragment
     * detection is needed — a connected bond graph IS a fragment. Limits: kappa0 -> 0 on a
     * connected graph reproduces the constrained EEQ minimum exactly (the fidelity guard of
     * the design); b -> 0 makes a pair infinitely hard and separating fragments keep q0.
     *
     * A, chi and every Phase-2 correction (dxi, dgam, alpeeq, amide-H, reaction field) come
     * from calculateFinalCharges() itself — this function installs an SQE context and lets
     * that function build the matrix, so the kappa = 0 limit is EQUAL to EEQ by construction
     * rather than by a second, parallel implementation of the same matrix.
     *
     * Cache handling (Known Issue #21c class): the Cholesky and A-off-diagonal caches are
     * keyed on geometry + CN only, which two topology corners at the SAME geometry share.
     * Both are invalidated before and after the solve.
     *
     * @param atoms            atomic numbers
     * @param geometry_bohr    coordinates (Bohr)
     * @param total_charge     total molecular charge (only used by the fallback paths)
     * @param q0               reference charges, sum q0 = total_charge (see the design's q0 rules)
     * @param topology_charges Phase-1 charges (qa) — same meaning as in calculateFinalCharges
     * @param cn               coordination numbers
     * @param hybridization    hybridization states
     * @param topology         topology input (neighbour lists, fragments, itag, pi)
     * @param pairs            bond-graph pairs with b and kappa0 (see SqePair)
     * @param bmin             pairs with b < bmin are dropped (kappa would exceed 1/bmin kappa0)
     * @param p_out            optional: the split charges of the ACCEPTED pairs, in the order
     *                         of `pairs`, 0 for a dropped pair
     * @param use_corrections  as in calculateFinalCharges (GFN-FF passes true)
     * @param alpeeq           charge-dependent alpha from Phase 1
     * @param kappa_form       SqeKappaForm as an int (see sqeKappa); 0 = the original kappa0/b
     * @param kappa_exponent   n of the Power form
     * @return atomic charges q = q0 + B p
     */
    Vector calculateSplitCharges(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& q0,
        const Vector& topology_charges,
        const Vector& cn,
        const std::vector<int>& hybridization,
        const std::optional<TopologyInput>& topology,
        const std::vector<SqePair>& pairs,
        double bmin,
        Vector* p_out = nullptr,
        bool use_corrections = true,
        const std::optional<Vector>& alpeeq = std::nullopt,
        CxxThreadPool* pool = nullptr,
        int num_threads = 1,
        int kappa_form = 0,
        double kappa_exponent = 3.0,
        double* e_model_out = nullptr
    );

    /// rev-gfnff stage 2, soft mu q0 rule (Claude Generated, Sep 24, 2026; _log/MU_CUSP_STATUS.md):
    /// the geometry-dependent ingredients of the Phase-2 matrix a probe was built with, so the
    /// caller can differentiate mu_i = x_i(CN) - sum_j A_ij(r) q_j analytically:
    /// A_ij = erf(r / sqrt(alpha_i + alpha_j)) / r for i != j (0 beyond cutoff_sq when > 0),
    /// A_ii and every other part of x are topology constants, x_i contains cnf_i sqrt(CN_i).
    struct ProbeGeometryTerms {
        Vector alpha;          ///< alpha_corrected (squared), per atom
        Vector cnf;            ///< CN prefactor of x_i
        double cutoff_sq = 0.0;///< EEQ distance cutoff squared, 0 = none
        bool reaction_field = false; ///< a Born matrix (geometry-dependent) was added to A
    };

    /**
     * @brief Per-atom EEQ chemical potential mu_i = chi_i - (A q)_i — rev-gfnff stage 2
     *
     * Claude Generated (Sep 2026). Needed by the corner q0 rule of the design: when the
     * rounded fragment charges do not add up to the total, the residual goes to the fragment
     * with the LOWEST mean mu (the most electronegative side keeps the electron). Uses the
     * same Phase-2 matrix as the charge solve; no charges are solved, so the result is exact
     * for the given q and costs one matrix build.
     */
    Vector calculateChemicalPotential(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& q,
        const Vector& topology_charges,
        const Vector& cn,
        const std::vector<int>& hybridization,
        const std::optional<TopologyInput>& topology,
        bool use_corrections = true,
        const std::optional<Vector>& alpeeq = std::nullopt,
        ProbeGeometryTerms* terms_out = nullptr
    );

    /**
     * @brief Phase-1 (topology) charges under the split-charge model — rev-gfnff P2
     *
     * Claude Generated (Sep 23, 2026), test_cases/revgfnff/_log/P2P3_STATUS.md.
     *
     * The same SQE system as calculateSplitCharges(), but on the PHASE-1 matrix (topological
     * distances, integer neighbour counts, no dgam/alpeeq) that calculateTopologyCharges()
     * builds, instead of the Phase-2 one. It exists because the Coulomb self-energy's
     * hardness gam + dgam(qa) + sqrt(2/pi)/sqrt(alpeeq(qa)) is evaluated at the Phase-1 charges
     * qa: if Phase 2 localises a charge (kappa > 0) while Phase 1 still delocalises it, a
     * localised -1 sits on an atom whose hardness was built for -0.5 (worth -45.7 kcal/mol for
     * Cl2-, CL2_COMPRESSED_STATUS.md 3). Solving Phase 1 with the same model makes qa localise
     * with q. On a connected bond graph at kappa = 0 the result is the constrained Phase-1
     * minimum (same argument as for Phase 2); the pairs' b should be the TOPOLOGICAL bond order
     * (the caller passes 1), so qa stays a function of the topology alone.
     *
     * @param q0 reference charges (sum = total charge); pairs as in calculateSplitCharges
     */
    Vector calculateTopologySplitCharges(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& cn,
        const std::optional<TopologyInput>& topology,
        const Vector& q0,
        const std::vector<SqePair>& pairs,
        double bmin,
        int kappa_form = 0,
        double kappa_exponent = 3.0,
        CxxThreadPool* pool = nullptr,
        int num_threads = 1
    );

    /// rev-gfnff P2 (Claude Generated, Sep 23, 2026): mu_i = chi_i - (A q)_i on the PHASE-1
    /// matrix, the probe the Phase-1 q0 placement rule needs (see calculateChemicalPotential).
    Vector calculateTopologyChemicalPotential(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        int total_charge,
        const Vector& cn,
        const std::optional<TopologyInput>& topology,
        const Vector& q
    );

    /**
     * @brief Calculate dgam corrections with full pi-system and amide detection
     *
     * Claude Generated (March 2026): Public interface for computing dgam with
     * complete N-specific corrections (ff=-0.14 for pi-N, ff=-0.16 for amide N).
     * Ensures Coulomb energy parameters are consistent with EEQ solver parameters.
     * Reference: Fortran gfnff_ini.f90:697-724 computes dgam ONCE for both.
     *
     * @param atoms Atomic numbers
     * @param topology_charges Phase-1 charges (qa)
     * @param hybridization Hybridization states
     * @param cn Coordination numbers
     * @param topology Topology information (neighbor lists, etc.)
     * @return Vector of dgam corrections
     */
    Vector calculateDgamFull(
        const std::vector<int>& atoms,
        const Vector& topology_charges,
        const std::vector<int>& hybridization,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt
    );

    /**
     * @brief Calculate dxi corrections with full environment detection
     *
     * Claude Generated (March 2026): Public interface for computing dxi with
     * complete Fortran-matching corrections (carbene C, free CO, nitro O,
     * polyvalent halogens, pi-system neighbor EN averaging, etc.).
     * Ensures Coulomb energy dxi is consistent with EEQ solver dxi.
     * Reference: Fortran gfnff_ini.f90:358-403
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param cn Coordination numbers
     * @param topology Topology information (neighbor lists, etc.)
     * @return Vector of dxi corrections
     */
    Vector calculateDxiFull(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt
    );

    /**
     * @brief Detect amide hydrogens (public wrapper)
     *
     * Claude Generated (March 2026): Public access to amide hydrogen detection
     * for use in Coulomb chi_base correction.
     * Reference: Fortran gfnff_ini.f90:717 - amideH correction to chieeq
     *
     * @param atoms Atomic numbers
     * @param hybridization Hybridization states
     * @param cn Coordination numbers
     * @param topology Topology information
     * @return Vector of amide hydrogen flags
     */
    std::vector<bool> detectAmideHydrogensFull(
        const std::vector<int>& atoms,
        const std::vector<int>& hybridization,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt
    ) const;

    /**
     * @brief Parse solve method string to enum (public so GPU dispatch can reuse).
     * Claude Generated - March 2026; moved to public for WP7-B (May 2026).
     *
     * Canonical names: auto, cholesky, ldlt, lu, pcg, ppcg, batched. Aliases: schur_cholesky
     * (= cholesky), projected_pcg (= ppcg). Oct 2026: an unknown name throws
     * std::invalid_argument listing the valid names (it used to fall back to auto silently).
     */
    static EEQSolveMethod parseSolveMethod(const std::string& method_str);

    /// Canonical CLI name of a method ("cholesky", "ppcg", ...).
    static const char* methodName(EEQSolveMethod m);

    /// Print an "EEQ solver: ..." line at verbosity 1, once per distinct line process-wide
    /// (several calculator instances, e.g. batch workers, must not repeat it). Thread-safe.
    static void reportSolverLine(const std::string& line);

    /// Comma separated list of the canonical names (for messages).
    static std::string validMethodNames();

    /// True when the GPU back-end (`cuda`, `rocm`, `vulkan`) has a device implementation of the method
    /// (auto resolves to a supported one). Oct 2026: lu (dense augmented LU, cuSOLVER getrf) and ldlt
    /// (cusolverDnDsytrf + Xsytrs on A_nn, Schur) run on CUDA only - requesting an unsupported one with
    /// -gpu is an error, not a silent substitute. ROCm: only auto and cholesky (no device ppcg/pcg/batched).
    /// Vulkan: GFN-FF runs on the CPU, so every name is accepted.
    static bool gpuSupports(EEQSolveMethod m, const std::string& backend = "cuda");

    /// Comma separated names a back-end can run (for the error message). Claude Generated (Oct 2026).
    static std::string gpuMethodNames(const std::string& backend);

    /**
     * @brief Energy error of the batched solve, estimated to second order. Claude Generated (Oct 2026).
     *
     * The batched solver minimises the EEQ functional E(q) = 1/2 q^T A q - x^T q with the
     * inter-fragment blocks of A set to zero. Its charges q_b leave the residual r = A q_b - x of
     * the full system; with the per-fragment charge constraints the exact energy excess is
     * E(q_b) - E(q*) = 1/2 r^T (P A P)^+ r. Replacing A by its fragment-diagonal part gives
     *   dE ~ 1/2 sum_f r_f^T d_f,   [A_ff 1; 1^T 0] [d_f; mu] = [r_f; 0],
     * i.e. one block-Jacobi step with the same blocks the batched solve factorised. Exact when
     * the coupling is weak; it only uses the residual (one O(N^2) matrix-vector product) and
     * the fragment blocks.
     *
     * @param residual        r = A q_b - x over all atoms (A_nn and the atom right-hand side)
     * @param fragment_atoms  atom indices of each fragment
     * @param A_elem          element (i, j) of A_nn for atoms of the same fragment
     * @return estimated E(q_b) - E(q*) in Eh (>= 0)
     */
    static double estimateBatchedError(const Vector& residual,
                                       const std::vector<std::vector<int>>& fragment_atoms,
                                       const std::function<double(int, int)>& A_elem);

    /// Last batched-error estimate of this solver (Eh), -1 when none was made. Claude Generated (Oct 2026).
    double lastBatchedErrorEstimate() const { return m_last_batched_error; }

    /**
     * @brief Resolve the requested method to the one that runs. Claude Generated (Oct 2026).
     *
     * ONE rule for CPU and GPU. Every explicit method is returned unchanged (the user's choice
     * is never overridden by a size threshold). Auto becomes ProjectedPCG when
     * natoms >= min_atoms and min_nfrag > 0 and nfrag >= min_nfrag (eeq_ppcg_min_atoms /
     * eeq_ppcg_min_nfrag, default 500 / 1), otherwise SchurCholesky. Auto never picks an
     * inexact method (batched).
     */
    static EEQSolveMethod resolveMethod(EEQSolveMethod requested, int natoms, int nfrag,
                                        int min_atoms, int min_nfrag);

    /// WP-S3 (May 2026): post-init override for `eeq_distance_cutoff` (Bohr).
    /// Set by GFNFF after Phase-1 when the auto-detection heuristic triggers
    /// (nfrag==1 and max|topology_charges| < 0.5 e). Pass a negative value
    /// to clear the override and fall back to the ConfigManager default.
    void setEEQDistanceCutoff(double cutoff) { m_eeq_distance_cutoff_override = cutoff; }

    /// WP-EEQ-Cache (May 2026): invalidate cached Cholesky factor.
    /// Call after setMolecule() or topology rebuild to force refactorization on next step.
    ///
    /// Also clears the Phase-2 pending buffers (Jul 2026). solveWithSchurCholesky
    /// treats "pending buffers non-empty" as "I am Phase 2" (:2113-2119, :2166-2169);
    /// resetting the factor while leaving them populated let the next Phase 1 persist
    /// its topological factor into the freshly-emptied cache, which Phase 2 then
    /// consumed. Dropping the factor and its key together keeps the two consistent.
    void invalidateCholeskyCache()
    {
        m_chol_cache.reset();
        m_pending_geometry.resize(0, 0);
        m_pending_cn.resize(0);
    }

    /// WP-EEQ-Matrix-Cache (May 2026): invalidate cached A_nn off-diagonal.
    /// Call after topology rebuild to force matrix re-build on next Phase 2.
    void invalidateMatrixCache() { m_A_cache_valid = false; }

    /// WP-FF-DistMatrix-Sharing (May 2026): consume externally-computed packed
    /// lower-triangular distance array (srab[i*(i+1)/2 + j] for i > j, Bohr).
    /// When set, calculateFinalCharges skips its own O(N^2) distance loop and
    /// fills m_phase2_distances from this view. Lifetime managed by caller (GFNFF).
    /// too_close (optional, Oct 2026): flag the caller computed while writing srab (any off-diagonal
    /// r_ij < 1e-10); when given, calculateFinalCharges skips its own atoms-too-close scan over srab.
    void setExternalDistances(const Eigen::VectorXd* srab, const bool* too_close = nullptr)
    {
        m_external_srab = srab;
        m_external_srab_too_close = too_close;
    }

    /// WP5 (June 2026): self-consistent implicit-solvation reaction field. When set,
    /// calculateFinalCharges adds this symmetric nat×nat Born matrix B into the
    /// top-left block of the augmented EEQ matrix before the linear solve, so the
    /// charges feel the solvent (matches the gfnff reference A_eeq += gbsa%bornMat,
    /// gfnff_engrad.F90:1346-1350). nullptr = gas phase. Lifetime managed by caller
    /// (GFNFF holds the ALPBSolvation that owns the matrix). Claude Generated.
    void setReactionField(const Eigen::MatrixXd* born_matrix) { m_reaction_field = born_matrix; }

    /// WP-S3 (May 2026): effective Coulomb-matrix cutoff used by the
    /// sparsification (override wins, otherwise the ConfigManager value).
    double getEEQDistanceCutoffEffective() const {
        return (m_eeq_distance_cutoff_override >= 0.0)
                   ? m_eeq_distance_cutoff_override
                   : m_config.get<double>("eeq_distance_cutoff", 0.0);
    }

private:
    // ===== rev-gfnff stage 2: split-charge (SQE) context (Claude Generated, Sep 2026) =====
    /**
     * @brief Request installed by calculateSplitCharges() / calculateChemicalPotential()
     *
     * calculateFinalCharges() checks for it right after it has built the Phase-2 matrix A
     * and its right-hand side chi, and then either solves the SQE system instead of the
     * constrained EEQ system, or (probe mode, `pairs == nullptr`) only reports
     * mu = chi - A q0 and returns q0 unchanged.
     */
    struct SqeContext {
        const std::vector<SqePair>* pairs = nullptr; ///< nullptr = probe mode (mu only)
        const Vector* q0 = nullptr;                  ///< reference charges
        double bmin = 1e-3;                          ///< pairs below this bond order are dropped
        int kappa_form = 0;                          ///< SqeKappaForm (see sqeKappa)
        double kappa_exponent = 3.0;                 ///< n of the Power form
        Vector p;                                    ///< out: split charge per input pair
        Vector mu;                                   ///< out: chi_i - (A q0)_i per atom
        bool solved = false;                         ///< out: the SQE system was actually solved
        double e_model = 0.0;                        ///< out (solve mode): 1/2 qAq - chi q + 1/2 sum kappa p^2 at the solution
        ProbeGeometryTerms* terms = nullptr;         ///< out (optional): see ProbeGeometryTerms
    };
    SqeContext* m_sqe_ctx = nullptr;

    /// rev-gfnff stage 2: solve (B^T A B + K) p = -B^T (A q0 - chi) and return q = q0 + B p
    Vector solveSplitChargeSystem(const MatrixCRef& A_nn, const Vector& chi, int natoms, SqeContext& ctx) const;

    /**
     * @brief Element-specific EEQ parameters
     *
     * From Spicher & Grimme Angew. Chem. Int. Ed. 2020, 59, 15665 (angewChem2020 set)
     */
    struct EEQParameters {
        double chi;    ///< Electronegativity (Hartree)
        double gam;    ///< Chemical hardness (Hartree)
        double alp;    ///< Damping parameter (Bohr^-1, SQUARED!)
        double cnf;    ///< CN correction factor (dimensionless)
    };

    /**
     * @brief Get EEQ parameters for element Z
     *
     * @param Z Atomic number (1-86)
     * @param cn Coordination number (for chi correction)
     * @return EEQParameters structure
     *
     * CRITICAL: alpha value is SQUARED (alpha_eeq[Z-1]²) before storage!
     */
    EEQParameters getParameters(int Z, double cn = 0.0) const;

    /**
     * @brief Generate uniform fallback charges when EEQ solver fails
     * Claude Generated (March 2026): Graceful degradation instead of hard crash
     *
     * @param natoms Number of atoms
     * @param total_charge Total molecular charge
     * @param context Description of failure context (for warning message)
     * @return Vector with q_i = total_charge / natoms
     */
    Vector generateFallbackCharges(int natoms, int total_charge, const std::string& context) const;

    // ===== Correction Terms =====

    /**
     * @brief Calculate electronegativity corrections (dxi)
     *
     * Environment-dependent chi corrections based on coordination number
     * and neighbor electronegativity.
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param cn Coordination numbers
     * @return Vector of dxi corrections (Hartree)
     */
    Vector calculateDxi(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt
    );

    /**
     * @brief Calculate hardness corrections (dgam)
     *
     * Charge-dependent gamma corrections with element-specific factors.
     * Formula: dgam(i) = qa(i) * ff
     * where ff depends on element and hybridization.
     *
     * @param atoms Atomic numbers
     * @param charges Current charges (from Phase 1)
     * @param hybridization Hybridization states
     * @return Vector of dgam corrections (Hartree)
     */
    Vector calculateDgam(
        const std::vector<int>& atoms,
        const Vector& charges,
        const std::vector<int>& hybridization,
        const std::vector<bool>& is_pi_atom = {},
        const std::vector<bool>& is_amide = {}
    );

    // NOTE: calculateDalpha() removed - alpha now calculated inline with charge-dependent formula

    // ===== NEW Single-Solve Helper Functions (Jan 4, 2026) =====

    /**
     * @brief Build EEQ Coulomb matrix with ALL charge-dependent corrections
     *
     * Constructs the augmented EEQ matrix with:
     * - Diagonal: gam_corrected + sqrt(2/π)/sqrt(alpha_corrected)
     * - Off-diagonal: Coulomb terms with corrected alpha
     * - Constraint row/column for charge conservation
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param cn Coordination numbers
     * @param current_charges Current charge estimate (used for charge-dependent dgam/alpha)
     * @param dxi Electronegativity corrections
     * @param dgam Hardness corrections (gam - qa*ff)
     * @param hybridization Hybridization states
     * @param topology Optional topology for topological distances
     * @param distance_mode Distance calculation mode (Topological for Phase 1, Geometric for Phase 2)
     *                      CRITICAL (Jan 17, 2026): Fortran uses topological for Phase 1 (goedeckera),
     *                      geometric for Phase 2 (goed_gfnff). Default=Topological for backward compat.
     * @return Augmented EEQ matrix (natoms+1)×(natoms+1)
     */
    Matrix buildCorrectedEEQMatrix(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        const Vector& cn,
        const Vector& current_charges,
        const Vector& dxi,
        const Vector& dgam,
        const std::vector<int>& hybridization,
        const std::optional<TopologyInput>& topology,
        EEQDistanceMode distance_mode = EEQDistanceMode::Topological
    );

    /**
     * @brief Solve augmented EEQ linear system with corrected parameters
     *
     * Sets up RHS: x(i) = -chi + dxi [+ CNF*sqrt(nb) if use_cnf_term=true]
     * Solves the augmented system: A*[q; lambda] = [x; total_charge]
     *
     * CRITICAL (Jan 4, 2026): CNF term ONLY in Phase 1 (topology charges)!
     * Phase 2 (final charges with dgam) does NOT use CNF term!
     * Reference: XTB gfnff_ini.f90 lines 563-570 vs 696-707
     *
     * @param A Augmented EEQ matrix from buildCorrectedEEQMatrix()
     * @param atoms Atomic numbers
     * @param cn Coordination numbers
     * @param dxi Electronegativity corrections
     * @param total_charge Total molecular charge
     * @param topology Optional topology for integer neighbor counts in CNF
     * @param use_cnf_term If true, adds CNF*sqrt(nb) to RHS (Phase 1 only!)
     * @return Vector of atomic charges (natoms elements)
     */
    Vector solveEEQ(
        const Matrix& A,
        const std::vector<int>& atoms,
        const Vector& cn,
        const Vector& dxi,
        int total_charge,
        const std::optional<TopologyInput>& topology,
        bool use_cnf_term = true,  // Default true for backward compatibility
        bool use_integer_nb = true // Phase 1 uses integer nb, Phase 2 uses fractional cn
    );

    // ===== Helper Functions =====

    /**
     * @brief Calculate coordination numbers from geometry
     *
     * Uses covalent radii with exponential distance weighting.
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @return Vector of coordination numbers
     */
    Vector calculateCoordinationNumbers(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr
    ) const;

    /**
     * @brief Detect hybridization states from geometry
     *
     * Simple geometric analysis: 1=sp, 2=sp2, 3=sp3
     *
     * @param atoms Atomic numbers
     * @param geometry_bohr Coordinates in Bohr
     * @param cn Coordination numbers
     * @return Vector of hybridization states
     */
    std::vector<int> detectHybridization(
        const std::vector<int>& atoms,
        const Matrix& geometry_bohr,
        const Vector& cn,
        const std::optional<TopologyInput>& topology = std::nullopt
    ) const;

    /**
     * @brief Detect atoms in pi-systems
     *
     * Simplified detection for EEQ corrections: (sp or sp2) AND (C,N,O,F,S)
     * plus picon (sp3 N,O,F bonded to sp/sp2 atom).
     *
     * @param atoms Atomic numbers
     * @param hybridization Hybridization states
     * @param topology Topology information
     * @return Vector of pi-system membership flags
     */
    std::vector<bool> detectPiSystem(
        const std::vector<int>& atoms,
        const std::vector<int>& hybridization,
        const std::optional<TopologyInput>& topology
    ) const;

    /**
     * @brief Detect amide nitrogens
     *
     * @param atoms Atomic numbers
     * @param hybridization Hybridization states
     * @param is_pi_atom Pi-system membership flags
     * @param topology Topology information
     * @param cn Coordination numbers
     * @param exact_pi_membership Use true is_pi_atom[] membership for the
     *        neighbour pi-checks instead of the Fortran piadr index-cutoff
     *        replication (see .cpp for why both variants must exist)
     * @return Vector of amide nitrogen flags
     */
    std::vector<bool> detectAmideNitrogens(
        const std::vector<int>& atoms,
        const std::vector<int>& hybridization,
        const std::vector<bool>& is_pi_atom,
        const std::optional<TopologyInput>& topology,
        const Vector& cn,
        bool exact_pi_membership = false
    ) const;

    /**
     * @brief Detect amide hydrogens
     *
     * @param atoms Atomic numbers
     * @param hybridization Hybridization states
     * @param is_amide Vector of amide nitrogen flags
     * @param topology Topology information
     * @return Vector of amide hydrogen flags
     *
     * Claude Generated January 2026 - Ported from Fortran gfnff_ini2.f90:1566
     */
    std::vector<bool> detectAmideHydrogens(
        const std::vector<int>& atoms,
        const std::vector<int>& hybridization,
        const std::vector<bool>& is_amide,
        const std::optional<TopologyInput>& topology
    ) const;

    /**
     * @brief Compute topological distances via multi-source Dijkstra (O(N·E·logN))
     *
     * Performance replacement for Floyd-Warshall (O(N³)). Uses per-atom Dijkstra
     * on the sparse bond graph with early termination at TDIST_THR cutoff.
     * OpenMP-parallelized over source atoms. Uses float32 arithmetic to match
     * Fortran real(sp) rounding behavior.
     *
     * Claude Generated - March 2026 (Performance optimization)
     *
     * @param atoms Atomic numbers
     * @param topology Topology information (neighbor lists, covalent radii)
     * @return Matrix of topological distances in Bohr (identical to Floyd-Warshall output)
     */
    Matrix computeTopologicalDistancesSparse(
        const std::vector<int>& atoms,
        const TopologyInput& topology
    ) const;

    // ===== Solve Methods =====

    /**
     * @brief Dispatch solve of augmented EEQ system using configured solver method
     * Claude Generated (March 2026): Unified solver dispatch for Phase 1 and Phase 2
     *
     * Routes to SchurCholesky, PCG, LU, or Auto based on m_solve_method.
     * Returns atomic charges (natoms elements), or fallback charges on failure.
     *
     * @param A Full augmented matrix (natoms+nfrag) × (natoms+nfrag)
     * @param x Full RHS vector (natoms+nfrag)
     * @param natoms Number of atoms
     * @param nfrag Number of fragments
     * @param total_charge Total molecular charge (for fallback)
     * @return Vector of atomic charges (natoms elements)
     */
    Vector dispatchSolve(
        const Matrix& A,
        const Vector& x,
        int natoms,
        int nfrag,
        int total_charge,
        CxxThreadPool* pool = nullptr,   // Claude Generated (WP2, May 2026): pool for Stage-4 batched parallelisation
        int num_threads = 1,              // Default 1 keeps existing callers (Phase 1, solveEEQ) serial
        const char* phase = ""            // label for the verbosity-1 "EEQ solver:" line
    );

    /**
     * @brief Solve augmented EEQ system via Schur complement + Cholesky
     *
     * Exploits the SPD structure of the NxN Coulomb sub-matrix A:
     * 1. Cholesky factorize A (O(N³/6) vs O(N³/3) for LU)
     * 2. Solve A·z₁ = b and A·z₂ = Cᵀ via back-substitution
     * 3. Form Schur complement S = C·z₂ (nfrag × nfrag)
     * 4. Solve constraint: λ = S⁻¹·(C·z₁ - d)
     * 5. Final charges: q = z₁ - z₂·λ
     *
     * Falls back to LU if Cholesky fails (matrix not SPD).
     *
     * Claude Generated - March 2026 (Performance optimization)
     *
     * @param A_nn NxN Coulomb+hardness sub-matrix (must be SPD)
     * @param rhs_atoms RHS vector for atoms (N elements)
     * @param C Constraint matrix (nfrag × N)
     * @param rhs_constraints RHS for constraints (nfrag elements)
     * @param natoms Number of atoms
     * @param nfrag Number of fragments
     * @return Charge vector (N elements), or empty vector on failure
     */
    /**
     * @brief Constraint-projected preconditioned CG for the fragment-constrained EEQ system.
     *
     * Solves  min 1/2 q^T A_nn q - b^T q  s.t.  C q = qfrag  (KKT: A_nn q + C^T lambda = b) with
     * a single CG run on the constraint tangent space: the residual and the Jacobi-preconditioned
     * direction are projected with P = I - C^T (C C^T)^{-1} C, which for the 0/1 fragment
     * membership matrix C is just "subtract the per-fragment mean" (O(N)). Cost per iteration is
     * one dense matvec, independent of nfrag — the Schur route needs nfrag+1 solves (O(N^2 nfrag)),
     * which is what made many-fragment boxes (solvent) expensive.
     *
     * Not bit-identical to the direct solve: charges are converged to |P r| <= tol (|b|+1),
     * i.e. an approximation controlled by eeq_ppcg_tol (default 1e-10, energy error ~1e-10 Eh).
     * Warm-started from the previous step's charges (re-projected onto the current qfrag).
     * Returns an empty vector if not converged within eeq_ppcg_max_iter (caller falls back).
     * Claude Generated (Sep 2026), machine-tested on a 3000-atom water box.
     */
    Vector solveWithProjectedPCG(
        const MatrixCRef& A_nn,
        const Vector& rhs_atoms,
        const MatrixCRef& C,
        const Vector& rhs_constraints,
        int natoms,
        int nfrag);

public:
    /**
     * @brief Build the local-inverse preconditioner (see LocalInversePreconditioner).
     * @param geometry_bohr N x 3 coordinates in Bohr (neighbourhoods)
     * @param frag          fragment index per atom, 0..nfrag-1
     * @param fill_block    fills the dense block A[idx, idx] (lower triangle suffices) into
     *                      the column-major n x n buffer `out`; called concurrently from
     *                      several threads, must be read-only on shared data
     * @param radius_bohr   R: entries kept per row; ext_bohr: R_ext, block that is inverted
     * @return always non-null; ->ok tells whether it may be used
     * Claude Generated (Oct 2026). Result is bit-identical for any thread count.
     */
    static std::shared_ptr<LocalInversePreconditioner> buildLocalInverse(
        const Matrix& geometry_bohr, const std::vector<int>& frag, int nfrag,
        const std::function<void(const std::vector<int>& idx, double* out)>& fill_block,
        double radius_bohr, double ext_bohr, CxxThreadPool* pool, int num_threads,
        bool want_dense_S_inverse = false);

    /// Statistics of the local-inverse preconditioner (test and benchmark hooks).
    long localInverseBuilds() const { return m_localinv_builds; }
    long localInverseBuildFailures() const { return m_localinv_build_failures; }
    long localInverseRuntimeFallbacks() const { return m_localinv_runtime_fallbacks; }

private:

    Vector solveWithSchurCholesky(
        const MatrixCRef& A_nn,
        const Vector& rhs_atoms,
        const MatrixCRef& C,
        const Vector& rhs_constraints,
        int natoms,
        int nfrag
    );

    /**
     * @brief Solve A·x = b via Preconditioned Conjugate Gradient
     *
     * Iterative O(N²·k) solver where k is iteration count (typically 10-50 with warm start).
     * Uses Jacobi (diagonal) preconditioner.
     *
     * Claude Generated - March 2026 (Performance optimization)
     *
     * @param A NxN SPD matrix
     * @param b RHS vector
     * @param x0 Initial guess (warm start from previous step)
     * @param max_iter Maximum CG iterations
     * @param tol Convergence tolerance on residual norm
     * @param block_pc Optional block-Jacobi preconditioner (Stage 2, May 2026).
     *                 When non-null, replaces the diagonal Jacobi with per-fragment
     *                 Cholesky inversion — typically reduces k from 30-100 to 2-5.
     * @return Solution vector
     */
    struct BlockJacobiPC;  // Forward decl — defined below
    Vector solveWithPCG(
        const MatrixCRef& A,
        const Vector& b,
        const Vector& x0,
        int max_iter,
        double tol,
        const BlockJacobiPC* block_pc = nullptr
    );

    /**
     * @brief Block-Jacobi preconditioner for multi-fragment EEQ PCG.
     *
     * Stage 2 (May 2026): Replaces the diagonal Jacobi `M_inv = diag(A)^-1` with
     * a block-diagonal `M^-1 = diag(A_ff^-1)`, where A_ff is the sub-block of A_nn
     * for fragment f's atoms. Each block is factorized via dense Cholesky once.
     *
     * Cost:
     *   - Build:  O(Σ atoms_f³)  ≤ O(N · max_frag²)  — negligible for small fragments.
     *   - Apply:  O(Σ atoms_f²)  ≤ O(N · max_frag)   — also negligible.
     *
     * Convergence: PCG sees only the inter-fragment Coulomb coupling as residual,
     * since intra-fragment is exactly inverted. For weakly coupled fragments
     * (e.g. solvated clusters) k typically drops to 2-5 iterations.
     *
     * Falls back to identity (no-op) if any per-fragment block is not SPD.
     */
    struct BlockJacobiPC {
        std::vector<Eigen::LLT<Matrix>> blocks;
        std::vector<std::vector<int>> atom_ids;  // atom_ids[f] = global indices of fragment f's atoms
        bool valid = false;

        /// Apply z = M^-1 r blockwise. Atoms not in any fragment fall back to identity (z = r).
        Vector apply(const Vector& r) const;

        /// Apply Z = M^-1 R to all columns of R at once (one multi-RHS triangular solve per fragment).
        /// Not bit-identical to apply() per column (blocked kernel). Claude Generated (Oct 2026).
        Matrix applyColumns(const Matrix& R) const;
    };

    /// Build BlockJacobiPC from A_nn and the fragment constraint matrix C (nfrag × natoms).
    /// Returns a default-constructed (invalid) PC if any fragment block fails Cholesky.
    static BlockJacobiPC buildBlockJacobi(const MatrixCRef& A_nn, const MatrixCRef& C);

    /**
     * @brief Multi-RHS Block-PCG solver — solves A·X = B with B ∈ R^{N × m} simultaneously.
     *
     * Stage 3 (May 2026): Replaces the per-fragment PCG loop in dispatchSolve. The single
     * matvec `A · P` becomes a GEMM (BLAS-3) over an N × m matrix instead of m independent
     * BLAS-2 matvecs, sharing memory bandwidth and benefiting from SIMD/cache reuse.
     *
     * Each column iterates with its own α, β, residual; convergence is checked per column.
     * No deflation — once any column has converged below tolerance, it continues to be
     * updated harmlessly (its residual stays small) until all columns finish or max_iter
     * is reached. Eigen handles the column-wise scalar broadcasting via .array() ops.
     *
     * @param A        N×N SPD matrix (A_nn for EEQ)
     * @param B        N×m matrix of right-hand-sides (column 0 = atomic RHS, cols 1..m-1 = C^T)
     * @param X0       N×m initial guess (zeros or warm-start matrix)
     * @param max_iter Maximum CG iterations
     * @param tol      Convergence tolerance on max-column residual norm
     * @param block_pc Optional block-Jacobi preconditioner (applied column-wise)
     * @return         N×m solution matrix X with A·X ≈ B
     */
    Matrix solveWithPCG_multiRHS(
        const MatrixCRef& A,
        const Matrix& B,
        const Matrix& X0,
        int max_iter,
        double tol,
        const BlockJacobiPC* block_pc = nullptr
    );

    // ===== Configuration =====

    ConfigManager m_config;           ///< Configuration manager
    std::shared_ptr<const GFNFFTables> m_tables = GFNFFTables::defaults(); ///< runtime tables (Sep 2026)
    int m_max_iterations;             ///< Maximum iterations for Phase 2 refinement
    double m_convergence_threshold;   ///< Convergence threshold for charge changes (e)
    int m_verbosity;                  ///< Verbosity level (0-3)
    bool m_calculate_cn;              ///< Auto-calculate CN if not provided
    bool m_allow_unconverged;         ///< Allow continuing with unconverged charges (Claude Generated Apr 2026)
    bool m_skip_phase2;               ///< Skip Phase 2 and use Phase 1 topology charges directly (Claude Generated Apr 2026)
    EEQSolveMethod m_solve_method;    ///< Linear solve algorithm selection
    double m_eeq_distance_cutoff_override = -1.0;  ///< WP-S3: post-init cutoff override (-1 = use config)
    double m_refactor_eps = 0.0;        ///< WP-EEQ-Cache: max displacement (Bohr) before re-factorizing; 0 = cache off (default since Sep 27, 2026)
    int    m_refactor_force_every = 0;  ///< WP-EEQ-Cache: force refactorization every N steps (0 = disabled)
    int    m_refine_iters = 1;          ///< A4: iterative-refinement steps on a cached-factor solve (0 = off)
    // Projected PCG (many-fragment path, Sep 2026): see solveWithProjectedPCG()
    int    m_ppcg_min_nfrag = 1;        ///< auto-select PPCG when nfrag >= this (0 = never auto)
    int    m_ppcg_min_atoms = 500;      ///< ... and natoms >= this
    double m_ppcg_tol = 1e-12;          ///< relative residual tolerance (|P r| <= tol * (|b|+1))
    int    m_ppcg_max_iter = 500;       ///< iteration cap; non-convergence falls back to Schur-Cholesky
    Vector m_ppcg_last_q;               ///< warm start (previous step's charges)
    // Local-inverse preconditioner of the projected PCG (Claude Generated, Oct 2026), see
    // LocalInversePreconditioner. On by default (eeq_ppcg_precond = localinv), diag restores Jacobi.
    bool   m_farfield_shortcut = true;  ///< from farfield_shortcut (default true), see eeq_solver.cpp
    bool   m_ppcg_localinv = false;     ///< set from eeq_ppcg_precond in the constructor (default localinv)
    double m_localinv_radius = 8.0;     ///< eeq_localinv_radius_bohr (kept entries per row)
    double m_localinv_ext = 10.0;       ///< eeq_localinv_ext_bohr (block that is inverted)
    double m_localinv_rebuild = 1.0;    ///< eeq_localinv_rebuild_bohr (0 = rebuild every solve)
    std::shared_ptr<LocalInversePreconditioner> m_localinv;  ///< last build (also a failed one)
    const Matrix* m_ppcg_geometry = nullptr;  ///< Phase-2 geometry (Bohr) during dispatchSolve; null in Phase 1
    const std::vector<int>* m_ppcg_atom_frag = nullptr;  ///< Phase-2 atom -> fragment (0-based, -1 none) during dispatchSolve
    CxxThreadPool* m_ppcg_pool = nullptr;     ///< pool for the parallel build (dispatchSolve)
    int    m_ppcg_threads = 1;
    long   m_localinv_builds = 0;            ///< successful builds
    long   m_localinv_build_failures = 0;    ///< builds rejected (G or S not positive definite)
    long   m_localinv_runtime_fallbacks = 0; ///< solves restarted with Jacobi (rz <= 0 or pAp <= 0)
    double m_localinv_build_ms_total = 0.0;  ///< wall time of all build attempts
    double m_matrix_rebuild_eps = 0.0;  ///< WP-EEQ-Matrix-Cache: max displacement before A_nn off-diag rebuild (0 = disabled)

    // ===== Cached Data for Energy Calculation =====

    // EEQ Solver intelligent caching for performance optimization

    mutable Vector m_dxi_stored;      ///< Stored dxi corrections from last calculateCharges() call
    // PCG warm-start cache for iterative EEQ solve
    // Claude Generated - March 2026 (Performance optimization)
    // May 2026: m_pcg_last_Z2 promoted from Vector to Matrix so all nfrag constraint
    // solves warm-start from their previous result, not just fragment 0.
    mutable Vector m_pcg_last_z1;  ///< Previous A⁻¹·b solution (warm start for PCG)
    mutable Matrix m_pcg_last_Z2;  ///< Previous A⁻¹·C^T columns (N × nfrag), one warm start per fragment
    mutable bool m_pcg_cache_valid = false;  ///< Whether PCG warm-start cache is usable

    // Multi-step PCG warm-start extrapolation (opt-in; generalises the 1-step cache above).
    // History of the converged solution matrix X = [z1 | Z2] (N × (nfrag+1)), most-recent at
    // front(); the PCG initial guess X0 is extrapolated from it (charge_extrapolation.h). The
    // converged charges are unchanged (PCG converges regardless of X0) — only iterations drop.
    // Claude Generated.
    std::string m_eeq_extrapolation = "none";   ///< none | aspc | gauss
    int         m_eeq_extrap_order  = 3;         ///< ASPC order / Gauss degree
    mutable std::deque<Matrix> m_pcg_x_history;  ///< past [z1|Z2] solutions, front=newest
    mutable bool m_eeq_extrap_cited = false;     ///< one-shot citation guard
    mutable long m_pcg_extrap_count = 0;         ///< #PCG solves that used the multi-step warm-start

public:
    /// Number of PCG solves whose initial guess was built by multi-step extrapolation
    /// (0 when eeq_extrapolation=none or before the history is long enough). Test hook.
    long pcgExtrapolationCount() const { return m_pcg_extrap_count; }

    /// Fail-loud status (F-Q4, Claude Generated): true iff the most recent solve fell
    /// back to uniform/placeholder charges (generateFallbackCharges). The caller must
    /// clearSolveStatus() before a solve and check lastSolveFailed() after, so a wrong
    /// charge set is never silently propagated into the Coulomb energy/gradient.
    bool lastSolveFailed() const { return m_last_solve_failed; }
    void clearSolveStatus() const { m_last_solve_failed = false; }

private:


    // WP7-B (May 2026): warn-once flag for CPU "batched" → cholesky fallback
    mutable bool m_batched_cpu_warned = false;

    // F-Q4 (Claude Generated): set by generateFallbackCharges when a solve degrades to
    // uniform/placeholder charges; read via lastSolveFailed(), reset via clearSolveStatus().
    mutable bool m_last_solve_failed = false;

    // Oct 2026: energy criterion for the explicit batched solver (replaces the old minimum
    // inter-fragment distance, eeq_batched_min_distance, and its per-step O(N^2) contact scan).
    double m_batched_max_error = 1e-6;                 ///< eeq_batched_max_error_eh (0 = no check)
    mutable std::vector<std::string> m_batched_checked; ///< "<phase>:<natoms>:<nfrag>" already estimated
    mutable double m_last_batched_error = -1.0;         ///< last estimate (Eh), -1 = none

    // Convergence statistics — accumulate across calls, print summary instead of per-call spam
    // Claude Generated (April 2026)
    mutable int m_pcg_total_calls = 0;       ///< Total PCG solve calls
    mutable int m_pcg_nonconv_calls = 0;    ///< PCG calls that did not converge
    mutable int m_pcg_total_iters = 0;      ///< Total PCG iterations across all calls
    mutable double m_pcg_worst_residual = 0.0; ///< Worst |r| among non-converged calls

    // Claude Generated (Apr 2026, corrected Jul 2026): hint that Phase 2 has previously
    // produced implausible charges for this system size.
    //
    // This used to be a permanent freeze to the Phase-1 charges ("skip Phase 2 forever").
    // That was removed in Jun 2026 (see docs/GFNFF_POLARIZATION_AUDIT.md) — the flag is
    // now TRANSIENT: it is cleared on the next plausible Phase-2 solve (:3959), and its
    // only remaining effect is to steer dispatchSolve to the Batched solver, and only for
    // nfrag >= 8 (:1468-1478). It no longer suppresses Phase 2.
    mutable bool m_phase2_historically_implausible = false;
    mutable int m_phase2_implausible_natoms = 0;

    // ===== Pre-allocated Buffers for calculateFinalCharges (Claude Generated Mar 2026) =====
    // Avoid ~26 MB alloc+free per gradient step for large molecules (N=1280).
    // Buffers are allocated once and reused when atom count stays the same.
    //
    // WP-FF-Packed-Triangular (May 2026): m_phase2_distances is packed lower-triangular
    //   (N(N+1)/2 doubles, half of full N×N). Index: data[i*(i+1)/2 + j] for i > j.
    //   Diagonal slot exists but is never written (atom self-distance is meaningless;
    //   Coulomb diagonal is built from gam_corrected + TSQRT2PI/sqrt(alpha) separately).
    //   Matches the convention used by GFNFF::triIdx / m_shared_srab / m_external_srab.
    mutable Eigen::VectorXd m_phase2_distances;  ///< packed lower-triangular distance buffer
    mutable Matrix m_phase2_A;           ///< (N+nfrag)×(N+nfrag) augmented matrix buffer
    mutable Vector m_phase2_rhs;         ///< (N+nfrag) RHS vector buffer
    mutable int m_phase2_buf_natoms = 0; ///< Atom count for current buffer size
    mutable int m_phase2_buf_nfrag = 0;  ///< Fragment count for current buffer size

    // WP-EEQ-Cache (May 2026): Cholesky factor cache across MD/opt steps.
    // Avoids O(N^3/6) refactorization when geometry displacement < m_refactor_eps.
    struct EEQCholeskyCache {
        Eigen::MatrixXd chol_factor;  ///< Cached Cholesky factor of A_nn (column-major, threaded LAPACK dpotrf; see eeq_solver.cpp)
        Matrix Z2;                 ///< A_nn^{-1}·C^T  (N x nfrag) — reused across steps
        Matrix S;                  ///< Schur complement C·Z2 (nfrag x nfrag)
        Matrix last_geometry;      ///< Geometry (N x 3) at factorization time
        Vector last_cn;            ///< CN vector at factorization time
        int steps_since_refactor = 0;
        int cached_natoms = 0;
        int cached_nfrag  = 0;
        bool valid = false;
        void reset() { valid = false; steps_since_refactor = 0; }
    };
    mutable EEQCholeskyCache m_chol_cache;
    mutable Matrix m_pending_geometry;  ///< Set by calculateFinalCharges() before dispatchSolve
    mutable Vector m_pending_cn;        ///< Set by calculateFinalCharges() before dispatchSolve

    // WP-EEQ-Matrix-Cache (May 2026): A_nn off-diagonal cache across MD steps.
    // The Coulomb off-diagonal A_ij = erf(γ_ij·r_ij)/r_ij depends on r_ij and on
    // alpha_corrected (a function of topology_charges + CN). When geometry change
    // < m_matrix_rebuild_eps AND CN change < 0.05, the off-diagonal is reusable;
    // only the diagonal needs rebuilding each step (cheap O(N)). Default disabled
    // (eps=0) for safety; user opt-in for performance.
    mutable Matrix m_cached_A_offdiag;     ///< N×N off-diagonal of A_nn at cache time
    mutable Matrix m_cached_A_geometry;    ///< Geometry (N×3) at cache time
    mutable Vector m_cached_A_cn;          ///< CN vector at cache time
    mutable int    m_cached_A_natoms = 0;  ///< Atom count for cache validity check
    mutable bool   m_A_cache_valid = false;

    /// WP-FF-DistMatrix-Sharing (May 2026): external packed-triangular srab from GFNFF.
    /// When non-null, calculateFinalCharges fills m_phase2_distances from this instead of
    /// recomputing the O(N^2) sqrt loop.
    const Eigen::VectorXd* m_external_srab = nullptr;
    const bool* m_external_srab_too_close = nullptr; ///< atoms-too-close flag of m_external_srab (owner GFNFF)

    /// WP5 (June 2026): implicit-solvation reaction-field Born matrix (nat×nat),
    /// added to the EEQ matrix in calculateFinalCharges. nullptr = gas phase.
    /// Column-major to match ALPBSolvation::bornMatrix(); symmetric, so the storage
    /// order vs the row-major augmented EEQ matrix is irrelevant.
    const Eigen::MatrixXd* m_reaction_field = nullptr;

    /// Last truly successful charges (Phase 2 if available, otherwise Phase 1).
    /// Initialized from topology_charges on first call, then overwritten with the Phase 2
    /// result after a successful solve (line 2919). NOT overwritten on plausibility-check
    /// failure — the cache preserves the last good result. Used as fallback when the solver
    /// fails on subsequent steps. Validated on read: allFinite(), |q|_max < 50, charge sum
    /// within tolerance, to avoid using a corrupted cache.
    mutable Vector m_last_successful_charges;

    /// Validate cached charges are plausible for use as fallback
    bool isValidChargeCache(const Vector& charges, int natoms, int total_charge) const {
        return charges.size() == natoms
            && charges.allFinite()
            && std::abs(charges.sum() - total_charge) < 1.0
            && charges.cwiseAbs().maxCoeff() < 50.0;
    }


    /// Ensure buffers are large enough. Only reallocates if size changed.
    void ensurePhase2Buffers(int natoms, int nfrag) const {
        if (natoms != m_phase2_buf_natoms || nfrag != m_phase2_buf_nfrag) {
            int m = natoms + nfrag;
            // WP-FF-Packed-Triangular: packed lower-triangular = N(N+1)/2 doubles.
            m_phase2_distances.resize(static_cast<Eigen::Index>(natoms) * (natoms + 1) / 2);
            m_phase2_A.resize(m, m);
            m_phase2_rhs.resize(m);
            m_phase2_buf_natoms = natoms;
            m_phase2_buf_nfrag = nfrag;
        }
    }
};

// ===== Parameter Definitions =====

BEGIN_PARAMETER_DEFINITION(eeq_solver)
    PARAM(accuracy, String, "normal", "Accuracy profile: loose|normal|medium|high. Maps to solver tolerances and iteration limits.", "Basic", {},
        "enum=loose|normal|medium|high")
    PARAM(allow_unconverged_charges, Bool, false, "Allow calculation to continue with unconverged charges (warn instead of abort).", "Advanced", {})
    PARAM(skip_phase2, Bool, false, "Skip Phase 2 EEQ refinement and use Phase 1 topology charges directly. Faster but less accurate.", "Advanced", {})
    PARAM(max_iterations, Int, 50,
          "Maximum iterations for EEQ charge refinement (Phase 2)", "Algorithm", {})
    PARAM(convergence_threshold, Double, 1e-6,
          "Convergence threshold for charge changes (e)", "Algorithm", {})
    PARAM(verbosity, Int, 0,
          "Verbosity level (0=silent, 1=basic, 2=detailed, 3=debug)", "Output", {})
    PARAM(calculate_cn, Bool, true,
          "Auto-calculate coordination numbers if not provided", "Algorithm", {})
    PARAM(use_iterative_refinement, Bool, false,
          "Use iterative refinement for EEQ Phase 2", "Algorithm", {})
    PARAM(solve_method, String, "auto",
          "EEQ linear solve algorithm, same names on CPU and GPU (-gpu cuda selects the device path): "
          "auto | cholesky | ppcg | pcg | lu | ldlt | batched. An explicit name is never overridden by a "
          "size threshold. auto (default) = ppcg when N >= eeq_ppcg_min_atoms (500) and nfrag >= "
          "eeq_ppcg_min_nfrag (1), else cholesky; it never picks an inexact method. "
          "cholesky = dense Cholesky on A_nn + Schur complement (GPU: WP5-A/WP7-A); "
          "ppcg = projected PCG, one iterative solve for any nfrag (GPU: WP7-E); "
          "pcg = per-fragment PCG with block-Jacobi, nfrag+1 solves (GPU: WP7-C); "
          "batched = per-fragment solves that IGNORE cross-fragment Coulomb, inexact unless the "
          "fragments are well separated, see eeq_batched_max_error_eh (GPU: WP7-B). "
          "Aliases: schur_cholesky = cholesky, projected_pcg = ppcg. An unknown name is an error. "
          "The verbosity-1 line 'EEQ solver:' names the method and the device that run. "
          "ldlt = Bunch-Kaufman LDL^T on A_nn + Schur; equals cholesky for SPD A_nn (all "
          "gas-phase systems). NOT an automatic fallback: for an indefinite A_nn (e.g. the "
          "implicit-solvation reaction field) the robust path is cholesky's augmented-LU "
          "fallback, which ldlt does not reproduce. lu = dense LU of the augmented (N+nfrag) system "
          "(GPU: CUDA only, cuSOLVER getrf). ldlt on the GPU: CUDA only, cuSOLVER sytrf + Schur.",
          "Algorithm", {})
    // Claude Generated (Sep 2026): defaults of max_pcg_iterations and pcg_large_system_iterations set
    // to the values the code actually used. Until Sep 28, 2026 the parameter parser dropped both
    // PARAMs (multi-line), so the registry never supplied 200/5000 and the CPU solver ran on its
    // fallbacks (eeq_solver.cpp, 100 each). Registering them with 200/5000 would have changed
    // results silently. The GPU wrapper keeps its own fallback (200) for its WP7-C PCG.
    PARAM(max_pcg_iterations, Int, 100,
          "Maximum PCG iterations for the CPU EEQ solve (the GPU WP7-C PCG defaults to 200 when this is not given)", "Algorithm", {})
    PARAM(pcg_tolerance, Double, 1e-10,
          "PCG convergence tolerance", "Algorithm", {})
    PARAM(pcg_large_system_iterations, Int, 100,
          "Max PCG iterations for large systems (N>pcg_large_threshold). Overrides max_pcg_iterations.", "Algorithm", {})
    PARAM(pcg_large_system_scaling, Int, 10,
          "PCG iteration scaling factor for large systems: max_iter = min(scaling*N, pcg_large_system_iterations)", "Algorithm", {})
    PARAM(pcg_large_system_tol_factor, Double, 1e-6,
          "Relative tolerance factor for large systems: tol = max(pcg_tolerance, factor*||rhs||)", "Algorithm", {})
    PARAM(pcg_large_threshold, Int, 500,
          "Atom count threshold above which PCG auto-selection and adaptive scaling activate", "Algorithm", {})
    PARAM(gpu_block_jacobi_max_frag_atoms, Int, 300,
          "WP7-C GPU PCG: skip the per-fragment dense Cholesky+inverse block-Jacobi "
          "preconditioner (falls back to the always-available diagonal Jacobi) for any "
          "fragment larger than this many atoms. buildBlockJacobiFactors builds an explicit "
          "dense N_f×N_f inverse per fragment (cusolverDnDpotrf+Dpotri) — for a large single "
          "fragment (e.g. a polymer chain mixed with many small solvent molecules) this is "
          "comparable in cost to the exact solver PCG exists to avoid. Benchmarked "
          "(curcuma EEQ-Löser-Benchmark, Sep 2026, fixed nfrag=500): a 3-atom max fragment "
          "costs 5.7 s/2 steps, 250 atoms 7.6 s, 500 atoms 11.4 s, 1410 atoms 53.0 s — cost "
          "grows worse than linearly with the largest fragment. 300 keeps the speedup for "
          "small-molecule mixtures while excluding polymer/protein-scale outliers. Lower for "
          "tighter safety, raise (up to gpu_block_jacobi_max_nfrag permitting) if your "
          "fragments are uniformly larger and you have measured it pays off.", "Algorithm", {})
    PARAM(gpu_block_jacobi_max_nfrag, Int, 400,
          "WP7-C GPU PCG: skip the ENTIRE block-Jacobi preconditioner build (not just "
          "oversized fragments, see gpu_block_jacobi_max_frag_atoms) once the system has more "
          "than this many fragments, falling back to the diagonal Jacobi. "
          "buildBlockJacobiFactors runs a serial host loop over every fragment with two "
          "cudaStreamSynchronize calls each (after potrf and after potri) — at nfrag~1500 "
          "(a typical solvated-polymer system) that is >3000 GPU↔host round-trips before a "
          "single PCG iteration runs, independent of how small the fragments are. Benchmarked "
          "(curcuma EEQ-Löser-Benchmark, Sep 2026): uniform tiny (3-atom) fragments alone cost "
          "5.8 s/2 steps at nfrag=500, 21.1 s at nfrag=1000, and exceed 150 s by nfrag~2440; a "
          "polymer_2x-scale system (nfrag≈1500) exceeds 120 s regardless of how the large "
          "fragment is split. This is the dominant cost for that regime — "
          "gpu_block_jacobi_max_frag_atoms alone does not fix it. Diagonal Jacobi is always "
          "correct, just converges in more PCG iterations.", "Algorithm", {})
    PARAM(eeq_distance_cutoff, Double, 0.0,
          "Distance cutoff in Bohr for Coulomb matrix sparsification (0 = no cutoff, matches Fortran goed_gfnff). Non-zero values violate Hellmann-Feynman vs. the full Coulomb energy and degrade MD energy conservation.", "Advanced", {})
    // Oct 2026: replaces eeq_batched_min_distance (a fixed distance, 15 Bohr) and the dead
    // eeq_contact_prefer_exact (auto no longer selects batched at all).
    PARAM(eeq_batched_max_error_eh, Double, 1e-6,
          "Explicit batched solver: warn when the estimated energy error from the dropped "
          "inter-fragment Coulomb coupling exceeds this many Eh. The estimate (second order, "
          "one block-Jacobi step on the residual of the full EEQ system) is made once per "
          "topology and charge phase, on CPU and GPU. 0 = no estimate.",
          "Advanced", {})
    PARAM(dump_charges, Bool, false,
          "Save Phase 1 and Phase 2 charges to charges_dump_N<size>.json for analysis", "Advanced", {})
    PARAM(eeq_refactor_eps_bohr, Double, 0.0, "WP-EEQ-Cache: reuse the Cholesky factor of the EEQ matrix while no atom moved more than this many Bohr since the last factorisation, correcting the solve with eeq_refine_iters refinement steps. 0 (default since Sep 27, 2026) = factorise on every call, exact. Measured Sep 2026: below the projected-PCG threshold (eeq_ppcg_min_atoms, 500) the cache saves no time - 450-atom water cluster 16.05 ms per energy call cached vs 15.53 ms uncached - while one refinement step leaves a charge error of 1e-5 to 8e-4 e. Only consider it for the forced exact solve on large systems (eeq_ppcg_min_nfrag 0), not measured there.", "Algorithm", {})
    PARAM(eeq_refactor_force_every, Int, 0,
          "WP-EEQ-Cache: Force Cholesky refactorization every N steps regardless of geometry. "
          "0 = never force (only geometry-triggered). Recommended: 100 for long MD runs.", "Algorithm", {})
    PARAM(eeq_refine_iters, Int, 1, "A4: iterative-refinement steps applied when the EEQ solve reuses a cached Cholesky factor - only with eeq_refactor_eps_bohr > 0. Each step costs O(N^2) and shrinks the stale-factor error geometrically; measured in MD at eps 0.05 Bohr: 1 step leaves 1e-5 to 8e-4 e, 3 steps about 1e-7 e. 0 disables refinement.", "Algorithm", {})
    PARAM(eeq_ppcg_min_nfrag, Int, 1, "Projected-PCG EEQ solve is selected automatically when the system has at least this many fragments AND at least eeq_ppcg_min_atoms atoms: ONE iterative solve on the constraint tangent space instead of the dense factorisation (+ nfrag extra solves). 0 disables the automatic choice (solve_method ppcg still forces it, eeq_ppcg_min_atoms keeps small systems exact). Converged to eeq_ppcg_tol; polymer/1410: 44 -> 16 ms per solve, dE 1e-12 Eh.", "Algorithm", {})
    // Claude Generated (Oct 2026): exact far-field shortcut of erf(gamma r)/r, see gfnff.h farfield_shortcut.
    PARAM(farfield_shortcut, Bool, true, "Exact far-field shortcut of the EEQ matrix elements: for gamma_ij*r >= 6.5 erf(gamma_ij*r) is exactly 1.0 in FP64, so A_ij = 1/r without erf. Bit-identical to the full evaluation in the cases checked; false evaluates erf for every pair. Forwarded from gfnff.farfield_shortcut.", "Performance", {})
    PARAM(eeq_ppcg_min_atoms, Int, 500, "Minimum atom count for the automatic projected-PCG choice (small systems stay on the exact Schur-Cholesky solve).", "Algorithm", {})
    PARAM(eeq_ppcg_tol, Double, 1e-12, "Projected-PCG relative residual tolerance |P r| <= tol (|b|+1); 1e-12 gives energy/gradient deviations ~1e-12 from the direct solve (1e-10 saves ~15% of the iterations).", "Algorithm", {})
    PARAM(eeq_ppcg_max_iter, Int, 500, "Projected-PCG iteration cap; on non-convergence the exact Schur-Cholesky solve is used for that step.", "Algorithm", {})
    // Claude Generated (Oct 2026): local-inverse preconditioner of the projected PCG; default since Oct 10, 2026.
    PARAM(eeq_ppcg_precond, String, "localinv",
          "Preconditioner of the projected PCG (ppcg): localinv (default since Oct 10, 2026) | diag (diagonal Jacobi, "
          "the former default). localinv is a "
          "sparse local inverse of the EEQ matrix: per atom the dense block of all atoms within "
          "eeq_localinv_ext_bohr is inverted and the entries within eeq_localinv_radius_bohr are kept; "
          "used through a constraint preconditioner so the fragment charges stay exact. Only the "
          "Phase-2 (final) charges use it; it needs fewer iterations but costs a build. If the "
          "symmetrised inverse is not positive definite the solve uses diag (warning, counted). "
          "See docs/EEQ_SOLVER_CONTROL.md.",
          "Algorithm", {"ppcg_precond"})
    PARAM(eeq_localinv_radius_bohr, Double, 8.0,
          "localinv: entries of the local inverse kept per row, pairs within this distance (Bohr).",
          "Algorithm", {})
    PARAM(eeq_localinv_ext_bohr, Double, 10.0,
          "localinv: radius (Bohr) of the dense block that is inverted per atom; >= eeq_localinv_radius_bohr. "
          "Build cost grows with the cube of the atoms inside it.",
          "Algorithm", {})
    PARAM(eeq_localinv_rebuild_bohr, Double, 1.0,
          "localinv: rebuild the preconditioner when any atom moved more than this (Bohr) since the "
          "last build; 0 = rebuild at every solve. A stale preconditioner never changes the charges "
          "(the CG still converges to eeq_ppcg_tol), only the iteration count. Measured on a 7320-atom "
          "MD (1 fs steps): 1.0 rebuilds every ~7 steps for +1 iteration (15 -> 16); the GPU needs it, "
          "a per-step rebuild there costs more than it saves.",
          "Algorithm", {})
    PARAM(eeq_matrix_rebuild_eps_bohr, Double, 0.0,
          "WP-EEQ-Matrix-Cache: max atom displacement (Bohr) before A_nn Coulomb off-diagonal is "
          "rebuilt from scratch. When below this AND CN drift < 0.05, the cached off-diagonal is "
          "reused (only the diagonal is rebuilt each step). 0.0 = always rebuild (cache disabled, "
          "bit-identical to pre-WP). Conservative starting point: 0.05 (same as Cholesky cache).",
          "Algorithm", {})
    PARAM(eeq_extrapolation, String, "none",
          "Multi-step extrapolation of the iterative (PCG) EEQ warm-start across geometry steps "
          "(opt-in; generalises the existing 1-step PCG warm-start). 'none' (default, reuse only the "
          "last solution), 'aspc' (Kolafa ASPC over the last eeq_extrapolation_order+2 steps, best for "
          "fixed-timestep MD) or 'gauss' (least-squares polynomial fit, better for irregular "
          "optimisation steps). Only affects the PCG initial guess for large systems (N>pcg_large_threshold "
          "or solve_method=pcg); the converged charges are unchanged (PCG converges to the same solution), "
          "only the iteration count drops. No effect on the direct LU/Cholesky solvers.",
          "Algorithm", {})
    PARAM(eeq_extrapolation_order, Int, 3,
          "EEQ PCG warm-start extrapolation order: for 'aspc' the predictor order k (last k+2 steps; "
          "k=0 is the 2-point linear predictor); for 'gauss' the least-squares polynomial degree. "
          "Only used when eeq_extrapolation != none.",
          "Algorithm", {})
END_PARAMETER_DEFINITION
