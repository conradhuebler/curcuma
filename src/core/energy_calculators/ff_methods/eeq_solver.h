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
#include "pme.h"              // PmeHostOps (Dec 19, 2026)
#include "ewald.h"              // periodic EEQ matrix (B3, Nov 2026): EwaldSum, EwaldParameters
#include "eeq_phase2_reg.h"     // eeq_phase2_reg (Dec 4, 2026): short-contact regularisation of the Phase-2 matrix
#include "src/tools/pbc_utils.h"
#include "gfnff_cutoffs.h"      // Dec 2026 (LG0a): GFNFFCutoffs::kEEQCutoffMinAtoms

#include <Eigen/Dense>
#include <deque>
#include <functional>
#include <string>
#include <tuple>
#include <vector>
#include <functional>
#include <queue>
#include <utility>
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
    Sytrf,          ///< Solve of the Fortran reference: LAPACK dsytrf + dsytrs (uplo 'U') on the full augmented (N+nfrag) matrix, one RHS (Claude Generated, Nov 2026)
    Auto            ///< Threshold rule: ProjectedPCG for N >= eeq_ppcg_min_atoms and nfrag >= eeq_ppcg_min_nfrag, else SchurCholesky. Resolved by EEQSolver::resolveMethod (CPU and GPU share it).
};

/**
 * @brief Local-inverse preconditioner for the projected PCG of the EEQ system (opt-in,
 *        `-eeq_solver.eeq_ppcg_precond localinv`, the default since Oct 10, 2026). Claude Generated (Oct 2026).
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
 * to null(C)) - P_G is positive definite on the tangent space when G is SPD. The converse does not
 * hold: a G with one small negative eigenvalue and S < 0 can still give a positive definite P_G on
 * null(C) (diamond crystal, docs/EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md); the build rejects S that
 * is not positive definite regardless, so that case is a false alarm of the guard. (iii) For
 * G = A^-1, P_G = (P A P)^+ on null(C): the ideal preconditioner. The Jacobi path is the special
 * case G = diag(A)^-1, where S is diagonal (fragments are disjoint).
 *
 * **G = local inverse** (a sparse approximate inverse built from local dense inverses; cf.
 * Benzi, J. Comput. Phys. 182 (2002) 418, section 5). A is long-ranged, A^-1 is short-ranged
 * (screening by the hardness diagonal). For each atom i: E_i = atoms within R_ext of i, invert
 * the dense block A[E_i,E_i] (here: Cholesky + one solve for the column of i), keep the entries
 * of row i with r_ij <= R. G_ij = (Gl_ij + Gl_ji)/2. Symmetrising does not guarantee
 * definiteness (x^T G x = x^T Gl x: the symmetrisation does not matter, the truncation does). The GPU host build checks G with a sparse Cholesky; the CPU solver (Oct 2026)
 * skips that serial check and guards the CG instead: rz <= 0, pAp <= 0, no convergence, or a true
 * residual above 10 x tol after the first solve of a new build each mean Jacobi is used until the
 * next rebuild. S is always factorised (failure: Jacobi). A converged result is exact for any G.
 *
 * **Row-sum clamp** (Dec 2026, CPU ppcg, `eeq_localinv_clamp`, default on). For the constant vector
 * x^T G x / N is the mean row sum s_i = sum_j G_ij of G. Truncating the inverse at R can make s_i
 * negative in the interior of a dense compact system (H-terminated diamond: 5.6 < R < 8.3 bohr), which makes G
 * indefinite along smooth charge modes and S = C G C^T negative for one fragment. clampRowSums() adds
 * max(0, -s_i) to G_ii: the row sums become non-negative, the pattern and the dependence radius
 * R + R_ext are unchanged (s_i uses row i only). It is applied only after a guard has rejected G
 * (S not positive definite at the build, or rz <= 0 / pAp <= 0 / no convergence / true residual in
 * the CG), once, then H and S are rebuilt and the solve repeated; a G that fails again falls back to
 * Jacobi. After one such repair the following builds of the solver are clamped at once. The clamp is
 * no proof of definiteness (it lifts the k = 0 mode only); the guards stay. A converged result is
 * unchanged by it. The CUDA device build has the same repair on its device CSR (k_li_clamp_rowsums, applied
 * as z = P G r); the GPU host build calls buildLocalInverse with clamp_mode 1/2; the ROCm device build has none.
 *
 * Why this repair and why in this form (Dec 2026, docs/EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md):
 *  - Cause, measured and predicted: the truncated row sum of an interior atom is negative for R between about 5.6 and 8.3 bohr
 *    in H-terminated diamond, so G is indefinite along smooth charge modes. Compensating exactly that sum removes the
 *    cause; a shift of the whole spectrum (G + delta I) or a different construction (FSAI, L^T L) also works but has a
 *    global parameter (Lanczos for lambda_min) or a reach of 2R and depends on the atom order.
 *  - Why only on demand: on systems that work the clamp would change 0 to 25 % of the rows (iterations -1 to +1);
 *    after a guard fired it leaves every validated run bit-identical to the code without it (167 of 175 runs, 8 repaired).
 *  - Why sticky: a system that needed the repair once needs it at every rebuild; the failed first attempt (a started CG
 *    or a rejected factorisation of S) is not repeated.
 *  - Why the diagonal and nothing else: pattern, symmetry and the dependence radius R + R_ext stay (s_i uses row i only).
 *  - Why the guards stay: the clamp lifts the k = 0 mode only; other lattices may be indefinite elsewhere.
 *
 * Cost: build O(N n_ext^3 / 3) with n_ext ~ atoms within R_ext (independent per atom, parallel,
 * the result does not depend on the thread count); per CG iteration two sparse products and
 * one nfrag-size sparse triangular solve pair, against one dense N^2 matvec.
 */
struct LocalInversePreconditioner {
    bool ok = false;           ///< false: build failed (G or S not SPD) - use Jacobi
    bool verified = false;     ///< Claude Generated (Oct 2026): first solve with this build passed the true-residual check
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
    double check_ms = 0.0;     ///< part of build_ms: sparse Cholesky of G (only with check_definite)
    double sinv_ms = 0.0;      ///< part of build_ms: dense S^-1 (GPU path only)
    bool clamped = false;      ///< Claude Generated (Dec 2026): negative row sums of G were compensated (clampRowSums)
    int clamped_rows = 0;      ///< rows changed by the last clampRowSums

    /// H = G C^T, S = C H and the Cholesky factor of S (the dense S^-1 too when asked, columns split over
    /// num_threads, result independent of it). false with `why` when S is not positive definite.
    /// Claude Generated (Dec 2026): the tail of buildLocalInverse, moved here unchanged so that it can be repeated.
    bool factorise(int num_threads, bool want_dense_S_inverse, std::string& why);

    /// Adds max(0, -s_i) to G_ii for every row with a negative row sum s_i (summed in column order); returns the
    /// number of rows changed. G stays symmetric; H, S and its factor are stale afterwards (call factorise).
    /// Claude Generated (Dec 2026), see "Row-sum clamp" above.
    int clampRowSums();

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
    /// Claude Generated (Nov 2026, opt-in rev_react_p1_definite): when recording is on, every Phase-1 solve tests
    /// whether its block A_nn is positive definite on the fragment-charge constraint space (Cholesky of Z^T A Z,
    /// Z = charge-difference basis per fragment); phase1IndefiniteSeen() is true when one solve since the last
    /// resetPhase1Definiteness() was not. Off: no test, no cost.
    void setRecordPhase1Definiteness(bool on) { m_rec_p1_def = on; }
    bool phase1IndefiniteSeen() const { return m_p1_indef_seen; }
    void resetPhase1Definiteness() { m_p1_indef_seen = false; }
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
    /**
     * @brief Per-atom Phase-2 constants of the corrected calculateFinalCharges() solve (use_corrections true)
     *
     * Claude Generated (Dec 4, 2026, docs/REV_GFNFF_REACT_GPU.md): chi_static(i) = -chi + dxi (- 0.02 for an amide H)
     * and gam(i) = gam + dgam, with the same statements as calculateFinalCharges(). dxi depends on the geometry and the
     * CN (hybridisation perceived from the geometry), so it changes during a react MD between topology updates; the GPU
     * hybrid of rev_gpu_react takes the device EEQ inputs from here in every call.
     */
    void phase2ChiGam(const std::vector<int>& atoms, const Matrix& geometry_bohr, const Vector& topology_charges,
        const Vector& cn, const std::vector<int>& hybridization, const std::optional<TopologyInput>& topology,
        std::vector<double>& chi_static, std::vector<double>& gam);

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
     * Canonical names: auto, cholesky, ldlt, lu, sytrf, pcg, ppcg, batched. Aliases: schur_cholesky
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
    /// -gpu is an error, not a silent substitute. ROCm: auto, cholesky, ppcg and sytrf (no device
    /// pcg/batched/lu/ldlt). sytrf (Nov 2026, augmented reference solve) runs with CUDA and ROCm.
    /// Vulkan: GFN-FF runs on the CPU, so every name is accepted.
    static bool gpuSupports(EEQSolveMethod m, const std::string& backend = "cuda");

    /// Comma separated names a back-end can run (for the error message). Claude Generated (Oct 2026).
    static std::string gpuMethodNames(const std::string& backend);

    /**
     * @brief LAPACK dsytrs with uplo 'U' and one right-hand side on a factor made elsewhere.
     * Claude Generated (Nov 2026), AI-generated.
     *
     * Solves A x = b in place (b overwritten with x) from the Bunch-Kaufman factor A = U D U^T in the
     * LAPACK dsytrf format: column-major n x n `factor` (leading dimension n) and the 1-based `ipiv` of
     * dsytrf. Used by the ROCm sytrf path, which factorises on the device (rocsolver_dsytrf) but has no
     * device sytrs; the plugin resolves this core symbol against the curcuma executable at dlopen time.
     * @return false when the core was built without LAPACK (USE_BLAS off) or dsytrs reports info != 0.
     */
    static bool hostSytrsUpper(int n, const double* factor, const int* ipiv, double* rhs);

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
    /// Claude Generated (Dec 2026, lgfnff LG0a): the cutoff from GFNFF::cutoffs() (one source for the
    /// solver, the explicit Coulomb pair list and the GPU); negative = read the ConfigManager value
    /// (standalone use). The auto override above still wins.
    void setEEQDistanceCutoffBase(double cutoff) { m_eeq_distance_cutoff_base = cutoff; }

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
    void invalidateMatrixCache() { m_A_cache_valid = false; clearPpcgHistory(); }   // H8: also the ppcg start history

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
        m_inline_distances = false;
        m_inline_plain = false;
    }

    /// Claude Generated (Nov 2026, coulomb_14_oo_scale): pairs (i, j) whose off-diagonal entry of the Phase-2
    /// (geometric) EEQ matrix is multiplied by scale, so the charges minimise the functional the workspace
    /// evaluates with the same per-pair factor. Phase 1 (topological distances) is untouched. Empty = reference.
    void setScaledPairs(const std::vector<std::pair<int, int>>& pairs, double scale)
    {
        m_scaled_pairs = pairs;
        m_scaled_pair_factor = scale;
    }

    /// Claude Generated (Dec 4, 2026, eeq_phase2_reg): short-contact regularisation of the non-periodic Phase-2
    /// matrix, +lambda_ij on A_ii/A_jj and -lambda_ij on A_ij (eeq_phase2_reg.h). FFWorkspace::postProcess adds the
    /// same pair term to the energy. Disabled = reference path, bit-identical. The periodic (Ewald) solve ignores it.
    void setPhase2Regularization(const EEQPhase2Reg::Settings& s) { m_p2reg = s; }
    /// Number of regularised pairs in the last Phase-2 solve (diagnostics, 0 when disabled).
    int phase2RegularizedPairs() const { return m_p2reg_npairs; }

    /// Claude Generated (Dec 4, 2026): process-wide count of rejected Phase-2 solves since program start, split into
    /// the "implausible charges" rule (max |q| > max(10, 5 max |q_P1|)) and the Coulomb-energy-ratio rule. Counter
    /// only, no effect on any result; SimpleMD prints the difference over a run (early warning of the EEQ pole).
    static long long phase2ImplausibleCount();
    static long long phase2RatioRejectCount();

    /**
     * @brief Phase 2 computes r_ij inside the Coulomb-matrix build instead of reading a packed
     *        distance buffer (Claude Generated, Dec 2026, lever H4).
     *
     * Same value as GFNFF::computeSharedDistances (r = sqrt(fma(dz,dz,fma(dy,dy,dx*dx))), dx = x_i - x_j
     * of the geometry passed to calculateFinalCharges), so the matrix is bitwise the one built from the
     * buffer; the N(N+1)/2 buffer (2.5 GB at 25k atoms) and its pass disappear. The atoms-too-close test
     * (r < 1e-10) runs inside the build; the solve then returns the same fallback charges after the build
     * instead of before it. Reset by setExternalDistances(). Not usable with the off-diagonal matrix cache
     * (no build on a cache hit, see inlineDistancesUsable()).
     */
    void setInlineDistances(bool on) const { m_inline_distances = on; }

    /**
     * @brief Inline distances with the rounding of the solver's own distance buffer (Claude Generated, Dec 2026, P2-2).
     *
     * The own buffer (topology set-up, no external distances) forms r = sqrt(dx*dx + dy*dy + dz*dz) without
     * contraction, the H4 inline mode and GFNFF::computeSharedDistances use the explicit FMA order; the two differ in
     * the last bit. With plain = true the inline build uses the own buffer's expression, so the set-up charges are
     * bitwise those of the buffer path while the N(N+1)/2 buffer is not allocated. Reset by setExternalDistances().
     */
    void setInlineDistancesPlain(bool plain) const { m_inline_plain = plain; }
    bool inlineDistancesPlain() const { return m_inline_plain; }
    /// Claude Generated (Dec 2026, P2-2): current inline-distance flag (restored by the topology set-up after its Phase 2).
    bool inlineDistances() const { return m_inline_distances; }

    /// Claude Generated (Dec 2026, H4): true when setInlineDistances(true) is allowed (matrix cache off).
    bool inlineDistancesUsable() const { return !(m_matrix_rebuild_eps > 0.0); }

    /// Claude Generated (Dec 2026): free the solver's own packed distance buffer
    /// (m_phase2_distances, N(N+1)/2 doubles = 2.5 GB at 25k atoms). It is only written and read
    /// by a calculateFinalCharges call without external distances (the topology set-up); every
    /// energy call afterwards reads the caller's buffer. Such a call reallocates it on demand and
    /// overwrites every slot it reads, so releasing it never changes a result.
    void releaseOwnDistanceBuffer() const { Eigen::VectorXd().swap(m_phase2_distances); }

    /// WP5 (June 2026): self-consistent implicit-solvation reaction field. When set,
    /// calculateFinalCharges adds this symmetric nat×nat Born matrix B into the
    /// top-left block of the augmented EEQ matrix before the linear solve, so the
    /// charges feel the solvent (matches the gfnff reference A_eeq += gbsa%bornMat,
    /// gfnff_engrad.F90:1346-1350). nullptr = gas phase. Lifetime managed by caller
    /// (GFNFF holds the ALPBSolvation that owns the matrix). Claude Generated.
    void setReactionField(const Eigen::MatrixXd* born_matrix) { m_reaction_field = born_matrix; }

    /*! \brief Periodic EEQ (WP-PERIODIC-NONBONDED B3, Claude Generated Nov 2026).
     *
     * With a cell and coulomb_ewald the Phase-2 Coulomb block A_ij = erf(g_ij r)/r is replaced by the
     * Ewald matrix of the Gaussian charges (ewald.h: point-charge Ewald sum, real-space correction
     * -erfc(g_ij r)/r, self and background terms, Gaussian background (pi/V)(alp_i + alp_j)), plus the
     * unchanged local diagonal gam_i + sqrt(2/pi)/sqrt(alp_i). The right-hand side chi_i(CN) and the
     * fragment-charge constraints are the same as without a cell. Two paths (calculateFinalChargesPeriodic):
     * dense (EwaldSum::matrix, then cholesky / lu / ldlt through dispatchSolve) for N <= dense_max_atoms
     * under `auto`, else a matrix-free projected conjugate gradient (A x = EwaldSum potentials of x,
     * Jacobi preconditioner, warm start from the previous charges, tolerance eeq_ppcg_tol); `ppcg` is
     * redirected to it with a warning, `batched` is refused. The same parameters p must be used by the
     * energy (FFWorkspace::setEwald) so that the charges minimise the evaluated functional.
     * Phase 1 is untouched (topological distances, no geometry between fragments).
     */
    void setPeriodicEwald(const PBCUtils::CellGeometry& cell, const curcuma::ewald::EwaldParameters& p, int dense_max_atoms);
    void clearPeriodicEwald() { m_ewald.reset(); m_periodic_last_q.resize(0); m_periodic_q_hist.clear(); }
    /// Claude Generated (Nov 2026, N2): new cell at the same alpha, r_cut and k_max (barostat); the warm-start history
    /// (start values only) is kept, the shared geometry data are invalidated. Throws unless setPeriodicEwald() was called.
    void updatePeriodicCell(const PBCUtils::CellGeometry& cell);  ///< any cell shape since Dec 2026 (triclinic stage 2)
    /// P1 (Nov 2026, Claude Generated): geometry data (pair list, kernel values, phase table) shared with the
    /// workspace Coulomb (FFWorkspace::setEwaldGeometryCache), and the memory cap of the stored kernel in bytes.
    void setEwaldGeometryCache(std::shared_ptr<curcuma::ewald::EwaldGeometryCache> cache, size_t kernel_cap_bytes)
    {
        m_ewald_cache = std::move(cache);
        m_ewald_kernel_cap = kernel_cap_bytes;
    }
    bool periodicEwaldActive() const { return m_ewald != nullptr; }
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3b): device back end of the matrix-free periodic pcg operator
    /// (CUDA hybrid; not owned, nullptr = CPU gathers). The CG stays here; a device failure is a counted fallback.
    void setEwaldDeviceOps(curcuma::ewald::EwaldDeviceOps* dev) { m_ewald_device = dev; }
    /// Host PME of the owning GFNFF (nullptr = direct Ewald), not owned. Claude Generated (Dec 19, 2026).
    void setPmeHostOps(curcuma::ewald::PmeHostOps* pme) { m_pme_host = pme; }
    /// The host PME of this solver's GFNFF set for `threads` threads, nullptr without PME.
    curcuma::ewald::PmeHostOps* pmeHost(int threads) const
    {
        if (m_pme_host) m_pme_host->setThreads(threads);
        return m_pme_host;
    }
    /// True when the last matrix-free periodic solve ran its operator on the device.
    bool lastPeriodicOnDevice() const { return m_periodic_last_on_device; }
    /// Diagnostics of the last periodic Phase-2 solve: CG iterations (0 on the dense path), solve time, path name.
    int lastPeriodicIterations() const { return m_periodic_iters; }
    double lastPeriodicSolveMs() const { return m_periodic_solve_ms; }
    const std::string& lastPeriodicPath() const { return m_periodic_path; }
    /// P1 (Nov 2026, Claude Generated): time split of the last matrix-free periodic solve (always recorded,
    /// a few clock reads per operator call; printed at verbosity 3). CPU sums are over the pool workers.
    struct PeriodicSolveProfile {
        double setup_ms = 0.0;        ///< wall: geometry data (pair list, kernel values, phase table) or 0 on a cache hit
        double real_cpu_ms = 0.0;     ///< CPU sum of the real-space gathers over all operator calls
        double recip_cpu_ms = 0.0;    ///< CPU sum of the reciprocal-space passes over all operator calls
        double apply_wall_ms = 0.0;   ///< wall of all operator calls
        double precond_ms = 0.0;      ///< wall: preconditioner set-up and applications
        int applies = 0;              ///< operator calls (iterations + start residual)
    };
    const PeriodicSolveProfile& lastPeriodicProfile() const { return m_periodic_profile; }

    /// WP-S3 (May 2026): effective Coulomb-matrix cutoff used by the
    /// sparsification (override wins, otherwise the ConfigManager value).
    double getEEQDistanceCutoffEffective() const {
        if (m_eeq_distance_cutoff_override >= 0.0)
            return m_eeq_distance_cutoff_override;
        return (m_eeq_distance_cutoff_base >= 0.0) ? m_eeq_distance_cutoff_base
                                                   : m_config.get<double>("eeq_distance_cutoff", 0.0);
    }

    bool m_rec_p1_def = false;     ///< rev_react_p1_definite (Nov 2026)

    /**
     * @brief rev_frag_soft_charge (Claude Generated, Nov 20, 2026): soft fragment constraint of the Phase-2 solve
     *
     * With L set (nfrag x nfrag weighted Laplacian of the fragment contacts, conductances c_AB in e^2/Eh) the next
     * calculateFinalCharges() solves the KKT system [[A, C^T], [C, -L]] [q; lambda] = [chi; Q] instead of the
     * integer-constrained one: the minimum of 1/2 q^T A q - chi^T q + sum_AB t_AB^2 / (2 c_AB) subject to
     * C q - B t = Q (B the contact incidence matrix), t = c (lambda_A - lambda_B). Dense LU of size N + nfrag; on the thin path (projected PCG resolved) the equivalent component form of Phase2HookOperator (Q48).
     * The pointer is read once per solve; the caller clears it. nullptr = the ordinary solve (bit-identical).
     */
    /// Q48 (Dec 19, 2026): contacts instead of the dense nfrag x nfrag Laplacian; the dense KKT path builds L from them
    /// in the order given (the former GFNFF build order), the thin path forms the components.
    struct FragSoftContact {
        int a = 0, b = 0;   ///< fragments (0-based)
        double c = 0.0;     ///< conductance c_AB (e^2/Eh)
    };
    void setFragSoftCoupling(const std::vector<FragSoftContact>* contacts, int nfrag)
    {
        m_frag_soft_contacts = contacts;
        m_frag_soft_nfrag = contacts ? nfrag : 0;
        m_frag_soft_solved = false;
    }
    bool fragSoftSolved() const { return m_frag_soft_solved; }
    const Vector& fragSoftLambda() const { return m_frag_soft_lambda; }
    bool m_p1_indef_seen = false;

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
    const std::vector<FragSoftContact>* m_frag_soft_contacts = nullptr;   ///< rev_frag_soft_charge contacts (nullptr = off)
    int m_frag_soft_nfrag = 0;                                            ///< fragment count the contacts refer to
    Vector m_frag_soft_lambda;               ///< fragment multipliers of the last soft solve (Eh/e)
    bool m_frag_soft_solved = false;         ///< the last Phase-2 solve used m_frag_soft_L

    /// rev-gfnff stage 2: solve (B^T A B + K) p = -B^T (A q0 - chi) and return q = q0 + B p
    Vector solveSplitChargeSystem(const MatrixCRef& A_nn, const Vector& chi, int natoms, SqeContext& ctx) const;
    /**
     * @brief Q48 (Claude Generated, Dec 19, 2026): the same split-charge solve without a stored matrix.
     *
     * A enters only through products (applyA) and single elements (elemA); the pair system (B^T A B + K + B^T C_f B) p
     * = rhs is solved by Jacobi-preconditioned CG from p = 0 (rhs lies in the range of the singular cycle space, so CG
     * stays in it and q = q0 + B p equals the dense ridge + refinement solution within the tolerance). ok = false when
     * the CG did not reach |r| <= eeq_ppcg_tol (|rhs| + 1); the caller then takes the dense solve.
     */
    Vector solveSplitChargeSystemOp(const std::function<void(const Vector&, Vector&)>& applyA,
                                    const std::function<double(int, int)>& elemA, const Vector& chi, int natoms,
                                    SqeContext& ctx, bool& ok) const;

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
        const std::vector<bool>& is_amide = {},
        const std::optional<TopologyInput>& topology = std::nullopt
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

    /// Claude Generated (Dec 2026): bond graph and one-row Dijkstra of the topological distances,
    /// shared by computeTopologicalDistancesSparse and the row-wise Phase-1 matrix build
    /// (definitions and arithmetic notes in eeq_solver.cpp).
    struct TopoGraphEdge { int to; float weight; };
    using TopoGraph = std::vector<std::vector<TopoGraphEdge>>;
    using TopoDijkstraQueue = std::priority_queue<std::pair<float, int>, std::vector<std::pair<float, int>>,
                                                  std::greater<std::pair<float, int>>>;
    /// Undirected graph, float32 weights r_cov(i) + r_cov(j) in Angstrom.
    static TopoGraph buildTopologicalGraph(const std::vector<int>& atoms, const TopologyInput& topology);
    /// float32 path lengths from src into dist[0..N) (RABD_CUTOFF where unreached); pq must be empty.
    static void topologicalDistanceRow(int src, const TopoGraph& adj, float* dist, TopoDijkstraQueue& pq);
    /// Cutoff at TDIST_THR and scaling RFGOED1 * d / autoaa (Bohr) of one path length.
    static double topologicalDistanceToBohr(float rij);
    /// Verbosity-3 dump of the first five rows (stderr).
    static void printTopologicalDistanceHead(const TopoGraph& adj, int natoms);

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
     * @param check_definite sparse-Cholesky check of G (serial, O(build)); the CPU PPCG passes false
     *                      and relies on its CG guards (Claude Generated, Oct 2026)
     * @param clamp_mode    0 = off, 1 = clamp the row sums once when the check of G (check_definite) or the
     *                      factorisation of S = C G C^T fails and retry, 2 = clamp at once (Claude Generated,
     *                      Dec 2026; the CPU PPCG and the GPU host build pass 1, or 2 after one repair)
     * @return always non-null; ->ok tells whether it may be used
     * Claude Generated (Oct 2026). Result is bit-identical for any thread count.
     */
    static std::shared_ptr<LocalInversePreconditioner> buildLocalInverse(
        const Matrix& geometry_bohr, const std::vector<int>& frag, int nfrag,
        const std::function<void(const std::vector<int>& idx, double* out)>& fill_block,
        double radius_bohr, double ext_bohr, CxxThreadPool* pool, int num_threads,
        bool want_dense_S_inverse = false, bool check_definite = true, int clamp_mode = 0);

    long localInverseRuntimeFallbacks() const { return m_localinv_runtime_fallbacks; }

    /**
     * @brief Phase timings of the last non-periodic Phase-2 solve (calculateFinalCharges).
     *
     * Claude Generated (Dec 2026, large-system profiling): filled only while the CurcumaLogger
     * verbosity is >= 3 at the start of calculateFinalCharges (no clock reads otherwise). Timing
     * only: no value of the solve depends on it. All times wall clock in ms.
     */
    struct Phase2Profile {
        bool valid = false;
        int natoms = 0, nfrag = 0;
        double corrections_ms = 0.0;     ///< dxi, dgam, pi/amide detection, chi/gam vectors
        double srab_ms = 0.0;            ///< distance buffer: own build, or too-close scan of the external one
        bool external_srab = false;      ///< true: GFNFF::m_shared_srab was read in place
        double matrix_ms = 0.0;          ///< N x N Coulomb block (tiled build, or copy from the off-diagonal cache)
        bool matrix_from_cache = false;  ///< off-diagonal cache hit (eeq_matrix_rebuild_eps > 0)
        double matrix_cache_store_ms = 0.0; ///< snapshot of the N x N block into the cache
        double constraints_rhs_ms = 0.0; ///< constraint rows/columns (zeroing + 1.0 entries unless deferred), atom->fragment map, RHS
        bool constraints_deferred = false;
        double dispatch_ms = 0.0;        ///< dispatchSolve() total (the linear solve)
        double plausibility_ms = 0.0;    ///< NaN check and the two q^T A q forms of the plausibility test
        double total_ms = 0.0;           ///< whole calculateFinalCharges call
        // Projected PCG internals (only when the solve ran through solveWithProjectedPCG)
        bool ppcg = false;
        double ppcg_total_ms = 0.0;      ///< solveWithProjectedPCG() total
        double ppcg_setup_ms = 0.0;      ///< fragment map, Jacobi diagonal, matvec scratch
        double localinv_ms = 0.0;        ///< rebuild test + build of the local-inverse preconditioner
        bool localinv_rebuilt = false;
        double matvec_ms = 0.0;          ///< all dense matvecs (incl. start residual and true-residual check)
        int n_matvec = 0;
        double project_ms = 0.0;         ///< fragment-mean projections
        double precond_ms = 0.0;         ///< preconditioner applications
        int n_precond = 0;
        int iters = 0, iters_discarded = 0;
        size_t matvec_scratch_bytes = 0; ///< transient mv_tpart + mv_own of this call
    };
    const Phase2Profile& lastPhase2Profile() const { return m_p2prof; }

    /**
     * @brief Sizes of the large buffers the solver holds (bytes), for the verbosity-3 memory balance.
     * Claude Generated (Dec 2026). Reports capacities/allocations, not touched pages.
     */
    std::vector<std::pair<std::string, size_t>> memoryReport() const;

private:
    mutable Phase2Profile m_p2prof;   ///< see lastPhase2Profile() (Claude Generated, Dec 2026)
    mutable bool m_p2prof_on = false; ///< verbosity >= 3 at the start of the current calculateFinalCharges
    mutable bool m_phase2_distances_written = false; ///< own distance buffer was ever filled (else only reserved)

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
    double m_eeq_distance_cutoff_base = -1.0;      ///< LG0a (Dec 2026): GFNFF::cutoffs() value, -1 = config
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
    std::vector<std::pair<int, int>> m_scaled_pairs;  ///< coulomb_14_oo_scale pairs (setScaledPairs), empty = reference
    double m_scaled_pair_factor = 1.0;                ///< their factor in the Phase-2 matrix
    EEQPhase2Reg::Settings m_p2reg;                   ///< eeq_phase2_reg (Dec 4, 2026), disabled = reference
    int m_p2reg_npairs = 0;                           ///< regularised pairs of the last Phase-2 solve
    /**
     * @brief Q48 (Claude Generated, Dec 19, 2026): the revgfnff hooks of the Phase-2 matrix as a correction operator H
     * of the projected PCG on the thin (packed / matrix-free) path, docs/REV_GFNFF_Q48_THIN_EEQ_2026-12-19.md.
     *
     * The solved system is (A + H) q + D^T t = b, D q = Q_D with A the plain EEQ block (stored packed, FP32, dense or
     * not at all) and
     *  - pair part: H_ij for listed pairs and H_ii (coulomb_14_oo_scale: (s - 1) A_ij; eeq_phase2_reg: -lambda_ij on
     *    the pair, +lambda_ij on both diagonals), O(number of pairs) memory;
     *  - soft part (rev_frag_soft_charge): C^T L_c^+ C per connected contact component c of the fragment graph. The
     *    KKT system [[A, C^T], [C, -L]] [q; lambda] = [chi; Q] is exactly this one with the constraint groups D =
     *    components (the Laplacian conserves the total of a component) and b = chi + C^T L^+ Q; lambda_f =
     *    (L^+ (C q - Q))_f + t_comp(f). O(sum k_c^2) memory (k_c fragments in component c).
     */
    struct Phase2HookOperator {
        bool active = false;
        std::vector<double> diag;                              ///< H_ii (empty = none)
        std::vector<std::vector<std::pair<int, double>>> nb;   ///< per atom (j, H_ij), j != i, symmetric (empty = none)
        bool soft = false;
        std::vector<int> atom_frag;                            ///< soft: fragment of each atom (0-based, -1 none)
        std::vector<int> frag_comp;                            ///< soft: component of a fragment with a contact, else -1
        std::vector<int> frag_local;                           ///< soft: position of the fragment inside its component
        std::vector<std::vector<int>> comp_frags;              ///< soft: fragments of each component
        std::vector<Matrix> comp_Lp;                           ///< soft: L_c^+ (pseudo-inverse of the component Laplacian)
        void clear() { *this = Phase2HookOperator(); }
        /// y += H x
        void apply(const Vector& x, Vector& y) const;
        /// H_ij (i == j: diagonal), for the Jacobi diagonal and the local-inverse blocks
        double element(int i, int j) const;
        /// q^T H_pair q (pair part only: the dense path's plausibility forms contained it in A_nn, not the soft part)
        double pairQuad(const Vector& q) const;
        size_t bytes() const;
    };
    Phase2HookOperator m_p2hook;
    long m_thin_hook_fallbacks = 0;  ///< Q48: thin hook solves that took the dense path for one step
    const Phase2HookOperator* m_ppcg_hook = nullptr;  ///< Q48: set only around the thin hook solve of Phase 2
    /// Q48: replay list of the eeq_phase2_reg pairs (i, j, lambda) in the dense path's order, for the dense fallback
    std::vector<std::tuple<int, int, double>> m_p2reg_pairs;
    bool   m_dgam_pi_membership = false; ///< from dgam_pi_membership (default false = reference index cutoff)
    bool   m_ppcg_localinv = false;     ///< set from eeq_ppcg_precond in the constructor (default localinv)
    double m_localinv_radius = 8.0;     ///< eeq_localinv_radius_bohr (kept entries per row)
    double m_localinv_ext = 10.0;       ///< eeq_localinv_ext_bohr (block that is inverted)
    double m_localinv_rebuild = 1.0;    ///< eeq_localinv_rebuild_bohr (0 = rebuild every solve)
    size_t m_localinv_hook_sig = 0;     ///< Q48: signature of the hook operator the local inverse was built with
    std::shared_ptr<LocalInversePreconditioner> m_localinv;  ///< last build (also a failed one)
    const Matrix* m_ppcg_geometry = nullptr;  ///< Phase-2 geometry (Bohr) during dispatchSolve; null in Phase 1
    const std::vector<int>* m_ppcg_atom_frag = nullptr;  ///< Phase-2 atom -> fragment (0-based, -1 none) during dispatchSolve
    struct PackedUpperBlocks;                            // defined with the Phase-2 buffers below
    /// Claude Generated (Dec 2026, size-limit plan B5): Phase-1 matrix without N^2 storage. All pairs beyond the 12 A
    /// bond-path cutoff have the same distance R0 and, where erf(R0/sqrt(a_i+a_j)) = 1, the same element c = 1/R0, so
    /// A = c (J - I) + diag(d) + S with S sparse (near pairs, A_ij - c, both triangles in CSR).
    struct Phase1Sparse {
        double c = 0.0;                 ///< element of a far pair
        std::vector<double> diag;       ///< A_ii
        std::vector<size_t> rowptr;     ///< CSR of S
        std::vector<int> col;
        std::vector<double> val;
    };
    const Phase1Sparse* m_ppcg_sparse = nullptr;         ///< set by the Phase-1 caller during dispatchSolve
    const PackedUpperBlocks* m_ppcg_packed = nullptr;    ///< Dec 2026 (H5): packed A_nn for the projected PCG (Phase 2), else null
    /// Claude Generated (Dec 2026, P2-1): m_ppcg_packed holds the Phase-1 matrix; the CG product then uses the dense
    /// tile kernels on views into the block rows (bitwise the product with the full matrix), not ppcgRowFused.
    bool m_ppcg_packed_tiles = false;
    /// P2-1: set by the Phase-1 caller; expands its packed matrix into the full augmented A that dispatchSolve
    /// received, before a direct-solver fallback (Phase 2 expands m_phase2_packed with expandPackedPhase2 instead).
    std::function<void()> m_packed_fallback_expand;
    CxxThreadPool* m_ppcg_pool = nullptr;     ///< pool for the parallel build (dispatchSolve)
    /// Claude Generated (Oct 2026): Phase-2 matrix whose constraint block was not written because the
    /// projected PCG does not read it; filled by fillDeferredConstraintBlock before a direct-solver fallback.
    mutable Matrix* m_deferred_constraint_A = nullptr;
    void fillDeferredConstraintBlock(int natoms, int nfrag) const;
    int    m_ppcg_threads = 1;
    long   m_localinv_builds = 0;            ///< successful builds
    long   m_localinv_build_failures = 0;    ///< builds rejected (G or S not positive definite)
    long   m_localinv_runtime_fallbacks = 0; ///< solves restarted with Jacobi (rz <= 0 or pAp <= 0)
    bool   m_localinv_clamp = true;          ///< eeq_localinv_clamp: repair a rejected G by the row-sum clamp (Dec 2026)
    bool   m_localinv_clamp_sticky = false;  ///< a clamp was needed once: later builds are clamped at once
    long   m_localinv_clamps = 0;            ///< builds or solves repaired by the clamp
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

    // Claude Generated (Dec 2026, H8): the same extrapolation for the start vector of the Phase-2 projected PCG
    // (CPU). With eeq_extrapolation none nothing below is read or written (start = m_ppcg_last_q as before).
    // History: converged Phase-2 charges, newest first; cleared by any Phase-1 ppcg solve, invalidateMatrixCache(),
    // a change of N/nfrag/fragment map, a jump above eeq_extrapolation_max_step_bohr, an irregular step and a solve
    // that needed more than 2 iterations above the previous one. See docs/GFNFF_EEQ_WARMSTART_2026-12-16.md.
    std::deque<Vector> m_ppcg_q_hist;            ///< H8: converged Phase-2 charges, front = newest
    Matrix m_ppcg_hist_geom;                     ///< H8: geometry (Bohr) of m_ppcg_q_hist.front()
    std::vector<int> m_ppcg_hist_frag;           ///< H8: atom -> fragment map of the history
    double m_ppcg_hist_step = 0.0;               ///< H8: |x_n - x_(n-1)| (Frobenius, Bohr) of the newest step, 0 = none
    int m_ppcg_hist_last_iters = -1;             ///< H8: iterations of the previous Phase-2 solve (-1 = none)
    double m_eeq_extrap_max_step = 0.5;          ///< H8: eeq_extrapolation_max_step_bohr
    long m_ppcg_extrap_count = 0;                ///< H8: Phase-2 ppcg solves started from an extrapolation
    long m_ppcg_extrap_resets = 0;               ///< H8: history resets by a guard
    /// H8: drop the Phase-2 start-vector history (no effect on the default start).
    /// H8: extrapolated Phase-2 start vector from m_ppcg_q_hist for geometry X (Bohr) and fragment map frag, or an
    /// empty vector (too little history or a guard fired; the guards clear the history). step returns
    /// |X - newest history geometry| (Frobenius, Bohr, 0 without history), reason a short tag for the diagnostic line.
    Vector ppcgExtrapolatedStart(const Matrix& X, const std::vector<int>& frag, double& step, const char*& reason);
    void clearPpcgHistory() { m_ppcg_q_hist.clear(); m_ppcg_hist_geom.resize(0, 0); m_ppcg_hist_frag.clear(); m_ppcg_hist_step = 0.0; m_ppcg_hist_last_iters = -1; }

public:
    /// H8 (Dec 2026): Phase-2 ppcg solves whose start vector came from eeq_extrapolation (test hook).
    long ppcgExtrapolationCount() const { return m_ppcg_extrap_count; }
    /// H8 (Dec 2026): history resets by a guard (jump, irregular step, system change, slower solve).
    long ppcgExtrapolationResets() const { return m_ppcg_extrap_resets; }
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
    mutable Eigen::VectorXd m_phase2_distances;  ///< packed lower-triangular distance buffer (allocated on demand, Dec 2026)
    mutable Matrix m_phase2_A;           ///< (N+nfrag)×(N+nfrag) augmented matrix buffer (empty while m_phase2_packed holds A_nn)
    mutable Vector m_phase2_rhs;         ///< (N+nfrag) RHS vector buffer

    /**
     * @brief Upper block-row storage of the symmetric N x N Phase-2 Coulomb block (Claude Generated, Dec 2026, H5).
     *
     * Block row I (rows I*block .. I*block+block-1) keeps the columns j >= I*block, row-major with stride
     * stride[I]: element (i, j) is data[off[I] + (i - I*block)*stride[I] + (j - I*block)]. This is everything
     * the projected PCG reads (matvec tiles J >= I, diagonal, local-inverse blocks read as (min, max)) and
     * the tiled plausibility pass, about half the full matrix. stride and off are chosen so that every
     * element has the same address modulo 64 bytes as in the full (N+nfrag)-wide matrix (the BLAS kernels
     * then see the same alignment). Only on the projected-PCG path (see EEQSolver::phase2PackedUsable);
     * a direct-solver fallback expands it into m_phase2_A first (expandPackedPhase2).
     */
    struct PackedUpperBlocks {
        int n = 0;                       ///< atoms
        int block = 64;                  ///< rows per block row (= ppcg matvec tile = matrix build tile)
        bool active = false;             ///< data holds the current A_nn
        std::vector<size_t> off;         ///< per block row: index of element (I*block, I*block)
        std::vector<size_t> stride;      ///< per block row: row stride (doubles)
        Eigen::VectorXd data;            ///< 64-byte aligned (Eigen allocator)
        /// Claude Generated (Dec 2026, C1): -gfnff.eeq_fp32 keeps the same layout in FP32 (fdata, element (i, j) at
        /// the same index as in data); data is then empty. Entries are formed in FP64 and rounded once.
        bool fp32 = false;
        Eigen::VectorXf fdata;
        const float* rowf(int i) const { const int I = i / block; return fdata.data() + off[I] + static_cast<size_t>(i - I * block) * stride[I] - static_cast<size_t>(I) * block; }
        float* rowf(int i) { const int I = i / block; return fdata.data() + off[I] + static_cast<size_t>(i - I * block) * stride[I] - static_cast<size_t>(I) * block; }
        /// A(i, j) of the FP32 matrix as double (read from the stored upper side).
        double atf(int i, int j) const { return static_cast<double>(i <= j ? rowf(i)[j] : rowf(j)[i]); }
        /// Pointer p with p[j] = A(i, j) for j >= (i / block) * block.
        const double* row(int i) const { const int I = i / block; return data.data() + off[I] + static_cast<size_t>(i - I * block) * stride[I] - static_cast<size_t>(I) * block; }
        double* row(int i) { const int I = i / block; return data.data() + off[I] + static_cast<size_t>(i - I * block) * stride[I] - static_cast<size_t>(I) * block; }
        /// A(i, j) of the symmetric matrix (read from the stored upper side).
        double at(int i, int j) const { return i <= j ? row(i)[j] : row(j)[i]; }
        /// Lay out for n atoms; ld = width of the full augmented matrix (alignment reference). Allocates only on size change.
        /// use_fp32 (C1): allocate fdata instead of data.
        void layout(int n_atoms, int ld, bool use_fp32 = false);
    };
    /// Claude Generated (Dec 2026, C1): inputs of the matrix-free FP64 product with the Phase-2 matrix (-gfnff.eeq_fp32),
    /// set by calculateFinalCharges around dispatchSolve; the elements are formed by the statements of the matrix build.
    struct Phase2FreeInputs {
        const Matrix* geometry = nullptr;   ///< Bohr, N x 3 row-major
        const double* alpha = nullptr;      ///< alpha_corrected
        const double* gam = nullptr;        ///< gam_corrected
        double cutoff_sq = 0.0;             ///< EEQ_CUTOFF_SQ of the build (0 = none)
        bool farfield = true;               ///< farfield_shortcut
    };
    Phase2FreeInputs m_fp32_free_in;
    bool   m_eeq_fp32 = false;              ///< C1: -gfnff.eeq_fp32 (default false)
    int    m_fp32_variant = 2;              ///< -gfnff.dev_eeq_fp32_variant 1 | 2 | 3 (measurement switch)
    double m_fp32_rho = 1e-3;               ///< -gfnff.dev_eeq_fp32_rho (variant 2 round end)
    int    m_fp32_max_free = 1;             ///< -gfnff.dev_eeq_fp32_maxfree (0 = no cap)
    long   m_fp32_free_matvecs = 0;         ///< matrix-free FP64 products, all solves
    double m_fp32_free_ms = 0.0;            ///< their wall time
    /// Claude Generated (Dec 2026, C2-2): -gfnff.eeq_matrix_free (default false). On the projected-PCG path the
    /// Phase-2 matrix is not stored at all (neither FP64 nor FP32): every CG product, the Jacobi diagonal, the
    /// local-inverse blocks and the plausibility quadratic forms form the elements from m_fp32_free_in. Wins over
    /// m_eeq_fp32. A direct-solver fallback forms the full (N+nfrag)^2 FP64 matrix once (expandPackedPhase2).
    bool   m_eeq_matrix_free = false;
    mutable bool m_phase2_free_active = false;  ///< C2-2: the current Phase-2 solve has no stored matrix
    mutable long m_free_fallbacks = 0;          ///< C2-2: direct-solver fallbacks that formed the full matrix
    bool   m_matrix_free_skip_reported = false; ///< C2-2: "not used on this path" printed once
    /// C2-2: q1^T A q1 and q2^T A q2 of the Phase-2 atom block, elements formed on the fly (plausibility test only).
    void phase2FreeQuadForms(const Matrix& geometry_bohr, const double* alpha, const double* gam, double cutoff_sq,
                             bool farfield, const double* q1, const double* q2, int natoms, CxxThreadPool* pool,
                             int num_threads, double& quad1, double& quad2) const;
    /// C1: FP64 element (i, j), i != j, of the Phase-2 matrix by the build's statements (inline distances).
    double phase2OffdiagFree(int i, int j) const;
    mutable PackedUpperBlocks m_phase2_packed;
    /// Claude Generated (Dec 2026, H5): copy the packed A_nn into a full m_phase2_A (both triangles) and fill the
    /// deferred constraint block, for a direct-solver fallback after a failed projected PCG; frees the packed data.
    void expandPackedPhase2(int natoms, int nfrag) const;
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
    mutable bool m_inline_distances = false;          ///< Dec 2026 (H4): r_ij computed in the Phase-2 build, see setInlineDistances()
    mutable bool m_inline_plain = false;              ///< Dec 2026 (P2-2): inline r_ij with the own buffer's rounding (set-up)

    /// WP5 (June 2026): implicit-solvation reaction-field Born matrix (nat×nat),
    /// added to the EEQ matrix in calculateFinalCharges. nullptr = gas phase.
    /// Column-major to match ALPBSolvation::bornMatrix(); symmetric, so the storage
    /// order vs the row-major augmented EEQ matrix is irrelevant.
    const Eigen::MatrixXd* m_reaction_field = nullptr;

    // ===== Periodic EEQ (B3, Nov 2026), see setPeriodicEwald() =====
    std::unique_ptr<curcuma::ewald::EwaldSum> m_ewald;  ///< Ewald sum of the cell; nullptr = non-periodic matrix
    PBCUtils::CellGeometry m_ewald_cell;                ///< the cell m_ewald was built for (any shape, Dec 2026)
    int    m_ewald_dense_max = 1000;                    ///< `auto`: dense up to this many atoms, matrix-free CG above
    bool   m_periodic_ppcg_warned = false;              ///< the ppcg -> pcg redirection is reported once
    Vector m_periodic_last_q;                           ///< warm start of the matrix-free CG
    int    m_periodic_iters = 0;                        ///< CG iterations of the last periodic solve (0 = dense)
    double m_periodic_solve_ms = 0.0;                   ///< wall time of the last periodic solve (matrix/operator build + solve)
    std::string m_periodic_path;                        ///< "dense cholesky", "matrix-free pcg", ...
    PeriodicSolveProfile m_periodic_profile;            ///< P1: time split of the last matrix-free solve
    std::shared_ptr<curcuma::ewald::EwaldGeometryCache> m_ewald_cache; ///< P1: shared with the workspace (else private)
    curcuma::ewald::PmeHostOps* m_pme_host = nullptr;         ///< host PME of the owning GFNFF, not owned
    curcuma::ewald::EwaldDeviceOps* m_ewald_device = nullptr; ///< A2/S3b: device operator (CUDA hybrid), not owned
    bool m_periodic_last_on_device = false;             ///< A2/S3b: the last pcg solve used m_ewald_device
    size_t m_ewald_kernel_cap = size_t(1024) << 20;     ///< P1: cap of the stored real-space kernel (bytes)
    std::string m_ewald_precond = "block";              ///< P1: eeq_ewald_precond (block | jacobi)
    int    m_ewald_precond_block = 32;                  ///< P1: eeq_ewald_precond_block, largest dense block (atoms)
    std::deque<Vector> m_periodic_q_hist;               ///< P1: converged periodic charges, newest first (eeq_ewald_extrapolation)
    double m_ewald_tol = 1e-9;                          ///< P1: eeq_ewald_tol (relative residual of the periodic pcg)
    std::string m_ewald_extrapolation = "aspc";         ///< P1: eeq_ewald_extrapolation (none | aspc | gauss)
    int    m_ewald_extrap_order = 1;                    ///< P1: eeq_ewald_extrapolation_order
    std::optional<EEQSolveMethod> m_method_override;    ///< dispatchSolve uses this instead of resolveMethod() when set
    std::string m_solver_line_suffix;                   ///< appended to the verbosity-1 solver line (periodic path)
    /// Phase-2 solve with the periodic Ewald matrix (dense or matrix-free); the arguments are the Phase-2
    /// inputs calculateFinalCharges prepared (chi without the CNF term, gam, alpeeq, amide-H flags).
    Vector calculateFinalChargesPeriodic(const std::vector<int>& atoms, const Matrix& geometry_bohr, int total_charge,
        const Vector& topology_charges, const Vector& cn, const std::optional<TopologyInput>& topology,
        const Vector& chi_corrected, const Vector& gam_corrected, const Vector& alpha_corrected,
        const std::vector<bool>& is_amide_h, CxxThreadPool* pool, int num_threads);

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
    /// packed (Dec 2026, H5): A_nn goes into m_phase2_packed and the full m_phase2_A is released.
    /// matrix_free (Dec 2026, C2-2): neither A_nn nor the packed storage is kept, only the right-hand side.
    void ensurePhase2Buffers(int natoms, int nfrag, bool packed = false, bool matrix_free = false) const {
        if (matrix_free) {
            if (m_phase2_rhs.size() != natoms + nfrag) m_phase2_rhs.resize(natoms + nfrag);
            if (m_phase2_A.size() > 0) m_phase2_A.resize(0, 0);
            m_phase2_buf_natoms = m_phase2_buf_nfrag = -1;   // a later full-matrix call reallocates
            if (m_phase2_packed.data.size() > 0) Eigen::VectorXd().swap(m_phase2_packed.data);
            if (m_phase2_packed.fdata.size() > 0) Eigen::VectorXf().swap(m_phase2_packed.fdata);
            m_phase2_packed.n = 0;
            m_phase2_packed.fp32 = false;
            m_phase2_packed.active = false;
            return;
        }
        if (packed) {
            if (m_phase2_rhs.size() != natoms + nfrag) m_phase2_rhs.resize(natoms + nfrag);
            if (m_phase2_A.size() > 0) m_phase2_A.resize(0, 0);
            m_phase2_buf_natoms = m_phase2_buf_nfrag = -1;   // a later full-matrix call reallocates
            m_phase2_packed.layout(natoms, natoms + nfrag, m_eeq_fp32);
            return;
        }
        if (m_phase2_packed.data.size() > 0) {
            Eigen::VectorXd().swap(m_phase2_packed.data);
            m_phase2_packed.n = 0;
        }
        if (m_phase2_packed.fdata.size() > 0) {   // C1 (Dec 2026)
            Eigen::VectorXf().swap(m_phase2_packed.fdata);
            m_phase2_packed.n = 0;
        }
        m_phase2_packed.active = false;
        if (natoms != m_phase2_buf_natoms || nfrag != m_phase2_buf_nfrag) {
            int m = natoms + nfrag;
            // Dec 2026: m_phase2_distances is no longer sized here; calculateFinalCharges allocates
            // it only on the path that writes it (no external distances), see releaseOwnDistanceBuffer().
            m_phase2_A.resize(m, m);
            m_phase2_rhs.resize(m);
            m_phase2_buf_natoms = natoms;
            m_phase2_buf_nfrag = nfrag;
        }
    }
};

// ===== Parameter Definitions =====
// Claude Generated (Oct 2026): the PARAMs of this solver live in the gfnff block of gfnff.h
// (category EEQ); the former registry module eeq_solver was merged into gfnff. EEQSolver still
// reads the JSON scope "eeq_solver" (ConfigManager("eeq_solver", ...)), and
// ParameterRegistry::canonicalModule() answers registry lookups by that name from gfnff, so
// defaults, aliases and the dotted -eeq_solver.<name> spelling are unchanged.
