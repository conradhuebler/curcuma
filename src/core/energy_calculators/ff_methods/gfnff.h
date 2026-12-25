/*
 * <GFN-FF Implementation for Curcuma>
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
 * GFN-FF (Geometry, Frequency, Noncovalent - Force Field) is a fully
 * automated, quantum chemistry-based force field for the accurate
 * description of structures and dynamics of large molecular systems.
 */

#pragma once

#include "src/core/units.h"
#include "json.hpp"
#include <map>  // rev-gfnff per-element overrides (Sep 2026)
#include "src/core/config_manager.h"
#include "src/core/parameter_macros.h"
#include "src/core/energy_calculators/ff_methods/forcefield.h"

#include "src/core/energy_calculators/ff_methods/ff_workspace.h"  // Claude Generated (Mar 2026): Unified workspace
#include "src/tools/cell_geometry.h"  // PBCUtils::CellGeometry, skewed cells (Dec 2026)
#include "src/core/energy_calculators/ff_methods/eeq_solver.h"  // EEQ charge calculation (Dec 2025 - Phase 3)
#include "src/core/energy_calculators/ff_methods/gfnff_cutoffs.h"  // Claude Generated (Dec 2026, LG0a): one cutoff set
#include "src/core/energy_calculators/ff_methods/huckel_solver.h"  // Full Hückel calculation (Jan 2026 - Phase 1)
#include "src/core/energy_calculators/ff_methods/gfnff_param_tables.h"  // Claude Generated (Sep 2026): runtime parameter tables (rev-gfnff WP1a)
#include "src/core/energy_calculators/dispersion/d4param_generator.h"  // Claude Generated (Feb 15, 2026): D4 for dc6dcn gradient
#include "src/core/energy_calculators/ff_methods/alpb_solvation.h"  // Claude Generated (Mar 2026): ALPB solvation
#include "src/core/global.h"
#include "src/core/functional_groups.h"
#include "src/core/periodic_table.h"
#include <functional>
#include <algorithm>
#include <functional>
#include <tuple>
#include <utility>
#include <limits>
#include <optional>
#include <vector>
#include <memory>
#include <set>
#include <sstream>  // Q12b: react_contact_window_pair_skip parser
#include <cctype>
#include <stdexcept>

using json = nlohmann::json;

/**
 * @brief GFN-FF Implementation as Standalone Force Field
 *
 * GFN-FF combines quantum chemical accuracy with force field efficiency.
 * It provides:
 * - Automatic parametrization based on extended tight-binding (xTB)
 * - Accurate treatment of non-covalent interactions
 * - Gradients for geometry optimization and dynamics
 * - Coverage of the periodic table up to Z=86
 *
 * References:
 * - Spicher, S.; Grimme, S. "Robust Atomistic Modeling of Materials,
 *   Organometallic, and Biochemical Systems" Angew. Chem. Int. Ed. 59, 15665 (2020)
 *
 * Note: GFNFF is semantically a force field, not a quantum method.
 * It was previously inheriting from QMInterface but has been refactored
 * to standalone class for semantic correctness (Phase 2, November 2025).
 */

/**
 * @brief Triangular indexing function for symmetric matrices
 *
 * Claude Generated (January 10, 2026) - Port from Fortran gfnff_helpers.f90:416-423
 * Converts atom pair (i,j) to linear index for upper-triangular storage
 *
 * @param i First atom index (0-based)
 * @param j Second atom index (0-based)
 * @return Linear index in triangular array
 *
 * Formula (C++ 0-based): lin = min(i,j) + max(i,j)*(max(i,j)+1)/2
 */
inline std::int64_t lin(int i, int j) {
    // Claude Generated (Dec 2026): 64-bit result; imax*(imax+1) overflowed int for imax > 46340.
    const std::int64_t imax = std::max(i, j);
    const std::int64_t imin = std::min(i, j);
    return imin + imax * (imax + 1) / 2;
}

/**
 * @brief Sparse N x N integer table for short-range topological pair data
 *
 * Claude Generated (Sep 2026). Holds the topological pair tables of GFN-FF (the
 * reference's topo%bpair and curcuma's BFS bond-count distance) which are only
 * informative for pairs a few bonds apart: every other off-diagonal entry has one
 * and the same "far" value. Storing only the near pairs makes both tables
 * O(N * k) instead of O(N^2) (two dense tables were ~1.7 GB at N = 14640).
 *
 * Row i holds (j, value) sorted by ascending j, so iterating a row visits the
 * partners in the same order a dense `for (j ...)` loop would.
 */
struct SparseTopoTable {
    int n = 0;
    int diag_value = 0;       ///< value for i == j
    int default_value = 0;    ///< value for every pair not stored in a row
    std::vector<std::vector<std::pair<int, int>>> rows;

    void reset(int size, int diag, int far)
    {
        n = size;
        diag_value = diag;
        default_value = far;
        rows.assign(size, {});
    }

    bool empty() const { return n == 0; }

    /// Value of pair (i, j); binary search in row i (rows hold a few dozen entries).
    int get(int i, int j) const
    {
        if (i == j) return diag_value;
        const auto& r = rows[i];
        auto it = std::lower_bound(r.begin(), r.end(), j,
            [](const std::pair<int, int>& e, int key) { return e.first < key; });
        return (it != r.end() && it->first == j) ? it->second : default_value;
    }

    const std::vector<std::pair<int, int>>& row(int i) const { return rows[i]; }

    /// Number of stored (off-diagonal, non-default) entries, both directions counted.
    size_t storedEntries() const
    {
        size_t s = 0;
        for (const auto& r : rows) s += r.size();
        return s;
    }
};

/**
 * @brief Check if an atom is classified as a metal
 *
 * Claude Generated (January 2026) - Phase 4: Metal scaling
 * Reference: gfnff_method.cpp:4382-4386
 *
 * @param atomic_number Atomic number (Z)
 * @return true if atom is a transition metal or lanthanide/actinide
 *
 * Metal classification: Transition metals (Sc-Zn, Y-Cd, La-Hg) + Lanthanides/Actinides
 */
inline bool isMetalAtom(int atomic_number) {
    return (atomic_number >= 21 && atomic_number <= 30) ||   // Sc-Zn
           (atomic_number >= 39 && atomic_number <= 48) ||   // Y-Cd
           (atomic_number >= 57 && atomic_number <= 80) ||   // La-Hg
           (atomic_number >= 89 && atomic_number <= 103);    // Ac-Lr
}

/**
 * @brief Unified GFN-FF energy + timing report (CPU and GPU paths share this format)
 *
 * Claude Generated (May 2026): Single source of truth for the verbosity-2 output that
 * was previously fragmented between forcefield.cpp (CPU) and gfnff_gpu_method.cpp (GPU).
 * Populated by the wrapper after the energy calculation, then printed by
 * printGFNFFEnergyReport() for a uniform user-facing display.
 *
 * Conventions:
 *   - All times in milliseconds. -1.0 means "not applicable for this path".
 *   - cpu_sum: sum of per-thread CPU time (NOT wall-clock). Wall-clock is in t_pool_wall.
 *   - gpu: GPU phase wall-clock (proxy for kernel time; kernels are async, no per-kernel CUDA events).
 */
struct GFNFFEnergyReport {
    // Energy components (Hartree)
    double bond = 0, angle = 0, dihedral = 0, inversion = 0, stors = 0;
    double dispersion = 0, bonded_rep = 0, nonbonded_rep = 0;
    double coulomb = 0, hbond = 0, xbond = 0, atm = 0, batm = 0;
    double over_coord = 0;   // rev-gfnff stage 1 (Sep 2026)
    double sqe_hardness = 0; // rev-gfnff stage 2 (Sep 2026)
    double disp_tail = 0;  ///< Nov 2026 (A3c): homogeneous D4 tail, printed only when non-zero (periodic cell)
    // Claude Generated (May 2026, HB-investigation): per-case HB diagnostic split.
    // hbond = case1 + case2 + case3 + case4. Counts compare against Fortran nhb1/nhb2.
    double hbond_case1 = 0, hbond_case2 = 0, hbond_case3 = 0, hbond_case4 = 0;
    int hbond_case1_count = 0, hbond_case2_count = 0, hbond_case3_count = 0, hbond_case4_count = 0;
    double hbond_coop = 0;  ///< hb_cooperativity part of hbond (Nov 2026); 0 with the switch off
    double hbcoop = 0;      ///< adjacent-H-bond cooperativity term, own component (Nov 2026, rev-gfnff)
    double hbq = 0;         ///< charge-assisted H-bond term for ionic donors/acceptors, own component (Nov 2026, rev-gfnff, opt-in)
    double ionq2 = 0;       ///< ion-pair contact term between oppositely charged fragments, own component (Nov 12, 2026, rev-gfnff, opt-in)
    double cation_ind = 0;  ///< cation-ligand induction part of coulomb (Nov 2026, rev_cation_induction_k, opt-in); 0 with the switch off
    double cation_wall = 0; ///< Born-Mayer cation-ligand wall, part of nonbonded_rep (Nov 2026, rev_cation_wall born); 0 with the switch off
    double eeq_reg = 0;     ///< Phase-2 EEQ short-contact regularisation, part of coulomb (Dec 2026, eeq_phase2_reg, opt-in); 0 with the switch off
    double total = 0;

    // Per-term timing: cpu_sum (across all threads), gpu (phase wall-clock); -1 = N/A
    struct TermTiming { double cpu_sum = -1.0, gpu = -1.0; };
    TermTiming t_bond, t_angle, t_dihedral, t_inversion, t_stors;
    TermTiming t_dispersion, t_bonded_rep, t_nonbonded_rep;
    TermTiming t_coulomb, t_hbond, t_xbond, t_atm, t_batm, t_hbcoop, t_hbq, t_ionq2;

    // Gradient
    double gradient_norm = -1.0;
    TermTiming t_gradient;

    // Phase summary — wall-clock per phase
    double t_wall = 0.0;          // total wall-clock of Calculation()
    int    n_cpu_threads = 1;
    double t_pool_wall = -1.0;    // wall-clock of thread pool (ForceField)
    double t_pool_cpu_sum = -1.0; // sum of all per-term CPU timings
    double t_cn_eeq_cpu = -1.0;   // CN + EEQ wall-clock (CPU serial)
    double t_hbxb = -1.0;         // HB/XB re-detection wall-clock
    double t_gradient_cpu = -1.0; // chain-rule gradient (CPU serial after pool)

    // GPU-only phase timings (-1 on CPU path)
    double t_gpu_cn = -1.0;       // GPU CN kernel phase wall-clock
    double t_cpu_eeq_gpu_path = -1.0; // CPU EEQ overlapping with GPU charge-indep kernels
    double t_gpu_phase2 = -1.0;   // Phase 2: Coulomb + DMA

    // One-time init costs (carried forward from param-gen phase so every
    // energy report shows the full story: setup + calculation)
    double t_topology = -1.0;  // ms, -1 if not measured / cached
    double t_param_gen = -1.0; // ms, -1 if not measured / cached
    double t_gpu_upload = -1.0; // ms, -1 on CPU path or if not measured

    bool is_gpu = false;
};

/**
 * @brief Print GFN-FF energy decomposition + timing breakdown at verbosity >= 2.
 *
 * Claude Generated (May 2026): Same format for CPU and GPU paths. Uses CurcumaLogger::result().
 */
void printGFNFFEnergyReport(const GFNFFEnergyReport& r);

/**
 * @brief One-time parameter generation profiling report (printed at verbosity >= 2)
 *
 * Claude Generated (May 2026): Captures timings for both topology construction
 * (`calculateTopologyInfo()`) and parameter generation (`generateGFNFFParameterSet()`).
 * On topology-cache hit, topology phase fields are 0 (skipped) but the table still
 * prints so the layout is stable.
 *
 * Future Phase B will fill `t_parallel_block_*` for OpenMP / CxxThreadPool comparison.
 */
struct GFNFFParamGenReport {
    enum Backend { Sequential, CxxThreadPool, OpenMPSections };
    Backend backend = Sequential;
    int n_threads = 1;
    int n_atoms = 0;
    bool topology_cached = false;     // true if .topo.json hit (most topo phases skipped)

    // Topology sub-phases (-1 = not measured this run)
    double t_distance_matrix    = -1;
    double t_cn_hyb_pi_rings    = -1;
    double t_eeq_phase1         = -1;
    double t_eeq_phase1_corr    = -1;
    double t_eeq_phase2         = -1;
    // A0 (Jul 2026): the old single `t_pi_bond_orders` bucket bracketed three
    // unrelated pieces of work, which made it useless for guiding optimisation.
    // Split into the ipis per-pi-system EEQ re-solves, the FT-HMO solve itself,
    // and the bond-type classification loop.
    double t_pi_charges_eeq     = -1;
    double t_huckel             = -1;
    double t_bond_types         = -1;
    double t_topo_distances     = -1;
    double t_topology_total     = -1;
    int    n_pi_systems         = -1;  // number of pi-systems (drives the two above)

    // Parameter generation phases — all measured in generateGFNFFParameterSet
    double t_bonds       = -1;
    double t_angles      = -1;
    double t_torsions    = -1;
    double t_inversions  = -1;
    double t_storsions   = -1;
    double t_coulomb     = -1;
    double t_repulsion   = -1;
    double t_dispersion  = -1;
    double t_batm        = -1;
    double t_hbxb        = -1;
    double t_crossref    = -1;

    // Parallel-block summary (cxxthreadpool path; -1 if sequential or backend=Sequential)
    double t_parallel_block_wall    = -1;
    double t_parallel_block_cpu_sum = -1;

    double t_param_gen_total = -1;
};

void printGFNFFParamGenReport(const GFNFFParamGenReport& r);

// P2b (Apr 2026): CN cutoff parameters — configurable via CLI
// Three modes:
//   cn_cutoff_bohr > 0: Neighbor-list mode (default 10.0 Bohr, fast O(N*k))
//   cn_cutoff_bohr = 0, cn_accuracy > 0: Fortran accuracy-based threshold (cnthr = 100 - log10(acc)*50)
//   cn_cutoff_bohr = 0, cn_accuracy = 0: Full O(N²) reference mode (no cutoff)
// FIX (Jul 23, 2026): default raised 6.0 -> 10.0 Bohr. The reference cnthr
// (gfnff_param.f90:551, accuracy=1) is 100 Bohr^2 = 10 Bohr; the old 6.0 Bohr was
// TIGHTER than the reference and truncated erf-CN contributions for heavy/metal atoms
// (large covalent radii push the erf transition past 6 Bohr). That gave a wrong
// dynamic-bond-r0 CN in the FFWorkspace energy path — e.g. PR23 (Ir complex) bond
// energy +1.63 kcal. At 10 Bohr the CN is converged and matches the reference; the SP
// bond energy is bit-identical to the legacy per-bond path (which used the full CN).
BEGIN_PARAMETER_DEFINITION(gfnff)
// ---- EEQ charges ----
// The PARAMs of the former registry module eeq_solver live here since Oct 2026 (EEQSolver is
// used by GFN-FF only). EEQSolver still reads the JSON scope "eeq_solver": -eeq_solver.<name>
// lands there and wins over -gfnff.<name>; the flat -<name> and -gfnff.<name> reach it through
// the gfnff scope (GFNFF::forwardEEQSolverParams, ConfigManager flat keys, fixEEQSolverChoice in
// method_factory.cpp, eeq_value() in gfnff_gpu_method_impl.h). ParameterRegistry::canonicalModule
// maps lookups by "eeq_solver" to this module.
PARAM(accuracy, String, "normal", "Accepted for compatibility, but no code reads it, so it has no effect. The tolerances are set by eeq_ppcg_tol, pcg_tolerance, cn_accuracy and hb_accuracy.", "EEQ", {},
        "enum=loose|normal|medium|high")
PARAM(allow_unconverged_charges, Bool, false, "A failed EEQ solve always falls back to Phase-1 or uniform charges; true reports this as a warning instead of an error. The GPU path ignores it.", "EEQ", {})
PARAM(skip_phase2, Bool, false, "Use the Phase-1 topology charges as final charges and skip the geometry-dependent Phase-2 EEQ solve. Faster, less accurate.", "EEQ", {})
PARAM(solve_method, String, "auto", "EEQ linear solver: auto, cholesky, ppcg, pcg, lu, ldlt or sytrf (batched is disabled: wrong energies). sytrf is the solve of the Fortran reference (dsytrf + dsytrs, uplo U, on the augmented matrix); auto never takes it. auto takes ppcg from eeq_ppcg_min_atoms and eeq_ppcg_min_nfrag on, else cholesky. See EEQ_SOLVER_CONTROL.md.", "EEQ", {})
PARAM(solve, String, "auto", "Older name of solve_method; a non-auto solve_method wins when both are given.", "EEQ", {})
PARAM(eeq_ppcg_min_atoms, Int, 500, "auto takes ppcg only from this many atoms on; smaller systems use the exact cholesky solve.", "EEQ", {})
PARAM(eeq_ppcg_min_nfrag, Int, 1, "auto takes ppcg only with at least this many fragments. 0: auto never takes it; solve_method ppcg still runs it.", "EEQ", {})
PARAM(eeq_ewald_dense_max_atoms, Int, 1000, "Periodic cell with coulomb_ewald: solve_method auto builds the dense Ewald EEQ matrix (cholesky) up to this many atoms (0 with pme, whose energy needs the matrix-free operator) and uses the matrix-free pcg (Jacobi, warm start) above. An explicit cholesky/lu/ldlt is always dense, pcg always matrix-free; ppcg is redirected to pcg, batched refused.", "EEQ", {})
PARAM(eeq_ewald_precond, String, "block", "Periodic cell, matrix-free pcg (P1): preconditioner. block = per fragment (cut into chunks of at most eeq_ewald_precond_block atoms) the inverse of the non-periodic Gaussian EEQ block erf(r/sqrt(alp_i+alp_j))/r at minimum-image distance; jacobi = the exact diagonal of the Ewald matrix (the B3 choice).", "EEQ", {})
PARAM(eeq_ewald_tol, Double, 1e-9, "Periodic cell, matrix-free pcg (P1): relative residual tolerance |P r| <= tol*(|b|+1) of the periodic EEQ solve (the non-periodic ppcg keeps eeq_ppcg_tol). 1e-9 is the largest tolerance with max gradient error <= 1e-8 Eh/Bohr and energy error <= 1e-9 Eh per atom against 1e-14 on the P1 test boxes (docs/WP-PERIODIC-NONBONDED.md, P1).", "EEQ", {})
PARAM(eeq_ewald_extrapolation, String, "aspc", "Periodic cell, matrix-free pcg (P1): start vector from the converged charges of the last steps: aspc (Kolafa predictor, fixed-step MD), gauss (polynomial fit, irregular steps) or none (last charges, the B3 choice). The converged charges do not depend on it beyond eeq_ewald_tol.", "EEQ", {})
PARAM(eeq_ewald_extrapolation_order, Int, 1, "Order of eeq_ewald_extrapolation: aspc k uses k+2 steps, gauss the polynomial degree.", "EEQ", {})
PARAM(eeq_ewald_precond_block, Int, 32, "Periodic pcg with eeq_ewald_precond block: largest dense block in atoms; larger fragments are cut into consecutive chunks of their atom list.", "EEQ", {})
PARAM(eeq_ppcg_tol, Double, 1e-12, "Relative residual tolerance of the CPU ppcg solve, |P r| <= tol*(|b|+1). The GPU ppcg uses pcg_tolerance as an absolute tolerance instead.", "EEQ", {})
PARAM(eeq_ppcg_max_iter, Int, 500, "Iteration cap of ppcg on CPU and GPU; a CPU solve that does not converge uses the exact cholesky solve for that step.", "EEQ", {})
PARAM(eeq_ppcg_precond, String, "localinv", "ppcg preconditioner: 'localinv' (sparse local inverse, fewer iterations, costs a build) or 'diag' (Jacobi). If localinv is not positive definite the solve uses diag with a warning.", "EEQ", {"ppcg_precond"})
PARAM(eeq_localinv_radius_bohr, Double, 8.0, "localinv: keep the inverse entries of atom pairs within this distance (Bohr).", "EEQ", {})
PARAM(eeq_localinv_ext_bohr, Double, 10.0, "localinv: radius (Bohr) of the block inverted per atom, at least eeq_localinv_radius_bohr. The build cost grows with the cube of the atoms inside it.", "EEQ", {})
PARAM(eeq_localinv_rebuild_bohr, Double, 1.0, "localinv: rebuild once an atom moved more than this (Bohr) since the last build; 0 rebuilds at every solve. A stale preconditioner changes the iteration count, not the charges.", "EEQ", {})
PARAM(eeq_fp32, Bool, false, "CPU projected-PCG EEQ (Phase 2): keep the dense EEQ matrix only in FP32 storage (half the memory and half the bytes per matvec). Entries are formed in FP64 and rounded once; the CG runs on the FP32 matrix and is corrected once with the true residual from a matrix-free FP64 product. Changes results (charges within about 1e-10 e of FP64 on the tested systems); off = FP64 matrix as before. Small systems take the projected PCG only with solve_method ppcg. Measurement variants: docs/GFNFF_CPU_EEQ_FP32_2026-12-15.md", "EEQ", {})
PARAM(eeq_matrix_free, Bool, false, "CPU projected-PCG EEQ (Phase 2): store no EEQ matrix at all (saves about 4 N^2 bytes, 9.8 GB at 50k atoms); every CG product, the Jacobi diagonal, the local-inverse blocks and the plausibility check form the matrix elements from coordinates and EEQ parameters in FP64. Charges equal to the stored FP64 path within rounding (another summation order of the products). Faster at many threads on large systems, slower at 1 thread. Wins over eeq_fp32. A direct-solver fallback forms the full matrix for that step. Small systems take the projected PCG only with solve_method ppcg. docs/GFNFF_CPU_EEQ_FP32_2026-12-15.md", "EEQ", {})
PARAM(eeq_localinv_clamp, Bool, true, "localinv: when a guard rejects the local inverse (S = C G C^T not positive definite, or the CG finds it indefinite), add the negative row sums of G to its diagonal and retry once before the solve falls back to Jacobi. CPU ppcg only; the CUDA and ROCm builds do not use it. false restores the plain fallback.", "EEQ", {})
PARAM(max_pcg_iterations, Int, 100, "Iteration cap of the pcg solver on the CPU; the GPU pcg uses 200 unless this is given.", "EEQ", {})
PARAM(pcg_tolerance, Double, 1e-10, "Residual tolerance of the pcg solver; on the GPU also the absolute tolerance of ppcg.", "EEQ", {})
PARAM(pcg_large_threshold, Int, 500, "Atom count above which the pcg solver uses the large-system cap and tolerance (pcg_large_system_*).", "EEQ", {})
PARAM(pcg_large_system_iterations, Int, 100, "pcg above pcg_large_threshold atoms: the cap becomes max(max_pcg_iterations, min(pcg_large_system_scaling*N, this)).", "EEQ", {})
PARAM(pcg_large_system_scaling, Int, 10, "pcg above pcg_large_threshold atoms: iterations per atom in the cap, see pcg_large_system_iterations.", "EEQ", {})
PARAM(pcg_large_system_tol_factor, Double, 1e-6, "pcg above pcg_large_threshold atoms: the tolerance becomes max(pcg_tolerance, factor*(|rhs|+1)).", "EEQ", {})
PARAM(eeq_max_iterations, Int, -1, "Older name: a value > 0 sets max_pcg_iterations; -1 leaves it alone.", "EEQ", {})
PARAM(eeq_tolerance, Double, -1.0, "Older name: a value > 0 sets pcg_tolerance; -1 leaves it alone.", "EEQ", {})
PARAM(eeq_accuracy, Double, 1e-6, "Older name of pcg_large_system_tol_factor, which it sets; larger is faster and less accurate.", "EEQ", {})
PARAM(eeq_batched_max_error_eh, Double, 1e-6, "No effect since Dec 23, 2026 (batched is disabled). batched solver: warn when the estimated energy error of the dropped inter-fragment coupling exceeds this (Eh). 0 skips the estimate.", "EEQ", {})
PARAM(eeq_distance_cutoff, Double, 0.0, "Hard cutoff (Bohr) of the EEQ matrix AND the Coulomb pair energy (same radius, consistent forces, energy not smooth); 0 keeps all pairs, as the reference. Only above 200 atoms; refused for smaller systems, where the matrix is never cut.", "EEQ", {})
PARAM(eeq_distance_cutoff_auto, Bool, false, "After Phase 1, cut the EEQ matrix at 30 Bohr when the system is one fragment with all |q| < 0.5 e. It does not cut the Coulomb energy, so above 200 atoms (where it would act) it is refused; use eeq_distance_cutoff 30 instead. An explicit eeq_distance_cutoff wins.", "EEQ", {})
PARAM(eeq_refactor_eps_bohr, Double, 0.0, "Reuse the Cholesky factor of the EEQ matrix until an atom moved more than this (Bohr), corrected by eeq_refine_iters steps. 0 factorises at every call (exact).", "EEQ", {})
PARAM(eeq_refactor_force_every, Int, 0, "With eeq_refactor_eps_bohr > 0: refactorise at least every N calls; 0 = on displacement only.", "EEQ", {})
PARAM(eeq_refine_iters, Int, 1, "With a reused Cholesky factor: iterative-refinement steps per solve, O(N^2) each; more steps leave a smaller charge error. 0 = none.", "EEQ", {})
PARAM(eeq_matrix_rebuild_eps_bohr, Double, 0.0, "Reuse the off-diagonal EEQ Coulomb matrix while atoms moved less than this (Bohr) and the CN changed less than 0.05. 0 rebuilds it at every call.", "EEQ", {})
PARAM(eeq_extrapolation, String, "none", "Start guess of the pcg solver and of the Phase-2 ppcg (CPU) from earlier steps: 'none' (last solution), 'aspc' (fixed-step MD) or 'gauss' (polynomial fit). Same stopping test, so the charges change only within the solver tolerance.", "EEQ", {})
PARAM(eeq_extrapolation_order, Int, 3, "Order of eeq_extrapolation: for 'aspc' the predictor order k (k+2 steps), for 'gauss' the polynomial degree.", "EEQ", {})
PARAM(eeq_extrapolation_max_step_bohr, Double, 0.5, "ppcg with eeq_extrapolation: the history is dropped (start from the last solution) when an atom moved more than this (Bohr) since the last solve.", "EEQ", {})
PARAM(use_iterative_refinement, Bool, false, "Repeat the Phase-2 EEQ solve until the charges change less than convergence_threshold or max_iterations is reached. false: one solve.", "EEQ", {})
PARAM(max_iterations, Int, 50, "Most Phase-2 repetitions with use_iterative_refinement; no effect otherwise.", "EEQ", {})
PARAM(convergence_threshold, Double, 1e-6, "use_iterative_refinement: stop once the largest charge change between two Phase-2 solves is below this (e).", "EEQ", {})
PARAM(calculate_cn, Bool, true, "Compute the coordination numbers inside the EEQ solver when the caller passes none.", "EEQ", {})
PARAM(static_charges, Bool, false, "Keep the EEQ charges of the first call for all later steps. Only for equilibrium MD; wrong for charge transfer or ionic dynamics.", "EEQ", {})
PARAM(verbosity, Int, 0, "Print level of the EEQ solver alone (0-3). GFN-FF sets it from -verbosity unless -eeq_solver.verbosity is given.", "Output", {})
PARAM(dump_charges, Bool, false, "Write the Phase-1 and Phase-2 charges of each final-charge solve to charges_dump_N<atoms>.json in the working directory, for diagnosis.", "Output", {})
// ---- External atomic charges (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md) ----
PARAM(charge_source, String, "eeq", "Origin of the atomic charges: 'eeq' (default, the GFN-FF EEQ model), 'file' (charge_file) or 'method' (charges_method, evaluated at every geometry). External charges are constants: no charge response enters the gradient. CPU only (-gpu: counted CPU fallback). Not with rev_charge_model sqe. Also read by uff, uff-d3, qmdff: there file|method switches on a point-charge Coulomb term (eeq = none, as before).", "External charges", {})
PARAM(charge_file, String, "", "charge_source file: text file with one charge per line or 'index element q' columns, or JSON {\"charges\": [...]} (optional \"charges_phase1\": [...] for scope all/phase1), or {\"charges\": [[...], [...]]} with one list per structure of a multi-structure -sp input. Path relative to the working directory; length = atom count, sum = molecule charge within 1e-4 e.", "External charges", {})
PARAM(charges_method, String, "gfn2", "charge_source method: curcuma method whose atomic charges replace the EEQ ones (gfn2, gfn1: Mulliken charges). Evaluated at every geometry; in MD the energy is not conserved because the force lacks dq/dx.", "External charges", {})
PARAM(charge_scope, String, "all", "Which GFN-FF charges the external ones replace: 'all' (Phase-1 topology charges and Phase-2 charges), 'phase2' (Phase-2 only: Coulomb and ALPB; alias 'coulomb'), 'phase1' (topology charges only: bond/angle parameters, HB/XB strengths, BATM, D4 zeta, EEQ hardness; Phase 2 stays EEQ).", "External charges", {})
PARAM(charges_rescale, Bool, false, "Shift every external charge by the same amount so the sum equals the molecule charge, instead of stopping with an error when it differs by more than 1e-4 e.", "External charges", {})
PARAM(charges_frame, Int, -1, "Index of the list to use in a charge_file with one list per structure; set by the multi-structure -sp paths. -1: the file must hold a single list.", "External charges", {})
PARAM(charges_fragment_project, String, "none", "Fragment projection of the external charges: 'none' (default, charges used as given; a charged multi-fragment system then has frag_charge_model ensemble switched off and the reference rule in Phase 1) or 'eeq' (alias 'integer'): inside every EEQ constraint group (gfnff fragment) all charges are shifted by the same amount until the group sum equals the EEQ constraint of that group, i.e. the integer fragment charge of the placement; frag_charge_model ensemble stays on and every placement variant projects onto its own group charges. One fragment: no change.", "External charges", {})
// ---- Net charge of multi-fragment systems ----
PARAM(frag_charge_model, String, "ensemble", "Net charge of a charged multi-fragment system: 'reference' puts it on the fragment of atom 1 (pprcht/xtb), 'ensemble' weights the placements continuously. CPU; -gpu cuda runs the ensemble when its plan is a single variant (gpu_frag_charge_placement), else the counted CPU fallback. See FRAG_CHARGE_MODEL.md and test_cases/revgfnff/_log/FRAG_CHARGE_STATUS.md.", "Fragment charge", {})
PARAM(frag_charge_s_max, Double, 1.0, "ensemble: end of the contact window in units of the bond threshold r_thr; between 1 and s_max close fragments are blended. 1.0 = no window, placement rule only.", "Fragment charge", {})
PARAM(frag_charge_window_scope, String, "x2", "frag_charge_model ensemble, only with frag_charge_s_max > 1 (Oct 2026, test_cases/revgfnff/_log/FRAG_CHARGE_WINDOW_SCOPE_STATUS.md): which fragment contacts may open the continuous window. x2 = only an atom pair the rev-gfnff X2- model is calibrated for - net charge -1 and an element pair with a half-order well row (or, with rev_pi_excess_electron, a pi-excess row), the same element/charge test as rev_excess_bond_extend; every other contact keeps the discrete placement rule. all = every contact of a charged multi-fragment system (the behaviour before Oct 2026), which moves e.g. SIE4x4 he2+_1.0 by -233 kcal/mol because the merged corner inherits plain GFN-FF's over-delocalised one-fragment charge state. heavy (Dec 5, 2026, RWP3b) = every pair with neither a hydrogen nor a metal end (the rev_frag_soft_pairs heavy rule).", "Fragment charge", {})
PARAM(frag_charge_window_bonds, Bool, false, "frag_charge_model ensemble, only with frag_charge_s_max > 1 (Dec 5, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_RWP3B_2026-12-05.md): every atom pair inside the contact window is its own blended contact, and each corner fixes the bond membership of those pairs in both q-loop passes (merged = bonded, separated = not bonded, never decided by the charge-shrunk pass-2 radius). Removes the pass-2 bond-list steps inside the window (SN2 step B, the jumps of the merged corner); outside the window nothing changes. false = bit-identical.", "Fragment charge", {})
// INACTIVE (2026-12-13): Q2b EVB line stopped (operator, Dec 7 and Dec 13, 2026): K1/K2 missed, EVB TS error above Marcus additivity (I 9.5-11.5 vs 4.3, n = 14), h table tied to the old b2 (docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md); kept for cli_gfnff_21/22, deletion later, rev_vb_diabat (with rev_vb_atoms)
PARAM(rev_vb_diabat, String, "", "Valence-bond diabat of an anionic SN2 system Nu- + CH3-X (Dec 5, 2026, RWP-Q Q2b stage 1, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md): '' (default) = off, bit-identical. 'A' = the state Nu- ... CH3-X: the pair C-X is always bonded and C-Nu never, in both q-loop passes and whatever the distances, and the whole molecule charge sits on the fragment of Nu (all other fragments 0). 'B' = Nu-CH3 ... X-: C-Nu bonded, C-X not, charge on the fragment of X. Everything else (hybridisation, parameters, Phase-1 charges, rev terms) is perceived as usual for that bond list, so the energy is that of the bond assignment as if the structure belonged to it; also at a TS (both distances long) and in the complexes. The atoms come from rev_vb_atoms. Disables, for this instance, the frag_charge_model ensemble; rev_frag_soft_charge stays as configured (on in the revgfnff preset; pass -gfnff.rev_frag_soft_charge false for integer group charges, stage 1b R0); the topology cache is bypassed; error with charge_groups or topology_mode react. Not the reaction surface: the lower of A and B is not the adiabatic energy (no coupling; EVB mixing is stage 2). GPU: counted CPU fallback.", "Reactive", {})
// INACTIVE (2026-12-13): Q2b stage-1b repair R2, same reason as rev_vb_diabat above, rev_vb_contact_rep (with _rho, _table)
PARAM(rev_vb_contact_rep, Bool, false, "rev_vb_diabat stage 1b repair R2 (Dec 5, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md): short-range exchange repulsion between the methyl carbon and the charged, non-bonded partner of the diabat (the atom it would bond to), E = D_Z exp(-(r - r_Z) / rho) (Born-Mayer form). D_Z, r_Z per element of the charged partner (rev_vb_contact_rep_table), rho global (rev_vb_contact_rep_rho). Active only while rev_vb_diabat is A or B; no effect otherwise. GPU: counted CPU fallback (as rev_vb_diabat).", "Reactive", {})
PARAM(rev_vb_contact_rep_rho, Double, 0.345, "rev_vb_contact_rep: decay length rho of the contact repulsion in Angstrom (Born-Mayer universal value 0.345 A, Born and Mayer, Z. Phys. 75 (1932) 1; not fitted).", "Reactive", {})
PARAM(rev_vb_contact_rep_table, String, "", "rev_vb_contact_rep: per-element amplitude and contact distance 'Z:D_Eh,r_A;Z:D_Eh,r_A;...' for the charged partner's element Z. '' (default) = built-in entries for F, Cl, Br, I, O, S, C: D_Z = the model's own C-Z well energy (revgfnff b2) in CH3-Z (CH3OH, CH3SH, CH3CN for O, S, C) at its r2SCAN-3c geometry, r_Z = that C-Z distance (no fit to any reference energy). Given entries replace the built-in ones of the same Z; an element without entry is an error.", "Reactive", {})
// INACTIVE (2026-12-13): Q2b stage-1b repair R3, same reason as rev_vb_diabat above, rev_vb_bond_dissoc
PARAM(rev_vb_bond_dissoc, Bool, false, "rev_vb_diabat stage 1b repair R3 (Dec 5, 2026, opt-in, AI-generated, machine-tested only): the forced C-Nu / C-X bond of the diabat is a fading well (the react mode's treatment of a breaking bond, rev_fading_well_weight): its whole well, the Morse tail included, is weighted by the term weight w(r), so a forced bond far beyond its bond length does not keep its depth. No new parameter. Active only while rev_vb_diabat is A or B.", "Reactive", {})
// INACTIVE (2026-12-13): Q2b stage-2b repair R5, same reason as rev_vb_diabat above, rev_vb_bond_fade (with _center, _width)
PARAM(rev_vb_bond_fade, Bool, false, "rev_vb_diabat stage 2b repair R5 (Dec 6, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md section Stage 2b): the forced C-Nu / C-X bond of the diabat gets its own term-weight switch b = 1/2 (1 + erf(k (s - c)/c)), s = r / (Rcov_C + Rcov_Z) (Pyykko radii, Z = the bonded partner), c = rev_vb_bond_fade_center, k = rev_vb_bond_fade_width, weight (b - 0.05)/0.95 clamped at 0 as every rev term weight. The bond well (as a fading well, R3) and the angle, torsion and inversion terms through that bond fade with it, so the diabat's bond is gone beyond the crossing region instead of keeping its Morse tail. Element dependence only through the covalent radii; c and k global. Active only while rev_vb_diabat is A or B (rev_vb_evb passes it to its diabats). GPU: counted CPU fallback.", "Reactive", {})
PARAM(rev_vb_bond_fade_center, Double, 1.8, "rev_vb_bond_fade: switch centre c in units of the covalent-radius sum (b = 1/2 at s = c). 1.8 with width -15 = minimum scan-shape rms of the stage-2b grid on the 4 symmetric stretch scans (c 1.35-1.8, k -4 to -15, the only training data); at these values the fade acts beyond the scanned range (rms 5.0495 vs 5.0530 kcal/mol without the switch), so the switch is practically inactive there; the grid point closest to criterion K2 (c 1.5, k -15) raises h and worsens every test quantity (stage-2b section).", "Reactive", {})
PARAM(rev_vb_bond_fade_width, Double, -15.0, "rev_vb_bond_fade: steepness k of the erf switch (negative; the rev term-weight steepness bo_width is -7.5). Default from the same stage-2b grid as rev_vb_bond_fade_center.", "Reactive", {})
// INACTIVE (2026-12-13): Q2b stage-2b repair R6, same reason as rev_vb_diabat above, rev_vb_cn_exclude
PARAM(rev_vb_cn_exclude, Bool, false, "rev_vb_diabat stage 2b repair R6 (Dec 6, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md section Stage 2b): every pair between the fragment of the diabat's charged, non-bonded partner (the free ion of the VB structure) and the other atoms is removed from the per-step coordination numbers (CN value and dCN/dx), so the ion has the CN of the isolated ion (0 for a halide) and the carbon does not count it. Why: the EEQ electronegativity term -q cnf sqrt(CN) of the charged partner (q = -1) costs cnf sqrt(CN) at the TS (F 28, Br 22, I 33 kcal/mol at the symmetric TS) and falls off with the distance, which is a large part of h_Z and of the falling diagonal along the symmetric stretch. The topology-build CN is unchanged (the bond list is forced anyway). No parameter. Active only while rev_vb_diabat is A or B (rev_vb_evb passes it on). GPU: counted CPU fallback.", "Reactive", {})
PARAM(rev_vb_atoms, String, "", "rev_vb_diabat: the three atoms 'c,nu,x' (0-based) - methyl carbon, attaching atom of the nucleophile, attaching atom of the leaving group. '' (default) = from the geometry: the carbon is the only C with exactly three H within 1.25 A, Nu and X are its two nearest non-hydrogen atoms, Nu the one with the lower atom index (the q0_holdout.py convention). Explicit indices are needed when that carbon is not unique (error otherwise).", "Reactive", {})
// INACTIVE (2026-12-13): Q2b EVB line stopped (operator, Dec 7 and Dec 13, 2026): K1/K2 missed, EVB TS error above Marcus additivity (I 9.5-11.5 vs 4.3, n = 14), h table tied to the old b2 (docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md); kept for cli_gfnff_21/22, deletion later, rev_vb_evb (with _beta, _coupling, _onesided_beta, _table)
PARAM(rev_vb_evb, Bool, false, "RWP-Q Q2b stage 2 (Dec 6, 2026, opt-in, AI-generated, machine-tested only, human testing pending; docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md): two-state EVB of an anionic SN2 system Nu- + CH3-X. The instance holds the two valence-bond diabats A and B (rev_vb_diabat, atoms from rev_vb_atoms, both with the stage-1b diagonal: rev_frag_soft_charge false, rev_vb_contact_rep true, rev_vb_bond_dissoc true; every other switch as given, e.g. rev_charge_state_ref) and returns the lower eigenvalue E = (E_A + E_B)/2 - sqrt(((E_A - E_B)/2)^2 + H12^2) with the exact gradient (Hellmann-Feynman). H12 = sqrt(h_Nu h_X) exp(-beta (s_Nu + s_X - s0_Nu - s0_X)), s_Y = r(C, Y) / (Rcov_C + Rcov_Y) (Pyykko radii), h_Z and s0_Z per element of the attaching atom (rev_vb_evb_table), beta global (rev_vb_evb_beta). Refused together with rev_vb_diabat, topology_mode react, charge_groups, a periodic cell. false = bit-identical. GPU: counted CPU fallback.", "Reactive", {})
PARAM(rev_vb_evb_beta, Double, 0.539, "rev_vb_evb: decay of the coupling with s_Nu + s_X (dimensionless). 0.539 = least-squares fit of the SHAPE of the four symmetric stretch scans X-CH3-X (X = F, Cl, Br, I; r2SCAN-3c, 25 frames each, one free constant per scan) on the stage-1b diabats; no TS or complex energy enters (test_cases/revgfnff_q2b_evb/q2b_evb_stage2_params.py).", "Reactive", {})
PARAM(rev_vb_evb_coupling, String, "exp", "rev_vb_evb (stage 2b, Dec 6, 2026, opt-in, AI-generated, machine-tested only): form of the distance factor g of H12 = sqrt(h_Nu h_X) g, x = s_Nu + s_X - s0_Nu - s0_X. 'exp' (default, stage 2, bit-identical) = exp(-rev_vb_evb_beta x); 'onesided' = exp(-rev_vb_evb_onesided_beta max(0, x)^2): g = 1 inside the crossing distance, Gaussian decay beyond it (C1 at x = 0). Selected in stage 2b by the scan-shape rms of the 4 symmetric stretch scans (n = 100 frames: 5.05 vs 6.41 kcal/mol on the stage-1b diabats, 4.03 vs 5.13 with rev_vb_cn_exclude); the curvature of g jumps at x = 0 (C1, not C2), i.e. exactly at every symmetric TS (FD error proportional to the step there, Hessian not continuous); neither form separates the ion-dipole complexes from the early F/OH TS (docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md, Stage 2b).", "Reactive", {})
PARAM(rev_vb_evb_onesided_beta, Double, 1.76, "rev_vb_evb_coupling onesided: decay constant b of g = exp(-b max(0, x)^2). 1.76 = least-squares fit of the SHAPE of the four symmetric stretch scans (r2SCAN-3c, 25 frames each, one free constant per scan) on the diabats with rev_vb_cn_exclude (the selected stage-2b model); on the stage-1b diabats without it the same fit gives 3.58. No TS or complex energy enters.", "Reactive", {})
PARAM(rev_vb_evb_table, String, "", "rev_vb_evb: per-element coupling amplitude and reference s of the attaching atom, 'Z:h_Eh,s0;Z:h_Eh,s0;...'. '' (default) = built-in entries for F, Cl, Br, O, S, C, N, P (h_Z reproduces the DLPNO-CCSD(T) forward barrier of the symmetric TS Z-CH3-Z on the stage-1b diabats with CSR T3; s0_Z = s of that TS, r2SCAN-3c geometry, so g = 1 there) and I (from wB97X-3c; the DLPNO value of the P6 data, 71.01 kcal/mol, is not used for the built-in entry so that stage-2 results stay unchanged); N (NH2-, 7.69 kcal/mol) and P (PH2-, 15.54) added Dec 6, 2026 from the P6 DLPNO symmetric TS. With rev_vb_cn_exclude true the built-in table is the stage-2b one, made the same way on those diabats (kcal/mol F 69.65, Cl 41.83, Br 43.71, I 40.11 (DLPNO), O 50.74, S 38.83, C 54.43, N 6.03, P 17.70; same s0), because h belongs to the diagonal. Given entries replace the built-in ones of the same Z; an attaching element without entry is an error.", "Reactive", {})
PARAM(frag_charge_tau, Double, 1.0, "ensemble: temperature (kcal/mol) of the Boltzmann average over chemically identical charge placements; keeps energy and gradient smooth at degeneracies.", "Fragment charge", {})
PARAM(frag_charge_sigma, Double, 0.05, "ensemble: width (e) of the weighting by free Phase-1 EEQ charge between different charge carriers that the parity rule leaves tied.", "Fragment charge", {})
PARAM(frag_charge_atomic_ea, Bool, false, "frag_charge_model ensemble, opt-in (Sep 2026, test_cases/revgfnff/_log/I2_CLF_STATUS.md): for a net charge of -1 whose parity-tied carrier candidates are all SINGLE atoms, weight the chemically different carriers by the experimental atomic electron affinity instead of the free Phase-1 EEQ charge. The asymptote gap E(A-) + E(B) - E(A) - E(B-) is exactly EA(B) - EA(A), while the EEQ free charge measures electronegativity, and the two order F and Cl oppositely: ClF- then dissociates to Cl- + F (the lower state) instead of Cl + F-. Falls back to the free-charge rule when any candidate is polyatomic or its element has no tabulated value.", "Fragment charge", {})
PARAM(frag_charge_ea_sigma, Double, 0.02, "frag_charge_atomic_ea: width in eV of the softmax over the atomic electron affinities of the candidate carriers (0.02 eV: a hard choice except at near-ties such as Br / F, 0.04 eV apart).", "Fragment charge", {})
PARAM(frag_charge_counterion, Bool, false, "frag_charge_model ensemble, opt-in (Dec 2026, docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md; AI-generated, machine-tested only): an isolated halogen atom (F, Cl, Br, I, At) is placed as X-, an isolated alkali atom (Li, Na, K, Rb, Cs, Fr) as M+, and the remaining charge goes over the other fragments by the unchanged rule. Used only when the result has fewer open-shell fragments than the old placement (a one-atom fragment counts as closed shell only with a noble-gas electron count); a tie keeps the old placement. A positive remaining charge goes only to fragments that hold N, P, As, Sb, Bi, O, S, Se, Te or a metal (no carbenium ion is created; a salt of a pure hydrocarbon cation stays as without the switch). Without the switch the net charge is distributed with one sign and a free Cl- in a cationic cluster becomes Cl+. Also acts in neutral systems (ion pairs). No effect with charge groups or frag_charge_model reference. With -gpu: counted CPU fallback.", "Fragment charge", {})
PARAM(frag_charge_counterion_s_max, Double, 1.25, "frag_charge_counterion, contact guard (Dec 2026, Q56): an isolated halogen or alkali atom closer to a heavy non-metal atom than this factor times the pass-1 bond threshold is blended between free ion and not pre-assigned (smootherstep from 1 to this value), so a leaving group in an SN2 transition state is not made a free anion. 1.25 is the window end of react_frag_heavy_split_s_max; a value <= 1 switches the guard off.", "Fragment charge", {})
PARAM(frag_charge_max_edges, Int, 4, "ensemble: most fragment contacts blended at once (2^n corners, at most 10); further contacts count as fully separated, with a warning.", "Fragment charge", {})
PARAM(frag_charge_max_placements, Int, 6, "ensemble: most integer charge placements evaluated per corner, preselected by free Phase-1 EEQ charge.", "Fragment charge", {})
PARAM(frag_charge_variant_memory_mb, Int, 8192, "ensemble: memory budget (MB) for the charge variants held at once; above it fewer placements and corners are kept, with a warning. See FRAG_CHARGE_MODEL.md.", "Fragment charge", {})
PARAM(frag_charge_enumerate, Bool, false, "ensemble, validation only: enumerate all charge distributions instead of the bounded selection, which gives the same placements. Refused above 2 million distributions.", "Fragment charge", {})
PARAM(react_frag_proton_assign, Bool, false, "react_frag_charge_ensemble only (Nov 20, 2026, AI-generated, machine-tested; default false = bitwise the state before): a hydrogen never merges two fragments into one EEQ constraint group. Base fragments are built from the bonds between non-hydrogen atoms (pass-1 restricted); every other hydrogen joins the fragment of its closest non-hydrogen atom (geometric, s = r / pass-1 threshold, also beyond the pass-1 split; not the react bond list). A hydrogen whose two closest partners lie in different fragments with s_B - s_A < react_frag_proton_width is blended between the two assignments (weight of B = (1 - smootherstep((s_B - s_A)/width))/2, 1/2 at the symmetric bridge, C2), so a proton between a charged and a neutral fragment moves the integer charge continuously instead of merging both groups (the merged group over-binds: F-...H2O one group -135.5 vs GFN2 -26.5 kcal/mol). See docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md.", "Reactive", {})
PARAM(react_frag_proton_width, Double, 0.25, "react_frag_proton_assign: width of the assignment window in s_B - s_A (s = r / pass-1 bond threshold).", "Reactive", {})
// INACTIVE (2026-12-13): Q5 acceptance criteria missed and no default candidate (operator, Dec 13, 2026; docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md); kept for cli_gfnff_23, deletion later (A1 and A2 not met), react_frag_proton_window_cross
PARAM(react_frag_proton_window_cross, Bool, false, "react_frag_proton_assign only (Dec 7, 2026, opt-in, AI-generated, machine-tested only; false = bitwise the state before; docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md): centre the assignment window on the geometric crossing r_HA = r_HB instead of s_A = s_B. The two partners are ranked by distance r (not by s = r / pass-1 threshold) and the window coordinate is d = (r_B - r_A) / T with T = (thr_A + thr_B)/2, the mean of the two element-pair pass-1 thresholds (no group table); react_frag_proton_width is the half width in units of T. With unequal thresholds (H-Cl 1.65 A against H-O 1.24 A) the s window ends before the geometric crossing; this one is symmetric about it.", "Reactive", {})
PARAM(react_frag_charge_ensemble, Bool, false, "topology_mode react, opt-in (Nov 20, 2026, AI-generated, machine-tested; default false = bitwise the state before): allow frag_charge_model ensemble in react mode. Without it react mode uses the reference rule (whole net charge on the fragment of atom 1, fragments = components of the react bond set). With it the master keeps its react topology and the charge variants are full react GFN-FF instances with fixed EEQ constraint groups (base fragments = react bonds a fresh pass-1 perception would still bond), each with its own react history; variants are not discarded at the master's topology events. A change of the plan (other variants) is a measured energy jump, logged as FRAGENS. See docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md.", "Reactive", {})
PARAM(react_frag_max_variants, Int, 0, "react_frag_charge_ensemble only (Nov 24, 2026, opt-in, AI-generated, machine-tested; 0 = no cap = bitwise the state before): most react charge variants held at once. Every variant is a full react GFN-FF instance (~10 MB at 96 atoms) and they are never discarded at topology events, so a run whose base fragmentation keeps changing (hot water clusters) accumulated them without bound (1028 variants, 10 GB in 1 ps). Above the cap, at the end of a step, the least recently used variants that carry no weight in this step (not in any corner of the current plan) are released: the energy and gradient of the step are unchanged, a released variant that is needed again is rebuilt fresh (always at a plan change, whose dE_jump is measured). See docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md.", "Reactive", {})
PARAM(react_frag_variant_limit, Int, 256, "react_frag_charge_ensemble only (Nov 24, 2026, guard, AI-generated, machine-tested): when more react charge variants than this are held after the react_frag_max_variants release, the run stops with an error instead of growing memory (warning once at a quarter of it). 0 = no guard. Below the limit nothing changes (output and numbers bitwise).", "Reactive", {})
// Claude Generated (Dec 19, 2026, RWP-Q Q13, docs/REV_GFNFF_Q13_ANION_HYB_BLEND_2026-12-19.md): reporting of variant event jumps
PARAM(react_frag_variant_jump_current, Bool, false, "react_frag_charge_ensemble only (Dec 19, 2026, RWP-Q Q13, opt-in, AI-generated, machine-tested only): a react event of a charge variant that was not evaluated in the preceding energy call (weight 0, idle) reports its dE_jump as not measurable (NaN, 'n/a', left out of the MD jump statistics) instead of a value measured from that variant's last state: the 'before' energy of an idle variant uses the charges of its last solve, up to 5 Bohr away in Q13 (a +8.5 kcal/mol 'jump' at weight 0 was +33 kcal/mol stale Coulomb). Reporting only: energies, gradients, trajectories and the master's own events are unchanged bit for bit; static -sp unaffected. false = the former reporting.", "Reactive", {})
// Claude Generated (Dec 2026, RWP-Q Q14, docs/REV_GFNFF_Q14_BASE_FRAGMENTATION_BLEND_2026-12-20.md): blend of the base fragmentation at a heavy-atom bond
PARAM(react_frag_heavy_split_blend, Bool, false, "react_frag_charge_ensemble only (Dec 2026, RWP-Q Q14, opt-in, AI-generated, machine-tested only; false = bitwise the state before): a bond of the master's react topology between two non-hydrogen atoms that is stretched past its pass-1 threshold (s = r / thr > 1) no longer cuts the ensemble's base fragmentation in one step. The pair becomes a window contact between the two base fragments with separated weight L(s) (smootherstep, C2, L = 0 at s = 1, 1 at s = react_frag_heavy_split_s_max): the merged corner keeps the variants of the unsplit fragmentation, the split corner fades in, analytic gradient incl. dL/dx. Without it the cut is a discrete plan change (CH3NH- in water: +170 kcal/mol at r(N-C) 1.85 A). Only bonds of the first evaluated topology and bonds seen at s <= 1 since qualify: a bond the master forms inside the window keeps the hard rule until it was once compressed below s = 1 (otherwise it would enter at L < 1, a jump; measured as O-O formations in hot water). No parameter per element or group. CPU ensemble code; the GPU wrapper falls back (counted) whenever a window contact is present; plugin ABI 46.", "Reactive", {})
PARAM(react_frag_heavy_split_s_max, Double, 1.25, "react_frag_heavy_split_blend: end of the window in s = r / pass-1 threshold (must be > 1); the base fragments of a stretched heavy-atom bond are fully separated from here on. Chosen, not fitted.", "Reactive", {})
PARAM(frag_charge_autodetect, Bool, false, "Charged system of exactly two fragments: try both charge placements and keep the lower EEQ energy. Off because the reference never does this and it can pick the wrong fragment.", "Fragment charge", {})
PARAM(charge_groups, String, "", "Charge groups inside ONE connected molecule (with several fragments: every group a union of whole fragments): path of a JSON file {\"groups\": [{\"atoms\": [0, 1, ...], \"charge\": 1.0}, ...]} (0-based atom indices), the word auto, or the word ionpairs. Each group gets its own EEQ constraint sum(q_i) = charge, the atoms outside all groups form one more group with the remaining charge (total charge minus the group charges); with the file key \"rest\": \"per_fragment\" every fragment must instead be covered by groups completely or not at all, each uncovered fragment (e.g. a water molecule) becomes its own group with charge 0 and the group charges must sum to the total charge (solvated polymers, docs/POLYMERBUILD_CHARGE.md). Lets a polyelectrolyte keep its charge on the ammonium groups instead of spreading it over the chain. auto perceives onium centres (N with 4, O with 3 neighbours; closed shell, no metal or over-coordinated partner, molecule charge >= +1) and makes one +1 group of all atoms within charge_group_radius bonds of each; overlapping groups or more centres than the molecule charge reject the whole mode with a warning. ionpairs (EXPERIMENTAL, Oct 2026) acts on NEUTRAL closed-shell systems of several fragments: a fragment with onium centres (N with 4 / O with 3 partners, no metal or over-coordinated partner) is a cation with +ionpair_charge per centre; the fragments without a centre whose neutral electron count is odd are the anions (-ionpair_charge each; a fragment with an even count, e.g. a neutral host or solvent molecule, cannot be a closed-shell mono-ion and stays neutral); their number must equal the number of centres, otherwise the system is ambiguous and nothing happens (warning). The groups are whole fragments with fixed formal charges (one EEQ constraint per fragment, neutral fragments 0), perceived once per instance: intended for stable ion pairs, NOT for proton-transfer transition states or complexes with a shared proton (the formal charges are then wrong), and not for MD with bond breaking. Charged systems, one fragment, no centre: no effect. metal_ions (EXPERIMENTAL, Nov 2026, docs/REV_GFNFF_ANION_HB.md section 6): every alkali / alkaline-earth atom (Li-Cs, Be-Ba) keeps its formal charge +1 / +2 as its own EEQ group and the rest of every fragment is a neutral group, so the free EEQ cannot move ligand charge onto the cation (CHB6 M+...OH2 / C6H6: 0.36-0.60 e moved, r2SCAN-3c Hirshfeld 0.12-0.48, CHELPG 0.01-0.34; MAD 52.7 -> 23.0 kcal/mol, n = 6); fires only when the metal charges sum to the molecule charge (cation plus neutral ligands), otherwise no effect (warning). Off by default (reference behaviour). Topology cache is bypassed. GPU: runs on the CUDA device EEQ (no fallback since Oct 31, 2026) and on the ROCm device EEQ (since Nov 24, 2026; metal_ions untested on ROCm).", "Charge", {})
PARAM(charge_group_radius, Int, 2, "charge_groups auto: a group holds every atom within this many bonds of its onium centre (2 = the centre, its partners and their partners, e.g. the hydrogens of an ammonium head group).", "Charge", {})
PARAM(ionpair_charge, Double, 1.0, "EXPERIMENTAL (Oct 2026), charge_groups ionpairs: charge per onium centre on a cation fragment (1.0 = formal charge); every anion fragment gets the negative of it. The parity check always uses the formal integer charges.", "Charge", {})
PARAM(ionpair_aromatic, Bool, false, "EXPERIMENTAL (Oct 2026), only with charge_groups ionpairs: also count aromatic cation rings as cationic centres - an isolated 5- or 6-membered ring of C and N only (ring C with exactly 3 partners, ring N with 2 or 3), every exocyclic partner H or a C with 4 partners, no fused ring, Hueckel count (C 1, N with 2 partners 1, N with 3 partners 2) equal to 7, e.g. imidazolium and pyridinium; pyrrole, imidazole and pyridine count 6 and stay neutral. Closed-shell systems only. Off by default.", "Charge", {})
// ---- Topology and coordination number ----
// ORIGIN NOTE (do not duplicate on merge): nh_linear_fix and its guard in
// determineHybridizationFortran() were first added on the `confsearch` branch (51830efa,
// Aug 29 2026) and ported here in Sep 2026. The guard has since been REFINED here (it also
// requires the nitrogen's heavy partner to be branched) and the help text was shortened in
// Oct 2026, so the two branches differ: THIS version is the newer one, take it on merge.
PARAM(topology_mode, String, "constant", "'constant' freezes the topology after setup, as the reference; 'auto' recomputes it once an atom moved > 0.5 Bohr; 'react' re-detects bonds during MD. 'default' = constant.", "Topology", {})
PARAM(reuse_topology_check, Bool, false, "Re-validate a carried-over force-field topology against the geometry it is used on: the bond graph the interaction lists (bonds, angles, torsions, repulsion partition, EEQ fragments) were built from is compared with the one the current geometry yields, and they are rebuilt for this frame - with a warning - when the two differ. Enabled automatically by -batch_reuse_topology true, which is what makes calculator reuse safe for bond-stretch scans, dissociation curves, conformer series and multi-molecule batches; a homogeneous series (frames of one MD trajectory of one molecule) never trips it, so its numbers and cost are unchanged. false (the default, and the pre-Sep-2026 behaviour) trusts the first frame's topology unconditionally, which is silently wrong for structurally different frames by 18-117 kcal/mol at one geometry (test_cases/revgfnff/_log/OUTLIER_STATUS.md section F); pass -gfnff.reuse_topology_check false to opt back into that. MD and geometry optimisation freeze the topology on purpose (one molecule, one trajectory) and never enable it.", "Topology", {})
PARAM(topology_file, String, "", "Path to a reference .topo.json whose PERCEPTION this calculation adopts instead of re-deriving it from its own input geometry: hybridisation and itag are restored verbatim, and the Phase-1 EEQ block (topology charges, dxi, dgam, alpeeq, qfrag) is read from the same file. The file is validated against the current structure's topology fingerprint (atom count, elements, bond list) -- on mismatch a warning is issued and the topology is derived fresh, so a reaction product never inherits a foreign parameterisation. The file is never written to. Why this exists: GFN-FF derives its parameterisation from the input geometry, so in a conformer search every snapshot optimisation perceives its own topology -- a thermally distorted snapshot can cross a perception threshold (measured: a guanidine =N-H at 179 deg became sp via the GEODEP angle rule), get parameters that legitimise its own distortion, and found a self-reinforcing artefact family (75 percent of a WEKLQ pool). It also mixes energy scales silently (~1 kJ/mol between re-perceptions of the same conformer, 158 kJ/mol at a flip). ConfSearch sets this for all its force-field children (see -confsearch.topology_lock); set it manually to score an ensemble on one fixed parameterisation.", "Advanced", {})
PARAM(cn_cutoff_bohr, Double, 10.0, "Neighbour-list cutoff (Bohr) of the coordination number; 10 matches the reference. 0 uses the cn_accuracy threshold instead.", "Topology", {})
PARAM(cn_accuracy, Double, 1.0, "With cn_cutoff_bohr 0: CN threshold as in the reference, 100 - 50*log10(acc) Bohr^2. 0 takes all pairs.", "Topology", {})
PARAM(static_cn, Bool, false, "Keep CN, its derivatives and the D4 weights and C6 of the first call for all later steps. Only for equilibrium MD; wrong when hybridisation changes.", "Topology", {})
PARAM(static_all, Bool, false, "Shorthand for static_charges and static_cn together.", "Topology", {})
// ---- Reactive topology (topology_mode react, docs/GFNFF_REACT_TOPOLOGY.md) ----
PARAM(react_bond_form_factor, Double, 1.6, "react: a pair becomes bonded when r < factor * covalent-radius sum (element-scaled). Must stay below react_bond_break_factor.", "Reactive", {})
PARAM(react_bond_break_factor, Double, 2.6, "react: a bond breaks when r > factor * covalent-radius sum (element-scaled); the gap to react_bond_form_factor is the hysteresis against flicker.", "Reactive", {})
PARAM(react_check_every, Int, 5, "react: run the O(N^2) bond scan every N energy calls; 0 = on displacement only.", "Reactive", {})
PARAM(react_scan_neighbor_list, Bool, true, "react: the bond scan visits only the bonds, the fading wells and the pairs of a Verlet neighbour list (r < f thr + skin, f = the largest r/thr at which the formation test can pass) instead of all N^2/2 pairs; same pairs in the same order, so the result is bit-identical (stage R2, Dec 4, 2026, AI-generated, machine-tested; checked against the full loop in every scan with CURCUMA_REACT_SCAN_CHECK=1). The full loop still runs with a periodic cell, with CURCUMA_REACTSCAN tracing and when the switch parameters allow no distance bound. false = always the full O(N^2) loop.", "Reactive", {})
PARAM(react_scan_skin_bohr, Double, 2.0, "react: skin (Bohr) of the react_scan_neighbor_list Verlet list; the list is rebuilt once an atom moved more than half of it since the last build. Speed only, no effect on results.", "Reactive", {})
PARAM(react_skip_zero_weight_corners, Bool, false, "PARAM default false; since Dec 6, 2026 the revgfnff preset sets it true with -gfnff.topology_mode react (explicit flags win; plain gfnff keeps it off). rev-gfnff react (stage R5 spike, Dec 2026, opt-in): the corner blend does not evaluate the non-slot topology corners whose weight is exactly zero (a transition in flight sits at s = 0 or s = 1 with ds/dw = 0); their contributions are 0 * E. Same energies and forces (react MD of 5 systems bitwise), about 40 % fewer corner evaluations and 1.1-1.4x faster in hot runs. false (default) = every corner evaluated, as before. docs/REV_GFNFF_REACT_R5.md", "Reactive", {})
// INACTIVE (2026-12-20): Q47 (docs/REV_GFNFF_Q47_DEV_PARAMS_REACT_REMEASURE_2026-12-19.md): the undo defect this switch repaired was the stale read of the EEQ distances, fixed by the inline distances of the large-systems merge (undo FD error 2.3e-8 to 4.8e-8 Eh/A without the switch in 18 of 18 calls, identical with it; NVE and Cl-O not worse without it), react_undo_energy_consistent; operator decision: mark INACTIVE, remove later
PARAM(react_undo_energy_consistent, Bool, false, "react, opt-in (Dec 9, 2026, AI-generated, machine-tested only; false = bitwise the state before; docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md): after a regeneration of the react slot inside the scan (undo of a transition, begin, swap, fading-well regeneration) the Phase-2 charges of the set-up are not taken as this call's charges; the call solves its own Phase-2 EEQ, so its energy and gradient belong to the charge model of every other step. Without it the call that undoes a formation runs with the set-up charges, marked current for the geometry by the regeneration, and the next call replaces them: about -0.3 kcal/mol per undo in react NVE. Mechanism only, no parameter. CPU only; on the GPU a counted CPU fallback.", "Reactive", {})
PARAM(react_corner_consistent, Bool, false, "react, opt-in (Dec 16, 2026, AI-generated, machine-tested only; false = bitwise the state before; docs/REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md): the stored corners of the react blend stay the state of their own topology, so an undone formation returns the energy of the corner it returns to. (1) A corner generated while a formation with its own well blend (rev_form_switch order) is in flight gets no copy of that well (appendFadingWells): the well belongs only to the corners that carry the pair as a bond; before, corners built at a later begin carried it as a fading copy that the undo dropped. (2) Whenever the slot re-detects its H-bond and halogen-bond lists during a transition, every stored corner re-detects its own lists on its own topology (kept from its generation) and rebuilds its bond-HB data; before, a stored corner kept the lists of its generation for the whole flight. Mechanism only, no parameter. Measured (n = 6): undo jump <= 5e-6 kcal/mol, but on a chloride in water the Cl-H contacts of the hydration shell then stay in flight and the transition limit snaps one every step (undo count x6, Cl-O chemistry); not for production. CPU only; on the GPU a counted CPU fallback.", "Reactive", {})
PARAM(react_hbond_window_scale, Double, 1.0, "rev react, opt-in (Dec 17, 2026, Claude Generated; AI-generated, machine-tested only; 1.0 = bitwise the state before; docs/REV_GFNFF_Q11_ANION_H_WINDOW_2026-12-17.md): factor (0 < f <= 1) on the scan threshold (rcov_X + rcov_H) fat_X fat_H of a non-bonded pair of H with a halogen (F, Cl, Br, I) only, for its formation test on the order switch and for the coordinate of its transition (window and revert). With the defaults a halide-H contact enters at 1.611x the covalent sum (Cl-H 2.17 A) and is released only beyond 1.739x (2.34 A), so the H-bond of a hydration shell (Cl...H-O 2.1-2.3 A) sits inside the formation window. 0.78 (from the shortest halide H-bond of the AHB21 and r2SCAN-3c minima, 1.395x, times 0.9) moves entry and release of Cl-H to 1.69 / 1.83 A. Fading wells, 1,3 pairs and breaks are unchanged. CPU react only; GPU untested.", "Reactive", {})
PARAM(react_contact_window_pair, Bool, false, "rev react, opt-in (Dec 18, 2026, Claude Generated; AI-generated, machine-tested only; false = bitwise the state before; docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md): one factor per ELEMENT PAIR on the scan threshold (rcov_X + rcov_Y) fat_X fat_Y of a non-bonded pair, for its formation test on the order switch and for the coordinate of its transition (window and revert; entry 1.611x, end 1.189x, revert 1.739x of the scaled threshold). Fixed from reference geometries, not from MD: H-F 0.825, H-Cl 0.833, H-Br 0.900, H-I 0.915 (window end at 1.05 r(HX), entry at least 5 % inside the shortest X...H-D H-bond minimum of AHB21 and the r2SCAN-3c ion complexes), Cl-O, Br-O, I-O 0.895 (window end at 1.05 r(HOCl) = 1.78 A, Br/I on the same r/thr). Entries: Cl-H 2.17 -> 1.81 A, F-H 1.59 -> 1.31 A, Cl-O 2.70 -> 2.41 A. Other pairs, fading wells, 1,3 pairs and breaks unchanged. Error together with react_hbond_window_scale != 1. CPU react only; GPU = counted CPU fallback.", "Reactive", {})
PARAM(react_contact_window_pair_skip, String, "", "rev react, opt-in companion of react_contact_window_pair (Dec 19, 2026, Claude Generated; AI-generated, machine-tested only; '' = bitwise the Q12 table; docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md section Q12b): comma-separated element pairs of the react_contact_window_pair table that keep factor 1.0 (the plain react window), e.g. 'F-H' (order of the two symbols free). Allowed: F-H, Cl-H, Br-H, I-H, Cl-O, Br-O, I-O; any other entry is an error. Acts only together with react_contact_window_pair true. Reason for F-H: the shared-proton F...H minimum of FH2O- (1.32 A) lies at the scaled entry (1.31 A), so no factor separates the H-bond from the transfer.", "Reactive", {})
PARAM(react_check_disp_bohr, Double, 0.25, "react: also scan when an atom moved more than this (Bohr) since the last scan; 0 disables this trigger.", "Reactive", {})
PARAM(react_refractory_scans, Int, 10, "react: a pair whose bond just broke may not re-form for this many scans, which stops form/break cycles. 0 disables.", "Reactive", {})
PARAM(react_valence_cap, Bool, true, "react: refuse a new bond while an atom uses its valence plus one exchange slot, counting bond orders. false allows unconstrained formation.", "Reactive", {})
PARAM(react_exchange_scans, Int, 20, "react: an atom may exceed its nominal valence for at most this many scans, then its weakest bond breaks. 0 disables.", "Reactive", {})
PARAM(react_slack_form_factor, Double, 1.2, "react: tighter formation factor for bonds that push an atom into the exchange slot above its sigma valence.", "Reactive", {})
// ---- rev-gfnff (-method revgfnff only; docs/REV_GFNFF_ROADMAP.md) ----
PARAM(rev_enabled, Bool, false, "rev-gfnff stage 1: continuous bond order on every bonded term, blended bonded/non-bonded repulsion and an over-coordination energy (set by -method revgfnff).", "Reactive", {})
PARAM(rev_preset, String, "b2", "Preset bundle of -method revgfnff (Dec 1, 2026, operator decision; read only by MethodFactory, plain gfnff ignores it; AI-generated, machine-tested). b2 (default since Dec 6, 2026, operator decision) = b1s plus rev_well_strength_pi 0.555 and rev_well_strength_ring4 0.074 and, since Dec 12, 2026 (operator decision, RWP-Q Q23), rev_well_tail_match_skip_h true (the three only when the resolved well form is strength; docs/REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md, docs/REV_GFNFF_Q23_PRESET_SKIP_H_2026-12-12.md; -gfnff.rev_well_tail_match_skip_h false restores b2 of Dec 6 - Dec 12, 2026). b1s (default Dec 1 - Dec 6, 2026) = b0 plus rev_well_form strength with rev_well_strength_ionic 8 and rev_well_mixed_hb_min_ring 7 (the two only when the resolved well form is strength), rev_share_halogen_donor, rev_over_exclude_halogen_pairs, rev_share_h_first, rev_share_halonium_rule, rev_x_bridge_share and rev_frag_soft_charge true. b0 = the preset of Nov 28, 2026 (commit 7160a2e3) bit for bit: rev_enabled, react filters off, inversion_role_rule orbit, hb_qassist_kcap 18.45, cn_zero_guard, under topology_mode react also rev_react_p1_definite, rev_fading_remove_in_place, rev_metal_form_guard. An explicit flag wins over either preset. Known gap: an -export_run file lists every PARAM default, so its -import_config replay overrides the preset (TODO.md). Unknown names are refused. docs/REV_GFNFF_RULES_OVERVIEW.md, docs/REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md.", "Reactive", {})
PARAM(rev_bond_weight, Bool, true, "rev-gfnff: multiply the bond well by the continuous bond order b_ij(r).", "Reactive", {})
PARAM(rev_term_weights, Bool, true, "rev-gfnff: multiply angle, torsion and inversion terms by the product of their bond weights.", "Reactive", {})
PARAM(rev_linear_guard, Bool, false, "rev-gfnff (Nov 2026, AI-generated, machine-tested, opt-in): multiply every torsion and inversion term by f = smoothstep(sin^2 theta / sin^2 theta_g) below the guard angle theta_g (rev_linear_guard_angle), theta = the bond angle whose collinearity leaves the dihedral or out-of-plane angle undefined. Continuous form of the reference set-up filter chktors (torsions with a bond angle above 170 degrees are not built). Removes the unbounded force V / (r sin theta) at a linear angle that react MD reaches at high temperature (docs/REV_GFNFF_REACT_HEAT_2026-11-19.md). false = reference; no effect where every such angle lies inside theta_g.", "Reactive", {})
PARAM(rev_linear_guard_angle, Double, 170.0, "rev_linear_guard: guard angle in degrees (between 90 and 180); the terms are untouched while the critical angle lies between 180 - angle and angle.", "Reactive", {})
PARAM(rev_react_p1_definite, Bool, false, "rev-gfnff react (Nov 2026, AI-generated, machine-tested; this PARAM default is false, but -method revgfnff sets it to true with topology_mode react since Nov 20, 2026 (preset in method_factory.cpp, an explicit flag wins); plain gfnff keeps false): refuse a react topology (slot or blend corner) whose Phase-1 EEQ block is not positive definite on the fragment-charge constraints (no minimum of the EEQ functional; its stationary charges drive the Phase-2 matrix through a singular point). The previous topology is kept, as for a set outside the repulsion domain (docs/REV_GFNFF_REACT_HEAT_2026-11-19.md). false = no test.", "Reactive", {})
PARAM(rev_blend_repulsion, Bool, true, "rev-gfnff: evaluate the repulsion of every pair as b E_bonded + (1-b) E_nonbonded.", "Reactive", {})
PARAM(rev_over_coord, Bool, true, "rev-gfnff: add the over-coordination energy p_Z softplus(sum_j b_ij BO_ij - Val_Z)^2 (replaces the react valence cap).", "Reactive", {})
PARAM(rev_h_not_sp, Bool, true, "rev-gfnff stage 3a(ii): an sp hydrogen is not a BRIDGING atom (the reference scales a bridging H bond to 0.30 of its strength, which leaves the H-H wells of an exchange transition state 3.3x too shallow). rev-only.", "Reactive", {})
PARAM(rev_valence_share, Bool, true, "rev-gfnff stage 3a(ii): share the bond well over the valence the two ends still have free, c_ij = 1/2 (f_i + f_j) with f_i = clip((Val_i - sum_{k != j} w_ik)/w_ij, 0, 1), w the pair's term weight and Val_i = Val_Z(i) + softplus(sum_k shareClip(b_ik) - Val_Z(i)) the hypervalent-correct effective valence (a nominal valence plus a saturating settled-partner count). Two wells that share one valence then add to one well's worth (an exchange transition state) instead of two; a lone bond, a saturated equilibrium and a genuine hypervalent atom (ammonium, hydronium, perchlorate) all read c = 1 exactly.", "Reactive", {})
PARAM(rev_share_onethree, Bool, false, "rev-gfnff stage 3a(ii): the SMOOTH 1,3 proxy of the valence share - a pair claims no valence for the bond order that leaks onto it from a SETTLED shared partner, g_p = clip(1 - sum_k sigma_ik sigma_jk) with sigma = the settled weight of the tight bond order, and its own well is multiplied by c = 1 - g (1 - (f_i + f_j)/2) instead of (f_i + f_j)/2. Continuous by construction (a function of the existing bond orders, no threshold and no count), so it does not introduce the topology switch that a literal 1,3 test is. Its purpose: a compact polyhedron's perception carries 1,3 contacts as bonds whose WIDE term weight reads ~1, and without the proxy they claim the full valence of both ends (BF4- at B-F = 1.143 A, +569.7 kcal/mol), while the migrating pair of an exchange transition state, geometrically indistinguishable, must claim it. rev-only. DEFAULT OFF (measured, test_cases/revgfnff/_log/PROXY_STATUS.md): it fixes the BF4- probe exactly and is FD-exact and bit-identical at every equilibrium, but it gives a 1,3 contact pair the full well of its pair where the plain share suppresses it, and hot react MD then shows max |dE_jump| 3331 vs 471 kJ/mol and 24 vs 3 events >= 50 kJ/mol on the 22-cell grid. Opt-in experiment for the c_ij design decision.", "Reactive", {})
PARAM(rev_bo_center, Double, 2.0, "rev-gfnff: switching radius factor f_b of the bond order, R = f_b (rcov_i + rcov_j) fat_i fat_j.", "Reactive", {})
PARAM(rev_bo_width, Double, -7.5, "rev-gfnff: steepness k of the erf bond-order switch b = 0.5 (1 + erf(k (r - R)/R)); negative so b -> 1 inside R.", "Reactive", {})
PARAM(rev_bo2_center, Double, 1.4, "rev-gfnff: switching radius factor of the BOND ORDER used by the over-coordination sum and the repulsion blend (1 at the bond, 0 at 1,3 and hydrogen-bond distances).", "Reactive", {})
PARAM(rev_bo2_width, Double, -6.0, "rev-gfnff: steepness of the bond-order switch.", "Reactive", {})
PARAM(rev_over_shift, Double, 0.5, "rev-gfnff: the penalty argument is bo_sum - valence - shift, so a saturated atom pays nothing.", "Reactive", {})
PARAM(rev_over_preset, String, "stage1a", "rev-gfnff: built-in set of the over-coordination parameters (per-element p_over, over_shift, sigma valences). stage1a (default) = the placeholder set: p_over 0.3 for every element, over_shift 0.5, nominal sigma valences. fit2026-09-12 = the Levenberg-Marquardt fit against reference class C plus the GMTKN55 barriers, mirroring test_cases/revgfnff/params/rev_over_fit_2026-09-12.json; it stays opt-in until stage 3 re-measures the barriers. An explicit rev_over_p / rev_over_shift and the rev section of a -gfnff.param_file / -gfnff.param_json override document win over the preset.", "Reactive", {})
PARAM(rev_blend, Bool, true, "rev-gfnff stage 1b: blend the bonded terms of the old and the new topology while the transition pair crosses its weight window instead of swapping them at the event.", "Reactive", {})
PARAM(rev_bo3_center, Double, 1.6, "rev-gfnff stage 1b: centre of the TRANSITION coordinate switch in units of the covalent sum (x fat_i fat_j). The re-parametrisation of the neighbours blends in over rev_tr_begin..rev_tr_end of this switch, i.e. between 1.63x (1,3 pairs read 0.02) and 1.31x (equilibrium bonds read above 0.95); the pair's own well keeps the wide weight.", "Reactive", {})
PARAM(rev_bo3_width, Double, -8.0, "rev-gfnff stage 1b: steepness k of the transition coordinate switch (negative: 1 inside the centre).", "Reactive", {})
PARAM(rev_bo4_center, Double, 1.7, "rev-gfnff: centre of the REPULSION BLEND switch (b E_bonded + (1-b) E_nonbonded) in units of the covalent sum; 1 at a bond (0.99992 at 1.1x), ~0 at 1,3 and H-bond distances. Separate from the E_over switch, which a fit may soften.", "Reactive", {})
PARAM(rev_bo4_width, Double, -12.0, "rev-gfnff: steepness k of the repulsion blend switch.", "Reactive", {})
PARAM(rev_bo5_center, Double, 1.3, "rev-gfnff: centre of the repulsion blend switch of NON-BONDED-list pairs (units of the covalent sum): ~0 at 1,4 and H-bond distances, so nothing leaks at equilibrium; bonded-list pairs use rev_bo4_*.", "Reactive", {})
PARAM(rev_bo5_width, Double, -12.0, "rev-gfnff: steepness of the non-bonded repulsion blend switch.", "Reactive", {})
PARAM(rev_tr_begin, Double, 0.02, "rev-gfnff stage 1b: transition coordinate at which a forming pair starts its re-parametrisation (s = 0) and at which a breaking pair has finished it (s = 1); also the formation threshold of a fading well or of a 1,3 pair.", "Reactive", {})
PARAM(rev_tr_end, Double, 0.8, "rev-gfnff stage 1b: transition coordinate at which a formation is complete (s = 1) and below which a bond starts breaking (s = 0).", "Reactive", {})
PARAM(rev_tr_revert, Double, 0.75, "rev-gfnff stage 1b: a breaking transition still at s = 0 is undone once the coordinate climbs back above this value (hysteresis against vibrational chatter).", "Reactive", {})
PARAM(rev_tr_prebreak, Double, 0.5, "rev-gfnff stage 1b: a topology bond starts its breaking transition (s = 0) once its transition coordinate falls below this value; lower than rev_tr_end so that a hot bond vibrating around the formation end does not chatter.", "Reactive", {})
PARAM(rev_demote_cooldown, Int, 0, "rev-gfnff stage 1b: a transition interrupted below s = 0.5 is demoted (old topology restored, jump s dE) and its pair may not start again for this many scans; above 0.5 it is promoted (jump (1 - s) dE).", "Reactive", {})
PARAM(rev_bo13_form, Double, 0.1, "rev-gfnff stage 1b: a topological 1,3 pair becomes a bond (ring closure) once its bond order on the E_over switch exceeds this value; its transition then runs on that switch from here to 0.9.", "Reactive", {})
PARAM(rev_bo13_ordinary_join, Bool, false, "rev-gfnff stage 3a(ii) diagnostic: let a topological 1,3 pair join the bond list on the ORDINARY formation criterion rev_bo2_form with the ordinary transition window, instead of the special 1,3 window rev_bo13_form .. 0.9. The special window exists to stop a geminal pair from stealing valence early; it is keyed on the discrete graph bit 'shares a SETTLED neighbour', which can flip while the pair is already inside its window and then applies the formation as a hard swap at s = 1. Set this true to measure how much of the hot-MD jump tail that classification carries. DEFAULT OFF: the delivered scan behaviour is unchanged.", "Reactive", {})
PARAM(rev_bo13_guard, Bool, false, "rev-gfnff react scan, task 5j (Oct 2026): guard for topological 1,3 pairs (two atoms with a common SETTLED neighbour). With the guard on, such a pair becomes a formation candidate only once its bond order (bo2 switch) exceeds rev_bo13_form_guard instead of rev_bo13_form, and a 1,3 formation still at s = 0 is undone once the order falls below rev_bo13_revert_guard instead of rev_tr_begin. Reason: rev_bo13_form = 0.1 crosses at 1.611x the covalent sum, but the 1,3 distance of a heavy-atom pair in a 5- or 6-ring is 1.42-1.60x (an angle of 100-110 deg at the shared atom is 1.53-1.63x), so every ring 1,3 pair sits inside the formation window at its equilibrium geometry (caffeine react 300 K: 1.9 rebuilds per MD step from t = 0, the pairs C3-C5, C3-C6, N2-C5, N4-C6, N2-N4). A 1,3 pair that genuinely bonds (3-ring closure, H2 elimination from a geminal pair, 1,2-H shift) passes 1.31x on its way to 1.0x. DEFAULT OFF: bit-identical to the delivered scan. rev-only, read only in topology_mode react.", "Reactive", {})
PARAM(rev_bo13_form_guard, Double, 0.7, "rev-gfnff react scan, task 5j: formation threshold on the bond order (bo2 switch, centre 1.4, k -6) of a 1,3 pair while rev_bo13_guard is on. 0.7 crosses at 1.31x the covalent sum (angle ~82 deg at the shared atom), below the 1,3 distance of a 4-ring (1.41x at 90 deg) and of every larger ring or chain. The 1,3 transition window then runs from here to 0.9 (1.19x).", "Reactive", {})
PARAM(rev_bo13_revert_guard, Double, 0.5, "rev-gfnff react scan, task 5j: a 1,3 formation that has not left s = 0 is undone (demoted, no energy jump) once its bond order falls below this value while rev_bo13_guard is on. 0.5 = 1.40x the covalent sum, i.e. the hysteresis against rev_bo13_form_guard is 0.09x (0.14 A for C-C); a 4-ring 1,3 pair at its equilibrium (1.43x, order 0.43) is below it, so a pair that entered during a hot vibration and relaxed back is released instead of occupying a transition slot until r > 1.74x (rev_tr_begin).", "Reactive", {})
PARAM(rev_metal_form_guard, Bool, false, "rev-gfnff react scan (Nov 21, 2026, Claude Generated; AI-generated, machine-tested, human testing pending; PARAM default false = bitwise as before; since Nov 28, 2026 the revgfnff preset sets it true with -gfnff.topology_mode react (explicit flags win); revgfnff react only; docs/REV_GFNFF_PT_STORM.md): a non-bonded pair with a metal end (PeriodicTable::getMetalType != 0 for either atom: metal-ligand and metal-metal) becomes a formation candidate only once its bond order (bo2 switch) exceeds rev_metal_form_order instead of rev_bo2_form, its transition window runs on that switch from there to 0.9, and a formation still at s = 0 is undone once the order falls below rev_metal_revert_order (1.74x, as for every order-switch formation). Reason (measured on the Doebereiner Pt4 input): with the delivered thresholds formation (1.611x) and break (1.600x) coincide, and the bridging/hollow contacts of a ligand to the second and third metal atom sit permanently at 1.3-1.6x, inside the formation window that only completes at 1.19x; four such contacts fill rev_max_transitions, and every further scan snaps one at s = 0 (demote) and starts the next (tens of thousands of begin/demote pairs per 20 ps). The guard applies to fading wells and 1,3 pairs with a metal end as well (a fading well stays in the force field, weighted by w, until it re-forms or drops).", "Reactive", {})
PARAM(rev_metal_form_order, Double, 0.7, "rev-gfnff react scan, rev_metal_form_guard: formation threshold on the bond order (bo2 switch, centre 1.4, k -6) of a pair with a metal end. 0.7 crosses at 1.31x the fat-scaled covalent sum, i.e. at the 1.3x of the GFN-FF initial bond detection (and the rev_bo13_form_guard value of the 1,3 guard). Pt-H 2.17 A, Pt-O 2.60 A, Pt-Pt 3.41 A.", "Reactive", {})
PARAM(rev_metal_revert_order, Double, 0.02, "rev-gfnff react scan, rev_metal_form_guard: a metal-pair formation that has not left s = 0 is undone (no blend jump at s = 0) once its bond order falls below this value. 0.02 = 1.74x the covalent sum, the revert distance of every other order-switch formation (rev_tr_begin). Measured (docs/REV_GFNFF_PT_STORM.md): 0.5 (1.40x) undid formations of contacts that are still close, and the slot regeneration at that geometry cost up to 58 kJ/mol per revert (sum |dE_jump| 1682-2242 kJ/mol per 20 ps against 251-440 at 0.02, n = 2). Must lie below rev_metal_form_order.", "Reactive", {})
PARAM(rev_bo13_valence, Bool, true, "rev-gfnff react scan, task 5j-b (Oct 2026): gate the FORMATION of a topological 1,3 pair (two atoms with a common SETTLED neighbour) on free valence instead of on distance alone. With the gate on, a 1,3 pair can become a formation candidate only if the free valence free_i = Val_Z(i) - sum_k o_ik (nominal sigma valence of revValence() minus the sum of the continuous bond orders 1 + pi_Hueckel * (sp-sp ? 2 : 1) of the atom's SETTLED bonds) satisfies rev_bo13_valence_rule with the threshold rev_bo13_valence_free; the order threshold itself (rev_bo13_form, or rev_bo13_form_guard with rev_bo13_guard) is unchanged. Reason: the 1,3 pairs of a saturated ring (caffeine, benzene, pyridine: every atom has free valence <= 0.2 once the pi orders are counted) rest inside the distance window (1.42-1.60x) and rattle from t = 0, whereas the 1,3 pairs that genuinely bond have a radical or cation centre with a whole valence free (trimethylene ends, homoallyl C1, the ethyl-cation C2). The decision reads only topology constants (bond list, Hueckel orders of the cached topology), so the energy function of a fixed topology is untouched. DEFAULT ON since Oct 23, 2026 (false = the ungated scan of before). rev-only, read only in topology_mode react; single points and topology_mode constant are unaffected. By construction it blocks every 1,3 formation between two saturated atoms: geminal H-H (H2 loss from CH4, r2SCAN-3c 114-137 kcal/mol), H shifts inside a saturated ring (cyclopropane -> propene, TS 67.7 kcal/mol) and concerted eliminations (docs/REV_GFNFF_STAGE3A.md 2.6). Combinable with rev_bo13_guard (both must then allow the pair).", "Reactive", {})
PARAM(rev_bo13_valence_rule, String, "any", "rev-gfnff react scan, task 5j-b: which partner of a 1,3 pair must have free valence >= rev_bo13_valence_free while rev_bo13_valence is on. 'any' = at least one partner (radical/cation adds to a saturated partner: homoallyl 3-exo closure C1 onto the alkene C3, the 1,2-H shift of the ethyl cation where the H is saturated and C2 free); 'both' = both partners (only a diradical/dication closure: trimethylene). Static decision counts on the reference geometries are in test_cases/revgfnff_caffeine_react/REPORT_valenz.md.", "Reactive", {})
PARAM(rev_bo13_valence_free, Double, 0.5, "rev-gfnff react scan, task 5j-b: free-valence threshold of rev_bo13_valence. A radical/cation centre of C has 1.0 free, a carbonyl O of caffeine 0.05-0.2 (order of the C=O from the Hueckel), an aromatic C or N < 0, an allyl-cation terminal C ~0.3 (order 0.71 of each C-C). 0.5 sits between the integer free valence of a reactive centre and the fractional remainders of a conjugated or polar closed-shell system.", "Reactive", {})
PARAM(rev_well_form, String, "mg3", "rev-gfnff stage 3a(iii): the shape of the bond well. 'gauss' is the delivered GFN-FF form k_b exp(-alpha (r - r0)^2) multiplied by the reactive term weight - bit-identical to the state before this option. 'mg' and 'erfmorse' are the two curvature-pinned two-parameter forms of FABLE_REVIEW_2 B: both are E = -D (2y - y^2) with y = exp(-(a x + beta x^2)) resp. y = erfc((x - u)/sigma)/erfc(-u/sigma), x = r - r0, and both reproduce the delivered r_min AND the delivered force constant 2 alpha |k_b| BY CONSTRUCTION (a is a closed form, u a bisection), so only the depth scale s = D/|k_b| and the tail are fitted - per element pair, on the class-A r2SCAN-3c bond scans, against a charge-frozen rest (src/core/energy_calculators/ff_methods/rev_well_table.h, generated by scripts/revgfnff_wellfit.py). The delivered Gaussian is 19.2 kcal/mol RMS off the reference on the break side (median over 32 bond types); both new forms are 2.1. The term weight is NOT applied to these wells: they decay by themselves, so multiplying by it would truncate the tail that was just fitted. An element pair with no class-A data keeps the Gaussian and says so at verbosity 2. AI-FITTED, machine-tested only. DEFAULT mg from Sep 19 to Sep 22, 2026, when mg3 took over (see below); 'mg' remains available and reproduces that behaviour bit-for-bit. That first flip was made because mg and erfmorse are indistinguishable on the data and mg is the cheaper one (its a is a closed form where erfmorse needs a per-bond bisection, 1.42x the react-MD wall time before that bisection is cached). The flip buys class-A median rms 24.49 -> 19.50, median dev D_e -25.53 -> -12.74 kcal/mol and median dev r90 -0.330 -> -0.058 A, at an equilibrium bond-length shift of up to 0.0063 A and a pooled conformer/S66 guard MAD of 1.0341 -> 1.0439 kcal/mol. It does NOT touch plain -method gfnff (the whole rev path is gated on rev_enabled). The full benefit needs the stage-3b bond-order-resolved table - the delivered one is keyed on the ELEMENT PAIR, which is why the harness median lands at 19.50 and not at the 2.07 the per-system fit reaches. 'gauss' reproduces the pre-Sep-19 behaviour. OPT-IN, Sep 20, 2026: 'mg2' and 'mg3' are the same MG well with the curvature and the minimum FREED - four parameters per key (depth scale s, curvature scale ca, tail beta, and dr0, an offset added to the model's own dynamic r0), fitted the same way on the same class-A curves (rev_well_table_v2.h). ca = 1, dr0 = 0 is exactly 'mg'. 'mg2' is keyed on the element pair like 'mg'; 'mg3' is additionally keyed on the BOND ORDER and interpolates linearly between the single/double/triple fits of that pair at the pair's continuous order 1 + pibo * (both ends sp ? 2 : 1) - a topology constant inside one energy call, so it adds no geometry derivative and no switch. Neither changes what gauss|mg|erfmorse compute. DEFAULT mg3 since Sep 22, 2026 (operator decision, WORK_STATUS package 12): against mg it buys class-A harness median rms 22.15 -> 13.22, median dev D_e -14.32 -> -6.86 kcal/mol, median |b_model - b_r2SCAN-3c| over the 32 class-A bonds 0.0246 -> 0.0044 A, class D dE_MAD 5.152 -> 4.555 and grad_RMS 14.428 -> 11.313, rkt06 path rms 2.3788 -> 2.2665, at a pooled conformer/S66 guard MAD of 1.0439 -> 1.0547 kcal/mol (+0.011) and an equilibrium bond-length shift of 0.0212 A vs gauss (which moves TOWARDS the reference). The react-MD smoothness concern raised against mg3 in Sep 2026 was measured away in package 11: over 11700 paired-replicate trajectories (780 per arm and time step) neither mg2 nor mg3 is distinguishable from mg on the per-step tail at any time step. 'mg2' is the same accuracy family without the bond-order dimension and is equal-or-worse than mg3 on every measured row at the same guard cost. AI-FITTED, machine-tested only. OPT-IN, Nov 17, 2026 (G0 work package 1, Claude Generated): 'mixed' = the delivered Gaussian for every bond except the element pairs of rev_well_mixed_pairs (default H-O), which take the mg3 well (v3 H-O rows) with the depth set by rev_well_mixed_depth and the HB softening by rev_well_mixed_hb; docs/REV_GFNFF_STAGE3A.md section 2.7. AI-generated, machine-tested only. OPT-IN, Nov 18, 2026 (G0 third design, Claude Generated): 'sigmapi' = one form for every bond, no element-pair table: the delivered Gaussian as the equilibrium core (value, force and curvature of GFN-FF unchanged for relative stretches u = (r - r0)/(rcov_i + rcov_j) below rev_well_switch_begin), a Morse tail of the same curvature 2 alpha |k_b| beyond rev_well_switch_end (C2 smootherstep in between), and the depth set by the Pauling sigma/pi bond-energy law D = |k_b| (1 + lambda (n - 1))/n with n the continuous bond order and lambda = rev_well_pi_weight; the depth change enters the core as a constant (no force). The pairs of rev_well_mixed_pairs (default H-O) keep the 'mixed' well (v3 H-O rows at the Gaussian depth) as their core. docs/REV_GFNFF_STAGE3A.md section 2.8. 'strength' (Nov 18, 2026, G0 fourth design) = the sigmapi core and tail with the depth D = |k_b| (1 - p_pi pit/n - p_ring3 [3-ring]): pi bonds counted as localised bonds (valence-saturated pi order pit, rev_well_strength_pi) and three-membered rings weakened (rev_well_strength_ring3); docs/REV_GFNFF_STAGE3A.md section 2.9. AI-generated, machine-tested only. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets strength unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_pi_weight, Double, 0.70, "rev-gfnff G0 third design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form sigmapi): lambda, the energy of a pi bond in units of a sigma bond of the same pair (Pauling bond-energy/bond-order relation). GFN-FF's |k_b| grows linearly with the bond order (median |k_b|/n 86-105 kcal/mol for C-C, C-N, C-O, N-N, n = 1-3), i.e. lambda = 1; 0.70 is the mean of the class-A r2SCAN-3c depth ratios s(n)/s(1) of C-C (0.71, 0.68) and C-N (0.64, 0.75); experiment (C-C 83, C=C 146 kcal/mol) gives 0.76. 1.0 = the GFN-FF depth (tail only). docs/REV_GFNFF_STAGE3A.md section 2.8.", "Reactive", {})
PARAM(rev_well_switch_begin, Double, 0.20, "rev-gfnff G0 third design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form sigmapi): relative stretch u = (r - r0)/(rcov_i + rcov_j) (GFN-FF covalent radii, element constants) below which the well is exactly the GFN-FF Gaussian (minus the constant depth change). 0.20 lies above 99 % of the 29163 bonds of the GMTKN55 structures that are not transition states (u_99 = 0.159, median 0.105: GFN-FF bonds sit on the Gaussian's outer slope, balanced by the bonded repulsion). docs/REV_GFNFF_STAGE3A.md section 2.8.", "Reactive", {})
PARAM(rev_well_switch_end, Double, 0.40, "rev-gfnff G0 third design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form sigmapi): relative stretch u above which the well is the pure Morse tail -D (2y - y^2), y = exp(-a (r - r0)), a = sqrt(alpha_eff |k_b| / D). Must exceed rev_well_switch_begin. docs/REV_GFNFF_STAGE3A.md section 2.8.", "Reactive", {})
PARAM(rev_well_tail_match_skip_h, Bool, false, "rev-gfnff RWP-Q Q17 (Dec 23, 2026; opt-in for plain gfnff and presets b1s/b0, AI-generated, machine-tested only; docs/REV_GFNFF_Q17_TAIL_MATCH_SKIP_H_2026-12-23.md): on every form-6 bond WITHOUT a hydrogen end (rev_well_form sigmapi and strength) the Morse range a of the tail is chosen so that the tail has recovered at the switch end x_e = rev_well_switch_end (rcov_i + rcov_j) the same share of its depth as the GFN-FF Gaussian there, (1 - exp(-a x_e))^2 = 1 - exp(-alpha x_e^2), instead of the curvature-pinned a = sqrt(alpha |k_b| / D), which makes the stretch curve flatten and turn over between 1.15 and 1.25 r_e (Q16 tail match, docs/REV_GFNFF_Q16_STRETCH_TAIL_AND_ANION_BOND_FACTOR_2026-12-22.md section 1); below rev_well_switch_begin the well is unchanged; a bond with an H end keeps the curvature-pinned range, so X-H wells (shared-proton complexes, proton-transfer scans) stay as in b2. The Q16 switch for all bonds (rev_well_tail_match) was removed on Dec 14, 2026 (operator decision). Inputs: the GFN-FF pair exponent alpha and the covalent radii; element-pair restriction, no new number. false = bit for bit the earlier well. PRESET (Dec 12, 2026, operator decision, docs/REV_GFNFF_Q23_PRESET_SKIP_H_2026-12-12.md): -method revgfnff sets true (only with the well form strength) unless the flag is given (rev_preset b2; b1s and b0 keep false); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_strength_pi, Double, 0.40, "rev-gfnff G0 fourth design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form strength): p_pi = 1 - E_pi/E_sigma, the share of the GFN-FF depth that a LOCALISED pi bond loses, D = |k_b| (1 - p_pi pit/n - p_ring3 [3-ring]) with n the continuous bond order and pit the valence-saturated pi order pit = (n - 1)(c_i/max(V_i, c_i) + c_j/max(V_j, c_j))/2 (V_i = pi valence of atom i, c_i = 1, 2 for sp C/N). 0.40 from a leave-one-set-out fit of the GFN-FF reaction-energy errors (23 GMTKN55 sets, 0.33-0.39 for every left-out set; class-A r2SCAN-3c depth ratios give 0.31). 0 = the GFN-FF depth. docs/REV_GFNFF_STAGE3A.md section 2.9; PRESET (Dec 6, 2026, operator decision): -method revgfnff sets 0.555 (only with the well form strength) unless the flag is given (rev_preset b2; b1s and b0 keep 0.40, docs/REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_strength_ring3, Double, 0.12, "rev-gfnff G0 fourth design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form strength): p_ring3, the share of the GFN-FF depth that a bond in a three-membered ring of C/N/O/Si/P/S loses. GFN-FF raises |k_b| of such a bond by 18 % (ring factor, a stiffness correction), although the bent bond is weaker (cyclopropane strain 27.5 kcal/mol). 0.12 from the same fit (0.09-0.15 equivalent within the scatter; 0.153 would remove the ring factor exactly). 0 = off. docs/REV_GFNFF_STAGE3A.md section 2.9.", "Reactive", {})
PARAM(rev_well_strength_ring4, Double, 0.0, "rev-gfnff RWP2 prototype (Dec 5, 2026, AI-generated, machine-tested; only read by rev_well_form strength; OPT-IN, 0 = off = the strength depth bit-for-bit): p_ring4, the share of the GFN-FF depth that a bond whose smallest ring has four members loses (the bonds that carry the ring factor 1.08, any elements), the 4-ring analogue of rev_well_strength_ring3. GFN-FF raises |k_b| of such a bond by 8 % (ring factor 1 + 0.02 (6 - 4)^2, a stiffness correction), although the bond is strained (cyclobutane strain 26.5 kcal/mol, from memory, unchecked). 0.074 removes the ring factor exactly; leave-one-set-out emulation together with rev_well_strength_pi 0.555 gave 0.028-0.084 (n = 20 reactions with 4-rings outside MB16-43, thin). docs/REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md; PRESET (Dec 6, 2026, operator decision): -method revgfnff sets 0.074 (only with the well form strength) unless the flag is given (rev_preset b2; b1s and b0 keep 0); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_strength_ionic, Double, 0.0, "rev-gfnff G0 fifth design (Nov 18, 2026, AI-generated, machine-tested; only read by rev_well_form strength; OPT-IN, 0 = off = the strength depth bit-for-bit): P in kcal/mol, the Pauling ionic-resonance depth added to a bond between two non-metals, D = |k_b| g + P (chi_i - chi_j)^2 (Pauling electronegativities; Pauling, J. Am. Chem. Soc. 54 (1932) 3570, P = 23.06 kcal/mol in his scale). GFN-FF's k_b carries no electronegativity difference (fc = bond_i bond_j ringf bstrength fqq ...), and the W4-11 atomisation errors fall with sum (dchi)^2 at -18 to -21 kcal/mol per unit (n = 140). Bonds with a metal end are excluded (their ionic energy is the EEQ Coulomb term). Suggested 8 (leave-one-set-out 7-14 with rev_well_strength_ionic_h false). docs/REV_GFNFF_STAGE3A.md section 2.10. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets 8 (only with the well form strength) unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_strength_ionic_h, Bool, false, "rev-gfnff G0 fifth design (Nov 18, 2026, AI-generated, machine-tested; only read with rev_well_strength_ionic > 0): also apply the ionic-resonance depth to X-H bonds (not to the pairs of rev_well_mixed_pairs, default H-O: they keep the mixed core at the Gaussian depth and never read the depth factor). Default false: on X-H bonds it raises the proton- and hydrogen-transfer barriers (PX13, WCPT18, PArel, TAUT15; emulated +1 to +40 kcal/mol MAD) because the transition-state X...H...Y bonds carry less of the added depth than the reactant bond. docs/REV_GFNFF_STAGE3A.md section 2.10.", "Reactive", {})
// INACTIVE (2026-12-13): Q5 acceptance criteria missed and no default candidate (operator, Dec 13, 2026; docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md); kept for cli_gfnff_24, deletion later (B1 and B2 not met), rev_well_ionic_xh
PARAM(rev_well_ionic_xh, Bool, false, "rev-gfnff (Dec 7, 2026, opt-in, AI-generated, machine-tested only; only read with rev_well_form strength and rev_well_strength_ionic > 0; false = bitwise the state before; docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md): the Pauling ionic depth P (chi_i - chi_j)^2 on EVERY X-H bond, including the pairs of rev_well_mixed_pairs (default H-O), whose mixed core otherwise keeps the Gaussian depth: their depth scale becomes s + P (chi_i - chi_j)^2 / |k_b| (curvature and minimum offset of the core unchanged, the deeper well relaxes the O-H bond by less than 1 mA). Implies rev_well_strength_ionic_h for the other X-H bonds. Element-pair quantity (Pauling chi of both ends), no group table. Motivation: in b2 the ionic depth acts on C-X but not on H-X, which doubles the neutral metathesis error N (CH3Y + HX -> HY + CH3X) against gfnff (docs/REV_GFNFF_REACTANT_ERROR_DECOMPOSITION_2026-12-06.md). Cost named in rev_well_strength_ionic_h: proton- and hydrogen-transfer barriers.", "Reactive", {})
PARAM(rev_tm_x_depth, Double, 0.0, "rev-gfnff transition-metal prototype (Nov 18, 2026, Claude Generated; AI-generated, machine-tested, human testing pending; OPT-IN, 0 = off = bitwise as before; revgfnff only, every rev_well_form except gauss): additional well depth D_X in kcal/mol per X-type (one-electron, covalent) valence of a bond between a transition metal (metal_type 2, mtyp 4; group 1/2 and main-group metals never) and a ligand atom. Classification after the covalent bond classification (M. L. H. Green, J. Organomet. Chem. 500 (1995) 127): delete every transition-metal atom; a ligand fragment with an odd electron count (sum of Z, neutral-ligand convention) carries one X valence, shared equally by its bonds to transition metals (hydride, halide, alkyl, aryl, acyl, alkoxide, thiolate; Cp 1/5 per bond, mu-Cl 1/2 per bond); an even fragment is L (CO, PR3, amine, nitrile, NHC carbene, olefin, arene, eta2-H2). Blind spot: X2 ligands of even electron count (oxo, imido, alkylidene, metallacycles) count as L. The depth enters the curvature-pinned sigmapi kernel, D = |k_b| g + D_X x_w + D_L l_w: below rev_well_switch_begin a constant (force and curvature of GFN-FF unchanged), beyond rev_well_switch_end a Morse tail of the same curvature. FITTED TO MOR41 ONLY (41 reactions, DLPNO-CCSD(T)), no independent metal data: best value 46.5 (fold A 46.8, fold B 45.2); MOR41 MAD 58.49 -> 33.9, 2-fold cross-validated 34.1. No electronegativity, |k_b|, metal-CN or bond-length law did better out of sample. Refit on new data from the CLI. docs/REV_GFNFF_STAGE3A.md section 2.11.", "Reactive", {})
PARAM(rev_tm_l_depth, Double, 0.0, "rev-gfnff transition-metal prototype (Nov 18, 2026, Claude Generated; AI-generated, machine-tested; OPT-IN, 0 = off): additional well depth D_L in kcal/mol per L-type (dative, two-electron) valence of a transition-metal-ligand bond, l_w = (1 - x_w) per sigma bond and (1 - x_w)/2 per side-on bond (ligand atom with a neighbour bound to the same metal: eta2-olefin = 1 L, eta6-arene = 3 L, Cp = 2 L); see rev_tm_x_depth for the classification and the kernel. Default 0: on MOR41 a second depth did not improve the cross-validated MAD (36.7 against 34.1 with D_X alone, n = 41). Provided for refits on new metal data. docs/REV_GFNFF_STAGE3A.md section 2.11.", "Reactive", {})
PARAM(rev_well_mixed_pairs, String, "H-O", "rev-gfnff G0 (Nov 17, 2026, AI-generated, machine-tested; only read by rev_well_form mixed and sigmapi): comma-separated element pairs (e.g. H-O,H-H) whose bonds take the mg3 well; every other bond keeps the delivered GFN-FF Gaussian bit-for-bit. A pair is selected for all its bond orders, so the choice does not depend on the continuous bond order (no switch). Unknown symbols are an error.", "Reactive", {})
PARAM(rev_well_mixed_depth, String, "gauss", "rev-gfnff G0 (Nov 17, 2026, AI-generated, machine-tested; only read by rev_well_form mixed): depth of the selected mg3 wells. gauss = D = |k_b|, the Gaussian's own depth (s = 1); the mg3 minimum and curvature are unchanged by this, only the depth and the anharmonic shape. mg3 = the fitted depth scale s of the table (H-O: s = 1.55, i.e. +48 kcal/mol per O-H bond against the Gaussian at a typical k_b, which is what moves isomerisation energies). docs/REV_GFNFF_STAGE3A.md section 2.7.", "Reactive", {})
PARAM(rev_well_mixed_hb, Bool, true, "rev-gfnff G0 (Nov 17, 2026, AI-generated, machine-tested; only read by rev_well_form mixed; default true = the measured best mixed arm, docs/REV_GFNFF_STAGE3A.md 2.7): carry the delivered hydrogen-bond softening of an X-H donor bond (egbond_hb, alpha -> (1 - 0.1 hb_cn_H) alpha) into the selected mg3 wells as a -> a sqrt(1 - 0.1 hb_cn_H), with its gradient. The mg3/v3 forms never had it. docs/REV_GFNFF_STAGE3A.md section 2.7.", "Reactive", {})
PARAM(rev_well_mixed_hb_min_ring, Int, 0, "rev-gfnff G0 (Nov 18, 2026, AI-generated, machine-tested; read by rev_well_form mixed, sigmapi and strength with rev_well_mixed_hb true; OPT-IN, 0 = off = every contact softens, bitwise as before): bridge-ring rule of the hydrogen-bond softening of the H-O core. An intramolecular X-H...B contact that closes a ring of fewer than this many atoms (H included; ring = bond-graph distance donor..B + 2) is left out of the softening count hb_cn_H of that core: the softening is the image of the red shift of the X-H stretch, which needs a near-linear contact (Badger-Bauer), and 5- and 6-membered bridges (vicinal and 1,3-diols, the sugar ring hydroxyls) are bent. Suggested 7 (5- and 6-ring contacts off, 1,4-butanediol 7-ring and every intermolecular contact kept). Measured: SCONF 2.32 -> 1.94, sugar DLPNO Spearman train/test 0.67/0.40 -> 0.69/0.41, BUT14DIOL 1.16, PCONF21 1.70 -> 1.69, WATER27 7.42 unchanged; costs ICONF 3.11 -> 3.18, UPU23 2.86 -> 2.93 (MAD kcal/mol, rev_well_form strength). docs/REV_GFNFF_STAGE3A.md section 2.10. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets 7 (only with the well form strength) unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_well_table, String, "v3", "rev-gfnff H-O well row (Nov 11, 2026, AI-generated, machine-tested; default v3 since Nov 11, 2026 on operator decision): v3 = the H-O row re-solved against relaxed r2SCAN-3c O-H lengths and keyed on the oxygen environment (water-like, C-bound, O/N-bound) instead of the bond order; v2 = the free-curvature rows (mg2/mg3) as shipped until then, whose O-H minimum is 0.03-0.05 A too short; only H-O bonds differ. docs/REV_GFNFF_STAGE3A.md 2.3.1, REV_GFNFF_TODO #24.", "Reactive", {})
PARAM(rev_well_ho_dr0, Double, -9.0, "DIAGNOSTIC (Nov 11, 2026): when > -8, replaces the r0 offset dr0 [A] of every H-O bond well (mg2/mg3 forms); used to solve the v3 rows.", "Reactive", {})
PARAM(rev_well_ho_ca, Double, -9.0, "DIAGNOSTIC (Nov 11, 2026): when > -8, replaces the curvature scale ca of every H-O bond well (mg2/mg3 forms).", "Reactive", {})
PARAM(rev_well_order_override, Double, -1.0, "rev-gfnff stage 3b DIAGNOSTIC: force every bond's continuous bond order to this value instead of the one the FT-HMO pi order gives, so the bond-order-resolved well table (rev_well_form mg3) can be scanned in its own interpolation variable. Negative (the default) leaves the computed order alone and the run is bit-identical to not passing the flag. It exists because the order is a TOPOLOGY quantity and cannot otherwise be varied continuously from outside: with it, dE/d(order) is measurable by finite differences and the claim that the well responds to a drifting pi order proportionally (never in a step) is a measurement rather than an argument. Only mg3 reads it. Not for production use.", "Reactive", {})
PARAM(rev_share_form, String, "conserving", "rev-gfnff stage 3a(ii): which valence-share formula multiplies the bond well. 'delivered' is the left-over rule c_ij = 1/2 (f_i + f_j) with f_i = clip((Val_i - sum_{k != j} w_ik)/w_ij): every pair asks how much of atom i's valence the OTHER partners left over, so with a term weight of ~1 on every partner ONE partner too many makes every pair of that atom see nothing left and the atom hands out 0 of its valences - the measured cause of the artificial radical adducts (a free H that hits a saturated C, N or O lands 54-107 kcal/mol below the r2SCAN-3c reference). 'conserving' is FABLE_REVIEW_2 A.5: f_i = min(1, Val_i / S_i) per ATOM with S_i the atom's whole claim sum, c_ij = f_i f_j (the product, not the mean - with the mean the rkt06 exchange transition state gets c = 0.75 and the path breaks), so sum_j f_i w_ij = min(Val_i, S_i) exactly and an over-coordinated atom SPREADS its valence instead of forfeiting it. In that mode the excess budget is also granted by CHARGE instead of by element: Val_i = Val_Z + min(G(S_i - Val_Z), X_i) with X_i = 0 for H and F, 1 for group 13, 6 - Val_Z for period >= 3 groups 15-17, and the clipped positive topological charge of the atom plus its H partners otherwise - what separates NH4+ from NH3 + H is the electron count, and the charge is the only electron-count information a force field has, plus the donor rule of -gfnff.rev_share_donor_rule. DEFAULT conserving since Sep 19, 2026 (operator decision): with the donor rule the dative/ylide regression that held the flip back is 0.00 kcal/mol, and the mode removes the artificial radical adducts (class-C dev min -87..-107 -> -1.5..+0.0 kcal/mol) and takes the 20-cell react-MD grid from 487 to 72 per-step events >= 50 kJ/mol. 'delivered' reproduces the pre-Sep-19 behaviour.", "Reactive", {})
PARAM(rev_share_min_width, Double, 0.1, "rev-gfnff stage 3a(ii), rev_share_form conserving only: half-width (in units of Val/S) of the C1 smooth min that replaces min(1, x). The min is EXACTLY 1 for x >= 1 - so a saturated equilibrium atom keeps a share factor of literally 1.0 and its term stays bit-identical - and EXACTLY x for x <= 1 - width, so valence conservation is exact where the share bites; only the corner between the two is rounded by a cubic. Smaller values follow min(1, x) more closely at the price of a stiffer force through the join.", "Reactive", {})
PARAM(rev_share_donor_rule, Bool, true, "rev-gfnff stage 3a(ii), rev_share_form conserving only: grant the excess budget X_i >= 1 to an atom that DONATES into a dative bond. The charge rule cannot see one - a dative bond puts a whole valence into the acceptor's empty orbital while the donor's EEQ charge stays near +0.2 - so without this rule an amine borane's nitrogen gets Val ~ 3.2 against S ~ 4 and all four of its wells are scaled by ~0.8, measured as +73 to +110 kcal/mol on H3N-BH3, H3N-O and H3N-CH2 where the delivered share is inert. An atom qualifies if, in the corner being evaluated, it has a partner that is either a group-13 element (B, Al: an empty p orbital, which no bond count can reveal) or an atom carrying FEWER partners than its own nominal sigma valence, i.e. a free coordination site (the amine oxide's one-coordinate O, the ylide's three-coordinate C). The grant is a maximum against the charge rule, never a replacement, and it applies only where the charge rule decides - group 13 and the period >= 3 octet expansion already carry a larger cap. Both tests read the corner's own bond list, so the cap stays a per-corner constant with no chain rule. Costs nothing at equilibrium (the cap is only reachable once an atom claims MORE than its nominal valence) and nothing on a radical adduct (a one-coordinate H is not deficient). DEFAULT ON; false is the ablation arm.", "Reactive", {})
PARAM(rev_budget_fix_h, Bool, true, "rev-gfnff stage 3a(ii): hydrogen keeps its nominal valence 1 in the share budget - never hypervalent. The alternative rule (false) gives every atom Val_i = Val_Z + softplus(settled count - Val_Z), so an H that sits between two partners (a just-formed H2 still bonded to its carbon) gets Val_H -> 2 as soon as the H-H tight bond order crosses the settled window, and BOTH its wells jump from half share to full share in one step - the measured origin of the hot react-MD blow-ups. A hydrogen has ONE valence; a bridging H is a 3c-2e bond whose two partial wells must SHARE it. With the flag on, Val_H = 1 exactly and its derivative channel is zero; every other element keeps the softplus budget. DEFAULT ON since Sep 18, 2026: on the 20-cell react-MD grid it removes both runaways (max per-step dEpot 2593.6 -> 59.3 kJ/mol, T_max 1.6e8 -> 8306 K, hard swaps 5 -> 0) and no falsifier moves (equilibria, hypervalent ions, BF4-, rkt06 all bit-identical). false reproduces the pre-Sep-18 behaviour.", "Reactive", {})
PARAM(rev_pair_validity, Bool, false, "rev-gfnff pair-validity gate (FABLE_BOND_STATE_2.md sec 2.1-rev): a per-corner, geometry-free veto on a listed bonded pair (i,j) that is a closed-shell repulsion rather than a bond - true unless one end has a free valence slot (n_other < Val_Z + cap, the SAME per-atom budget cap the conserving valence share computes, FFWorkspace::shareCapForAtom), or is a metal, or is a proton bridging two lone-pair atoms (an X-H-Y 3c-4e bridge), or the pair is a doubly-bridged M...M diagonal alongside >= 2 pure H bridges, or the pair shares a metal/deficient neighbour (a sigma complex, e.g. Kubas eta2-H2), or the pair's local shell carries >= 0.5 e of Phase-1 topological charge (a cationic 3c-2e bond, H3+/CH5+). An invalid pair is removed from that corner's own topology and the corner is REGENERATED from the reduced bond list (hybridisation, angles, torsions, pi-systems, Phase-1 EEQ all freshly derived, exactly as if the pair had never been perceived) - not merely zeroed in the bond energy, since the reference test (a compressed BF4- probe) requires the reduced corner's hybridisation and EEQ to match a naturally 4-bonded topology bit-for-bit. Fixes the compressed-BF4- artefact (a fresh 10-bond perception, six spurious F...F contacts alongside the four genuine B-F bonds, scores hundreds of kcal/mol above the same force field's own 4-bond evaluation) and the geminal H...H well of a hot react-MD trajectory (an artefact bond between two already-saturated hydrogens of the same carbon, which re-parametrises the sibling C-H bonds). DEFAULT OFF: a rev-gfnff research mechanism, not a port-fidelity change, bit-identical when off (verified over GMTKN55+MOR41+S30L-CI, 2647 structures, 0 moved) and on every already-valid reference structure with it on. See docs/REV_GFNFF_STAGE3A.md and test_cases/revgfnff/_log/PAIR_VALIDITY_IMPL_STATUS.md.", "Reactive", {})
PARAM(rev_h_scope, Bool, false, "rev-gfnff Q5 (FABLE_BOND_STATE_2.md sec 7.6, 'H-scope'): master switch for the hydrogen-perception rule set. A bridging hydrogen (an X-H-Y 3c-4e/3c-2e bond, a migrating H) is given hyb=1 ('sp') by the topology perception today, which lets it trigger four rules meant for a genuine sp centre: the bsmat[1][*] bond-strength column instead of the terminal-H bsmat[hyb_X][0] (H1), 3-ring/fxh membership through the bridge triangle (R1), an angle centred on the bridging H with theta0=180 (H2), and counting as an sp/sp2 picon neighbour for pi-conjugation (P1, a structural consequence of H1 with no separate switch). All four are per-corner constants (element + partner count + the corner's own ring/pi membership), so a change is carried by the existing s-blend with no new derivative. Subsumes rev_h_not_sp for real hydrogen (once hyb(H)=0 always, rev_h_not_sp's is_bridge/0.30-scaling test becomes structurally unreachable for Z==1); rev_h_not_sp itself is kept, unchanged, as the narrower mechanism reachable when rev_h_scope_h1 is off. Sub-switches rev_h_scope_h1/h2/r1 are ablation arms, read only when this is true. DEFAULT OFF: bit-identical over GMTKN55+MOR41+S30L-CI (2647 structures) when off; touches exactly the 80 structures with a genuinely 2+-coordinate hydrogen when on, none other. See docs/REV_GFNFF_STAGE3A.md and test_cases/revgfnff/_log/H_SCOPE_IMPL_STATUS.md.", "Reactive", {})
PARAM(rev_h_scope_h1, Bool, true, "rev-gfnff Q5 'H1' (only read when rev_h_scope is true): every atom with Z==1 gets hyb=0, whatever its partner count (tests the ELEMENT, not the periodic group - the grp==1 branch that also covers Li/Na/K stays reachable for those). X-H bond strength = bsmat[hyb_X][0], the same value a terminal H on that X gets; H-H is unchanged (already a pure Z==1&&Z==1 special case, bstren[1]=1.00).", "Reactive", {})
PARAM(rev_h_scope_h2, Bool, true, "rev-gfnff Q5 'H2' (only read when rev_h_scope is true): no GFN-FF angle term is ever centred on a Z==1 atom. Needed together with H1 - H1 alone gives a spurious tetrahedral theta0=109.5 deg at a bridging H (tried and rejected once before this Q5 work, see the note in determineHybridizationFortran).", "Reactive", {})
PARAM(rev_h_scope_r1, Bool, true, "rev-gfnff Q5 'R1' (only read when rev_h_scope is true): ring enumeration excludes every Z==1 atom entirely - no ringf and no 3-ring fxh correction reaches any bond of a hydrogen-bridged ring, including the bridging bonds themselves (fxh is keyed on the heavy atom's own ring membership, so excluding H from ring perception clears it for every bond of that heavy atom at once, bridging and sibling alike).", "Reactive", {})
PARAM(rev_max_transitions, Int, 4, "rev-gfnff stage 1b: transitions blended at the same time (2^k topology corners are evaluated per step); a further event snaps the transition closest to either end of its window.", "Reactive", {})
PARAM(rev_bo_form, Double, 0.05, "rev-gfnff react scan: a non-bonded pair (never a 1,3 pair) joins the bond list once its term WEIGHT exceeds this value, i.e. where its terms are still ~0.", "Reactive", {})
PARAM(rev_bo_break, Double, 0.02, "rev-gfnff react scan: a bond leaves the list once its term weight falls below this value.", "Reactive", {})
PARAM(rev_form_switch, String, "order", "rev-gfnff react scan: which switch decides that a non-bonded pair BECOMES a bond. order (default, Sep 12, 2026) = the narrow bond-order switch rev_bo2_* at the threshold rev_bo2_form, i.e. the switch that already reads ~0 at 1,3 and hydrogen-bond distances; the new pair's own well then enters through the transition blend (s) instead of at once, so the join stays energy-neutral. weight = the previous behaviour: the WIDE term-weight switch rev_bo_* at rev_bo_form, which still reads above 0.05 out to 2.31x the covalent sum and therefore joins hydrogen bonds and van-der-Waals contacts (water dimer: 18 formations/ps, Epot 4 kcal/mol below the static run).", "Reactive", {})
PARAM(rev_bo2_form, Double, 0.1, "rev-gfnff react scan: formation threshold on the NARROW bond order (rev_bo2_*) for rev_form_switch = order. 0.1 crosses at 1.611x the covalent sum, which is the non-rev react formation factor (1.6) and the radius at which a bond starts breaking (transition coordinate 0.5 at 1.600x), so formation and break are symmetric; the water dimer reads 3.9e-4 at its H...O and 9.7e-7 at its O...O contact.", "Reactive", {})
PARAM(rev_over_p, Double, 0.3, "rev-gfnff: default over-coordination prefactor p_Z in Eh (per-element values via the rev.p_over override).", "Reactive", {})
PARAM(rev_over_k, Double, 10.0, "rev-gfnff: softplus steepness of the over-coordination penalty.", "Reactive", {})
PARAM(rev_tors_occo_gauche, Double, 0.0, "rev-gfnff sugar torsion candidate (Nov 13, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default 0 = off, no effect in plain gfnff): gauche-effect term on every O-C(sp3)-C(sp3)-O quartet (ring and acyclic), an additional GFN-FF torsion entry with n = 2, phi0 = 90 deg and V = this value in kcal/mol, i.e. E = V (1 + cos 2 phi) with V normalised by the three-bond damping at ideal distances, so anti and syn cost 1.5 V more than gauche at equilibrium geometries. Models the n(O) -> sigma*(C-O) hyperconjugation GFN-FF lacks on ring bonds (its n = 1 extra torsion is acyclic only). Docs: docs/REV_GFNFF_SUGAR_TORSION.md.", "Reactive", {})
PARAM(rev_tors_anomeric, Double, 0.0, "rev-gfnff sugar torsion candidate (Nov 13, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default 0 = off, no effect in plain gfnff): generalised anomeric term on every O-C-O-R quartet whose central sp3 carbon carries both oxygens (acetal carbon: endo C5-O5-C1-O1 and exo O5-C1-O1-CMe of a glycoside), n = 2, phi0 = 90 deg, V = this value in kcal/mol: gauche O-C-O-R is favoured over anti by 1.5 V. Docs: docs/REV_GFNFF_SUGAR_TORSION.md.", "Reactive", {})
PARAM(rev_share_onium_rule, Bool, true, "rev-gfnff, rev_share_form conserving only (Oct 2026): grant the excess budget X_i >= 1 to an ammonium/oxonium centre - N with exactly 4, O with exactly 3 partners in the corner - in a closed-shell system (uhf 0, even electron count), when no partner is a metal, no partner is itself over-coordinated, and the atom's bond-list component is a cation (rounded topological charge >= +1, or an odd electron count, i.e. the cation of a neutral ion pair; a dication with two counter-anions is not seen). The charge rule cannot see these centres (the +1 of NR4+ sits on the alkyl hydrogens; in a neutral ion pair GFN-FF gives every fragment charge 0), so they were scaled to 3/4 resp. 2/3 on all their wells and paid ~42 kcal/mol over-coordination at equilibrium. false = the behaviour before (legacy). See test_cases/revgfnff_share_onium/REPORT_onium.md.", "Reactive", {})
PARAM(rev_over_budget, Bool, true, "rev-gfnff: the over-coordination valence is Val_Z plus the conserving share's excess-budget cap (charge, donor rule, group 13, octet expansion of period >= 3). false = the bare nominal valence (legacy, penalises NH4+/H3O+/BF4-/ClO4- at equilibrium).", "Reactive", {})
PARAM(rev_over_metal_pairs, Bool, false, "rev-gfnff: count pairs with a metal end in the over-coordination sums. false (default): a metal contact is not a sigma partner (the b2 radius scales with the metal rcov and reads a whole binding pocket as over-coordination). true = legacy.", "Reactive", {})
PARAM(rev_share_halogen_donor, Bool, false, "rev-gfnff prototype K1 (Nov 18, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default false = bitwise the state before; needs rev_share_donor_rule and rev_share_form conserving; no effect in plain gfnff): a third acceptor test of the donor rule. An N or O becomes a dative donor (share cap X_i >= 1) when a partner in the corner is a period >= 3 element of main groups 15-17 (P, S, Cl, As, Se, Br, I, ...) that carries more partners than its nominal sigma valence - the hypervalent 3c-4e acceptor of a halogen-bond complex such as H3N...BrF or H3N...IF, where N-Br/N-I counts as a bond. Without it the N claims 4 partners against Val 3 and all four of its wells are scaled by ~0.77. Through rev_over_budget the same cap raises the E_over valence of that N/O. See docs/REV_GFNFF_RULES_OVERVIEW.md. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_over_exclude_halogen_pairs, Bool, false, "rev-gfnff prototype K2 part (Nov 18, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default false = bitwise the state before; no effect in plain gfnff): pairs of N, O or F with Cl, Br or I do not enter the over-coordination sums (bo_mult 0, as rev_over_metal_pairs does for metals). The b2 bond order counts the halogen-bond contact N...X / F...I as a sigma partner and charges it as over-coordination. The covalent X-O and X-F bonds of these element pairs leave the sums as well (the halogen keeps its octet-expansion budget anyway). Prototype K2 = this switch plus rev_share_halogen_donor. See docs/REV_GFNFF_RULES_OVERVIEW.md. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_share_h_first, Bool, false, "rev-gfnff proton-transfer prototype P1 (Nov 18, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default false = bitwise the state before; needs rev_share_form conserving and rev_budget_fix_h; no effect in plain gfnff): the H-first valence share. A hydrogen's single valence is split over its partners first (f_H = min(1, 1/S_H)); a non-H atom then counts an H partner only by the fraction f_H it receives, S_i = sum_j w_ij g_ij f_j (H partners), so a 3c-4e X-H-Y bridge (proton-transfer transition state, FHF-, Zundel H5O2+) does not make X or Y over-coordinated and does not scale their other (spectator) bonds. Bond-order conservation: each half bond counts 1/2 at both ends. Analytic gradient through f_H(S_H). See docs/REV_GFNFF_RULES_OVERVIEW.md. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_share_halonium_rule, Bool, false, "rev-gfnff proton-transfer prototype P2 (Nov 18, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default false = bitwise the state before; needs rev_share_form conserving; no effect in plain gfnff): a fluorine with exactly 2 partners in a closed-shell cationic bond-list component (rounded topological charge >= +1 or an odd electron count; no metal partner) gets the share cap X >= 1, like the onium rule for N with 4 and O with 3 partners: R2F+ and RFH+ are isoelectronic with R2O and carry two bonds. Cl, Br and I already carry the octet-expansion cap. Through rev_over_budget the same cap raises the E_over valence. See docs/REV_GFNFF_RULES_OVERVIEW.md. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_share_onium_counterion, String, "off", "rev-gfnff RWP-Q Q34/Q35 (Dec 19, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default off = bitwise the state before; revgfnff only): counter-ion check of the odd-electron alternative of condition (d) of rev_share_onium_rule and rev_share_halonium_rule. In a neutral closed-shell system every GFN-FF fragment has charge 0, so (d) reads ANY odd-electron component as the cation of an ion pair; a radical pair (H3O + H, NH4 + H) or two hypervalent radicals (methanol-dimer collapse) then get the onium cap X >= 1. With a check mode the parity alternative holds only when the corner bond list holds at least as many counter-anion candidates as cation-by-parity components (centre, rounded charge < 1, odd electron count); a candidate is a component with an odd electron count, no centre and an atom with Z > 1 (carbanions, BH4- count; a hydrocarbon radical partner is a false positive). Modes: off (= false): no check; any_neutral: check only in a neutral system (rounded topological charge sum 0), partner rounded charge <= 0; any_q: check in every system, any rounded partner charge (a charge-shifted pair NH3(+1)/NH4(0) pairs up). The charge alternative (rounded charge >= +1) is untouched. The modes en (Q34, the former meaning of true), any, en_noparity_charged and en_neutral failed Q34/Q35 and were removed on 2026-12-19 (commit 7cb77fd3 reproduces them); true and the removed names are an error, as is any unknown value. GPU: counted CPU fallback for every mode but off. test_cases/revgfnff_q35/PREREG.md, docs/REV_GFNFF_Q35_ONIUM_VARIANTS_RESULT_2026-12-19.md", "Reactive", {})
PARAM(rev_x_bridge_share, Bool, false, "rev-gfnff proton-transfer prototype P3 (Nov 18, 2026, AI-generated, machine-tested, NOT human-tested; opt-in, default false = bitwise the state before; needs rev_valence_share and rev_share_form conserving; no effect in plain gfnff): the halogen analogue of rev_h_not_sp. A 2-coordinate (sp) halogen is a bridging atom in the reference and both of its bonds are scaled to 0.50 (Cl, Br, I) or 0.30 (F) of a single bond; with the conserving share the valence of that halogen is already accounted, so the scale is a second penalty (cyclic (HF)n proton-transfer TS, protonated haloalkenes). With this switch such a bond keeps single-bond strength (bstren 1.00, not the bsmat sp column) when neither the halogen nor any of its partners is a metal; metal bridges (Al2Cl6) keep the reference scale. See docs/REV_GFNFF_RULES_OVERVIEW.md. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_share_metal_pairs, Bool, false, "rev-gfnff (Nov 2026, TODO #35; default false since Nov 14, 2026 on operator decision, true = the behaviour of Nov 13 and earlier): count pairs with a metal end (alkali, alkaline earth, d-block, main-group metals) in the valence-share sums and scale their well by the share. true: legacy (before Nov 14, 2026); a ligand atom bonded to a metal then carries the metal as a sigma partner (water O: S = 3 against Val 2) and, once the metal has 6 partners and the donor rule no longer grants the ligand a free valence, every well of the complex is scaled by about 2/3 (M(H2O)6, M = Li/Na/K/Mg/Ca: +434 to +537 kcal/mol in the bond term). false: a metal contact is not a sigma partner of the ligand atom (the same rule rev_over_metal_pairs applies to the over-coordination energy); the pair claims no valence, counts as no settled partner, its own well keeps c = 1. Metal-free systems are bitwise unchanged either way. See docs/REV_GFNFF_ANION_HB.md section 11.", "Reactive", {})
PARAM(rev_cation_nonbonded, Bool, true, "DEFAULT since Nov 15, 2026 (operator decision): true acts with the rev settings (method revgfnff) and only where the metal_ions rule fires; plain gfnff keeps it off unless set explicitly (the default follows rev_enabled). rev-gfnff (Nov 2026, TODO #35, AI-generated, machine-tested, NOT human-tested; opt-in; revgfnff and, since Nov 15, 2026, plain gfnff, CPU and -gpu cuda): the alkali / alkaline-earth cation of a charge_groups metal_ions system is a NON-COVALENT partner of its ligands. (1) No bond is perceived between the cation and any atom (bond list, icase 2/3 neighbour lists), so the cation carries no bond well, no bonded repulsion and no angle term and the ligand atoms keep the neighbour count, hybridisation and EEQ electronegativity shift (dxi) of the free ligand; (2) the cation is left out of every coordination number (its own CN is 0, it adds nothing to the CN of other atoms), so the CN-dependent EEQ electronegativity, the D4 reference weights and the dynamic bond lengths of the ligands are those of the free ligand; (3) its non-bonded pairs stay plain non-bonded in the rev repulsion blend (no bo5 switch to the bonded set). Together with the formal charge of metal_ions the Coulomb part of E(M(H2O)n) - E(M) - n E(H2O) is then the fixed-charge electrostatics of the ion with the polarisable ligands. Diagnosis (docs/REV_GFNFF_ANION_HB.md section 12): in the reference the M-O 'bond' of a cation carries the binding (-39 kcal/mol for one Na-O) while the EEQ Coulomb is about 0 at n = 1 (+2.0) and grows by +13 to +17 kcal/mol per further water because the one-body EEQ parameters of every coordinated O change (CN-dependent chi +16, H2O dxi rule +14 per water) while the charge-transfer gain of the EEQ saturates. Implies charge_groups metal_ions when charge_groups is empty; with another charge_groups mode or without a firing metal_ions rule (neutral salts, anions, mixed systems) it has no effect. Metal-free systems are bitwise unchanged; with the switch off everything is. On plain gfnff the E_int of the 30 M(H2O)n and CHB6 systems equals the revgfnff one within 0.25 kcal/mol (docs/REV_GFNFF_ANION_HB.md section 13); -gpu cuda needs frag_charge_model reference (else counted CPU fallback), ROCm and a periodic cell fall back.", "Reactive", {})
PARAM(rev_cation_wall, String, "born", "DEFAULT born since Nov 15, 2026. rev-gfnff (Nov 2026, TODO #35, AI-generated, machine-tested, NOT human-tested; only with rev_cation_nonbonded true): the short-range repulsion of a cation-ligand pair. nonbonded: the ordinary GFN-FF non-bonded repulsion of the pair (the value of the Nov 13 state; the default is born since Nov 15, 2026); bonded: the GFN-FF BONDED repulsion parameters (repa, repscalb) of the pair; none: no GFN-FF repulsion pair at all (fit arm); born: no GFN-FF repulsion pair, instead the Born-Mayer exchange wall E = rev_cation_wall_a q_M^2 exp(-(r - R_M - R_j) / rev_cation_wall_rho) on every (cation, ligand atom) pair (q_M the formal charge: the per-system fits give A / q_M^2 constant within a metal, section 12) with R_M the Shannon ionic radius (CN 6: Li 0.76, Na 1.02, K 1.38, Rb 1.52, Cs 1.67, Be 0.45, Mg 0.72, Ca 1.00, Sr 1.18, Ba 1.35 A) and R_j the Bondi van der Waals radius of the ligand element (H 1.10, B 1.92, C 1.70, N 1.55, O 1.52, F 1.47, Si 2.10, P 1.80, S 1.80, Cl 1.75, Br 1.85, I 1.98 A). Why: with the formal point charge on the cation both GFN-FF repulsions are too soft and the optimised M-O distances fall 0.3-0.9 A below r2SCAN-3c (Li(H2O)6 loses waters); GFN-FF has no exchange wall for an atom without bonds. The wall is the classical Born-Mayer form of ionic crystals (Tosi, Fumi 1964), the energy is counted in the non-bonded repulsion (printed separately), gradient analytic, virial. Measurements for every arm in docs/REV_GFNFF_ANION_HB.md section 12.", "Reactive", {})
PARAM(rev_cation_wall_a, Double, 2.8, "DEFAULT 2.8 since Nov 15, 2026. rev_cation_wall born: prefactor A of the Born-Mayer wall in kcal/mol (0 = no wall). Fitted together with rev_cation_wall_rho and rev_cation_induction_k to the interaction energies AND the equilibrium M-O distances of M(H2O)n (M = Li, Na, K, Mg, Ca; n = 1..6) against r2SCAN-3c; the fitted value and the leave-one-metal-out error are in docs/REV_GFNFF_ANION_HB.md section 12.", "Reactive", {})
PARAM(rev_cation_wall_rho, Double, 0.30, "rev_cation_wall born: decay length rho of the Born-Mayer wall in Angstrom (ionic crystals: 0.31-0.34 A, Tosi-Fumi). See rev_cation_wall_a.", "Reactive", {})
PARAM(rev_cation_induction_k, Double, 1.1, "DEFAULT 1.1 since Nov 15, 2026. rev-gfnff (Nov 2026, TODO #35, AI-generated, machine-tested, NOT human-tested; opt-in, needs rev_cation_nonbonded true): cation-ligand induction E = -1/2 k sum over (cation M, ligand atom j) of q_M^2 alpha_j / (r^4 + R0^4), q_M the formal charge, alpha_j the free-atom static polarizability of the element (H 4.50, C 11.3, N 7.4, O 5.3, F 3.74, P 25.0, S 19.4, Cl 14.6, Br 21.0, I 32.9 Bohr^3; other elements 0), R0 = Rcov_M + Rcov_j (D3 covalent radii, Becke-Johnson damping, finite at r = 0). The one fitted number: k = 1 would be the undamped free-atom induction without many-body screening. Motivation (docs/REV_GFNFF_ANION_HB.md section 12): with the cation non-covalent the fixed-charge EEQ electrostatics gives E_int(M(H2O)n) within 1-12 % for Li+/Na+/K+ and 10-25 % too weak for Mg2+/Ca2+, the remainder growing with q^2 and with the number of ligands as an induction energy does; the fitted value and the leave-one-metal-out error are given in the docs. Counted in the Coulomb component (printed separately), analytic gradient, virial. 0 (default) = off. CPU and -gpu cuda (host term added to the device result, section 13).", "Reactive", {})
PARAM(rev_gpu_hybrid, Bool, true, "rev-gfnff on the GPU (Nov 2026, CUDA only, AI-generated, machine-tested): with -gpu cuda the device computes CN, EEQ, Coulomb, dispersion, H/X-bonds and BATM as for plain gfnff, the host the rev-modified terms (bonded terms with the continuous bond order, well forms and valence share; repulsion blend; over-coordination; hbcoop, hbq, ionq2, cation terms) and both are added (docs/REV_GFNFF_GPU.md). false = revgfnff ignores -gpu and runs on the CPU as before. react topology mode, a periodic cell, rev_charge_model sqe and ROCm/Vulkan take the counted CPU fallback.", "Reactive", {})
PARAM(rev_gpu_repulsion, Bool, true, "rev-gfnff GPU hybrid (Nov 2026, M3, CUDA only, AI-generated, machine-tested): both repulsion lists with the rev blend b E_bonded + (1-b) E_nonbonded run on the device (k_repulsion_blend) instead of the host; the host keeps the lists for the over-coordination energy. false = the M1 hybrid (repulsion on the host). No effect without -gpu cuda (docs/REV_GFNFF_GPU.md section 6).", "Reactive", {})
PARAM(rev_gpu_over, Bool, true, "rev-gfnff GPU hybrid (Nov 17, 2026, M2, CUDA only, AI-generated, machine-tested): the over-coordination energy E_over (bond-order sums over both repulsion lists, softplus penalty, pair gradient, virial; also with rev_over_partner_weight) runs on the device (k_rev_over_*) instead of the host. Needs rev_gpu_repulsion true (the device lists with the blend flags). false = E_over on the host as in M3. No effect without -gpu cuda (docs/REV_GFNFF_GPU.md section 9).", "Reactive", {})
PARAM(rev_gpu_hb, Bool, true, "rev-gfnff GPU hybrid (Nov 17, 2026, M4, CUDA only, AI-generated, machine-tested): hb_coop_term and hb_qassist (incl. hb_coop_k_dd_q) run on the device (k_rev_hb_triples, k_rev_hbcoop_pairs) instead of the host part; the host keeps the H-bond detection and uploads the donor-bonded candidates at every list refresh. false = the M3 hybrid (both terms on the host). No effect without -gpu cuda (docs/REV_GFNFF_GPU.md section 9).", "Reactive", {})
PARAM(rev_gpu_react, Bool, false, "rev-gfnff GPU hybrid (Dec 4, 2026, opt-in, CUDA only, AI-generated, machine-tested, human testing pending): topology_mode react runs on the hybrid instead of the counted CPU fallback. Steps without a stage-1b transition in flight run the hybrid on the slot topology; the device workspace is rebuilt from the slot parameter set whenever the slot changes (event, end of a transition, fading-well removal). Steps with a transition in flight (2^k corners, each with its own EEQ charges and pair lists) are evaluated on the host by the CPU code itself (counted per run, not a fallback). Still a counted CPU fallback: rev_charge_model sqe, eeq_phase2_reg, react_frag_charge_ensemble, coulomb_14_oo_scale, rev_charge_state_ref, a periodic cell, ROCm. false = the counted CPU fallback as before. docs/REV_GFNFF_REACT_GPU.md", "Reactive", {})
PARAM(rev_over_partner_weight, Bool, false, "rev-gfnff (Oct 2026, opt-in): weight each partner j in the over-coordination sum of atom i by the partner's own share factor on the b2 bond order, g_j = min(1, Val_j / bo_sum_j) (C1 smooth min of the conserving share). A hydrogen that is shared between two heavy atoms (H-transfer transition state, 3c2e bridge) then counts ~0.55 at each end instead of 1, and the H itself sees ~1.1 instead of 2 partners, so the penalty no longer double-counts what the conserving share already removes from the wells. A terminal hydrogen on an over-coordinated atom (artificial radical adduct, the term's purpose) still counts 1. false (default) = the plain sum. See test_cases/revgfnff_share_onium/REPORT_ts.md.", "Reactive", {})
PARAM(rev_fading_well_weight, Bool, true, "rev-gfnff react (Oct 2026, test_cases/revgfnff_pw_md/5c): a fading well (the frozen well of a broken bond, carried until its term weight w < rev_bo_break) is multiplied by w also when it uses a new well form (mg3 is otherwise unweighted and still -270 kJ/mol at H-H 1.6 A where the scan drops it), and a dropped fading well is removed from the slot bond list at the next scan without a transition in flight (before, it stayed there until the next unrelated rebuild). false = legacy behaviour, bit-identical.", "Reactive", {})
PARAM(rev_fading_remove_in_place, Bool, false, "rev-gfnff react MD (Nov 19, 2026, AI-generated, machine-tested; this PARAM default is false, but -method revgfnff sets it to true with topology_mode react since Nov 20, 2026 (preset in method_factory.cpp, an explicit flag wins); needs rev_fading_well_weight): a fading well the scan has dropped (term weight w < rev_bo_break) is erased from the slot bond list in place; every other term keeps its parameters. false (default) = the slot parameter set is regenerated from scratch at the current geometry, which re-perceives geometry-dependent topology (hybridisation of 2-coordinate C/N from the bond angle) and re-parametrises unchanged neighbour bonds without a react event (fa2 2000 K: +362 kJ/mol in one step at w = 0). docs/REV_GFNFF_FADING_REMOVAL_2026-11-19.md", "Reactive", {})
PARAM(rev_window_c2, Bool, false, "rev-gfnff react MD (Oct 2026, opt-in): the transition coordinate of the corner blend is the quintic smootherstep s = 6u^5 - 15u^4 + 10u^3 (C2 at both window ends) instead of the cubic smoothstep 3u^2 - 2u^3, whose curvature jumps by 6 D (du/dx)^2 at every window entry (4.7 Eh/Bohr^2 in the 12-H2 bath). Window widths unchanged; single points are unaffected. Measured (<= 24 atoms, n = 6-18): NVE drift in the H2 bath at small dt falls (dt 0.03125 fs 3.75e-4 -> 4.5e-5 Eh/ps), at dt 0.125 fs the react event count reaches its dt-converged value (C1 23 %), but the H2 bath at dt 0.125 fs drifts more (3.3e-2 vs 8.0e-3 Eh/ps) and CSVR rattling rises by 4.7 +- 2.1 percentage points. false (default) = cubic, bit-identical to the state before. docs/REV_GFNFF_STAGE1.md", "Reactive", {})
PARAM(rev_react_eeq_sync, Bool, true, "rev-gfnff react MD (Oct 2026, test_cases/revgfnff_gradient_defects): the per-step Phase-2 EEQ solve uses the topology inputs (Phase-1 charges, hybridisation, alpeeq, fragments) of the force-field slot, captured when its parameter set was generated. false = legacy: the inputs come from getCachedTopology(), which re-derives the hybridisation from the geometry at every 0.5 Bohr full topology update (a CH3 radical flips sp2/sp3), so the charges then minimise a different EEQ functional than the Coulomb term evaluates and the gradient is inconsistent (h-independent FD error up to 2.6e-4 Eh/A on the carbon).", "Reactive", {})
// ---- rev-gfnff stage 2 (Claude Generated, Sep 2026): split-charge (SQE) model ---------------
// docs/REV_GFNFF_STAGE2.md. q_i = q0_i + sum_j p_ij with a per-bond hardness
// kappa_ij = kappa0_ij / b_ij; kappa0_ij = 1/2 (kappa_Z(i) + kappa_Z(j)). kappa -> 0 on a
// connected bond graph reproduces the constrained EEQ minimum exactly, b -> 0 pins the charge
// on the separating fragment, so the model interpolates continuously between the two limits
// that today's discrete fragment count brackets.
PARAM(rev_charge_model, String, "eeq", "rev-gfnff stage 2: charge model. eeq = today's per-fragment constrained EEQ; sqe = split charges on the bond graph with a per-bond hardness kappa_ij = kappa0_ij / b_ij (no fragment constraint). Default eeq until the kappa_Z fit is done.", "Reactive", {})
PARAM(rev_sqe_kappa_H, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of hydrogen (Eh). 0 = the pair costs nothing to polarise, i.e. the connected-graph EEQ limit.", "Reactive", {})
PARAM(rev_sqe_kappa_C, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of carbon (Eh).", "Reactive", {})
PARAM(rev_sqe_kappa_N, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of nitrogen (Eh).", "Reactive", {})
PARAM(rev_sqe_kappa_O, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of oxygen (Eh).", "Reactive", {})
PARAM(rev_sqe_kappa_F, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of fluorine (Eh).", "Reactive", {})
PARAM(rev_sqe_kappa_Cl, Double, 0.0, "rev-gfnff stage 2: bond-hardness parameter kappa_Z of chlorine (Eh).", "Reactive", {})
PARAM(rev_sqe_bmin, Double, 1e-3, "rev-gfnff stage 2: a pair whose bond order falls below this is dropped from the split-charge system (its hardness kappa0/b would exceed 1000 kappa0, i.e. it is rigid).", "Reactive", {})
PARAM(rev_sqe_kappa_form, String, "inverse", "rev-gfnff stage 2 B2: functional form of the bond hardness kappa(b). inverse = kappa0/b (the original, factor 1.6 only between b=0.97 and b=0.6); power = kappa0/b^n with n = rev_sqe_kappa_exponent (steeper, still finite at b=1); vanishing = kappa0 (1-b)/b (exactly 0 at b=1, so only a weakened bond is penalised). Default inverse keeps every existing result bit-identical.", "Reactive", {})
PARAM(rev_sqe_kappa_exponent, Double, 3.0, "rev-gfnff stage 2 B2: exponent n of the power form of kappa(b) = kappa0/b^n. Ignored by the other forms.", "Reactive", {})
PARAM(rev_sqe_q0_rule, String, "mu", "rev-gfnff stage 2 B2: where a charged fragment's integer charge sits at p = 0 (the static/cold-start reference charges q0). uniform = spread flat over the fragment (the original rule; for a symmetric anion that IS already the EEQ minimum, so kappa has no lever); mu = localised on the fragment atoms with the lowest EEQ chemical potential for an electron, highest for a hole. At kappa = 0 the two are provably identical (the increments p reach the same EEQ minimum from either start).", "Reactive", {})
PARAM(rev_sqe_q0_mu_tau, Double, 1.0, "rev-gfnff stage 2, rev_sqe_q0_rule mu: temperature in kcal/mol (per elementary charge) of the smooth placement. Instead of the hard argmin over the EEQ chemical potential, the energy is the Boltzmann average sum_p w_p E_p over the whole-unit placements p, w_p ~ exp(mu.q0_p/tau), each E_p a full split-charge solve; the analytic gradient includes dw_p/dx. Placements more than 34 tau above the best carry no weight, so away from a mu crossing the result is the hard rule to the last bit, and at an exact symmetric tie (Cl2-, a C2v carboxylate) the equal branches give the hard energy too; only the force cusp at a crossing is removed. Costs one extra split-charge solve per near-tied placement. 0 = the original hard rule (kept only to reproduce old numbers). See test_cases/revgfnff/_log/MU_CUSP_STATUS.md.", "Reactive", {})
PARAM(rev_sqe_base_q0_keep, Bool, true, "rev-gfnff stage 2 react mode (Sep 29, 2026, needs rev_charge_model sqe): when the first transition of a set starts, the old-topology base corner - which carries the full blend weight at s = 0 - keeps the q0 the slot corner used a moment before (the frozen corner q0, the P2 Phase-1 placement, or the q0 rule's placement), instead of re-deriving it by rounding the converged charges (and, in P3 flat mode, re-localising it). Re-deriving took a discrete decision at full weight and made the energy jump at every transition start when any pair hardness is > 0 (formate C-H at kappa 0.5: 39.9 kcal/mol; Cl2- at kappa_Cl 0.85: 9.25). Inert when every pair hardness is 0 (kappa 0, harris). false = the old capture, kept only to reproduce old numbers. See test_cases/revgfnff/_log/MU_CUSP_STATUS.md section 10.", "Reactive", {})
PARAM(rev_sqe_phase1, Bool, false, "rev-gfnff P2 (Sep 2026, opt-in, needs rev_charge_model sqe): solve the Phase-1 topology charges qa with the same split-charge model as the Phase-2 charges (pairs = the topology bonds at their TOPOLOGICAL bond order 1, same kappa_Z and q0 rule), so the charge-dependent hardness dgam(qa)/alpeeq(qa) of the Coulomb self-energy localises together with the charge instead of staying at the delocalised constrained-EEQ qa. qa stays a function of the topology alone. At kappa = 0 on a connected graph identical to the constrained Phase 1. See test_cases/revgfnff/_log/P2P3_STATUS.md.", "Reactive", {})
PARAM(rev_sqe_group_pairs_only, Bool, false, "rev-gfnff stage 2, Sep 25, 2026, opt-in, needs rev_charge_model sqe, use together with rev_sqe_virtual_pairs: the Phase-2 split-charge solve drops every pair whose two atoms lie in DIFFERENT EEQ constraint groups - the Phase-2 analogue of the P2 Phase-1 restriction. Such a pair is a pass-2 bond between two pass-1 fragments, Known Issue 17, e.g. the C-X bond of an [X-CH3-X]- SN2 transition state or an X2- between the pass-1 split and the static bond cutoff; without the flag it moves charge across the group border, so SQE at kappa 0 differs from the constrained EEQ by up to 200 kcal/mol. With both flags SQE at kappa 0 reproduces the constrained EEQ exactly. CHANGES the recommended X2- setting in that distance band, see test_cases/revgfnff/_log/SQE_INVARIANT_STATUS.md.", "Reactive", {})
PARAM(rev_sqe_virtual_pairs, Bool, false, "rev-gfnff stage 2 (Sep 24, 2026, opt-in, needs rev_charge_model sqe): the Phase-2 split-charge solve chains every bond-graph component that shares one EEQ constraint group with zero-hardness VIRTUAL pairs, the Phase-2 analogue of the P2 Phase-1 virtual pairs. Without it charge cannot move between two unbonded atoms of the same constraint group and stays at the integer q0 placement - which the frag_charge_model ensemble merged corner creates just past the bond cutoff (X2- label dependence, SQE(kappa 0) != EEQ by up to 108 kcal/mol). At kappa = 0 the reachable charge space is then the constrained EEQ one. See test_cases/revgfnff/_log/X2_SCOPE_STATUS.md.", "Reactive", {})
PARAM(rev_frag_soft_charge, Bool, false, "rev-gfnff (Nov 20, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_FRAG_SOFT_CHARGE.md): soft fragment charge constraint of the Phase-2 EEQ. Two constraint groups (fragments) A and B that touch through a partial bond exchange charge through a conductance c_AB = rev_frag_soft_c0 * smoothstep(b_AB; rev_frag_soft_b_lo, rev_frag_soft_b_hi), b_AB = sum over the A-B atom pairs of the narrow bond order (rev_bo2_*). The constraint block of the KKT system becomes -L (L the weighted Laplacian of the contacts), the group sums are no longer integer, the total of every contact-connected set stays exact, and the energy gains the transfer term sum_AB t_AB^2/(2 c_AB). The gradient is exact (stationary in q and t; explicit dc/dx term). Phase 1 (topology charges) is unchanged. false = bit-identical. -gpu cuda: host EEQ route and host transfer term in the GPU path (Nov 29, 2026), other backends: counted CPU fallback; not with a periodic cell, react topology mode or rev_charge_model sqe. PRESET (Dec 1, 2026, operator decision): -method revgfnff sets true unless the flag is given (rev_preset b1s and b2 (default since Dec 6, 2026); rev_preset b0 restores the earlier state); this PARAM default stays the value of plain gfnff and of the GFNFF fallback.", "Reactive", {})
PARAM(rev_frag_soft_c0, Double, 1.0, "rev_frag_soft_charge: conductance at full contact (e^2/Eh). 0 = integer constraint (as off), large = the touching fragments equalise their chemical potential like one fragment.", "Reactive", {})
PARAM(rev_frag_soft_b_lo, Double, 0.05, "rev_frag_soft_charge: contact bond-order sum b_AB below which the conductance is exactly 0 (integer constraint).", "Reactive", {})
PARAM(rev_frag_soft_b_hi, Double, 0.5, "rev_frag_soft_charge: contact bond-order sum b_AB above which the conductance is rev_frag_soft_c0 (cubic smoothstep in between).", "Reactive", {})
PARAM(rev_frag_soft_pairs, String, "heavy", "rev_frag_soft_charge: which atom pairs count in the contact sum b_AB. heavy (default) = both atoms neither hydrogen nor metal (metal_type != 0): the 3c-4e nucleophile...C...leaving-group contact of an SN2 transition state counts, a hydrogen bond (charge transfer already in the HB term, AHB21/WATER27 overbound by up to 60 kcal/mol with all) and a cation-pi or cation-ligand contact (CHB6 2.4 -> 33 kcal/mol MAD with all) do not. all = every pair.", "Reactive", {})
PARAM(rev_frag_soft_scope, String, "charged", "rev_frag_soft_charge: charged = only systems with a net charge (ion + molecule contacts, the anionic SN2 class); all = every system with touching fragments.", "Reactive", {})
PARAM(rev_frag_soft_skip_single_atoms, Bool, false, "rev_frag_soft_charge (Dec 5, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_RWP3B_2026-12-05.md): no soft contact between two constraint groups that are both a single atom (Cl2-, He2+); such a pair keeps the integer constraint. false = bit-identical.", "Reactive", {})
// Claude Generated (Dec 14, 2026, RWP-Q F1.20): anionic-site hybridisation as the protonated valence state
PARAM(rev_anion_hyb_protonated, Bool, false, "rev-gfnff (Dec 14, 2026, RWP-Q F1.20, changed F1.22 the same day; opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md F1.20, F1.22): an anionic lone-pair site gets hybridisation sp3, the value of its protonated valence state (neighbour count + 1: NH2- as NH3, OH- as H2O, SH- as H2S, PH2- as PH3, CH3- as CH4), instead of the reference neighbour-count rule that perceives it one step lower (sp2, for OH- and SH- sp) and so prices its bonds like an imine/carbonyl centre. Candidate site = C, N, O, P or S with exactly one neighbour fewer than its normal valence (4, 3, 2, 3, 2) whose neighbours are all valence-saturated (H/halogen 1, C/Si 4, O/S 2, N/P 3 without a terminal O/S), i.e. a formal negative charge read from the topology, never from the EEQ charge; carboxylate, phenolate, enolate, acceptor carbanions and sulfonate/phosphate oxygens keep the reference rule. Charge test (F1.22): per EEQ constraint group (topological fragment, charge group of -gfnff.charge_groups, or frag-ensemble variant group), not the net charge: the candidates of a group with integer charge Q < 0 fire only if the group holds exactly -Q of them, otherwise none fires (e.g. a radical anion with two equivalent sites). A charged multi-fragment system without an override uses the reference placement (whole charge on the fragment of atom 1). An ion pair the reference keeps as two neutral fragments (net charge 0, no charge_groups) is therefore not changed; with charge_groups ionpairs or a group file the anion is treated as alone. Until F1.22 the gate was the net charge (net charge < 0, every candidate of the system). Groups with charge >= 0 are untouched bit for bit. No numerical parameter. false = bit-identical. Applies to gfnff and revgfnff; the GPU paths take the host topology.", "Reactive", {})
// Claude Generated (Dec 15, 2026, RWP-Q F1.23): narrower form V1 of rev_anion_hyb_protonated (two opt-ins, no effect without it)
PARAM(rev_anion_hyb_elements, String, "", "rev_anion_hyb_protonated (Dec 15, 2026, RWP-Q F1.23 V1; opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md F1.23): site elements whose hybridisation the rule changes, comma-separated symbols from C, N, O, P, S (e.g. N,P). Empty (default) = all five, the F1.22 rule bit for bit. The candidate search and the per-group charge test are unchanged (a filtered-out candidate still counts towards the group's -Q candidates), so a group fires a subset of the F1.22 sites. Unknown symbols are an error. No effect while rev_anion_hyb_protonated is false.", "Reactive", {})
PARAM(rev_anion_hyb_co_fix, Bool, false, "rev_anion_hyb_protonated (Dec 15, 2026, RWP-Q F1.23 V1; opt-in, AI-generated, machine-tested only): an O or S candidate that the reference CO rule had put at sp (hyb 1; bare OH- and SH-, whose only neighbour is an H) is raised one step to sp2 (hyb 2) instead of to sp3, so that it moves by one step like CH3O-/CH3S- (sp2 -> sp3) instead of two (F1.20: OH- -47.7, SH- -26.4 kcal/mol PA). All other candidates still get sp3. false = the F1.22 rule bit for bit. No effect while rev_anion_hyb_protonated is false.", "Reactive", {})
// Claude Generated (Dec 21, 2026, RWP-Q Q15, option b of Q13): V1 form that keeps the bond term of the reference
PARAM(rev_anion_hyb_bond_keep, Bool, false, "rev_anion_hyb_protonated (Dec 21, 2026, RWP-Q Q15 option b; opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q15_QUALITY_AND_BOND_KEEP_2026-12-21.md): the bond-parameter set-up (bsmat bond strength, N sp3/sp2 rule, bond type, hybridisation r0 shift) sees the hybridisation of a fired anionic site from before the rule, so the bond term of the site keeps the reference value; every other consumer (EEQ pi/amide detection, angles, torsions, hydrogen bonds) sees the rule's value. Meant to keep the PA effect of the rule outside the bond term without weakening the stretched X-C well in react. No numerical parameter. false = rev_anion_hyb_protonated unchanged bit for bit. No effect while rev_anion_hyb_protonated is false. Host topology only (plugin ABI 47 for the new topology member).", "Reactive", {})
PARAM(rev_anion_bond_factor, String, "", "rev_anion_hyb_protonated (RWP-Q Q16 way 2, Dec 22, 2026; opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_Q16_STRETCH_TAIL_AND_ANION_BOND_FACTOR_2026-12-22.md): per site element X (N, P, O, S) the bond strength f_X of a fired anionic site, e.g. N:1.15,P:1.05. The rule keeps its sp3 for every consumer; only the bsmat bond strength of the bonds of a fired site X is interpolated between the rule value (f_X = 1.0, the V1a bond term) and the pre-rule reference value (f_X = 1.2896, the sp3-N/sp2 value bstren(2) x 1.04): bstrength = b_rule + (f_X - 1)/0.2896 (b_pre - b_rule). An unlisted element keeps the rule value. Allowed range 1.0 <= f_X <= 1.2896. Empty (default) = off, bit for bit. Refused together with rev_anion_hyb_bond_keep; no effect while rev_anion_hyb_protonated is false. Host topology only.", "Reactive", {})
PARAM(rev_charge_state_ref, Bool, false, "rev-gfnff (Nov 21, 2026, opt-in, AI-generated, machine-tested only; docs/REV_GFNFF_CHARGE_STATE_REF.md): charge-state reference energy. GFN-FF energies of differently charged species are not comparable (every anion too high against cations and neutral bases: F- + H2O -> HF + OH- -141.5 kcal/mol against +20.8). Every EEQ constraint group g with a non-zero integer charge Q_g gets O_g = |Q_g| sum_h w_h c[sign Q_g, Z_h], h = heavy-atom centres of the group (a hydrogen belongs to its bonded heavy atoms), w_h = share of the Phase-1 group charge of the right sign (topology constants), c = the table in GFNFF::chargeStateRefTable() (first subset: anions F Cl O N C S, cations of the PA26 elements; other elements 0). Inside the frag_charge_model ensemble every charge variant carries its own O, so E = sum_k W_k (E_k + O_k) and the gradient comes from the existing dW/dx; with react_frag_proton_assign a proton moving between fragments moves the offset continuously. No term inside one constraint group (proton transfer within a fragment). Constant per topology: no own gradient; a react rebuild that changes it adds the change to the event's dE_jump. Gauge: no electron chemical potential (mu Q = 0), so electron-count changes (EA, IP) are not described. false = bit-identical. -gpu cuda: offset added on the host in the GPU path (Nov 29, 2026), other backends and a periodic cell: counted CPU fallback.", "Reactive", {})
PARAM(rev_charge_state_ref_values, String, "", "rev_charge_state_ref: override of table entries, comma-separated a<Z>=<Eh> (anion) or c<Z>=<Eh> (cation) per unit charge, e.g. a9=0.30,c7=-0.05; zero sets every entry to 0 (feature output only, energies as off). Empty = the built-in table.", "Reactive", {})
PARAM(rev_excess_electron, Bool, false, "rev-gfnff P3 (Sep 2026, opt-in, needs rev_charge_model sqe): perceive excess electrons with no bonding slot left (an anionic fragment whose atoms are valence-saturated, e.g. Cl2-, F2-: x = max(0, -Q_f - free slots)), spread x over the fragment's bonds that have a calibrated half-order well row, lower their bond order by x/2 (the mg3 well table then reads the half-order row) and add x*rev_excess_kappa to their split-charge hardness (the resonance of the 2c-3e bond lives in the well, not in the Coulomb term). A per-topology constant; inert for every neutral fragment. See test_cases/revgfnff/_log/P2P3_STATUS.md.", "Reactive", {})
PARAM(rev_pi_excess_electron, Bool, false, "rev-gfnff P3 pi* extension (Sep 25, 2026, opt-in PROTOTYPE, needs rev_excess_electron): perceive the pi* excess electron of a DIATOMIC radical anion (O2-, S2-), which the sigma-slot budget of rev_excess_electron cannot see. Fires only for an isolated two-atom bond-graph component with a pi component (continuous order > 1) and fragment charge exactly -1, on a pair with a calibrated pi-excess well row (rev_well_table_v2.h kPiExcessEntries); the bond's mg3 well is then replaced by that row and the pair's split-charge excess (flat/frac/harris) counts y = 1. No polyatomic pi system, no dianion, no aromatic. See test_cases/revgfnff/_log/PI_STAR_STATUS.md.", "Reactive", {})
PARAM(rev_excess_bond_extend, Double, 1.0, "rev-gfnff P3 (Sep 27, 2026, opt-in, needs rev_excess_electron; the pi* pairs also rev_pi_excess_electron): factor on the ordinary getnb bond threshold for a 2c-3e candidate pair, so the X-X bond - and with it the excess count x, the half-order / pi-excess well and the harris x*g term - survives past the ordinary cutoff (~1.05 r_min) out to where the reference binding has gone. A candidate is a pair of atoms that the ordinary perception leaves WITHOUT ANY bond, whose element pair has a half-order (or, with rev_pi_excess_electron, a pi-excess) well row, in a system of negative net charge, and that are each other's only such candidate. Nothing else is ever bonded by it. The frag_charge_model ensemble window moves with it ([f, f*frag_charge_s_max] times the ordinary threshold). 1.0 = off (bit-identical). See test_cases/revgfnff/_log/X2_COMPRESSED_SURVEY_STATUS.md section 8.", "Reactive", {})
PARAM(rev_excess_kappa, Double, 100.0, "rev-gfnff P3: flat split-charge hardness (Eh) per excess electron on a perceived 2c-3e pair (x*rev_excess_kappa, no bond-order dependence). Large = the charge stays on its q0 atom, i.e. the Coulomb term carries no delocalisation energy for that pair.", "Reactive", {})
PARAM(rev_excess_mode, String, "flat", "rev-gfnff P3 (Sep 2026, opt-in alternative, see test_cases/revgfnff/_log/P2P3_ALTERNATIVES_STATUS.md): how the Coulomb term is kept from double-counting a perceived 2c-3e pair. flat = the shipped x*rev_excess_kappa split-charge hardness (localises the charge on its q0 atom); frac = fractional-charge correction E_x = 1/2 x c K_ij(r) q_i q_j with K_ij the pair EEQ curvature and c = rev_excess_frac_c: removes the fraction c of the pair delocalisation energy while the charges stay symmetric, polarisable and independent of q0; harris = no extra hardness (charges free, as flat at rev_excess_kappa 0) plus a non-self-consistent energy x*g(r) per perceived pair, g fitted to DLPNO-CCSD(T) (rev_harris_table.h, test_cases/revgfnff/_log/P2P3_HARRIS_STATUS.md).", "Reactive", {})
PARAM(rev_excess_frac_c, Double, 0.9, "rev-gfnff P3, rev_excess_mode frac: fraction c in [0, 0.99] of the pair EEQ curvature removed (1 - c of the EEQ delocalisation energy is kept; the axial polarisability scales as 1/(1 - c)).", "Reactive", {})
PARAM(rev_excess_react_consistent, Bool, true, "rev-gfnff P3 flat mode (Sep 2026, repair, default on; only acts when rev_excess_electron is on AND in react-mode topology corners, see test_cases/revgfnff/_log/P2P3_ALTERNATIVES_STATUS.md): keep the flat excess-electron hardness consistent across react-mode topology corners. (a) a corner that perceives an excess-electron pair gets its q0 re-localised on that pair (on the atom its Phase-1 qa holds the charge on, then lowest EEQ mu, then index), because the flat hardness freezes the charge at q0 and a delocalised corner q0 would carry the full EEQ delocalisation energy; (b) a pair in flight that is not a bond in one corner inherits the largest x*kappa_x any corner assigns it (the corner that has the bond decides).", "Reactive", {})
PARAM(param_file, String, "", "rev-gfnff: JSON file with sparse parameter overrides ({gen:{...}, tables:{name:{Z:value}}, rev:{...}}) deep-merged over the built-in GFN-FF tables; unknown keys abort.", "Advanced", {})
PARAM(param_json, String, "", "rev-gfnff: the same override document given inline as a JSON string; merged after param_file.", "Advanced", {})
PARAM(dump_params, String, "", "rev-gfnff: write the generated per-term force-field parameters (bonds fc/r0/alpha, angles, torsions, ...) of the current molecule to this JSON file after initialisation.", "Advanced", {})
// ---- Hydrogen and halogen bonds ----
PARAM(hb_accuracy, Double, 0.1, "Accuracy of the HB search thresholds, 200 and 400 - 50*log10(acc) Bohr^2; smaller finds more pairs. 0.1 is the reference value.", "HB/XB", {})
PARAM(hb_thr1_bohr2, Double, 0.0, "Override hbthr1, the A-B distance-squared cutoff of the HB search (Bohr^2); 0 derives it from hb_accuracy.", "HB/XB", {})
PARAM(hb_thr2_bohr2, Double, 0.0, "Override hbthr2, the A-H-B sum-of-squares cutoff of the HB search (Bohr^2); 0 derives it from hb_accuracy.", "HB/XB", {})
PARAM(hb_update_rmsd_bohr, Double, 0.3, "Rebuild the HB/XB lists once sqrt(sum d^2)/N since the last build exceeds this (Bohr), as the reference; 0.3 is the reference value.", "HB/XB", {})
PARAM(hb_update_force_every, Int, 10, "Also rebuild the HB/XB lists every N energy calls, since the displacement trigger rarely fires in large systems. 0 = trigger only, 1 = every call. For NVE use 1: with 10 the total energy drifts (docs/GFNFF_PME.md).", "HB/XB", {})
PARAM(hb_scale, Double, 1.0, "Diagnostic factor on the GFN-FF hydrogen-bond energy (case 1-4 triples, energy, gradient and virial); 1.0 is the reference; any other value deviates from the reference parametrisation. Not scaled: HB detection, HB-CN modulation of the X-H bond strength, halogen bonds. CPU only (-gpu falls back to the CPU).", "HB/XB", {})
PARAM(coulomb_14_oo_scale, Double, 1.0, "rev-gfnff experiment (Nov 11, 2026, AI-generated, machine-tested): scale s of the EEQ Coulomb interaction of every pair of OXYGEN atoms at topological distance 3 (O-X-Y-O, the 1,4 pairs of vicinal diols and ethers) inside one molecule. s multiplies the pair kernel q_i q_j erf(g r)/r in the energy, gradient and virial AND the same entry of the Phase-2 EEQ matrix, so the charges minimise the evaluated functional (Hellmann-Feynman holds, no extra charge-response term). Topology charges (Phase 1), the self energy, TERM 1b, all other pairs and everything intermolecular are unchanged; 1.0 (default) is bit-identical to the reference. Motivation: the DLPNO sugar conformer set, where the fixed-charge 1,4 O..O repulsion over-stabilises the 1C4 ring flip (docs/REV_GFNFF_SUGAR_HB.md section 9). -gpu cuda: host EEQ route plus host pair correction in the GPU path (Nov 29, 2026), other backends: counted CPU fallback; refused with a periodic cell, the sqe charge model and an implicit solvent.", "Coulomb", {})
PARAM(eeq_phase2_reg, Bool, false, "PARAM default false; since Dec 5, 2026 the revgfnff preset sets it true with -gfnff.topology_mode react (explicit flags win; with -gfnff.rev_gpu_react the term forces the counted CPU fallback until it has a device path, set it false there). rev-gfnff, opt-in (Dec 4, 2026, AI-generated, machine-tested; human production testing pending): smooth short-contact regularisation of the Phase-2 EEQ. With negative EEQ hardness (H: gam -0.448) the charge-transfer curvature c_ij = A_ii + A_jj - 2 A_ij of a pair falls through zero at short contact (H...H about 0.55-0.65 A, O-H below 0.5 A): the matrix becomes singular, the charges diverge (+-7 e) and react MD collapses (docs/REV_GFNFF_H3O_COLLAPSE_2026-12-01.md). true adds E_reg = 1/2 lambda(r) (q_i - q_j)^2 per pair with lambda = g(u)/4, u = c_on - c_ij(r), g(u) = u^3/(u^2 + w^2) (C2, 0 for c_ij >= c_on): the pair curvature stays >= c_on - w/2. The SAME term enters the EEQ matrix and the energy, so the charges minimise the evaluated functional and the gradient is complete. Pairs with c_ij >= c_on and equal-charge pairs are untouched; measured exceptions at normal geometry: compressed H-F bonds (below about 0.82 A) and ClF+ at equilibrium (GMTKN55: 2 of 2462 structures change, +0.18 and +3.9 kcal/mol). Only -method revgfnff (plain gfnff ignores it with a warning); not with a periodic cell or rev_charge_model sqe (warning, off); GPU: counted CPU fallback. docs/REV_GFNFF_EEQ_PHASE2_REG.md.", "Coulomb", {})
PARAM(eeq_phase2_reg_floor, Double, 0.30, "Onset c_on (Eh/e^2) of eeq_phase2_reg: pairs whose Phase-2 charge-transfer curvature c_ij = A_ii + A_jj - 2 A_ij lies below c_on are regularised; the regularised curvature never drops below c_on - eeq_phase2_reg_width/2. Reference values (base parameters): H-H 0.74 A 0.43, H-F 0.92 A 0.40, N-N 1.10 A 0.33, H-H 0.65 A 0.26. AI-chosen, see docs/REV_GFNFF_EEQ_PHASE2_REG.md.", "Coulomb", {})
PARAM(eeq_phase2_reg_width, Double, 0.10, "Width w (Eh/e^2) of the C2 switch g(u) = u^3/(u^2 + w^2) of eeq_phase2_reg; smaller = sharper onset and a floor closer to c_on (worst case c_on - w/2).", "Coulomb", {})
PARAM(hb_cooperativity, Double, 0.0,"rev-gfnff candidate (Nov 2026, AI-generated, machine-tested): cooperative strengthening of the donor-bonded hydrogen bonds. Each triple A-H...B (cases 2-4) is multiplied by 1 + c S - a T (a = hb_anticooperativity), S = smooth count of the other H-bonds the donor A accepts plus those the acceptor B donates (0.5 (1 + erf(-27.5 (r - r_cov)/r_cov)) of their H...acceptor distances, the HB-CN form; the two bonds between the same pair of molecules are excluded). An isolated dimer is unchanged (S = 0); a chain gets S = 1, a ring S = 2 per bond, liquid water about 3.5. Energy, gradient and virial are consistent; smooth under list rebuilds. 0 (default) is the reference. Not scaled: HB detection, HB-CN modulation of the X-H bonds, halogen bonds. CPU only (-gpu falls back to the CPU). Docs: docs/REV_GFNFF_HB_COOPERATIVITY.md.", "HB/XB", {})
PARAM(hb_coop_term, String, "auto", "rev-gfnff (Nov 2026, AI-generated, machine-tested): adjacent-H-bond cooperativity as an own energy component (reported as HB cooperativity, like ATM): for every pair of donor-bonded H-bonds that share a molecule, E = k F F (L L)^m G(theta) with F = w exp(-beta (r - 1.9 A)), w the erf count of the H...acceptor distance (0 beyond about 2.75 A), L the linearity of each bond, G = exp(-kappa (cos theta - cos 109.47)^2) of the angle at the shared molecule between the two hydrogens (chain and double-acceptor motifs; 1 for the double donor). auto = on for method revgfnff, off for gfnff (bitwise reference); on / off force it. Parameters hb_coop_k_seq (chain), hb_coop_k_dd (double donor), hb_coop_k_aa (double acceptor) in kcal/mol, hb_coop_kappa, hb_coop_lin_power. Fitted to the r2SCAN-3c many-body energy of water clusters only. CPU only. Docs: docs/REV_GFNFF_HB_COOPERATIVITY.md.", "HB/XB", {})
PARAM(hb_coop_k_seq, Double, -1.10, "hb_coop_term: energy (kcal/mol) of a chain pair A-H...M-H...C at w = L = G = 1 (negative = cooperative).", "HB/XB", {})
PARAM(hb_coop_k_dd, Double, 0.05, "hb_coop_term: energy (kcal/mol) of a double-donor pair (M donates both bonds; positive = anti-cooperative).", "HB/XB", {})
PARAM(hb_coop_k_aa, Double, 2.34, "hb_coop_term: energy (kcal/mol) of a double-acceptor pair (M accepts both bonds) at G = 1.", "HB/XB", {})
PARAM(hb_coop_kappa, Double, 0.0, "hb_coop_term: width of the angle factor G = exp(-kappa (cos theta - cos 109.47 deg)^2) at the shared molecule (chain and double-acceptor pairs); 0 (default) = no angle dependence: the r2SCAN-3c three-body energy of a chain trimer is independent of this angle (docs).", "HB/XB", {})
PARAM(hb_coop_beta, Double, 1.0, "hb_coop_term: radial factor exp(-beta (r_HB - 1.9 A)) per H-bond of the pair, beta in 1/A; 0 = none.", "HB/XB", {})
PARAM(hb_coop_strength_power, Double, 1.0, "hb_coop_term: exponent p of the strength weighting (s_t s_t')^p of a pair, s = acidity x basicity x raw topology charges q_A q_B x case scale of the bond relative to the water value hb_coop_strength_ref (the kernel's saturated charge scaling cannot tell alcohol from water O); s is capped at 1 (never stronger than the water bond; an OH- acceptor would otherwise reach 2 to 3); water bonds have s = 1, alcohol O about 0.55, ether O about 0.43 (Nov 10, 2026, SCONF diagnosis). 0 = no weighting (the Nov 11 form).", "HB/XB", {})
PARAM(hb_coop_strength_ref, Double, 0.087702942359245445, "hb_coop_term: reference value of the hydrogen-bond prefactor for the strength weighting; the default is the water O-H...O value (s = 1 for water).", "HB/XB", {})
PARAM(hb_coop_lin_power, Int, 1, "hb_coop_term: exponent m of the linearity factor (L_t L_t')^m, L = (1 - cos(A-H...B))/2; 0 = no linearity dependence.", "HB/XB", {})
PARAM(hb_coop_k_dd_q, Double, -1.0, "hb_coop_term, charged double donor (Nov 12, 2026, AI-generated, machine-tested, NOT human-tested; default -1 = auto = 1.66 for method revgfnff, 0 for plain gfnff since Nov 13, 2026 on operator decision; a value >= 0 forces it): the double-donor pair energy becomes k_dd (s s')^p + hb_coop_k_dd_q Q_M^2 with Q_M the formal charge of the donor molecule (its EEQ fragment or charge group): two acceptors polarised by one ion saturate each other, a three-body energy the per-fragment EEQ cannot give (r2SCAN-3c many-body energy of H3O+(H2O)n: +4.9 to +6.4 kcal/mol per pair against +1.4 to +1.8 from the kernel; NH4+(H2O)n +1.9 to +2.7 against +0.6 to +0.8; docs/REV_GFNFF_ANION_HB.md section 5). Water and every neutral donor keep k_dd exactly (Q_M = 0); the excess donor-H charge of hb_qassist was tried first and refuted by NH4+. kcal/mol per e^2; 0 (default) = off for gfnff and revgfnff; the fitted value is given in the docs. Meant together with hb_qassist on. CPU only.", "HB/XB", {})
PARAM(ion_q2_k, Double, 0.0, "Ion-pair contact term (Nov 12, 2026, AI-generated, machine-tested, NOT human-tested, opt-in investigation tool, docs/REV_GFNFF_ANION_HB.md section 8): E = -ion_q2_k sum over pairs of EEQ fragments / charge groups (A, B) with formal charges Q_A Q_B < 0 of |Q_A Q_B| S(N_AB), N_AB the GFN-FF coordination-number count between the atoms of the two ions at a non-bonded contact radius (g = 1/2 (1 + erf(-ion_q2_kn (r - r0)/r0)), r0 = ion_q2_rscale (R_i + R_j), R the CN radii), S(N) = N or the saturated n0 (1 - exp(-N/n0)) with ion_q2_sat = n0. Motivation: with formal +-1 charges (charge_groups ionpairs) the IL16 ion pairs stay +4 to +27 kcal/mol underbound (mean +20, n = 16) although the point-charge Coulomb already matches the reference; a DLPNO-CCSD(T) LED (n = 4) puts two thirds of the gap on the HF level (penetration, exchange, induction of the contact ions), one third in correlation; none scales with a hydrogen bond, all vanish for neutral partners and grow with the charge product and the overlap. kcal/mol per e^2; 0 (default) = off for gfnff and revgfnff; the formal charges are constants of the topology, Q = 0 anywhere leaves the pair unlisted (neutral systems, ion + neutral partner, metal_ions and the WATER27 / AHB21 / CHB6 cases are exactly untouched; a zwitterion's own groups are no pair). The fitted value and the leave-one-out error are in the docs. CPU only (-gpu falls back to the CPU).", "Charge", {})
PARAM(ion_q2_rscale, Double, 1.78, "ion_q2_k: contact radius scale on R_i + R_j (GFN-FF CN radii, 4/3 of the D3 covalent radii): the count of an atom pair is 1/2 at r = ion_q2_rscale (R_i + R_j), e.g. 3.1 A for H...Cl, 4.1 A for C...Cl, 2.3 A for H...O. 1.78 is the non-bonded contact scale the GFN-FF hydrogen-bond coordination number uses. Not fitted.", "Charge", {})
PARAM(ion_q2_kn, Double, 7.5, "ion_q2_k: steepness of the erf count, 1/2 (1 + erf(-ion_q2_kn (r - r0)/r0)); 7.5 is the GFN-FF coordination-number value (the HB coordination number uses 27.5). Not fitted.", "Charge", {})
PARAM(ion_q2_sat, Double, 0.0, "ion_q2_k: saturation n0 of the contact count, S(N) = n0 (1 - exp(-N/n0)); 0 (default) = linear S(N) = N (the energy grows with the contact area of the ion pair), n0 > 0 = the energy saturates at -ion_q2_k |Q_A Q_B| n0 per contact ion pair, i.e. nearly one constant per ion pair once N exceeds about 2 n0 (the comparison of both forms on IL16 is in the docs).", "Charge", {})
PARAM(hb_qassist, String, "auto", "rev-gfnff (Nov 2026, AI-generated, machine-tested, NOT human-tested; default auto = on for method revgfnff, off for plain gfnff since Nov 12, 2026 on operator decision; on / off force it): charge-assisted hydrogen-bond term for ionic donors and acceptors, own energy component (reported as HB charge-assisted). Diagnosis: the GFN-FF H-bond kernel saturates its charge scaling Q = e^(15 q)/(e^(15 q)+1) at |q| about 0.3, so an OH- acceptor (topology charge -0.925) or an H3O+ donor H (+0.515) gets the water pair energy; against r2SCAN-3c the two-body ion-water interaction is 40 % (OH-) and 30 % (H3O+) too weak and the deficit falls off exponentially with r(H...B) (docs/REV_GFNFF_ANION_HB.md). Term per donor-bonded triple A-H...B (cases 2-4): E = -K w(r) exp(-alpha (r - r0)) L^m with K = hb_qassist_k_acc max(0, -q_B - hb_qassist_q_acc0) + hb_qassist_k_don max(0, q_H - hb_qassist_q_don0) from the raw topology charges, w the erf count of the HB coordination number (0 beyond about 2.75 A), L the linearity. K = 0 for water, alcohol and amide bonds: neutral systems are untouched. on / off; off (default) is the reference for gfnff and revgfnff. CPU only (-gpu falls back to the CPU).", "HB/XB", {})
PARAM(hb_qassist_k_acc, Double, 32.0, "hb_qassist: strength (kcal/mol per e) per unit excess negative topology charge of the acceptor beyond hb_qassist_q_acc0 at r = hb_qassist_r0 and a linear bond. Fitted to DLPNO-CCSD(T)/aug-cc-pVTZ two-body OH-...H2O deficits (n = 16 pairs, rms 0.8 kcal/mol).", "HB/XB", {})
PARAM(hb_qassist_k_don, Double, 70.0, "hb_qassist: strength (kcal/mol per e) per unit excess positive topology charge of the donor hydrogen beyond hb_qassist_q_don0 at r = hb_qassist_r0 and a linear bond. Fitted to DLPNO-CCSD(T)/aug-cc-pVTZ two-body H3O+...OH2 deficits (n = 11 pairs, rms 0.6 kcal/mol).", "HB/XB", {})
PARAM(hb_qassist_q_acc0, Double, 0.60, "hb_qassist: acceptor charge threshold (e, magnitude); water O has -0.571, alcohol O -0.42, OH- O -0.925 (raw topology charges).", "HB/XB", {})
PARAM(hb_qassist_q_don0, Double, 0.40, "hb_qassist: donor-hydrogen charge threshold (e); water H has +0.285, H3O+ H +0.515 (raw topology charges).", "HB/XB", {})
PARAM(hb_qassist_alpha, Double, 2.75, "hb_qassist: decay of the radial factor exp(-alpha (r_HB - r0)), 1/A (one value for both ions; leave-one-cluster-out optimum 2.75 to 3.0).", "HB/XB", {})
PARAM(hb_qassist_r0, Double, 1.6, "hb_qassist: reference H...B distance (A) of the radial factor (the first-shell ion-water distance).", "HB/XB", {})
PARAM(hb_qassist_lin_power, Int, 1, "hb_qassist: exponent m of the linearity factor L^m, L = (1 - cos(A-H...B))/2; 0 = none.", "HB/XB", {})
PARAM(hb_qassist_bounded, Bool, false, "hb_qassist (Nov 19, 2026, AI-generated, machine-tested, opt-in): saturate the radial factor below hb_qassist_rsat. Below r_sat the exponent -alpha (r - r0) is continued as -alpha (r_sat - r0) + 1 - exp(-alpha (r_sat - r)) (same value and slope at r_sat, C1), so F(r) <= e F(r_sat) instead of exp(alpha (r0 - r)) growing to exp(alpha r0) at r -> 0. In react MD a bridged H at 0.57 A from the acceptor gave E_hbq = -1.91 Eh (docs/REV_GFNFF_REACT_HEAT_2026-11-19.md). Saturation only since the split of Nov 19, 2026: the K bound is hb_qassist_kcap. false = the former term.", "HB/XB", {})
PARAM(hb_qassist_rsat, Double, 1.5, "hb_qassist_bounded: H...B distance (A) below which the radial factor saturates; the fit data start at 1.52 A, the shortest static hbq distance in GMTKN55/MOR41/S30L-CI/sugars is 1.359 A.", "HB/XB", {})
PARAM(hb_qassist_kcap, Double, 0.0, "hb_qassist (Nov 19, 2026, AI-generated, machine-tested; this PARAM default is 0 = off, but -method revgfnff sets 18.45 since Nov 20, 2026 (preset in method_factory.cpp, an explicit flag wins, e.g. -gfnff.hb_qassist_kcap 0); plain gfnff has no hb_qassist by default): upper bound (kcal/mol) on the per-triple strength, K_t = min(K_t, hb_qassist_kcap), at every distance. 0 = off (the former term). The largest K of the fitted species is k_acc (0.925 - q_acc0) = 10.4 (OH- acceptor; H3O+ donor 8.05); halide acceptors (q -1.0) have 12.8, react-MD charges gave 38.5 to 194 (fa2, 2000 K). Independent of hb_qassist_bounded.", "HB/XB", {})
PARAM(hb_anticooperativity, Double, 0.0, "rev-gfnff candidate (Nov 2026, AI-generated, machine-tested), companion of hb_cooperativity: weakening factor a of a donor-bonded hydrogen bond A-H...B by the other H-bonds its donor A donates and its acceptor B accepts (double-donor / double-acceptor motifs), T = their smooth count (same erf form), factor 1 + c S - a T. Rings and chains have T = 0; prism/cage hexamers T about 1 to 1.3 per bond, liquid water about 1.9. 0 (default) is the reference. CPU only.", "HB/XB", {})
PARAM(pair_repulsion, String, "", "Opt-in extra intermolecular pair repulsion E = A exp(-b r) between atoms of different fragments (topological molecules), list \"El1-El2:A:b[:scope];...\" with A in kcal/mol, b in 1/Angstrom and an optional scope i (both atoms inside pair_repulsion_region), x (one inside, one outside) or o (both outside), e.g. \"Cl-H:56350:4.3:x\"; no scope = every pair; empty = off, the reference parametrisation. Fitted to GFN2 dimer scans (docs/REV_GFNFF_TODO.md entry 44). CPU only (-gpu falls back to the CPU); applies to the non-bonded repulsion pair list (20 Bohr).", "Advanced", {})
PARAM(pair_repulsion_region, String, "", "Atoms (1-based, list with ranges, e.g. \"1-173\") of the solute for pair_repulsion: defines the scopes i, x and o of pair_repulsion and the classes of hb_scale_inside/_cross/_outside (x = cross = solute-solvent, o = outside = solvent-solvent). Without a region every pair counts as outside.", "Advanced", {})
PARAM(hb_scale_inside, Double, 1.0, "H-bond factor for triples whose donor and acceptor both lie in pair_repulsion_region (multiplies hb_scale). Deviates from the reference when != 1. CPU only.", "Advanced", {})
PARAM(hb_scale_cross, Double, 1.0, "H-bond factor for triples with one of donor and acceptor in pair_repulsion_region and the other outside (solute-solvent). Deviates from the reference when != 1. CPU only.", "Advanced", {})
PARAM(hb_scale_outside, Double, 1.0, "H-bond factor for triples with neither donor nor acceptor in pair_repulsion_region (solvent-solvent). Deviates from the reference when != 1. CPU only.", "Advanced", {})
PARAM(hb_basicity_scale, String, "", "Factors on the H-bond basicity of acceptor elements, \"El:factor;El:factor\" (e.g. \"N:0.5\"); the extra key \"Nconj\" replaces the N factor on nitrogen with three neighbours that belongs to a pi system (aniline, aminotriazine, amide, pyrrole), e.g. \"N:0.5;Nconj:0.15\": basicity(B) of every atom of that element is multiplied after the reference overrides (carbonyl/nitro O, carbene C); acidity, the halogen-bond term and the xhbas table are unchanged. Deviates from the reference parametrisation (N 1.68, O 0.67 are the reference values); GFN-FF over-binds a water at N acceptors by 3 to 4 kcal/mol against GFN2 (docs/REV_GFNFF_TODO.md entry 46). The example values are provisional: they were fitted to GFN2, and a native RI-MP2 check (three models) puts Nconj nearer 0.3 to 0.5. DLPNO-CCSD(T) check (docs/REV_GFNFF_Q49_N_ACCEPTOR_DLPNO_2026-12-20.md, n = 10 complexes): the over-binding is real for NH3, pyridine and aniline only, alkyl amines are not over-bound, GFN2 under-binds every N complex; N:0.5 would leave alkyl amines 1.9 to 2.9 kcal/mol too weak. No preset. CPU only.", "Advanced", {})
PARAM(repulsion_scale, Double, 1.0, "Diagnostic factor on the GFN-FF repulsion energy (bonded and non-bonded exponential repulsion, energy, gradient and virial); 1.0 is the reference; any other value deviates from the reference parametrisation. CPU only (-gpu falls back to the CPU).", "Advanced", {})
PARAM(dispersion_scale, Double, 1.0, "Diagnostic factor on the GFN-FF D4 dispersion: pair term with its dC6/dCN force, and with a cell the homogeneous tail (E6 and E8, its dE/dCN force, its virial and the pressure_lrc correction); energy, gradient and virial. The ATM three-body term and BATM are not scaled. 1.0 is the reference; any other value deviates from the reference parametrisation. CPU only (-gpu falls back to the CPU).", "Dispersion", {})
PARAM(coulomb_scale, Double, 1.0, "Diagnostic factor on the whole GFN-FF electrostatic energy component (pair term or Ewald real/reciprocal, self term -q chi + q^2 (gam + ...)/2, Ewald self/background terms, the chi(CN) chain rule); energy, gradient and virial. The EEQ charges stay unchanged (a scaled functional has the same minimum). Refused with an implicit solvent. 1.0 is the reference; any other value deviates from the reference parametrisation. CPU only (-gpu falls back to the CPU).", "Coulomb", {})
PARAM(hb_min_pair_energy_eh, Double, 1e-9, "Drop unbound (case 1) H-bond candidates with exact |E_HB| below this (Eh); donor-bonded cases and the serial small-system search keep all. 0 keeps all.", "HB/XB", {})
PARAM(xb_min_pair_energy_eh, Double, 1e-9, "Drop halogen-bond candidates whose exact |E_XB| is below this (Eh). 0 keeps all.", "HB/XB", {})
PARAM(hb_parallel_min_pairs, Int, 500, "Run the H-bond detection on the thread pool above this many A-B pairs; 0 = always, -1 = never.", "HB/XB", {})
// ---- Dispersion ----
PARAM(dispersion_cutoff_bohr, Double, 0.0, "Cap (Bohr) of the D4 dispersion pair list; 0 means the default radii: list built at 60 Bohr, pairs evaluated up to 50 Bohr (not all pairs). Values above 50/60 change nothing; a value <= 50 is the evaluation radius and the list is built at that value + 5 Bohr (Verlet skin). With a periodic cell, 0 reduces the 50 Bohr evaluation radius to just below L_min/2 (the part beyond it is added by dispersion_tail); an explicit value must be below L_min/2.", "Dispersion", {})
PARAM(dispersion_tail, Bool, true, "Periodic cell only: add the long-range D4 tail beyond the evaluation radius for homogeneous density (g(r) = 1), from the current CN, with its force through dE/dCN; reported as 'Dispersion tail'. No effect without a cell. false leaves the pair term cut at the evaluation radius.", "Dispersion", {})
PARAM(pressure_lrc, Bool, true, "Periodic cell with dispersion_tail only: the reported pressure (MD column P, barostat) adds the long-range correction of the D4 pairs crossing the evaluation radius, tr Xi_lrc = 3 E6_tail + 5 E8_tail (homogeneous estimator g(r) = 1, not a derivative of the model energy). false: pressure from the model-energy derivative alone (behaviour before Nov 9, 2026). No effect on energies and forces.", "Dispersion", {})
PARAM(pressure_hb_crossing, Bool, true, "Periodic cell only: the reported pressure (MD column P, barostat) adds the crossing term of the sharp HB/XB search radii, the triples that enter or leave the lists under a volume change (statistical shell estimator, not a derivative of the model energy; about -31 bar on liquid water). false: pressure without it (behaviour before Nov 23, 2026). No effect on energies and forces.", "HB/XB", {})
PARAM(pressure_crossing_shell, Double, 0.03, "Width of the shell inside the HB/XB search radii, relative to the radius, from which pressure_hb_crossing extrapolates the energy density of the triples linearly to the radius (0 < value < 0.5). Smaller: more noise per step; larger: bias from the curvature (measured on water: unbiased within 1 bar for 0.01-0.05).", "HB/XB", {})
PARAM(dispersion_c6_update, Bool, true, "Recompute the D4 pair C6 from the current CN at each evaluation, so MD and optimisation agree with single points (CPU: the 'Stale-CN fix B' block at the end of GFNFF prepare, which also covers stored rev-gfnff corner lists; GPU: the device-side refresh). false keeps C6 of the setup geometry.", "Dispersion", {})
PARAM(disp_c6_fused, Bool, true, "CPU: evaluate each D4 pair's C6 and dC6/dCN inside the dispersion energy loop instead of storing them per pair every step (same values bit for bit, less memory traffic). false for the stored per-pair path.", "Dispersion", {})
PARAM(disp_half_contraction, Bool, true, "Faster per-atom contraction for the D4 C6 and dC6/dCN; it changes the summation order (energies agree to about 1e-10 Eh). false for the plain contraction.", "Dispersion", {})
// ---- Electrostatics ----
PARAM(coulomb_r_cut, Double, 0.0, "Refused when > 0 (Dec 2026): it cut only the Coulomb pair energy, not the EEQ matrix, so the forces were not dE/dx. Use eeq_distance_cutoff (cuts both, above 200 atoms) or no cutoff (0, the reference).", "Coulomb", {})
PARAM(coulomb_implicit, Bool, true, "CPU: evaluate the Coulomb pairs on the fly from per-atom data instead of storing an N^2/2 pair list; same energies. Not used with eeq_distance_cutoff > 0.", "Coulomb", {})
PARAM(coulomb_ewald, Bool, true, "Periodic cell only (CPU): the GFN-FF Coulomb pair term q_i q_j erf(g_ij r)/r is summed over all periodic images by Ewald summation (point-charge Ewald plus the real-space Gaussian correction -erfc(g_ij r)/r, charged cells with neutralising background and Gaussian background term) and the Phase-2 EEQ charges are solved with the same Ewald matrix (B3), so energy, charges and gradient are consistent. No effect without a cell; incompatible with eeq_distance_cutoff, coulomb_r_cut and an implicit solvent. false = plain distances in Coulomb and EEQ (emergency exit, not periodic).", "Coulomb", {})
PARAM(ewald_tolerance, Double, 1e-8, "coulomb_ewald: per-term tolerance eps that sets the splitting parameter alpha = sqrt(-ln eps)/r_cut and k_max = 2 alpha sqrt(-ln eps) (ewald.h). Overridden by ewald_alpha.", "Coulomb", {})
PARAM(pme, Bool, false, "Periodic cell with coulomb_ewald: evaluate the reciprocal part of the Ewald sum by smooth particle-mesh Ewald (CPU, and CUDA or ROCm with gpu_periodic), for large boxes. With ewald_r_cut 0 the real-space radius becomes 18 Bohr. Process-wide setting. Experimental, see docs/GFNFF_PME.md.", "Periodic", {})
PARAM(pme_spacing, Double, 1.0, "pme: largest mesh spacing in Bohr (the mesh is rounded up to an FFT-friendly size). Smaller is more accurate.", "Periodic", {})
PARAM(pme_order, Int, 6, "pme: order of the B-spline charge assignment, 4 to 12. Higher is more accurate.", "Periodic", {})
PARAM(gpu_d4_fp32, Bool, false, "CUDA: per-pair arithmetic of the D4 dispersion kernel in FP32 (coordinate differences, cutoff test in FP64, sums in fixed point). Applies to the compact pair list (no barostat). Changes results slightly, see docs/GFNFF_PME.md.", "GPU", {})
PARAM(dev_bonddump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_BONDDUMP.", "Developer", {})
PARAM(dev_coulomb_rowwise, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_COULOMB_ROWWISE.", "Developer", {})
PARAM(dev_d4_compact, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_D4_COMPACT.", "Developer", {})
PARAM(dev_d4_compact_build, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_D4_COMPACT_BUILD.", "Developer", {})
PARAM(dev_d4_rows, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_D4_ROWS.", "Developer", {})
PARAM(dev_dc6dcn_tables, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_DC6DCN_TABLES.", "Developer", {})
PARAM(dev_disp_share, String, "", "Developer option (SYCL): share of the compact D4 list for the helper devices of gpu_split_devices, 0 to 1. Empty = 1, all of it on the helpers.", "Developer", {})
PARAM(dev_disp_split, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_DISP_SPLIT.", "Developer", {})
PARAM(dev_eeq_cpu_share, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_CPU_SHARE.", "Developer", {})
PARAM(dev_eeq_cpu_share_timing, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_CPU_SHARE_TIMING.", "Developer", {})
PARAM(dev_eeq_cpu_threads, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_CPU_THREADS.", "Developer", {})
PARAM(dev_eeq_f32_acc, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_F32_ACC.", "Developer", {})
PARAM(dev_eeq_fp32_free, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_FREE.", "Developer", {})
PARAM(dev_eeq_fp32_matvec, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_MATVEC.", "Developer", {})
PARAM(dev_eeq_fp32_maxfree, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_MAXFREE.", "Developer", {})
PARAM(dev_eeq_fp32_packed, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_PACKED.", "Developer", {})
PARAM(dev_eeq_fp32_rho, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_RHO.", "Developer", {})
PARAM(dev_eeq_fp32_variant, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_FP32_VARIANT.", "Developer", {})
PARAM(dev_eeq_gpu_force_reject, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_GPU_FORCE_REJECT.", "Developer", {})
PARAM(dev_eeq_gpu_free, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_GPU_FREE.", "Developer", {})
PARAM(dev_eeq_mixed, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_MIXED.", "Developer", {})
PARAM(dev_eeq_no_reuse, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_EEQ_NO_REUSE.", "Developer", {})
PARAM(dev_eeq_p1_test_min_atoms, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_P1_TEST_MIN_ATOMS.", "Developer", {})
PARAM(dev_eeq_p1_trace, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_EEQ_P1_TRACE.", "Developer", {})
PARAM(dev_ewald_cells, String, "", "Developer option: 0 = build the CUDA and ROCm device Ewald real-space pair list of a periodic cell by the all-pairs search instead of the cell list (same list). Former environment variable CURCUMA_GFNFF_EWALD_CELLS.", "Developer", {})
PARAM(dev_ewald_device_fail, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_EWALD_DEVICE_FAIL.", "Developer", {})
PARAM(dev_ewald_profile, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_EWALD_PROFILE.", "Developer", {})
PARAM(dev_gpu_disp_sort, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GPU_DISP_SORT.", "Developer", {})
PARAM(dev_gpu_leak, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_GPU_LEAK.", "Developer", {})
PARAM(dev_gpu_resident_hbq, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_GPU_RESIDENT_HBQ.", "Developer", {})
PARAM(dev_hb_cells, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_HB_CELLS.", "Developer", {})
PARAM(dev_hb_dump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_HB_DUMP.", "Developer", {})
PARAM(dev_huckeldump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_HUCKELDUMP.", "Developer", {})
PARAM(dev_hybdiff, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_HYBDIFF.", "Developer", {})
PARAM(dev_invdbg, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_INVDBG.", "Developer", {})
PARAM(dev_lgfnff_grid_min_atoms, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_LGFNFF_GRID_MIN_ATOMS.", "Developer", {})
PARAM(dev_listhash, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_LISTHASH.", "Developer", {})
PARAM(dev_cell_general, Bool, false, "Developer option (test hook, Dec 2026): treat a rectangular periodic cell as a general (skewed) one: fractional-rounding minimum image, perpendicular widths, the skewed-cell code of every term. Equal to the default path to rounding (ctest pbc_triclinic T3), not bitwise. docs/GFNFF_TRICLINIC.md.", "Developer", {})
PARAM(dev_cell_reduce, Bool, true, "Developer option (test hook, Dec 2026): false skips the lattice reduction of a skewed cell; the minimum image then uses the input basis, exact only while every cutoff is below half its smallest perpendicular width (the cutoff check uses that basis). docs/GFNFF_TRICLINIC.md.", "Developer", {})
PARAM(dev_localinv_dump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Path prefix: dump the first local-inverse build of the process for the locality analysis (scripts/localinv_locality/). Former environment variable CURCUMA_LOCALINV_DUMP.", "Developer", {})
PARAM(dev_localinv_host_build, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_LOCALINV_HOST_BUILD.", "Developer", {})
PARAM(dev_cuda_row_lists, String, "", "Developer option (CUDA, Dec 2026), lists without a cell: bit mask of the lists built one row per warp with spheres around 32 atoms first (SYCL technique; same lists): 1 CN pairs, 2 D4 rows, 4 repulsion rows, 8 H-bond donor-acceptor pairs, 16 hydrogens near each atom (then the H-bond detection of the cell path). Empty = all (31), 0 = the former kernels.", "Developer", {})
PARAM(dev_cuda_eeq_loads, String, "", "Developer option (CUDA, Dec 2026): 0 = the former k_eeq_free_reduce and k_li_csr_spmv. Empty = the versions with eight loads in flight (SYCL technique); same bits.", "Developer", {})
PARAM(dev_cuda_eeq_free_rel, String, "", "Developer option (CUDA, Dec 2026): 0 = the former FP32 product without a stored matrix (dev_eeq_gpu_free 1) with FP64 coordinate differences per element. Empty = coordinates relative to the tile in FP32, no FP64 per element (SYCL technique); changes the rounding of the approximate CG matrix only.", "Developer", {})
PARAM(dev_cuda_soa_forces, String, "", "Developer option (CUDA, Dec 2026): 0 = the former D4 (compact list) and non-bonded repulsion kernels. Empty = forces on the atoms j in three separate fixed-point arrays, repulsion force on i summed per warp (SYCL technique); same gradient bits.", "Developer", {})
PARAM(dev_cuda_coulomb_xe, String, "", "Developer option (CUDA, Dec 2026, opt-in): 1 = Coulomb tiles with the far pairs (erf = 1) in FP32 pairs (two floats, about 46 bits) and near pairs evaluated afterwards in FP64 (SYCL technique). Changes the last bits of the Coulomb energy and gradient; one device only.", "Developer", {})
PARAM(dev_cuda_hb_shared, String, "", "Developer option (CUDA, Dec 2026): 0 = the former H-bond kernel. Empty = forces on A and H summed in the warp before the atomic (SYCL add_grad_shared); same gradient bits.", "Developer", {})
PARAM(dev_li_fp32, String, "", "Developer option (SYCL): 0 = factorise the blocks of the local-inverse preconditioner in FP64. Empty = FP32 together with cuda_eeq_fp32; the solution is checked in FP64 either way.", "Developer", {})
PARAM(dev_li_split, String, "", "Developer option (SYCL): 0 = build the local-inverse preconditioner on the first device only. Empty = on all devices of gpu_split_devices.", "Developer", {})
PARAM(dev_li_threads, String, "", "Developer option, CUDA and SYCL: threads per atom block of the EEQ local-inverse build (multiple of 32 up to 1024), empty = 128 on CUDA, 256 on SYCL. Changes the time only, the best value depends on the GPU.", "Developer", {})
PARAM(dev_localinv_test_indefinite, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_LOCALINV_TEST_INDEFINITE.", "Developer", {})
PARAM(dev_localinv_test_reject, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_LOCALINV_TEST_REJECT.", "Developer", {})
PARAM(dev_memcp, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_MEMCP.", "Developer", {})
PARAM(dev_nbdiag, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_NBDIAG.", "Developer", {})
PARAM(dev_phase, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_PHASE.", "Developer", {})
PARAM(dev_pibo_dump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_PIBO_DUMP.", "Developer", {})
PARAM(dev_ppcg_gpu_timing, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_PPCG_GPU_TIMING.", "Developer", {})
PARAM(dev_ppcg_iters, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_PPCG_ITERS.", "Developer", {})
PARAM(dev_ppcg_matvec_block, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_PPCG_MATVEC_BLOCK.", "Developer", {})
PARAM(dev_profile, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_PROFILE.", "Developer", {})
PARAM(dev_rocm_coul_tile, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_COUL_TILE.", "Developer", {})
PARAM(dev_rocm_disp_fused, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_DISP_FUSED.", "Developer", {})
PARAM(dev_rocm_fail_dc6tab, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_FAIL_DC6TAB.", "Developer", {})
PARAM(dev_rocm_fail_repdev, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_FAIL_REPDEV.", "Developer", {})
PARAM(dev_rocm_hb_gather, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_HB_GATHER.", "Developer", {})
PARAM(dev_rocm_hb_light, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 0 = the light H-bond kernel k_hbonds_c12 (cases 1 and 2, ROCm, no cell) is not used.", "Developer", {})
PARAM(dev_rocm_spheres, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 0 = list rebuilds without a cell search all pairs (ROCm), not the spheres around 32 consecutive atoms.", "Developer", {})
PARAM(dev_rocm_d4_pairs, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 0 = the compact D4 gradient kernel of ROCm (no cell) works in FP64, not in FP32 pairs.", "Developer", {})
PARAM(dev_rocm_coul_pairs, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 0 = the implicit Coulomb tiles of ROCm form the far pairs in FP64, not in FP32 pairs.", "Developer", {})
PARAM(dev_rocm_nm_pairs, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 0 = the FP64 product of rocm_eeq_no_matrix forms every entry in FP64, not the far entries in FP32 pairs.", "Developer", {})
PARAM(dev_ws_parts_per_thread, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. CPU GFN-FF with several threads: number of partitions per thread (1 to 16; empty = 4 from 4000 atoms on, else 1); threads take the partitions from a counter, so slower cores take fewer. The partitions are summed in index order: the result depends on threads x this value, not on the schedule.", "Developer", {})
PARAM(dev_cpu_recip, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. 1 = CPU pair loops form one quotient for the three gradient components instead of three divisions (D4 compact list); the last bit of the gradient changes.", "Developer", {})
PARAM(dev_rocm_lean_step, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_LEAN_STEP.", "Developer", {})
PARAM(dev_rocm_rep_dump, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_REP_DUMP.", "Developer", {})
PARAM(dev_rocm_rep_gather, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_REP_GATHER.", "Developer", {})
PARAM(dev_rocm_single_stream, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_SINGLE_STREAM.", "Developer", {})
PARAM(dev_rocm_split_same_device, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_SPLIT_SAME_DEVICE.", "Developer", {})
PARAM(dev_stepphase, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_STEPPHASE.", "Developer", {})
PARAM(dev_vram, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_GFNFF_VRAM.", "Developer", {})
PARAM(eeq_p1_sparse, String, "", "Phase-1 (topological) EEQ by sparse solves, for large systems: 2 = on for large systems, 0 = dense. Empty = built-in choice. Former CURCUMA_EEQ_P1_SPARSE.", "Performance", {})
PARAM(dev_rocm_eeq_dense_check_log, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_EEQ_DENSE_CHECK_LOG.", "Developer", {})
// ---- revgfnff / GFN-FF diagnostics, former CURCUMA_* environment variables (Claude Generated, Dec 19, 2026) ----
// Read once per process on first use, after GFNFF::GFNFF loaded them (gfnff_dev_options.h); log or check only unless
// the help text says otherwise. Defaults = the behaviour without the former variable (bitwise).
PARAM(dev_react_eventlog, Bool, false, "Developer: one REACT_EV line per react event (kind, pair, r/rcov) on stdout regardless of the verbosity, plus REACT_EVSTATE lines. Log only. Former CURCUMA_REACT_EVENTLOG=1.", "Developer", {})
PARAM(dev_reactscan, Bool, false, "Developer: per-scan trace of stretched bonds in the react scan; also disables the neighbour-list scan (full loop). Former CURCUMA_REACTSCAN.", "Developer", {})
PARAM(dev_react_scan_check, Bool, false, "Developer: run the neighbour-list react scan and the full O(N^2) loop in every scan, compare them bit for bit and abort on a difference; summary line on stderr at exit. The run keeps the full loop's result. Former CURCUMA_REACT_SCAN_CHECK=1.", "Developer", {})
PARAM(dev_react_fd, Int, 0, "Developer: up to N finite-difference checks of the assembled react surface during MD (central differences of the energy with the scan suspended against the analytic gradient of the same call), REACT_FD lines. Perturbs the run afterwards (EEQ history). 0 = off. Former CURCUMA_REACT_FD=N.", "Developer", {})
PARAM(dev_react_fd_h, Double, 1e-3, "Developer: dev_react_fd step in Angstrom. Former CURCUMA_REACT_FD_H.", "Developer", {})
PARAM(dev_react_fd_h2, Double, 0.0, "Developer: dev_react_fd second step in Angstrom at the same state (separates truncation from a gradient defect), 0 = none. Former CURCUMA_REACT_FD_H2.", "Developer", {})
PARAM(dev_react_fd_every, Int, 4000, "Developer: dev_react_fd minimum number of energy calls between two checks. Former CURCUMA_REACT_FD_EVERY.", "Developer", {})
PARAM(dev_react_fd_form, Bool, false, "Developer: dev_react_fd only at calls with a forming metal-pair transition on the tight switch. Former CURCUMA_REACT_FD_FORM.", "Developer", {})
PARAM(dev_react_fd_undo, Bool, false, "Developer: dev_react_fd checks the calls in which a transition was undone (any pair); freezes the react scan and list refreshes during the differences. Former CURCUMA_REACT_FD_UNDO=1.", "Developer", {})
PARAM(dev_react_fd_any, Bool, false, "Developer: dev_react_fd checks every call with a transition in flight, not only metal pairs; freezes the react scan and list refreshes during the differences. Former CURCUMA_REACT_FD_ANY=1.", "Developer", {})
PARAM(dev_react_fd_after_begin, Int, -1, "Developer: with dev_react_fd_any only the call k calls after the last begin (0 = the begin call itself), -1 = every call. Former CURCUMA_REACT_FD_AFTER_BEGIN=k.", "Developer", {})
PARAM(dev_react_q10, Bool, false, "Developer: one Q10UNDO line per undone formation with the decomposition of the undo jump (four extra workspace evaluations, trajectory unchanged); stores each corner's topology for its H-bond re-detection as react_corner_consistent does. Former CURCUMA_REACT_Q10=1.", "Developer", {})
PARAM(dev_react_r5_check, Bool, false, "Developer: stage R5 consistency check of the react parameter sets, summary line on stderr at exit. Former CURCUMA_REACT_R5_CHECK=1.", "Developer", {})
PARAM(dev_react_r5_diff, Bool, false, "Developer: stage R5 spike, how far the parameter change of a react event reaches (geometry and topology part, two lines per event; one extra parameter generation). Former CURCUMA_REACT_R5_DIFF=1.", "Developer", {})
PARAM(dev_react_r5_prof, Bool, false, "Developer: stage R5 timing profile of react rebuilds and set-up phases, printed at exit. Former CURCUMA_REACT_R5_PROF=1.", "Developer", {})
PARAM(dev_react_gpu_summary, Bool, false, "Developer: print the GPU react host/device step summary also at verbosity 0. Former CURCUMA_REACT_GPU_SUMMARY.", "Developer", {})
PARAM(dev_fragens_trace, Int, 0, "Developer: fragment-charge ensemble bookkeeping line every N steps (entries, instances, groupings), 0 = off. Former CURCUMA_FRAGENS_TRACE=N.", "Developer", {})
PARAM(dev_revdump, Bool, false, "Developer: print every resolved rev setting once (rev dump lines). Former CURCUMA_REVDUMP=1.", "Developer", {})
PARAM(dev_sharedump, Bool, false, "Developer: rev valence-share table per corner and per-pair well depths (share dump lines). Former CURCUMA_SHAREDUMP=1.", "Developer", {})
PARAM(dev_welldump, Bool, false, "Developer: runtime inputs of the rev bond well per evaluation (WELLDUMP lines). Former CURCUMA_WELLDUMP.", "Developer", {})
PARAM(dev_blenddump, Bool, false, "Developer: rev topology-corner blend weights per call. Former CURCUMA_BLENDDUMP=1.", "Developer", {})
PARAM(dev_pair_dump, Bool, false, "Developer: per-pair and per-atom EEQ dump; only in a build with -DCURCUMA_PAIR_DUMP_ENABLED. Former CURCUMA_PAIR_DUMP.", "Developer", {})
PARAM(dev_hbcoop_dump, Bool, false, "Developer: per-triple dump of the H-bond cooperativity term. Former CURCUMA_HBCOOP_DUMP.", "Developer", {})
PARAM(dev_hbq_dump, Bool, false, "Developer: per-triple dump of the charge-dependent H-bond factors. Former CURCUMA_HBQ_DUMP.", "Developer", {})
PARAM(dev_ionq2_dump, Bool, false, "Developer: dump of the ion Q2 neighbour counts. Former CURCUMA_IONQ2_DUMP.", "Developer", {})
PARAM(dev_virial_dump, Bool, false, "Developer (MD with pressure): virial tensor and per-term traces on stderr at every read, for CPU/GPU comparisons. Former CURCUMA_GFNFF_VIRIAL_DUMP=1.", "Developer", {})
PARAM(dev_rocm_eeq_fp32, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_EEQ_FP32.", "Developer", {})
PARAM(dev_rocm_eeq_fp32_delta, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_EEQ_FP32_DELTA.", "Developer", {})
PARAM(dev_rocm_eeq_small, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_EEQ_SMALL.", "Developer", {})
PARAM(dev_rocm_fail_schur, String, "", "Developer option (diagnostics or A/B switch), empty = off or built-in default. Former environment variable CURCUMA_ROCM_FAIL_SCHUR.", "Developer", {})
PARAM(dev_rep_cells, String, "", "Developer option: 0 = build the CUDA non-bonded repulsion pair list of a periodic cell by the all-pairs search instead of the cell list.", "Developer", {})
PARAM(dev_cn_cells, String, "", "Developer option: 0 = build the CUDA coordination-number pair list of a periodic cell by the all-pairs search instead of the cell list.", "Developer", {})
PARAM(ewald_r_cut, Double, 0.0, "coulomb_ewald: real-space cutoff (Bohr) of the Ewald sum; 0 = automatic, min(L_min/2, max(17.5 sqrt(L_min/40), r_g)) (prefactor 15 before P1) with r_g = 6 sqrt(2 max alp_i) the radius beyond which every Gaussian correction erfc(g_ij r) is below 2e-17. The loop radius is max(ewald_r_cut, r_g) and must stay below L_min/2.", "Coulomb", {})
PARAM(ewald_kernel_cache_mb, Double, 1024.0, "coulomb_ewald (P1): memory cap in MB of the real-space kernel values stored once per geometry (16 bytes per pair) and shared by the periodic EEQ iterations and the Coulomb energy; above it the kernel is evaluated in every matrix-vector product (slower, same numbers). 0 = never store.", "Coulomb", {})
PARAM(ewald_alpha, Double, 0.0, "coulomb_ewald: splitting parameter alpha (1/Bohr); 0 = from ewald_tolerance and the cutoff. An explicit value keeps k_max = 2 alpha sqrt(-ln ewald_tolerance). For alpha-independence tests.", "Coulomb", {})
PARAM(farfield_shortcut, Bool, true, "CPU Coulomb energy and EEQ matrix: use 1/r for erf(g r)/r where g r >= 6.5 (CPU and GPU), where erf is exactly 1.0 in FP64. Bit-identical in the cases checked; false evaluates erf everywhere. The CUDA and ROCm Coulomb and EEQ kernels honour it, with the same threshold (coulomb_farfield.h); the periodic Ewald hybrid does not use these kernels.", "Coulomb", {})
// ---- Pair lists ----
PARAM(nb_cell_list_min_atoms, Int, 800, "From this atom count on, non-bonded neighbours (repulsion, HB/XB, cutoff Coulomb) come from a cell list; below, all pairs are scanned. 0 = always the cell list.", "Pair lists", {"hb_cell_list_min_atoms"})
PARAM(nonbonded_skin_bohr, Double, 2.0, "Verlet skin (Bohr) of the repulsion and cutoff Coulomb lists, rebuilt once an atom moved more than skin/2 (exact). Active from nb_cell_list_min_atoms on; 0 uses nonbonded_rebuild_every.", "Pair lists", {})
PARAM(list_fast_rebuild, Bool, true, "Periodic cell: rebuild the pair and H-bond lists (every barostat step) by the faster routes of L1 (cell-list D4 coordination number, ...) whose lists and values equal the full rebuild bit for bit; false runs the former full rebuilds. CUDA, also without a cell: the device D4 pair list is written in its final order by the row build (same list, no sort buffers, lower device-memory peak); false sorts as before.", "Pair lists", {})
PARAM(d4_cn_cell_list, Bool, true, "Without a periodic cell: the coordination number of every D4 dispersion list rebuild comes from a cell list (pairs within twice the largest covalent-radius sum; farther pairs add exactly zero) instead of all N^2 pairs, with the same bits. 6200 atoms: 128 ms per rebuild on one core with the full pass. false runs the full pass. With a cell list_fast_rebuild decides.", "Pair lists", {})
PARAM(nonbonded_rebuild_every, Int, 1, "With nonbonded_skin_bohr 0: rebuild the repulsion and cutoff Coulomb lists every N energy calls; 1 is always safe. See GFNFF_PAIR_LIST_REFRESH.md.", "Pair lists", {})
// ---- Implicit solvation (use the dotted -gfnff.solvent; the flat -solvent is shared) ----
PARAM(solvent, String, "none", "Implicit solvent for native GFN-FF ALPB, such as water or dmso; 'none' = gas phase, and the EEQ charges feel the solvent. Names are case-insensitive and accept the xtb aliases; an unknown solvent is an error. Use -gfnff.solvent, since the flat -solvent is shared.", "Solvation", {})
PARAM(solvent_model, String, "alpb", "Solvation model. GFN-FF has ALPB only, as the reference: 'gbsa' (or code 2) runs ALPB with a warning.", "Solvation", {})
PARAM(solvent_state, String, "gsolv", "Reference state of the solvation free energy, as xtb --gfnff --alpb water [state]: 'gsolv' (default), 'bar1M' or 'reference'. Case-insensitive; anything else is an error.", "Solvation", {})
// ---- Deliberate deviations from the reference (docs/KNOWN_ISSUES_ARCHIVE.md switch table) ----
PARAM(nh_linear_fix, Bool, true, "Keep a 2-coordinate N-H nitrogen from becoming sp by the angle-only rule (> 160 deg), which lets stretched N-H geometries optimise into a too deep artefact. false = reference rule.", "Reference", {})
PARAM(storsion_reference_loop_bug, Bool, false, "Reproduce the reference loop bug that evaluates only the last C#C triple-bond torsion; curcuma sums all of them. true only to match reference totals.", "Reference", {})
// Claude Generated (Oct 2026): opt-in correction of the Coulomb TERM 1b chain rule at CN = 0 (FFWorkspace::postProcess).
PARAM(cn_zero_guard, Bool, false, "Gradient-only correction of the Coulomb chain-rule term dE/dCN_i = -q_i*cnf_i/(2*sqrt(CN_i) + 1e-16) (TERM 1b, gfnff_engrad.F90) for an atom whose coordination number is exactly 0. For an isolated atom (e.g. Cl- without any neighbour within reach of the erf counting function) 0.5*(1+erf(x)) rounds to exactly 0 in FP64 while its analytic derivative exp(-x^2) does not, so the reference formula multiplies a tiny dCN/dR by q*cnf*1e16 and produces a spurious force (measured 3.9e-3 Eh/Angstrom on the Cl of (AB)3 + Cl-). The energy uses sqrt(max(CN,0)) and is constant there, so the correct derivative is 0. true sets that term to 0 when CN_i <= 0 (exact test, no threshold: for CN > 0 the formula is the derivative of the energy actually evaluated). Never changes the energy; changes the gradient only for structures with an atom at CN = 0. Since Oct 31, 2026 the guard is always applied when a fragment-charge override is active (-gfnff.charge_groups file|auto|ionpairs, frag_charge_model ensemble variants), because those put a full charge on an isolated counter-ion (measured 0.93 / -1.02 Eh/Angstrom on a Cl- with rest per_fragment groups, pdmaema-ab2-h2-water24-cl2.grad-defect); this parameter only decides whether the guard is also applied with the reference charge model. Default false = reference formula there (an isolated atom of a neutral system has q = 0, so the term is 0 either way). Method revgfnff sets it true unless the flag is given explicitly (Nov 20, 2026: a fluoride H-bonded at 2.25 A has CN = 0 exactly and got 18.8 Eh/Angstrom in react MD); plain gfnff keeps false. GPU: CUDA (since Oct 31, 2026) and ROCm (since Nov 24, 2026) apply the same test in k_coulomb_postprocess, no fallback.", "Advanced", {})
PARAM(hh_repulsion_bpair, Bool, true, "Classify H...H 1,3/1,4 repulsion from the bond-pair table, as the reference. false uses a BFS bond count, which can depend on the atom order.", "Reference", {})
PARAM(amideh_acidity_order_bug, Bool, false, "Reproduce the reference atom-order bug in the amide-H donor acidity, which makes the H-bond depend on whether N precedes its H. true only to match reference totals.", "Reference", {})
// OPERATOR NOTE (Sep 25, 2026): default false adopted from feature/multi-gpu; RE-EVALUATE when rev-gfnff stage 3 (the H/C/N/O/F/Cl element-table refit, docs/REV_GFNFF_ROADMAP.md WP5) happens - not settled permanently.
PARAM(dispersion_atm, Bool, false, "Add a D4 three-body (ATM) term over bonded triples. The reference dispersion is pairwise, so it is off.", "Reference", {})
PARAM(rev_oxonium_angle_r0, Double, 0.0, "rev-gfnff oxonium centre (Nov 13, 2026, Claude Generated, AI-generated, machine-tested, NOT human-tested, opt-in, revgfnff only): equilibrium angle in degrees of the X-O-Y angles at a three-coordinate oxygen without pi character (H3O+, R-OH2+, R2OH+) none of whose hydrogens is bonded to a second atom (a shared proton as in the one-fragment Zundel H5O2+ excludes both oxygens; they keep the reference terms, TODO #26 (ii)). 0 (default) = off: the reference gives such an oxygen the generic sp3 value 109.5 with the generic force constant, and the +0.5 e hydrogens' Coulomb repulsion then flattens H3O+ (planar, 3.8 kcal/mol below the pyramid; r2SCAN-3c pyramidal, inversion barrier +1.9). An O+ with three bonds is isoelectronic with N with three bonds; the reference's saturated-N rule is theta0 = 104 deg with f2 = 0.40 + 0.19 nH + 0.25 nO + 0.01 nC (gfnff_ini.f90:1528-1533). Setting this to 104 applies that rule's angle; see rev_oxonium_angle_f2 for the force constant. Ignored without rev_enabled (-method revgfnff). docs/REV_GFNFF_OXONIUM.md", "Reactive", {})
PARAM(rev_oxonium_angle_f2, Double, 0.0, "rev-gfnff oxonium centre: increment k of the angle force-constant factor of every H-O-H angle (nH = 2 outer hydrogens, i.e. one H...H pair) at a three-coordinate non-pi oxygen when rev_oxonium_angle_r0 is active, f2 = 0.40 + 0.19 nH + 0.25 nO + 0.01 nC + k nH (nH - 1) / 2 with nH, nO, nC counted over the two outer atoms of the angle as in the reference. 0 (default) = the saturated-N rule alone, which pyramidalises CH3OH2+ and EtOH2+ correctly (sum of angles 337 / 335 against r2SCAN-3c 336 / 333 deg) but leaves H3O+ nearly planar (357), because the Coulomb repulsion of the +0.5 e hydrogens grows with the number of H...H pairs (3 in H3O+, 1 in R-OH2+, 0 in R2OH+). k = 0.7 puts the H3O+ minimum at the reference pyramid (337 vs 335; fitted on H3O+ alone, n = 1; CH3OH2+ 334 and EtOH2+ 332 were the hold-out) but makes the fixed-bond inversion barrier 4.0 kcal/mol against 1.9: the angle term cannot give both the minimum and a soft inversion against the Coulomb drive. No effect while rev_oxonium_angle_r0 is 0.", "Reactive", {})
PARAM(rev_oxonium_cn_scale, Double, 1.0, "rev-gfnff oxonium centre (Nov 13, 2026, Claude Generated, opt-in, revgfnff only): scale s of the coordination-number excess above 2 of a three-coordinate non-pi oxygen in the dynamic bond length, r_O = r0_O + cnfak_O (2 + s (CN_O - 2)). 1 (default) = the reference, whose cnfak_O = 0.305 bohr per coordination unit (three times nitrogen's 0.098) stretches every oxonium O-H by 0.04 to 0.06 A (H3O+ 1.025, CH3OH2+ 1.034 A against r2SCAN-3c 0.981 / 0.977) while the real O-H grows by 0.02 A from water to H3O+. 0 = the oxonium oxygen keeps the radius of a two-coordinate oxygen. The gradient path is unchanged (cnfak_i is scaled and r0_base_i shifted so that r0 stays linear in CN). Ignored without rev_enabled.", "Reactive", {})
PARAM(inversion_role_rule, String, "reference", "How the out-of-plane (inversion) term of a 3-coordinate centre assigns its three neighbours to the roles jj (damping hub), kk and ll (out-of-plane atom). reference (default for plain -method gfnff, which stays at Fortran-port fidelity) = the verbatim port: the neighbours are distance-sorted with ssort (gfnff_helpers.f90:267-289), whose early exit leaves the list partly unsorted, so the roles - and the energy - depend on the atom order of the input (RSE43/P25 4.29, BHPERI/04ts 2.42 kcal/mol over atom orders). sorted = what the reference comment states as the intent: jj nearest, ll farthest neighbour, a full sort (ties by atom index); order-independent but the roles switch discontinuously where two neighbour distances cross; weak r2SCAN-3c improvement (37.60 vs reference's 38.04), mostly from one correlated C60ISO block. orbit = the mean of the term over all six role assignments of the three neighbours (hub included); exactly order-independent and smooth in the geometry, no new constant, no measured accuracy cost (r2SCAN-3c 38.00) - fixes a genuine symmetry violation (up to 9.9 kcal/mol over atom orders on 106 GMTKN55 structures); this is the default for method revgfnff/gfnff-rev (set in method_factory.cpp's createNativeGfnff(), overridable with this flag), since there the whole point is deliberate, measured deviation from the reference. Claude Generated (Oct 2026), AI-generated and machine-tested only; see test_cases/revgfnff/_log/INVERSION_ORDER_STATUS.md for the r2SCAN-3c comparison.", "Reference", {})
// Claude Generated (Nov 2026): atom-order switches, docs/GFNFF_ORDER_DEPENDENCE.md. inversion_sort_xtb defaults to
// xtb since Nov 24, 2026 (operator decision, pprcht ssort is a translation bug); dgam_pi_membership stays = both references.
PARAM(inversion_sort_xtb, Bool, true, "Sort the three neighbours of an inversion centre by distance with the selection sort of xtb (gfnff_ini2.F90 ssort). Default true since Nov 24, 2026: xtb is the correct implementation; the ssort of the pprcht port stops early (exit instead of go to), leaves some input orders unsorted and makes the inversion energy depend on the atom numbering and jump at distance ties (docs/GFNFF_ORDER_DEPENDENCE.md). false restores the pprcht behaviour, bit-compatible with the pprcht port before Nov 2026; use it for comparisons against pprcht.", "Reference", {})
PARAM(dgam_pi_membership, Bool, false, "EEQ hardness correction of nitrogen (dgam, -0.14 pi / -0.16 amide): test true pi membership. Default false keeps pprcht and xtb, which test the compact pi list by atom index, so the Coulomb energy depends on the atom numbering.", "Reference", {})
// Claude Generated (Nov 2026): diagnostic switches for the two metal-bond rules of gfnff_ini.f90, both on as in the reference.
PARAM(eta_bond_promotion, Bool, true, "Metal-eta bonds (transition metal bonded to an eta-coordinated pi ligand atom) get bond type 6: bstren(6) = 0.78 and the r0 shift eta_shift*nb(20,metal) (gfnff_ini.f90:1122-1123, 1252-1253). false keeps them M-X (bond type 5). Diagnostic: only true reproduces the reference.", "Reference", {})
PARAM(tmtm_mchar_attenuation, Bool, true, "Transition metal-transition metal bonds: bond strength times (1 - min(2*mchar_i + 2*mchar_j, 0.5)), mchar = metallic character (gfnff_ini.f90:1195-1197). false omits the factor. Diagnostic: only true reproduces the reference.", "Reference", {})
// ---- GPU ----
PARAM(gpu_block_size, Int, 0, "GPU kernel block size: 0 adaptive, else 32, 64, 128, 256 or 512.", "GPU", {})
PARAM(gpu_frag_charge_placement, Bool, true, "CUDA GFN-FF with frag_charge_model ensemble on a charged system of several fragments (Nov 2026, AI-generated, machine-tested, NOT human-tested; docs/FRAG_CHARGE_MODEL.md 'GPU'): true = ask the ensemble for its charge placements on the host and, when exactly one variant of weight 1 results (an ion next to neutral fragments, decided by the electron-count parity rule; the blend is then exactly that variant), run it on the device with that variant's fragment groups and integer charges instead of the reference rule (charge on the fragment of atom 1). Several variants, a window contact (frag_charge_s_max > 1) or a failed variant take the counted CPU fallback as before (-gpu_strict true stops). The plan is re-asked at the 0.5 Bohr displacement trigger; a changed plan is a counted fallback and the device keeps the set-up placement. false = the counted CPU fallback for every charged multi-fragment system (behaviour before Nov 2026). ROCm: always the CPU fallback (no CN = 0 guard on the device).", "GPU", {})
PARAM(gpu_cn_pair_regen, Bool, true, "GPU: rebuild the CN-derivative pair list when the topology displacement check fires. false builds it once.", "GPU", {})
PARAM(gpu_cn_pair_regen_every, Int, 0, "GPU: also rebuild the CN-derivative pair list every N gradient steps; 0 = on the displacement check only.", "GPU", {})
PARAM(gpu_cn_pair_cutoff_factor, Double, 2.5, "GPU CN-derivative pair list cutoff, factor*(rcov_i+rcov_j). Larger is slower and more complete, smaller is faster and truncates more.", "GPU", {})
PARAM(gpu_cn_pair_skin_bohr, Double, 1.0, "GPU: Verlet skin (Bohr) of the CN pair list, rebuilt only once atoms moved far enough to lose a term above 1e-29. Negative rebuilds at every topology check.", "GPU", {})
PARAM(gpu_eeq_overlap, Bool, true, "CUDA: the device EEQ solve waits only for its own inputs and overlaps with the dispersion and charge-independent kernels. false waits for all earlier work.", "GPU", {})
PARAM(gpu_dispersion_overlap, Bool, true, "GPU: run the D4 dispersion gradient kernel parallel to the EEQ solve, which it does not need; changes only the summation order. false runs it after.", "GPU", {})
PARAM(gpu_hb_detect_on_device, Bool, true, "GPU: build the H-bond triples on the device at each HB/XB refresh (same set as the host, other order; halogen bonds stay on the host). false = host detection.", "GPU", {})
PARAM(gpu_hb_detect_verify, Bool, false, "With gpu_hb_detect_on_device: also run the host detection at each refresh and report differences (HBVERIFY lines on stderr). Diagnostic only.", "GPU", {})
PARAM(gpu_staged_list_upload, Bool, true, "GPU MD: convert rebuilt pair lists on host threads into pinned memory and copy them asynchronously (CUDA: D4, repulsion, H-bond; ROCm: repulsion). false = serial copies.", "GPU", {})
PARAM(gpu_coulomb_implicit, Bool, true, "GPU: enumerate the Coulomb pairs on the device instead of uploading an N^2/2 host list. Not used with eeq_distance_cutoff > 0.", "GPU", {})
PARAM(gpu_disp_pairs_on_device, Bool, true, "GPU: build the D4 dispersion pair list on the device, in the host order. false builds it on the host.", "GPU", {})
PARAM(gpu_rep_pairs_on_device, Bool, true, "GPU: rebuild the repulsion pair list on the device when the skin rule fires; only for distance-filtered lists (nb_cell_list_min_atoms). false builds it on the host.", "GPU", {})
PARAM(gpu_periodic, Bool, false, "CUDA and ROCm GFN-FF with a periodic cell (opt-in): local terms (CN, D4 pair term and tail, repulsion, bonded terms, HB/XB) on the device with the minimum image. With coulomb_ewald true (default) the periodic hybrid: Ewald Coulomb and periodic EEQ as on the CPU (operator and Ewald sum on the device, see gpu_ewald_device); with coulomb_ewald false a minimum-image Coulomb sum and a non-periodic EEQ. false = every periodic cell runs on the CPU.", "GPU", {})
PARAM(gpu_ewald_device, Bool, true, "CUDA and ROCm periodic hybrid (gpu_periodic, coulomb_ewald): Ewald pair sum (energy, gradient, virial) and the operator of the periodic pcg EEQ on the device. false = both on the host (the S2 hybrid), for comparison. Device failures fall back to the host, counted.", "GPU", {})
PARAM(eeq_mixed_precision, Bool, false, "GPU EEQ: factor the matrix in FP32 and refine to FP64 accuracy, for FP64-weak cards. Opt-in; few-fragment paths only.", "GPU", {})
PARAM(eeq_mixed_precision_iters, Int, 2, "Refinement steps of eeq_mixed_precision, at least 1.", "GPU", {})
PARAM(gpu_block_jacobi_max_frag_atoms, Int, 300, "GPU pcg: fragments larger than this get the diagonal instead of the dense block-Jacobi preconditioner, whose build grows steeply with size. See EEQ_SOLVER_CONTROL.md.", "GPU", {})
PARAM(gpu_block_jacobi_max_nfrag, Int, 400, "GPU pcg: above this many fragments no block-Jacobi preconditioner is built (one host round trip per fragment); the diagonal Jacobi is used.", "GPU", {})
PARAM(gpu_split_devices, String, "auto", "CUDA: GPUs to split one molecule over (Coulomb tiles, ppcg EEQ). 'auto' = the -gpu_devices pool or all, unless pinned or a batch worker; a list like '0,1'; 'none'. ROCm: only with rocm_multi_gpu_split true. SYCL: only when set to a list or 'auto'; with cuda_eeq_fp32 true the FP32 matrix is spread over the GPUs.", "GPU", {})
PARAM(gpu_split_min_atoms, Int, 1000, "CUDA: use the multi-GPU split from this many atoms on.", "GPU", {})
PARAM(gpu_split_eeq_min_atoms, Int, 4000, "CUDA: split the EEQ over several GPUs from this many atoms on; below, the peer latency outweighs the gain. See MULTI_GPU.md.", "GPU", {})
PARAM(gpu_eeq_mixed_precision, Bool, true, "CUDA multi-GPU EEQ: PCG matvec on an FP32 copy, restarted from the FP64 residual until the FP64 tolerance is met. false (or CURCUMA_EEQ_MIXED=0) = FP64.", "GPU", {})
PARAM(cuda_eeq_fp32, String, "auto", "true, false or auto (SYCL true, CUDA false). CUDA and SYCL, projected-PCG EEQ: keep the dense EEQ matrix only in FP32 storage (half the memory of the largest device buffer, no cuBLAS stack: more atoms per card). Entries are formed in FP64 and rounded once; the CG runs on the FP32 matrix and is corrected once with the true residual from a matrix-free FP64 product (charges equal to FP64 within 1e-10 e on the tested systems). Changes results within the solver tolerance; false = FP64 matrix. ROCm ignores it. Measurement variants: docs/GFNFF_GPU_EEQ_FP32_2026-12-15.md", "GPU", {})
PARAM(gpu_eeq_mixed_rho, Double, 1e-5, "gpu_eeq_mixed_precision: each FP32 round stops at this fraction of its starting residual. Larger values need more FP64 restarts.", "GPU", {})
PARAM(rocm_dc6dcn_tables, Bool, false, "ROCm: per-pair C6 and dC6/dCN from per-atom partner tables (the CUDA scheme) instead of the fused gather, which is faster. CURCUMA_DC6DCN_TABLES=0|1 overrides it.", "GPU", {})
PARAM(rocm_device_schur, Bool, true, "ROCm: do the Schur step of the dense EEQ solve on the device, so only nfrag + nfrag^2 numbers reach the host. false does it on the host.", "GPU", {})
PARAM(rocm_fixed_point, Bool, true, "ROCm: sum forces, dE/dCN, energies and CN in 64-bit fixed point, so repeated runs are bitwise identical. false uses FP64 atomics.", "GPU", {})
// Claude Generated (Dec 3, 2026): ROCm kernel switches, environment variables until Dec 3, 2026. Read by
// GFNFFHipComputationalMethod::readRocmOptions (qm_methods/gfnff_hip_method.h); fallbacks = RocmGfnffOptions members.
PARAM(rocm_coul_fast, Bool, true, "ROCm: Coulomb tiles with the rsqrt far field (CUDA form). false runs the former tile kernel (different last bits).", "GPU", {})
PARAM(rocm_disp_half, Bool, true, "ROCm with rocm_fixed_point: D4 gradient gather over each pair once, partner terms by fixed-point atomics. false runs the full-row gather (the kernel the multi-GPU D4 split compares against).", "GPU", {})
PARAM(rocm_gather_shfl, Bool, true, "ROCm: wave-shuffle reductions in the repulsion, H-bond slot and half-list D4 gathers (same sums as the LDS tree). false runs the LDS-tree kernels.", "GPU", {})
PARAM(rocm_hb_waves8, Bool, false, "ROCm, no cell: launch the H-bond kernel with waves_per_eu 8. Inactive by measurement (no gain in an MD step); kept for tests.", "GPU", {})
PARAM(rocm_eeq_dense_check, Int, 1, "ROCm: FP64 residual check of the dense device EEQ solve; a solve with |b - Aq|/|b| > 1e-9 is replaced by the CPU EEQ (counted fallback). 0 = off, 1 = on, 2 = on and every check rejects (test hook).", "GPU", {})
PARAM(rocm_solver_lock, Bool, false, "ROCm: serialise the rocSOLVER calls of all workers of the process. Process-wide: true from any ROCm method (gfnff or xtb scope) switches it on until the process ends. Does not make several workers per device safe.", "GPU", {})
// Claude Generated (Dec 2026, P4): stream overlap of the GFN-FF step on ROCm (docs/ROCM_STREAM_OVERLAP_2026-12-05.md).
PARAM(rocm_eeq_event_order, Bool, true, "ROCm, with gpu_eeq_overlap: the device projected-PCG EEQ waits on an event after the EEQ right-hand side is built on the workspace main stream, instead of a blocking copy on the null stream that waits for every stream. Same charges bit for bit. false keeps the null-stream copy.", "GPU", {})
PARAM(rocm_disp_early, Bool, true, "ROCm, with gpu_dispersion_overlap, 500 atoms and more (worker streams): launch the D4 gradient gather on the pairwise stream right after dc6dcn, parallel to the EEQ solve, instead of after it; same bits with rocm_fixed_point. Below 500 atoms (one stream) it is always launched early. false keeps the launch after the EEQ.", "GPU", {})
PARAM(rocm_eeq_matfree, Bool, true, "ROCm, projected-PCG EEQ (500 atoms and more) with the FP32 matvec: the CG product A p forms the matrix entries on the fly in FP32 instead of rocblas_ssymv on a stored FP32 copy of A (no N^2 FP32 copy). Changes the charges in the last bits; convergence is still tested on the FP64 residual. Standalone: 0.21 instead of 0.43 ms per product at 7320 atoms.", "GPU", {})
// Claude Generated (Dec 2026): ROCm counterpart of cuda_eeq_fp32 (docs/ROCM_EEQ_NOMATRIX_2026-12.md).
PARAM(rocm_eeq_no_matrix, Bool, false, "ROCm, projected-PCG EEQ: keep no N x N matrix (8 N^2 bytes, 4.3 GiB at 24000 atoms). Every product forms the matrix entries on the fly: the CG product in FP32 (rocm_eeq_matfree kernels), the residual that decides convergence in FP64; the local-inverse blocks from the entries as well. Changes the charges in the last digits. Dense solves (Cholesky/LU below eeq_ppcg_min_atoms, sytrf) still allocate the matrix (with a warning); the multi-GPU EEQ split is not used.", "GPU", {})
PARAM(rocm_multi_gpu_split, Bool, false, "ROCm: allow -gpu_split_devices to split the projected-PCG EEQ, the Coulomb tiles and the D4 dispersion of one molecule over several GPUs. Unverified: never run with more than one device. false = one device; an explicit device list is then refused with a counted fallback.", "GPU", {})
PARAM(eeq_rocm_cpu_fragment_threshold, Int, 16, "ROCm: from this fragment count on, a stalled device EEQ falls back to the CPU; giving the key explicitly forces the exact CPU EEQ there. 0 = always the device.", "GPU", {})
PARAM(dispersion, Bool, true, "Include the D4 dispersion term (GFN-FF uses D4, Spicher & Grimme 2020). false switches it off.", "Terms", {})
PARAM(hbond, Bool, true, "Include the hydrogen-bond term. false switches it off.", "Terms", {})
PARAM(xbond, Bool, true, "Include the halogen-bond term. false switches off only the halogen bonds, the H-bond term (hbond) stays. CPU only (-gpu falls back to the CPU). Deviates from the reference parametrisation when false (docs/REV_GFNFF_TODO.md entry 44).", "Terms", {})
PARAM(repulsion, Bool, true, "Include the bonded and non-bonded repulsion term. false switches it off.", "Terms", {})
PARAM(coulomb, Bool, true, "Include the Coulomb term. false switches it off.", "Terms", {})
PARAM(use_simplified_pbo, Bool, false, "Use the simplified pi bond order instead of the full Hueckel treatment.", "Topology", {})
PARAM(cache_topology, Bool, true, "Store the Phase-1 topology in <input>.topo.json and reuse it. false recomputes it every run.", "Topology", {})
PARAM(print_timing, Bool, true, "Print the initialisation timing at verbosity >= 1.", "Output", {})
END_PARAMETER_DEFINITION

/**
 * @brief State of the external atomic charges (charge_source file | method).
 *
 * Claude Generated (Nov 2026, docs/EXTERNAL_CHARGES.md). GFN-FF uses two charge sets: the Phase-1
 * topology charges q_a (bond-graph EEQ; bond/angle parameters, HB/XB strengths, BATM, D4 zeta, the
 * EEQ hardness/alpha corrections) and the Phase-2 charges q (geometric EEQ; Coulomb and ALPB only).
 * The external charges replace one or both. They are constants: E(x; q fixed) is evaluated and its
 * analytic gradient is the fixed-charge gradient (the Hellmann-Feynman form of the EEQ gradient
 * without the stationarity argument). Only allocated when charge_source != eeq, so the default path
 * does not touch it.
 */
struct GFNFFExternalCharges {
    std::string source = "eeq";   ///< eeq | file | method
    std::string scope = "all";    ///< all | phase2 | phase1
    std::string file;             ///< charge_source file: path as given
    std::string method;           ///< charge_source method: method name
    std::string charge_kind;      ///< what the charges are (Mulliken, file contents, ...), for the log
    bool rescale = false;         ///< charges_rescale
    int frame = -1;               ///< charges_frame (list index of a per-structure file)
    bool phase1 = false;          ///< replace the Phase-1 topology charges
    bool phase2 = false;          ///< replace the Phase-2 charges
    Vector q1;                    ///< Phase-1 replacement
    Vector q2;                    ///< Phase-2 replacement (method: updated at every geometry)
    Vector ref_q1;                ///< EEQ Phase-1 charges of the set-up (rms report only)
    Vector ref_q2;                ///< EEQ Phase-2 charges of the set-up (rms report only)
    // charges_fragment_project (Claude Generated, Nov 2026). Lives in this heap struct, so sizeof(GFNFF) is unchanged.
    bool project = false;         ///< charges_fragment_project eeq: shift per EEQ constraint group to its qfrag
    bool inherited = false;       ///< frag_charge_model ensemble variant: charges handed over by the master
    int proj_nfrag = 0;           ///< constraint groups seen by the last set-up projection (log)
    std::vector<double> proj_q1_before, proj_q1_after;  ///< Phase-1 group sums of the last q-loop pass (log)
    std::vector<double> proj_q2_before, proj_q2_after;  ///< Phase-2 group sums at the set-up (log)
};

class GFNFF {
public:
    // ---- External atomic charges (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md) ----
    /// true when charge_source is file or method.
    bool externalChargesActive() const { return static_cast<bool>(m_ext_charges); }
    /// charge_source method: set the charges computed by the side method at the current geometry
    /// (before InitialiseMolecule() for the set-up, before Calculation() for every later geometry).
    /// @param charges one charge per atom in e; @param kind what they are (for the log)
    /// @param initial true before InitialiseMolecule() (also sets the Phase-1 charges; checked there)
    /// @throws std::runtime_error on a wrong length, non-finite values or a wrong sum (initial = false)
    void setMethodCharges(const Vector& charges, const std::string& kind, bool initial);
    /// External charge state (nullptr with charge_source eeq).
    const GFNFFExternalCharges* externalCharges() const { return m_ext_charges.get(); }
    /// Claude Generated (Dec 16, 2026, lgfnff LG0a): every GFN-FF distance cutoff, read once from the
    /// parameters (constructors, setParameters); the only source for the CPU lists, the EEQ solver and the GPU wrappers.
    const GFNFFCutoffs& cutoffs() const { return m_cutoffs; }

    /// Test hook: #EEQ PCG solves that used the multi-step warm-start extrapolation
    /// (eeq_extrapolation). 0 with the default 'none'. Claude Generated.
    long eeqPcgExtrapolationCount() const {
        return m_eeq_solver ? m_eeq_solver->pcgExtrapolationCount() : -1;
    }

    /// Test hook: drop the EEQ Cholesky/matrix caches, exactly as getCachedTopology()
    /// does before a full topology rebuild. Lets the re-entrancy regression test
    /// reproduce the MD/opt rebuild path in-process. Claude Generated (Jul 2026).
    void invalidateEEQCachesForTest() {
        if (m_eeq_solver) {
            m_eeq_solver->invalidateCholeskyCache();
            m_eeq_solver->invalidateMatrixCache();
        }
    }

    /**
     * @brief Static topology data — computed once at initialization, never changes
     *
     * Claude Generated (March 2026): Separated from TopologyInfo for clean
     * distinction between one-time topology and per-step dynamic data.
     *
     * Contains: connectivity, hybridization, ring membership, Phase-1 EEQ charges,
     * correction parameters, BATM topology, cached EEQ element parameters.
     */
    struct GFNFFTopology {
        // Atom classification
        Vector neighbor_counts;                                  // Simple neighbor counts (integer CN)
        std::vector<int> hybridization;                          // 0=none/octahedral, 1=sp, 2=sp2, 3=sp3, 5=hypervalent (determineHybridizationFortran)
        std::vector<int> hybridization_bond;                     // Q15 (Dec 21, 2026): rev_anion_hyb_bond_keep only: per atom the hybridisation of a fired anionic site before the rule (read by the bond parameters), -1 elsewhere; empty when off - Claude Generated
        std::vector<int> pi_fragments;                           // Pi fragment assignment per atom
        std::vector<int> pi_atoms_final;                         // Fortran post-Hueckel piadr (gfnff_ini.f90:1016, "piadr = itmp"): 1 iff the atom ends a bond inside a SOLVED pi-system. Stricter than pi_fragments and the array every consumer after the Hueckel section tests - Claude Generated Sep 2026
        std::vector<int> itag;                                   // -1 iff atom is eta-coordinated to a metal (Fortran itag; gfnff_ini2.f90:170-198) - Claude Generated Jul 2026
        std::vector<int> pi_system_charge;                       // ipis: charge per pi-system (subtract from nelpi) - Claude Generated Jul 2026
        std::vector<int> ring_sizes;                             // Smallest ring containing each atom
        std::vector<bool> is_metal;                              // Metal atom flags
        std::vector<bool> is_aromatic;                           // Aromatic atom flags
        std::vector<bool> is_amide_h;                            // Amide hydrogen flags (Coulomb chi correction)

        // Connectivity
        std::vector<std::vector<int>> neighbor_lists;            // Full neighbor connectivity
        std::vector<std::vector<int>> adjacency_list;            // Per-atom bonded neighbor list
        SparseTopoTable topo_distances;                          // BFS shortest-path bond counts, stored up to 5 bonds (0 = self, 999 = further/unconnected) - sparse since Sep 2026

        // Fortran multi-list neighbour construction (gfnff_ini2.f90:128-130, 197-202).
        // Fortran keeps four lists and assigns hybridization from the metal-reduced,
        // eta-aware mixture rather than from the full connectivity. Claude Generated (Jul 2026).
        std::vector<std::vector<int>> nb_full;                   // nbf: getnb(icase=1), no filtering
        std::vector<std::vector<int>> nb_hc;                     // topo%nb DURING the hyb loop: getnb(icase=2), drops all bonds of highly-coordinated atoms
        std::vector<std::vector<int>> nb_nometal;                // nbm: getnb(icase=3), metals + unusually coordinated heavy atoms removed
        std::vector<double> metallic_character;                  // mchar (gfnff_ini.f90:249), gates the nbm metal filter

        // Functional groups
        std::vector<FunctionalGroupType> functional_groups;      // Per-atom classification

        // Phase-1 EEQ charges and corrections (computed once, fixed)
        Vector topology_charges;                                 // Phase 1 EEQ charges (qa)
        Vector eeq_charges;                                      // Phase 1 EEQ charges (alias)
        Vector dxi;                                              // Electronegativity corrections
        Vector dgam;                                             // Hardness corrections
        Vector dalpha;                                           // Polarizability corrections
        Vector alpeeq;                                           // Charge-corrected alpha² values

        // Bond classification
        std::vector<int> bond_types;                             // Per-bond type (1-7)
        PiBondOrderTable pi_bond_orders;                         // addressed by lin(i,j); sparse since Dec 2026 (huckel_solver.h)

        // Cached EEQ element parameters (performance optimization)
        std::vector<double> eeq_chi;                             // Electronegativity per atom
        std::vector<double> eeq_gam;                             // Chemical hardness per atom
        std::vector<double> eeq_alp;                             // Damping parameter (squared) per atom
        std::vector<double> eeq_cnf;                             // CN correction factor per atom

        // BATM topology
        SparseTopoTable bpair;                                   // Reference topo%bpair (nbondmat): 1/2/3 stored, 5 = further, 0 = self - sparse since Sep 2026
        std::vector<std::tuple<int,int,int>> b3list;             // Batm triples (i,j,k)
        int nbatm = 0;

        // Ring enumeration
        std::vector<std::vector<int>> rings;                     // rings[ring_id] = {atom0, ...}
        std::vector<std::vector<int>> atom_to_rings;             // atom_to_rings[atom] = {ring_id0, ...}

        // Molecular fragments
        int nfrag = 1;
        std::vector<int> fraglist;                               // Fragment ID per atom (1-indexed)
        std::vector<double> qfrag;                               // Target charge per fragment
    };

    /**
     * @brief Per-geometry-step dynamic data — recalculated when geometry changes
     *
     * Claude Generated (March 2026): Separated from TopologyInfo for clean
     * distinction between one-time topology and per-step dynamic data.
     *
     * Contains: coordination numbers, distance matrices.
     * Phase-2 EEQ charges are NOT stored here — they are managed by GFNFF::Calculation().
     */
    struct GFNFFDynamicState {
        Vector coordination_numbers;                             // D3 CN (geometry-dependent)
        Eigen::MatrixXd distance_matrix;                         // unused since Nov 2026 (A4c): the topology forms its distances on the fly; kept empty
    };

    /**
     * @brief Combined topology + dynamic state (backward-compatible wrapper)
     *
     * Inherits from both GFNFFTopology and GFNFFDynamicState so that all existing
     * code accessing `topo_info.hybridization`, `topo_info.coordination_numbers`, etc.
     * continues to work unchanged. New code can use the base types directly when
     * only static or dynamic data is needed.
     *
     * Claude Generated (March 2026): Architecture cleanup — inheritance-based split
     */
    struct TopologyInfo : public GFNFFTopology, public GFNFFDynamicState {
        /// rev-gfnff P3 (Claude Generated, Sep 23, 2026): perceived excess electrons per bond,
        /// keyed on (min, max) atom index; only pairs with a nonzero x are stored. Empty unless
        /// rev_excess_electron is on. See GFNFF::revExcessElectrons().
        std::map<std::pair<int, int>, double> rev_excess;
        /// rev-gfnff P3 pi* prototype (Claude Generated, Sep 25, 2026): perceived pi* excess
        /// electrons y of a diatomic radical anion, same key; empty unless rev_pi_excess_electron.
        /// See GFNFF::revPiExcessElectrons() and _log/PI_STAR_STATUS.md.
        std::map<std::pair<int, int>, double> rev_pi_excess;
        /// rev-gfnff P2: the q0 the Phase-1 split-charge solve used (empty unless
        /// rev_sqe_phase1). The static Phase-2 q0 reuses it, so both phases localise a charge
        /// on the SAME atom (their mu probes use different matrices and could disagree).
        Vector rev_sqe_q0;
        /// rev-gfnff P2: the hybridisation Phase 1C computed dgam with (the GEODEP sp2 -> sp3
        /// promotion after the Hueckel section changes topo.hybridization later, so re-deriving
        /// dgam from the final array would change dgam even where qa did not change).
        /// Since Dec 2026 (M4) set on every topology build (on a cache hit at the set-up Phase 2, except with rev_sqe_phase1) and
        /// also the hybridisation input of the per-call Phase-2 EEQ in prepareCNAndEEQ().
        std::vector<int> rev_hyb_eeq;
    };

    /**
     * @brief GFN-FF Results structure (matches Fortran gfnff_results)
     *
     * Claude Generated (Mar 2026): Unified energy and gradient decomposition
     * Reference: external/gfnff/src/gfnff_engrad.F90:35-63 (gfnff_results type)
     *
     * Provides complete decomposition of energy and gradient components for:
     * - Debugging and validation
     * - Energy component export for external analysis
     * - Restart file compatibility
     * - Solvation energy decomposition (when ALPB active)
     */
    struct GFNFFResults {
        // Total energy and gradient norm
        double e_total = 0.0;      ///< Total energy in Hartree
        double gnorm = 0.0;         ///< Gradient norm in Hartree/Bohr

        // Bonded energy components (Hartree)
        double e_bond = 0.0;        ///< Bond stretching
        double e_angle = 0.0;      ///< Angle bending
        double e_torsion = 0.0;    ///< Dihedral torsion (primary + extra)
        double e_inversion = 0.0; ///< Out-of-plane bending
        double e_storsion = 0.0;  ///< Triple bond torsions (sTors_eg)

        // Non-bonded energy components (Hartree)
        double e_repulsion = 0.0;     ///< Non-bonded repulsion (exponential)
        double e_bonded_repulsion = 0.0; ///< Bonded repulsion (1,2/1,3 scaling)
        double e_coulomb = 0.0;       ///< Electrostatic (EEQ charges)
        double e_dispersion = 0.0;    ///< D3/D4 dispersion
        double e_hb = 0.0;            ///< Hydrogen bonds
        double e_xb = 0.0;            ///< Halogen bonds

        // Three-body dispersion (Hartree)
        double e_atm = 0.0;      ///< D3/D4 ATM three-body dispersion
        double e_batm = 0.0;     ///< Bonded ATM (1,4-pairs)

        // External contributions (future)
        double e_ext = 0.0;      ///< External field (reserved)

        // Solvation energy components (when ALPB active, in Hartree)
        double g_born = 0.0;     ///< Born electrostatic solvation
        double g_sasa = 0.0;     ///< Non-polar surface area
        double g_hb_solv = 0.0;  ///< HB solvation correction
        double g_shift = 0.0;    ///< Free energy shift
        double g_solv = 0.0;     ///< Total solvation energy

        // Dipole moment (Debye)
        Eigen::Vector3d dipole = Eigen::Vector3d::Zero();

        // Gradient components (Hartree/Bohr, 3×N matrices)
        // Only populated when gradient calculation was requested
        Eigen::MatrixXd g_bond;       ///< Bond gradient (3×N)
        Eigen::MatrixXd g_angle;      ///< Angle gradient (3×N)
        Eigen::MatrixXd g_torsion;    ///< Torsion gradient (3×N)
        Eigen::MatrixXd g_repulsion;  ///< Repulsion gradient (3×N)
        Eigen::MatrixXd g_coulomb;    ///< Coulomb gradient (3×N)
        Eigen::MatrixXd g_dispersion; ///< Dispersion gradient (3×N)
        Eigen::MatrixXd g_hb;         ///< Hydrogen bond gradient (3×N)
        Eigen::MatrixXd g_xb;         ///< Halogen bond gradient (3×N)
        Eigen::MatrixXd g_atm;        ///< ATM gradient (3×N)
        Eigen::MatrixXd g_batm;       ///< BATM gradient (3×N)
        Eigen::MatrixXd g_total;      ///< Total gradient (3×N)

        // Atomic charges (EEQ)
        Eigen::VectorXd charges;  ///< Phase-2 EEQ charges

    };

    /**
     * @brief Default constructor
     */
    GFNFF();

    /**
     * @brief Constructor with custom parameters
     * @param parameters JSON configuration for GFN-FF
     */
    explicit GFNFF(const json& parameters);

    /**
     * @brief Destructor
     */
    virtual ~GFNFF();

    /**
     * @brief Initialize molecule for GFN-FF calculation from Mol object
     * @param molecule Molecule to initialize
     * @return true if initialization successful
     */
    bool InitialiseMolecule(const Mol& molecule);

    /**
     * @brief Initialize molecule for GFN-FF calculation (parameterless)
     * @return true if initialization successful
     */
    bool InitialiseMolecule();

    /**
     * @brief Update molecular geometry
     * @param geometry New geometry matrix
     * @return true if update successful
     */
    bool UpdateMolecule(const Matrix& geometry);

    /**
     * @brief Update molecular geometry (parameterless)
     * @return true if update successful
     */
    bool UpdateMolecule();

    /**
     * @brief Perform GFN-FF calculation
     * @param gradient Calculate gradients if true
     * @return Total energy in Hartree
     */
    double Calculation(bool gradient = false);

    /**
     * @brief Fix the EEQ fragment grouping and the integer group charges of this instance
     *
     * Used by the frag_charge_model ensemble: each charge variant is a GFNFF instance whose
     * Phase-1/Phase-2 EEQ constraints are given here instead of being perceived + placed by the
     * reference rule. fraglist is 1-based per atom (group id), qfrag[g-1] the group charge.
     * Must be called before InitialiseMolecule(). Claude Generated (Sep 2026).
     */
    void setFragmentOverride(const std::vector<int>& fraglist, int nfrag, const std::vector<double>& qfrag);
    /// Claude Generated (Dec 5, 2026, frag_charge_window_bonds): pairs (i < j) that this instance's geometric bond
    /// perception always bonds (on; a cation pair stays unbonded) or never bonds (off), in both q-loop passes.
    /// Must be called before InitialiseMolecule().
    void setBondMembershipOverride(const std::set<std::pair<int, int>>& on, const std::set<std::pair<int, int>>& off)
    {
        m_bond_force_on = on;
        m_bond_force_off = off;
    }

    /// Claude Generated (Oct 2026): -gfnff.charge_groups was given (EEQ constraint groups inside one fragment)
    bool hasUserChargeGroups() const { return !m_user_groups.empty(); }
    /// Claude Generated (Nov 2026): a fragment-charge override is in force (charge groups file|auto|ionpairs|metal_ions, or a
    /// variant); the frag_charge_model ensemble then does not act on this instance (Calculation() runs the override alone).
    bool fragChargeOverrideActive() const { return m_frag_override.active; }

    /// Claude Generated (Nov 2026, TODO #35 GPU addendum): rev_cation_nonbonded is active (switch on, metal_ions rule
    /// fired). The GPU wrapper then uploads cnAtomTypes() for its CN kernels and adds the host cation terms.
    bool cationNonbondedEnabled() const { return cationNonbondedActive(); }
    /// atom numbers the coordination-number routines see (cations masked to Z 0 while the switch is active)
    const std::vector<int>& cnAtomTypes() const { return cnAtoms(); }

    /// Claude Generated (Oct 2026): -gfnff.cn_zero_guard true was given (TERM 1b set to 0 at CN = 0 also with the reference charge model)
    bool cnZeroGuardRequested() const { return m_parameters.value("cn_zero_guard", false); }

    /// Claude Generated (Oct 31, 2026): the guard that the CPU workspace and the CUDA k_coulomb_postprocess actually apply.
    /// A fragment-charge override (-gfnff.charge_groups file|auto|ionpairs, the frag_charge_model ensemble variants) can put
    /// a full charge on an atom at CN = 0 (a counter-ion whose nearest H is beyond ~3.1 A): with q = -1 the reference
    /// formula q*cnf/(2*sqrt(0) + 1e-16) = -1.4e14 times the tiny but nonzero dCN row gave 0.93 / -1.02 Eh/A on the Cl-
    /// of pdmaema-ab2-h2-water24-cl2.grad-defect (central FD -0.009 / 0.021). The reference charge model keeps the
    /// reference formula unless cn_zero_guard is true: without an override an isolated atom of a neutral system has
    /// q = 0 and the term is 0 either way (bit-identical), so only the override paths change.
    bool cnZeroGuardEffective() const { return cnZeroGuardRequested() || m_frag_override.active; }

    /// frag_charge_model ensemble: number of charge variants evaluated in the last call (0 = inactive)
    int fragEnsembleVariantCount() const { return m_frag_last_nvariants; }

    /**
     * @brief The charge placements the frag_charge_model ensemble would evaluate at the current geometry
     *
     * Claude Generated (Nov 2026, GPU frag-charge placement, docs/FRAG_CHARGE_MODEL.md "GPU"). The same planning
     * pass as fragEnsembleBlend() (base fragments from the kept bond graph, window contacts, corners, parity and
     * free-charge ranked placements, class weights), stopped before any variant is built or evaluated. The GPU
     * wrapper uses it on its reference-rule instance: with exactly one variant of weight 1 (one corner, no window
     * contact, one placement class above the 1e-14 cut) the ensemble energy IS that variant's energy, so the device
     * can run it directly with setFragmentOverride(); any other plan needs the blend and stays on the CPU.
     */
    struct FragPlacementSummary {
        int fragments = 0;                 ///< base fragments F at this geometry
        int window_contacts = 0;           ///< k, contacts inside the window (2^k corners)
        int corners = 0;                   ///< corners with W > 0 that would be evaluated
        int variants = 0;                  ///< charge variants that would be evaluated (weight >= 1e-14)
        bool master_corner = false;        ///< a corner reuses the master's own evaluation (one-fragment master)
        std::vector<int> group_of_atom;    ///< the single variant: 1-based group per atom (variants == 1 only)
        std::vector<double> qgroup;        ///< the single variant: integer charge per group (variants == 1 only)
        std::string key;                   ///< the single variant's cache key
    };
    bool fragEnsemblePlacement(FragPlacementSummary& out);

    /// Parameters a charge variant is built from (the master's resolved keys, reference rule, no topology cache);
    /// shared by fragVariant() and the GPU wrapper's override instance. Claude Generated (Nov 2026).
    json fragVariantParameters() const;

    /**
     * @brief Get analytical gradients
     * @return Gradient matrix (N_atoms x 3) in Hartree/Bohr
     */
    Geometry Gradient() const { return m_gradient; }

    /**
     * @brief Check if gradients are available
     * @return true (GFN-FF always provides gradients)
     */
    bool hasGradient() const { return true; }

    /**
     * @brief Calculate numerical gradient via finite differences
     * @param dx Displacement step size (default 1e-5 Bohr)
     * @return Gradient matrix (N_atoms x 3) in Hartree/Bohr
     *
     * Claude Generated (Feb 21, 2026): Diagnosis infrastructure for gradient validation.
     * Perturbs each atom coordinate and recalculates energy including EEQ charge update.
     * This captures the full geometric dependence (including dq/dx terms) for comparison
     * with analytical gradient.
     *
     * Reference: Plan unified-baking-gizmo.md Step 1a
     */
    Matrix NumGrad(double dx = 1e-5);

    /**
     * @brief Numerical gradient with FIXED charges and CN (no EEQ/CN recalculation)
     * @param dx Displacement step size (default 1e-5 Bohr)
     * @return Gradient matrix (N_atoms x 3) in Hartree/Bohr
     *
     * Claude Generated (Feb 23, 2026): Isolates gradient formula bugs from missing dq/dx.
     * Only updates geometry in ForceField, does NOT recalculate CN or EEQ charges.
     * Comparison with analytical gradient tests ONLY the direct gradient formulas
     * and CN chain-rule terms. Any deviation indicates a real gradient bug.
     */
    Matrix NumGradFixedCharges(double dx = 1e-5);

    /**
     * @brief Get atomic partial charges (Phase 2 energy charges - nlist%q)
     * @return Vector of atomic charges (final energy charges)
     *
     * Returns Phase 2 EEQ charges used for energy calculation.
     * These are the charges used in gradient calculations and for Coulomb energy.
     */
    Vector Charges() const;

    /**
     * @brief Get topology charges (Phase 1 - topo%qa)
     * @return Vector of topology charges
     *
     * Returns Phase 1 EEQ topology charges used for parameter generation.
     * These charges use integer neighbor count and are used to compute
     * corrections for bonds, angles, and other topological terms.
     *
     * Claude Generated (January 4, 2026)
     */
    Vector getTopologyCharges() const;

    /**
     * @brief Get energy charges (Phase 2 - nlist%q)
     * @return Vector of energy charges
     *
     * Alias for Charges() - returns Phase 2 EEQ charges.
     * Provided for clarity when comparing both charge types.
     *
     * Claude Generated (January 4, 2026)
     */
    Vector getEnergyCharges() const { return Charges(); }

    /**
     * @brief Get bond orders (Wiberg bond orders)
     * @return Zero vector of length N(N-1)/2 (GFN-FF computes no Wiberg orders)
     *
     * Claude Generated (Dec 2026): built on demand. The former member m_bond_orders held the same
     * zero vector permanently (2.5 GB at 25k atoms) and was never written after its allocation;
     * the return value (length fixed at InitialiseMolecule, empty before) is unchanged.
     */
    Vector BondOrders() const;

    /**
     * @brief Get complete GFN-FF results structure
     * @return GFNFFResults with all energy and gradient components
     *
     * Claude Generated (Mar 2026): Unified energy decomposition
     * Reference: Fortran gfnff_engrad.F90:35-63 (gfnff_results type)
     *
     * Provides all energy components matching Fortran output:
     * - Bonded: bond, angle, torsion, inversion, storsion
     * - Non-bonded: repulsion, coulomb, dispersion, hb, xb
     * - Three-body: atm, batm
     * - Solvation: g_born, g_sasa, g_hb, g_shift (if ALPB active)
     *
     * Gradient components are populated if gradient=true in Calculation().
     */
    GFNFFResults getResults() const;

    /**
     * @brief Set calculation parameters
     * @param parameters JSON configuration
     */
    void setParameters(const json& parameters);

    /**
     * @brief Set thread count used for CN/EEQ/D4 phases and parameter generation
     *
     * Claude Generated (WP1, May 2026): replaces ad-hoc `m_parameters.value("threads", 1)`
     * reads scattered through Calculation()/prepareCNAndEEQ()/parameter generation. The
     * QM-wrapper (GFNFFComputationalMethod::setThreadCount) forwards into here so that
     * post-construction thread count changes from EnergyCalculator are honored.
     */
    void setThreadCount(int threads) { m_threads = (threads > 0 ? threads : 1); m_parameters["threads"] = m_threads; }

    /**
     * @brief Get currently configured thread count
     */
    int threadCount() const { return m_threads; }

    /// frag_charge_model resolved to ensemble (false: reference rule, or react topology mode). Claude Generated (Oct 2026).
    bool fragEnsembleRequested() const { return m_frag_ensemble; }
    /// True when an implicit solvent (ALPB) is active; the GPU wrappers do not apply it. Claude Generated (Oct 2026).
    bool solvationActive() const { return m_solvation != nullptr; }
    /// Claude Generated (Dec 4, 2026): eeq_phase2_reg resolved (revgfnff, eeq charge model, no cell). The GPU wrappers
    /// do not apply it and take a counted CPU fallback (docs/REV_GFNFF_EEQ_PHASE2_REG.md).
    bool eeqPhase2RegActive() const { return m_eeq_p2reg.enabled && !m_cell_bohr.active; }
    /// Claude Generated (Dec 5, 2026): rev_vb_diabat A or B is set (valence-bond diabat; GPU = counted CPU fallback)
    /// Dec 6, 2026: also rev_vb_evb (the EVB master evaluates two diabat instances on the host)
    bool vbDiabatActive() const { return m_vb_diabat != 0 || m_vb_evb; }
    // INACTIVE (2026-12-20): see the PARAM react_undo_energy_consistent (Q47); remove together with the switch.
    /// Claude Generated (Dec 9, 2026, RWP8 Q9): react_undo_energy_consistent requested (read from the JSON, no member)
    bool reactUndoEnergyConsistent() const
    {
        return m_topology_mode == "react" && m_parameters.value("react_undo_energy_consistent", false);
    }
    /// Claude Generated (Dec 16, 2026, RWP8 Q10): react_corner_consistent requested (read from the JSON, no member;
    /// docs/REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md)
    bool reactCornerConsistent() const
    {
        return m_topology_mode == "react" && m_parameters.value("react_corner_consistent", false);
    }
    /// Claude Generated (Dec 17, 2026, RWP8 Q11): react_hbond_window_scale (read from the JSON, no member; fallback literal =
    /// PARAM default 1.0; docs/REV_GFNFF_Q11_ANION_H_WINDOW_2026-12-17.md). Factor on the scan threshold of H-halogen pairs.
    double reactHBondWindowScale() const
    {
        return m_parameters.value("react_hbond_window_scale", 1.0);
    }
    /// Claude Generated (Dec 19, 2026, RWP-Q Q34): rev_share_onium_counterion active, any mode but off (RevSettings::share_onium_counterion_mode;
    /// CPU only, the GPU wrapper takes a counted CPU fallback)
    bool revShareOniumCounterion() const { return m_rev_settings.enabled && m_rev_settings.share_onium_counterion_mode != 0; }
    /// Claude Generated (Dec 18, 2026, RWP8 Q12): react_contact_window_pair requested (read from the JSON, no member; fallback
    /// literal = PARAM default false; docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md)
    bool reactContactWindowPair() const
    {
        return m_topology_mode == "react" && m_parameters.value("react_contact_window_pair", false);
    }
    /// Claude Generated (Dec 18, 2026, RWP8 Q12): factor of react_contact_window_pair on the react scan threshold of the
    /// element pair (za, zb); 1.0 for every pair not in the table. Values from test_cases/revgfnff_q12/q12_ref_pairs.py
    /// (reference geometries only): f = max(1.05 r_cov / (1.189 thr), 0.95 d_HB / (1.611 thr)) for H with F, Cl, Br, I;
    /// f = 1.05 r(HOCl) / (1.189 thr_ClO) for Cl-O, the same r/thr for Br-O and I-O.
    static double reactContactPairFactor(int za, int zb)
    {
        const int lo = std::min(za, zb), hi = std::max(za, zb);
        if (lo == 1) {
            switch (hi) {
            case 9: return 0.825;  // H-F:  s = 1 at 1.05 r(HF) 0.92 A (the H-bond bound 0.823 from AHB21/2, 1.375 A, is lower)
            case 17: return 0.833; // H-Cl: s = 1 at 1.05 r(HCl) 1.27 A (H-bond bound 0.830 from AHB21/6, 1.894 A)
            case 35: return 0.900; // H-Br: entry 0.95 x 2.320 A (r2SCAN-3c A1_cplx_OH_Br_F); covalent bound 0.819
            case 53: return 0.915; // H-I:  entry 0.95 x 2.606 A (r2SCAN-3c A1_cplx_I_OH_F); covalent bound 0.847
            default: return 1.0;
            }
        }
        if (lo == 8 && (hi == 17 || hi == 35 || hi == 53))
            return 0.895; // X-O: s = 1 at 1.05 r(HOCl) 1.694 A (W4-11/hocl); Br-O, I-O at the same r/thr (no reference in the data)
        return 1.0;
    }
    /// Claude Generated (Dec 19, 2026, RWP8 Q12b): react_contact_window_pair_skip (read from the JSON, no member; fallback
    /// literal = PARAM default ""). Parsed into element pairs (lo Z, hi Z) of the reactContactPairFactor table that keep
    /// factor 1.0. Throws std::runtime_error on an unknown symbol or a pair outside the table.
    std::vector<std::pair<int, int>> reactContactWindowPairSkip() const
    {
        return parseReactContactPairSkip(m_parameters.value("react_contact_window_pair_skip", std::string("")));
    }
    static std::vector<std::pair<int, int>> parseReactContactPairSkip(const std::string& spec)
    {
        std::vector<std::pair<int, int>> out;
        auto z_of = [](std::string s) -> int {
            s.erase(std::remove_if(s.begin(), s.end(), [](unsigned char c) { return std::isspace(c); }), s.end());
            for (auto& c : s)
                c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (s == "h") return 1;
            if (s == "o") return 8;
            if (s == "f") return 9;
            if (s == "cl") return 17;
            if (s == "br") return 35;
            if (s == "i") return 53;
            return -1;
        };
        std::string item;
        std::stringstream ss(spec);
        while (std::getline(ss, item, ',')) {
            if (item.find_first_not_of(" \t") == std::string::npos)
                continue;
            const auto dash = item.find('-');
            const int za = dash == std::string::npos ? -1 : z_of(item.substr(0, dash));
            const int zb = dash == std::string::npos ? -1 : z_of(item.substr(dash + 1));
            if (za < 0 || zb < 0 || reactContactPairFactor(za, zb) == 1.0)
                throw std::runtime_error("GFN-FF: react_contact_window_pair_skip: unknown pair '" + item
                    + "' (allowed: F-H, Cl-H, Br-H, I-H, Cl-O, Br-O, I-O)");
            out.emplace_back(std::min(za, zb), std::max(za, zb));
        }
        return out;
    }

    /**
     * @brief Charge placements of the frag_charge_model ensemble for one corner (bounded selection)
     *
     * A placement distributes nq = |charge| units (sign `unit`, +1 or -1) over G groups. Rank per
     * placement = sum over groups of [odd electron count] + (G+1)*[no electron left], with
     * nelec[g] the electrons of the NEUTRAL group; score S = sum_g (unit*c_g) * qfree_g[g] / nq
     * (summed in group order, as the full enumeration did). Returns the minimum-rank placements:
     * all of them in the old enumeration order (lexicographically descending) if there are at
     * most max_placements, else the max_placements best by S (ties: enumeration order).
     * Dynamic programming over (group, units used) with pruning by safe dominance:
     * O(G * nq^2 * max_placements) time, O(G * nq) memory; bit-identical to
     * fragEnumeratePlacements() (equivalence test: test_frag_charge_selection).
     * exact_tiebreak is set false only if a pathological cluster of near-equal scores (within
     * rounding) had to be truncated, where the tie order may then differ from the enumeration.
     * Claude Generated (Oct 2026).
     */
    static std::vector<std::vector<int>> fragSelectPlacements(int nq, double unit, const std::vector<long>& nelec,
        const std::vector<double>& qfree_g, int max_placements, bool* exact_tiebreak = nullptr);

    /**
     * @brief Reference for fragSelectPlacements(): the pre-Oct-2026 full enumeration
     *
     * Enumerates all C(nq+G-1, nq) compositions (memory grows like G^nq), keeps the minimum
     * rank, stable-sorts by S if more than max_placements remain and truncates. Validation and
     * tests only (-gfnff.frag_charge_enumerate). Claude Generated (Oct 2026), code moved from
     * fragEnsembleBlend().
     */
    static std::vector<std::vector<int>> fragEnumeratePlacements(int nq, double unit, const std::vector<long>& nelec,
        const std::vector<double>& qfree_g, int max_placements);

    /**
     * @brief Retrieve cached topology information, computing it once if needed
     * @return Reference to topology information
     *
     * Provided for validation and testing purposes.
     */
    const TopologyInfo& getTopologyInfo() const { return getCachedTopology(); }

    /// WP-A (Jun 2026): set by the GPU method when gpu_disp_pairs_on_device is on, so
    /// the host D4 generator computes only CN + Gaussian weights and skips its O(N^2)
    /// pair loop (the GPU builds the pair list on device). Must be set before
    /// InitialiseMolecule. No effect on the CPU path.
    void setSkipHostDispPairs(bool v) { m_skip_host_disp_pairs = v; }

    /// Claude Generated (Sep 2026): set by the GPU method so the host does not build the
    /// N^2/2 Coulomb pair list (the device enumerates the pairs). Only honoured without an
    /// EEQ distance cutoff. Must be set before InitialiseMolecule. No effect on the CPU path.
    void setImplicitCoulombPairs(bool v) { m_implicit_coulomb_pairs = v; }

    /// Claude Generated (Oct 2026): set by a GPU method that never runs this object's CPU
    /// workspace (ROCm wrapper): updateHBXBIfNeeded() then re-detects the HB/XB lists for
    /// getLastHBonds()/getLastXBonds() but does not copy them into m_workspace nor rebuild its
    /// bond-HB data (12 + 16 ms per re-detection at 582k H bonds). No effect on the CPU path.
    void setSkipHostHBWorkspaceUpdate(bool v) { m_skip_host_hb_workspace = v; }
    /// Claude Generated (Nov 2026, revgfnff GPU hybrid): the rev family is active (rev_enabled / -method revgfnff)
    bool revEnabled() const { return m_rev_settings.enabled; }
    /// rev_charge_model sqe (split charges on the bond graph; not on the GPU path)
    bool revSqeActive() const { return m_rev_sqe; }
    /// PARAM rev_gpu_hybrid: the revgfnff GPU hybrid may run (docs/REV_GFNFF_GPU.md)
    bool revGpuHybridRequested() const { return m_parameters.value("rev_gpu_hybrid", true); }
    /// PARAM rev_gpu_repulsion (Nov 2026, M3): the hybrid evaluates the repulsion blend on the device
    bool revGpuRepulsionRequested() const { return m_parameters.value("rev_gpu_repulsion", true); }
    /// PARAM rev_gpu_over (Nov 17, 2026, M2): the hybrid evaluates E_over on the device
    bool revGpuOverRequested() const { return m_parameters.value("rev_gpu_over", true); }
    /// PARAM rev_gpu_hb (Nov 17, 2026, M4): the hybrid evaluates hb_coop_term / hb_qassist on the device
    bool revGpuHBRequested() const { return m_parameters.value("rev_gpu_hb", true); }
    /// PARAM rev_gpu_react (Dec 4, 2026, opt-in): revgfnff topology_mode react on the CUDA hybrid (docs/REV_GFNFF_REACT_GPU.md)
    bool revGpuReactRequested() const { return m_parameters.value("rev_gpu_react", false); }
    /// Claude Generated (Dec 4, 2026, react on the GPU hybrid): the wrapper has already run the react scan of this
    /// energy call and evaluates the call on the host (stage-1b transition in flight); Calculation() must not scan again.
    void setReactScanSuspended(bool s) { m_react_scan_suspended = s; }
    /// Claude Generated (Dec 4, 2026): keep the device EEQ inputs of every react slot generation (syncReactSlotEEQ), so a
    /// device workspace built later (after a host-evaluated transition) gets the slot's inputs, not those of a
    /// getCachedTopology() re-derived at a 0.5-Bohr update in between. Off = nothing captured (CPU path unchanged).
    void setCaptureSlotGPUEEQ(bool on) { m_capture_slot_gpu_eeq = on; }
    /// Claude Generated (Oct 2026): GPU wrappers read the repulsion lists from getLast*Repulsions() and never run the CPU workspace; skips the 1.5 M-entry copy into it per rebuild.
    void setSkipHostRepulsionWorkspaceUpdate(bool v) { m_skip_host_rep_workspace = v; }

    /**
     * @brief Export topology information for restart/topology I/O
     * @return JSON object with topology data (fragments, charges, hybridization, CN)
     *
     * Claude Generated (Mar 2026): Phase 3 - Restart/Topology I/O
     * Reference: Fortran gfnff_restart.f90 (write_restart_gff)
     *
     * Exports topology information needed for MD restart:
     * - Fragment information (nfrag, fraglist, qfrag)
     * - Topology charges (Phase-1 EEQ)
     * - Hybridization states
     * - Coordination numbers
     * - Ring membership
     */
    json exportTopology() const;

    /**
     * @brief Import topology information from restart file
     * @param topo_json JSON object with topology data
     * @return true if topology was successfully imported
     *
     * Claude Generated (Mar 2026): Phase 3 - Restart/Topology I/O
     */
    bool importTopology(const json& topo_json);

    /**
     * @brief Compute fingerprint for topology cache validation
     * @return Hash string based on atom count, types, and bond list
     *
     * Claude Generated (March 2026): Fingerprint ensures topology cache is
     * invalidated when molecular connectivity changes.
     */
    std::string computeTopologyFingerprint() const;

    /**
     * @brief Calculate full topology information for advanced parametrization
     * @return Complete topology information
     */
    /// Full topology build. Runs calculateTopologyInfoOnce() twice, mirroring Fortran's
    /// q-loop (gfnff_ini.f90:258-263): pass 1 with qa=0, pass 2 with the pass-1 charges
    /// shrinking the bond radii. Claude Generated (Jul 2026).
    TopologyInfo calculateTopologyInfo() const;

    /// One pass of the topology build (bond list -> four neighbour lists -> hybridization
    /// -> rings/pi/EEQ). Uses m_bond_qa for the getnb radius shrink.
    TopologyInfo calculateTopologyInfoOnce() const;

    /**
     * @brief Generate GFN-FF parameters as native C++ structs (no JSON)
     * @return GFNFFParameterSet with all interaction parameters
     *
     * Claude Generated (March 2026): Primary parameter generation path.
     * Called after InitialiseMolecule() when topology is available.
     *
     * Claude Generated (Sep 2026): now a thin gate wrapper (gfnff_pair_validity.cpp) around
     * generateGFNFFParameterSetImpl() - see that function's declaration below. Off by default
     * (-gfnff.rev_pair_validity), in which case it is exactly the one call it always was.
     */
    GFNFFParameterSet generateGFNFFParameterSet();

    /// Claude Generated (Sep 2026): the actual generator, renamed out of the way of the gate
    /// wrapper above. Every existing call site keeps calling generateGFNFFParameterSet(); this
    /// is what that now calls (once, or twice under the pair-validity gate).
    GFNFFParameterSet generateGFNFFParameterSetImpl();

    /**
     * @brief Consume cached parameter set for external use.
     *
     * Claude Generated (March 2026): initializeForceField() stores a heap copy of the
     * parameter set. External consumers (GPU wrapper, etc.) call consumeCachedParameterSet()
     * once to take ownership; subsequent calls return nullptr.
     */
    /**
     * @brief Consume cached parameter set (avoids extra generateGFNFFParameterSet call).
     *
     * Claude Generated (March 2026): initializeForceField() stores a heap copy of the
     * parameter set. External callers (e.g. GPU wrapper) call this once to take ownership;
     * subsequent calls return nullptr.
     */
    std::unique_ptr<GFNFFParameterSet> consumeCachedParameterSet() { return std::move(m_cached_parameter_set); }

    // === GPU orchestration helpers (Claude Generated March 2026) ===
    // These expose internal CN/EEQ computation so that GGFNFFComputationalMethod
    // can orchestrate GPU + CPU-residual without duplicating logic.

    /**
     * @brief Timing breakdown for prepareCNAndEEQ sub-steps.
     * Claude Generated (April 2026): Collected for consolidated summary in Calculation().
     */
    struct PrepTiming {
        double total = 0.0;
        double cn = 0.0;
        double eeq_topo = 0.0;
        double cnf = 0.0;
        double dcn = 0.0;
        double d4_gw = 0.0;
        double eeq_solve = 0.0;
        double charge_dist = 0.0;
    };

    /**
     * @brief Compute CN, EEQ charges, and (if gradient) CN derivatives for current geometry.
     * Results are stored internally and distributed to m_workspace.
     * Call getters below to retrieve results for external workspaces.
     * @param gradient  If true, also compute gradient-related data (cnf, dc6dcn)
     * @param gpu_only  If true, skip sparse dcn matrix build and CPU forcefield/workspace
     *                  distribution (GPU has its own k_cn_chainrule kernel)
     * @param external_cn  If non-null, use these CN values instead of computing on CPU.
     *                     Claude Generated (March 2026): Enables GPU CN bypass.
     * @param out_timing  If non-null, filled with per-sub-step durations (ms).
     */
    void prepareCNAndEEQ(bool gradient, bool gpu_only = false, const Vector* external_cn = nullptr, bool skip_eeq = false, PrepTiming* out_timing = nullptr);

    /**
     * @brief Extract EEQ parameters for GPU solver (O(N) CPU work only)
     *
     * Claude Generated (March 2026): GPU EEQ Phase 7 — parameter extraction.
     * Computes dxi, dgam, alpha_corrected, gam_corrected, rhs_atoms from
     * cached topology and current CN. No matrix build or solve — that's done
     * on GPU by EEQSolverGPU.
     *
     * Must be called AFTER prepareCNAndEEQ(gradient, gpu_only=true, cn, skip_eeq=true).
     *
     * @param cn Current coordination numbers (from GPU or CPU)
     * @return EEQGPUParams struct with all arrays for GPU solver
     */
    struct EEQGPUParams {
        std::vector<double> alpha_corrected;  ///< [N] charge-corrected alpha² values
        std::vector<double> gam_corrected;    ///< [N] corrected hardness
        std::vector<double> rhs_atoms;        ///< [N] electronegativity RHS: -chi + dxi + cnf*sqrt(cn)
        std::vector<double> rhs_constraints;  ///< [nfrag] target charges per fragment
        std::vector<int>    fraglist;         ///< [N] fragment ID per atom (1-indexed)
        int nfrag = 1;                        ///< Number of molecular fragments
        // WP2: topology-constant RHS components for GPU kernel k_build_eeq_rhs
        std::vector<double> chi_corrected_static; ///< [N] -chi + dxi + amide_corr (no CN term)
        std::vector<double> cnf;                  ///< [N] cnf_eeq per atom
    };
    EEQGPUParams prepareEEQParametersForGPU(const Vector& cn) const;
    /// Claude Generated (Dec 4, 2026): device EEQ inputs captured at the last react slot generation (setCaptureSlotGPUEEQ),
    /// null before the first capture or with the capture off
    const EEQGPUParams* reactSlotGPUEEQ() const { return m_react_slot_gpu_eeq ? &*m_react_slot_gpu_eeq : nullptr; }
    /// Claude Generated (Dec 4, 2026): chi_static/gam of the Phase-2 solve the CPU react path runs at this geometry and
    /// `cn` (slot inputs, EEQSolver::phase2ChiGam); false when the CPU would not use the slot inputs (then nothing set)
    bool reactSlotPhase2ChiGam(const Vector& cn, std::vector<double>& chi_static, std::vector<double>& gam) const;

    /**
     * @brief Forward gfnff-level solver parameters to eeq_solver sub-config.
     * Handles: solve, eeq_max_iterations, eeq_tolerance, eeq_accuracy, eeq_distance_cutoff.
     */
    void forwardEEQSolverParams(json& eeq_params);

    /**
     * @brief WP-S3 (May 2026): apply eeq_distance_cutoff_auto heuristic after Phase-1.
     * Pre-condition: m_cached_topology contains valid topology_charges and nfrag.
     * Sets EEQSolver cutoff to 30 Bohr if nfrag==1 and max|q|<0.5 e, else clears the
     * override. Honours an explicit user-set eeq_distance_cutoff>0 (manual wins).
     */
    void applyEEQCutoffAutoIfRequested();

    /**
     * @brief Re-detect HB/XB pairs if geometry has changed enough (RMSD > 0.3 Bohr).
     * Updates the given workspace with new HB/XB interaction lists.
     * @param ws External workspace to update (e.g. CPU residual workspace for GPU path)
     */
    void updateHBXBIfNeeded(FFWorkspace* ws);

    /// True if updateHBXBIfNeeded() ran and changed lists since last call
    bool consumeHBXBUpdate() { bool r = m_hbxb_updated; m_hbxb_updated = false; return r; }

    // ---- Device-side H-bond detection (Claude Generated, Oct 2026; CUDA and ROCm, -gfnff.gpu_hb_detect_on_device) ----

    /// Per-atom inputs of the H-bond detection in flat arrays, the part of detectHydrogenBondsNative() that
    /// is O(N): basicity/acidity with the functional-group overrides, the HB hydrogens, the donor/acceptor
    /// atom filter, the thresholds, and the neighbour / bond / hydrogen-on-atom lists as CSR. The device
    /// enumerates the (A, H, B) triples from them (FFWorkspaceGPU::detectHBondsOnDevice()).
    using HBDetectInputs = GFNFFHBDetectInputs;
    HBDetectInputs prepareHBDetectInputs(const Vector& charges) const;

    /// The trigger part of updateHBXBIfNeeded() (periodic forced rebuild or RMSD test), with its bookkeeping.
    /// True when the lists have to be rebuilt now.
    bool hbxbRefreshDue();

    /// Halogen bonds from the host detection (they stay on the host: a few entries).
    std::vector<GFNFFHalogenBond> detectXBForDevice() const;

    /// Host detection of the H-bond list as the reference of the device list (verification only).
    std::vector<GFNFFHydrogenBond> detectHBHostReference() const;

    /// Bookkeeping after a device-side re-detection: stores the XB list, the counts and the reference geometry,
    /// invalidates the host H-bond list and flags the update (consumeHBXBUpdate()).
    void commitHBXBDeviceUpdate(int n_hb, std::vector<GFNFFHalogenBond>&& xbonds);

    /**
     * @brief Periodically rebuild the bonded/non-bonded repulsion pair lists from the
     * current geometry.
     *
     * Claude Generated (Sep 2026): generateRepulsionPairsNative() builds the non-bonded
     * repulsion list ONCE, at InitialiseMolecule() time, using a hard 20 Bohr distance
     * cutoff (NB_REP_RCUT in gfnff_method.cpp) — a pair further apart than that at t=0
     * contributes exactly zero repulsion for the rest of the run, even after the two
     * atoms diffuse within bonding distance of each other. Unlike the HB/XB list
     * (updateHBXBIfNeeded()) there was no periodic refresh at all, so an atom pair that
     * starts outside the cutoff (common in a large, loosely packed system — see
     * docs/MD_LARGE_SYSTEMS.md, the isolated-water-in-a-cavity case) can pass straight
     * through the repulsive wall in MD, producing an unphysical near-zero contact
     * distance and, eventually, an EEQ/energy blow-up.
     *
     * Fix (design 1 of the two considered — see the task write-up): re-derive the pair
     * list from the CURRENT geometry every `nonbonded_rebuild_every` energy evaluations
     * (default 1 = every step). generateRepulsionPairsNative() is side-effect-free (reads
     * the already-cached bond list + topology, returns fresh vectors) and does not touch
     * generateGFNFFParameterSet() (the "third call causes heap corruption" function noted
     * at its call site) — it regenerates only the two repulsion vectors, nothing else.
     * Rebuilding unconditionally at the default interval is simplest and provably correct
     * (no pair can be missed for longer than one rebuild interval); a Verlet-style skin
     * list (rebuild at a wider cutoff, trigger on max displacement) was the documented
     * fallback if the per-call cost turned out to be prohibitive — measured cheap enough
     * on the reference case that the fallback was not needed.
     *
     * @param ws External workspace to update as well (e.g. CPU residual workspace for the
     *           GPU path, mirroring updateHBXBIfNeeded()'s `ws` parameter).
     */
    void updateNonbondedRepulsionIfNeeded(FFWorkspace* ws);

    /// True if updateNonbondedRepulsionIfNeeded() rebuilt the lists since last check
    bool consumeNonbondedRepulsionUpdate() { bool r = m_nb_rep_updated; m_nb_rep_updated = false; return r; }

    /**
     * @brief Per-atom and per-pair tables from which a device rebuilds the non-bonded repulsion list.
     *
     * Claude Generated (Oct 2026): the pair term of generateRepulsionPairsNative() is
     * alpha = sqrt(dum_i * dum_j) * ff, repab = repz_i * repz_j * REPSCALN, r_cut = 20 Bohr, with
     * dum_i = repan[Z_i] * (1 + q_i * QREPSCAL) * (1 + NREPSCAL / (1 + cn_i^2)) per atom and ff a
     * function of the element pair (H-H: HHFAC, times HH13REP / HH14REP for topological distance
     * 2 / 3). Everything except the distance test depends on the topology only, so these tables
     * stay valid until the next topology rebuild.
     */
    struct RepulsionDeviceInputs {
        std::vector<int> valid;             ///< [N] 1 if the element has repulsion parameters
        std::vector<int> metal;             ///< [N] 1 if PeriodicTable::getMetalType(Z) > 0
        std::vector<double> dum;            ///< [N] per-atom alpha factor
        std::vector<double> repz;           ///< [N] effective nuclear charge factor
        std::vector<long long> bond_keys;   ///< sorted i * N + j of bond-list entries with i < j (excluded pairs)
        std::vector<long long> hh_keys;     ///< sorted i * N + j (i < j) of H-H pairs at topological distance 2 or 3
        std::vector<int> hh_dist;           ///< distance (2 or 3) belonging to hh_keys
        double repscaln = 0.0, hhfac = 0.0, hh13 = 0.0, hh14 = 0.0;
        double build_radius_bohr = 0.0;     ///< 20 Bohr kernel cutoff + Verlet skin
        double r_cut_bohr = 20.0;           ///< value stored as GFNFFRepulsion::r_cut
    };

    /// Fills the tables above; false if the topology cannot be mapped (the caller keeps the host build).
    bool repulsionDeviceInputs(RepulsionDeviceInputs& out) const;

    /// Claude Generated (Oct 2026): the GPU wrapper rebuilds the non-bonded repulsion list on the device;
    /// updateNonbondedRepulsionIfNeeded() then only decides WHEN (skin rule, counters) and flags the update.
    void setSkipHostRepulsionPairs(bool v) { m_skip_host_rep_pairs = v; }

    /// Last rebuilt bonded/non-bonded repulsion pair lists (for GPU SoA re-upload)
    const std::vector<GFNFFRepulsion>& getLastBondedRepulsions() const { return m_last_bonded_reps; }
    const std::vector<GFNFFRepulsion>& getLastNonbondedRepulsions() const { return m_last_nonbonded_reps; }

    /**
     * @brief Rebuild the D4 dispersion pair list when an atom may have crossed into its
     * evaluation cutoff.
     *
     * Claude Generated (Sep 2026): the D4 pair list (D4ParameterGenerator::
     * GenerateDispersionPairsNative()) is built ONCE, at InitialiseMolecule() time, from every
     * pair closer than R_build = 60 Bohr, and the kernel evaluates each stored pair up to
     * r_cut = R_eval = 50 Bohr. A pair further apart than 60 Bohr at t=0 was absent for the
     * rest of the run, even after its atoms diffused together — the same one-shot architecture
     * as the repulsion list (updateNonbondedRepulsionIfNeeded()); the HB/XB update log even
     * labelled the dispersion count "(static)".
     *
     * Unlike repulsion, this list already carries a skin of R_build - R_eval = 10 Bohr. A pair
     * that was outside R_build at the last build can only come inside R_eval after the two
     * atoms approached each other by the full skin, which needs at least one of them to move
     * half of it (|dr_ij| <= |d_i| + |d_j| <= 2 max_k |d_k|). Rebuilding whenever the largest
     * single-atom displacement since the last build exceeds skin/2 = 5 Bohr is therefore
     * exact — the classic Verlet neighbour-list argument (L. Verlet, Phys. Rev. 159, 98
     * (1967)) — and costs one O(N) displacement scan per step. A step-count trigger like
     * the repulsion one was rejected on measurement: the build takes ~670 ms at 7320 atoms
     * (9.5 M pairs), about half of an MD step, while the displacement trigger fires a few
     * times per picosecond at most.
     *
     * The size-dependent RMSD formula of shouldUpdateHBXB() is deliberately NOT used (it is a
     * port-fidelity question of its own, see TODO.md); the trigger here is a true per-atom
     * maximum. A user `dispersion_cutoff_bohr` <= 50 Bohr keeps a skin of 5 Bohr; without a skin
     * the list falls back to the `nonbonded_rebuild_every` step count.
     *
     * The generator is reused, NOT recreated: the workspace holds a pointer into its dC6/dCN
     * matrix (setDC6DCNPtr()). Must run before prepareCNAndEEQ() so that the per-step Gaussian
     * weights, dC6/dCN and C6 refresh of that step already see the new pair list.
     *
     * @param ws External workspace to update as well (mirrors updateHBXBIfNeeded()).
     */
    void updateDispersionPairsIfNeeded(FFWorkspace* ws);

    /// True if updateDispersionPairsIfNeeded() rebuilt the list since the last check
    bool consumeDispersionPairsUpdate() { bool r = m_disp_pairs_updated; m_disp_pairs_updated = false; return r; }

    /**
     * @brief Periodically rebuild the explicit Coulomb pair list (distance-truncated EEQ only).
     *
     * Claude Generated (Sep 2026): with `eeq_distance_cutoff > 0` the Coulomb term is evaluated
     * from an explicit pair list built ONCE (generateCoulombPairsNative(), cell list at the
     * cutoff) whose kernel cutoff equals its build radius — zero skin, so any pair that moves
     * inside the cutoff after setup is simply never evaluated. The default implicit path
     * (`coulomb_implicit`, and the GPU `gpu_coulomb_implicit`) enumerates every pair every step
     * and has no list to go stale, and the explicit list with no distance cutoff contains all
     * N(N-1)/2 pairs, so neither needs this. Same schedule as the repulsion list
     * (`nonbonded_rebuild_every`, default every step).
     *
     * @param ws External workspace to update as well (mirrors updateHBXBIfNeeded()).
     */
    void updateCoulombPairsIfNeeded(FFWorkspace* ws);

    /// True if updateCoulombPairsIfNeeded() rebuilt the list since the last check
    bool consumeCoulombPairsUpdate() { bool r = m_coul_pairs_updated; m_coul_pairs_updated = false; return r; }

    /**
     * @brief Largest single-atom displacement (3D norm, same unit as the inputs) between two
     * geometries of equal shape; +infinity if the shapes differ.
     *
     * Claude Generated (Sep 2026): the size-independent quantity a neighbour-list skin is
     * compared against (see updateDispersionPairsIfNeeded()).
     */
    static double maxAtomDisplacement(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b);
    /**
     * @brief Wrap-safe variant (WP-PERIODIC-NONBONDED A3b) - Claude Generated (Nov 2026)
     *
     * With an active cell each per-atom displacement b_i - a_i is taken as its minimum image, so an
     * atom (or a whole fragment, SimpleMD::applyPeriodicBoundaryConditions) moved by a lattice vector
     * counts as not moved. This is exact for the skin test: the minimum-image pair distance d(x) is
     * 1-Lipschitz in each atom position and invariant under lattice shifts, hence
     * |d(b) - d(a)| <= |mic(b_i - a_i)| + |mic(b_j - a_j)|, and the minimum-image displacement never
     * exceeds the true (unwrapped) one. Valid while no atom moves more than L_min/2 - skin/2 between
     * two calls (the reference is reset at every rebuild). Inactive cell: the function above.
     */
    static double maxAtomDisplacement(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b,
                                      const PBCUtils::CellGeometry& cell);

    /**
     * @brief The two radii of the D4 pair list, one source of truth - Claude Generated (Nov 2026, A3b)
     *
     * eval: radius of the kernel (GFNFFDispersion::r_cut); build: radius of the list (Verlet
     * list, skin = build - eval). eval min(50, dispersion_cutoff_bohr); build 60, or with a user
     * cutoff GFNFFCutoffs::d4BuildBohr() (cutoff + 5 up to 50, Dec 2026). With a cell and no user cutoff
     * (dispersion_cutoff_bohr <= 0) the evaluation radius is reduced to just below L_min/2 when 50
     * is not below it (capped = true), and the build radius to eval + 10 (the default skin). A user
     * cutoff is never reduced; one >= L_min/2 is refused by configurePeriodicCell().
     * Read by applyDispersionCutoff(), dispersionSkinBohr(), activeCutoffsBohr(), the generator.
     */
    struct D4RadiiBohr {
        double eval = 50.0;
        double build = 60.0;
        bool capped = false;           ///< eval reduced to L_min/2 (no user cutoff)
        double eval_uncapped = 50.0;   ///< eval before the reduction
        bool user_cutoff = false;      ///< dispersion_cutoff_bohr > 0
    };
    D4RadiiBohr dispersionRadiiBohr() const;
    /// Claude Generated (Nov 2026, A3c): true when the homogeneous D4 tail is evaluated (cell, dispersion on,
    /// dispersion_tail true, CPU D4 generator present)
    bool dispersionTailActive() const;
    /// Claude Generated (Nov 2026, A3b): number of D4 pair-list rebuilds since set-up (diagnostic, tests)
    long dispersionRebuildCount() const { return m_disp_rebuild_count; }
    /// Claude Generated (Nov 2026, N2): number of updateCell() calls on this instance (diagnostic, tests)
    int cellUpdateCount() const { return m_cell_update_count; }
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): the GPU wrapper, after its host list decisions of a step
    /// (HB/XB, repulsion, D4, Coulomb), clears the rebuild flag set by updateCell()/freezeCutoffsForCellChanges(), as
    /// GFNFF::Calculation does after its own list updates.
    void acknowledgeListsRebuilt() { m_lists_rebuild_pending = false; }
    /// Claude Generated (Nov 2026, A1): PARAM pressure_lrc (V-LRC), for the GPU hybrid virial
    bool pressureLrc() const { return m_pressure_lrc; }
    /// Claude Generated (Nov 2026, HB-X): PARAMs pressure_hb_crossing / pressure_crossing_shell, for the GPU hybrid virial
    bool pressureHBCrossing() const { return m_pressure_hb_crossing; }
    double pressureCrossingShell() const { return m_pressure_crossing_shell; }
    /// HB/XB search thresholds hbthr1, hbthr2 (Bohr^2) as the detection derives them (XB A-B radius = hbthr2)
    void hbSearchThresholds(double& thr1, double& thr2) const;
    /// Claude Generated (Nov 2026, A4a): number of non-bonded repulsion list rebuilds since set-up (diagnostic, tests)
    long repulsionRebuildCount() const { return m_rep_rebuild_count; }

    // Claude Generated (Apr 2026): Timing accessors for GPU orchestrator
    double getParamGenTimeMs() const { return m_param_gen_time_ms; }
    double getTopologyTimeMs() const { return m_topology_time_ms; }

    /// Set external topology decision from GPU displacement check (Claude Generated March 2026).
    /// If set, needsFullTopologyUpdate() uses this value instead of CPU computation.
    void setExternalTopologyDecision(bool needs_full_update) const {
        m_external_topology_decision = needs_full_update;
    }

    /// Returns true if the last getCachedTopology() triggered a full topology recalculation.
    /// One-shot: resets to false after read. Used by GPU path to know when to update ref geometry.
    bool consumeFullTopologyUpdate() const {
        bool r = m_full_topology_recalculated;
        m_full_topology_recalculated = false;
        return r;
    }

    // === Reused-topology invalidation (Claude Generated Sep 2026) ===
    // A force-field topology is perceived once (initializeForceField ->
    // generateGFNFFParameterSet) and then reused. needsFullTopologyUpdate() + the geometry
    // tracker already refresh the *TopologyInfo* on a >0.5 Bohr displacement, but that never
    // touched the interaction lists the energy is actually built from, so a calculator reused
    // across structurally different frames (-batch_reuse_topology true) silently ran every
    // frame on the first frame's bond graph (18-117 kcal/mol at the same geometry;
    // OUTLIER_STATUS.md section F). Calculation() now compares the perceived bond graph with
    // the one the lists were built for and rebuilds when they differ; the PARAM
    // reuse_topology_check turns that off.

    /// Rebuild the whole force-field interaction list from the current geometry/topology.
    /// Returns false (and leaves the previous lists in place) if parameter generation failed.
    bool rebuildForceFieldForCurrentGeometry();

    /// Geometric bond perception on the CURRENT geometry, uncached. The geometric half of
    /// getCachedBondList(), shared so the reuse check needs no second implementation.
    std::vector<std::pair<int,int>> perceiveGeometricBonds() const;
    /// rev_excess_bond_extend (Claude Generated, Sep 27, 2026): true if (i, j) is an eligible
    /// 2c-3e element pair in a negatively charged system (flags on, rows present). Distance-free.
    bool revX2PairElements(int i, int j) const;
    /// the element/charge half of revX2PairElements without the rev_excess_bond_extend switch
    /// (net charge -1, half-order or - with rev_pi_excess_electron - pi-excess well row); the
    /// scope test of frag_charge_window_scope x2. Claude Generated (Oct 2026).
    bool revX2WindowElements(int i, int j) const;
    /// rev_excess_bond_extend: the extra bonds of the 2c-3e candidate rule on top of \p bonds
    /// (the ordinary list of the same pass); \p qshift = the pass's charge shrink per atom.
    std::vector<std::pair<int,int>> revX2ExtendBonds(const std::vector<std::pair<int,int>>& bonds,
        const std::vector<double>& qshift, const std::vector<double>& fm_atom) const;
    /// ordinary getnb threshold (Bohr) of pass 1 (qa = 0) - the isolation test of the rule above
    double getnbThresholdPass1(int i, int j) const;
    /// rev_excess_bond_extend: the full, distance-free eligibility of (i, j) - element pair, net
    /// charge -1, both atoms without any ordinary pass-1 bond, no third atom inside the pair's
    /// bond ellipsoid. One function for the perception AND the ensemble window.
    bool revX2PairExtendable(int i, int j) const;

    /// Canonical i<j bond graph of a neighbour list, for the reuse comparison.
    static std::vector<std::pair<int, int>>
    canonicalBondGraph(const std::vector<std::vector<int>>& neighbor_lists);

    // === React topology mode (Claude Generated Aug 2026) ===
    // Event-driven reactive bond topology: the bond list is re-detected with a distance
    // hysteresis during MD and all bonded terms (bonds, angles, torsions, inversions)
    // plus the bonded/non-bonded repulsion partition are rebuilt when it changes.
    // Active only for topology_mode == "react". See docs/GFNFF_REACT_TOPOLOGY.md.

    /**
     * @brief Run the react-mode bond scan and rebuild all bonded terms if the bond set changed.
     *
     * No-op unless topology_mode == "react". Called at the start of Calculation() so
     * EEQ constraints, HB/XB detection and all force-field terms see the new topology
     * within the same step.
     */
    void updateReactiveTopologyIfNeeded();

    /// One-shot: true if updateReactiveTopologyIfNeeded() rebuilt the topology since the
    /// last call. Consumed by the GPU/HIP wrappers to trigger a device workspace rebuild.
    bool consumeReactRebuild() { bool r = m_react_rebuilt; m_react_rebuilt = false; return r; }

    /// Current authoritative react-mode bond set (canonical i<j pairs). Empty unless react mode.
    const std::vector<std::pair<int,int>>& reactiveBonds() const { return m_react_bonds; }

    /// Number of bonded-term rebuilds since initialisation (react mode).
    int reactiveRebuildCount() const { return m_react_rebuild_count; }

    /// Bond orders parallel to reactiveBonds(): 1 + round(Hueckel pi order), clamped to
    /// 1..3, refreshed at every rebuild (react mode). Cheap to read; never recomputes.
    const std::vector<int>& reactiveBondOrders() const { return m_react_bond_orders; }

    /// Topology mode in effect after parameter parsing: "auto", "constant" or "react".
    const std::string& topologyMode() const { return m_topology_mode; }

    /**
     * @brief One react-mode topology change event (Claude Generated Sep 2026).
     *
     * Recorded by detectReactiveBondChanges(); de_jump_eh is filled by the rebuild:
     * E(new topology with its EEQ charges) - E(old topology with its charges) at the
     * same geometry, i.e. the potential-energy discontinuity the dynamics experiences.
     * NaN when it could not be measured (no CN state yet, first energy call).
     */
    struct ReactEvent {
        long call = 0;                                    ///< energy-call counter at the scan
        std::vector<std::pair<int, int>> formed;          ///< canonical i<j pairs
        std::vector<std::pair<int, int>> broken;          ///< canonical i<j pairs (incl. exchange resolutions)
        double de_jump_eh = std::numeric_limits<double>::quiet_NaN();
    };

    /// Move out all events recorded since the last call (react mode; empty otherwise).
    /// A run that never consumes them (the CLI) keeps only the most recent
    /// kReactEventLimit; the log line of every event is written regardless.
    std::vector<ReactEvent> consumeReactEvents() { return std::exchange(m_react_events, {}); }
    /// Number of events not yet consumed (diagnostics). Claude Generated (Sep 2026).
    size_t pendingReactEvents() const { return m_react_events.size(); }
    static constexpr size_t kReactEventLimit = 4096;

    const std::vector<GFNFFHydrogenBond>& getLastHBonds() const { return m_last_hbonds; }
    const std::vector<GFNFFHalogenBond>& getLastXBonds() const { return m_last_xbonds; }

    /**
     * @brief Result of rebuildBondHBData() — per-bond HB metadata for GPU upload.
     *
     * Claude Generated (Apr 2026): GPU path needs bond nr_hb / hb_H_atom arrays and
     * the flat BondHBEntry list to be rebuilt after each dynamic HB re-detection.
     */
    struct BondHBRebuildResult {
        std::vector<BondHBEntry> bond_hb_data;   ///< Flat (A,H,B) entries for GPU HB-alpha pairs
        std::vector<int> bond_nr_hb;             ///< Per-bond HB count (size = nb)
        std::vector<int> bond_hb_H_atom;         ///< Per-bond H atom index, -1 if not an HB bond (size = nb)
    };

    /**
     * @brief Rebuild bond-HB cross-reference data from freshly re-detected HB list.
     *
     * Claude Generated (Apr 2026): Called by GFNFFGPUMethod after consumeHBXBUpdate()
     * to propagate new HB topology into the GPU bond SoA (nr_hb, hb_H_atom) and the
     * HB-alpha pair list.  Mirrors the cross-referencing logic in generateGFNFFParameterSet().
     *
     * @param hbonds  New HB list from getLastHBonds()
     * @param bonds   Static bond list from GFNFFParameterSet (m_gpu_params->bonds)
     * @return BondHBRebuildResult with updated bond_hb_data, per-bond nr_hb, per-bond hb_H_atom
     */
    /// Same as above from plain (A, H, B) arrays (device detection, which keeps no host struct list)
    /// Shared body of the two rebuilds: n entries, get(m, A, H, B) returns entry m
    BondHBRebuildResult rebuildBondHBDataCore(size_t n, const std::function<void(size_t, int&, int&, int&)>& get,
                                              const std::vector<Bond>& bonds) const;
    BondHBRebuildResult rebuildBondHBDataFromTriples(const std::vector<int>& hb_i, const std::vector<int>& hb_j,
                                                     const std::vector<int>& hb_k,
                                                     const std::vector<Bond>& bonds) const;
    BondHBRebuildResult rebuildBondHBData(const std::vector<GFNFFHydrogenBond>& hbonds,
                                           const std::vector<Bond>& bonds) const;

    // Getters for CN/EEQ results (valid after prepareCNAndEEQ)
    const Vector& getLastCN() const { return m_last_cn; }
    /// Nov 2026 (B3): the EEQ solver (periodic-path diagnostics in tests); nullptr before construction.
    const EEQSolver* eeqSolver() const { return m_eeq_solver.get(); }
    const Vector& getLastCharges() const { return m_charges; }

    // F-Q4 (Claude Generated): true iff the most recent InitialiseMolecule/Calculation
    // had the EEQ solver fall back to uniform/placeholder charges. The wrapper refuses
    // the result instead of returning a Coulomb energy built on wrong charges.
    // m_eeq_solve_failed is the sticky init-time flag (cleared per molecule); the live
    // solver flag catches per-step (opt/MD) fallbacks (cleared at each Calculation).
    bool eeqSolveFailed() const {
        return m_eeq_solve_failed || (m_eeq_solver && m_eeq_solver->lastSolveFailed());
    }
    // WP-G fix (May 2026): m_geometry_bohr is GeoGradMatrix (RowMajor). Returning
    // `const Matrix&` was creating a dangling reference to a temporary produced by
    // Eigen's implicit storage-order conversion — segfaulted in the GPU path
    // (GFNFFGPUComputationalMethod::calculateEnergy).
    const GeoGradMatrix& getGeometryBohr() const { return m_geometry_bohr; }

    /**
     * @brief True if m_charges are valid for the supplied geometry.
     * Mirrors the eeq_charges_current check in prepareCNAndEEQ
     * (gfnff_method.cpp:761-765). Used by the GPU path to short-circuit
     * a redundant Phase-2 EEQ when the geometry has not moved since the
     * last solve (typical for SP at the topology-time geometry).
     * Claude Generated (May 2026).
     */
    bool areEEQChargesCurrent(const Matrix& geom_bohr) const
    {
        return (m_charges.size() == m_atomcount)
            && (m_last_eeq_geometry.rows() == geom_bohr.rows())
            && (m_last_eeq_geometry.cols() == geom_bohr.cols())
            && (m_last_eeq_geometry == geom_bohr);
    }

    /**
     * @brief Store GPU-computed charges via memcpy (no Eigen heap alloc, no ForceField distribution).
     * Claude Generated (March 2026): Safe for GPU path where CUDA corrupts heap metadata.
     * Requires preAllocateForGPUPath() called first (m_charges pre-sized).
     * @param data  Pointer to N doubles
     * @param n     Number of atoms (must match m_charges.size())
     */
    void storeChargesFromGPU(const double* data, int n)
    {
        if (n == m_charges.size()) {
            std::memcpy(m_charges.data(), data, n * sizeof(double));
            // Claude Generated (Dec 2026, M4): m_charges now hold a device solve, so the key "m_charges belong to the
            // host solve at m_last_eeq_geometry" is void. Without this the GPU shortcut "reusing cached CPU charges"
            // (areEEQChargesCurrent) returned these charges when a reused calculator came back to the geometry of the
            // last host solve (set-up -> moved -> set-up: +2.7e-5 to +1.45e-2 Eh, docs/REV_GFNFF_M4_TWO_DEFECTS_2026-12-22.md).
            m_last_eeq_geometry.resize(0, 0);
        }
    }
    // Claude Generated (WP4, May 2026): CNDerivStore replaces std::vector<SpMatrix>
    const CNDerivStore& getLastCNDerivatives() const { return m_last_dcn; }

    /// WP-D Stage D (May 2026): fused CN + DCN single-pass result.
    struct CNAndDerivResult {
        Vector cn_values;                         ///< post-log CN (size N)
        Vector cn_raw;                            ///< pre-log erf-sum (size N)
        CNDerivStore dcn_store;                   ///< gradient pair-list + diagonal (dlogdcn applied)
        std::vector<std::vector<int>> neighbors;  ///< symmetric neighbor list (reusable by D4/EEQ)
    };
    const Vector& getLastCNF() const { return m_last_cnf; }
    FFWorkspace* getWorkspace() const { return m_workspace.get(); }

    // Periodic Coulomb by Ewald summation (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED B2)
    /// true when a cell is active and coulomb_ewald is set: the workspace sums the Coulomb pair term by Ewald.
    bool coulombEwaldActive() const { return m_cell_bohr.active && m_coulomb_ewald; }
    /// Claude Generated (Nov 2026, S1): the coulomb_ewald option as read from the parameters (before any cell is
    /// known); MethodFactory::periodicCellNeedsCpu() and the GPU wrapper decide the periodic GPU release with it.
    bool coulombEwaldRequested() const { return m_coulomb_ewald; }
    /// Claude Generated (Nov 2026, S1): PARAM gpu_periodic (opt-in for the CUDA GFN-FF path with a cell).
    bool gpuPeriodicRequested() const { return m_gpu_periodic; }
    /// Claude Generated (Dec 2026, triclinic stage 1): the engine cell runs the general (skewed) code path.
    bool hasSkewedCell() const { return m_cell_bohr.active && !m_cell_bohr.ortho; }
    /// Claude Generated (Dec 2026, triclinic stage 4): the reduced engine cell (Bohr) the GPU wrapper uploads; the user
    /// cell (getUnitCellBohr) is a different basis whenever the reduction matrix M is not the identity.
    const PBCUtils::CellGeometry& engineCellBohr() const { return m_cell_bohr; }
    /// true when the Phase-2 EEQ runs with the periodic Ewald matrix (cell and coulomb_ewald).
    bool periodicEEQActive() const;
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3): hand the device Ewald back end (CUDA hybrid, owned by the
    /// GPU wrapper) to the periodic EEQ solver (pcg operator) and the workspace (evaluateEwaldCoulomb); nullptr = CPU.
    void setEwaldDeviceOps(curcuma::ewald::EwaldDeviceOps* dev);
    /// dE_pair/dq_i of the periodic Coulomb pair energy (fixed charges) after Calculation() with
    /// setWantCoulombPotentials(true); empty otherwise. Input for the periodic EEQ (B3).
    void setWantCoulombPotentials(bool v);
    Vector coulombPotentials() const;
    /// Claude Generated (Nov 2026, A4c): element factor of the bond criterion (fat table), read by the periodic topology
    /// test to enumerate images independently; 1.0 outside 1..86.
    static double bondDetectionElementFactor(int z) { return (z >= 1 && z <= 86) ? fat[z] : 1.0; }

    /**
     * @brief Record the energy of every hydrogen-bond triple at each evaluation.
     *
     * Claude Generated (Oct 2026). Takes effect from the next calculation. The values are the
     * terms that make up the hydrogen-bond energy (Eh), so a count of triples below an energy
     * limit is possible without recomputing anything. Recorded by whatever evaluates the term:
     * the CPU workspace, or the device workspace of a GPU method that registered itself with
     * setHBondEnergySource().
     */
    void setRecordHBondEnergies(bool on)
    {
        m_record_hb_energies = on;
        if (m_hb_energy_set_record) {
            m_hb_energy_set_record(on);
            return;
        }
        if (m_workspace)
            m_workspace->setRecordHBondEnergies(on);
    }
    bool recordsHBondEnergies() const { return m_record_hb_energies; }

    /// Per-triple energies of the last evaluation, in the order of getLastHBonds(); empty when not
    /// recording, not yet evaluated, or the list was replaced since. On a GPU method the values are
    /// downloaded from the device by this call.
    std::vector<GFNFFHBondEnergy> hydrogenBondEnergies() const
    {
        if (m_hb_energy_source)
            return m_hb_energy_source();
        if (!m_workspace || m_skip_host_hb_workspace)
            return {};
        return m_workspace->hydrogenBondEnergies();
    }

    /**
     * @brief Route setRecordHBondEnergies()/hydrogenBondEnergies() to a GPU workspace.
     *
     * Claude Generated (Oct 2026). A GPU method evaluates the hydrogen bonds on the device and never
     * runs this object's CPU workspace, so it registers two calls here: @p set_record switches the
     * device recording, @p energies downloads the values of the last device evaluation. The current
     * recording flag is passed on at once, and the CPU workspace stops recording while a source is set.
     * Empty functions hand the term back to the CPU workspace (the GPU wrapper does this before it
     * releases its device workspace).
     */
    void setHBondEnergySource(std::function<void(bool)> set_record,
                              std::function<std::vector<GFNFFHBondEnergy>()> energies)
    {
        m_hb_energy_set_record = std::move(set_record);
        m_hb_energy_source = std::move(energies);
        if (m_hb_energy_set_record)
            m_hb_energy_set_record(m_record_hb_energies);
        if (m_workspace)
            m_workspace->setRecordHBondEnergies(m_record_hb_energies && !m_hb_energy_source);
    }
    /// GPU wrappers: keep the FULL parameter set for consumeCachedParameterSet() (default: bonded terms only).
    void setKeepFullParameterSet(bool keep) { m_keep_full_parameter_set = keep; }
    /// Shared CxxThreadPool (null before initializeForceField()).
    CxxThreadPool* threadPool() const;

    // Static-Mode (WP-S1, May 2026): expose frozen-state flags so the GPU method can
    // propagate them to FFWorkspaceGPU before launching kernels.
    bool staticCNFrozen() const { return m_static_cn && m_static_state_captured; }
    bool staticChargesFrozen() const { return m_static_charges && m_static_state_captured; }
    /// true while captureStaticCNFromDevice has still to be called (static_cn or static_charges set, not yet handled)
    bool staticCNRequested() const { return (m_static_cn || m_static_charges) && !m_static_device_handled; }
    /// Claude Generated (Dec 20, 2026): static_cn on the device path. The normal GPU path never calls prepareCNAndEEQ after the
    /// topology build, the only place that captured the frozen state, so static_cn was silently ignored there. The GPU wrapper
    /// calls this after the first completed step with the CN of that step (m_last_cn = cn, state captured); the device then
    /// skips its CN, Gaussian-weight and dC6/dCN kernels and the CN chain rule (setStaticFlags). With static_charges the charges
    /// of that step (already in m_charges) are frozen too: the wrapper then skips the Phase-2 solve and the upload.
    void captureStaticCNFromDevice(const Vector& cn);

    // WP-P1 (May 2026): last per-phase timings (ms) for MD diagnostics JSONL dump.
    const PrepTiming& getLastPrepTiming() const { return m_last_prep_timing; }

    // WP-D (May 2026): raw CN (pre log-squash) — populated by prepareCNAndEEQ.
    const Vector& getLastCNRaw() const { return m_last_cn_raw; }

    /// WP-P1 (May 2026): force per-phase chrono collection regardless of verbosity level.
    /// Set by SimpleMD when md_diagnostics_timing=true so the JSONL gets non-zero values.
    void setForcePhaseTiming(bool on) { m_force_phase_timing = on; }
    bool forcePhaseTiming() const { return m_force_phase_timing; }

    // Claude Generated (March 2026): Phase 2 GPU dc6dcn — expose D4 internals
    D4ParameterGenerator* getD4Generator() { return m_d4_generator.get(); }

    /**
     * @brief Set external CN values (from GPU computation).
     * Claude Generated (March 2026): Phase 1 GPU CN migration.
     * Allows GPU-computed CN to replace CPU CN before EEQ calculation.
     * @param cn External CN values (size N)
     */
    void setLastCN(const Vector& cn) { m_last_cn = cn; }

    /**
     * @brief Pre-allocate per-step Eigen Vectors to correct size.
     * Claude Generated (March 2026): Must be called BEFORE CUDA init to avoid
     * heap corruption — CUDA allocations corrupt adjacent heap metadata,
     * making subsequent Eigen Vector resizes crash.
     * After this call, prepareCNAndEEQ() uses memcpy instead of Eigen assignment.
     * @param natoms Number of atoms
     */
    void preAllocateForGPUPath(int natoms)
    {
        m_last_cn  = Vector::Zero(natoms);
        m_last_cnf = Vector::Zero(natoms);
        if (m_charges.size() != natoms)
            m_charges = Vector::Zero(natoms);
        m_gpu_path_preallocated = true;
    }

    /// True if preAllocateForGPUPath() was called (enables memcpy path in prepareCNAndEEQ)
    bool isGPUPathPreallocated() const { return m_gpu_path_preallocated; }

    // ===== WP-FF-DistMatrix-Sharing (May 2026) =====
    // XTB gfnff_engrad.F90:175-195 pattern: compute packed-triangular sqrab/srab
    // ONCE per energy call, then every term/sub-routine indexes into them.
    // Curcuma had 95 .norm() calls in forcefieldthread.cpp + 53 in eeq_solver.cpp,
    // each recomputing the same distances. This API centralizes the work.

    /// Compute the shared packed-triangular distance array m_shared_srab (size N(N+1)/2) from
    /// m_geometry_bohr and the atoms-too-close flag (any r_ij < 1e-10 Bohr) for the EEQ solver.
    /// Only the off-diagonal slots (j < i) are written; nothing reads the diagonal slots.
    /// Thread-pool parallelized via threadPool().
    /// Called from GFNFF::Calculation() before prepareCNAndEEQ.
    void computeSharedDistances() const;

    /// Packed lower-triangular index for atom pair (i, j) with i != j.
    /// 0-based: idx = i*(i+1)/2 + j  for i > j.
    /// Caller responsible for i != j; diagonal not stored in packed form.
    static inline std::int64_t triIdx(int i, int j) noexcept {
        if (j > i) { int t = i; i = j; j = t; }
        return static_cast<std::int64_t>(i) * (i + 1) / 2 + j;   // 64-bit (Dec 2026)
    }

private:
    /**
     * @brief Initialize GFN-FF force field and generate parameters
     * @return true if successful
     */
    bool initializeForceField();

    /**
     * @brief Calculate topology and connectivity for GFN-FF
     * @return true if successful
     */
    bool calculateTopology();

    /**
     * @brief Retrieve cached topology information, computing it once if needed
     */
    const TopologyInfo& getCachedTopology() const;

    /**
     * @brief Retrieve cached bond list, computing it once if needed
     */
    // moved to the public section below

    /**
     * @brief rev-gfnff pair-validity gate (Claude Generated, Sep 2026; gfnff_pair_validity.cpp;
     * FABLE_BOND_STATE_2.md sec 2.1-rev): every listed bonded pair of `topo` that VALID() rejects
     * - a closed-shell repulsion between two saturated, lone-pair-free, non-metal centres, with
     * no shared metal/deficient neighbour and no nearby antibonding excess charge. Reads only
     * `topo` (neighbour lists, is_metal, Phase-1 topology_charges) plus GFNFF::revValence() and
     * FFWorkspace::shareCapForAtom() - no geometry, no FFWorkspace instance. Canonical (i < j)
     * pairs, in no particular order. Called by generateGFNFFParameterSet() only when
     * -gfnff.rev_pair_validity is on.
     */
    std::vector<std::pair<int, int>> findInvalidPairValidityPairs(const TopologyInfo& topo) const;

    /**
     * @brief Calculate topological distances (bond counts) between all atom pairs using BFS
     * @param adjacency_list Per-atom neighbor connectivity
     * @return Sparse table of shortest path lengths up to 5 bonds (0=same, 1=bonded,
     *         2=1,3-pair, 3=1,4-pair, ...); every pair further apart or unconnected reads 999
     *
     * Claude Generated (Dec 24, 2025): Breadth-First Search for 1,3/1,4 topology factors.
     * Sparse storage since Sep 2026 (was a dense N x N matrix).
     */
    SparseTopoTable calculateTopologyDistances(const std::vector<std::vector<int>>& adjacency_list) const;

    /**
     * @brief Verbatim port of the reference's nbondmat (gfnff_ini2.f90:1280-1357).
     *
     * Produces topo%bpair: 1 for a direct bond as recorded in EITHER direction, 2 and 3
     * for pairs that reach each other SYMMETRICALLY within that many bonds, 5 for
     * everything else. The symmetry requirement (pairsbond's `dai .and. daj`,
     * gfnff_ini2.f90:1380) is what stops an eta bond — stored only on the metal's side —
     * from bridging a longer path, while the level-1 pass still records it as a bond.
     * Curcuma previously approximated this with a plain BFS plus an "eta-free" variant,
     * which got the two halves right separately but never together.
     *
     * @param nb Per-atom neighbour list; the reference passes topo%nb, i.e. the nbdum
     *           mixture that curcuma keeps in TopologyInfo::adjacency_list.
     * @return Sparse table holding the tags 1/2/3; every other pair reads 5, i == j reads 0.
     *         Sparse since Sep 2026 (was a dense N x N matrix plus a dense N x N
     *         membership matrix during construction).
     */
    SparseTopoTable computeBpairNbondmat(const std::vector<std::vector<int>>& nb) const;

    /**
     * @brief Detect molecular fragments (connected components)
     * @param adjacency_list Per-atom neighbor connectivity
     * @return Pair of (nfrag, fraglist)
     *
     * Claude Generated (Jan 31, 2026) - Ported from Fortran gfnff_helpers.f90:49-78 (mrecgff)
     */
    std::pair<int, std::vector<int>> detectMolecularFragments(const std::vector<std::vector<int>>& adjacency_list) const;

    /**
     * @brief Classify bond type according to GFN-FF topology rules
     * @param atom_i First atom index
     * @param atom_j Second atom index
     * @param hyb_i Hybridization of atom i (0=sp3, 1=sp, 2=sp2, 3=terminal, 5=hypervalent)
     * @param hyb_j Hybridization of atom j
     * @param is_metal_i True if atom i is a metal
     * @param is_metal_j True if atom j is a metal
     * @return Bond type (btyp): 1=single, 2=pi, 3=sp/linear, 4=hypervalent, 5=metal, 6=eta, 7=TM-TM
     *
     * Claude Generated (Jan 2, 2026): Ported from Fortran gfnff_ini.f90:1131-1148
     * Used for extra torsion filtering (btyp < 5 excludes metal bonds)
     */
    int classifyBondType(int atom_i, int atom_j, int hyb_i, int hyb_j,
                         bool is_metal_i, bool is_metal_j,
                         const std::vector<std::vector<int>>& neighbor_lists) const;

    /**
     * @brief Validate molecular structure for GFN-FF
     * @return true if molecule is valid
     */
    bool validateMolecule() const;

    /**
     * @brief Generate GFN-FF torsion parameters from topology
     *
     * Claude Generated (2025): Ported from Grimme Lab GFN-FF (Spicher & Grimme 2020)
     * Reference: external/gfnff/src/gfnff_engrad.F90:1041-1122 (egtors subroutine)
     *
     * Implements proper and improper torsion potentials for molecular rotations.
     * See docs/theory/GFNFF_TORSION_THEORY.md for scientific background.
     *
     * @return JSON array of torsion parameters
     */
    json generateGFNFFTorsions() const;

    // =================================================================================
    // NATIVE STRUCT GENERATORS (March 2026 — Phase 2 architecture cleanup)
    // Return std::vector<StructType> directly, bypassing JSON serialization.
    // The JSON generators above are kept as wrappers for file cache compatibility.
    // =================================================================================

    /// Generate bond parameters as native Bond structs
    std::vector<Bond> generateBondsNative(const TopologyInfo& topo_info) const;

    /// Generate angle parameters as native Angle structs
    std::vector<Angle> generateAnglesNative(const TopologyInfo& topo_info) const;

    /// Generate torsion parameters as native Dihedral structs (dihedrals + extra_dihedrals)
    std::pair<std::vector<Dihedral>, std::vector<Dihedral>> generateTorsionsNative() const;

    /// Generate inversion parameters as native Inversion structs
    std::vector<Inversion> generateInversionsNative() const;

    /// Claude Generated (Nov 13, 2026, rev-gfnff): true for a three-coordinate oxygen without pi
    /// character (oxonium: H3O+, R-OH2+, R2OH+), the centre the rev_oxonium_* switches act on.
    bool isOxoniumCentre(int atom, const TopologyInfo& topo) const;

    /// Generate triple bond torsion parameters as native GFNFFSTorsion structs
    std::vector<GFNFFSTorsion> generateSTorsionsNative() const;

    /// Generate Coulomb pair parameters as native GFNFFCoulomb structs
    std::vector<GFNFFCoulomb> generateCoulombPairsNative() const;

    /// Per-atom EEQ Coulomb self-energy inputs (chi_base/gam/alp/cnf/chi_static),
    /// independent of the pair list above — see generateCoulombSelfEnergyNative().
    struct CoulombSelfEnergy {
        Eigen::VectorXd chi_base, gam, alp, cnf, chi_static;
    };

    /// Generate per-atom Coulomb self-energy parameters (Claude Generated Sep 2026).
    /// Mirrors the per-atom half of generateCoulombPairsNative()'s fillPair(), but
    /// runs unconditionally for every atom (no pairing), matching the Fortran
    /// reference (gfnff_engrad.F90:1378-1389: the self-energy statement executes
    /// for every atom i regardless of whether the inner j<i pairwise loop has any
    /// iterations). Needed so a single isolated atom — where the pair list is
    /// structurally empty — still gets a nonzero EEQ self-energy.
    CoulombSelfEnergy generateCoulombSelfEnergyNative() const;

    /// Generate repulsion pair parameters as native GFNFFRepulsion structs (bonded + nonbonded)
    /// @param reuse_nonbonded optional storage of the previous non-bonded list (Oct 2026): its memory is taken over
    ///        and overwritten, so a rebuild during MD does not fault in a fresh 1.5 M-entry vector. Same list as without.
    std::pair<std::vector<GFNFFRepulsion>, std::vector<GFNFFRepulsion>> generateRepulsionPairsNative(
        std::vector<GFNFFRepulsion>* reuse_nonbonded = nullptr) const;

    /// Generate dispersion pair parameters as native GFNFFDispersion structs + ATM triples + method name
    /// @param compact_out Dec 2026 (H18): if set and d4CompactBuildWanted(), the D4 pairs go there (returned list empty)
    std::tuple<std::vector<GFNFFDispersion>, std::vector<ATMTriple>, std::string> generateDispersionPairsNative(
        D4CompactPairList* compact_out = nullptr) const;
    /// Claude Generated (Dec 2026, H18): the D4 list may be built directly in compact form for the CPU workspace
    /// (no GPU parameter cache, no cell, no host-skip, fused per-pair C6 on, no pair cutoff filter).
    bool d4CompactBuildWanted() const;

    /// Claude Generated (Sep 2026): user `dispersion_cutoff_bohr` (0 = none), top-level or gfnff scope
    double dispersionCutoffBohr() const;
    /// Claude Generated (Sep 2026): the WP-Disp distance filter on a D4 pair list (no-op without a cutoff)
    void applyDispersionCutoff(std::vector<GFNFFDispersion>& dispersions, bool report) const;
    /// Claude Generated (Sep 2026): build radius minus evaluation radius of the D4 pair list (Bohr)
    double dispersionSkinBohr() const;
    /// Claude Generated (Sep 2026): Verlet skin of the repulsion / explicit-Coulomb lists (nonbonded_skin_bohr)
    double nonbondedSkinBohr() const;
    /**
     * @brief Periodic cell set-up and cell-size check (WP-PERIODIC-NONBONDED A1) - Claude Generated (Nov 2026)
     *
     * Without a cell (m_has_pbc false) this only resets m_cell_bohr and the non-periodic
     * path stays unchanged. With a cell: refuses a non-orthorhombic cell and every active cutoff
     * that is not below L_min/2 (D4 evaluation radius, since A3b not the build radius, and reduced to
     * L_min/2 when no dispersion_cutoff_bohr is set; repulsion incl. Verlet skin, CN list
     * and CN-derivative range, HB/XB search radii, coulomb_r_cut if set, reactive bond scan).
     * Coulomb and EEQ without a cutoff are not checked (needs Ewald, out of A1 scope).
     * @throws std::runtime_error with the names, values and L_min/2 in Bohr
     */
    void configurePeriodicCell();
    /// Claude Generated (Nov 2026, B3): with a cell and coulomb_ewald, fix the Ewald parameters (m_ewald_params),
    /// check the incompatible options and hand the periodic matrix to the EEQ solver; clears it otherwise.
    void configurePeriodicEwald();
    /// P1 (Nov 2026): ewald_kernel_cache_mb in bytes (cap of the stored real-space kernel)
    size_t ewaldKernelCapBytes() const;
    /// Claude Generated (Nov 2026, A3c): evaluate the homogeneous D4 tail for the current CN weights and hand
    /// energy and dE/dCN to the workspace (clears it when dispersionTailActive() is false). Called right
    /// before m_workspace->calculate() in calculationSingle().
    void updateDispersionTail(bool gradient);
    /// Claude Generated (Nov 2026, A1): (name, radius in Bohr) of every cutoff in use; checked by configurePeriodicCell().
    std::vector<std::pair<std::string, double>> activeCutoffsBohr() const;
    /// Claude Generated (Nov 2026, A4c): x_i - x_j in Bohr from m_geometry_bohr, minimum image with a cell (one
    /// branch per call; the O(N^2) loops of the bond detection and the reactive scan branch once per call instead).
    Eigen::RowVector3d pairVectorBohr(int i, int j) const
    {
        Eigen::RowVector3d d = m_geometry_bohr.row(i) - m_geometry_bohr.row(j);
        if (m_cell_bohr.active)
            PBCUtils::minimumImage(m_cell_bohr, d(0), d(1), d(2));
        return d;
    }
    /**
     * @brief Reassembled geometry for the topology build with a periodic cell - Claude Generated (Nov 2026, A4c)
     *
     * Every connected component of the current bond list (getCachedBondList(), minimum-image distances) is placed
     * as one intact molecule: its lowest-index atom keeps its position, every bonded neighbour is put at the
     * minimum image next to the atom it was reached from (breadth first). The result differs from m_geometry_bohr
     * by whole lattice vectors per atom, so every minimum-image quantity (CN, D4, repulsion, HB/XB, bonded terms)
     * is unchanged, while the plain-distance topology code (hybridisation angles, neighbour sets, angle/torsion/
     * inversion generation, Phase-1 EEQ) sees intact molecules. A component whose bonds close around the cell
     * (a chain bonded to its own image) has no such placement: error with the offending bond. Without a cell the
     * input is returned unchanged.
     * @return false with the message in error when a component winds around the cell
     */
    bool unwrapFragmentsForTopology(GeoGradMatrix& unwrapped_bohr, std::string& error) const;
    /**
     * @brief Swap the reassembled geometry in for the topology build - Claude Generated (Nov 2026, A4c)
     *
     * Constructed at the start of generateGFNFFParameterSet(): with an active cell it replaces m_geometry_bohr and
     * m_geometry by the result of unwrapFragmentsForTopology() and restores both in the destructor (also on an
     * exception). The bond list is detected on the input geometry first (minimum image, it defines the placement) and
     * once more on the reassembled geometry inside the build (same set, lattice shifts do not change the minimum image).
     * Reference geometries recorded during the build (pair-list skins, HB trigger) hold the reassembled copy; their
     * triggers take minimum-image displacements, so the restored input counts as unmoved. Without a cell: no-op.
     */
    struct TopologyGeometryScope {
        explicit TopologyGeometryScope(GFNFF& ff);
        ~TopologyGeometryScope();
        TopologyGeometryScope(const TopologyGeometryScope&) = delete;
        TopologyGeometryScope& operator=(const TopologyGeometryScope&) = delete;
        GFNFF& m_ff;
        bool m_swapped = false;
        GeoGradMatrix m_saved_bohr, m_saved_ang;
    };
    /// Claude Generated (Nov 2026, A2): range of the per-step CN in Bohr; CN-derivative range with a cell.
    double cnDerivativeRangeBohr() const;
    /// Claude Generated (Nov 2026, A2): CN threshold in Bohr^2 for cn_cutoff_bohr = 0, reference cnthr(cn_accuracy).
    double cnThresholdSqBohr() const;
    /// Claude Generated (Sep 2026): electrostatics pair cutoff in Bohr; coulomb_r_cut <= 0 (default) = none, as the reference
    double coulombRCutBohr() const;

    // Periodic Coulomb by Ewald summation (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED B2); public part at getWorkspace()
    /// Radius r_g = 6 sqrt(2 max alp_i) beyond which the Gaussian correction is below 2e-17 (ewald.h);
    /// from the topology's charge-corrected alpeeq when available, else from the element table alpha^2.
    double ewaldGaussianRadiusBohr() const;
    /// Ewald parameters of this instance: ewald_alpha / ewald_tolerance / ewald_r_cut, loop radius max(r_cut, r_g).
    curcuma::ewald::EwaldParameters ewaldParameters() const;
    /// Claude Generated (Sep 2026): true if the repulsion list is cell-list built (distance-filtered),
    /// false if the O(N^2) build stores every pair (N < nb_cell_list_min_atoms) and so cannot go stale
    bool repulsionListIsDistanceFiltered() const;

    /// Detect hydrogen bonds as native GFNFFHydrogenBond structs
    /// @param storage  Optional previous list (Claude Generated, Oct 2026): taken over, its entries are reused as
    ///                 the slots of the result in the parallel cell-list path (same result as without it)
    std::vector<GFNFFHydrogenBond> detectHydrogenBondsNative(const Vector& charges,
                                                             std::vector<GFNFFHydrogenBond>* storage = nullptr) const;

    /// Detect halogen bonds as native GFNFFHalogenBond structs
    std::vector<GFNFFHalogenBond> detectHalogenBondsNative(const Vector& charges) const;

    // Sep 2026 (docs/GFNFF_PERFORMANCE_LEVERS.md lever #1): cheap, EXACT pre-struct HB/XB
    // strength estimates, used by detectHydrogenBondsNative/detectHalogenBondsNative to skip
    // GFNFFHydrogenBond/GFNFFHalogenBond allocation for candidates whose |E| the energy kernel
    // (ff_workspace_gfnff.cpp calcHydrogenBonds/calcHalogenBonds) would compute as negligible.
    // Each reuses the exact same GFNFFParameters damping primitives as that kernel — this is a
    // reordering of the real formula, not an approximation.
    // ONLY case 1 HB (below) and XB are pruned this way. Case 2/3/4 HB are intentionally
    // NEVER pruned by |E_HB|: their acceptor B, when N/O, feeds bond_hb_data / hb_cn_H
    // (ff_workspace_gfnff.cpp computeHBCoordinationNumbers), a purely GEOMETRIC erf-based
    // count that rescales the donor-H BOND term (egbond_hb) and does not correlate with
    // |E_HB| — an earlier attempt at pruning case 2/4 by |E_HB| shifted the bond term by
    // ~0.18 kcal/mol on a 66-atom test system despite the HB term itself moving by <1e-8 Eh.
    // Case 1 has no such coupling: a case-1 H is by construction not bonded to either
    // flanking atom, so it can never match the bond_hb_data lookup key.
    double estimateHBStrengthCase1(int A, int H, int B,
                                    double basicity_A, double basicity_B,
                                    double acidity_A, double acidity_B,
                                    double q_H, double q_A, double q_B) const;
    double estimateXBStrength(int A, int X, int B,
                               double acidity_X, double q_X, double q_B) const;

    // Phase 4.2: GFN-FF pairwise non-bonded parameter generation (Claude Generated 2025)

    /**
     * @brief Get covalent radius for element
     * @param atomic_number Element atomic number
     * @return Covalent radius in Angstrom
     */
    double getCovalentRadius(int atomic_number) const;

    // GFN-FF parameter structures
    struct GFNFFBondParams {
        double force_constant;        // k_b in Fortran (energy scale)
        double equilibrium_distance;  // r₀ reference bond length
        double alpha;                 // α exponential decay parameter (was: anharmonic_factor)
        double rabshift;              // Claude Generated (Dec 2025): vbond(1) = gen%rabshift + shift
        double fqq;                   // Claude Generated (Jan 7, 2026): charge-dependent force constant factor

        // Claude Generated (Jan 18, 2026): Dynamic r0 calculation parameters
        // Reference: Fortran gfnff_rab.f90:147-153 - r0 recalculated at each Calculate()
        // Formula: r0 = (r0_base_i + cnfak_i*cn_i + r0_base_j + cnfak_j*cn_j + rabshift) * ff
        int z_i = 0, z_j = 0;           // Atomic numbers for parameter lookup
        double r0_base_i = 0.0;          // r0_gfnff[z_i-1] (Bohr)
        double r0_base_j = 0.0;          // r0_gfnff[z_j-1] (Bohr)
        double cnfak_i = 0.0;            // cnfak_gfnff[z_i-1]
        double cnfak_j = 0.0;            // cnfak_gfnff[z_j-1]
        double ff = 1.0;                 // EN-correction: 1 - k1*|ΔEN| - k2*ΔEN²
    };

    struct GFNFFAngleParams {
        double force_constant;     // k_ijk in Fortran
        double equilibrium_angle;  // θ₀ reference angle
        // Phase 1.3: Removed c0,c1,c2 Fourier coefficients (were dummy values)
        // GFN-FF uses simple angle bending, not Fourier expansion
    };

    /**
     * @brief GFN-FF torsion parameters
     *
     * Claude Generated (2025): Based on GFN-FF method (Spicher & Grimme 2020)
     *
     * Torsion potential: E = V/2 * [1 - cos(n*(φ - φ₀))] * D(r_ij, r_jk, r_kl)
     *
     * Scientific background:
     * - Describes rotation around central bond j-k in i-j-k-l sequence
     * - Periodicity n determines symmetry (1, 2, or 3)
     * - Barrier height V controls rotation difficulty
     * - Distance damping D couples stretching with rotation
     *
     * Reference: docs/theory/GFNFF_TORSION_THEORY.md
     */
    struct GFNFFTorsionParams {
        double barrier_height;     ///< V_n: Energy barrier in Hartree (Spicher & Grimme Eq. 8)
        int periodicity;            ///< n: Rotational symmetry (1, 2, or 3)
        double phase_shift;         ///< φ₀: Reference angle in radians
        bool is_improper;          ///< True for out-of-plane/improper torsions
        double fij_corrected;      ///< Central bond factor after all corrections (H-count, amide, alphaCO, CN, N-sat, hypervalent)
        double fkl_corrected;      ///< Outer atom factor after all corrections (N-reduction, hypervalent, CN)
        double fqq;                ///< Charge correction factor: 1 + |qa_j*qa_k| * qfacTOR
    };

    /**
     * @brief GFN-FF inversion/out-of-plane parameters
     *
     * Claude Generated (2025): Based on GFN-FF method (Spicher & Grimme 2020)
     *
     * Inversion potential: E = V * [cos(ω) - cos(ω₀)]² * D(r_ij, r_jk, r_jl)
     *
     * Scientific background:
     * - Describes out-of-plane bending for atom i relative to plane j-k-l
     * - Enforces planarity at sp² centers (aromatics, C=C, C=O)
     * - ω = out-of-plane angle ∈ [-π/2, +π/2]
     * - Double-well potential allows ±ω₀ equivalence
     *
     * Reference: docs/theory/GFNFF_INVERSION_THEORY.md
     */
    struct GFNFFInversionParams {
        double barrier_height;     ///< V: Energy barrier in kcal/mol
        double reference_angle;     ///< ω₀: Reference angle in radians (usually 0 for planar)
        int potential_type;        ///< 0: double-well [cos(ω)-cos(ω₀)]², 1: single-well [1-cos(ω)]
    };

    /**
     * @brief EEQ (Electronegativity Equalization) parameters
     *
     * Claude Generated (2025): Phase 3 EEQ charge calculation
     *
     * Parameters from gfnff_param.f90 (angewChem2020 parameter set)
     * Reference: S. Spicher, S. Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665-15673
     *
     * Scientific background:
     * - EEQ method solves linear system A·q = b for atomic charges
     * - chi: atomic electronegativity (controls charge distribution)
     * - gam: chemical hardness (resistance to charge transfer)
     * - alp: damping parameter for Coulomb interaction
     * - cnf: coordination number correction factor
     */
    struct EEQParameters {
        double chi;  ///< Electronegativity (angewChem2020)
        double gam;  ///< Chemical hardness (angewChem2020)
        double alp;  ///< Damping parameter (angewChem2020)
        double cnf;  ///< CN correction factor (angewChem2020)
        double xi_corr;  ///< Environment correction (topology-dependent, optional)
    };

    /**
     * @brief Get GFN-FF bond parameters for element pair
     * @param z1 Atomic number of first atom
     * @param z2 Atomic number of second atom
     * @param distance Current bond distance
     * @return GFN-FF bond parameters
     */
    /**
     * @brief Get GFN-FF bond parameters with full topology corrections (Phase 9)
     * @param atom1 First atom index
     * @param atom2 Second atom index
     * @param z1 Atomic number of first atom
     * @param z2 Atomic number of second atom
     * @param distance Current bond distance
     * @param topo Topology information (CN, hyb, charges, rings)
     * @return GFN-FF bond parameters with all corrections
     */
    GFNFFBondParams getGFNFFBondParameters(int atom1, int atom2, int z1, int z2,
                                            double distance, const TopologyInfo& topo) const;

    /// Q16 way 2 (Claude Generated, Dec 22, 2026): rev_anion_bond_factor "N:f,P:f" -> lambda[Z] = (f - 1)/(1.2896 - 1); throws on bad input
    static bool parseAnionBondFactor(const std::string& spec, double lambda[17]);

    /**
     * @brief Get EEQ parameters for an element
     *
     * Claude Generated (2025): Phase 3 EEQ implementation
     * Reference: gfnff_param.f90 (chi/gam/alp/cnf_angewChem2020)
     *
     * Returns EEQ parameters from angewChem2020 parameter set:
     * - chi: atomic electronegativity
     * - gam: chemical hardness
     * - alp: damping parameter for erf(γ*r)/r Coulomb interaction
     * - cnf: coordination number correction factor
     *
     * @param atomic_number Element atomic number (1-86)
     * @return EEQ parameters structure
     */
    EEQParameters getEEQParameters(int atomic_number) const;

    /**
     * @brief Get GFN-FF angle parameters for angle triplet
     * @param atom_i First atom index (needed for hybridization lookup)
     * @param atom_j Center atom index (determines equilibrium angle via hybridization)
     * @param atom_k Third atom index
     * @param current_angle Current angle in radians (used for geometry-dependent overrides)
     * @param coord_numbers Pre-computed coordination numbers for all atoms (Claude Generated February 2026)
     * @return GFN-FF angle parameters with topology-based equilibrium angles
     *
     * Claude Generated (Nov 2025): Phase 2 implementation uses topology-aware parameters
     * including charge-dependent corrections (fqq), coordination number scaling (fn),
     * element-specific corrections (f2), and small-angle corrections (fbsmall).
     *
     * Claude Generated (February 2026): Added coord_numbers parameter to eliminate
     * 2,614 redundant CN calculations (26 seconds → 0.01 seconds, 2600× speedup!)
     */
    GFNFFAngleParams getGFNFFAngleParameters(int atom_i, int atom_j, int atom_k,
                                              double current_angle, const TopologyInfo& topo_info,
                                              const Vector& coord_numbers) const;

    /**
     * @brief Get GFN-FF torsion parameters for atom quartet
     *
     * Claude Generated (2025): Topology-aware parameter assignment
     * Reference: external/gfnff/src/gfnff_ini2.f90 (torsion setup)
     *
     * Assigns torsion parameters based on:
     * - Hybridization of central atoms j and k
     * - Ring membership (strain corrections)
     * - Conjugation status (planarity preferences)
     *
     * @param z_i Atomic number of first atom
     * @param z_j Atomic number of second atom (central bond)
     * @param z_k Atomic number of third atom (central bond)
     * @param z_l Atomic number of fourth atom
     * @param hyb_j Hybridization of atom j (1=sp, 2=sp2, 3=sp3)
     * @param hyb_k Hybridization of atom k
     * @return GFN-FF torsion parameters
     */
    GFNFFTorsionParams getGFNFFTorsionParameters(int z_i, int z_j, int z_k, int z_l,
                                                  int hyb_j, int hyb_k,
                                                  double qa_j = 0.0, double qa_k = 0.0,
                                                  double cn_i = 2.0, double cn_l = 2.0,
                                                  bool in_ring = false, int ring_size = 0,
                                                  int i_atom_idx = -1, int j_atom_idx = -1,
                                                  int k_atom_idx = -1, int l_atom_idx = -1,
                                                  int bond_type = 1) const;

    /**
     * @brief Calculate dihedral angle for four atoms
     *
     * Claude Generated (2025): Standard computational chemistry formula
     * Reference: Allen & Tildesley "Computer Simulation of Liquids" (1987)
     *
     * Computes signed dihedral angle φ ∈ [-π, π] between planes i-j-k and j-k-l.
     * Uses atan2 for proper sign handling (crucial for gradient calculation).
     *
     * Physical interpretation:
     * - φ = 0°: cis/eclipsed (atoms i and l on same side)
     * - φ = 180°: trans/anti (atoms i and l on opposite sides)
     *
     * @param i Index of first atom
     * @param j Index of second atom
     * @param k Index of third atom
     * @param l Index of fourth atom
     * @return Dihedral angle in radians [-π, π]
     */
    double calculateDihedralAngle(int i, int j, int k, int l) const;

    /**
     * @brief Calculate damping function for torsion potential
     *
     * Claude Generated (2025): Distance-dependent damping
     * Reference: external/gfnff/src/gfnff_engrad.F90 (gfnffdampt function)
     *
     * Damping function couples bond stretching with torsional motion:
     * D(r) = 1 / [1 + exp(-α*(r/r₀ - 1))]
     *
     * Physical meaning:
     * - Stretched bonds → weaker torsion barrier (easier rotation)
     * - Compressed bonds → stronger torsion barrier
     *
     * @param z1 Atomic number of first atom
     * @param z2 Atomic number of second atom
     * @param r_squared Squared distance r² in Bohr²
     * @param damp Output: Damping value D(r)
     * @param damp_deriv Output: Derivative ∂D/∂r
     */
    void calculateTorsionDamping(int z1, int z2, double r_squared,
                                  double& damp, double& damp_deriv) const;

    // =================================================================================
    // INVERSION/OUT-OF-PLANE HELPER FUNCTIONS (Phase 1.2)
    // =================================================================================

    /**
     * @brief Calculate out-of-plane angle (omega) for atom i relative to plane j-k-l
     *
     * Claude Generated (2025): Inversion angle calculation
     * Reference: external/gfnff/src/gfnff_helpers.f90:427-448 (omega function)
     *
     * Computes ω ∈ [-π/2, +π/2] measuring deviation from planarity:
     *   ω = arcsin(n · v̂)
     * where:
     *   n = (r_ij × r_jk) / |r_ij × r_jk|  (normal to plane i-j-k)
     *   v = r_il  (vector from i to l)
     *
     * Physical interpretation:
     * - ω = 0: atom i in plane j-k-l (planar, typical for sp²)
     * - ω = ±π/2: atom i perpendicular to plane (pyramidal)
     *
     * @param i Index of central atom (out-of-plane)
     * @param j Index of first plane atom
     * @param k Index of second plane atom
     * @param l Index of third plane atom
     * @return Out-of-plane angle in radians [-π/2, π/2]
     */
    double calculateOutOfPlaneAngle(int i, int j, int k, int l) const;

    // =================================================================================
    // Advanced GFN-FF Parameter Generation (for future implementation)
    // =================================================================================

    /**
     * @brief Calculate coordination number derivatives for gradients
     * @param cn Coordination numbers
     * @param threshold Coordination number threshold (squared distance in Bohr²)
     * @return 3D tensor of CN derivatives (3 x natoms x natoms)
     */
    // Claude Generated (WP4, May 2026): returns CNDerivStore (pair-list + diag) instead of std::vector<SpMatrix>
    // Eliminates ~1000 ms triplet+setFromTriplets cost on mixture.xyz N=6200 (74 % of CN+EEQ phase per WP1).
    /// WP-D (May 2026): main implementation. When `cn_raw_in.size() == m_atomcount`
    /// the function skips the redundant N²-erf loop in step 1 and uses `cn_raw_in`
    /// directly for dlogdcn. Otherwise (empty vec) falls back to internal recompute.
    /// WP-D Stage C (May 2026): when `neighbors != nullptr`, the dcn step-3 loop iterates
    /// the pre-filtered neighbor list instead of the full N² triangle, eliminating O(N²)
    /// threshold checks. Pass nullptr to use the original N² fallback.
    CNDerivStore calculateCoordinationNumberDerivatives(const Vector& cn, const Vector& cn_raw_in,
                                                       double threshold = 1600.0,
                                                       CxxThreadPool* pool = nullptr,
                                                       int num_threads = 1,
                                                       const std::vector<std::vector<int>>* neighbors = nullptr) const;

    /// Backward-compat wrapper — legacy callers without cn_raw access.
    inline CNDerivStore calculateCoordinationNumberDerivatives(
        const Vector& cn, double threshold = 1600.0,
        CxxThreadPool* pool = nullptr, int num_threads = 1) const
    {
        return calculateCoordinationNumberDerivatives(cn, Vector{}, threshold, pool, num_threads);
    }

    /// WP-D Stage D (May 2026): fused CN + DCN in a single O(N²) pair pass.
    /// Eliminates the redundant geometry-read pass that calculateCoordinationNumberDerivatives
    /// performs after calculateGFNFFCNWithNeighbors. Only called when GFNFF_CN_DCN_FUSION is
    /// defined and gradient=true and cn_cutoff_bohr > 0 and !gpu_only and !reuse_cn.
    CNAndDerivResult computeCNAndDerivativesFused(
        double cn_cutoff_bohr,
        CxxThreadPool* pool,
        int num_threads) const;

    /**
     * @brief Determine hybridization states for all atoms
     * @return Vector of hybridization states (1=sp, 2=sp2, 3=sp3, 4=sp3d, 5=sp3d2)
     */
    /**
     * @brief Determine hybridization states (PHASE 2 OPTIMIZED)
     * @param adjacency_list Pre-computed bond connectivity (eliminates O(N²) loop)
     * @return Hybridization states (1=sp, 2=sp2, 3=sp3, etc.)
     */
    std::vector<int> determineHybridization(const std::vector<std::vector<int>>& adjacency_list) const;

    /**
     * @brief Detect pi-systems and conjugated fragments (PHASE 2 OPTIMIZED)
     * @param hyb Hybridization states
     * @param adjacency_list Pre-computed bond connectivity (eliminates O(N²) loop)
     * @param nb_full Full (unfiltered) neighbour list, for the N/S pi-veto below
     * @return Vector mapping atoms to pi-fragment IDs (0 = no pi-system)
     */
    std::vector<int> detectPiSystems(const std::vector<int>& hyb,
                                     const std::vector<std::vector<int>>& adjacency_list,
                                     const std::vector<std::vector<int>>& nb_full) const;

    /**
     * @brief Find smallest ring size for each atom and enumerate all rings
     * @param adjacency_list Pre-computed bond connectivity (eliminates O(N²) loop)
     * @param topo_info TopologyInfo to populate with rings and atom_to_rings
     * @return Vector of smallest ring sizes (0 = not in ring)
     *
     * Claude Generated (Feb 9, 2026): Also populates topo_info.rings and topo_info.atom_to_rings
     */
    std::vector<int> findSmallestRings(const std::vector<std::vector<int>>& adjacency_list,
                                       TopologyInfo& topo_info) const;

    /**
     * @brief Check if two atoms are in the same ring
     * @param i First atom index
     * @param j Second atom index
     * @param ring_size Output: size of the smallest ring they share (0 if not in same ring)
     * @return true if atoms are in the same ring
     *
     * Claude Generated (Feb 9, 2026): Rewritten to use pre-computed ring membership
     * instead of broken ad-hoc path-finding. O(1) lookup via atom_to_rings.
     */
    bool areAtomsInSameRing(int i, int j, int& ring_size) const;
    /**
     * @brief Ring-membership lookup on an EXPLICIT topology.
     *
     * Claude Generated (Jul 2026). The no-topology overload calls getCachedTopology(), which may
     * decide the geometry changed and REASSIGN m_cached_topology -- invalidating any reference a
     * caller still holds. generateBondsNative()/getGFNFFBondParameters() iterate over exactly such a
     * reference, so the re-fetch could pull the topology out from under them mid-loop (intermittent
     * segfault in areAtomsInSameRing, seen when a second GFN-FF instance is initialised in the same
     * process). Call sites that already have a TopologyInfo must use this overload.
     */
    bool areAtomsInSameRing(int i, int j, int& ring_size, const TopologyInfo& topo) const;

    /**
     * @brief Find smallest ring containing all four atoms of a torsion quartet
     * @param i First atom (terminal)
     * @param j Second atom (central bond)
     * @param k Third atom (central bond)
     * @param l Fourth atom (terminal)
     * @return Size of smallest ring containing all four atoms, or 0 if none
     *
     * Claude Generated (Feb 9, 2026): Equivalent to Fortran ringstors/rings4
     * Reference: gfnff_ini.f90:1846 (rings4 = ringstors(ii,jj,kk,ll,...))
     */
    int smallestRingContainingAll(int i, int j, int k, int l) const;
    /// Same, on an explicit topology (see areAtomsInSameRing overload).
    int smallestRingContainingAll(int i, int j, int k, int l, const TopologyInfo& topo) const;

    /**
     * @brief Find smallest ring containing all three atoms of an angle bend
     * @param i Center atom
     * @param j First neighbor
     * @param k Second neighbor
     * @return Size of smallest ring containing all three atoms, or 0 if none
     *
     * Claude Generated (Feb 11, 2026): Equivalent to Fortran ringsbend(i,j,k,...)
     * Reference: gfnff_ini2.f90:503-543
     */
    int smallestRingContainingBend(int i, int j, int k) const;

    /**
     * @brief Find largest ring containing all four atoms of a torsion quartet
     * @param i First atom (terminal)
     * @param j Second atom (central bond)
     * @param k Third atom (central bond)
     * @param l Fourth atom (terminal)
     * @return Size of largest ring containing all four atoms, or 0 if none
     *
     * Claude Generated (Feb 9, 2026): For Fortran ringl == rings4 check
     */
    int largestRingContainingAll(int i, int j, int k, int l) const;

    /**
     * @brief Calculate topology-dependent electronegativity corrections (dxi)
     *
     * Claude Generated (2025): Element-specific topology corrections for EEQ
     * Reference: gfnff_ini.f90:247-297 (dxicalc subroutine)
     *
     * Implements the missing dxi topology corrections that significantly
     * improve EEQ charge accuracy, especially for heteroatoms.
     *
     * dxi corrections include:
     * - Boron hydrogen-dependent corrections
     * - Carbene carbon corrections
     * - Oxygen nitro group and water corrections
     * - Group 6 (S, Se, etc.) overcoordination corrections
     * - Group 7 (Cl, Br, I) metal-dependent corrections
     *
     * @param atoms Atomic numbers
     * @param coordination_numbers Coordination numbers
     * @param neighbor_list Bond connectivity information
     * @param topo_info Topology information (pi-systems, etc.)
     * @return Vector of dxi corrections for each atom
     */
    Vector calculateDXI(const std::vector<int>& atoms,
                        const Vector& coordination_numbers,
                        const std::vector<std::vector<int>>& neighbor_list,
                        const TopologyInfo& topo_info) const;

    /**
     * @brief Calculate EEQ charges using extended electronegativity equalization
     * @param cn Coordination numbers
     * @param hyb Hybridization states
     * @param rings Ring information
     * @return Vector of EEQ charges
     */
    Vector calculateEEQCharges(const Vector& cn, const std::vector<int>& hyb, const std::vector<int>& rings) const;
    /// EEQ electrostatic energy for a charge set (fragment charge-assignment trial).
    double calculateEEQEnergy(const Vector& charges, const Vector& cn) const;

    /**
     * @brief Detect eta(η)-coordinated atoms (metal-alkene/alkyne/Cp side-on bonding)
     *
     * Claude Generated (July 2026). Faithful port of the Fortran etacoord logic
     * (external/gfnff/src/gfnff_ini2.f90:170-198). Sets itag[i] = -1 for genuine
     * η-coordinated carbons (only ati<=10, in practice C), -1 otherwise 0. Used by
     * the angle-bending feta metal correction so it fires ONLY for real η ligands
     * (metal-alkene/alkyne/cyclopentadienyl), NOT σ-bonded π ligands like CO.
     *
     * @param neighbor_lists Full bonded adjacency (== Fortran nbf, includes metals)
     * @return itag vector (size m_atomcount): -1 if η-coordinated, else 0
     */
    /// @param neighbor_lists nbf, the full list (getnb icase=1)
    /// @param nbm            the metal-filtered list (getnb icase=3) — the reference's
    ///                       nbm(20,i) is the SIZE OF THAT LIST, not "nbf minus metals"
    std::vector<int> computeEtaCoordination(const std::vector<std::vector<int>>& neighbor_lists,
                                            const std::vector<std::vector<int>>& nbm) const;

    /**
     * @brief Estimate per-atom "metallic character" mchar
     *
     * Claude Generated (July 2026). Port of external/gfnff/src/gfnff_ini.f90:243-250:
     *   mchar(i) = exp(-0.005 * en(Z_i)^8) * dum2 / (cn(i) + 1)
     * where dum2 = sum_j || d logCN_i / d R_j || over the GFN-FF logistic CN
     * (gfnff_cn.f90:gfnff_dlogcoord). Used only to gate the metal filter of the
     * metal-reduced neighbour list nbm (getnb icase=3: mchar > 0.25 => drop).
     *
     * The exp(-0.005*en^8) factor is extremely stiff (en=2.0 -> 0.28, en=3.0 -> ~0),
     * so it acts as a near-hard electronegativity switch around en ~ 2.4.
     *
     * NOTE: uses GFNFFParameters::en_gfnff (Fortran param%en), NOT the en_rab_gfnff table.
     *
     * @return mchar per atom (size m_atomcount)
     */
    std::vector<double> computeMetallicCharacter() const;

    /**
     * @brief Build the Fortran four-list neighbour set (nbf / topo%nb / nbm / nbdum)
     *
     * Claude Generated (July 2026). Port of external/gfnff/src/gfnff_ini2.f90:128-130
     * and 197-202. Fortran derives three lists from the same distance criterion and
     * then assigns hybridization from a per-atom mixture:
     *   nbf   (icase=1) full connectivity, no filtering
     *   nb_hc (icase=2) drops ALL bonds of highly-coordinated atoms
     *                   (hc_crit = 4 if group <= 2 - which includes every transition
     *                    metal, since periodic_group is negative for the d-block - else 6)
     *   nbm   (icase=3) drops metals (mchar > 0.25 or metal_type > 0) and heavy atoms
     *                   above their normal CN (nbf > normcn and Z > 10)
     *   nbdum          per-atom mixture: nbm for eta-coordinated atoms, else nbf
     *
     * Fills topo.nb_full / nb_hc / nb_nometal / metallic_character / itag. The mixture
     * is what Fortran finally stores as topo%nb (gfnff_ini2.f90:335).
     *
     * @param topo Topology to populate (nb_full etc. are overwritten)
     * @param[out] nbdum The per-atom eta-aware mixture (Fortran's final topo%nb)
     */
    void buildNeighborListSet(GFNFFTopology& topo, std::vector<std::vector<int>>& nbdum) const;

    /**
     * @brief CN of the nearest non-metal neighbour of an atom
     *
     * Claude Generated (July 2026). Port of gfnff_ini2.f90:431-450 (nn_nearest_noM).
     * Fortran calls this with topo%nb, i.e. the HC-filtered list nb_hc.
     *
     * @param ii Atom index
     * @param nb Neighbour list to search (pass nb_hc for Fortran parity)
     * @return CN of the closest non-metal neighbour, or 0 if there is none
     *
     * Nov 2026 (A4c): distances formed from m_geometry_bohr on the fly (the former dense N x N matrix had
     * no other reader; 240 MB at 5475 atoms). Same expression as the matrix entry, bitwise equal.
     */
    int nnNearestNoM(int ii, const std::vector<std::vector<int>>& nb) const;

    /**
     * @brief Fortran-faithful hybridization assignment
     *
     * Claude Generated (July 2026). Transcription of gfnff_ini2.f90:211-333, replacing
     * the geometry-first heuristic in determineHybridization(). Reads the four-list
     * neighbour set: nb20i from the nbdum mixture, nbdiff/nbmdiff from nbf vs nb_hc/nbm,
     * and indexes the NO2/B-N/N-SO2 and CO->sp rules into nb_hc (which is what Fortran's
     * topo%nb still holds at this point in the initialization).
     *
     * Also WRITES itag: sets +1 for carbenes and NO2 nitrogen (consumed by Hueckel/HB),
     * on top of the -1 eta tags already set by computeEtaCoordination().
     *
     * @param topo Topology holding nb_full / nb_hc / nb_nometal
     * @param nbdum The eta-aware per-atom mixture
     * @param itag In/out tag vector (-1 eta in, +1 carbene/NO2 out)
     * @param hyb_before_anion_rule If non-null and rev_anion_hyb_bond_keep is on: receives per atom the pre-rule hybridisation of a fired site, -1 elsewhere (Q15)
     * @return Hybridization per atom (0 none/octahedral, 1 sp, 2 sp2, 3 sp3, 5 hypervalent)
     */
    std::vector<int> determineHybridizationFortran(const GFNFFTopology& topo,
                                                   const std::vector<std::vector<int>>& nbdum,
                                                   std::vector<int>& itag,
                                                   std::vector<int>* hyb_before_anion_rule = nullptr) const;

    /**
     * @brief Calculate simplified π-bond orders for all atom pairs
     *
     * Claude Generated (January 10, 2026) - Phase 2C: π-bond order approximation
     *
     * Claude Generated (January 14, 2026) - Updated for Phase 1: Full Hückel implementation
     *
     * Two modes available (controlled by m_use_full_huckel):
     *
     * **Full Hückel mode (default, m_use_full_huckel=true)**:
     * Uses iterative self-consistent Hückel method from gfnff_ini.f90:928-1062.
     * - P-dependent off-diagonal coupling (prevents over-delocalization)
     * - Charge-dependent diagonal elements
     * - Fermi smearing at 4000K for biradical handling
     * - Exact π-bond orders from density matrix elements
     *
     * **Simplified mode (m_use_full_huckel=false)**:
     * Approximation based on hybridization and bond types:
     * - Single bonds (sp3-sp3): pbo = 0.0
     * - π bonds (sp2-sp2, sp2-sp): pbo = 0.5-1.0
     * - sp bonds (sp-sp): pbo = 1.5
     *
     * @param bond_list Vector of bonded atom pairs
     * @param hybridization Hybridization state per atom
     * @param pi_fragments Pi-system fragment IDs
     * @param charges EEQ atomic charges (needed for full Hückel)
     * @param geometry_bohr N×3 geometry matrix in Bohr (P2a: replaces distance matrix)
     * @return π-bond orders addressed by lin(i,j) (sparse table, Dec 2026; unwritten pairs read 0)
     */
    PiBondOrderTable calculatePiBondOrders(
        const std::vector<std::pair<int,int>>& bond_list,
        const std::vector<int>& hybridization,
        const std::vector<int>& pi_fragments,
        const std::vector<double>& charges = {},
        const Eigen::MatrixXd& geometry_bohr = Eigen::MatrixXd(),
        const std::vector<int>& pi_system_charge = {},
        const std::vector<int>& itag = {},
        std::vector<int>* pi_atoms_final = nullptr) const;

    // Advanced parameter structures (EEQParameters already defined above at line 298)
    // TopologyInfo now defined at line 51 (public section) for use in function signatures

    // =================================================================================
    // Two-Phase EEQ System Methods (Session 5, December 2025)
    // =================================================================================

    /**
     * @brief Calculate dxi (electronegativity) corrections
     *
     * Applies the full cascade logic from Fortran gfnff_ini.f90:361-403
     * with 30+ lines of element-specific, group-specific, and neighbor-dependent corrections.
     *
     * Corrections include:
     * - Boron: +nh*0.015 (hydrogen neighbors)
     * - Carbon: carbene (-0.15), free CO (+0.15)
     * - Oxygen: nitro (+0.05), water (-0.02), overcoordination (+nn*0.005)
     * - Group 6: overcoordination correction
     * - Group 7: polyvalent halogen corrections
     *
     * @param topo Topology information with neighbor lists and functional groups
     * @param qa_charges Topology charges from Phase 1
     * @return Electronegativity corrections per atom
     *
     * Reference: Fortran gfnff_ini.f90:361-403
     */
    Vector calculateDxi(const TopologyInfo& topo, const Vector& qa_charges) const;

    /**
     * @brief Calculate dalpha (polarizability) corrections
     *
     * Applies charge-dependent polarizability corrections:
     * alpeeq = (alp_base + ff * qa)^2
     *
     * where ff depends on element and group:
     * - C: +0.09, N: -0.21
     * - Group 6: -0.03, Group 7: +0.50
     * - Main-group metals: +0.3, Transition metals: -0.1
     *
     * @param qa_charges Topology charges from Phase 1
     * @return Polarizability corrections per atom (NOT yet squared)
     *
     * Reference: Fortran gfnff_ini.f90:694-707
     */
    Vector calculateDalpha(const Vector& qa_charges) const;

public:
    // =================================================================================
    // Energy Component Access (Claude Generated November 2025)
    // =================================================================================

    /**
     * @brief Get bond energy component
     * @return Bond stretching energy or 0 if not calculated
     */
    double BondEnergy() const;

    /**
     * @brief Get angle energy component
     * @return Angle bending energy or 0 if not calculated
     */
    double AngleEnergy() const;

    /**
     * @brief Get dihedral energy component
     * @return Dihedral torsion energy or 0 if not calculated
     */
    double DihedralEnergy() const;

    /**
     * @brief Get inversion energy component
     * @return Inversion/out-of-plane energy or 0 if not calculated
     */
    double InversionEnergy() const;
    double STorsEnergy() const;

    /**
     * @brief Get repulsion energy component
     * @return Core-core repulsion energy or 0 if not calculated
     */
    double RepulsionEnergy() const;
    double BondedRepulsionEnergy() const;
    double NonbondedRepulsionEnergy() const;

    /**
     * @brief Get dispersion energy component
     * @return Dispersion correction energy or 0 if not calculated
     */
    double DispersionEnergy() const;
    /// Claude Generated (Nov 2026, A3c): homogeneous long-range D4 tail (0 without a cell or with dispersion_tail false)
    double DispersionTailEnergy() const;

    // === Atomic virial (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1) ===
    /// Request Xi_ab = -dE/d(eps_ab) (Eh; affine strain of cell and atoms at fixed fractional coordinates) with every
    /// gradient call. Available for the periodic CPU path only: a cell with the Ewald Coulomb/EEQ (coulomb_ewald),
    /// no ensemble charge blend, no implicit solvent, no ATM; otherwise throws (initialised instance) or the first
    /// Calculation() does. Off by default: the kernels then run their non-virial instantiations.
    void setWantVirial(bool v);
    bool wantVirial() const { return m_want_virial; }
    /// Empty when the virial can be computed on this instance, else the reason (for callers that want to report it).
    std::string virialUnavailableReason() const;
    /// B1 (Nov 24, 2026, Claude Generated, ROCm parity): a GPU wrapper whose backend has no device virial (the ROCm
    /// periodic hybrid) names the reason here; virialUnavailableReason() then returns it, so setWantVirial(true)
    /// (compute_pressure, barostat) refuses at set-up. Kept in m_parameters: no new member, the plugin ABI is unchanged.
    void setBackendVirialUnavailable(const std::string& why) { m_parameters["_backend_virial_unavailable"] = why; }
    /// True when the last Calculation(true) produced the virial on the CPU workspace (false: not requested, no cell,
    /// energy-only call, or the GPU hybrid that evaluates the local terms elsewhere).
    bool virialValid() const;
    /// Xi (3x3, Eh) of the last gradient call; zero unless virialValid(). Pressure: P = (2 K + tr Xi) / (3 V).
    Eigen::Matrix3d virial() const;
    /// Per-term split of the same tensor (nullptr unless virialValid()).
    const FFVirialComponents* virialComponents() const;
    /// Volume of the orthorhombic cell in Bohr^3 (0 without a cell).
    double cellVolumeBohr3() const;

    /**
     * @brief Change the periodic cell of an initialised instance between two energy calls (barostat) - Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2)
     *
     * The caller scales the atom positions itself (SimpleMD: all positions by mu, then this call with the cell
     * scaled by mu; the next UpdateMolecule()/Calculation() sees both). Keeps consistent: m_unit_cell (A),
     * m_cell_bohr, the workspace cell, the Ewald sums of the workspace and of the EEQ solver (new lattice
     * and k vectors at the FIXED alpha, r_cut and k_max of m_ewald_params; n_max per axis follows L), the shared
     * Ewald geometry data (invalidated), the D4 generator cell, the D4 tail (reads the cell per call), and every
     * pair list / HB-XB detection (forced rebuild at the next Calculation(), see m_lists_rebuild_pending). The
     * topology, its charges and the EEQ warm-start history are kept. Every active cutoff is checked against the
     * new L_min/2 first; a violated check leaves the instance unchanged and throws std::runtime_error with the
     * cutoff name, its value and L_min/2 in Bohr.
     */
    void updateCell(const Eigen::Matrix3d& cell_angstrom);
    /**
     * @brief Freeze every evaluation radius at an absolute value before the cell starts to change - Claude Generated (Nov 2026, N2)
     *
     * The atomic virial (N1) is the strain derivative at fixed cutoff radii, so a barostat must not let the D4
     * evaluation radius follow L/2 (dispersionRadiiBohr() without a user cutoff). The frozen D4 radius is
     * min(current, nextafter(L_min/2 (1 + density_gain)^(-1/3))) so that the density may rise by density_gain
     * before the D4 radius alone would stop the run (the part beyond it is covered by the homogeneous tail, A3c);
     * repulsion (20), HB/XB search radii and the Ewald r_cut (m_ewald_params) are absolute already. Forces a pair
     * list rebuild (the stamped per-pair r_cut changes). Throws without a cell or before the set-up.
     */
    void freezeCutoffsForCellChanges(double density_gain = 0.15);
    /// N2: the largest active cutoff (Bohr) and its name: the cell must keep L_min > 2 x this value.
    std::pair<std::string, double> largestActiveCutoffBohr() const;

    /**
     * @brief Get Coulomb electrostatic energy component
     * @return Electrostatic energy or 0 if not calculated
     */
    double CoulombEnergy() const;

    /**
     * @brief Get D4 dispersion energy component
     * @return D4 dispersion energy or 0 if not calculated
     * Claude Generated (Jan 2, 2026): D4 dispersion energy accessor
     */
    double D4Energy() const;

    /**
     * @brief Get batm (bonded ATM) energy component
     * @return Batm energy or 0 if not calculated
     * Claude Generated (Jan 17, 2026): Batm energy accessor for 1,4-pairs
     */
    double BatmEnergy() const;
    /// rev-gfnff stage 1: over-coordination energy of the last calculation (0 unless enabled)
    double OverCoordEnergy() const { return m_frag_blend_valid ? m_frag_blend_comp.over_coord : (m_workspace ? m_workspace->energyComponents().over_coord : 0.0); }
    /// rev-gfnff stage 2 (Sep 2026): bond-hardness energy of the split-charge model
    double SqeHardnessEnergy() const { return m_frag_blend_valid ? m_frag_blend_comp.sqe_hardness : (m_workspace ? m_workspace->energyComponents().sqe_hardness : 0.0); }

    // Claude Generated (April 2026): PBC accessors for GPU path
    bool hasPBC() const { return m_has_pbc; }
    /// Claude Generated (Nov 2026, S0): copy of the Ewald parameters in force (alpha, r_cut, k_max in atomic units), as
    /// fixed by configurePeriodicEwald() and shared by the EEQ matrix and the Coulomb energy; all zero when the Ewald
    /// sum is inactive. For the GPU port (stage S3), so that host and device use the same parameters. Not to be
    /// confused with the private ewaldParameters(), which recomputes them from the options.
    curcuma::ewald::EwaldParameters activeEwaldParameters() const { return m_ewald_params; }
    Eigen::Matrix3d getUnitCellBohr() const {
        constexpr double ANG2BOHR = CurcumaUnit::Length::ANGSTROM_TO_BOHR;
        return m_unit_cell * ANG2BOHR;
    }

    /**
     * @brief Get hydrogen bond energy component
     * @return Hydrogen bond energy or 0 if not calculated
     * Claude Generated (Dec 2025): H-bond energy accessor via ForceField
     */
    double HydrogenBondEnergy() const;

    /**
     * @brief Get halogen bond energy component
     * @return Halogen bond energy or 0 if not calculated
     * Claude Generated (Dec 2025): X-bond energy accessor via ForceField
     */
    double HalogenBondEnergy() const;

    /**
     * @brief Get atm (three-body dispersion) energy component
     * @return ATM energy or 0 if not calculated
     * Claude Generated (Dec 2025): ATM energy accessor via ForceField
     */
    double ATMEnergy() const;
    /// Adjacent-H-bond cooperativity term (Nov 2026, rev-gfnff), Eh; 0 unless hb_coop_term is on. Claude Generated.
    /// With the frag_charge_model ensemble active these three return the energy-weighted blend over the
    /// charge variants (Nov 13, 2026, TODO #31 B); before, they showed the master placement only.
    double HBCoopEnergy() const { return m_frag_blend_valid ? m_frag_blend_comp.hbcoop : (m_workspace ? m_workspace->energyComponents().hbcoop : 0.0); }
    /// Charge-assisted H-bond term (Nov 2026, rev-gfnff, opt-in), Eh; 0 unless hb_qassist is on. Claude Generated.
    double HBQAssistEnergy() const { return m_frag_blend_valid ? m_frag_blend_comp.hbq : (m_workspace ? m_workspace->energyComponents().hbq : 0.0); }
    /// Ion-pair contact term (Nov 12, 2026, rev-gfnff, opt-in), Eh; 0 unless ion_q2_k != 0. Claude Generated.
    double IonQ2Energy() const { return m_frag_blend_valid ? m_frag_blend_comp.ionq2 : (m_workspace ? m_workspace->energyComponents().ionq2 : 0.0); }

    // =================================================================================
    // Per-Component Gradient Decomposition (Claude Generated February 2026)
    // =================================================================================

    /**
     * @brief Enable per-component gradient storage for validation
     * @param store true to activate component gradient accumulation
     *
     * When enabled, each energy term's gradient contribution is stored separately
     * in addition to the total gradient. Adds ~15% overhead due to matrix snapshots.
     * Only use for validation, not for production MD/optimization.
     */
    void setStoreGradientComponents(bool store);

    /// Per-component gradient getters (Bohr units, same as ForceField internal)
    Matrix GradientBond() const;
    Matrix GradientAngle() const;
    Matrix GradientTorsion() const;
    Matrix GradientRepulsion() const;
    Matrix GradientCoulomb() const;
    Matrix GradientDispersion() const;
    Matrix GradientHB() const;
    Matrix GradientXB() const;
    Matrix GradientBATM() const;
    Matrix GradientATM() const;   ///< ATM three-body dispersion gradient (Claude Generated Mar 2026)

    /// Claude Generated (Mar 2026): Expose dispersion CN chain-rule correction for diagnostics
    Matrix getDispCNCorrection() const;

    // =================================================================================
    // vbond Parameter Access for Verification (Claude Generated November 2025)
    // =================================================================================

    // =================================================================================
    // TWO-PHASE EEQ SYSTEM (Claude Generated November 2025, Session 5)
    // =================================================================================

    /**
     * @brief Calculate dxi (electronegativity) corrections for Phase 2
     *
     * dxi corrects electronegativity based on:
     * - Local environment (neighbor count, hybridization)
     * - Bonding context (pi-systems, heteroatom effects)
     * - Functional group classification
     *
     * Physical meaning: Electronegativity is NOT constant - it depends on
     * chemical context. Atoms in electron-withdrawing groups become more
     * electronegative.
     *
     * @param topo_info TopologyInfo with topology_charges and hybrid classifications
     * @return true if dxi corrections calculated
     *
     * Output written to: topo_info.dxi (corrections to chi in Hartree)
     */
    bool calculateDxi(TopologyInfo& topo_info) const;

    /**
     * @brief Calculate dalpha (polarizability) corrections for Phase 2
     *
     * dalpha corrects the damping parameter (alpha) based on:
     * - Atomic size changes (coordination-dependent)
     * - Electronic environment (hybridization, charge state)
     * - Pi-system participation
     *
     * Physical meaning: Polarizability (and hence Coulomb damping) adapts to
     * local electronic density. More polarizable atoms in electron-rich
     * environments use different damping.
     *
     * @param topo_info TopologyInfo with coordination numbers and charges
     * @return true if dalpha corrections calculated
     *
     * Output written to: topo_info.dalpha (corrections to alpha)
     */
    bool calculateDalpha(TopologyInfo& topo_info) const;

    /**
     * @brief Calculate charge-dependent alpha (alpeeq) for EEQ
     *
     * Claude Generated (January 2026)
     *
     * Computes charge-dependent alpha values used in EEQ matrix construction.
     * This implements the formula from Fortran gfnff_ini.f90:718-725:
     *
     *   alpeeq(i) = (alpha_base + ff*qa(i))²
     *
     * where ff is element-specific:
     *   - Carbon (Z=6): ff = 0.09
     *   - Nitrogen (Z=7): ff = -0.21
     *   - Group 6 (O,S,Se): ff = -0.03
     *   - Group 7 (Halogens): ff = 0.50
     *   - Main group metals: ff = 0.3
     *   - Transition metals: ff = -0.1
     *
     * Physical meaning: Charge state modifies atomic polarizability (Gaussian width).
     * Positive charges increase alpha (softer, more diffuse) for C/main-group metals,
     * negative charges increase alpha for N/halogens/transition metals.
     *
     * CRITICAL: This must be called AFTER topology_charges are computed,
     * and the resulting alpeeq values are used UNCHANGED in all subsequent
     * EEQ calculations (no iteration).
     *
     * Reference: Fortran gfnff_data_types.f90:128 - "atomic alpha for EEQ, squared"
     *
     * @param topo_info TopologyInfo with topology_charges (Phase 1 charges qa)
     * @return true if alpeeq calculated successfully
     *
     * Output written to: topo_info.alpeeq (squared alpha values)
     */
    bool calculateAlpeeq(TopologyInfo& topo_info) const;

    /**
     * @brief Get generated ForceField parameters
     *
     * Returns the full parameter set generated by the ForceField engine,
     * including bonds, angles, dihedrals, electrostatics, dispersion, etc.
     *
     * This is different from getParameters() which only returns the input JSON.
     *
     * @return JSON object containing all force field parameters
     * @return Empty JSON if ForceField is not initialized
     *
     * Claude Generated - December 27, 2025
     */
    /// JSON view of the native parameter set (bonds/angles/dihedrals/extra_dihedrals/inversions).
    json getForceFieldParameters() const {
        json out;
        out["bonds"] = getBondParameters();
        out["angles"] = getAngleParameters();
        json tors = getTorsionParameters();
        out["dihedrals"] = tors.value("primary", json::array());
        out["extra_dihedrals"] = tors.value("extra", json::array());
        out["inversions"] = getInversionParameters();
        return out;
    }

    /**
     * @brief Set external charges (for testing/validation)
     * @param charges Atomic partial charges to use instead of EEQ-calculated charges
     *
     * Claude Generated (December 2025): Testing utility for charge-dependent validation
     * Bypasses EEQ calculation and uses provided reference charges directly.
     * Call AFTER InitialiseMolecule() but BEFORE Calculation().
     * This method is intended for validation purposes to isolate energy calculation
     * errors from EEQ charge calculation errors.
     */
    void setCharges(const Vector& charges);

    /**
     * @brief Skip Phase-2 EEQ charge recalculation in Calculation()
     * Claude Generated (March 2026): Diagnostic for charge injection tests
     * When true, Calculation() uses whatever charges are currently set (via setCharges())
     * instead of recalculating from EEQ solver. Restore to false after diagnostic.
     */
    void setSkipEEQRecalc(bool skip) { m_skip_eeq_recalc = skip; }
    void setRepDiag(bool diag) { m_rep_diag = diag; }

    /**
     * @brief Get current bond parameters (for validation)
     *
     * Claude Generated (December 2025): Phase 3 - Parameter validation infrastructure
     * Returns the current bond parameters as JSON for systematic validation.
     * Used by Test 5 to compare generated parameters against XTB reference.
     *
     * @return JSON array of bond parameters with fields: i, j, distance, k, fc, etc.
     */
    json getBondParameters() const;

    /**
     * @brief Get current angle parameters (for validation)
     *
     * Claude Generated (December 2025): Phase 3 - Parameter validation infrastructure
     *
     * @return JSON array of angle parameters
     */
    json getAngleParameters() const;

    /**
     * @brief Get current torsion parameters (primary + extra) for validation
     *
     * Claude Generated (March 2026): Per-torsion diagnostic infrastructure
     * Returns JSON with "primary" (from m_dihedrals) and "extra" (from m_extra_dihedrals) arrays.
     *
     * @return JSON object with "primary" and "extra" arrays of torsion parameters
     */
    json getTorsionParameters() const;

    /**
     * @brief Get current inversion parameters for validation
     *
     * Claude Generated (March 2026): Per-torsion diagnostic infrastructure
     *
     * @return JSON array of inversion parameters including potential_type and omega0
     */
    json getInversionParameters() const;

private:
    // Molecular structure (formerly from QMInterface base class)
    int m_atomcount = 0; ///< Number of atoms
    /* Claude Generated (Jul 2026): how often this instance produced a non-finite gradient. The
     * per-term NaN scan is a diagnostic and a line search re-enters the same pathological geometry
     * up to max_line_search times, so one bad structure in a batch printed ~20 nine-line blocks.
     * The full scan is printed for the first occurrence and every 100th; verbosity >= 2 prints all. */
    int m_nan_gradient_reports = 0;
    GeoGradMatrix m_geometry; ///< Molecular geometry in Angström — WP-G: RowMajor
    GeoGradMatrix m_gradient; ///< Gradient in Hartree/Bohr — WP-G: RowMajor
    std::vector<int> m_atoms; ///< Atomic numbers (Z values)
    int m_charge = 0; ///< Total molecular charge
    int m_spin = 0; ///< Unpaired electrons (multiplicity - 1), as Molecule::Spin()

    // GFN-FF specific
    json m_parameters; ///< GFN-FF parameters
    std::shared_ptr<const GFNFFTables> m_tables = GFNFFTables::defaults(); ///< Claude Generated (Sep 2026): runtime parameter tables (defaults or -gfnff.param_file overrides)
    const GFNFFTables& T() const { return *m_tables; } ///< the tables this instance evaluates with
    RevSettings m_rev_settings;                 ///< rev-gfnff stage 1 (Sep 2026): kernel switches and per-atom data
    double m_rev_bo_form = 0.05, m_rev_bo_break = 0.02; ///< rev-gfnff react scan thresholds on the term weight
    bool m_rev_form_order = true;   ///< rev_form_switch == "order": the narrow bond order decides a formation (Sep 12, 2026)
    double m_rev_bo2_form = 0.1;    ///< formation threshold on the narrow bond order (rev_form_switch == "order")
    double m_rev_tr_begin = 0.02, m_rev_tr_end = 0.8, m_rev_tr_revert = 0.75;
    double m_rev_tr_prebreak = 0.5;    ///< stage 1b: a bond starts breaking below this coordinate (below the formation end: a formed bond sticks)
    double m_rev_bo13_form = 0.1;      ///< stage 1b: a 1,3 pair closes a ring once its bond order (E_over switch) exceeds this
    bool m_rev_bo13_ordinary_join = false; ///< stage 3a(ii) diagnostic: drop the special 1,3 window, join on the ordinary criterion
    bool m_rev_bo13_guard = false;         ///< 5j (Oct 2026): 1,3 pair forms only at rev_bo13_form_guard, reverts below rev_bo13_revert_guard (gfnff_method.cpp scan)
    double m_rev_bo13_form_guard = 0.7;    ///< 5j: formation threshold (bond order, bo2 switch) of a 1,3 pair with the guard on (0.7 = 1.31x the covalent sum)
    double m_rev_bo13_revert_guard = 0.5;  ///< 5j: a 1,3 formation still at s = 0 is undone below this order with the guard on (0.5 = 1.40x)
    bool m_rev_metal_form_guard = false;   ///< Nov 21, 2026 (docs/REV_GFNFF_PT_STORM.md): metal-end pairs form at rev_metal_form_order, revert below rev_metal_revert_order
    double m_rev_metal_form_order = 0.7;   ///< formation threshold (bo2 order) of a metal-end pair with the guard on (1.31x)
    double m_rev_metal_revert_order = 0.02; ///< a metal-pair formation still at s = 0 is undone below this order (1.74x)
    bool m_react_scan_suspended = false;   ///< diagnostic CURCUMA_REACT_FD: no react scan during the finite-difference loop
    int m_react_fd_done = 0;               ///< diagnostic CURCUMA_REACT_FD: checks done so far
    void reactTransitionFDCheck();         ///< diagnostic CURCUMA_REACT_FD (docs/REV_GFNFF_PT_STORM.md)
    bool m_rev_bo13_valence = true;        ///< 5j-b (Oct 2026, default on since Oct 23): a 1,3 pair may form only if free valence (nominal minus continuous orders of settled bonds) is available
    bool m_rev_bo13_valence_both = false;  ///< 5j-b: rev_bo13_valence_rule both (true) | any (false)
    double m_rev_bo13_valence_free = 0.5;  ///< 5j-b: free-valence threshold of the gate
    std::string m_rev_well_form = "mg3";    ///< stage 3a(iii): gauss | mg | erfmorse | mg2 | mg3 bond well (Sep 18, 2026; DEFAULT mg3 since Sep 22, 2026, was mg)
    std::string m_rev_share_form = "conserving"; ///< stage 3a(ii): delivered | conserving share formula (Sep 18, 2026; DEFAULT conserving since Sep 19, 2026)
    bool m_rev_share_donor_rule = true; ///< stage 3a(ii) conserving: a dative donor gets X_i >= 1 (Claude Generated, Sep 19, 2026)
    bool m_rev_budget_fix_h = true;    ///< stage 3a(ii): hydrogen keeps Val = 1 in the share budget (never hypervalent); Claude Generated Sep 15, 2026, DEFAULT ON since Sep 18, 2026
    bool m_rev_pair_validity = false;  ///< pair-validity gate (FABLE_BOND_STATE_2.md sec 2.1-rev); Claude Generated Sep 2026, DEFAULT OFF (gfnff_pair_validity.cpp)
    std::vector<Bond> m_rev_fading; ///< stage 1b: wells of broken bonds, kept in the bond list (weight w) until w < rev_bo_break
    bool m_rev_fading_well_weight = true; ///< 5c: weight fading wells by w and remove dropped ones from the slot list
    std::map<std::pair<int, int>, long> m_rev_cooldown; ///< stage 1b: demoted pair -> first scan call at which it may start a transition again
    int m_rev_demote_cooldown = 0;                      ///< stage 1b: scans a demoted pair has to wait
    // stage 1b multi-transition state (Sep 12, 2026): corner bond lists / EEQ inputs by mask
    /// soft mu q0 rule (Claude Generated, Sep 24, 2026; _log/MU_CUSP_STATUS.md): the candidate
    /// integer placements of the mu rule and their weights w_p = exp(mu.q0_p / tau) / Z. The
    /// energy is the weighted average sum_p w_p E_p over the placements' full SQE energies.
    struct RevQ0Blend {
        std::vector<Vector> q0;              ///< q0 of each placement (whole units)
        std::vector<double> w;               ///< weights, sum 1, descending
        Vector q0u;                          ///< the uniform charges the probe mu was evaluated at
        EEQSolver::ProbeGeometryTerms terms; ///< alpha / cnf / cutoff of the probe matrix
        double tau = 0.0;                    ///< Eh
    };
    /// Claude Generated (Dec 16, 2026, RWP8 Q10): what detectHydrogenBondsNative / detectHalogenBondsNative read from the
    /// caches (getCachedTopology, getCachedBondList), frozen for one stored corner of the react blend
    struct CornerHBTopology {
        TopologyInfo topo;
        std::vector<std::pair<int, int>> bonds;
    };
    struct CornerEEQ {
        Vector topology_charges;
        std::vector<int> hybridization;
        std::optional<EEQSolver::TopologyInput> topo;
        std::optional<Vector> alpeeq;
        // rev-gfnff stage 2 (Sep 2026): the corner's split-charge model. `q0` is the ONE
        // discrete decision left (docs/REV_GFNFF_STAGE2.md) and is frozen when the corner is
        // created, at s = 0, so no energy jump can come from it; `sqe_pairs` is the corner's
        // bond list (fading wells included) plus the pairs of the transitions in flight, the
        // bond order b of each pair being taken at the current geometry every step.
        Vector q0;
        std::vector<std::pair<int, int>> sqe_pairs;
        /// rev-gfnff P3 (Sep 23, 2026): the flat excess-electron hardness per pair of sqe_pairs
        /// (same order), a corner constant like q0. Empty = all zero.
        std::vector<double> sqe_kappa_x;
        /// P3 alternative "frac" (Sep 23, 2026): fractional-charge correction factor per pair
        /// of sqe_pairs (same order), a corner constant. Empty = all zero.
        std::vector<double> sqe_frac_c;
        /// P3 alternative "harris" (Sep 24, 2026): topological excess-electron count x per pair
        /// of sqe_pairs (same order), a corner constant. Empty = all zero.
        std::vector<double> sqe_harris_x;
        /// soft mu q0 rule (Sep 24, 2026, _log/MU_CUSP_STATUS.md): set only when q0 came from the
        /// geometry-dependent mu rule at THIS step (slot corner, no transition in flight) and more
        /// than one placement carries weight. Frozen corners leave it empty.
        std::shared_ptr<RevQ0Blend> q0_blend;
        /// Claude Generated (Dec 16, 2026, RWP8 Q10): the corner's topology and bond list as generated, for the
        /// H-bond / halogen-bond re-detection of a stored corner (react_corner_consistent or CURCUMA_REACT_Q10).
        /// Empty otherwise.
        std::shared_ptr<const CornerHBTopology> hb_topo;
    };
    bool m_rev_pending = false;                    ///< the next rebuild starts m_rev_pending_tr
    RevTransition m_rev_pending_tr;
    int m_rev_max_transitions = 4;                 ///< 2^k corners at most
    std::vector<std::vector<std::pair<int, int>>> m_rev_corner_bonds; ///< bond list of every corner (index = mask)
    std::vector<CornerEEQ> m_rev_corner_eeq;       ///< per-corner EEQ inputs for the per-step solve
    /// Claude Generated (Oct 18, 2026, test_cases/revgfnff_gradient_defects): the SLOT corner's EEQ inputs
    /// (Phase-1 charges, hybridisation, alpeeq, fragments), captured whenever the slot parameter set is
    /// generated. Read by prepareCNAndEEQ() under -gfnff.rev_react_eeq_sync in topology_mode react.
    std::optional<CornerEEQ> m_react_slot_eeq;
    /// Claude Generated (Dec 4, 2026, react on the GPU hybrid): prepareEEQParametersForGPU() of the slot, taken in
    /// syncReactSlotEEQ() when m_capture_slot_gpu_eeq is set (GPU wrapper with rev_gpu_react only)
    std::optional<EEQGPUParams> m_react_slot_gpu_eeq;
    bool m_capture_slot_gpu_eeq = false;
    bool m_rev_react_eeq_sync = true; ///< see m_react_slot_eeq; false = legacy (EEQ inputs from getCachedTopology())
    void syncReactSlotEEQ();          ///< capture m_react_slot_eeq (react mode only)
    std::vector<std::pair<int, int>> m_rev_base_bonds; ///< topology before the first transition of a set
    CornerEEQ m_rev_base_eeq;
    void loadParameterOverrides();                 ///< param_file / param_json tables + rev settings (ctor and setParameters)
    /// EEQ inputs of the currently cached topology. `corner_generation` picks the q0 rule of
    /// the design: true = round the current fragment charge sums (a corner created by a
    /// topology event), false = the initialisation rule (integer fragment charges of qfrag
    /// spread uniformly). Falls back to the initialisation rule when no charges exist yet.
    CornerEEQ captureCornerEEQ(bool corner_generation = true);
    bool prepareTransitionCorners(std::vector<GFNFFParameterSet>& out); ///< generate the new corners except the all-ones one
    /// Claude Generated (Nov 19, 2026): empty if a react parameter set (slot or stage-1b corner) is inside the domain of
    /// the GFN-FF parameter formulas (Phase-1 charges q > -1/qrepscal, every repulsion/bond/angle parameter finite),
    /// else the reason. A set outside it is not adopted (react-MD NaN, docs/REV_GFNFF_REACT_NAN_2026-11-19.md).
    std::string reactParameterSetDefect(const GFNFFParameterSet& p) const;
    void appendFadingWells(GFNFFParameterSet& params) const;
    bool removeOrphanFadingWells(); ///< 5c: regenerate the slot list when it carries a fading well the scan has dropped
    void installCornerPrepare();                   ///< per-corner EEQ solve callback into the workspace
    void dropTransitionCorners(int t, bool keep_new);
    void finishTransition(int t, bool keep_new, const char* why); ///< complete / revert / snap one transition (measured jump)
    void detectCornerHBXB(const CornerHBTopology& ct, std::vector<GFNFFHydrogenBond>& hb, std::vector<GFNFFHalogenBond>& xb); ///< Q10: HB/XB lists on a stored corner topology
    void refreshCornerHBXB(); ///< Q10 (Dec 16, 2026): react_corner_consistent, HB/XB lists of every stored corner on its own topology
    void snapTransition(int t, const char* why, std::vector<std::pair<int, int>>* next);
    std::map<int, double> m_rev_p_over, m_rev_valence;  ///< per-element overrides from the rev section of the tables
    /// Claude Generated (Nov 2026, coulomb_14_oo_scale): oxygen pairs (i < j) at bond-graph distance 3 (O-X-Y-O,
    /// shortest path over the neighbour lists); the class is a topology constant, rebuilt whenever the topology is.
    std::vector<std::pair<int, int>> coulomb14OOPairs(const std::vector<std::vector<int>>& neighbor_lists) const;
    // ---- rev-gfnff stage 2 (Claude Generated, Sep 2026): split-charge model ------------------
    bool m_rev_sqe = false;                     ///< rev_charge_model == "sqe"
    double m_rev_sqe_bmin = 1e-3;               ///< pairs below this bond order are rigid
    std::map<int, double> m_rev_sqe_kappa;      ///< Z -> kappa_Z (Eh); absent = 0
    int m_rev_sqe_kappa_form = 0;               ///< B2: EEQSolver::SqeKappaForm as an int
    double m_rev_sqe_kappa_exponent = 3.0;      ///< B2: n of the power form
    bool m_rev_sqe_q0_mu = true;                ///< B2: q0 localised by chemical potential (else uniform)
    double m_rev_sqe_q0_mu_tau = 1.0 / 627.5094740631; ///< soft mu rule temperature (Eh); 0 = hard rule
    bool m_rev_sqe_base_q0_keep = true; ///< react: base corner inherits the slot's q0 at a transition start (Sep 29, 2026)
    /// soft mu q0 rule, this step's slot-corner blend (null = single placement, nothing to add)
    std::shared_ptr<RevQ0Blend> m_rev_q0_blend;
    std::vector<Vector> m_rev_q0_blend_q;         ///< SQE charges of every placement
    std::vector<Vector> m_rev_q0_blend_p;         ///< split charges of every placement (pair order)
    std::vector<double> m_rev_q0_blend_e;         ///< model energy of every placement (Eh)
    std::vector<EEQSolver::SqePair> m_rev_q0_blend_pairs; ///< the slot corner's pair list
    int m_rev_q0_blend_ref = 0;                   ///< placement the workspace evaluated
    double m_rev_q0_blend_de = 0.0;               ///< sum_p w_p E_p - E_ref, added to the energy
    /// dE/dx of the blend on top of the reference placement's workspace gradient (Eh/Bohr)
    Matrix revSqeQ0BlendGradient() const;
    // ---- rev_charge_state_ref (Claude Generated, Nov 21, 2026): charge-state reference energy ----
    bool m_csr = false;                          ///< rev_charge_state_ref resolved (rev enabled)
    std::map<int, double> m_csr_anion;           ///< Z -> Eh per unit negative group charge
    std::map<int, double> m_csr_cation;          ///< Z -> Eh per unit positive group charge
    double m_csr_offset = 0.0;                   ///< offset of this instance's own charge state (last call, Eh)
    std::map<int, double> m_csr_feat;            ///< key sign*Z -> |Q| w (last call); sum_k feat_k c_k = m_csr_offset
    double m_csr_offset_total = 0.0;             ///< offset of the returned energy (ensemble: blended), Eh
    std::map<int, double> m_csr_feat_total;      ///< features of the returned energy (ensemble: blended)
    bool m_csr_have_prev = false;
    double m_csr_prev = 0.0;                     ///< offset of the previous call (react: change at an event)
    bool m_csr_warned_qfrag = false;
    /// built-in table of the first subset (fitted Nov 21, 2026), see the definition for the sources
    static void chargeStateRefTable(std::map<int, double>& anion, std::map<int, double>& cation);
    /// parses rev_charge_state_ref_values onto the table; throws on a malformed entry
    void parseChargeStateRefOverride(const std::string& spec);
    /// O = sum_g |Q_g| sum_h w_h c[sign, Z_h] of the current topology; fills m_csr_offset and m_csr_feat
    double chargeStateOffset();
public:
    /// rev_charge_state_ref acts on this system (a charged system or charge groups); GPU wrappers fall back then
    bool chargeStateRefActive() const { return m_csr && (m_charge != 0 || !m_user_groups.empty() || m_auto_charge_groups); }
    /// Claude Generated (Nov 29, 2026, GPU parity): the rev_charge_state_ref offset of this instance's current charge
    /// state (Eh), with the bookkeeping of calculationSingle() for constant topology (m_csr_offset_total, features);
    /// 0 when the switch is off. A topology constant without gradient: the GPU hybrid adds it to the device energy.
    double chargeStateRefHybridOffset();
    /// Claude Generated (Nov 29, 2026, GPU parity): rev_frag_soft_charge can act on this system (switch resolved, scope,
    /// no cell, not react, at least two constraint groups). The GPU wrappers then solve the Phase-2 EEQ on the host.
    bool fragSoftMayAct() const
    {
        return m_frag_soft && m_frag_soft_c0 > 0.0 && (m_frag_soft_all || m_charge != 0) && !m_cell_bohr.active
            && m_topology_mode != "react"
            && (m_eeq_topo_cache.has_value() ? m_eeq_topo_cache->nfrag : (m_cached_topology ? m_cached_topology->nfrag : 0)) >= 2;
    }
    /// Claude Generated (Nov 29, 2026, GPU parity): transfer energy sum t^2/(2c) of the last soft solve (Eh), 0 without contact
    double fragSoftTransferEnergy() const { return (m_frag_soft && !m_frag_soft_edges.empty()) ? m_frag_soft_de : 0.0; }
    /// Claude Generated (Nov 29, 2026, GPU parity): explicit gradient of that transfer energy (Eh/Bohr); empty without contact
    Matrix fragSoftTransferGradient() const { return (m_frag_soft && !m_frag_soft_edges.empty()) ? fragSoftGradient() : Matrix(); }
private:
    EEQPhase2Reg::Settings m_eeq_p2reg;   ///< eeq_phase2_reg (Dec 4, 2026), resolved in setupRevSettings()
    // ---- rev_frag_soft_charge (Claude Generated, Nov 20, 2026): soft fragment charge constraint ----
    bool m_frag_soft = false;             ///< rev_frag_soft_charge resolved (rev enabled, no cell, not react, not sqe)
    bool m_frag_soft_all = false;          ///< scope all (else charged systems only)
    bool m_frag_soft_heavy = true;         ///< pairs heavy: no H, no metal in the contact sum
    bool m_frag_soft_skip_single = false;  ///< rev_frag_soft_skip_single_atoms: no contact between two one-atom groups (Dec 5, 2026)
    /// rev_frag_soft_pairs heavy: does the pair (i, j) count in b_AB
    bool fragSoftPairCounts(int i, int j) const;
    double m_frag_soft_c0 = 1.0;           ///< conductance at full contact (e^2/Eh)
    double m_frag_soft_blo = 0.05, m_frag_soft_bhi = 0.5;
    struct FragSoftEdge { int a = -1, b = -1; double bsum = 0.0, c = 0.0, dcdb = 0.0; };
    std::vector<FragSoftEdge> m_frag_soft_edges; ///< active contacts of the last solve (fragments 0-based)
    std::vector<int> m_frag_soft_atom_frag;      ///< atom -> fragment (0-based) of the last solve
    std::vector<EEQSolver::FragSoftContact> m_frag_soft_contacts;   ///< contacts handed to the solver (Q48)
    Vector m_frag_soft_lambda;                   ///< fragment multipliers of the last soft solve (Eh/e)
    double m_frag_soft_de = 0.0;                 ///< transfer energy sum t^2/(2c) of the last solve (Eh)
    /// builds the contacts for the given constraint groups at the current geometry; true = at least one active
    bool buildFragSoftCoupling(const std::optional<EEQSolver::TopologyInput>& ti);
    /// after a soft solve: reads the multipliers, sets m_frag_soft_de; clears the solver hook
    void finishFragSoftSolve(bool solved);
    /// explicit geometry gradient of the transfer energy at fixed t (Eh/Bohr)
    Matrix fragSoftGradient() const;
    /// explicit geometry gradient of the SQE model energy at fixed (q, p): Coulomb pairs,
    /// the CN part of chi and the pair hardness (Eh/Bohr)
    Matrix revSqeModelGradient(const Vector& q, const Vector& p, const EEQSolver::ProbeGeometryTerms& terms) const;
    /// sum_k v_k dmu_k/dx for the probe mu_k = x_k(CN) - sum_j A_kj(r) q0u_j (Eh/Bohr)
    Matrix revSqeMuDerivative(const Vector& v, const Vector& q0u, const EEQSolver::ProbeGeometryTerms& terms) const;
    // ---- rev-gfnff P2/P3 (Claude Generated, Sep 23, 2026; _log/P2P3_STATUS.md) ---------------
    bool m_rev_sqe_phase1 = false;              ///< P2: Phase-1 qa solved with the SQE model
    bool m_rev_sqe_virtual = false;             ///< Phase-2 virtual pairs across bond-graph components of one constraint group (X2_SCOPE_STATUS.md)
    bool m_rev_sqe_group_pairs = false;         ///< Phase-2 split-charge pairs only inside one constraint group (SQE_INVARIANT_STATUS.md)
    bool m_rev_excess = false;                  ///< P3: excess-electron perception on
    double m_rev_excess_kappa = 100.0;          ///< P3: flat hardness per excess electron (Eh)
    bool m_rev_excess_frac = false;             ///< P3 alternative: rev_excess_mode == "frac"
    double m_rev_excess_frac_c = 0.9;           ///< P3 alternative: c of the fractional-charge correction
    bool m_rev_excess_harris = false;           ///< P3 alternative: rev_excess_mode == "harris" (_log/P2P3_HARRIS_STATUS.md)
    bool m_rev_excess_react_consistent = true;  ///< P3 repair: q0 + kappa_x consistent over react corners
    /// P3 repair (a): re-localise q0 on every perceived excess-electron pair of a corner
    void revLocaliseExcessQ0(CornerEEQ& ce, const TopologyInfo& topo) const;
    /// P3: per-bond excess electrons x_ij of a topology (see the PARAM rev_excess_electron).
    std::map<std::pair<int, int>, double> revExcessElectrons(const TopologyInfo& topo) const;
    bool m_rev_pi_excess = false;               ///< P3 pi* prototype (_log/PI_STAR_STATUS.md)
    double m_rev_bond_extend = 1.0;             ///< rev_excess_bond_extend: 2c-3e candidate bond threshold factor (1 = off)
    /// P3 pi* prototype: per-bond pi* excess electrons y_ij of a diatomic radical anion
    std::map<std::pair<int, int>, double> revPiExcessElectrons(const TopologyInfo& topo) const;
    /// sigma x_ij + pi* y_ij of one pair (0 if not perceived)
    double revExcessTotal(const TopologyInfo& topo, int i, int j) const;
    /// P2: re-solve topo.topology_charges with the split-charge model on the Phase-1 matrix and
    /// refresh alpeeq/dgam from them; also fills topo.rev_excess (P3). Runs at the end of every
    /// calculateTopologyInfoOnce() pass. No-op unless m_rev_sqe && (m_rev_sqe_phase1 || m_rev_excess).
    void revApplyPhase1Sqe(TopologyInfo& topo) const;
    /// P3: x_ij kappa_x for one pair of a topology (0 if not perceived)
    double revExcessKappa(const TopologyInfo& topo, int i, int j) const;
    /// P3 alternative "frac": min(x_ij, 1) c for one pair of a topology (0 if not perceived / flat mode)
    double revExcessFracC(const TopologyInfo& topo, int i, int j) const;
    /// P3 alternative "harris": x_ij for one pair of a topology (0 if not perceived / not harris mode)
    double revExcessHarrisX(const TopologyInfo& topo, int i, int j) const;
    double revSqeKappa(int Z) const { auto it = m_rev_sqe_kappa.find(Z); return it == m_rev_sqe_kappa.end() ? 0.0 : it->second; }
    /// the pair set of a corner: its bond graph + the fading wells + the pairs in transition
    std::vector<std::pair<int, int>> revSqePairs(const std::vector<std::vector<int>>& neighbor_lists) const;
    /// q0 of the initialisation (static / cold-start) rule for the integer fragment charges of
    /// qfrag. `uniform` spreads them flat; `mu` (B2, default) localises them on the extreme-
    /// chemical-potential atoms of the fragment, which is what gives kappa a lever at all.
    /// The mu variant needs the EEQ inputs of the corner the q0 belongs to.
    Vector revSqeQ0Fragments(const EEQSolver::TopologyInput& ti,
                             const Vector& topology_charges,
                             const std::vector<int>& hybridization,
                             const std::optional<Vector>& alpeeq,
                             std::shared_ptr<RevQ0Blend>* blend_out = nullptr) const;
    /// soft mu rule (Sep 24, 2026): the integer placements of the mu rule within 34 tau of the
    /// best one and their Boltzmann weights over sum_i e_i; returns the best placement's q0
    Vector revSqeQ0MuBlend(const Vector& q0u, const Vector& mu,
                           const EEQSolver::ProbeGeometryTerms& terms, const std::vector<double>& qf,
                           const std::vector<int>& count, const std::vector<int>& frag,
                           std::shared_ptr<RevQ0Blend>* blend_out) const;
    /// q0 of the corner-generation rule: rounded fragment sums of `q_now`, residual to the
    /// fragment with the lowest (highest) EEQ chemical potential when an electron (a hole) is left over
    Vector revSqeQ0Rounded(const CornerEEQ& ce, const Vector& q_now) const;
    /// the split-charge data of the SLOT corner (the expected topology): its pair set comes
    /// from the current cached topology, its q0 from the stored all-ones corner if a transition
    /// set exists (frozen at creation) and otherwise from the initialisation rule
    CornerEEQ revSlotCorner(const TopologyInfo& topo) const;
    /// solve the split-charge system of one corner and push its p values into the workspace slot
    Vector revSolveSplitCharges(const CornerEEQ& ce, const Vector& topology_charges,
                                const std::vector<int>& hybridization,
                                const std::optional<EEQSolver::TopologyInput>& topo,
                                const std::optional<Vector>& alpeeq,
                                CxxThreadPool* pool, int threads);
    void setupRevSettings();                    ///< fill m_rev_settings from PARAMs + tables (ctor) 
    void fillRevPerAtom();                      ///< per-atom rcov/fat/p/valence (after the atoms are known)
    double revValence(int Z) const;             ///< nominal sigma valence of an element
    bool revMetalPair(int i, int j) const;      ///< either atom is a metal (getMetalType != 0); rev_metal_form_guard
    double revOverP(int Z) const;               ///< over-coordination prefactor p_Z of an element (preset / rev section / rev_over_p)
    int m_threads = 1; ///< Claude Generated (WP1, May 2026): cached thread count, kept in sync with m_parameters["threads"]
    std::unique_ptr<CxxThreadPool> m_pool; ///< Shared worker pool (topology setup, EEQ, workspace kernels)
    bool m_record_hb_energies = false;   ///< setRecordHBondEnergies(); applied when the workspace is created
    std::function<void(bool)> m_hb_energy_set_record;                   ///< GPU source (setHBondEnergySource), empty = CPU
    std::function<std::vector<GFNFFHBondEnergy>()> m_hb_energy_source;  ///< GPU source: downloads the device values
    std::unique_ptr<FFWorkspace> m_workspace; ///< Claude Generated (Mar 2026): Unified workspace (replaces ForceField path)

    GeoGradMatrix m_geometry_bohr; ///< Geometry in Bohr (GFN-FF parameters are in Bohr) — WP-G: RowMajor

    // EEQ charge calculation (Dec 2025 - Phase 3: Extraction and delegation)
    std::unique_ptr<EEQSolver> m_eeq_solver; ///< Standalone EEQ solver (replaces embedded EEQ code)
    mutable bool m_eeq_solve_failed = false; ///< F-Q4: EEQ fell back to placeholder charges (fail-loud)

    // Hückel solver for π-bond orders (Jan 2026 - Phase 1: Full Hückel implementation)
    std::unique_ptr<HuckelSolver> m_huckel_solver; ///< Full iterative Hückel solver
    bool m_use_full_huckel = true; ///< Use full Hückel calculation (default: true, set to false for simplified approximation)

    // ATM three-body dispersion terms (extracted from D3/D4 - Claude Generated Jan 2025)

    // Claude Generated (Feb 15, 2026): D4ParameterGenerator kept alive for runtime dc6dcn computation
    // Reference: Fortran gfnff_gdisp0.f90:382-395 - dc6dcn needed for dispersion CN gradient
    mutable std::unique_ptr<D4ParameterGenerator> m_d4_generator;

    // Claude Generated (Mar 2026): ALPB solvation model
    // Reference: Fortran external/gfnff/src/gbsa/gbsa.f90
    // Initialized when solvent != "none", called in Calculation() after EEQ charges
    std::unique_ptr<ALPBSolvation> m_solvation;
    std::string m_solvent = "none";  ///< Solvent name ("none" = gas phase)
    std::string m_solvent_model_label = "ALPB";  ///< "ALPB" | "GBSA" for logging (WP5)

    /**
     * @brief HB/XB dynamic update support for MD simulations
     *
     * Claude Generated (February 2026): Reference geometry tracking for HB/XB list updates
     * Reference: Fortran gfnff_engrad.F90:246-260, gfnff_ini2.f90:715-717
     *
     * During MD simulations, HB/XB pairs can form or break as geometry changes.
     * This struct tracks the reference geometry and triggers list rebuilds when
     * per-atom RMSD exceeds 0.3 Bohr threshold.
     */
    struct HBReferenceGeometry {
        Eigen::MatrixXd reference_positions;  ///< Positions when lists were built (Bohr)
        int nhb_count = 0;    ///< Number of hydrogen bonds
        int nxb_count = 0;    ///< Number of halogen bonds
        bool needs_update = true;  ///< Force update on first call
    };

    /// Claude Generated (Dec 2026): factors of -gfnff.hb_basicity_scale by atomic number (1.0 = reference), parsed once.
    const std::vector<double>& hbBasicityScales() const;
    mutable std::vector<double> m_hb_bas_scale;
    mutable double m_hb_bas_conj_n = -1.0; ///< "Nconj" factor of hb_basicity_scale, < 0 = unset
    double hbBasicityFactor(int i, const std::vector<int>& pi_fragments, const std::vector<std::vector<int>>& neighbors) const;
    mutable std::optional<HBReferenceGeometry> m_hb_reference;  ///< HB/XB reference geometry tracker

    /**
     * @brief Check if HB/XB lists need updating based on geometry change
     *
     * Claude Generated (February 2026)
     * Reference: Fortran gfnff_ini2.f90:715-717
     *
     * Uses per-atom RMSD threshold of 0.3 Bohr to trigger list rebuild.
     * This matches Fortran behavior where lists are rebuilt when geometry
     * changes significantly during MD simulations.
     *
     * @param current_geometry Current geometry in Bohr
     * @return true if lists should be rebuilt
     */
    bool shouldUpdateHBXB(const Eigen::MatrixXd& current_geometry) const;

    // Geometry change detection for intelligent caching
    // WP-G (May 2026): aligned with m_geometry_bohr RowMajor type
    class GeometryChangeDetector {
    private:
        GeoGradMatrix m_last_geometry;
        double m_change_threshold = 1e-6;

    public:
        bool geometryChanged(const GeoGradMatrix& new_geometry) const {
            if (m_last_geometry.rows() != new_geometry.rows() ||
                m_last_geometry.cols() != new_geometry.cols()) {
                return true;
            }
            // Only invalidate cache if change exceeds threshold
            return (m_last_geometry - new_geometry).array().abs().maxCoeff() > m_change_threshold;
        }

        void updateGeometry(const GeoGradMatrix& new_geometry) {
            m_last_geometry = new_geometry;
        }

        void reset() {
            m_last_geometry = GeoGradMatrix();
        }
    };

    bool m_initialized; ///< Initialization status
    bool m_skip_eeq_recalc = false; ///< Skip Phase-2 EEQ recalculation (for charge injection diagnostic)
    bool m_rep_diag = false; ///< Dump repulsion alphanb diagnostic

    // Static-Mode (WP-S1): freeze CN/charges across MD steps to avoid recompute
    bool m_static_charges = false;          ///< If true, skip Phase-2 EEQ after first successful call
    bool m_static_cn = false;               ///< If true, skip CN/dcn/D4-weight recompute after first call
    bool m_static_state_captured = false;   ///< Becomes true once initial CN/charges have been captured
    bool m_static_device_handled = false;   ///< captureStaticCNFromDevice ran (captured or warned); the device wrapper stops asking

    // WP-S3 (May 2026): runtime state of the EEQ cutoff auto-detection
    bool m_eeq_cutoff_auto_active = false;  ///< true if applyEEQCutoffAutoIfRequested set 30 Bohr

    // WP-P1 (May 2026): cached after each prepareCNAndEEQ() call; consumed by MD diagnostics dump.
    mutable PrepTiming m_last_prep_timing{};
    bool m_force_phase_timing = false;  ///< If true, prepareCNAndEEQ collects per-phase timings even at verbosity < 2

    // WP-D (May 2026): cached raw CN from CNCalculator — reused by calculateCoordinationNumberDerivatives
    // to avoid recomputing the N²-erf loop in dcn step 1.
    mutable Vector m_last_cn_raw{};
    // WP-D Stage C (May 2026): symmetric CN neighbor list — reused by dcn to avoid N² pair scan.
    // Populated by prepareCNAndEEQ when cn_cutoff_bohr > 0; empty otherwise (→ N² fallback).
    mutable std::vector<std::vector<int>> m_last_cn_neighbors{};

    // Claude Generated (April 2026): Periodic Boundary Conditions
    bool m_has_pbc = false;                                              ///< PBC active flag
    Eigen::Matrix3d m_unit_cell = Eigen::Matrix3d::Identity();          ///< Unit cell (Angstrom, from Mol)
    /// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1): orthorhombic cell in Bohr, set by
    /// configurePeriodicCell() and handed to the FFWorkspace; inactive without a cell.
    PBCUtils::CellGeometry m_cell_bohr;  ///< Dec 2026 (triclinic stage 1): reduced engine cell, any shape

    double m_energy_total; ///< Total energy in Hartree
    Vector m_charges; ///< Atomic partial charges
    Eigen::Index m_bond_order_count = 0; ///< length of the zero vector BondOrders() returns (N(N-1)/2, set at init; Dec 2026)

    // Geometry change detector for intelligent caching
    mutable GeometryChangeDetector m_geometry_tracker;

    // Two-tier topology caching (March 2026)
    // Tier 1: Static topology (bonds, rings, hybridization) - only invalidates on large geometry change
    // Tier 2: Dynamic state (CN, distances) - invalidates on small geometry change
    mutable std::optional<TopologyInfo> m_cached_topology;
    mutable Eigen::MatrixXd m_last_topology_geometry;  // Geometry when topology was last calculated
    mutable Eigen::MatrixXd m_last_eeq_geometry;       // Geometry for which m_charges are currently valid
    mutable bool m_static_topology_valid = false;       // True if static topology is current
    mutable bool m_full_topology_recalculated = false;  // Set by getCachedTopology() on full update
    mutable std::optional<bool> m_external_topology_decision; ///< GPU displacement check result
    mutable std::optional<std::vector<std::pair<int,int>>> m_cached_bond_list;

    std::vector<std::pair<int,int>> m_forced_bonds; ///< External bonds merged with geometric detection
    std::vector<std::pair<int,int>> m_mol_bonds;    ///< the Mol's own bonds (react overwrites m_forced_bonds); seed of a react ensemble variant

    // Reused-topology invalidation (Claude Generated Sep 2026). m_ff_bond_graph is the
    // canonical bond graph of the topology the CURRENT interaction lists were built from
    // (recorded in generateGFNFFParameterSet); m_reuse_seen_bonds caches the perception of
    // the current geometry that is compared against it each energy call.
    std::vector<std::pair<int,int>> m_ff_bond_graph;
    std::vector<std::pair<int,int>> m_reuse_seen_bonds;
    Eigen::MatrixXd m_reuse_seen_geometry;
    bool m_reuse_topology_check = false; ///< PARAM reuse_topology_check (parsed in the ctor; false = trust the first frame)

public:
    /**
     * @brief The bond graph currently in use.
     *
     * Public so a caller can capture the graph once and hand it back through Mol::m_bonds
     * for later structures, pinning the topology WITHOUT pinning anything geometry
     * dependent. Claude Generated (July 2026).
     */
    const std::vector<std::pair<int,int>>& getCachedBondList() const;

private:
    // React topology mode state (Claude Generated Aug 2026). See docs/GFNFF_REACT_TOPOLOGY.md.
    std::vector<std::pair<int,int>> m_react_bonds; ///< Authoritative bond set (canonical i<j), owns m_forced_bonds in react mode
    Eigen::MatrixXd m_react_ref_geometry; ///< Geometry (Bohr) at the last hysteresis scan
    long m_react_calls = 0; ///< Energy calls since init (drives the scan cadence)
    int m_react_rebuild_count = 0; ///< Bonded-term rebuilds so far
    bool m_react_rebuilt = false; ///< One-shot flag consumed by the GPU/HIP wrappers
    double m_react_form_factor = 1.6; ///< Bond-formation threshold factor (optimistic)
    double m_react_break_factor = 2.6; ///< Bond-keeping threshold factor (conservative)
    int m_react_check_every = 5; ///< Scan every N energy calls (0 = displacement only)
    double m_react_check_disp = 0.25; ///< Scan when any atom moved more than this (Bohr)
    int m_react_refractory_scans = 10; ///< Scans a broken pair must wait before re-forming
    bool m_react_valence_cap = true; ///< Enforce the bond-order-aware valence cap on formation
    int m_react_exchange_scans = 20; ///< Max scans an atom may stay over nominal valence
    double m_react_slack_form_factor = 1.2; ///< Tighter formation radius for slack-consuming bonds
    std::map<int, int> m_react_overvalence_streak; ///< Atom -> consecutive over-valent scans
    std::map<std::pair<int, int>, int> m_react_refractory; ///< Pair -> remaining blocked scans
    bool m_react_owns_bonds = false; ///< react mode: m_forced_bonds is authoritative even when empty
    std::vector<int> m_react_bond_orders; ///< Parallel to m_react_bonds, see reactiveBondOrders()
    std::vector<ReactEvent> m_react_events; ///< Events since the last consumeReactEvents()

    /// Refresh m_react_bond_orders from the cached Hueckel pi orders (after a rebuild / init).
    void refreshReactBondOrders();
    /// rev-gfnff stage 3b (Claude Generated, Sep 2026): the CONTINUOUS bond order of a pair, the
    /// key of the bond-order-resolved well table (Bond::rev_order). See the definition for why
    /// this is the same expression as refreshReactBondOrders() without its rounding/threshold.
    double continuousBondOrder(int i, int j, const TopologyInfo& topo) const;

    /**
     * @brief React mode: O(N^2) hysteresis scan over all atom pairs; updates m_react_bonds.
     * An existing bond survives while r < break_factor*thr; a new pair becomes a bond
     * at r < form_factor*thr, with thr = (rcov_i+rcov_j)*fat_i*fat_j.
     * @return true if the bond set changed
     */
    bool detectReactiveBondChanges();

    // React scan neighbour list (stage R2, Claude Generated Dec 4, 2026; docs/REV_GFNFF_REACT_GPU.md section 8).
    // Only a non-bonded, non-fading pair needs a distance bound in the scan (bonds and fading wells are visited
    // explicitly): it can become a formation candidate only at r < f * thr_ij, f from reactScanReachFactor().
    // The list holds every pair with r < f * thr_ij + skin at its build geometry and is rebuilt once an atom moved
    // more than skin/2 since then, so it is a superset of the candidates at every scan; the visit order (i < j,
    // lexicographic) is the one of the O(N^2) loop, so the scan result is bit-identical.
    bool m_react_scan_nl = true;              ///< PARAM react_scan_neighbor_list (false = O(N^2) loop)
    double m_react_scan_skin = 2.0;           ///< PARAM react_scan_skin_bohr
    std::vector<std::pair<int, int>> m_react_nl_pairs; ///< sorted (i < j) candidate pairs of the last build
    Eigen::MatrixXd m_react_nl_ref_geometry;  ///< geometry (Bohr) of the last list build
    std::vector<int> m_react_nl_atoms;        ///< element list of the last build (a new molecule invalidates it)
    double m_react_nl_factor = -1.0;          ///< f of the last build (< 0: no build yet / unbounded)
    long m_react_nl_builds = 0;               ///< list builds so far (diagnostic)
    /// Largest r / thr at which a non-bonded, non-fading pair can pass the formation test of the scan, with a safety
    /// margin; < 0 when the switch parameters allow no bound (then the O(N^2) loop runs). Claude Generated (Dec 4, 2026).
    double reactScanReachFactor() const;
    /// Rebuild m_react_nl_pairs when needed; false = the list cannot be used for this scan. Claude Generated (Dec 4, 2026).
    bool updateReactScanNeighborList(const std::vector<double>& rcov, const std::vector<double>& fat_val);

    /**
     * @brief React mode: regenerate ALL bonded terms, the repulsion partition, Coulomb
     * parameters and HB/XB lists from the current m_react_bonds; push into both engines.
     * @return true on success
     */
    bool rebuildReactiveTopology();

    // Topology caching mode: "constant" (derive once, never again -- default) or "auto" (two-tier
    // caching, full re-derivation once an atom moved > 0.5 Bohr). See the PARAM help above.
    std::string m_topology_mode = "constant";

    // Claude Generated (March 2026): Topology persistence in param.json
    bool m_cache_topology = true;   ///< Cache Phase-1 EEQ topology in param.json (opt-out)
    /// Claude Generated (Oct 2026): per-chunk buffers of generateRepulsionPairsNative() kept between MD rebuilds (only
    /// when the caller passes reuse storage): no 70 MB free + page-faulting re-allocation per refresh at 6200 atoms.
    mutable std::vector<std::vector<GFNFFRepulsion>> m_rep_part_cache;
    bool m_skip_host_rep_workspace = false;  ///< Oct 2026: GPU wrapper owns the repulsion lists (setSkipHostRepulsionWorkspaceUpdate)
    bool m_skip_host_hb_workspace = false;  ///< Oct 2026: GPU wrapper owns the HB/XB lists (setSkipHostHBWorkspaceUpdate)
    bool m_skip_host_rep_pairs = false;   ///< Oct 2026: the GPU wrapper builds the non-bonded repulsion list
    bool m_skip_host_disp_pairs = false;  ///< WP-A: GPU builds D4 pairs; skip host O(N^2) loop
    bool m_implicit_coulomb_pairs = false; ///< GPU enumerates Coulomb pairs; skip host list
    bool m_print_timing = true;     ///< Print init timing summary at verbosity >= 1
    bool m_dispersion_tail = true;  ///< Nov 2026 (A3c): PARAM dispersion_tail (periodic cell only)
    bool m_pressure_lrc = true;     ///< Nov 2026 (V-LRC): PARAM pressure_lrc (virial component tail_lrc)
    bool m_pressure_hb_crossing = true;     ///< Nov 2026 (HB-X): PARAM pressure_hb_crossing (virial hb_crossing/xb_crossing)
    double m_pressure_crossing_shell = 0.03; ///< Nov 2026 (HB-X): PARAM pressure_crossing_shell (relative shell width)
    bool m_want_virial = false;     ///< Nov 2026 (N1): atomic virial requested (setWantVirial)
    GFNFFCutoffs m_cutoffs;  ///< Dec 2026 (LG0a): see cutoffs(); refreshed by refreshCutoffs()
    /// Claude Generated (Dec 2026, LG0a): re-read m_cutoffs from m_parameters and hand the EEQ cutoff to the solver
    void refreshCutoffs();
    bool m_cutoffs_frozen = false;  ///< Nov 2026 (N2): dispersionRadiiBohr() returns m_frozen_d4 (freezeCutoffsForCellChanges)
    D4RadiiBohr m_frozen_d4;        ///< Nov 2026 (N2): the frozen D4 radii
    bool m_lists_rebuild_pending = false;  ///< Nov 2026 (N2): rebuild every pair list and the HB/XB lists at the next Calculation() (set by updateCell / freeze, cleared in calculationSingle)
    int m_cell_update_count = 0;    ///< Nov 2026 (N2): number of updateCell() calls (diagnostic, tests)
    bool m_atm_enabled_for_virial_check() const;  ///< N1: dispersion_atm read for virialUnavailableReason()
    bool m_coulomb_ewald = true;    ///< Nov 2026 (B2/B3): PARAM coulomb_ewald (periodic cell only; default true since B3)
    bool m_gpu_periodic = false;    ///< Nov 2026 (S1): PARAM gpu_periodic (CUDA GFN-FF with a cell, opt-in; ABI version 2)
    curcuma::ewald::EwaldParameters m_ewald_params;  ///< Nov 2026 (B3): parameters shared by the EEQ matrix and the Coulomb energy, set in configurePeriodicEwald()
    int m_eeq_ewald_dense_max = 1000;  ///< Nov 2026 (B3): PARAM eeq_ewald_dense_max_atoms
    double m_ewald_tolerance = 1e-8;  ///< Nov 2026 (B2): PARAM ewald_tolerance
    double m_ewald_r_cut = 0.0;       ///< Nov 2026 (B2): PARAM ewald_r_cut, 0 = automatic
    bool m_pme = false;               ///< Dec 2026: PARAM pme
    bool m_dev_cell_general = false;  ///< Dec 2026 (triclinic stage 1): PARAM dev_cell_general
    bool m_dev_cell_reduce = true;    ///< Dec 2026 (triclinic stage 1): PARAM dev_cell_reduce
    double m_pme_spacing = 1.0;       ///< Dec 2026: PARAM pme_spacing (Bohr)
    int m_pme_order = 6;              ///< Dec 2026: PARAM pme_order
    std::shared_ptr<curcuma::ewald::PmeHostOps> m_pme_host;  ///< Dec 19, 2026: host PME of this instance (null without pme); shared with the EEQ solver and the workspace
    double m_ewald_alpha = 0.0;       ///< Nov 2026 (B2): PARAM ewald_alpha, 0 = from the tolerance
    double m_ewald_kernel_cache_mb = 1024.0;  ///< Nov 2026 (P1): PARAM ewald_kernel_cache_mb
    std::shared_ptr<curcuma::ewald::EwaldGeometryCache> m_ewald_cache;  ///< Nov 2026 (P1): geometry data shared by the EEQ solver and the workspace

    // Claude Generated (April 2026): Timing for consolidated summary
    double m_param_gen_time_ms = 0.0;       ///< Parameter generation time (generateGFNFFParameterSet) for summary
    mutable double m_topology_time_ms = 0.0; ///< Topology generation time (calculateTopologyInfo) for summary (mutable: set in const method)

    // Claude Generated (May 2026): Profiling report for verbosity-2 param-gen breakdown.
    // mutable so calculateTopologyInfo() (const) can populate sub-phase timings.
    mutable GFNFFParamGenReport m_param_gen_report;

    // Check if geometry change warrants full topology recalculation (vs just dynamic state)
    bool needsFullTopologyUpdate(const Eigen::MatrixXd& geometry_bohr) const;

    // Dynamic state update for Tier 2 caching
    void updateDynamicState(TopologyInfo& topo) const;

    // Claude Generated (March 2026): Heap-stored parameter copy for external consumers.
    // Set in initializeForceField(), consumed once via consumeCachedParameterSet().
    std::unique_ptr<GFNFFParameterSet> m_cached_parameter_set;
    bool m_keep_full_parameter_set = false; ///< GPU wrappers need the full pair lists; CPU keeps bonded terms only
    std::unique_ptr<GFNFFParameterSet> makeParameterSetCache(const GFNFFParameterSet& p) const;
    // EEQ Phase-2 topology input, rebuilt only when the topology changes (B3, Sep 2026)
    std::optional<EEQSolver::TopologyInput> m_eeq_topo_cache;
    unsigned m_eeq_topo_cache_version = 0;
    mutable unsigned m_topology_version = 0; ///< bumped whenever m_cached_topology is (re)assigned (also from const getCachedTopology)

    // Claude Generated (March 2026): Last re-detected HB/XB lists from updateHBXBIfNeeded()
    std::vector<GFNFFHydrogenBond> m_last_hbonds;
    std::vector<GFNFFHalogenBond> m_last_xbonds;
    bool m_hbxb_updated = false;  ///< True if updateHBXBIfNeeded() ran since last check
    bool m_hbxb_fresh = false;    ///< True if HB/XB lists were freshly built during init and geometry is unchanged
    long m_hbxb_update_calls = 0; ///< Task #11: call counter for hb_update_force_every periodic rebuild

    // Claude Generated (Sep 2026): Last rebuilt repulsion pair lists from
    // updateNonbondedRepulsionIfNeeded() — see gfnff_method.cpp and the declaration above.
    std::vector<GFNFFRepulsion> m_last_bonded_reps;
    std::vector<GFNFFRepulsion> m_last_nonbonded_reps;
    bool m_nb_rep_updated = false;    ///< True if updateNonbondedRepulsionIfNeeded() rebuilt the lists since last check
    long m_nb_rep_update_calls = 0;   ///< Call counter for nonbonded_rebuild_every periodic rebuild

    // Claude Generated (Sep 2026): D4 pair-list skin tracking (updateDispersionPairsIfNeeded()).
    Eigen::MatrixXd m_disp_list_ref_geometry; ///< Geometry (Bohr) the current D4 pair list was built at
    bool m_disp_pairs_updated = false;         ///< True if the D4 list was rebuilt since last check
    long m_disp_update_calls = 0;              ///< Call counter for the zero-skin step-count fallback
    long m_disp_rebuild_count = 0;             ///< Number of displacement-triggered rebuilds (diagnostic)

    // Claude Generated (Sep 2026): explicit Coulomb list refresh (updateCoulombPairsIfNeeded()).
    bool m_coul_pairs_updated = false;         ///< True if the Coulomb list was rebuilt since last check
    Eigen::MatrixXd m_coul_list_ref_geometry;  ///< Geometry (Bohr) the explicit Coulomb list was built at
    Eigen::MatrixXd m_rep_list_ref_geometry;   ///< Geometry (Bohr) the repulsion list was built at (skin mode)
    long m_rep_rebuild_count = 0;              ///< Number of repulsion-list rebuilds (diagnostic)
    long m_coul_update_calls = 0;              ///< Call counter for nonbonded_rebuild_every

    // Claude Generated (March 2026): State from last prepareCNAndEEQ() call
    Vector m_last_cn;    ///< Coordination numbers
    Vector m_last_cnf;   ///< CN-dependent EEQ factors per atom
    bool m_gpu_path_preallocated = false; ///< True after preAllocateForGPUPath()

    /// Use the Fortran-faithful hybridization (determineHybridizationFortran) instead of
    /// the legacy geometry-first heuristic. Set false to fall back to the pre-Jul-2026
    /// behaviour for bisection. Claude Generated (Jul 2026).
    bool m_use_fortran_hyb = true;

    /// Topology charges (Fortran topo%qa) fed back into the getnb bond-radius shrink
    /// (`rtmp -= qa*fq`, gfnff_ini2.f90:122). Empty on the first pass, which is exactly
    /// Fortran's pass 1 (gfnff_ini.f90:258 sets qa=0 before the q-loop). Filled by the
    /// second q-loop pass. Claude Generated (Jul 2026).
    mutable std::vector<double> m_bond_qa;
    // q-loop pass-2 carry-over of the fragmentation. The reference gates its whole fragment
    // block on `if (topo%nfrag <= 1)` (gfnff_ini.f90:467), so the second pass KEEPS the
    // fragmentation and qfrag found in pass 1 even when the charge-shrunk radii have since
    // merged two fragments into one. Empty nfrag (0) means "detect normally".
    mutable int m_frag_carry_nfrag = 0;
    mutable std::vector<int> m_frag_carry_list;
    mutable std::vector<double> m_frag_carry_qfrag;

    // ===== frag_charge_model ensemble (Claude Generated, Sep 24, 2026) =====
    // See docs/FRAG_CHARGE_MODEL.md, FRAG_CHARGE_STATUS.md section 1. A charge VARIANT is a complete GFNFF instance whose
    // EEQ fragment groups and integer group charges are fixed by m_frag_override; the master
    // blends the variants' energies/gradients: E = sum_c W_c sum_p omega_cp E_cp.
    struct FragOverride {
        bool active = false;
        int nfrag = 0;
        std::vector<int> fraglist;   // 1-based group id per atom
        std::vector<double> qfrag;   // integer charge per group
    };
    mutable FragOverride m_frag_override;      // mutable: set from the const topology build for user charge groups

    /// Claude Generated (Oct 2026): user-defined EEQ charge groups (-gfnff.charge_groups), 0-based atoms + group charge
    struct UserChargeGroup {
        std::vector<int> atoms;
        double charge = 0.0;
    };
    mutable std::vector<UserChargeGroup> m_user_groups;
    /// Claude Generated (Oct 2026): file key "rest": "per_fragment" (default "single"): every topological fragment is either
    /// fully covered by groups or fully uncovered; each uncovered fragment becomes its own group with charge 0 (solvated systems)
    bool m_user_groups_rest_per_fragment = false;
    void loadUserChargeGroups();      ///< parse the JSON file named by charge_groups (constructor)
    void setupVBDiabat();   ///< rev_vb_diabat: resolve c/nu/x and fix the bond membership (InitialiseMolecule, Dec 5, 2026)
    void applyVBDiabatGroups(const std::vector<std::vector<int>>& nb) const; ///< rev_vb_diabat: fragments + charge into m_frag_override
    /// rev_vb_contact_rep (R2, Dec 5, 2026): E = D_Z exp(-(r - r_Z)/rho) of the pair (methyl C, charged partner); adds
    /// dE/dx (Eh/Bohr) into *grad when given
    double vbContactRepulsion(GeoGradMatrix* grad) const;
    /// rev_vb_diabat / rev_vb_evb: the atoms c, nu, x from rev_vb_atoms or the geometry rule (Claude Generated, Dec 6, 2026)
    void resolveVBAtoms(int& c, int& nu, int& x) const;
    /// rev_vb_evb (Claude Generated, Dec 6, 2026, RWP-Q Q2b stage 2): build the two diabat instances A and B
    void vbEvbBuild();
    /// rev_vb_evb: E = lower eigenvalue of the 2x2 EVB matrix, gradient c_A^2 g_A + c_B^2 g_B + 2 c_A c_B dH12/dx
    double vbEvbCalculation(bool gradient);
    void applyUserChargeGroups(int nfrag_topological, const std::vector<int>* topo_fraglist = nullptr) const; ///< turn the groups into m_frag_override (Phase 10 of the topology)
    /// Claude Generated (Oct 2026): rest per_fragment: check coverage, add one neutral group per uncovered fragment, check the charge sum; "" = ok
    std::string completeChargeGroupsPerFragment(const std::vector<int>& topo_fraglist, std::vector<int>& fraglist,
                                                std::vector<double>& qfrag, int& n_rest) const;
    /**
     * @brief Onium centres for -gfnff.charge_groups auto (0-based atom indices, ascending)
     *
     * Claude Generated (Oct 2026). N with exactly 4 or O with exactly 3 partners in nb_full, accepted when
     * (a) closed shell, (b) no metal partner, (c) no over-coordinated partner, (d) cationic fragment.
     * valence_only (charge_groups ionpairs): (a)-(c) only, any number of fragments.
     * Origin: the onium rule of rev-gfnff (FFWorkspace::prepareConservingShare, Oct 17, 2026).
     */
    std::vector<int> perceiveOniumCentres(const TopologyInfo& topo_info, int nfrag_topological, bool valence_only = false) const;
    void buildAutoChargeGroups(const TopologyInfo& topo_info, int nfrag_topological) const; ///< auto mode: centres -> m_user_groups -> applyUserChargeGroups
    bool m_auto_charge_groups = false;          ///< charge_groups == "auto"
    /**
     * @brief -gfnff.charge_groups ionpairs: formal charges on the whole fragments of a neutral ion pair (EXPERIMENTAL)
     *
     * Claude Generated (Oct 2026). Q = 0, closed shell, nfrag >= 2: cation fragments = fragments with onium centres
     * (perceiveOniumCentres valence_only; with ionpair_aromatic also 7-pi C/N rings), +ionpair_charge per centre; anion
     * fragments = fragments without a centre whose NEUTRAL electron count is odd, exactly n_plus of them, -ionpair_charge
     * each; even-count fragments stay neutral; any other count: no effect (warning). Reads the final topology of the
     * reference q-loop, writes one group per fragment into m_user_groups; calculateTopologyInfo rebuilds the topology
     * with them (applyUserChargeGroups in Phase 10 of pass 1). Once per instance.
     */
    void buildIonPairChargeGroups(const TopologyInfo& topo_info, int nfrag_topological, const std::vector<int>& topo_fraglist) const;
    bool m_ionpair_groups = false;              ///< charge_groups == "ionpairs"
    double m_ionpair_charge = 1.0;              ///< ionpair_charge (charge per onium centre)
    bool m_ionpair_aromatic = false;            ///< ionpair_aromatic (aromatic cation rings as centres)
    mutable bool m_ionpair_done = false;        ///< ionpairs perception ran (once per instance)
    /**
     * @brief -gfnff.charge_groups metal_ions: an alkali / alkaline-earth cation keeps its formal charge (EXPERIMENTAL)
     *
     * Claude Generated (Nov 2026, docs/REV_GFNFF_ANION_HB.md section 6). GFN-FF bonds M+ to its ligands (CHB6: Li+/K+
     * with H2O or benzene are ONE fragment) and the free EEQ then moves 0.36-0.60 e from the ligand onto the metal
     * (r2SCAN-3c Hirshfeld 0.12-0.22 e for M+...OH2, CHELPG 0.01-0.02 e), which costs -55 to -85 kcal/mol of spurious
     * Coulomb energy (TODO #3: the EEQ over-rewards delocalisation). The rule gives every group-1 / group-2 metal atom
     * (Li-Cs, Be-Ba) its own EEQ group with charge +1 / +2 and every topological fragment its remaining atoms as a
     * neutral group, so no charge flows between the ion and its ligands (the limit of an infinitely hard M-L bond in
     * a split-charge model). Fires only when the formal charges sum to the molecule charge (a cation with neutral
     * ligands); otherwise no effect (warning). Once per instance, reads the final topology of the reference q-loop
     * like ionpairs; the groups split fragments on purpose (m_user_groups_allow_split).
     */
    void buildMetalIonChargeGroups(const TopologyInfo& topo_info, int nfrag_topological, const std::vector<int>& topo_fraglist) const;
    bool m_metal_ion_groups = false;            ///< charge_groups == "metal_ions"
    mutable bool m_metal_ion_done = false;      ///< metal_ions perception ran (once per instance)
    mutable bool m_user_groups_allow_split = false; ///< metal_ions: groups may cut a topological fragment (every atom is in a group with an explicit charge)
    /// Claude Generated (Nov 2026, TODO #35): -gfnff.rev_cation_nonbonded, see the PARAM. m_cation_atoms[i] = 1 marks
    /// an alkali / alkaline-earth cation that buildMetalIonChargeGroups gave its formal charge; m_cn_atoms is m_atoms
    /// with those entries set to Z = 0, which every CN routine reads as "no radius" (no pair contribution, CN 0).
    bool m_rev_cation_nonbonded = false;
    bool m_rev_cation_wall_bonded = false;      ///< rev_cation_wall == bonded: cation pairs use the bonded repulsion parameters
    bool m_rev_cation_wall_none = false;        ///< rev_cation_wall == none or born: cation pairs carry no GFN-FF repulsion pair at all
    bool m_rev_cation_wall_born = false;        ///< rev_cation_wall == born: the Born-Mayer wall (rev_cation_wall_a, _rho) on the cation pairs
    mutable std::vector<char> m_cation_atoms;
    mutable std::vector<int> m_cn_atoms;
    /// true while the switch is on, the method is revgfnff and the metal_ions rule has fired
    bool cationNonbondedActive() const { return m_rev_cation_nonbonded && !m_cation_atoms.empty(); }
    /// atom numbers for the coordination-number routines (m_atoms, or the cation-masked copy)
    const std::vector<int>& cnAtoms() const { return (cationNonbondedActive() && static_cast<int>(m_cn_atoms.size()) == m_atomcount) ? m_cn_atoms : m_atoms; }
    /// true for a pair with one cation end while the switch is active (never a bond, plain non-bonded repulsion)
    bool cationPair(int i, int j) const { return cationNonbondedActive() && (m_cation_atoms[i] || m_cation_atoms[j]); }
    /// Claude Generated (Oct 2026): aromatic cation rings for ionpair_aromatic; one sorted atom list per ring
    std::vector<std::vector<int>> perceiveAromaticCationRings(const TopologyInfo& topo_info) const;
    int m_charge_group_radius = 2;              ///< charge_group_radius (bonds)
    mutable bool m_auto_groups_done = false;    ///< auto perception ran (once per instance, not again in q-loop pass 2)
    mutable bool m_frag_is_variant = false;      ///< this instance is a variant (never nests)
    mutable int m_frag_split_pass = 0;   ///< q-loop pass that split the fragments (1 or 2), set by calculateTopologyInfo
    bool m_frag_ensemble = false;        ///< frag_charge_model == ensemble
    double m_frag_s_max = 1.1;
    bool m_frag_window_x2_only = true;   ///< frag_charge_window_scope x2: only X2- model pairs open the window (Oct 2026)
    bool m_frag_window_heavy_only = false; ///< frag_charge_window_scope heavy: no hydrogen, no metal end (Dec 5, 2026)
    bool m_frag_window_bonds = false;    ///< frag_charge_window_bonds: one contact per window pair, corners fix its bond (Dec 5, 2026)
    /// frag_charge_window_bonds: pairs (i < j) this variant bonds / never bonds in both q-loop passes (set by the master)
    std::set<std::pair<int, int>> m_bond_force_on, m_bond_force_off;
    /// rev_vb_diabat (Claude Generated, Dec 5, 2026, RWP-Q Q2b stage 1): 0 off, 1 = A (C-X bonded, charge on Nu), 2 = B
    int m_vb_diabat = 0;
    std::string m_vb_atoms_spec;          ///< rev_vb_atoms as given ('' = from the geometry)
    int m_vb_c = -1, m_vb_nu = -1, m_vb_x = -1;   ///< resolved atoms (0-based), set in InitialiseMolecule()
    /// rev_vb_diabat stage 1b (Claude Generated, Dec 5, 2026): R2 contact repulsion and R3 dissociative forced bond
    bool m_vb_contact_rep = false;        ///< rev_vb_contact_rep (only read while m_vb_diabat != 0)
    double m_vb_rep_rho_bohr = 0.0;       ///< rev_vb_contact_rep_rho in Bohr
    std::string m_vb_rep_table;           ///< rev_vb_contact_rep_table as given
    double m_vb_rep_D = 0.0;              ///< amplitude D_Z (Eh) of the charged partner's element, set in setupVBDiabat
    double m_vb_rep_re_bohr = 0.0;        ///< contact distance r_Z (Bohr)
    mutable double m_vb_rep_e = 0.0;      ///< last contact repulsion energy (Eh), for the log
    bool m_vb_bond_dissoc = false;        ///< rev_vb_bond_dissoc
    /// rev_vb_bond_fade (Claude Generated, Dec 6, 2026, stage 2b R5): own term-weight switch of the forced bond
    bool m_vb_bond_fade = false;
    double m_vb_fade_center = 1.5;        ///< rev_vb_bond_fade_center (s units)
    double m_vb_fade_width = -7.5;        ///< rev_vb_bond_fade_width
    /// rev_vb_cn_exclude (Claude Generated, Dec 6, 2026, stage 2b R6): the ion fragment leaves the per-step CN of the rest
    bool m_vb_cn_exclude = false;
    /// R6: CN_raw of the ion fragment from its own pairs only, cross counts subtracted from the others, m_last_cn recomputed
    void vbExcludeCNPairValue();
    /// R6: remove the cross pairs (ion fragment - rest) from the CN-derivative store m_last_dcn (after it was built)
    void vbExcludeCNPairDerivative();
    /// rev_vb_evb (Claude Generated, Dec 6, 2026, RWP-Q Q2b stage 2): EVB master holding the diabat instances A and B
    bool m_vb_evb = false;
    double m_vb_evb_beta = 0.0;           ///< rev_vb_evb_beta
    bool m_vb_evb_onesided = false;       ///< rev_vb_evb_coupling == onesided (stage 2b, Dec 6, 2026)
    double m_vb_evb_beta1 = 1.76;         ///< rev_vb_evb_onesided_beta
    std::string m_vb_evb_table;           ///< rev_vb_evb_table as given
    double m_vb_evb_h0 = 0.0;             ///< sqrt(h_Nu h_X), Eh
    double m_vb_evb_s0 = 0.0;             ///< s0_Nu + s0_X
    double m_vb_evb_rnu_bohr = 0.0, m_vb_evb_rx_bohr = 0.0;   ///< Rcov_C + Rcov_Y in Bohr (s = r / R)
    std::unique_ptr<GFNFF> m_vb_evb_ff[2];  ///< diabat instances A (0) and B (1), built at the first Calculation()
    double m_vb_evb_last[6] = { 0, 0, 0, 0, 0, 0 };   ///< E_A, E_B, H12 (Eh), c_A^2, g, s_Nu + s_X of the last call
    double m_frag_tau_eh = 1.0 / 627.5094740631;
    double m_frag_sigma = 0.05;          ///< e, width of the free-charge softmax over carrier classes
    bool m_frag_atomic_ea = false;       ///< frag_charge_atomic_ea: single-atom anion carriers ranked by atomic EA (I2_CLF_STATUS.md)
    double m_frag_ea_sigma = 0.02;       ///< eV, width of the EA softmax
    int m_frag_max_edges = 4;
    int m_frag_max_placements = 6;
    int m_frag_variant_memory_mb = 8192; ///< budget for the held variants (Claude Generated, Oct 2026)
    bool m_frag_enumerate = false;       ///< validation: full enumeration of the placements (pre-Oct-2026 path)
    /// react_frag_charge_ensemble (Claude Generated, Nov 20, 2026): ensemble allowed in topology_mode react
    bool m_react_frag_ensemble = false;
    bool m_react_frag_proton = false;          ///< react_frag_proton_assign (Claude Generated, Nov 20, 2026)
    double m_react_frag_proton_width = 0.25;   ///< react_frag_proton_width: window in s_B - s_A
    bool m_react_frag_proton_cross = false;    ///< react_frag_proton_window_cross: window centred on r_A = r_B (Claude Generated, Dec 7, 2026)
    int m_react_frag_max_variants = 0;         ///< react_frag_max_variants: LRU cap of held react variants, 0 = none (Claude Generated, Nov 24, 2026)
    int m_react_frag_variant_limit = 256;      ///< react_frag_variant_limit: hard stop above this many held react variants, 0 = off
    long m_frag_step = 0;                      ///< blend calls so far (LRU clock of the react variants)
    long m_frag_variants_released = 0;         ///< react variants released by the cap so far
    bool m_frag_warned_variants = false;
    void fragReleaseReactVariants();           ///< react_frag_max_variants release + react_frag_variant_limit guard (end of a blend step)
    bool m_frag_warned_proton = false;
    std::map<std::string, double> m_frag_prev_weights;   ///< react ensemble: variant key -> energy weight of the last step
    // react_frag_heavy_split_blend (Claude Generated, Dec 2026, RWP-Q Q14): heavy-atom master bonds that may form a window contact:
    // the bonds of the first evaluated topology plus every bond seen with s <= 1 since; a bond leaves the set when the master
    // breaks it. A bond the master forms inside the window (s > 1) is not eligible until it has been compressed below s = 1.
    std::set<std::pair<int, int>> m_frag_heavy_eligible;
    bool m_frag_heavy_seeded = false;
    long m_frag_plan_changes = 0;                         ///< react ensemble: plan changes (key set changed) so far
    double m_frag_last_plan_jump = 0.0;                   ///< react ensemble: E(new plan) - E(old plan) at the last change, Eh
    bool m_frag_warned_memory = false;
    bool m_frag_warned_select = false;
    mutable bool m_frag_warned_placement = false;   ///< TODO #31 A warning printed (once per instance). Claude Generated, Nov 13, 2026
    /// Warn once when `frag_charge_model reference` charges the fragment of atom 1 although the free EEQ puts the
    /// charge on another fragment and an ion-aware term (hb_qassist, charge_groups, ion_q2) is on. Claude Generated.
    void warnReferenceChargePlacement(const TopologyInfo& topo_info, const EEQSolver::TopologyInput& eeq_topology_input,
                                      CxxThreadPool* pool) const;
    struct FragContact { int i, j; double thr, L, dL; };   // dL = dL/ds
    /// proton >= 0 (react_frag_proton_assign, Nov 20, 2026): the edge is the choice of the bridging hydrogen `proton`
    /// (its own base fragment f) between the fragments alt (bit unset, weight lambda) and g (bit set, weight 1 - lambda);
    /// lambda = 1 - sigma(s_B - s_A) with s = r / pass-1 threshold of the pairs (proton, ia) and (proton, ib).
    struct FragEdge {
        int f, g; double lambda = 1.0; std::vector<FragContact> contacts;
        int proton = -1, alt = -1, ia = -1, ib = -1; double thr_a = 1.0, thr_b = 1.0, dsig = 0.0;
    };
    struct FragVariant {
        std::string key;
        std::unique_ptr<GFNFF> ff;
        double energy = 0.0;
        Matrix gradient;
        Vector charges;
        FFEnergyComponents comp;
        bool ok = false;
        double csr_offset = 0.0;              ///< rev_charge_state_ref: offset included in energy (Nov 21, 2026)
        std::map<int, double> csr_feat;       ///< its features (sign*Z -> |Q| w)
        long last_used = 0;                   ///< m_frag_step of its last evaluation (react_frag_max_variants LRU, Nov 24, 2026)
        bool in_use = false;                  ///< needed in the current step (set by fragEnsembleBlend, read by the release)
    };
    std::vector<FragVariant> m_frag_variants;         // cache, keyed by FragVariant::key
    unsigned m_frag_variants_topo_version = ~0u;
    Vector m_frag_free_q;                               // free single-constraint Phase-1 charges (placement pre-selection)
    bool m_frag_blend_valid = false;
    FFEnergyComponents m_frag_blend_comp;
    int m_frag_last_nvariants = 0;
    bool m_frag_warned_edges = false;
    double fragPass1Threshold(int i, int j) const;     ///< getnb bond threshold of the pass that split the fragments, Bohr
    std::vector<FragEdge> fragWindowEdges(const std::vector<int>& fraglist, int nfrag) const;
    GFNFF* fragVariant(const std::string& key, const std::vector<int>& group_of_atom, int ngroups,
                       const std::vector<double>& qgroup, const std::set<std::pair<int, int>>* force_on = nullptr,
                       const std::set<std::pair<int, int>>* force_off = nullptr);
    /// plan_only != nullptr: fill the summary after the planning pass and return e_master (no variant built)
    double fragEnsembleBlend(bool gradient, double e_master, FragPlacementSummary* plan_only = nullptr);
    double calculationSingle(bool gradient);            ///< the reference (single-variant) Calculation()
    CNDerivStore m_last_dcn; ///< CN derivatives (gradient only). Claude Generated (WP4, May 2026): pair-list replaces std::vector<SpMatrix>

    // WP-FF-DistMatrix-Sharing (May 2026): shared packed-triangular distance array.
    // Filled by computeSharedDistances() once per energy call; its only reader is the EEQSolver
    // phase 2 (setExternalDistances). Layout: lower-triangular, index via
    // GFNFF::triIdx(i, j) = i*(i+1)/2 + j (i > j); the diagonal slots are allocated, never written
    // or read. Oct 2026: the squared-distance twin m_shared_sqrab had no reader and is gone.
    mutable Eigen::VectorXd m_shared_srab;
    mutable int             m_shared_dist_N = 0;
    mutable bool            m_shared_dist_too_close = false; ///< any r_ij < 1e-10 Bohr in m_shared_srab

    // Claude Generated (Dec 2026, large-system profiling): verbosity-3 profile of the last Calculation()
    // (timing and allocation sizes only; no numerical path reads these).
    double m_prof_disp_build_ms = 0.0, m_prof_rep_build_ms = 0.0, m_prof_coul_build_ms = 0.0;
    bool   m_prof_disp_built = false, m_prof_rep_built = false, m_prof_coul_built = false;
    long   m_prof_calls = 0;
    bool   m_memory_balance_printed = false;
    /// One line GFNFFPROF per Calculation() (verbosity >= 3): EEQ sub-phases, list builds, term CPU sums, RSS.
    void printProfileLine(double t_calc_ms, double srab_ms, double d4list_ms, double lists_ms, double hbxb_ms,
                          double ws_ms, const PrepTiming& prep) const;
    /// Allocation table of the large buffers (verbosity >= 3, once per instance after the first Calculation()).
    void printMemoryBalance() const;

    // Conversion factors
    static constexpr double HARTREE_TO_KCAL = 627.5094740631;
    // Sep 2026: were 0.5291772105638411 (~CODATA 2014) while m_geometry_bohr is built with
    // CurcumaUnit (CODATA 2018), so the numerical gradient's Bohr->Angstrom round trip was
    // off by 6.4e-10 relative. One constant for geometry now - Claude Generated.
    static constexpr double BOHR_TO_ANGSTROM = CurcumaUnit::Length::bohr_radius_or_legacy(0.5291772105638411);
    static constexpr double KCAL_TO_HARTREE = 1.0 / 627.5094740631;
    static constexpr double ANGSTROM_TO_BOHR = CurcumaUnit::Length::angstrom_to_bohr_or_legacy(1.0 / 0.5291772105638411);

    /**
     * @brief Element-specific radius scaling factors (fat array from gfnff_ini2.f90:76-97)
     *
     * Claude Generated (January 2026) - Phase 3: Element-specific neighbor detection
     * Applied in bond detection: threshold = 1.3 * (rcov_i + rcov_j) * fat[Z_i] * fat[Z_j]
     *
     * Default: 1.0 for all elements
     * Special adjustments for specific elements to improve bond detection accuracy
     */
    static constexpr double fat[87] = {
        0.0,   // 0: placeholder (atom numbers start at 1)
        1.02,  // 1: H
        1.00,  // 2: He
        1.00,  // 3: Li
        1.03,  // 4: Be
        1.02,  // 5: B
        1.00,  // 6: C
        1.00,  // 7: N
        1.02,  // 8: O
        1.05,  // 9: F
        1.10,  // 10: Ne
        1.01,  // 11: Na
        1.02,  // 12: Mg
        1.00,  // 13: Al
        1.00,  // 14: Si
        0.97,  // 15: P
        1.00,  // 16: S
        1.00,  // 17: Cl
        1.10,  // 18: Ar
        1.02,  // 19: K
        1.02,  // 20: Ca
        1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00,  // 21-30: Sc-Zn
        1.00, 1.00, 1.00, 0.99,  // 31-34: Ga-Se (34: Se = 0.99)
        1.00, 1.00, 1.00,        // 35-37: Br-Rb
        1.02,  // 38: Sr
        1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00,  // 39-49: Y-In
        1.01,  // 50: Sn
        0.99,  // 51: Sb
        0.95,  // 52: Te
        0.98,  // 53: I
        1.00, 1.00,  // 54-55: Xe-Cs
        1.02,  // 56: Ba
        1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00,  // 57-66: La-Dy
        1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00,        // 67-75: Ho-Re
        1.02,  // 76: Os
        1.00, 1.00, 1.00, 1.00, 1.00,  // 77-81: Ir-Tl
        1.06,  // 82: Pb
        0.95,  // 83: Bi
        1.00, 1.00, 1.00   // 84-86: Po-Rn
    };

    // ---- External atomic charges (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md) ----
    // Changes sizeof(GFNFF), which the GPU plugin allocates itself: plugin ABI 12. The GPU paths never set
    // it (charge_source != eeq is a counted CPU fallback in createNativeGfnff()).
    std::unique_ptr<GFNFFExternalCharges> m_ext_charges;
    /// Read charge_source/charges_*/charge_scope in the constructor; throws on an unknown value.
    void initExternalChargeOptions();
    /// Load and check the charges for the current molecule (InitialiseMolecule); false = error logged.
    bool prepareExternalCharges();
    /// Check length, finiteness and sum of one charge vector (rescale if charges_rescale); throws.
    void checkExternalChargeVector(Vector& q, const std::string& label) const;
    /// Verbosity-2 report of source, scope, sums and rms against the EEQ charges of the set-up.
    void reportExternalCharges() const;
    /**
     * @brief charges_fragment_project eeq: shift q inside every EEQ constraint group by one constant so that the
     * group sum equals qfrag of that group (Claude Generated, Nov 2026, docs/EXTERNAL_CHARGES.md).
     *
     * The EEQ of GFN-FF minimises under exactly these constraints (sum_{i in g} q_i = qfrag_g, integer per
     * fragment or charge group), so the projected charges carry no charge transfer between fragments, as the EEQ.
     * The shift is the minimum-norm correction for that constraint set; for fixed q it is a constant, so the
     * fixed-charge gradient stays exact. nfrag < 2 or inconsistent lists: q is returned unchanged.
     * @param fraglist 1-based group id per atom; @param qfrag target charge per group
     * @param before, after optional group sums before and after the shift (log)
     */
    Vector projectExternalCharges(const Vector& q, int nfrag, const std::vector<int>& fraglist, const std::vector<double>& qfrag,
                                  std::vector<double>* before = nullptr, std::vector<double>* after = nullptr) const;
    /// The Phase-2 charges to use now: m_ext_charges->q2, projected onto the cached topology's groups if requested.
    Vector externalPhase2Charges() const;
    /// frag_charge_model ensemble variant: take the master's external charge state (before InitialiseMolecule()).
    void inheritExternalCharges(const GFNFFExternalCharges& master);
};

/**
 * @brief GFN-FF Architecture: Two-Phase Implementation
 *
 * PARAMETER GENERATION (this class):
 * - generateTopologyAwareBonds()     → JSON["bonds"]
 * - generateTopologyAwareAngles()    → JSON["angles"]
 * - generateGFNFFTorsions()          → JSON["dihedrals"]
 * - generateInversionsNative()       → std::vector<Inversion>
 * - generateGFNFFDispersionPairs()   → JSON["gfnff_dispersions"]
 * - generateGFNFFRepulsionPairs()    → JSON["gfnff_repulsions"]
 * - generateGFNFFCoulombPairs()      → JSON["gfnff_coulombs"]
 *
 * TERM CALCULATION (ForceFieldThread):
 * - CalculateGFNFFBondContribution()
 * - CalculateGFNFFAngleContribution()
 * - CalculateGFNFFDihedralContribution()
 * - CalculateGFNFFInversionContribution()
 * - CalculateGFNFFDispersionContribution()
 * - CalculateGFNFFRepulsionContribution()
 * - CalculateGFNFFCoulombContribution()
 *
 * To add new terms: Modify BOTH this class (generation) AND ForceFieldThread (calculation)
 * See: src/core/energy_calculators/ff_methods/CLAUDE.md for detailed checklist
 */
