/*
 * Coordination Number Calculator for D3 Dispersion
 * Copyright (C) 2025 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * Claude Generated 2025 - Consolidated CN calculation utility
 */

#pragma once

#include "src/core/global.h"
#include "src/core/math_compat.h"   // curcuma_erf / curcuma_exp (portable-math aware)

#include <vector>
#include <Eigen/Dense>

class ConfigManager;  // Forward declaration — avoids circular include
class CxxThreadPool;  // Forward declaration for the row-parallel CN pass
namespace PBCUtils {
struct CellGeometry;  // src/tools/cell_geometry.h; periodic CN (WP-PERIODIC-NONBONDED A2, any cell shape since Dec 2026)
}

/**
 * @brief Coordination Number Calculator
 *
 * Calculates coordination numbers using different methods:
 * - GFN-FF erf-based CN with configurable neighbor list cutoff (P2b)
 * - D3 exponential CN
 *
 * Claude Generated 2025 - Consolidated CN calculation utility
 * P2b (Apr 2026) - Added neighbor list mode and ConfigManager integration
 */
class CNCalculator {
public:
    /**
     * Calculate D3 coordination numbers
     *
     * @param atoms Atomic numbers (1-based: H=1, C=6, O=8, etc.)
     * @param geometry Molecular geometry in Ångström
     * @param k1 Steepness parameter (default: 16.0)
     * @param k2 Scaling factor (default: 4.0/3.0)
     * @param cn_cutoff_bohr Real-space cutoff for the CN sum in Bohr
     *        (default: 25.0, matching tblite's d3 dispersion container,
     *        tblite/disp/d3.f90: realspace_cutoff(cn=25.0)). <=0 disables.
     *        NOTE: the s-dftd3 *standalone* default is 40.0; tblite overrides it.
     * @return Vector of coordination numbers (one per atom)
     */
    static std::vector<double> calculateD3CN(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry,
        double k1 = 16.0,
        double k2 = 4.0 / 3.0,
        double cn_cutoff_bohr = 25.0
    );

    /**
     * Calculate GFN-FF coordination numbers (original threshold-based API)
     *
     * @param atoms Atomic numbers (1-based)
     * @param geometry_bohr Molecular geometry in Bohr
     * @param threshold Distance cutoff in Bohr² (default: 1600.0 = 40²)
     * @param kn Steepness parameter (default: -7.5)
     * @param cnmax Max CN for log compression (default: 4.4)
     * @param cell Orthorhombic periodic cell in Bohr (Nov 2026, A2); nullptr or inactive: no
     *        periodicity, numbers bit for bit those of the non-periodic code. Active: every pair
     *        distance is the minimum image (PBCUtils::minimumImageOrtho), so each pair counts
     *        once, with its nearest image, also when the threshold exceeds L/2.
     * @return Vector of coordination numbers (one per atom, max 4.4)
     */
    static std::vector<double> calculateGFNFFCN(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double threshold = 1600.0,
        double kn = -7.5,
        double cnmax = 4.4,
        std::vector<double>* out_cn_raw = nullptr,  ///< WP-D (May 2026): optional raw CN output for reuse in dcn calculation
        const PBCUtils::CellGeometry* cell = nullptr
    );

    /**
     * @brief The threshold-mode CN of calculateGFNFFCN(atoms, geometry, threshold, kn, cnmax, raw, cell)
     *        for an active periodic cell, bit for bit, from a cell list instead of all N^2 pairs.
     *        Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED L1).
     *
     * A pair with r >= 2 (rcov_i + rcov_j) has kn*dr <= -7.5 < -6, where erf returns -1 exactly
     * (fdlibm/glibc and CurcumaMath::portable_erf: |x| >= 6 -> +-(1 - tiny)), so its term
     * 0.5 (1 + erf) is +0.0 and adding it leaves the row sum unchanged. Only pairs within
     * 2 max(rcov_i + rcov_j) are visited; each row sums its partners in ascending j with the
     * statements of the reference loop, so CN and raw CN equal the full pass. Returns false
     * (outputs untouched) when the shortcut does not apply: no active cell, kn > -6.1 (the skipped
     * pairs need kn*dr <= -6), visit radius not below sqrt(threshold), or twice the visit radius not
     * below L_min (the caller then runs the full pass).
     */
    /**
     * @brief The same shortcut without a cell: the threshold-mode CN of calculateGFNFFCN(atoms, geometry,
     *        threshold, kn, cnmax, nullptr, nullptr) bit for bit, from a non-periodic cell list.
     *        Claude Generated (Dec 5, 2026, P12 F14 of ROCM_POTENTIAL_REVIEW_2026-11).
     *
     * Argument as for calculateGFNFFCNPeriodicLocal: skipped pairs add +0.0, visited partners are summed
     * in ascending j with the statements of the non-periodic branch of the reference loop (Eigen
     * squaredNorm). Returns false (outputs untouched) for kn > -6.1 or a visit radius not below
     * sqrt(threshold). At 6200 atoms the full pass costs 128 ms per D4 list rebuild on one core.
     */
    static bool calculateGFNFFCNLocal(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double threshold,
        double kn,
        double cnmax,
        std::vector<double>& cn_values);

    static bool calculateGFNFFCNPeriodicLocal(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double threshold,
        double kn,
        double cnmax,
        const PBCUtils::CellGeometry& cell,
        std::vector<double>& cn_values);

    /**
     * Calculate GFN-FF coordination numbers with configurable cutoff mode (P2b)
     *
     * Three modes selected by parameters:
     *   cn_cutoff_bohr > 0: Neighbor-list mode — O(N*k) where k is avg neighbors
     *   cn_cutoff_bohr = 0, cn_accuracy > 0: Fortran accuracy-based threshold
     *     cnthr = 100 - log10(acc)*50, threshold = cnthr Bohr²
     *   cn_cutoff_bohr = 0, cn_accuracy = 0: Full O(N²) reference mode (threshold = inf)
     *
     * @param atoms Atomic numbers (1-based)
     * @param geometry_bohr Molecular geometry in Bohr
     * @param cn_cutoff_bohr Neighbor list cutoff in Bohr (>0: neighbor list, 0: threshold mode)
     * @param cn_accuracy Accuracy for threshold mode (only used when cn_cutoff_bohr = 0)
     * @param kn Steepness parameter (default: -7.5)
     * @param cnmax Max CN for log compression (default: 4.4)
     * @param cell Periodic cell in Bohr or nullptr, as in the overload above (Nov 2026, A2)
     * @return Vector of coordination numbers (one per atom)
     */
    static std::vector<double> calculateGFNFFCN(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double cn_cutoff_bohr,
        double cn_accuracy,
        double kn,
        double cnmax,
        const PBCUtils::CellGeometry* cell = nullptr
    );

    /// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): squared CN pair threshold in Bohr^2
    /// of the reference for cn_cutoff_bohr = 0: cnthr = 100 - 50 log10(acc) (gfnff_param.f90:551,
    /// applied as r > sqrt(cnthr) in gfnff_cn.f90:77/84); acc <= 0 gives 1e30 (all pairs).
    /// The only place of this formula; every cn_cutoff_bohr = 0 CN call goes through it.
    static double gfnffAccuracyThresholdSqBohr(double cn_accuracy);

    /// WP-D Stage C (May 2026): CN + cn_raw + symmetric neighbor list in one pass.
    /// Returns all three so dcn can skip its own N²-erf loop AND its O(N²) pair scan.
    struct CNResult {
        std::vector<double> cn_values;           ///< post-log CN (size N)
        std::vector<double> cn_raw;              ///< pre-log raw erf-sum (size N)
        std::vector<std::vector<int>> neighbors; ///< symmetric: neighbors[i] = all j within cutoff
        double cutoff_sq = 0.0;                  ///< cutoff² in Bohr²
    };

    /// WP-D Stage C: compute CN values, raw CN, and neighbor list in a single O(N²) pass.
    /// Oct 2026: with pool and threads > 1 the pair scan (i < j) and the CN sums are split over
    /// the pool by rows; results are bitwise those of the serial pass for any thread count
    /// (same pair test, same neighbor order, same per-atom summation order).
    /// Nov 2026 (A2): with an active periodic @p cell (Bohr) the neighbours are found by a
    /// periodic SpatialCellList and every distance is the minimum image; neighbors[i] is sorted
    /// ascending (as in the non-periodic list), so the result does not depend on the thread count.
    /// The caller guarantees cn_cutoff_bohr < L_min/2 (GFNFF::configurePeriodicCell checks it).
    /// Without a cell (nullptr or inactive) the code path and the numbers are unchanged.
    static CNResult calculateGFNFFCNWithNeighbors(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double cn_cutoff_bohr,
        double kn = -7.5,
        double cnmax = 4.4,
        CxxThreadPool* pool = nullptr,
        int threads = 1,
        const PBCUtils::CellGeometry* cell = nullptr
    );

    /**
     * Get covalent radius for an element
     *
     * @param atomic_number 1-based atomic number (H=1, C=6, etc.)
     * @return Covalent radius in Ångström
     */
    static double getCovalentRadius(int atomic_number);

    /// rev-gfnff stage 3a(i) (Claude Generated, Sep 2026): the radii and the pair term the CN
    /// itself is built from, exposed so that a caller which needs "what would this pair
    /// contribute to my coordination number" gets the SAME numbers as the CN, not a second
    /// approximation. calculateGFNFFCN()/calculateGFNFFCNWithNeighbors() below use both.
    ///
    /// GFN-FF CN (Fortran gfnff_param.f90:551 / gfnff_rab.f90): the raw per-pair count is
    ///     c_ij(r) = 0.5 * (1 + erf(kn * (r - R)/R)),   R = rcov_i + rcov_j,  kn = -7.5
    /// with r, R in Bohr and rcov = 4/3 * covalent_radii(Z) converted to Bohr, and the atom's
    /// CN is the log-compressed sum of c_ij over its neighbours.

    /// rcov of one atom in Bohr, exactly as the CN build computes it: use
    /// GFNFFParameters::gfnff_cn_rcov_bohr() (gfnff_par.h) - the one CN radius source since
    /// Sep 2026. An earlier local copy here (gfnffCNRadiusBohr(), CODATA-1986-derived
    /// Angstrom->Bohr constant) put a systematic ~1-2.5e-10 Eh/bond offset against it and
    /// was removed.

    /// this pair's own contribution to the raw CN of either atom (symmetric in i, j)
    static double pairCNContribution(double r_bohr, double rcov_sum_bohr, double kn = -7.5)
    {
        const double dr = (r_bohr - rcov_sum_bohr) / rcov_sum_bohr;
        return 0.5 * (1.0 + curcuma_erf(kn * dr));
    }

    /// d c_ij / dr of the same expression (Bohr^-1):  erf'(kn*dr) * kn / R
    static double pairCNContributionDerivative(double r_bohr, double rcov_sum_bohr, double kn = -7.5)
    {
        constexpr double INV_SQRTPI = 0.56418958354775628695;  // 1/sqrt(pi)
        const double dr = (r_bohr - rcov_sum_bohr) / rcov_sum_bohr;
        return (kn * INV_SQRTPI) * curcuma_exp(-(kn * dr) * (kn * dr)) / rcov_sum_bohr;
    }

    /**
     * Add D3 CN chain-rule gradient to Cartesian gradient matrix.
     * Claude Generated (May 2026): Analytical gradient for D3 dispersion CN dependence.
     *
     * Uses the D3 exponential counting function:
     *   CN_i = sum_j 1/(1+exp(-k1*(k2*(R_cov_i+R_cov_j)/R_ij - 1)))
     *
     * @param atoms Atomic numbers (1-based)
     * @param geometry Molecular geometry in Ångström
     * @param dEdcn Per-atom dE/dCN values [N]
     * @param gradient_out [N,3] Cartesian gradient in Eh/Angstrom (accumulated)
     * @param k1 Steepness parameter (default: 16.0)
     * @param k2 Scaling factor (default: 4.0/3.0)
     * @param cn_cutoff_bohr Real-space cutoff for the CN sum in Bohr
     *        (default: 25.0, matching tblite's d3 dispersion container). <=0
     *        disables. Must match calculateD3CN so energy and gradient agree.
     */
    static void addD3CNGradient(
        const std::vector<int>& atoms,
        const Matrix& geometry,
        const Vector& dEdcn,
        Matrix& gradient_out,
        double k1 = 16.0,
        double k2 = 4.0 / 3.0,
        double distance_unit_to_bohr = 1.0,  // multiply output by this (e.g. au=1.8897)
        double cn_cutoff_bohr = 25.0
    );

    /// Claude Generated (Oct 2026): the D3 covalent radii (Angstrom, index Z-1) for the device CN kernels.
    static const std::vector<double>& covalentRadiiD3() { return COVALENT_RADII; }

private:
    /// Claude Generated (Nov 2026, A2): periodic pass of calculateGFNFFCNWithNeighbors().
    static CNResult calculateGFNFFCNWithNeighborsPeriodic(
        const std::vector<int>& atoms,
        const Eigen::MatrixXd& geometry_bohr,
        double cn_cutoff_bohr,
        double kn,
        double cnmax,
        CxxThreadPool* pool,
        int threads,
        const PBCUtils::CellGeometry& cell);

    // Covalent radii from simple-dftd3 (Angstrom)
    // Data source: s-dftd3 atomic radii - 86 elements (H through Rn)
    static const std::vector<double> COVALENT_RADII;
};
