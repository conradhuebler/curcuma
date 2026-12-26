/*
 * Coordination Number Calculator Implementation
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated - Consolidated from D3ParameterGenerator
 */

#include "src/core/units.h"
#include "src/core/element_tables.h"
#include "cn_calculator.h"
#include "ordered_pair_grid.h"  // Dec 2026 (lgfnff LG1a): ordered cell-grid candidates
#include "gfnff_par.h"  // gfnff_cn_rcov_bohr: the one CN radius source (Sep 2026)
#include "src/core/curcuma_logger.h"
#include "src/core/math_compat.h"
#include "src/tools/pbc_utils.h"
#include "src/tools/spatial_cell_list.h"
#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#include <cmath>
#include <future>
#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

// Covalent radii from Pyykkö & Atsumi (Chem. Eur. J. 15, 2009, 188-197) in Angstrom
// Reference: gfnff_param.f90:381-405 (covalentRadD3 base values before *aatoau*4/3 scaling)
// Used for D3 CN calculation (with 4/3 scaling applied in calculateGFNFFCN)
// Claude Generated (Feb 16, 2026): Extended from 18 to 86 elements to fix Z>18 CN=0 bug
const std::vector<double> CNCalculator::COVALENT_RADII(std::begin(CurcumaElements::COVALENT_RAD_2009_ANGSTROM),
                                                          std::end(CurcumaElements::COVALENT_RAD_2009_ANGSTROM));

std::vector<double> CNCalculator::calculateD3CN(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry,
    double k1,
    double k2,
    double cn_cutoff_bohr, int threads)
{
    // Calculate D3 coordination numbers using exponential counting function
    // Formula: CN_i = sum_{j≠i} 1 / (1 + exp(-k1 * (k2 * (R_cov_i + R_cov_j) / R_ij - 1)))
    // Reference: Grimme et al., J. Chem. Phys. 132, 154104 (2010)
    //
    // tblite's D3 dispersion truncates this sum at a 25-Bohr real-space cutoff
    // (tblite/disp/d3.f90:59, realspace_cutoff(cn=25.0); it overrides the
    // s-dftd3 standalone default of 40). Without it, curcuma summed all pairs,
    // so its CN was higher than tblite's by the 25-40 Bohr tail -> C6 too low
    // -> dispersion under-binds. On large molecules this is sizeable: complex
    // (231 atoms, ~40 Bohr across) had a +2.8e-7 Eh GFN1 dispersion residual
    // vs tblite that vanishes once the 25-Bohr cutoff matches tblite's CN.
    // Geometry is in Angstrom.
    const double cn_cutoff_ang = (cn_cutoff_bohr > 0.0)
        ? cn_cutoff_bohr * CurcumaUnit::Length::BOHR_TO_ANGSTROM
        : 0.0;

    std::vector<double> cn_values(atoms.size(), 0.0);

    // every CN is a sum of its own: the same bits for any number of threads (Dec 2026)
    if (CurcumaLogger::get_verbosity() >= 3) threads = 1;   // messages in the order of the atoms
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) if (threads > 1) schedule(static)
#endif
    for (size_t i = 0; i < atoms.size(); ++i) {
        int elem_i = atoms[i] - 1;  // Convert to 0-based

        if (elem_i < 0 || elem_i >= static_cast<int>(COVALENT_RADII.size())) {
            if (CurcumaLogger::get_verbosity() >= 2) {
                CurcumaLogger::warn("calculateCN: Element " + std::to_string(atoms[i]) +
                                   " out of range, using CN=0");
            }
            continue;
        }

        double rcov_i = COVALENT_RADII[elem_i];
        double cn = 0.0;

        for (size_t j = 0; j < atoms.size(); ++j) {
            if (i == j) continue;

            int elem_j = atoms[j] - 1;
            if (elem_j < 0 || elem_j >= static_cast<int>(COVALENT_RADII.size())) {
                continue;
            }

            double rcov_j = COVALENT_RADII[elem_j];

            // Calculate distance (geometry is in Angstrom)
            Eigen::Vector3d pos_i = geometry.row(i);
            Eigen::Vector3d pos_j = geometry.row(j);
            double r_ij = (pos_i - pos_j).norm();

            // s-dftd3 real-space cutoff on the CN sum (see header note).
            if (cn_cutoff_ang > 0.0 && r_ij > cn_cutoff_ang) continue;

            // D3 counting function
            double r_cov_sum = rcov_i + rcov_j;
            double arg = -k1 * (k2 * r_cov_sum / r_ij - 1.0);
            double count = 1.0 / (1.0 + std::exp(arg));

            cn += count;
        }

        cn_values[i] = cn;

        if (CurcumaLogger::get_verbosity() >= 3) {
            CurcumaLogger::info("CN[" + std::to_string(i) + "] (Z=" + std::to_string(atoms[i]) +
                               "): " + std::to_string(cn));
        }
    }

    return cn_values;
}

std::vector<double> CNCalculator::calculateGFNFFCN(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double threshold,
    double kn,
    double cnmax,
    std::vector<double>* out_cn_raw,
    const PBCUtils::OrthoCell* cell)
{
    // Calculate GFN-FF coordination numbers using error function with log transformation
    // Formula: erfCN = 0.5 * (1 + erf(kn * (r - rcov) / rcov))
    //          CN_final = log(1 + e^cnmax) - log(1 + e^(cnmax - CN_raw))
    // Reference: gfnff_cn.f90:66-126, Spicher & Grimme, J. Chem. Theory Comput. 2020
    // Claude Generated - December 21, 2025
    // WP-D (May 2026): optional out_cn_raw lets callers reuse the raw N²-erf
    // result for dcn computation instead of recomputing it.

    const int natoms = static_cast<int>(atoms.size());
    std::vector<double> cn_values(natoms, 0.0);
    if (out_cn_raw) out_cn_raw->assign(natoms, 0.0);

    // Pre-compute scaled covalent radii in Bohr (avoids repeated lookup in inner loop)
    std::vector<double> rcov_bohr(natoms, 0.0);
    for (int i = 0; i < natoms; ++i)
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);

    // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): periodic cell -> minimum image.
    const bool pbc = (cell != nullptr && cell->active);

    // Claude Generated (Mar 2026, Phase 4): Parallelized outer loop — each atom independent
    #pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < natoms; ++i) {
        if (rcov_bohr[i] == 0.0) continue;  // Skip unknown elements

        double cn_raw = 0.0;
        Eigen::Vector3d pos_i = geometry_bohr.row(i);

        for (int j = 0; j < natoms; ++j) {
            if (i == j) continue;
            if (rcov_bohr[j] == 0.0) continue;

            double distance_sq;
            if (pbc) {
                double dx = pos_i(0) - geometry_bohr(j, 0);
                double dy = pos_i(1) - geometry_bohr(j, 1);
                double dz = pos_i(2) - geometry_bohr(j, 2);
                PBCUtils::applyMinimumImageOrtho(*cell, dx, dy, dz);
                distance_sq = dx * dx + dy * dy + dz * dz;
            } else {
                distance_sq = (pos_i - geometry_bohr.row(j).transpose()).squaredNorm();
            }
            if (distance_sq > threshold) continue;

            double distance = std::sqrt(distance_sq);
            double rcov_ij = rcov_bohr[i] + rcov_bohr[j];
            double dr = (distance - rcov_ij) / rcov_ij;
            cn_raw += 0.5 * (1.0 + curcuma_erf(kn * dr));
        }

        // Log transformation for numerical stability: CN in [0, cnmax]
        cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax)) - curcuma_log(1.0 + curcuma_exp(cnmax - cn_raw));
        if (out_cn_raw) (*out_cn_raw)[i] = cn_raw;
    }

    return cn_values;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED L1): see the header. The statements inside the
// row loop are those of calculateGFNFFCN above (periodic branch), in the same order.
bool CNCalculator::calculateGFNFFCNPeriodicLocal(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double threshold,
    double kn,
    double cnmax,
    const PBCUtils::OrthoCell& cell,
    std::vector<double>& cn_values)
{
    if (!cell.active)
        return false;
    // Skipped pairs have dr = (r - rc)/rc >= 1 (r >= 2 rc, up to rounding: dr > 0.99), so
    // kn*dr <= -6 needs kn <= -6/0.99; GFN-FF uses kn = -7.5.
    if (!(kn <= -6.1))
        return false;
    const int natoms = static_cast<int>(atoms.size());
    std::vector<double> rcov_bohr(natoms, 0.0);
    double rcov_max = 0.0;
    for (int i = 0; i < natoms; ++i) {
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);
        rcov_max = std::max(rcov_max, rcov_bohr[i]);
    }
    const double visit = 2.0 * (2.0 * rcov_max);   // 2 x largest rcov_i + rcov_j
    if (natoms == 0 || !(visit > 0.0) || visit * visit >= threshold || 2.0 * visit >= cell.minLength())
        return false;

    SpatialCellList cells;
    cells.build(geometry_bohr, visit, cell);
    const double visit_sq = visit * visit;
    cn_values.assign(natoms, 0.0);

    #pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < natoms; ++i) {
        if (rcov_bohr[i] == 0.0) continue;  // Skip unknown elements (as the full pass)
        std::vector<int> nb;
        cells.forEachNeighbor(i, visit_sq, [&](int j, double) { nb.push_back(j); });
        std::sort(nb.begin(), nb.end());
        nb.erase(std::unique(nb.begin(), nb.end()), nb.end());

        double cn_raw = 0.0;
        Eigen::Vector3d pos_i = geometry_bohr.row(i);
        for (int j : nb) {
            if (i == j) continue;
            if (rcov_bohr[j] == 0.0) continue;
            double dx = pos_i(0) - geometry_bohr(j, 0);
            double dy = pos_i(1) - geometry_bohr(j, 1);
            double dz = pos_i(2) - geometry_bohr(j, 2);
            PBCUtils::applyMinimumImageOrtho(cell, dx, dy, dz);
            double distance_sq = dx * dx + dy * dy + dz * dz;
            if (distance_sq > threshold) continue;

            double distance = std::sqrt(distance_sq);
            double rcov_ij = rcov_bohr[i] + rcov_bohr[j];
            double dr = (distance - rcov_ij) / rcov_ij;
            cn_raw += 0.5 * (1.0 + curcuma_erf(kn * dr));
        }
        cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax)) - curcuma_log(1.0 + curcuma_exp(cnmax - cn_raw));
    }
    return true;
}

// Claude Generated (Dec 5, 2026, P12 F14): see the header. The statements inside the row loop are those
// of calculateGFNFFCN above (non-periodic branch), in the same order.
bool CNCalculator::calculateGFNFFCNLocal(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double threshold,
    double kn,
    double cnmax,
    std::vector<double>& cn_values)
{
    if (!(kn <= -6.1))
        return false;
    const int natoms = static_cast<int>(atoms.size());
    std::vector<double> rcov_bohr(natoms, 0.0);
    double rcov_max = 0.0;
    for (int i = 0; i < natoms; ++i) {
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);
        rcov_max = std::max(rcov_max, rcov_bohr[i]);
    }
    const double visit = 2.0 * (2.0 * rcov_max);   // 2 x largest rcov_i + rcov_j
    if (natoms == 0 || !(visit > 0.0) || visit * visit >= threshold)
        return false;

    SpatialCellList cells;
    cells.build(geometry_bohr, visit);
    const double visit_sq = visit * visit;
    cn_values.assign(natoms, 0.0);

    #pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < natoms; ++i) {
        if (rcov_bohr[i] == 0.0) continue;  // Skip unknown elements (as the full pass)
        std::vector<int> nb;
        cells.forEachNeighbor(i, visit_sq, [&](int j, double) { nb.push_back(j); });
        std::sort(nb.begin(), nb.end());
        nb.erase(std::unique(nb.begin(), nb.end()), nb.end());

        double cn_raw = 0.0;
        Eigen::Vector3d pos_i = geometry_bohr.row(i);
        for (int j : nb) {
            if (i == j) continue;
            if (rcov_bohr[j] == 0.0) continue;
            double distance_sq = (pos_i - geometry_bohr.row(j).transpose()).squaredNorm();
            if (distance_sq > threshold) continue;

            double distance = std::sqrt(distance_sq);
            double rcov_ij = rcov_bohr[i] + rcov_bohr[j];
            double dr = (distance - rcov_ij) / rcov_ij;
            cn_raw += 0.5 * (1.0 + curcuma_erf(kn * dr));
        }
        cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax)) - curcuma_log(1.0 + curcuma_exp(cnmax - cn_raw));
    }
    return true;
}

double CNCalculator::getCovalentRadius(int atomic_number)
{
    int idx = atomic_number - 1;  // Convert to 0-based

    if (idx < 0 || idx >= static_cast<int>(COVALENT_RADII.size())) {
        if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::warn("getCovalentRadius: Element " + std::to_string(atomic_number) +
                               " out of range");
        }
        return 1.0;  // Safe default
    }

    return COVALENT_RADII[idx];
}

void CNCalculator::addD3CNGradient(
    const std::vector<int>& atoms,
    const Matrix& geometry,
    const Vector& dEdcn,
    Matrix& gradient_out,
    double k1,
    double k2,
    double distance_unit_to_bohr,
    double cn_cutoff_bohr, int threads)
{
    // Reference: s-dftd3/src/dftd3/ncoord.f90 (add_coordination_number_derivs)
    // D3 exponential counting function:
    //   count_ij = 1 / (1 + exp(-k1 * (k2 * r0 / r_ij - 1)))
    //   r0 = rcov_i + rcov_j  (in Angstrom, same units as geometry)
    //
    // Derivative:
    //   d(count)/dr = -count * (1-count) * k1 * k2 * r0 / r^2
    //
    // Chain rule into Cartesian gradient:
    //   dE/dR_i = sum_j (dE/dCN_i + dE/dCN_j) * d(count)/dr * (R_i - R_j) / r
    //
    // Apply the SAME 25-Bohr real-space cutoff as calculateD3CN (tblite's d3
    // dispersion cutoff) so the CN derivative is consistent with the (cut) CN
    // used in the energy.
    const double cn_cutoff_ang = (cn_cutoff_bohr > 0.0)
        ? cn_cutoff_bohr * CurcumaUnit::Length::BOHR_TO_ANGSTROM
        : 0.0;

    const int natoms = static_cast<int>(atoms.size());
    if (gradient_out.rows() != natoms || gradient_out.cols() != 3)
        gradient_out = Eigen::MatrixXd::Zero(natoms, 3);

    // every atom collects its own gradient over all partners, in the order of a loop over pairs: the same bits as that loop for any
    // number of threads (Dec 2026)
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) if (threads > 1) schedule(static)
#endif
    for (int i = 0; i < natoms; ++i) {
        int elem_i = atoms[i] - 1;
        if (elem_i < 0 || elem_i >= static_cast<int>(COVALENT_RADII.size()))
            continue;
        double rcov_i = COVALENT_RADII[elem_i];
        Eigen::RowVector3d own = gradient_out.row(i);

        for (int j = 0; j < natoms; ++j) {
            if (j == i) continue;
            int elem_j = atoms[j] - 1;
            if (elem_j < 0 || elem_j >= static_cast<int>(COVALENT_RADII.size()))
                continue;
            double rcov_j = COVALENT_RADII[elem_j];

            Eigen::Vector3d pos_i = geometry.row(i);
            Eigen::Vector3d pos_j = geometry.row(j);
            Eigen::Vector3d rij = pos_i - pos_j;
            double r = rij.norm();
            if (r < 1e-10) continue;
            if (cn_cutoff_ang > 0.0 && r > cn_cutoff_ang) continue;

            double r0 = rcov_i + rcov_j;   // in Angstrom
            double arg = -k1 * (k2 * r0 / r - 1.0);
            double expterm = std::exp(arg);
            double count = 1.0 / (1.0 + expterm);

            // d(count)/dr = -count * (1-count) * k1 * k2 * r0 / r^2
            double dcount_dr = -count * (1.0 - count) * k1 * k2 * r0 / (r * r);

            double factor = (dEdcn(i) + dEdcn(j)) * dcount_dr / r;
            Eigen::Vector3d grad = factor * rij * distance_unit_to_bohr;
            own += grad.transpose();
        }
        gradient_out.row(i) = own;
    }
}

std::vector<double> CNCalculator::calculateGFNFFCN(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double cn_cutoff_bohr,
    double cn_accuracy,
    double kn,
    double cnmax,
    const PBCUtils::OrthoCell* cell)
{
    /**
     * P2b (Apr 2026): Configurable CN calculation with three modes:
     *
     * 1. Neighbor-list mode (cn_cutoff_bohr > 0):
     *    Build neighbor list with cutoff radius, then compute CN only for neighbors.
     *    O(N*k) where k = average number of neighbors within cutoff.
     *    Default cutoff: 6.0 Bohr (captures all significant erf contributions).
     *
     * 2. Accuracy-based threshold mode (cn_cutoff_bohr = 0, cn_accuracy > 0):
     *    Fortran formula: cnthr = 100.0 - log10(accuracy) * 50.0
     *    threshold = cnthr Bohr². Standard O(N²) loop with skip.
     *
     * 3. Full reference mode (cn_cutoff_bohr = 0, cn_accuracy = 0):
     *    No cutoff, full O(N²) calculation. For verification only.
     */

    // Mode selection
    // Nov 2026 (A2): with a periodic cell mode 1 is the periodic neighbour-list pass.
    if (cn_cutoff_bohr > 0.0 && cell != nullptr && cell->active) {
        return calculateGFNFFCNWithNeighbors(atoms, geometry_bohr, cn_cutoff_bohr, kn, cnmax,
            nullptr, 1, cell).cn_values;
    }
    if (cn_cutoff_bohr > 0.0) {
        // ============================================================
        // MODE 1: Neighbor-list with cutoff (fast, O(N*k))
        // ============================================================
        // Claude Generated (Dec 16, 2026, lgfnff LG0c): this branch built the list inside
        // '#pragma omp parallel for' with neighbors[i].push_back(j) AND neighbors[j].push_back(i),
        // i.e. row i wrote into the vector of atom j that another thread owned (data race, the
        // comment claimed the opposite). With one thread the list of atom a was every k < a
        // ascending, then every j > a ascending (fully ascending), and the CN sum ran in that order.
        // calculateGFNFFCNWithNeighbors() builds exactly that list without a race (serial pass, or
        // per-row upper lists merged in row order) and sums with the same statements, so the result
        // is bitwise the one-thread result of the former code for every thread count.
        return calculateGFNFFCNWithNeighbors(atoms, geometry_bohr, cn_cutoff_bohr, kn, cnmax,
            nullptr, 1, nullptr).cn_values;

    } else {
        // ============================================================
        // MODE 2 (cn_accuracy > 0): Fortran accuracy-based threshold (O(N²) with skip)
        // MODE 3 (cn_accuracy <= 0): full O(N²) reference mode (threshold 1e30)
        // ============================================================
        const double threshold = gfnffAccuracyThresholdSqBohr(cn_accuracy);  // Bohr²
        return calculateGFNFFCN(atoms, geometry_bohr, threshold, kn, cnmax, nullptr, cell);
    }
}

double CNCalculator::gfnffAccuracyThresholdSqBohr(double cn_accuracy)
{
    // Claude Generated (Nov 2026, A2). Reference: gfnff_param.f90:551, cnthr = 100 - log10(acc)*50.
    if (cn_accuracy > 0.0)
        return 100.0 - std::log10(cn_accuracy) * 50.0;
    return 1e30;  // effectively no cutoff
}

// WP-D Stage C (May 2026): single-pass CN + cn_raw + symmetric neighbor list.
// Consolidates the neighbor-list build and CN computation from Mode 1 and also
// captures the pre-log raw CN needed by calculateCoordinationNumberDerivatives.
CNCalculator::CNResult CNCalculator::calculateGFNFFCNWithNeighbors(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double cn_cutoff_bohr,
    double kn,
    double cnmax,
    CxxThreadPool* pool,
    int threads,
    const PBCUtils::OrthoCell* cell)
{
    const int natoms = static_cast<int>(atoms.size());
    if (cell != nullptr && cell->active)
        return calculateGFNFFCNWithNeighborsPeriodic(atoms, geometry_bohr, cn_cutoff_bohr, kn, cnmax,
            pool, threads, *cell);

    std::vector<double> rcov_bohr(natoms, 0.0);
    for (int i = 0; i < natoms; ++i)
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);

    CNResult result;
    result.cn_values.resize(natoms, 0.0);
    result.cn_raw.resize(natoms, 0.0);
    result.neighbors.resize(natoms);
    result.cutoff_sq = cn_cutoff_bohr * cn_cutoff_bohr;
    const double cutoff_sq = result.cutoff_sq;

    // Oct 2026: parallel over rows, bitwise equal to the former serial pass for any thread count.
    // (a) Upper-triangle scan exactly as before (pair i < j, dist_sq from x_i - x_j), rows striped
    //     over the pool; each row i collects its partners j > i in ascending order in upper[i].
    // (b) Serial O(pairs) merge: neighbors[i] = {k < i : i in upper[k]} (ascending k, because k
    //     is visited in ascending order) followed by upper[i]. This is the order the serial build
    //     produced with its two push_backs per pair, so the CN sum below runs over the partners in
    //     the same order.
    // (c) CN per row (unchanged expressions), rows striped over the pool.
    const int T = (pool && threads > 1 && natoms > 64) ? std::min(threads, natoms) : 1;
    // Claude Generated (Dec 16, 2026, lgfnff LG1a): from lgfnffGridMinAtoms() atoms the pair scan takes
    // its candidates from an OrderedPairGrid (superset within the cutoff, ascending). Each row i keeps
    // the partners j != i that pass the test of the scan above, evaluated as for the pair (min, max)
    // (dx = x_min - x_max), in ascending j: the list the serial pass builds (k < i ascending, then
    // j > i ascending), so the CN sum below and everything that reads the list are bitwise unchanged.
    OrderedPairGrid grid;
    const bool use_grid = natoms >= lgfnffGridMinAtoms(kLgfnffGridMinAtomsCN) && grid.build(geometry_bohr, cn_cutoff_bohr);
    if (T == 1 && !use_grid) {
        // Serial: the original single pass (no merge step, no extra lists).
        for (int i = 0; i < natoms; ++i) {
            if (rcov_bohr[i] == 0.0) continue;
            Eigen::Vector3d pos_i = geometry_bohr.row(i);
            for (int j = i + 1; j < natoms; ++j) {
                if (rcov_bohr[j] == 0.0) continue;
                double dx = pos_i(0) - geometry_bohr(j, 0);
                double dy = pos_i(1) - geometry_bohr(j, 1);
                double dz = pos_i(2) - geometry_bohr(j, 2);
                double dist_sq = dx*dx + dy*dy + dz*dz;
                if (dist_sq < cutoff_sq) {
                    result.neighbors[i].push_back(j);
                    result.neighbors[j].push_back(i);
                }
            }
        }
    }

    std::vector<std::vector<int>> upper(T > 1 ? natoms : 0);
    auto upper_worker = [&](int t_id, int T) {
        for (int i = t_id; i < natoms; i += T) {
            if (rcov_bohr[i] == 0.0) continue;
            Eigen::Vector3d pos_i = geometry_bohr.row(i);
            std::vector<int>& up = upper[i];
            for (int j = i + 1; j < natoms; ++j) {
                if (rcov_bohr[j] == 0.0) continue;
                double dx = pos_i(0) - geometry_bohr(j, 0);
                double dy = pos_i(1) - geometry_bohr(j, 1);
                double dz = pos_i(2) - geometry_bohr(j, 2);
                double dist_sq = dx*dx + dy*dy + dz*dz;
                if (dist_sq < cutoff_sq) {
                    up.push_back(j);
                }
            }
        }
    };

    auto cn_worker = [&](int t_id, int T) {
        for (int i = t_id; i < natoms; i += T) {
            if (rcov_bohr[i] == 0.0) continue;
            // Compute CN iterating only neighbors — capture cn_raw before log-compression
            double cn_raw_i = 0.0;
            for (int j : result.neighbors[i]) {
                double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
                double rcov_ij = rcov_bohr[i] + rcov_bohr[j];
                double dr = (dist - rcov_ij) / rcov_ij;
                cn_raw_i += 0.5 * (1.0 + curcuma_erf(kn * dr));
            }
            result.cn_raw[i] = cn_raw_i;
            result.cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax))
                                - curcuma_log(1.0 + curcuma_exp(cnmax - cn_raw_i));
        }
    };

    auto run = [&](auto& worker) {
        if (T > 1) {
            std::vector<std::future<void>> futures;
            futures.reserve(T - 1);
            for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(worker, t, T));
            worker(0, T);
            for (auto& f : futures) f.get();
        } else {
            worker(0, 1);
        }
    };

    auto grid_worker = [&](int t_id, int T) {
        std::vector<int> cand;
        std::vector<uint64_t> scratch;
        for (int i = t_id; i < natoms; i += T) {
            if (rcov_bohr[i] == 0.0) continue;
            grid.candidates(i, OrderedPairGrid::Side::All, cand, scratch);
            std::vector<int>& nb = result.neighbors[i];
            for (int j : cand) {
                if (rcov_bohr[j] == 0.0) continue;
                const int a = i < j ? i : j, b = i < j ? j : i;
                double dx = geometry_bohr(a, 0) - geometry_bohr(b, 0);
                double dy = geometry_bohr(a, 1) - geometry_bohr(b, 1);
                double dz = geometry_bohr(a, 2) - geometry_bohr(b, 2);
                double dist_sq = dx*dx + dy*dy + dz*dz;
                if (dist_sq < cutoff_sq) {
                    nb.push_back(j);
                }
            }
        }
    };

    if (use_grid) {
        run(grid_worker);
    } else if (T > 1) {
        run(upper_worker);
        std::vector<int> nlower(natoms, 0);
        for (int k = 0; k < natoms; ++k)
            for (int j : upper[k]) ++nlower[j];
        for (int i = 0; i < natoms; ++i)
            result.neighbors[i].reserve(nlower[i] + upper[i].size());
        for (int k = 0; k < natoms; ++k)
            for (int j : upper[k]) result.neighbors[j].push_back(k);
        for (int i = 0; i < natoms; ++i)
            result.neighbors[i].insert(result.neighbors[i].end(), upper[i].begin(), upper[i].end());
    }
    run(cn_worker);

    return result;
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A2): periodic variant of
// calculateGFNFFCNWithNeighbors(). Same counting function (gfnff_cn.f90:66-126, erf form with
// the log compression), every pair distance taken with the orthorhombic minimum image
// (Allen & Tildesley Sec. 1.6.3; PBCUtils::minimumImageOrtho, the rint arithmetic of the GPU
// applyMIC). Neighbours come from a periodic SpatialCellList (cell size >= cutoff, cells wrap
// around), the pair test is the strict dist_sq < cutoff_sq of the non-periodic pass. Because
// cutoff < L_min/2 (checked by GFNFF::configurePeriodicCell), at most one image of j lies within
// the cutoff of i, so neighbors[i] holds each j once; it is sorted ascending, the order of the
// non-periodic list, and the per-atom sums do not depend on the thread count.
CNCalculator::CNResult CNCalculator::calculateGFNFFCNWithNeighborsPeriodic(
    const std::vector<int>& atoms,
    const Eigen::MatrixXd& geometry_bohr,
    double cn_cutoff_bohr,
    double kn,
    double cnmax,
    CxxThreadPool* pool,
    int threads,
    const PBCUtils::OrthoCell& cell)
{
    const int natoms = static_cast<int>(atoms.size());

    std::vector<double> rcov_bohr(natoms, 0.0);
    for (int i = 0; i < natoms; ++i)
        rcov_bohr[i] = GFNFFParameters::gfnff_cn_rcov_bohr(atoms[i]);

    CNResult result;
    result.cn_values.resize(natoms, 0.0);
    result.cn_raw.resize(natoms, 0.0);
    result.neighbors.resize(natoms);
    result.cutoff_sq = cn_cutoff_bohr * cn_cutoff_bohr;
    const double cutoff_sq = result.cutoff_sq;
    if (natoms == 0 || !(cn_cutoff_bohr > 0.0))
        return result;

    SpatialCellList cells;
    cells.build(geometry_bohr, cn_cutoff_bohr, cell);

    const int T = (pool && threads > 1 && natoms > 64) ? std::min(threads, natoms) : 1;
    auto worker = [&](int t_id, int T) {
        for (int i = t_id; i < natoms; i += T) {
            if (rcov_bohr[i] == 0.0) continue;
            std::vector<int>& nb = result.neighbors[i];
            // The cell list filters with r2 <= cutoff^2; the strict test below is the one of the
            // non-periodic pass, applied to the same minimum-image vector.
            cells.forEachNeighbor(i, cutoff_sq, [&](int j, double) {
                if (rcov_bohr[j] == 0.0) return;
                double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                PBCUtils::applyMinimumImageOrtho(cell, dx, dy, dz);
                if (dx * dx + dy * dy + dz * dz < cutoff_sq)
                    nb.push_back(j);
            });
            std::sort(nb.begin(), nb.end());

            double cn_raw_i = 0.0;
            for (int j : nb) {
                double dx = geometry_bohr(i, 0) - geometry_bohr(j, 0);
                double dy = geometry_bohr(i, 1) - geometry_bohr(j, 1);
                double dz = geometry_bohr(i, 2) - geometry_bohr(j, 2);
                PBCUtils::applyMinimumImageOrtho(cell, dx, dy, dz);
                double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                double rcov_ij = rcov_bohr[i] + rcov_bohr[j];
                double dr = (dist - rcov_ij) / rcov_ij;
                cn_raw_i += 0.5 * (1.0 + curcuma_erf(kn * dr));
            }
            result.cn_raw[i] = cn_raw_i;
            result.cn_values[i] = curcuma_log(1.0 + curcuma_exp(cnmax))
                                - curcuma_log(1.0 + curcuma_exp(cnmax - cn_raw_i));
        }
    };

    if (T > 1) {
        std::vector<std::future<void>> futures;
        futures.reserve(T - 1);
        for (int t = 1; t < T; ++t) futures.push_back(pool->enqueue(worker, t, T));
        worker(0, T);
        for (auto& f : futures) f.get();
    } else {
        worker(0, 1);
    }
    return result;
}
