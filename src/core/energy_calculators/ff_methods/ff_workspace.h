/*
 * <FFWorkspace - Unified Force Field Workspace for Curcuma>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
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
 * Claude Generated (March 2026): Unified workspace replacing ForceField+ForceFieldThread
 * for GFN-FF calculations. Single shared workspace with per-partition accumulators.
 *
 * Architecture:
 *   T=1: Direct function calls, zero pool overhead
 *   T>1: pool->enqueue() per partition, barrier between phases, reduce at end
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF)
 */

#pragma once

#include "src/core/global.h"
#include <limits>
#include "gfnff_parameters.h"
#include "ff_terms.h"  // Bond, Angle, Dihedral, Inversion, vdW, EQ, CNDerivStore, GeoGradMatrix
#include "gfnff_param_tables.h"  // Claude Generated (Sep 2026): runtime gen scalars
#include "rev_bond_order.h"      // Claude Generated (Sep 2026): rev-gfnff stage 1 switching functions
#include "src/tools/pbc_utils.h"  // PBCUtils::OrthoCell (Nov 2026, A1)
#include "src/tools/cell_geometry.h"  // PBCUtils::CellGeometry (Dec 2026, skewed cells)
#include "pme.h"                // PmeHostOps (Dec 19, 2026)
#include "ewald.h"                // curcuma::ewald::EwaldSum, periodic GFN-FF Coulomb (Nov 2026, B2)
#include "eeq_phase2_reg.h"       // eeq_phase2_reg (Dec 4, 2026)

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#include <Eigen/Dense>
#include <array>
#include <functional>
#include <unordered_map>
#include <Eigen/Sparse>

#include <functional>
#include <future>
#include <memory>
#include <vector>

/**
 * @brief Energy components for all force field terms
 *
 * Claude Generated (March 2026): Replaces scattered double members
 * in ForceFieldThread. Provides reset() and operator+= for reduction.
 */
struct FFEnergyComponents {
    double bond = 0, angle = 0, dihedral = 0, inversion = 0;
    double dispersion = 0;
    double vdw = 0, rep = 0;                    // UFF/QMDFF LJ non-bonded (attractive/repulsive)
    double bonded_rep = 0, nonbonded_rep = 0;   // GFN-FF exponential repulsion
    double coulomb = 0, hbond = 0, xbond = 0;
    double atm = 0, batm = 0, stors = 0;
    double hbcoop = 0;                          // adjacent-H-bond cooperativity term (Claude Generated, Nov 2026, rev-gfnff; own component like atm)
    double hbq = 0;                             // charge-assisted H-bond term for ionic donors/acceptors (Claude Generated, Nov 2026, rev-gfnff, opt-in)
    double ionq2 = 0;                           // ion-pair contact term -k |Q_A Q_B| S(N_AB) between oppositely charged fragments (Claude Generated, Nov 2026, rev-gfnff, opt-in)
    double over_coord = 0;                      // rev-gfnff stage 1: over-coordination penalty (Sep 2026)
    double sqe_hardness = 0;                    // rev-gfnff stage 2: bond hardness 1/2 kappa_ij p_ij^2 (Sep 2026)
    // Claude Generated (Nov 2026, A3c): homogeneous long-range D4 tail, periodic cell only (0 otherwise);
    // set in postProcess() from setDispersionTail(), not by a kernel
    double disp_tail = 0;
    // Claude Generated (May 2026, HB-investigation): per-case HB diagnostic split.
    // Sum of cases equals hbond. Counts compare against Fortran nhb1/nhb2.
    double hbond_case1 = 0, hbond_case2 = 0, hbond_case3 = 0, hbond_case4 = 0;
    int hbond_case1_count = 0, hbond_case2_count = 0, hbond_case3_count = 0, hbond_case4_count = 0;
    // Claude Generated (Nov 2026, hb_cooperativity): the cooperative part c S E_HB summed over the triples; it is
    // already contained in hbond (and in the per-case split), so it is NOT added by total(). 0 with the switch off.
    double hbond_coop = 0;
    /// Claude Generated (Nov 2026, TODO #35, rev_cation_induction_k): the cation-ligand induction part, already
    /// contained in coulomb (second-order electrostatics), NOT added by total(). 0 with the switch off.
    double cation_ind = 0;
    /// Claude Generated (Nov 2026, TODO #35, rev_cation_wall born): the Born-Mayer cation-ligand wall, contained in
    /// nonbonded_rep, NOT added by total(). 0 with the switch off.
    double cation_wall = 0;
    /// Claude Generated (Dec 4, 2026, eeq_phase2_reg): the Phase-2 EEQ short-contact regularisation, contained in
    /// coulomb, NOT added by total(). 0 with the switch off.
    double eeq_reg = 0;

    void reset() {
        bond = angle = dihedral = inversion = 0;
        dispersion = 0;
        vdw = rep = 0;
        bonded_rep = nonbonded_rep = 0;
        coulomb = hbond = xbond = 0;
        atm = batm = stors = 0;
        hbcoop = 0;
        hbq = 0;
        ionq2 = 0;
        over_coord = 0;
        sqe_hardness = 0;
        disp_tail = 0;
        hbond_case1 = hbond_case2 = hbond_case3 = hbond_case4 = 0;
        hbond_case1_count = hbond_case2_count = hbond_case3_count = hbond_case4_count = 0;
        hbond_coop = 0;
        cation_ind = 0;
        cation_wall = 0;
        eeq_reg = 0;
    }

    FFEnergyComponents& operator+=(const FFEnergyComponents& o) {
        bond += o.bond; angle += o.angle; dihedral += o.dihedral;
        inversion += o.inversion; dispersion += o.dispersion;
        vdw += o.vdw; rep += o.rep;
        bonded_rep += o.bonded_rep; nonbonded_rep += o.nonbonded_rep;
        coulomb += o.coulomb; hbond += o.hbond; xbond += o.xbond;
        atm += o.atm; batm += o.batm; stors += o.stors;
        hbcoop += o.hbcoop;
        hbq += o.hbq;
        ionq2 += o.ionq2;
        over_coord += o.over_coord;
        sqe_hardness += o.sqe_hardness;
        disp_tail += o.disp_tail;
        // Claude Generated (May 2026, HB-investigation): per-case reduction
        hbond_case1 += o.hbond_case1; hbond_case2 += o.hbond_case2;
        hbond_case3 += o.hbond_case3; hbond_case4 += o.hbond_case4;
        hbond_case1_count += o.hbond_case1_count;
        hbond_case2_count += o.hbond_case2_count;
        hbond_case3_count += o.hbond_case3_count;
        hbond_case4_count += o.hbond_case4_count;
        hbond_coop += o.hbond_coop;
        cation_ind += o.cation_ind;
        cation_wall += o.cation_wall;
        eeq_reg += o.eeq_reg;
        return *this;
    }

    double total() const {
        return bond + angle + dihedral + inversion + dispersion +
               vdw + rep +
               bonded_rep + nonbonded_rep + coulomb + hbond + xbond +
               atm + batm + stors + over_coord + sqe_hardness + hbcoop + hbq + ionq2 + disp_tail;  // disp_tail last: + 0.0 leaves the sum unchanged without a cell
    }
};

/**
 * @brief Atomic virial tensor of the GFN-FF energy per term (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1)
 *
 * Xi_ab = -dE/d(eps_ab) under an affine strain of the cell AND all atoms at fixed fractional coordinates
 * (atomic virial: molecules are deformed with the cell). Each kernel contracts the positions it actually used
 * (its local minimum-image frame, see placeMinimumImage) with the gradient rows it wrote: Xi_ab -= x_a G_b, summed
 * over the atoms of the term; the sum of a term's gradient rows is zero, so the frame origin drops out. Pair terms
 * give Xi_ab -= d_a G_{j,b} with d = x_j - x_i (minimum image). The parts that are not a kernel sum (CN chain rule,
 * Ewald background terms, D4 tail) are added in postProcess(). Units: Eh. Only filled when setWantVirial(true);
 * the default path does not read or write it (kernels are instantiated without the virial code).
 *
 * V-LRC (Nov 2026): `tail_lrc` is NOT part of -dE/d(eps) of the model energy. It is the classical long-range
 * pressure correction of the pairs that cross the sharp D4 evaluation radius r_c under a strain (statistical
 * estimator for g(r) = 1 beyond r_c, derivation at FFWorkspace::postProcessVirial). total() stays the model
 * derivative (finite-difference gate pbc_virial); pressureTotal() = total() + tail_lrc is what the reported
 * pressure uses (tail_lrc is zero with pressure_lrc false).
 */
struct FFVirialComponents {
    Eigen::Matrix3d bond, angle, dihedral, inversion, stors;
    Eigen::Matrix3d dispersion;   ///< D4 (and D3) pair kernel
    Eigen::Matrix3d disp_tail;    ///< homogeneous tail: E_tail * I (fixed r_c, E_tail ~ 1/V)
    Eigen::Matrix3d tail_lrc;     ///< V-LRC: (3 E6_tail + 5 E8_tail)/3 * I, crossing-pair correction (not a model derivative)
    Eigen::Matrix3d hb_crossing;  ///< HB-X (Nov 2026): HB triples crossing the sharp search radii, shell estimator (not a model derivative)
    Eigen::Matrix3d xb_crossing;  ///< HB-X: the same for the XB triples (A-B list radius, X-B kernel radius)
    Eigen::Matrix3d repulsion;    ///< bonded + non-bonded repulsion
    Eigen::Matrix3d coulomb;      ///< Coulomb pair term (plain, or Ewald real + reciprocal)
    Eigen::Matrix3d coulomb_bg;   ///< Ewald neutralising and Gaussian background: (E_bg + E_gbg) * I
    Eigen::Matrix3d hbond, xbond, batm, atm;
    Eigen::Matrix3d hbcoop;       ///< adjacent-H-bond cooperativity term (Nov 2026)
    Eigen::Matrix3d hbq;          ///< charge-assisted H-bond term (Nov 2026)
    Eigen::Matrix3d ionq2;        ///< ion-pair contact term (Nov 2026, opt-in), pair virial of the minimum-image atom pairs
    Eigen::Matrix3d cn_bond, cn_dispersion, cn_coulomb; ///< CN chain rule, attributed as the gradient components are
    // Claude Generated (Nov 2026, rev-gfnff with a cell): the rev-gfnff terms that write the gradient on the main thread,
    // outside the bonded kernels (pair virial of the minimum-image pair vector, as virialPair). Zero for plain gfnff.
    Eigen::Matrix3d share;        ///< valence-share chain rule (applyValenceShareGradient); part of the bond energy
    Eigen::Matrix3d over_coord;   ///< over-coordination energy E_over (calcOverCoordination); SQE is refused with a cell

    void reset()
    {
        for (Eigen::Matrix3d* m : { &bond, &angle, &dihedral, &inversion, &stors, &dispersion, &disp_tail, &tail_lrc,
                 &hb_crossing, &xb_crossing, &repulsion, &coulomb, &coulomb_bg, &hbond, &xbond, &batm, &atm, &cn_bond,
                 &cn_dispersion, &cn_coulomb, &share, &over_coord, &hbcoop, &hbq, &ionq2 })
            m->setZero();
    }
    FFVirialComponents& operator+=(const FFVirialComponents& o)
    {
        bond += o.bond; angle += o.angle; dihedral += o.dihedral; inversion += o.inversion; stors += o.stors;
        dispersion += o.dispersion; disp_tail += o.disp_tail; tail_lrc += o.tail_lrc; repulsion += o.repulsion;
        hb_crossing += o.hb_crossing; xb_crossing += o.xb_crossing;
        coulomb += o.coulomb; coulomb_bg += o.coulomb_bg; hbond += o.hbond; xbond += o.xbond;
        batm += o.batm; atm += o.atm; cn_bond += o.cn_bond; cn_dispersion += o.cn_dispersion; cn_coulomb += o.cn_coulomb;
        share += o.share; over_coord += o.over_coord;
        hbcoop += o.hbcoop;
        hbq += o.hbq;
        ionq2 += o.ionq2;
        return *this;
    }
    /// Per-energy-term totals (kernel part plus its CN chain-rule part), matching the FFEnergyComponents fields;
    /// the bond total carries the valence-share chain rule (rev-gfnff, zero otherwise: + 0 leaves the sum unchanged)
    Eigen::Matrix3d bondTotal() const { return bond + cn_bond + share; }
    Eigen::Matrix3d dispersionTotal() const { return dispersion + disp_tail + cn_dispersion; }
    Eigen::Matrix3d coulombTotal() const { return coulomb + coulomb_bg + cn_coulomb; }
    /// -dE/d(eps) of the model energy (sum of the terms above; tail_lrc NOT included)
    Eigen::Matrix3d total() const
    {
        return bondTotal() + angle + dihedral + inversion + stors + dispersionTotal() + repulsion + coulombTotal()
            + hbond + xbond + batm + atm + over_coord + hbcoop + hbq + ionq2;
    }
    /// V-LRC: the virial of the reported pressure, total() + tail_lrc (bitwise total() when tail_lrc is zero);
    /// HB-X (Nov 2026): plus the HB/XB crossing estimators (zero with pressure_hb_crossing false: + 0.0 leaves it bitwise)
    Eigen::Matrix3d pressureTotal() const { return total() + tail_lrc + hb_crossing + xb_crossing; }
};

/**
 * @brief Per-term timing for FF energy calculation (CPU-sum across threads)
 *
 * Claude Generated (May 2026): Tracks ms spent in each calc* function.
 * Each accumulator owns one; reduce() sums them for CPU-sum timing display
 * in GFNFFEnergyReport.
 */
struct FFTermTimings {
    double bonds = -1, angles = -1, dihedrals = -1, inversions = -1, stors = -1;
    double dispersion = -1, bonded_rep = -1, nonbonded_rep = -1;
    double coulomb = -1, hbond = -1, xbond = -1, atm = -1, batm = -1;
    double hbcoop = -1;
    double hbq = -1;
    double ionq2 = -1;

    void reset() {
        bonds = angles = dihedrals = inversions = stors = -1;
        dispersion = bonded_rep = nonbonded_rep = -1;
        coulomb = hbond = xbond = atm = batm = -1;
        hbcoop = -1;
        hbq = -1;
        ionq2 = -1;
    }
    // Sum across partitions: -1 means "not measured" — only sum positive contributions.
    static void merge(double& dst, double src) {
        if (src < 0) return;
        if (dst < 0) dst = 0;
        dst += src;
    }
    FFTermTimings& operator+=(const FFTermTimings& o) {
        merge(bonds, o.bonds); merge(angles, o.angles);
        merge(dihedrals, o.dihedrals); merge(inversions, o.inversions);
        merge(stors, o.stors); merge(dispersion, o.dispersion);
        merge(bonded_rep, o.bonded_rep); merge(nonbonded_rep, o.nonbonded_rep);
        merge(coulomb, o.coulomb); merge(hbond, o.hbond); merge(xbond, o.xbond);
        merge(atm, o.atm); merge(batm, o.batm); merge(hbcoop, o.hbcoop); merge(hbq, o.hbq); merge(ionq2, o.ionq2);
        return *this;
    }
};

/**
 * @brief Per-partition accumulator for gradient and energy
 *
 * Claude Generated (March 2026): Each partition (thread) writes to its own
 * accumulator. After all partitions complete, accumulators are reduced.
 * For T=1, acc[0] IS the result (no reduce needed).
 */
struct FFAccumulator {
    GeoGradMatrix gradient;          ///< N×3 gradient accumulator (WP-G: RowMajor)
    /// rev-gfnff stage 1b: acc += scale * o for everything a bonded kernel writes (energies, gradient, dEdcn, components)
    Vector dEdcn;             ///< N dE/dCN for chain-rule
    Vector dEdcn_bond;        ///< N bond-only dE/dCN for per-component attribution
    Vector dEdshare;          ///< rev-gfnff 3a(ii): N dE/d(sum_i w_ik) of the valence share
    FFEnergyComponents energy;
    FFTermTimings timings;    ///< Claude Generated (May 2026): per-term ms (this partition only)

    // Optional per-component gradients (only allocated if store_components=true)
    GeoGradMatrix grad_bond, grad_angle, grad_torsion, grad_repulsion;
    GeoGradMatrix grad_coulomb, grad_dispersion, grad_hb, grad_xb, grad_batm, grad_atm, grad_hbcoop, grad_hbq, grad_ionq2;

    bool has_components = false;

    /// Claude Generated (Nov 2026, B2): periodic Coulomb (Ewald) of this partition. Real and reciprocal
    /// energies for the term report; coulomb_potentials (dE_pair/dq_i, size N) only when requested.
    double ewald_real = 0.0, ewald_recip = 0.0;
    double ewald_real_ms = 0.0, ewald_recip_ms = 0.0;  ///< P1 (Nov 2026): CPU time of the two Ewald parts in this partition
    Vector coulomb_potentials;
    /// N1 (Nov 2026): atomic virial of this partition; written only by the VIRIAL kernel instantiations
    FFVirialComponents virial;

    void reset(int natoms, bool do_gradient, bool store_components, bool want_potentials = false, bool want_virial = false) {
        energy.reset();
        timings.reset();
        ewald_real = ewald_recip = 0.0;
        ewald_real_ms = ewald_recip_ms = 0.0;
        if (want_virial)
            virial.reset();
        if (want_potentials) {
            if (coulomb_potentials.size() != natoms) coulomb_potentials.resize(natoms);
            coulomb_potentials.setZero();
        } else {
            coulomb_potentials.resize(0);
        }
        if (do_gradient) {
            if (gradient.rows() != natoms || gradient.cols() != 3)
                gradient.resize(natoms, 3);
            gradient.setZero();
            if (dEdcn.size() != natoms) dEdcn.resize(natoms);
            dEdcn.setZero();
            if (dEdcn_bond.size() != natoms) dEdcn_bond.resize(natoms);
            dEdcn_bond.setZero();
            if (dEdshare.size() != natoms) dEdshare.resize(natoms);
            dEdshare.setZero();
        }
        has_components = store_components;
        if (store_components && do_gradient) {
            auto resetMat = [&](GeoGradMatrix& m) {  // WP-G: lambda matches RowMajor member type
                if (m.rows() != natoms || m.cols() != 3) m.resize(natoms, 3);
                m.setZero();
            };
            resetMat(grad_bond); resetMat(grad_angle); resetMat(grad_torsion);
            resetMat(grad_repulsion); resetMat(grad_coulomb); resetMat(grad_dispersion);
            resetMat(grad_hb); resetMat(grad_xb); resetMat(grad_batm); resetMat(grad_atm); resetMat(grad_hbcoop); resetMat(grad_hbq); resetMat(grad_ionq2);
        }
    }
};

/**
 * @brief Index ranges for one partition into the master interaction lists
 *
 * Claude Generated (March 2026): Linear ranges (begin/end) for simple lists,
 * index vectors for three-body terms that need modulo-based distribution.
 */
/**
 * @brief rev-gfnff stage 1 settings of the workspace (Claude Generated, Sep 2026)
 *
 * Off by default: every kernel then evaluates exactly the GFN-FF expression. With
 * `enabled` the bonded terms are multiplied by the continuous bond order of their bonds,
 * the bonded/non-bonded repulsion of a pair is blended with the same weight, and the
 * over-coordination energy is added (docs/REV_GFNFF_ROADMAP.md, WP3; rev_bond_order.h).
 */
/**
 * @brief rev-gfnff stage 2: one split-charge pair of the current topology corner
 *
 * Claude Generated (Sep 2026), docs/REV_GFNFF_STAGE2.md. The charges themselves are solved
 * by EEQSolver::calculateSplitCharges(); the workspace only carries the resulting split
 * charge p of every pair so that the hardness energy and its r-derivative can be evaluated
 * on the same geometry as every other term:
 *
 *     E_sqe = sum_(ij) 1/2 kappa0_ij / b_ij(r) p_ij^2
 *     dE/dr = -1/2 p_ij^2 kappa0_ij / b_ij^2 db_ij/dr        (E is variational in p)
 *
 * b is the bond order of the E_over switch (RevSettings::R2 / bo2_width), so the pair term
 * grows without bound as the bond breaks — which is exactly what pins the charge back onto
 * the separating fragment.
 */
struct SqePairData {
    int i = -1, j = -1;    ///< the pair; p flows i -> j
    double p = 0.0;        ///< split charge (e), from the SQE solve of this corner
    double kappa0 = 0.0;   ///< 1/2 (kappa_Z(i) + kappa_Z(j)) in Eh
    /// rev-gfnff P3 (Claude Generated, Sep 23, 2026): flat excess-electron hardness x_ij kappa_x
    /// (Eh), added to kappa(b) with no b-derivative - the same number EEQSolver::SqePair carries.
    double kappa_x = 0.0;
    /// rev-gfnff P3 alternative "frac" (Claude Generated, Sep 23, 2026): fractional-charge
    /// correction factor c (see EEQSolver::SqePair::frac_c); E_x = 1/2 c K_ij(r) q_i q_j.
    double frac_c = 0.0;
    /// rev-gfnff P3 alternative "harris" (Claude Generated, Sep 24, 2026,
    /// _log/P2P3_HARRIS_STATUS.md): topological excess-electron count x_ij of the pair (0 = inert).
    /// Adds E = x_ij g(r_ij) (RevHarrisTable::harrisG) - never enters the charge solve.
    double harris_x = 0.0;
    /// rev_excess_bond_extend: the pair's b is revOrder(r / b_scale) (see EEQSolver::SqePair::b_scale)
    double b_scale = 1.0;
};

/// Claude Generated (Dec 19, 2026, RWP-Q Q35): modes of RevSettings::share_onium_counterion_mode
/// (PARAM rev_share_onium_counterion; test_cases/revgfnff_q35/PREREG.md section 2.2). The values 1-4 (en = Q34, any,
/// en_noparity_charged, en_neutral) failed Q34/Q35 and were removed on 2026-12-19 (commit 7cb77fd3 reproduces them); the
/// numbers stay unused so that the field values (plugin ABI 51) keep their meaning.
enum OniumCounterionMode : int {
    ONIUM_CI_OFF = 0,                 ///< off / false: b2, parity alternative always allowed
    ONIUM_CI_ANY_NEUTRAL = 5,         ///< any_neutral: Q_tot != 0 -> b2; else partner Z > 1 with rounded charge <= 0
    ONIUM_CI_ANY_Q = 6                ///< any_q: partner Z > 1, odd, centre-free, any rounded charge
};

struct RevSettings {
    bool enabled = false;
    bool bond_weight = true;      ///< bond well  x  b_ij
    bool term_weights = true;     ///< angle/torsion/inversion damping  x  product of bond weights
    /// Claude Generated (Nov 2026, opt-in rev_linear_guard): torsion/inversion x f(sin^2 of the angle that makes the
    /// dihedral / out-of-plane angle undefined), f = 1 above s2 = linear_guard_s2 (see linearGuard() in ff_workspace_gfnff.cpp)
    bool linear_guard = false;
    double linear_guard_s2 = 0.030153689607045786;  ///< sin^2(170 deg)
    bool blend_repulsion = true;  ///< E_rep = b E_bonded + (1-b) E_nonbonded on every pair that carries both sets
    bool over_coord = true;       ///< E_over,i = p_Z sp(sum_j b_ij BO_ij - Val_Z)^2
    /// rev-gfnff stage 3a(ii) (Sep 2026): valence share of the bond well,
    ///     E_ij = -k_b e^{-a dr^2} * w_ij * c_ij,   c_ij = 1/2 (f_i + f_j),
    ///     f_i = clip((Val_i - sum_{k != j} w_ik) / w_ij, 0, 1)   (C1 soft clip)
    /// with S = the term weight w of the pair (the same switch the well is multiplied with) and
    ///     Val_i = Val_Z(i) + softplus(sum_k shareClip(b_ik) - Val_Z(i))
    /// the HYPERVALENT-CORRECT effective valence: the nominal sigma valence plus a smooth,
    /// saturating term in the settled-partner count (b = the tight bond order). It equals the
    /// nominal valence bit-for-bit for every atom with at most Val_Z partners (all ordinary
    /// chemistry, saturated or not), so an ammonium, hydronium or perchlorate keeps c = 1 on its
    /// genuine bonds, while a migrating H that hangs two partial bonds off the same valence still
    /// shares them. Removes the missing valence conservation of pairwise wells: two wells that
    /// share one valence sum to one well's worth instead of two.
    bool valence_share = true;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Sep 14, 2026): the SMOOTH 1,3 proxy of the share
    /// - a pair does not claim valence for the bond order that leaks onto it from a SETTLED
    /// shared partner (g_p = shareClip(1 - sum_k sigma_ik sigma_jk), sigma = shareSettled(b)),
    /// which is what separates a 1,3 contact (the F...F pairs of a compressed BF4-) from the
    /// migrating pair of an exchange transition state without a discrete topology test. See the
    /// member documentation.
    /// DEFAULT OFF (measured, test_cases/revgfnff/_log/PROXY_STATUS.md): it fixes the BF4- probe
    /// exactly (0.0000 vs +569.70 kcal/mol), is FD-exact and preserves every bit-identity, but it
    /// gives a 1,3 contact pair the FULL well of its pair (c = 1) where the plain share suppresses
    /// it, and in hot react MD those wells appear and vanish -> max |dE_jump| 3331 vs 471 kJ/mol
    /// and 24 vs 3 events >= 50 kJ/mol on the 22-cell grid. So it is an opt-in experiment, not the
    /// default; the design decision it feeds is recorded in the vault note of
    /// docs/REV_GFNFF_ROADMAP.md.
    bool share_onethree = false;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Sep 15, 2026): hydrogen keeps its NOMINAL valence
    /// 1 in the share budget. The softplus budget Val_i = Val_Z + G(settled_i - Val_Z) is right for
    /// a hypervalent centre (an ammonium N really does carry four bonds) but wrong for hydrogen: an
    /// H between two partners is a 3c-2e bridge with ONE valence, and letting its budget grow to 2
    /// hands both of its partial wells a full share the moment the second partner's tight bond
    /// order crosses the settled window - a step change of the bond energy with no topology event
    /// (measured: c2h6/T2000 frame 16, Val(H) 1.06 -> 1.93 and the bond term -1.05 -> -1.52 Eh
    /// inside one 0.25 fs step, which then drives the pair to r = 0.56 a0 and 62 000 K). With the
    /// flag on, Val_H = Val_Z(H) = 1 exactly and its derivative channel is 0, so a bridging H
    /// shares its one valence between its two wells. Every other element is untouched.
    /// DEFAULT ON since Sep 18, 2026 (operator decision after FABLE_REVIEW_2 A.2); false
    /// reproduces the pre-Sep-18 behaviour.
    bool budget_fix_h = true;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Sep 18, 2026): the "conserving" share of
    /// FABLE_REVIEW_2 A.5, selected by -gfnff.rev_share_form conserving. Two changes at once,
    /// because neither works without the other (A.5 measured both halves separately):
    ///   (1) f_i = min(1, Val_i / S_i) per ATOM with S_i = sum_k w_ik g_ik, c_ij = f_i f_j.
    ///       The delivered rule is a LEFT-OVER rule, f_i = clip((Val_i - sum_{k != j} w_ik)/w_ij):
    ///       with w ~ 1 on every partner, one partner too many makes every pair of that atom see
    ///       "nothing left", so a 5-coordinate carbon hands out 0 of its 4 valences instead of
    ///       4/5 each. The conserving form satisfies sum_j f_i w_ij = min(Val_i, S_i) exactly.
    ///       The PRODUCT, not the mean: with the mean the rkt06 exchange TS pair gets c = 0.75
    ///       and the path breaks (A.5).
    ///   (2) the excess budget is granted by CHARGE, not by element:
    ///       Val_i = Val_Z + min(G(S_i - Val_Z), X_i), X_i = 0 for H and F, 1 for group 13,
    ///       6 - Val_Z for period >= 3 groups 15-17, and clip(Q_i) otherwise, with Q_i the
    ///       topological (phase-1 EEQ) charge of atom i plus that of its H partners in this
    ///       corner - a per-corner constant, so no chain rule runs through it and a change is
    ///       carried by the existing s-blend. What separates NH4+ (four real bonds) from
    ///       NH3 + H (no bond) is neither the element nor the geometry but the electron count,
    ///       and the only electron-count information a force field has is the charge.
    /// DEFAULT ON since Sep 19, 2026 (operator decision), together with share_donor_rule below -
    /// which is what made the flip possible: the dative/ylide regression that held it back
    /// (+73 to +110 kcal/mol on H3N-BH3, amine oxides, N-ylides) is 0.00 with the donor rule, and
    /// what the mode buys is the artificial radical adducts (class-C dev min -87..-107 -> -1.5..
    /// +0.0 kcal/mol) and the grid's per-step continuity (487 -> 72 events >= 50 kJ/mol over the
    /// 20 react-MD cells). `-gfnff.rev_share_form delivered` reproduces the old behaviour.
    bool share_conserving = true;
    /// rev-gfnff 3a(ii) "conserving": half-width of the C1 smooth min in Val/S units. The min is
    /// exactly 1 above 1 and exactly Val/S below 1 - a, so this only smooths the corner between.
    double share_min_width = 0.1;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Sep 19, 2026): the DONOR RULE of the conserving
    /// share, FABLE_REVIEW_2 A.5's open item and WORK_STATUS 3.8(1). The charge rule above cannot
    /// see a DATIVE bond: a dative bond puts a whole valence into the acceptor's empty orbital,
    /// but the donor's EEQ charge is ~+0.2, not +1, so X_i stays ~0.2 and all four wells of an
    /// amine borane's nitrogen are scaled by ~0.8 - measured as +73 to +110 kcal/mol on H3N-BH3,
    /// amine oxides and N-ylides, where the delivered rule is inert. The rule: atom i is granted
    /// X_i >= 1 if, IN THIS CORNER, it has a partner j that is either (a) a group-13 element
    /// (B, Al, ... - an empty p orbital, which no bond count can show) or (b) carries fewer
    /// partners than its own nominal sigma valence, i.e. a free coordination site (the amine
    /// oxide's one-coordinate O, the ylide's three-coordinate C). It is granted ON TOP of the
    /// charge rule (X_i = max(clip(Q_i), 1)), never below it, and only in the charge branch -
    /// group 13 and the period >= 3 expansion already have a larger cap. Both tests read the
    /// corner's own bond list, so this is a per-corner constant exactly like Q_i: no chain rule,
    /// and a change is carried by the existing s-blend. DEFAULT ON, and only read when
    /// share_conserving is on; -gfnff.rev_share_donor_rule false is the ablation arm.
    bool share_donor_rule = true;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Oct 17, 2026): the ONIUM RULE of the conserving
    /// share. An N with exactly 4 or an O with exactly 3 partners in this corner (Val_Z + 1) is an
    /// ammonium / oxonium centre and gets X_i >= 1, like the donor rule, provided that (a) the
    /// system is closed shell (uhf 0 and an even electron count, RevSettings::closed_shell), so
    /// NH3 + H, H2O + H keep X = 0, (b) no partner is a metal, (c) no partner itself carries
    /// more partners than its nominal valence (a bridging H, a halogen-bonded I/Br keeps the
    /// centre out), and (d) its bond-list component is a cation: rounded topological charge
    /// >= +1, or an odd electron count (the cation of a neutral ion pair). (d) keeps neutral
    /// one-component TS and zwitterions out and misses a dication with two counter-anions.
    /// The charge rule cannot see these centres: the +1 of NR4+ sits on the alkyl
    /// groups, not on N + H, and in a neutral ion pair GFN-FF assigns every fragment charge 0,
    /// so qgroup ~ 0 and the share scaled all four wells by 3/4 while E_over charged ~42 kcal/mol
    /// (IL16, S30L-CI 24/27/28, PArel, PA26, WATER27). Per-corner constant (bond list only), no
    /// chain rule. false = legacy (bit-identical to Option A). test_cases/revgfnff_share_onium/.
    bool share_onium_rule = true;
    /// rev-gfnff stage 3a(ii) (Claude Generated, Nov 18, 2026, prototype K1, opt-in): a third acceptor
    /// test of the donor rule (share_donor_rule). An N or O is a donor when a partner in this corner is a
    /// period >= 3 element of groups 15-17 (P, S, Cl, As, Se, Br, ..., I) that carries MORE partners than
    /// its nominal sigma valence: the lone pair of the N/O is the extra bond of a hypervalent (three-centre
    /// four-electron) acceptor, as in the halogen-bonded NH3...BrF and H3N...IF complexes of HAL59, where
    /// N-Br/N-I counts as a bond and N would otherwise get f = 3/4 on all four wells. Read only when
    /// share_donor_rule is on; per-corner constant like the other donor tests (no chain rule).
    /// false (default) = bitwise the state before. -gfnff.rev_share_halogen_donor.
    bool share_halogen_donor = false;
    /// rev-gfnff proton-transfer prototype P1 (Claude Generated, Nov 18, 2026, opt-in): the H-first
    /// conserving share. A hydrogen's single valence is split over its partners first (f_H from the plain
    /// sum S_H, as before); a non-H atom then counts an H partner j only by the fraction it receives:
    ///     S_i = sum_j w_ij g_ij h_j,   h_j = f_j if Z_j = 1 (and Z_i != 1), else 1.
    /// Bond-order conservation of a 3c-4e X-H-Y unit: each X-H half bond has order 1/2, so X is NOT
    /// over-coordinated by it. The plain sum counted the bridging H as a full partner of X, gave f_X < 1 and
    /// with c = f_X f_H scaled every spectator X-Z bond of the transition state as well (PX13 (H2O)2 TS:
    /// terminal O-H c = 2/3, bridging O-H c = 1/3 instead of 1 and 1/2). Read only with share_conserving and
    /// budget_fix_h; gradient through h_j = f_j(S_j) in applyValenceShareGradient. false (default) = bitwise
    /// the state before. -gfnff.rev_share_h_first.
    bool share_h_first = false;
    /// rev-gfnff proton-transfer prototype P2 (Claude Generated, Nov 18, 2026, opt-in): the halonium rule. A
    /// fluorine with exactly 2 partners in a closed-shell cationic bond-list component (conditions (a), (b),
    /// (d) of the onium rule; (c) is not applied, so a fluorine sharing a bridging H qualifies) gets the share
    /// cap X >= 1: R2F+ / RFH+ is isoelectronic with R2O and carries two genuine bonds (octet rule). Cl, Br,
    /// I already carry the period >= 3 octet-expansion cap. Per-corner constant (bond list), no chain rule.
    /// false (default) = bitwise the state before. -gfnff.rev_share_halonium_rule.
    bool share_halonium_rule = false;
    /// rev-gfnff RWP-Q Q34/Q35 (Claude Generated, Dec 19, 2026, opt-in): counter-ion check of the parity alternative of
    /// condition (d) of the onium and halonium rules. An odd-electron component with Qf < 1 is accepted as the cation of
    /// a neutral ion pair only when the corner bond list holds at least as many counter-anion candidates (odd electron
    /// count, no centre, an atom with Z > 1; any_neutral also Qf <= 0) as such components; otherwise none of them passes
    /// through parity (Qf >= 1 is untouched). Separates H3O + H (radical pair) from NH4+ Cl-. Modes (enum
    /// OniumCounterionMode): 0 off (default, bitwise the state before), 5 any_neutral (check only when Q_tot == 0, Q_tot =
    /// rounded sum of the topological charges), 6 any_q. -gfnff.rev_share_onium_counterion (String; JSON false = off).
    int share_onium_counterion_mode = 0;
    /// Claude Generated (Dec 19, 2026, RWP-Q Q35): system charge (GFNFF::m_charge), set with closed_shell; read only to check
    /// the rounded topological charge sum of the charge-gated counter-ion modes (warning once on a mismatch).
    int system_charge = 0;
    /// Claude Generated (Oct 17, 2026): uhf == 0 and (sum Z - charge) even; set per molecule by
    /// GFNFF::fillRevPerAtom(). Read only by the onium rule.
    bool closed_shell = true;
    /// rev-gfnff stage 3a(iii) (Claude Generated, Sep 18, 2026): the BOND WELL FORM.
    /// 0 = gauss (delivered, bit-identical), 1 = MG, 2 = erf-Morse. Both new forms are
    ///     E = -D (2y - y^2)
    /// with y = exp(-(a x + beta x^2)) (MG) or y = erfc((x - u)/sigma)/erfc(-u/sigma)
    /// (erf-Morse), x = r - r0. Both have E(r0) = -D and E'(r0) = 0 identically, and both are
    /// CURVATURE-PINNED: a (MG) resp. u (erf-Morse, by bisection) is chosen so that
    /// E''(r0) = 2 alpha |k_b|, the delivered Gaussian's own force constant. So r_min and the
    /// force constant are reproduced by construction and only the DEPTH (s = D/|k_b|) and the
    /// TAIL are fitted, per element pair, from the class-A reference scans (rev_well_table.h).
    /// The term weight w is NOT applied to these wells: they decay by themselves (the fit
    /// measures |E_pair| at the last grid point as median 0.000, max 0.69 kcal/mol), so
    /// multiplying by w would truncate the tail the fit just put there.
    /// 0 = gauss, 1 = mg, 2 = erfmorse, 3 = mg2, 4 = mg3 (the bond-order-resolved MG well), 5 = mixed, 6 = sigmapi (see below).
    /// DEFAULT 4 (MG3) since Sep 22, 2026 (operator decision; 1 = MG from Sep 19 to Sep 22).
    /// This in-class initializer is inert: GFNFF::setupRevSettings() assigns well_form
    /// unconditionally in the constructor, and the whole rev path is gated on `enabled`
    /// (false here), so plain -method gfnff cannot see this - verified, not assumed.
    int well_form = 4;
    /// rev-gfnff G0 work package 1 (Claude Generated, Nov 17, 2026): well_form 5 = 'mixed'. Every bond keeps the
    /// delivered Gaussian (form 0, bitwise the 'gauss' path) EXCEPT the element pairs in well_mixed_pairs (z1 <= z2),
    /// which take the mg3 well (same table, same order interpolation, same v3 H-O rows). A pair is selected for ALL its
    /// bond orders, so the choice never depends on the continuous order and needs no blend. well_mixed_depth_mg3 false
    /// pins the selected wells' depth to the Gaussian's, D = |k_b| (s = 1): the mg3 minimum (dr0) and curvature
    /// (ca^2 * 2 alpha |k_b|) are unchanged by that, only the depth and the anharmonic shape. well_mixed_hb carries the
    /// Gaussian's hydrogen-bond softening (egbond_hb, alpha -> (1 - 0.1 hb_cn_H) alpha) into the selected wells as
    /// a -> a sqrt(1 - 0.1 hb_cn_H), with its chain-rule gradient. docs/REV_GFNFF_STAGE3A.md section 2.7.
    std::vector<std::pair<int, int>> well_mixed_pairs = { { 1, 8 } };
    bool well_mixed_depth_mg3 = false;
    bool well_mixed_hb = true;
    /// rev_well_ionic_xh (Claude Generated, Dec 7, 2026, opt-in): form 7 only - an X-H pair of well_mixed_pairs adds the
    /// ionic part of Bond::rev_depth_scale (for X-H exactly rev_depth_scale - 1: no pi, ring or TM factor) to its depth s.
    bool well_mixed_ionic = false;
    /// bridge-ring rule (Claude Generated, Nov 18, 2026; forms 5-7, only with well_mixed_hb): an intramolecular
    /// X-H...B contact whose ring (H included, bond-graph distance donor..B + 2) has fewer than this many atoms does not
    /// soften the H-O core (too bent for the red shift). 0 = every contact softens (bitwise as before).
    int well_mixed_hb_min_ring = 0;
    /// rev-gfnff G0 third design (Claude Generated, Nov 18, 2026): well_form 6 = 'sigmapi', one form for every bond
    /// (docs/REV_GFNFF_STAGE3A.md section 2.8). With x = r - r0 (dynamic r0), u = x / R_cov (R_cov = rcov_i + rcov_j,
    /// element constants, so dE/dr0 = -dE/dr still holds for the CN chain rule) and S(u) the C2 smootherstep from
    /// well_switch_begin to well_switch_end:
    ///     E = (1 - S) [ w k_b exp(-alpha_eff x^2) - dD ] + S [ -D (2y - y^2) ],   y = exp(-a x),  a = sqrt(alpha_eff |k_b| / D)
    ///     D = |k_b| (1 + lambda (n - 1)) / n,   dD = D - |k_b|,   n = clamp(Bond::rev_order, 1, 3)
    /// (Morse 1929 for the tail, curvature 2 D a^2 = 2 alpha_eff |k_b| = the Gaussian's at r0; Pauling's bond-energy /
    /// bond-order relation for D with lambda = E_pi/E_sigma; GFN-FF's own |k_b| is linear in n, i.e. lambda = 1).
    double well_pi_weight = 0.70;
    double well_switch_begin = 0.20;
    double well_switch_end = 0.40;
    /// unused, ABI 49: was RWP-Q Q16 way 1 (PARAM rev_well_tail_match, the tail match on every form-6 bond), PARAM removed
    /// Dec 14, 2026; the field stays so that the FFWorkspace layout (plugin ABI 49) is unchanged. Never set, never read.
    bool well_tail_match = false;
    /// RWP-Q Q17 (Claude Generated, Dec 23, 2026; PARAM rev_well_tail_match_skip_h, preset b2): form 6 only, every bond WITHOUT
    /// a hydrogen end. The Morse range a is chosen so that the tail has recovered at x_e = well_switch_end R_cov the share
    /// 1 - exp(-alpha x_e^2) of its depth that the GFN-FF Gaussian recovers there: a = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e,
    /// instead of a = sqrt(alpha |k_b| / D) (Q16 tail match); a bond with an H end keeps the curvature-pinned a. Element-pair
    /// restriction, no new number (docs/REV_GFNFF_Q17_TAIL_MATCH_SKIP_H_2026-12-23.md).
    bool well_tail_match_skip_h = false;
    /// rev-gfnff 3b diagnostic: when >= 0, every bond's continuous order is replaced by this
    /// value before the order-resolved well table is read (PARAM rev_well_order_override).
    double well_order_override = -1.0;
    /// rev-gfnff H-O well row experiment (Claude Generated, Nov 11, 2026, docs/REV_GFNFF_STAGE3A.md): 2 = the shipped
    /// v2 rows (bit-identical), 3 = the re-solved H-O rows keyed on the oxygen's environment (water / C-bound / O,N-bound);
    /// PARAM rev_well_table v2|v3. Only H-O bonds are affected. The two overrides replace dr0 [A] resp. the curvature
    /// scale of EVERY H-O bond when > -8 (diagnostics for the solve, PARAMs rev_well_ho_dr0 / rev_well_ho_ca).
    int well_table = 2;
    double ho_dr0_override = -9.0;
    double ho_ca_override = -9.0;
    /// rev-gfnff stage 3a(ii) (Sep 2026): "an H is never sp" - an sp hydrogen is not treated as
    /// a bridging atom, so its bond keeps the full strength instead of the reference's 0.30
    /// scaling. See the comment at the rule in gfnff_method.cpp.
    /// SUPERSEDED by h_scope/h_scope_h1 below (FABLE_BOND_STATE_2.md sec 7.6, "Q5"): this flag
    /// stays as its own, narrower, independent mechanism (see the note at h_scope) rather than
    /// being removed or aliased, since it is the only handle left when h_scope_h1 is off.
    bool h_not_sp = true;
    /// rev-gfnff proton-transfer prototype P3 (Claude Generated, Nov 18, 2026, opt-in): the halogen analogue of
    /// h_not_sp. The reference reads a 2-coordinate (sp) halogen as a BRIDGING atom and scales both of its bonds
    /// to 0.50 (Cl, Br, I) resp. 0.30 (F) of bstren[1] (gfnff_ini.f90:1170-1201) - a crude valence share. With
    /// the conserving share on, the valence of such a halogen is already accounted (Cl/Br/I octet cap, F by
    /// share_halonium_rule / share_h_first), and the 0.30/0.50 scale doubles the penalty (PX13 (HF)n TS: wells
    /// 0.30 of the free H-F AND c = 1/4). With this flag the scale is skipped when neither the halogen nor any
    /// of its partners is a metal (the Al2Cl6-type bridges stay outside the share, share_metal_pairs, and keep
    /// the reference scale). Topology constant (bond strength), no gradient term. false (default) = bitwise the
    /// state before. -gfnff.rev_x_bridge_share.
    bool x_bridge_share = false;
    /// rev-gfnff Q5 (Claude Generated, Sep 2026; FABLE_BOND_STATE_2.md sec 7.6, "H-scope"):
    /// master switch for the hydrogen-perception rule set. A hydrogen bridging two partners
    /// (an X-H-Y 3c-4e/3c-2e bond, a geminal migrating H) is today given hyb = 1 ("sp") by
    /// determineHybridizationFortran, which lets it trigger four rules meant for a genuine sp
    /// centre: the bsmat[1][*] bond-strength column (1.3234x instead of the terminal-H
    /// bsmat[hyb_X][0]), 3-ring membership through the H-H/X-H edges of a bridge triangle
    /// (ringf 1.18 plus, for a bridging carbon, the sibling AND bridging C-H fxh 1.05), an
    /// angle centred on the bridging H with theta0 = 180 deg (a bent bridge is then penalised
    /// towards linear), and counting as an sp/sp2 "picon" neighbour for pi-conjugation. All
    /// four are geometry-free per-corner constants (element + partner count + ring/pi
    /// membership of the CORNER's own bond list), so a change is carried by the existing
    /// s-blend exactly like every other corner quantity - no new derivative. Measured
    /// (test_cases/revgfnff/_log/H_SCOPE_IMPL_STATUS.md): FHF- De -120.6 -> -76.9 kcal/mol
    /// (known ~-45; plain gfnff -74.9), CH5+ probe +70.9..+87.8 kcal/mol, rkt06 (14-point
    /// collinear H+H2 path) exactly 0.00 change at every point (H-H bond strength is a pure
    /// Z==1&&Z==1 check, independent of hybridization, and the bridging angle is exactly 180
    /// deg by symmetry there). DEFAULT OFF: bit-identical over GMTKN55+MOR41+S30L-CI (2647
    /// structures) when off; touches exactly the 80 structures with a genuinely 2+-coordinate
    /// hydrogen (FABLE_BOND_STATE_2.md sec 7.6/7.3) when on, none other. Sub-switches
    /// h_scope_h1/h2/r1 below are ablation arms, read only when this is true; a hydrogen never
    /// counting as a picon neighbour (the design's "P1") is a structural CONSEQUENCE of h1 (a
    /// hydrogen with hyb forced to 0 can never satisfy the hyb==1||2 picon test) and has no
    /// separate switch - there is no independent code path to gate.
    bool h_scope = false;
    /// rev-gfnff Q5 "H1": every atom with Z == 1 gets hyb = 0, whatever its partner count (the
    /// grp == 1 branch in determineHybridizationFortran stays reachable for Li/Na/K - this
    /// tests the ELEMENT, not the periodic group). Subsumes h_not_sp for real hydrogen (once
    /// hyb(H) is forced to 0 it can never equal 1, so the is_bridge/0.30-scaling block that
    /// h_not_sp guards becomes structurally unreachable for Z==1, independent of h_not_sp's own
    /// value). DEFAULT true (only read when h_scope is true).
    bool h_scope_h1 = true;
    /// rev-gfnff Q5 "H2": no GFN-FF angle term is ever centred on a Z==1 atom. Required
    /// together with h1 - h1 alone (hyb(H) = 0) gives a spurious tetrahedral theta0 = 109.5 deg
    /// at the bridging H, which was tried and rejected once already (see the note at
    /// determineHybridizationFortran's return). DEFAULT true (only read when h_scope is true).
    bool h_scope_h2 = true;
    /// rev-gfnff Q5 "R1": ring enumeration excludes every Z==1 atom entirely - no ringf and no
    /// 3-ring fxh correction reaches ANY bond of a hydrogen-bridged ring, including the
    /// bridging bonds themselves (FABLE_BOND_STATE_2.md sec 7.6 found this must apply to the
    /// bridging C-H too, not just its siblings: fxh is keyed on the CARBON's ring membership,
    /// so excluding H from ring perception clears it for every C-H of that carbon at once).
    /// DEFAULT true (only read when h_scope is true).
    bool h_scope_r1 = true;
    bool blend = true;            ///< stage 1b: dual-topology blending of the bonded terms over a transition
    double bo_center = 2.0;       ///< term WEIGHT switch: R = f_b (rcov_i + rcov_j) fat_i fat_j (wide: the well decays by itself)
    double bo_width = -7.5;       ///< k of the weight switch (negative: w -> 1 inside R)
    double w_join = 0.05;         ///< the react scan's join weight (rev_bo_form): the TERM weight is (w - w_join)/(1 - w_join) clamped, so a pair joins and leaves the lists at exactly zero weight (Sep 12, 2026: the join used to cost 1-5 kJ/mol, the dominant NVE drift)
    double bo2_center = 1.4;      ///< BOND ORDER switch for E_over (Sep 12, 2026: softened from 1.3/-16, which sat inside the thermal amplitude of X-H bonds and made E_over a stiff wall at 0.5 fs)
    double bo2_width = -6.0;      ///< k of the bond-order switch (softened Sep 12, 2026 for 0.5 fs stability)
    double bo3_center = 1.6;      ///< stage 1b TRANSITION coordinate switch: the neighbour re-parametrisation of a topology change blends in over rev_tr_begin..rev_tr_end of this order, i.e. between 1.63x (1,3 pairs read 0.02) and 1.31x (equilibrium bonds read > 0.95)
    double bo3_width = -8.0;      ///< k of the transition switch (-5 was tried for 0.5 fs and was LESS stable: the wider window lets more transitions overlap)
    double bo4_center = 1.7;      ///< REPULSION BLEND switch: 0.9993 at 1.38x (the turning point of a hot X-H bond; at 1.5x/-10 the 4.5 % of the huge non-bonded repulsion there blew up 0.5 fs MD), 0.5 at 1.7x where a bond really breaks, 0.02 at 1.9x; 1,3 and 1,4 pairs are excluded topologically
    double bo4_width = -12.0;     ///< k of the repulsion blend switch
    double bo5_center = 1.3;      ///< REPULSION BLEND switch of NON-BONDED-list pairs: 0.5 at 1.3x, 1e-4 at 1.63x (1,3 / 1,4 distances), 1e-9 at H-bond distance - a pair that really approaches has joined the bonded list (w > 0.05 at 2.3x) long before, where bo4 takes over continuously (both switches read ~0 there)
    double bo5_width = -12.0;     ///< k of the non-bonded repulsion blend switch
    double over_k = 10.0;         ///< softplus steepness
    double over_shift = 0.5;      ///< penalty argument is (bo_sum - valence - over_shift): no penalty for a saturated atom
    /// Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2b, rev_vb_bond_fade): ONE pair (i < j, the forced bond of a VB
    /// diabat) gets its own term-weight switch b = bondOrder(r, vb_pair_R, vb_pair_k) instead of R(i, j)/bo_width; every
    /// kernel reads it through revWeight(), so bond, angles, torsions, inversions and the share fade together.
    /// vb_pair_i = -1 (default) = no override, revWeight() evaluates exactly the former expression.
    int vb_pair_i = -1, vb_pair_j = -1;
    double vb_pair_R = 0.0;       ///< Bohr
    double vb_pair_k = -7.5;
    /// Claude Generated (Oct 16, 2026, OverCoord diagnosis): E_over's valence is Val_Z + X_i with X_i the
    /// conserving share's excess-budget cap (shareCapForAtom: group 13 +1, period >= 3 groups 15-17
    /// 6 - Val_Z, otherwise clip(Q_group) and the donor rule; H/F 0). Before, E_over used the bare
    /// nominal valence, so NH4+/H3O+ (+42 kcal/mol), BF4- (+46), ClO4- (+1174) were penalised at
    /// equilibrium while the share had already granted them the budget. false = legacy.
    bool over_budget = true;
    /// Claude Generated (Oct 16, 2026): count pairs with a metal end (PeriodicTable::getMetalType > 0) in
    /// the over-coordination sums. Default false: the b2 switch radius scales with rcov (Na 1.60, Mo
    /// 1.46 A), so every atom of a binding pocket within 1.4x the covalent sum read as a sigma partner
    /// (S30L-CI 30: Na bo_sum 12.3, +6410 kcal/mol; MOR41 ED36/PR36 Mo +5300). The valence table's
    /// Val = 6 for metals ('effectively no penalty') did not hold. true = legacy.
    bool over_metal_pairs = false;
    /// Claude Generated (Nov 14, 2026, TODO #35): count pairs with a metal end (PeriodicTable::getMetalType > 0)
    /// in the VALENCE-SHARE sums S_i and scale their own well by the share. true (default, legacy): a
    /// water oxygen bonded to a metal reads S_O = 3 against Val_Z = 2; up to metal CN 5 the donor rule
    /// hides it (the metal, Val_Z 6, has a free site, so the O gets cap 1), at CN 6 the rule stops and
    /// every O-H and M-O well of the complex is multiplied by f_O ~ 0.67-0.74: +434 to +537 kcal/mol
    /// in the bond term of M(H2O)6, M = Li, Na, K, Mg, Ca (measured, docs/REV_GFNFF_ANION_HB.md
    /// section 11). false: a metal contact is not a sigma partner of the ligand atom - the same
    /// decision over_metal_pairs makes for E_over - the pair claims no valence, counts as no settled
    /// partner and its well keeps c = 1.
    bool share_metal_pairs = true;
    /// Claude Generated (Nov 18, 2026, prototype K2, opt-in): pairs of N/O/F with Cl/Br/I do not enter the
    /// E_over sums (GFNFFRepulsion::bo_mult 0, set in the repulsion list build like over_metal_pairs).
    /// The b2 switch reads a halogen-bond contact N...X / F...I (2.3-2.9 A) as a sigma partner and charges
    /// it as over-coordination (7 HAL59 reactions, ~40 kcal/mol error sum). Also removes the covalent
    /// X-O/X-F bonds of the same element pairs from the sums. false (default) = bitwise the state before.
    /// -gfnff.rev_over_exclude_halogen_pairs.
    bool over_exclude_halogen_pairs = false;
    /// Claude Generated (Oct 17, 2026, TS calibration, test_cases/revgfnff_share_onium/REPORT_ts.md): weight
    /// every partner j in atom i's over-coordination sum by g_j = min(1, Val_j / bo_sum_j), the partner's own
    /// share factor on the b2 bond order (shareMinOne, C1). A migrating H between two heavy atoms has
    /// bo_sum ~ 1.8 and g ~ 0.55, so each end sees ~1.1 instead of 2 partners and the H itself ~1.1 instead
    /// of 2: the penalty that double-counted the conserving share at every H-transfer transition state
    /// (PX13 (HF)n: 19.5 kcal/mol per H AND per F; WCPT18/BH76 4-33 kcal/mol per TS) vanishes, while a
    /// terminal H added to a saturated atom (class-C adduct, g_H = 1) is penalised exactly as before.
    /// false = plain sum (bit-identical to the state before). CPU only; GPU/MD untested.
    bool over_partner_weight = false;
    /// rev-gfnff (Claude Generated, Oct 17, 2026; test_cases/revgfnff_pw_md/5c): a FADING well (broken
    /// bond, Bond::rev_fading) is multiplied by the term weight w also when it uses a new well form.
    /// The scan drops a fading well at w < rev_bo_break on the premise that it is ~0 there; the
    /// unweighted mg3 H-H well is still -270 kJ/mol at 1.6 A. false = legacy (unweighted).
    bool fading_well_weight = true;
    /// rev-gfnff sugar torsion candidates (Claude Generated, Nov 13, 2026; docs/REV_GFNFF_SUGAR_TORSION.md).
    /// Both are read in GFNFF::generateTorsionsNative() only (extra n = 2, phi0 = 90 deg entries of the
    /// ordinary torsion list, kcal/mol); 0 = no entry = bit-identical to the state before. Gated on
    /// `enabled`, so plain gfnff never sees them.
    double tors_occo_gauche = 0.0;  ///< V of the O-C(sp3)-C(sp3)-O gauche term, kcal/mol
    double tors_anomeric = 0.0;     ///< V of the O-C(acetal)-O-R gauche term, kcal/mol
    /// rev-gfnff (Claude Generated, Oct 18, 2026; test_cases/revgfnff_gradient_defects/c2): transition
    /// coordinate s(u) of the corner blend as the quintic smootherstep 6u^5 - 15u^4 + 10u^3 (C2: s' and s''
    /// vanish at both window ends) instead of the cubic smoothstep 3u^2 - 2u^3 (C1: the curvature jumps by
    /// 6 D (du/dx)^2 at every window entry). Window widths unchanged. Opt-in (default false = cubic, bit-identical);
    /// operator decision Oct 18, 2026, measurements in docs/REV_GFNFF_STAGE1.md "C2 blend window".
    bool window_c2 = false;
    /// rev-gfnff react (Claude Generated, Dec 5, 2026, stage R5 spike, docs/REV_GFNFF_REACT_R5.md): FFWorkspace::calculate
    /// skips the non-slot corners whose blend weight is exactly zero (a transition at s = 0 or 1 with ds/dw = 0).
    /// Opt-in PARAM react_skip_zero_weight_corners (default false = every corner evaluated, as before).
    bool skip_zero_weight_corners = false;
    std::vector<double> rcov;     ///< per atom, Bohr (GFNFF covalent radius, as the react scan uses it)
    std::vector<double> fat;      ///< per atom, element scaling of the react scan threshold
    std::vector<double> over_p;   ///< per atom, penalty prefactor p_Z (Eh)
    std::vector<double> valence;  ///< per atom, nominal sigma valence Val_Z

    /// switching radius of the term weight of a pair
    double R(int i, int j) const { return bo_center * (rcov[i] + rcov[j]) * fat[i] * fat[j]; }
    /// switching radius of the bond order of a pair
    double R2(int i, int j) const { return bo2_center * (rcov[i] + rcov[j]) * fat[i] * fat[j]; }
    /// switching radius of the transition coordinate of a pair (stage 1b)
    double R3(int i, int j) const { return bo3_center * (rcov[i] + rcov[j]) * fat[i] * fat[j]; }
    /// switching radius of the repulsion blend of a pair
    double R4(int i, int j) const { return bo4_center * (rcov[i] + rcov[j]) * fat[i] * fat[j]; }
    double R5(int i, int j) const { return bo5_center * (rcov[i] + rcov[j]) * fat[i] * fat[j]; }
};

/**
 * @brief rev-gfnff stage 1b: one topology transition in flight (Claude Generated, Sep 2026)
 *
 * While the term weight w of the pair (i, j) crosses the window [w_a, w_b] the workspace
 * carries the bonded lists of BOTH topologies: the primary (new, after the event) and the
 * alternative (old, before the event), and evaluates
 *     E_bonded = (1 - s) E_alt + s E_primary,   s = clamp((w - w_a) / (w_b - w_a), 0, 1).
 * Forming: w_a = 0.05 -> w_b = 0.5 (the new bond and the re-selected neighbour parameters
 * grow in as the pair approaches); breaking: w_a = 0.5 -> w_b = 0.02 (the old topology fades
 * out while the bond stretches). The list swap therefore costs nothing at either end.
 */
struct RevTransition {
    bool active = false;
    bool forming = true;            ///< formation (s grows as the pair closes) or break (s grows as it opens)
    bool tight = false;             ///< coordinate is the bond-order switch (1,3 ring closure) instead of the transition switch
    bool one_three = false;         ///< 5j (Oct 2026): a FORMING topological 1,3 pair (common settled neighbour); its guarded revert rule reads rev_bo13_revert_guard
    bool well_blend = false;        ///< a FORMING pair: its own well lives only in the new corners, so the blend carries it in over s (rev_form_switch = order). false = the well is copied into every corner, which is only energy-neutral when the join sits where the term weight is ~0 (rev_form_switch = weight).
    int i = -1, j = -1;
    double w_a = 0.05, w_b = 0.5;   ///< window of the transition COORDINATE c (bo3 switch): s = (c - w_a) / (w_b - w_a), clamped to [0, 1]
    // per step (set by FFWorkspace::updateBlend)
    double w = 0.0, dwdr = 0.0, r = 0.0, s = 0.0, dsdw = 0.0; ///< w = term weight of the pair (reporting only); dwdr = dc/dr (gradient of s)
    double c = 0.0;                 ///< transition coordinate of the pair (bo3 order)
    double c_scale = 1.0;           ///< Q11 (Dec 17, 2026, react_hbond_window_scale): factor on the pair threshold of a tight coordinate (H-halogen formations); 1.0 = the plain switch
};

struct PartitionRanges {
    std::pair<int,int> bonds = {0,0};
    std::pair<int,int> angles = {0,0};
    std::pair<int,int> dihedrals = {0,0};
    std::pair<int,int> extra_dihedrals = {0,0};
    std::pair<int,int> inversions = {0,0};
    std::pair<int,int> storsions = {0,0};
    std::pair<int,int> dispersions = {0,0};
    std::pair<int,int> d4_dispersions = {0,0};
    std::pair<int,int> bonded_reps = {0,0};
    std::pair<int,int> nonbonded_reps = {0,0};
    std::pair<int,int> coulombs = {0,0};
    /// Implicit Coulomb (no stored pair list): the ATOM range [first, second) this partition
    /// owns as the outer index i, balanced by pair count. Claude Generated (Sep 2026).
    std::pair<int,int> coulomb_atoms = {0,0};
    std::pair<int,int> hbonds = {0,0};
    std::pair<int,int> xbonds = {0,0};
    std::pair<int,int> atm_triples = {0,0};
    std::pair<int,int> batm_triples = {0,0};
    std::pair<int,int> vdws = {0,0};            // UFF/QMDFF LJ pairs
};

/**
 * @brief Unified force field workspace — shared state + partitioned accumulators
 *
 * Claude Generated (March 2026): Replaces ForceField+ForceFieldThread for GFN-FF.
 *
 * Key differences from ForceFieldThread:
 *   - Interaction lists are shared (ranges on master), not copied per thread
 *   - Only accumulators are per-partition
 *   - T=1 path has zero pool overhead
 *   - postProcess() handles Coulomb TERM 2+3 and dEdcn chain-rule (sequential)
 *
 * Usage:
 *   FFWorkspace ws(num_threads);
 *   ws.setInteractionLists(std::move(params));
 *   ws.setAtomTypes(atoms);
 *   ws.partition();
 *   // Per step:
 *   ws.setGeometry(geom);
 *   ws.setEEQCharges(q);
 *   ws.setD3CN(cn);
 *   double E = ws.calculate(gradient);
 */
class FFWorkspace {
public:
    explicit FFWorkspace(int num_threads = 1);

    // === Init (once after parameter generation) ===

    /// Move interaction lists from GFNFFParameterSet
    void setInteractionLists(GFNFFParameterSet&& params);
    /// Claude Generated (Sep 2026, rev-gfnff): the runtime parameter tables the kernels read their gen scalars from
    void setTables(std::shared_ptr<const GFNFFTables> tables) { m_tables = std::move(tables); }
    const GFNFFTables& tables() const { return *m_tables; }

    /// Set atom types (element numbers)
    void setAtomTypes(const std::vector<int>& atoms);
    /// Claude Generated (Sep 2026, rev-gfnff stage 1): switch the continuous-bond-order kernels on
    void setRev(const RevSettings& rev) { m_rev = rev; }
    const RevSettings& rev() const { return m_rev; }
    /// per-atom bond-order sums of the last calculate() (rev mode; empty otherwise)
    const Vector& revBondOrderSum() const { return m_rev_bo_sum; }
    /// rev-gfnff stage 1b: install `params` as the new primary lists and keep the CURRENT bonded
    /// lists as the alternative topology, blended on the weight of pair (i, j) over [w_a, w_b]
    // ---- rev-gfnff stage 1b (Sep 2026): multi-transition blending over 2^k topology corners.
    // Every transition t in flight has a coordinate s_t in [0, 1]; corner mask b holds the force
    // field of the topology "base + events with bit set"; E = sum_b W_b E_b with
    // W_b = prod_t (b_t ? s_t : 1 - s_t). Each corner is a complete FFWorkspace state (bonded and
    // non-bonded lists, charges, e0) swapped into the evaluation slot in O(1), so no kernel knows
    // about the blend. The slot holds the all-ones corner (the expected topology) between calls.
    struct TopologyState {
        std::vector<Bond> bonds;
        std::vector<Angle> angles;
        std::vector<Dihedral> dihedrals, extra_dihedrals;
        std::vector<Inversion> inversions;
        std::vector<GFNFFSTorsion> storsions;
        std::vector<GFNFFDispersion> dispersions, d4_dispersions;
        std::vector<GFNFFRepulsion> bonded_reps, nonbonded_reps;
        std::vector<GFNFFCoulomb> coulombs;
        std::vector<GFNFFHydrogenBond> hbonds;
        std::vector<GFNFFHalogenBond> xbonds;
        std::vector<ATMTriple> atm_triples;
        std::vector<GFNFFBatmTriple> batm_triples;
        std::vector<BondHBEntry> bond_hb_data;
        std::vector<HBGradEntry> hb_grad_entries;
        std::vector<int> hb_grad_offsets, hb_grad_list;
        std::set<std::pair<int, int>> bonded_pairs;
        std::vector<PartitionRanges> partitions;
        Vector eeq_charges, topology_charges, coul_chi_base, coul_gam, coul_alp, coul_cnf, coul_chi_static;
        std::vector<SqePairData> sqe_pairs; ///< rev-gfnff stage 2: this corner's split-charge pairs
        double e0 = 0.0;
    };
    /// start a transition: params[m] is the parameter set of corner (m | 1 << k) for every existing corner m
    void beginTransition(RevTransition tr, std::vector<GFNFFParameterSet>&& params);
    /// end transition t: keep the corners with its bit set (completed) or cleared (reverted)
    void endTransition(int t, bool keep_new);
    const std::vector<RevTransition>& transitions() const { return m_transitions; }
    bool transitionActive() const { return !m_transitions.empty(); }
    const std::vector<Bond>& bonds() const { return m_bonds; } ///< bond list of the slot corner (fading wells are copied from here)
    /// called with the corner mask after that corner was swapped into the slot and before it is evaluated (per-corner EEQ charges)
    void setCornerPrepare(std::function<void(int)> f) { m_corner_prepare = std::move(f); }
    /// rev-gfnff stage 2 (Sep 2026): install the split-charge pairs of the corner currently in the
    /// slot. Called per step from the same callback that sets the corner's EEQ charges, so the data
    /// travels with the corner through swapState().
    void setSqePairs(std::vector<SqePairData> pairs) { m_sqe_pairs = std::move(pairs); }
    /// rev-gfnff stage 2: pairs with b below this are treated as rigid (no hardness term)
    void setSqeBmin(double b) { m_sqe_bmin = b; }
    /// rev-gfnff stage 2 "B2": functional form of kappa(b) (EEQSolver::SqeKappaForm as an int)
    /// and the exponent of the Power form. MUST be the same values the SQE solve used, otherwise
    /// p is not stationary for the kappa this kernel differentiates and the gradient is wrong.
    void setSqeKappaForm(int form, double exponent) { m_sqe_kappa_form = form; m_sqe_kappa_exponent = exponent; }
    const std::vector<SqePairData>& sqePairs() const { return m_sqe_pairs; }
    void updateTransitions();

    /// Create partition ranges and allocate accumulators
    void partition();

    // === Per-step state updates ===

    /// Set current geometry (Bohr coordinates)
    void setGeometry(const Matrix& geom) { m_geometry = geom; }

    /// Set Phase-2 EEQ charges (geometry-dependent)
    void setEEQCharges(const Vector& q) { m_eeq_charges = q; }

    /// Set Phase-1 topology charges (fixed)
    void setTopologyCharges(const Vector& q) { m_topology_charges = q; }

    /// Set D3 coordination numbers (for dynamic r0)
    void setD3CN(const Vector& cn) { m_d3_cn = cn; }

    /// Set the CN read by the Coulomb self-energy's chi(CN) = chi_base + cnf*sqrt(CN) term.
    /// Claude Generated (Sep 2026): must be refreshed on EVERY evaluation, energy-only calls
    /// included - before, only setCNDerivatives() (gradient calls) wrote m_cn, so an energy-only
    /// call on a reused calculator evaluated the EN term with the CN of the last gradient
    /// geometry (see test_cases/revgfnff/_log/STALE_CN_STATUS.md).
    void setCN(const Vector& cn) { m_cn = cn; }

    /// Visit every D4 pair list - the installed one and each stored rev-gfnff corner's - so
    /// GFNFF can refresh the per-pair C6(CN) every call (stale-CN package, Sep 2026). Only C6
    /// may be changed; the lists themselves stay fixed. Returns the number of lists visited.
    int forEachD4PairList(const std::function<void(std::vector<GFNFFDispersion>&)>& f)
    {
        int n = 0;
        if (m_d4_is_compact) {
            // Merge Dec 19, 2026 (feature/gfnff-large-systems H11): compact storage exists only with the fused C6 view,
            // where the visitor rewrites no C6 (it refreshes the generator's weights and returns); it gets an empty
            // list, no expansion.
            std::vector<GFNFFDispersion> none;
            f(none);
            ++n;
        } else if (!m_d4_dispersions.empty()) {
            f(m_d4_dispersions);
            ++n;
        }
        for (auto& c : m_corners)
            if (!c.d4_dispersions.empty()) { f(c.d4_dispersions); ++n; }
        return n;
    }


    /// Set CN, CNF, and CN derivatives (gradient only)
    /// Claude Generated (WP4, May 2026): dcn now CNDerivStore (pair-list) instead of std::vector<SpMatrix>
    void setCNDerivatives(const Vector& cn, const Vector& cnf,
                          const CNDerivStore& dcn);

    /// Set the per-pair dC6/dCN source for the D4 dispersion CN gradient (Claude Generated,
    /// Oct 2026: per-pair arrays of the D4 generator instead of a dense N x N matrix)
    void setDC6DCNPtr(const D4DC6DCNPairs* ptr) { m_dc6dcn_ptr = ptr; }

    /// Fused D4 pair C6 (Claude Generated, Oct 2026): with a view set, calcD4Dispersion() computes
    /// each pair's C6 and dC6/dCN from per-atom data (d4_pair_c6.h) and ignores
    /// GFNFFDispersion::C6 and the setDC6DCNPtr() arrays' values (the pointer still gates the
    /// dC6/dCN term). nullptr = stored per-pair values. Set by GFNFF::prepareCNAndEEQ().
    void setD4FusedC6View(const D4FusedC6View* view) { m_d4_fused_c6 = view; }

    /// Claude Generated (Dec 2026, H11): per-atom zeta of the D4 generator (D4ParameterGenerator::atomZeta()),
    /// needed by the compact D4 pair storage (see compactD4Pairs()); nullptr disables the compact storage.
    void setD4AtomZeta(const std::vector<double>* zeta) { m_d4_atom_zeta = zeta; }

    /// Claude Generated (Dec 2026, H11): number of D4 pairs, whichever storage (full or compact) holds them.
    size_t d4PairCount() const { return m_d4_is_compact ? m_d4_compact.size() : m_d4_dispersions.size(); }
    /// Dec 2026 (H18): the D4 list is held in compact storage.
    bool d4IsCompact() const { return m_d4_is_compact; }

    /// Homogeneous long-range D4 tail (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED A3c): energy and
    /// dE_tail/dCN computed by GFNFF (D4ParameterGenerator::homogeneousDispersionTail) before calculate().
    /// postProcess() stores the energy as FFEnergyComponents::disp_tail and adds dEdcn to the CN chain
    /// rule (gradient calls only, dEdcn of size natoms). clearDispersionTail(): no tail (no cell, switched
    /// off); every following calculate() is then bitwise what it was without this term.
    /// V-LRC (Nov 2026): e6/e8 are the C6 and C8 parts of `energy` (E6_tail + E8_tail = energy up to rounding);
    /// `pressure_lrc` true fills FFVirialComponents::tail_lrc = (3 e6 + 5 e8)/3 * I in postProcessVirial().
    void setDispersionTail(double energy, const Vector& dEdcn, double e6 = 0.0, double e8 = 0.0, bool pressure_lrc = false)
    {
        m_disp_tail_active = true;
        m_disp_tail_energy = energy;
        m_disp_tail_dEdcn = dEdcn;
        m_disp_tail_e6 = e6;
        m_disp_tail_e8 = e8;
        m_disp_tail_lrc = pressure_lrc;
        if (m_dispersion_scale != 1.0) {  // dispersion_scale diagnostic (Nov 2026): the 1.0 path above is the former code
            m_disp_tail_energy *= m_dispersion_scale;
            m_disp_tail_dEdcn *= m_dispersion_scale;
            m_disp_tail_e6 *= m_dispersion_scale;
            m_disp_tail_e8 *= m_dispersion_scale;
        }
    }
    void clearDispersionTail()
    {
        m_disp_tail_active = false;
        m_disp_tail_energy = 0.0;
        m_disp_tail_dEdcn.resize(0);
        m_disp_tail_e6 = m_disp_tail_e8 = 0.0;
        m_disp_tail_lrc = false;
    }
    /// V-LRC: the C6 and C8 parts of the last tail energy (0 without a tail), for tests and reports
    double dispersionTailE6() const { return m_disp_tail_active ? m_disp_tail_e6 : 0.0; }
    double dispersionTailE8() const { return m_disp_tail_active ? m_disp_tail_e8 : 0.0; }

    /// Set baseline energy (e0 from parameter set)
    void setE0(double e0) { m_e0 = e0; }

    /// Claude Generated (Nov 2026, revgfnff GPU hybrid, docs/REV_GFNFF_GPU.md): true = this CPU workspace evaluates only the
    /// terms the GPU rev hybrid keeps on the host - the bonded kernels (bonds with rev weight, well form, valence share and
    /// CN pair correction; angles, dihedrals, inversions, sTors with the term weights), both repulsion lists (blend), E_over,
    /// the share chain rule, SQE hardness, hbcoop, hbq, ionq2 and the cation terms - and skips dispersion, Coulomb (pairs,
    /// self term, TERM 1b), H/X-bonds, ATM, BATM and the CN chain rule. dEdcnTotal() then holds the bond dE/dCN that the
    /// device CN chain rule adds. The HB list is still needed (HB CN of the X-H bonds, hbcoop pairs, hbq triples).
    void setHostHybridTerms(bool v) { m_host_hybrid = v; }
    bool hostHybridTerms() const { return m_host_hybrid; }
    /// Claude Generated (Nov 2026, revgfnff GPU hybrid M3): with the hybrid, true = the device evaluates both repulsion
    /// lists with the blend (k_repulsion_blend), so this workspace skips calcBondedRepulsion/calcNonbondedRepulsion. The
    /// lists stay here: E_over and the valence share read them. Default false (CPU path unchanged).
    void setHostSkipRepulsion(bool v) { m_host_skip_repulsion = v; }
    bool hostSkipRepulsion() const { return m_host_skip_repulsion; }
    /// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M2, docs/REV_GFNFF_GPU.md section 9): with the hybrid, true =
    /// the device evaluates the over-coordination energy E_over (k_rev_over_*), so this workspace skips
    /// calcOverCoordination(). Default false (CPU path unchanged).
    void setHostSkipOverCoordination(bool v) { m_host_skip_over = v; }
    bool hostSkipOverCoordination() const { return m_host_skip_over; }
    /// Claude Generated (Nov 17, 2026, M2): the valence val_i that E_over measures against (Val_Z + the share cap X_i
    /// with rev_over_budget, else Val_Z), the same statements calcOverCoordination() uses. Per-corner constant (charges,
    /// bond list); calls prepareShareCaps(), whose member m_rev_share_cap every reader recomputes before use. Empty when
    /// the rev per-atom tables are not set.
    void overCoordinationValence(std::vector<double>& val_i);
    /// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M4, docs/REV_GFNFF_GPU.md section 9): true = the device
    /// evaluates hb_coop_term and hb_qassist (k_rev_hb_triples / k_rev_hbcoop_pairs), so this workspace neither builds
    /// their lists nor runs calcHBCoop/calcHBQAssist. The HB list stays here (HB CN, export below). Default false.
    void setHostSkipHBTerms(bool v) { m_host_skip_hb_terms = v; }
    bool hostSkipHBTerms() const { return m_host_skip_hb_terms; }
    /// Counter raised whenever m_hbonds is replaced (setInteractionLists, updateHBonds, react corner swap); the GPU
    /// hybrid re-uploads its device copy of the rev H-bond candidates when it changes (Claude Generated, Nov 17, 2026).
    unsigned long hbListVersion() const { return m_hb_list_version; }
    /// Claude Generated (Dec 4, 2026, react on the GPU hybrid): raised whenever the slot's interaction lists are replaced
    /// as a whole (setInteractionLists, beginTransition, endTransition); the GPU wrapper rebuilds its device workspace
    /// when it changed. Not raised by the per-step list refreshes or the in-place fading-well removal (bonds, host only).
    unsigned long topologyGeneration() const { return m_topology_generation; }
    /// Donor-bonded candidates (cases 2-4) of m_hbonds with the per-triple constants of hb_coop_term and hb_qassist,
    /// in list order (Claude Generated, Nov 17, 2026, M4). Same statements as buildHBCoopPairs/buildHBQAssistTriples:
    /// rc = 1.78 * 4/3 (r_D3(H) + r_D3(B)) (Bohr), s = clamped strength weight (1 with strength_power 0), qM = q_frag_A
    /// (0 with k_dd_q 0), K = hbq prefactor (0 with hb_qassist off). Geometry-independent: the w(r) filter of the two
    /// CPU builders is the w == 0 test of the device kernels.
    struct RevHBCandidates {
        std::vector<int> A, H, B;
        std::vector<double> rc, s, qM, K;
    };
    void exportRevHBCandidates(RevHBCandidates& out) const;

    // === Main calculation ===

    /// Calculate total energy (and gradient if requested)
    double calculate(bool gradient);

    // === Results ===

    const GeoGradMatrix& gradient() const { return m_result_gradient; }
    const FFEnergyComponents& energyComponents() const { return m_result_energy; }
    const FFTermTimings& termTimings() const { return m_result_timings; }
    /// Wall ms of the last calculate() on the calling thread: kernel partitions (incl. the pool join), reduce,
    /// postProcess. Measured at verbosity >= 2 or with -gfnff.dev_phase=1, else -1 (timing only, no numerical
    /// effect). Static, thread-local storage in ff_workspace.cpp: no change of the class layout (plugin ABI).
    /// Claude Generated (Nov 2026)
    static double lastExecuteMs();
    static double lastReduceMs();
    static double lastPostMs();
    /// -gfnff.dev_phase=1 (read once): one GFNFFPHASE line per GFNFF::Calculation on stderr (CPU path)
    static bool phaseTraceEnabled();
    int threadCount() const { return m_num_threads; }
    const Vector& dEdcnTotal() const { return m_dEdcn_total; }
    const Vector& dEdcnBondTotal() const { return m_dEdcn_bond_total; }

    /// Gradient before CN chain-rule (diagnostic, valid after calculate with gradient)
    const GeoGradMatrix& gradientBeforeCN() const { return m_grad_before_cn; }

    // Per-component gradient getters (only valid if store_components=true)
    const GeoGradMatrix& gradientBond() const { return m_result_grad_bond; }
    const GeoGradMatrix& gradientAngle() const { return m_result_grad_angle; }
    const GeoGradMatrix& gradientTorsion() const { return m_result_grad_torsion; }
    const GeoGradMatrix& gradientRepulsion() const { return m_result_grad_repulsion; }
    const GeoGradMatrix& gradientCoulomb() const { return m_result_grad_coulomb; }
    const GeoGradMatrix& gradientDispersion() const { return m_result_grad_dispersion; }
    const GeoGradMatrix& gradientHB() const { return m_result_grad_hb; }
    const GeoGradMatrix& gradientXB() const { return m_result_grad_xb; }
    const GeoGradMatrix& gradientBATM() const { return m_result_grad_batm; }
    const GeoGradMatrix& gradientATM() const { return m_result_grad_atm; }
    const GeoGradMatrix& gradientHBCoop() const { return m_result_grad_hbcoop; }

    // === Configuration ===

    void setStoreGradientComponents(bool v) { m_store_components = v; }
    void setPool(CxxThreadPool* pool) { m_pool = pool; }
    /// Claude Generated (Oct 2026): exact far-field shortcut of the Coulomb pair loop (see calcCoulomb).
    void setFarfieldShortcut(bool v) { m_farfield_shortcut = v; }
    /// Claude Generated (Oct 2026): TERM 1b chain-rule term set to 0 at CN_i <= 0 (gfnff.cn_zero_guard, see postProcess).
    void setCnZeroGuard(bool v) { m_cn_zero_guard = v; }
    /// Claude Generated (Dec 4, 2026): eeq_phase2_reg energy term 1/2 lambda_ij(r) (q_i - q_j)^2 in postProcess, the
    /// partner of EEQSolver::setPhase2Regularization (eeq_phase2_reg.h). Skipped with a cell and in the GPU hybrid.
    void setEEQPhase2Reg(const EEQPhase2Reg::Settings& s) { m_eeq_p2reg = s; }
    /// Regularised pairs of the last postProcess (diagnostics).
    int eeqPhase2RegPairs() const { return m_eeq_p2reg_npairs; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A1): orthorhombic cell in Bohr. Stored only;
    /// no energy term applies the minimum image yet (A2). Inactive by default = non-periodic path.
    void setPeriodicCell(const PBCUtils::CellGeometry& cell_bohr) { m_cell_bohr = cell_bohr; }
    const PBCUtils::CellGeometry& periodicCell() const { return m_cell_bohr; }
    bool hasPeriodicCell() const { return m_cell_bohr.active; }
    int numThreads() const { return m_num_threads; }

    // === Periodic Coulomb by Ewald summation (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED B2) ===
    /// Replace the GFN-FF Coulomb pair term by the Ewald sum of the Gaussian charges (ewald.h, B2):
    /// calcCoulombEwald() instead of calcCoulomb(); the self, background and Gaussian-background terms
    /// are added in postProcess(). Needs the periodic cell (setPeriodicCell) and the per-atom alp
    /// (setInteractionLists / setCoulombSelfEnergyParams); throws without a cell. The charges stay the
    /// ones last set by setEEQCharges(); the GFN-FF self-energy (TERM 2+3) is unchanged.
    void setEwald(const curcuma::ewald::EwaldParameters& p);
    /// P1 (Nov 2026): geometry data shared with the EEQ solver (built by whoever sees a geometry first) and the cap
    /// of its stored kernel arrays in bytes (above it the kernel is evaluated per call, as before P1).
    void setEwaldGeometryCache(std::shared_ptr<curcuma::ewald::EwaldGeometryCache> cache, size_t kernel_cap_bytes)
    {
        m_ewald_cache = std::move(cache);
        m_ewald_kernel_cap_bytes = kernel_cap_bytes;
    }
    const curcuma::ewald::EwaldGeometryCache* ewaldGeometryCache() const { return m_ewald_cache.get(); }
    /// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A2/S3a): device back end of evaluateEwaldCoulomb() (CUDA hybrid;
    /// not owned, nullptr = CPU). calculate() never uses it.
    void setEwaldDeviceOps(curcuma::ewald::EwaldDeviceOps* dev) { m_ewald_device = dev; }
    /// Host PME of the owning GFNFF (nullptr = direct Ewald), not owned. Claude Generated (Dec 19, 2026).
    void setPmeHostOps(curcuma::ewald::PmeHostOps* pme) { m_pme_host = pme; }
    bool ewaldActive() const { return m_coulomb_ewald && m_ewald != nullptr; }
    const curcuma::ewald::EwaldSum* ewald() const { return m_ewald.get(); }
    /// Also accumulate dE_pair/dq_i (periodic Coulomb pair energy only, for the periodic EEQ, B3).
    void setWantCoulombPotentials(bool v) { m_want_coulomb_potentials = v; }
    /// phi_i = dE_pair/dq_i after calculate() with setWantCoulombPotentials(true); empty otherwise.
    const Vector& coulombPotentials() const { return m_result_coulomb_potentials; }
    /// Periodic Coulomb pair energy (real + reciprocal + self + background + Gaussian background) of the last calculate().
    double ewaldPairEnergy() const { return m_ewald_terms.total(); }
    const curcuma::ewald::EwaldEnergyTerms& ewaldTerms() const { return m_ewald_terms; }
    /// Milliseconds of the per-step Ewald setup (pair list, kernel values, phase table) in the last calculate(); ~0 when
    /// the EEQ solver already built them for this geometry (P1 shared cache).
    double ewaldSetupMs() const { return m_ewald_setup_ms; }
    /// P1 (Nov 2026): CPU-sum milliseconds of the Ewald real-space and reciprocal parts in the last calculate().
    double ewaldRealMs() const { return m_ewald_real_ms; }
    double ewaldRecipMs() const { return m_ewald_recip_ms; }
    /*! \brief Claude Generated (Nov 2026, S2): the periodic Coulomb pair energy alone (real + reciprocal + self +
     * background + Gaussian background) and, on request, its gradient at fixed charges, with no other term.
     * The GPU hybrid (local terms on the device, EEQ and Ewald on the host) adds this to the device result.
     * Same code as calculate(): the shared geometry cache (P1), calcCoulombEwald() per partition over the pool,
     * reduced in partition order (reproducible at a fixed thread count), selfAndBackground() of postProcess().
     * The GFN-FF self term (TERM 2+3) and TERM 1b are NOT included (they stay on the device, k_coulomb_postprocess).
     * \param geometry_bohr N x 3 positions (Bohr); \param charges EEQ charges (e); \param gradient also dE/dr
     * \param gradient_out receives N x 3 Eh/Bohr when gradient is set (resized); \param terms_out the split (may be null)
     * \return E_pair (Eh). Throws without setEwald() or without per-atom alp.
     */
    double evaluateEwaldCoulomb(const Matrix& geometry_bohr, const Vector& charges, bool gradient,
                                Matrix* gradient_out, curcuma::ewald::EwaldEnergyTerms* terms_out);
    // === Atomic virial (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1) ===
    /// Request the virial tensor Xi_ab = -dE/d(eps_ab) (Eh) with every gradient evaluation. Off (default): every
    /// kernel runs its non-virial instantiation and nothing here costs anything. Meaningful only for GFN-FF with a
    /// periodic cell (the minimum-image frames define the atomic virial); without a cell the sum is the plain
    /// -sum_a x_a . G_a of the cluster, which is reported but not used.
    void setWantVirial(bool v)
    {
        m_want_virial = v;
        setRecordHBondEnergies(m_user_record_hb);   // HB-X: per-triple energies follow the crossing estimator
    }
    bool wantVirial() const { return m_want_virial; }
    /// True after calculate(true) with the virial requested; evaluateEwaldCoulomb() (GPU hybrid) clears it.
    bool virialValid() const { return m_virial_valid; }
    /// Xi (3x3, Eh) of the last calculate(true) for the reported pressure: the model derivative plus the V-LRC
    /// crossing-pair correction (FFVirialComponents::pressureTotal; equal to modelVirial() with pressure_lrc false).
    Eigen::Matrix3d virial() const { return m_result_virial.pressureTotal(); }
    /// -dE/d(eps) of the model energy alone (FFVirialComponents::total), the quantity the FD gate checks
    Eigen::Matrix3d modelVirial() const { return m_result_virial.total(); }
    const FFVirialComponents& virialComponents() const { return m_result_virial; }
    /// A1 (Nov 2026): the GPU hybrid stores the virial it assembled (device terms + the host Ewald part that
    /// evaluateEwaldCoulomb() left in virialComponents().coulomb / coulomb_bg) so that GFNFF::virial() returns it.
    void setHybridVirial(const FFVirialComponents& v);

    /// Per-atom Coulomb self-energy inputs (setCoulombSelfEnergyParams order): tests copy them between instances.
    const Vector& coulombChiBase() const { return m_coul_chi_base; }
    const Vector& coulombGam() const { return m_coul_gam; }
    const Vector& coulombAlp() const { return m_coul_alp; }
    const Vector& coulombCnf() const { return m_coul_cnf; }
    const Vector& coulombChiStatic() const { return m_coul_chi_static; }

    // Term enable flags (match ForceField flags)
    void setDispersionEnabled(bool v) { m_dispersion_enabled = v; }
    void setHBondEnabled(bool v) { m_hbond_enabled = v; }
    /// Claude Generated (Dec 2026): false skips the halogen-bond term only (PARAM gfnff.xbond), the H-bond term stays; CPU only, plugin ABI 48.
    void setXBondEnabled(bool v) { m_xbond_enabled = v; }
    /// Claude Generated (Dec 2026): scoped H-bond factors (PARAMs gfnff.hb_scale_inside/_cross/_outside with
    /// pair_repulsion_region). A triple counts as inside when donor A and acceptor B are both in the region, cross when
    /// one is, outside otherwise; its energy, gradient and virial are multiplied by hb_scale times the factor of its class.
    /// The triples are stable-sorted by class (workspace copy only) and the unchanged kernel runs per class range. CPU only, ABI 48.
    void setHBondScopeScales(std::vector<char> region, double s_in, double s_cross, double s_out)
    {
        m_hbs_region = std::move(region); m_hbs_f[0] = s_in; m_hbs_f[1] = s_cross; m_hbs_f[2] = s_out;
        m_hbs_active = !m_hbs_region.empty() && (s_in != 1.0 || s_cross != 1.0 || s_out != 1.0);
        sortHBondsByScope();
    }
    void setRepulsionEnabled(bool v) { m_repulsion_enabled = v; }
    void setCoulombEnabled(bool v) { m_coulomb_enabled = v; }

    // Coulomb self-energy parameters (extracted from pairs at init)
    void setCoulombSelfEnergyParams(const Vector& chi_base, const Vector& gam,
                                     const Vector& alp, const Vector& cnf,
                                     const Vector& chi_static);

    // Bond-HB data for coordination number calculation
    void setBondHBData(const std::vector<BondHBEntry>& data) { m_bond_hb_data = data; }

    // Dynamic HB/XB list updates (for MD simulations)
    /**
     * @brief Full interaction-list swap + re-partition for a live workspace.
     *
     * Claude Generated (Aug 2026): used by the GFN-FF react topology mode when the
     * bond topology changed. Atom types, thread pool and partition count survive;
     * all master lists (incl. the bonded/non-bonded repulsion partition and the
     * Coulomb self-energy params) are replaced by the freshly generated set.
     */
    void rebuildInteractionLists(GFNFFParameterSet&& params);

    /// rev-gfnff react (Claude Generated, Nov 19, 2026; rev_fading_remove_in_place): erase the fading-well copies
    /// (Bond::rev_fading) of the given canonical (i < j) pairs from the slot bond list and re-partition the bond
    /// ranges. The caches derived from the list (well-form parameters m_rev_well, the HB ring-rule sets m_hb_near)
    /// keep their values for the remaining bonds, so the energy changes by the erased terms only. Returns the count.
    int removeFadingBonds(const std::set<std::pair<int, int>>& pairs);
    void updateHBonds(const std::vector<GFNFFHydrogenBond>& hbonds);
    void updateXBonds(const std::vector<GFNFFHalogenBond>& xbonds);

    /**
     * @brief Replace the bonded/non-bonded repulsion pair lists and re-partition.
     *
     * Claude Generated (Sep 2026): the non-bonded repulsion list is built once from a
     * hard 20 Bohr distance cutoff (GFNFF::generateRepulsionPairsNative()) and, unlike
     * HB/XB, was never refreshed during MD — a pair that starts beyond the cutoff and
     * diffuses inside it is never added, so it can pass through the geometric wall with
     * zero repulsive force (see GFNFF::updateNonbondedRepulsionIfNeeded()). Mirrors
     * updateHBonds()/updateXBonds(): cheap vector swap + range re-partition, no other
     * workspace state touched.
     */
    void updateRepulsion(const std::vector<GFNFFRepulsion>& bonded_reps,
                          const std::vector<GFNFFRepulsion>& nonbonded_reps);

    /**
     * @brief Replace the D4 dispersion pair list and re-partition.
     *
     * Claude Generated (Sep 2026): counterpart to updateRepulsion() for the D4 pair list
     * (see GFNFF::updateDispersionPairsIfNeeded()). Takes the list by rvalue: at 7320 atoms
     * it holds ~9.5 M pairs (~0.7 GB), so a copy per rebuild is not affordable.
     */
    void updateD4Dispersions(std::vector<GFNFFDispersion>&& pairs);
    /// Claude Generated (Dec 2026, H18): install a D4 list the generator emitted in compact form (MD rebuild);
    /// same storage state as compactD4Pairs() leaves, without the 48 B/pair list ever existing.
    void updateD4CompactPairs(D4CompactPairList&& list);

    /// L1 (Nov 2026, Claude Generated): hand the D4 pair list out as storage for the next build
    /// (GenerateDispersionPairsNative with storage); the workspace holds no pairs until updateD4Dispersions().
    std::vector<GFNFFDispersion> releaseD4DispersionStorage();

    /// Current D4 pair list (read-only; GPU re-upload source after a rebuild)
    /// Dec 2026 (H11): a compact list is expanded back to the full one first (same values, see expandD4Pairs()).
    const std::vector<GFNFFDispersion>& d4Dispersions() const { expandD4Pairs(); return m_d4_dispersions; }
    /// Claude Generated (Nov 2026, A4a): current non-bonded repulsion pair list (read-only; tests)
    const std::vector<GFNFFRepulsion>& nonbondedRepulsions() const { return m_nonbonded_reps; }
    /// Claude Generated (Dec 4, 2026): current bonded repulsion list of the slot (GPU re-upload after a react device rebuild)
    const std::vector<GFNFFRepulsion>& bondedRepulsions() const { return m_bonded_reps; }

    /**
     * @brief Mutable access to the D4 pair list, for the per-step C6 refresh only.
     *
     * Claude Generated (Sep 2026): GFNFF::refreshDispersionC6() rewrites each pair's C6 from
     * the current-step Gaussian weights. The pair set itself must not be changed through this
     * accessor (the partition ranges would go stale) — use updateD4Dispersions() for that.
     */
    std::vector<GFNFFDispersion>& d4DispersionsForC6Refresh() { expandD4Pairs(); return m_d4_dispersions; }

    /**
     * @brief Replace the explicit Coulomb pair list and re-partition.
     *
     * Claude Generated (Sep 2026): only used when an explicit, distance-truncated Coulomb list
     * exists (eeq_distance_cutoff > 0, or coulomb_implicit=false). The implicit path enumerates
     * every pair every step and has no list to go stale. See GFNFF::updateCoulombPairsIfNeeded().
     */
    void updateCoulombPairs(std::vector<GFNFFCoulomb>&& pairs);

    /// Current explicit Coulomb pair list (read-only; GPU re-upload source)
    const std::vector<GFNFFCoulomb>& coulombPairs() const { return m_coulombs; }

    // Master bond list accessor bonds(): declared once above (rev-gfnff stage 1b, slot corner).
    // feature/multi-gpu added an identical one for the bond-HB cross reference; merged Sep 25, 2026.
    /// Claude Generated (Nov 2026, A4c): current bonded-term lists (read-only; topology tests)
    const std::vector<Angle>& angles() const { return m_angles; }
    const std::vector<Dihedral>& dihedrals() const { return m_dihedrals; }
    const std::vector<Inversion>& inversions() const { return m_inversions; }

    /**
     * @brief Replace the bond-HB cross reference after an HB re-detection.
     *
     * Claude Generated (Sep 2026): the HB-modified bond term (egbond_hb, bond.nr_hb >= 1) and
     * the H-bond coordination number (computeHBCoordinationNumbers) read m_bond_hb_data and
     * bond.nr_hb. Both were filled once at setup and never refreshed on the CPU after
     * updateHBXBIfNeeded() replaced the HB list — the GPU path already did this
     * (GFNFF::rebuildBondHBData() -> updateBondHBMetadata()), so the two engines diverged
     * after the first HB re-detection. Mirrors the GPU update.
     *
     * @param nr_hb  One entry per bond in m_bonds order (number of N/O acceptors of its A-H)
     * @param data   The (A, H, B-atoms) entries for all bonds with nr_hb >= 1
     */
    void updateBondHBData(const std::vector<int>& nr_hb, std::vector<BondHBEntry>&& data);

    // Access master interaction list sizes (for diagnostics)
    int bondCount() const { return static_cast<int>(m_bonds.size()); }
    int dispersionPairCount() const { return static_cast<int>(m_dispersions.size() + d4PairCount()); }

    int getHBondCount() const { return static_cast<int>(m_hbonds.size()); }
    /// Claude Generated (Dec 16, 2026, RWP8 Q10): number of corners of the blend (0 = no transition in flight) and the
    /// mask of the slot corner (the installed lists)
    int cornerCount() const { return m_transitions.empty() ? 0 : static_cast<int>(m_corners.size()); }
    int slotMask() const { return m_slot_mask; }
    /// Claude Generated (Dec 16, 2026, RWP8 Q10): bond list of a stored corner (the installed list for the slot mask)
    const std::vector<Bond>& cornerBonds(int mask) const
    {
        return (m_transitions.empty() || mask == m_slot_mask || mask < 0 || mask >= static_cast<int>(m_corners.size())) ? m_bonds : m_corners[mask].bonds;
    }
    /// Claude Generated (Dec 16, 2026, RWP8 Q10, react_corner_consistent): replace the H-bond / halogen-bond lists and the
    /// bond-HB cross reference of a STORED corner (not the slot), as updateHBonds / updateXBonds / updateBondHBData do
    /// for the slot. Returns false for the slot mask or an invalid mask (nothing changed).
    bool setCornerHBXB(int mask, const std::vector<GFNFFHydrogenBond>& hbonds, const std::vector<GFNFFHalogenBond>& xbonds,
        const std::vector<int>* nr_hb, std::vector<BondHBEntry>* bond_hb_data);

    /// Record the energy of every hydrogen-bond triple at each evaluation (CPU path only).
    /// Off by default: it costs one double per triple and a write per triple and step.
    /// Claude Generated (Oct 2026).
    void setRecordHBondEnergies(bool on);
    bool recordsHBondEnergies() const { return m_record_hb_energies; }

    /// Diagnostic factor on the hydrogen-bond term (PARAM gfnff.hb_scale, Claude Generated Nov 2026).
    /// Scales E_HB (all four cases and the per-case split), its gradient rows, its virial component and the
    /// recorded per-triple energies of calcHydrogenBonds() by s. Not scaled: the HB detection (same triples,
    /// unscaled pair-energy filter), the HB-CN modulation of the X-H bond strength (bond term), halogen bonds.
    /// 1.0 (default, the reference) runs the unchanged kernel; any other value goes through
    /// calcHydrogenBondsScaled() and deviates from the reference parametrisation.
    void setHBScale(double s) { m_hb_scale = s; }

    /**
     * @brief HB/XB crossing estimator of the pressure (PARAMs gfnff.pressure_hb_crossing, pressure_crossing_shell;
     * Claude Generated Nov 2026, derivation in docs/WP-PERIODIC-NONBONDED.md section HB-X)
     *
     * A triple t is in the list when its normalised search criterion h_t < 1 (HB case 1: h = max(r_AB^2/thr1,
     * (r_AB^2 + r_AH^2 + r_BH^2)/thr2); case 2-4: r_AB^2/thr1; XB: max(r_AB^2/xb_thr2, r_XB^2/r_cut^2)). h is
     * homogeneous of degree 2 in the positions, so under a strain triples cross h = 1 and the truncated energy jumps
     * by E_t; the fixed-list virial misses Xi_cross = sum_t E_t delta(h_t - 1) dh_t/d(eps). Estimated from the
     * triples inside the shell h in [h0, 1), h0 = (1 - shell)^2, linearly extrapolated to h = 1: Xi_cross =
     * 2/(1 - h0) sum_shell (-2 + 6 u_t) E_t M_t, u_t = (h_t - h0)/(1 - h0), M_t = (sum d d^T)/(sum d^2) over the
     * vectors of the active criterion (trace 1). Filled only with the virial, by calcHBCrossing / calcXBCrossing
     * after the HB/XB kernels (which are not changed), into FFVirialComponents::hb_crossing / xb_crossing; the HB
     * per-triple energy record is switched on for it. Energies and forces are not touched.
     */
    void setHBCrossing(bool on, double shell, double hb_thr1, double hb_thr2, double xb_thr2)
    {
        m_hb_cross_on = on && shell > 0.0 && shell < 1.0;
        m_hb_cross_h0 = (1.0 - shell) * (1.0 - shell);
        m_hb_cross_thr1 = hb_thr1;
        m_hb_cross_thr2 = hb_thr2;
        m_xb_cross_thr2 = xb_thr2;
        setRecordHBondEnergies(m_user_record_hb);   // the crossing pass reads the per-triple HB energies
    }
    bool hbCrossingOn() const { return m_hb_cross_on; }

    /// Cooperative hydrogen bonds (PARAMs gfnff.hb_cooperativity c and gfnff.hb_anticooperativity a, Claude Generated
    /// Nov 2026, rev-gfnff candidate, docs/REV_GFNFF_HB_COOPERATIVITY.md). Every donor-bonded triple t = A-H...B
    /// (cases 2-4) is multiplied by f_t = 1 + c S_t - a T_t. S_t = n_acc(A) + n_don(B) is a smooth count of the
    /// OTHER hydrogen bonds the donor A accepts and the acceptor B donates (sequential, cooperative motifs); T_t =
    /// n_don(A) + n_acc(B) counts the other bonds the donor A donates and the acceptor B accepts (double-donor /
    /// double-acceptor motifs, anti-cooperative). For each donor-bonded triple t' = A'-H'...B' of the list,
    /// w(r_H'B') = 0.5 (1 + erf(-kn (r - r_cov)/r_cov)) with kn = 27.5 and r_cov = 1.78 * 4/3 (r_D3(H') + r_D3(B')),
    /// the form of the HB coordination number of the X-H bond term; n_acc(X) sums w over the t' with B' = X, n_don(X)
    /// over the t' with A' = X. S excludes the two triples between the same pair of molecules (A' = B resp. B' = A),
    /// T excludes the triple itself. The chain D-H...O(B)-H...O gets S = 1, T = 0 at both links; an isolated dimer
    /// S = T = 0, so the dimer is unchanged; a ring S = 2, T = 0; liquid water S about 3.5, T about 1.9. w is exactly 0
    /// for r > 1.22 r_cov (about 2.75 A for O...H), far inside the candidate-list thresholds, so the energy is smooth
    /// under list rebuilds. Energy (c S_t - a T_t) E_t, gradient (f_t - 1) times the triple's own gradient rows plus
    /// E_t (c dS_t - a dT_t)/dr on the (H', B') pairs, virial consistent (pair form). c = a = 0 (default) runs the
    /// unchanged kernel and is the reference. Not part of the HB detection, the HB-CN bond modulation or XB.
    void setHBCooperativity(double c) { m_hb_coop = c; }
    void setHBAntiCooperativity(double a) { m_hb_anticoop = a; }
    double hbCooperativity() const { return m_hb_coop; }
    double hbAntiCooperativity() const { return m_hb_anticoop; }
    bool hbCooperativityActive() const { return m_hb_coop != 0.0 || m_hb_anticoop != 0.0; }

    /// Adjacent-H-bond cooperativity term (Claude Generated, Nov 2026, rev-gfnff, docs/REV_GFNFF_HB_COOPERATIVITY.md).
    /// An own energy component like the ATM term (FFEnergyComponents::hbcoop, virial.hbcoop, gradientHBCoop()),
    /// the HB term itself stays the reference value. Over every pair of donor-bonded H-bond triples (cases 2-4)
    /// that share a molecule M:  seq: M accepts t and donates t' (chain A-H...M-H'...C), dd: M donates both,
    /// aa: M accepts both;  E = k_motif F_t F_t' (L_t L_t')^m G(theta),  F = w exp(-beta (r_HB - r0)), w = the erf count of the HB coordination
    /// number on r_HB (exactly 0 beyond 1.22 r_cov, so smooth under list rebuilds), L = (1 - cos(A-H...B))/2
    /// (linearity, 1 for a straight bond), G = exp(-kappa (cos theta - cos theta0)^2) with theta the angle at M
    /// between the two hydrogens of the pair (H_in...M...H_own for seq, the two incoming H for aa; G = 1 for dd,
    /// whose angle is the intramolecular HOH angle). k in Eh (negative = cooperative). Positions in a frame anchored
    /// on M (minimum image), gradient analytic, virial by the row contraction of the term. Off = the former code.
    struct HBCoopParams {
        bool enabled = false;
        double k_seq = 0.0, k_dd = 0.0, k_aa = 0.0;  ///< Eh
        double kappa = 0.0;                           ///< angle factor off by default (the chain scan shows no theta dependence)
        double cos0 = -1.0 / 3.0;                     ///< cos(109.47 deg)
        int lin_power = 1;                            ///< m
        double beta = 1.0;                            ///< radial factor exp(-beta (r_HB - r0)) per bond, 1/Bohr units set by the caller
        double strength_power = 1.0;                  ///< p: pair energy times (s_t s_t')^p, s = acidity_A basicity_B Q_A Q_B scale / strength_ref (ATM-like: the three-body strength follows the pair strengths); 0 = off
        double strength_ref = 0.087702942359245445;    ///< the water value of acidity_A basicity_B Q_A Q_B scale (s = 1 for water)
        double r0 = 1.9 / 0.52917721067;              ///< Bohr (1.9 A)
        /// Charged double donor (Claude Generated, Nov 12, 2026, opt-in, docs/REV_GFNFF_ANION_HB.md section 5): the
        /// double-donor pair energy becomes k_dd (s s')^p + k_dd_q Q_M^2 with Q_M the formal charge of the donor
        /// molecule (fragment / charge group; GFNFFHydrogenBond::q_frag_A): the polarisation of two acceptors by one
        /// ion saturates, which the per-fragment EEQ cannot describe. Water and every neutral donor keep k_dd exactly
        /// (Q_M = 0). The excess of the donor-H charge (hb_qassist's variable) was tried first and refuted by NH4+
        /// (q_H 0.401 vs the 0.40 threshold, deficit 1.4 to 1.9 kcal/mol per pair). k_dd_q in Eh per e^2; 0 = off.
        double k_dd_q = 0.0;
    };
    void setHBCoopTerm(const HBCoopParams& p) { m_hbcoop = p; }
    const HBCoopParams& hbCoopTerm() const { return m_hbcoop; }

    /// Charge-assisted hydrogen-bond term (Claude Generated, Nov 2026, rev-gfnff, opt-in, PARAM gfnff.hb_qassist).
    /// Diagnosis (docs/REV_GFNFF_ANION_HB.md): the GFN-FF H-bond kernel saturates its charge scaling
    /// Q = e^{15 q}/(e^{15 q} + 1) at |q| about 0.3, so an OH- acceptor (topology charge -0.925) or an H3O+ donor
    /// hydrogen (+0.515) gets the same pair energy as water (-0.571 / +0.285): the two-body ion-water interaction is
    /// 40 % (OH-) and 30 % (H3O+) too weak against r2SCAN-3c, and the deficit falls off exponentially with r(H...B).
    /// Term, per donor-bonded triple A-H...B (cases 2 to 4) with raw topology charges q:
    ///     E_t = -K_t F(r_HB) L^m,   K_t = k_acc max(0, -q_B - q_acc0) + k_don max(0, q_H - q_don0),
    ///     F = w(r) exp(-alpha (r - r0)),  w = the erf count of the HB coordination number (0 beyond 1.22 r_cov),
    ///     L = (1 - cos(A-H...B))/2.
    /// K_t = 0 for every neutral water, alcohol and amide bond (q_B >= -0.60, q_H <= 0.40): those systems are
    /// untouched (the triple is skipped). Gradient analytic (w, exp, L), virial by the row contraction. Off = reference.
    struct HBQAssistParams {
        bool enabled = false;
        double k_acc = 0.0, k_don = 0.0;  ///< Eh per e
        double q_acc0 = 0.60, q_don0 = 0.40;
        double alpha = 0.0;               ///< 1/Bohr (set by the caller from 1/A)
        double r0 = 1.6 / 0.52917721067;  ///< Bohr
        int lin_power = 1;
        /// Claude Generated (Nov 2026, opt-in hb_qassist_bounded): r_sat > 0 = the radial factor saturates below r_sat
        /// (Bohr) instead of growing as exp(alpha (r0 - r)). 0 = the former unbounded radial factor.
        double r_sat = 0.0;
        /// Claude Generated (Nov 19, 2026, opt-in hb_qassist_kcap): k_cap > 0 = K_t = min(K_t, k_cap) (Eh), applied where
        /// K_t is formed (buildHBQAssistTriples, exportRevHBCandidates; the device kernel receives the capped K).
        /// 0 = the former K. Independent of r_sat.
        double k_cap = 0.0;
    };
    void setHBQAssist(const HBQAssistParams& p) { m_hbq = p; }
    const HBQAssistParams& hbQAssist() const { return m_hbq; }
    const GeoGradMatrix& gradientHBQAssist() const { return m_result_grad_hbq; }

    /// Ion-pair contact term (Claude Generated, Nov 12, 2026, rev-gfnff, opt-in, PARAM gfnff.ion_q2_k;
    /// docs/REV_GFNFF_ANION_HB.md section 8). Motivation: with formal +-1 fragment charges the IL16 ion pairs stay
    /// +4 to +27 kcal/mol (mean +20, n = 16) underbound although the point-charge Coulomb already matches the
    /// reference; a DLPNO-CCSD(T) LED (n = 4) puts two thirds of the gap on the HF level (electrostatic penetration,
    /// exchange, induction of the contact ions) and one third in correlation. None of these scales with a hydrogen
    /// bond; all vanish for neutral partners and grow with the charge product and the overlap of the two ions.
    /// Term, over every pair of EEQ fragments / charge groups (A, B) with formal charges Q_A Q_B < 0 whose atoms lie
    /// in different topological fragments (no bond path between them):
    ///     E = -k Σ_{A<B} |Q_A Q_B| S(N_AB),  N_AB = Σ_{i in A, j in B} g(r_ij),  g = 1/2 (1 + erf(-kn (r - r0_ij)/r0_ij)),
    ///     r0_ij = rscale (R_i + R_j) with R the GFN-FF CN radii (4/3 of the D3 covalent radii),
    ///     S(N) = N (sat = 0) or n0 (1 - exp(-N/n0)) (sat = n0 > 0: saturates to one constant per contact ion pair).
    /// N_AB is the GFN-FF coordination-number count between the two ions at a non-bonded contact radius (the HB
    /// coordination number uses the same form with rscale 1.78): a smooth, bounded contact area, no list threshold,
    /// 0 for separated ions, at most one per atom pair. The formal charges are constants of the topology (no charge
    /// gradient); Q = 0 anywhere makes the pair unlisted, so neutral systems and ion + neutral partner are exactly
    /// untouched. Gradient analytic (erf), virial by the minimum-image pair vector. k = 0 (default) = reference.
    struct IonQ2Params {
        bool enabled = false;
        double k = 0.0;          ///< Eh per e^2 (set by the caller from kcal/mol)
        double rscale = 1.78;    ///< contact radius scale on R_i + R_j
        double kn = 7.5;         ///< steepness of the erf count (the GFN-FF CN value)
        double sat = 0.0;        ///< n0 of the saturation S(N) = n0 (1 - exp(-N/n0)); 0 = linear S(N) = N
    };
    /// group_of_atom: 0-based EEQ fragment / charge group per atom; q_group: formal charge per group (Eh units irrelevant, e)
    void setIonQ2(const IonQ2Params& p, const std::vector<int>& group_of_atom, const std::vector<double>& q_group)
    {
        m_ionq2 = p;
        m_ionq2_group = group_of_atom;
        m_ionq2_qgroup = q_group;
        m_ionq2_built = false;
    }
    const IonQ2Params& ionQ2() const { return m_ionq2; }
    const GeoGradMatrix& gradientIonQ2() const { return m_result_grad_ionq2; }

    /// Cation-ligand induction (Claude Generated, Nov 2026, TODO #35, rev-gfnff, opt-in PARAM gfnff.rev_cation_induction_k,
    /// needs rev_cation_nonbonded; docs/REV_GFNFF_ANION_HB.md section 12). With the cation a non-covalent partner of its
    /// ligands (formal charge, no bond, no CN radius) the EEQ Coulomb is the fixed-charge electrostatics of the ion with
    /// the polarisable ligands; what the EEQ cannot give is the induction of the ligand atoms by the ion's field,
    /// -1/2 alpha E^2 = -1/2 alpha q^2 / r^4 for a point charge. Term over every (cation M, non-cation atom j):
    ///     E = -1/2 k sum_M sum_j q_M^2 alpha_j / (r_Mj^4 + R0_Mj^4),   R0_Mj = Rcov_M + Rcov_j (D3 covalent radii),
    /// a Becke-Johnson damped charge-induced-dipole energy: finite at r -> 0, the plain -1/2 alpha q^2 / r^4 beyond
    /// about 1.5 R0. alpha_j = free-atom static dipole polarizability of the element (Bohr^3, table in gfnff_method.cpp),
    /// q_M the formal charge (a constant of the topology, no charge gradient), k the one fitted scale (1 = free-atom
    /// polarizabilities, no many-body screening). Pairwise additive: the saturation with the number of ligands comes only
    /// from the ligand-ligand electrostatics of the EEQ. Energy counted in the Coulomb component (and in cation_ind),
    /// gradient analytic, virial by the minimum-image pair vector. k = 0 (default) = off.
    struct CationIndParams {
        bool enabled = false;
        double k = 0.0;                 ///< dimensionless scale
        std::vector<int> cations;       ///< atom indices of the cations
        std::vector<double> q;          ///< formal charge per cation (e), same order as cations
        std::vector<double> alpha;      ///< per atom: static polarizability (Bohr^3), 0 for a cation or an element without a table value
        std::vector<double> rcov;       ///< per atom: D3 covalent radius (Bohr) of the damping radius R0 = rcov_i + rcov_j
        /// rev_cation_wall born (Nov 2026): Born-Mayer exchange wall E = A q_M^2 exp(-(r - Rw_M - Rw_j) / rho) on the same pairs
        /// (replaces the GFN-FF repulsion of the cation pairs); Rw = Shannon ionic radius (cation) / Bondi vdW radius (ligand atom)
        bool wall = false;
        double wall_a = 0.0;            ///< A (Eh)
        double wall_rho = 1.0;          ///< rho (Bohr)
        std::vector<double> rwall;      ///< per atom: wall radius (Bohr)
    };
    void setCationInduction(const CationIndParams& p) { m_cation_ind = p; }
    const CationIndParams& cationInduction() const { return m_cation_ind; }
    /// Claude Generated (Nov 2026, TODO #35 GPU addendum): the induction / wall term is evaluated (same conditions as postProcess)
    bool cationInductionOn() const {
        return m_coulomb_enabled && m_method_type == FFMethodType::GFN_FF && m_cation_ind.enabled
            && static_cast<int>(m_cation_ind.alpha.size()) == m_natoms && static_cast<int>(m_cation_ind.rcov.size()) == m_natoms;
    }
    bool cationWallOn() const {
        return m_repulsion_enabled && m_method_type == FFMethodType::GFN_FF && m_cation_ind.wall && m_cation_ind.wall_a != 0.0
            && static_cast<int>(m_cation_ind.rwall.size()) == m_natoms;
    }
    bool cationTermsOn() const { return cationInductionOn() || cationWallOn(); }
    /// Claude Generated (Nov 29, 2026, GPU parity): coulomb_14_oo_scale has listed pairs in this workspace
    bool coulombPairScaleActive() const { return !m_coul_pair_scale.empty(); }
    /// Claude Generated (Nov 29, 2026, GPU parity, coulomb_14_oo_scale): (s - 1) times the Coulomb pair kernel of every
    /// scaled pair at the charges q (Eh); with gradient the pair gradient (Eh/Bohr) is ADDED to *grad_out. A device that
    /// sums the unscaled kernel over all pairs plus this term gives the scaled CPU functional. Implicit-pair formula
    /// (alpeeq widths, far-field shortcut, implicit cutoff) of calcCoulombImpl.
    double evaluateCoulombPairScaleCorrection(const GeoGradMatrix& geometry_bohr, const Vector& q, bool gradient,
                                              GeoGradMatrix* grad_out) const;
    /// GPU hybrid: both cation terms on the host at geometry_bohr (Eh; gradient Eh/Bohr into grad_out, no virial).
    double evaluateCationTermsHost(const GeoGradMatrix& geometry_bohr, bool gradient, GeoGradMatrix* grad_out,
                                   double* e_ind, double* e_wall) const;

    /// Diagnostic factors on three further GFN-FF terms (PARAMs gfnff.repulsion_scale, dispersion_scale,
    /// coulomb_scale; Claude Generated Nov 2026, "term-scale" switches, docs/REV_GFNFF_TODO.md #19). Same scheme as
    /// hb_scale: 1.0 (default, the reference) runs the unchanged kernels; any other value runs the unchanged kernel
    /// and multiplies its contribution to the partition accumulator by s (calcTermScaled).
    ///  - repulsion: bonded and non-bonded repulsion (energies, gradient, grad_repulsion, virial.repulsion).
    ///  - dispersion: D4 (and D3) pair term with its dE/dCN, plus the homogeneous tail (energy, dE/dCN, E6/E8 and so
    ///    virial.disp_tail and virial.tail_lrc, scaled in setDispersionTail). The ATM three-body term and BATM are not scaled.
    ///  - coulomb: the whole electrostatic component (pair or Ewald real/reciprocal, GFN-FF self term -q chi + q^2/2
    ///    (gam + ...), Ewald self/background/Gaussian background, TERM 1b chi(CN) chain rule, their virial parts,
    ///    the reported Ewald split and the pair potentials). The EEQ charges are NOT changed: s E_EEQ(q) has the same
    ///    constrained minimum, so the fixed-charge gradient times s is still the full gradient.
    /// Call before the first calculate() (the tail is scaled when GFNFF sets it).
    void setRepulsionScale(double s) { m_repulsion_scale = s; }
    /// Claude Generated (Dec 2026): opt-in extra intermolecular pair repulsion E = A exp(-b r) on the non-bonded
    /// repulsion pairs (PARAM gfnff.pair_repulsion, docs/REV_GFNFF_TODO.md entry 44). type[i] = element class of atom i
    /// (-1 = none), frag[i] = fragment id, a_eh/b_bohr = ntype x ntype tables (Eh, 1/Bohr); pairs of one fragment are
    /// skipped. CPU only, plugin ABI 47. An empty table switches it off.
    /// region[i] != 0 marks the atoms of a region. a_eh/b_bohr hold 3 tables (pair class 0 inside-inside, 1 inside-outside,
    /// 2 outside-outside; without a region every pair is class 2), each ntype x ntype.
    void setPairRepulsionExtra(std::vector<int> type, std::vector<int> frag, int ntype,
                               std::vector<double> a_eh, std::vector<double> b_bohr, std::vector<char> region = {})
    {
        m_prx_type = std::move(type); m_prx_frag = std::move(frag); m_prx_n = ntype;
        m_prx_a = std::move(a_eh); m_prx_b = std::move(b_bohr); m_prx_region = std::move(region);
    }
    void setDispersionScale(double s) { m_dispersion_scale = s; }
    void setCoulombScale(double s) { m_coulomb_scale = s; }

    /// Energy of each triple of the list from the last evaluation, in list order. Empty unless
    /// recording was on before that evaluation and the list has not changed since.
    std::vector<GFNFFHBondEnergy> hydrogenBondEnergies() const;
    int getXBondCount() const { return static_cast<int>(m_xbonds.size()); }

    /// rev-gfnff pair-validity gate (Claude Generated, Sep 2026; FABLE_BOND_STATE_2.md sec
    /// 2.1-rev, cap_i / X_i): the FULL per-atom budget cap of the "conserving" valence share,
    /// factored out of prepareConservingShare()'s per-atom loop (ff_workspace_gfnff.cpp) so the
    /// pair-validity gate (GFNFF::findInvalidPairValidityPairs, gfnff_pair_validity.cpp) reads
    /// the IDENTICAL cap formula instead of a second, drifting implementation - the gate runs
    /// inside GFNFF, before any FFWorkspace instance exists for the corner under test, so it
    /// cannot call prepareConservingShare() itself (that needs a populated m_bonds/m_atom_types/
    /// m_topology_charges/m_rev_share_sum). This static function has no such dependency: it is a
    /// pure function of its five scalar arguments plus GFNFFParameters::periodic_group (defined
    /// in ff_workspace_gfnff.cpp, which already includes gfnff_par.h).
    /// @param Z                atomic number
    /// @param qgroup_i         topological (Phase-1 EEQ) charge of the atom plus its H partners
    /// @param donor_i          true if the atom donates into a deficient/group-13 partner's
    ///                         orbital in this corner (the donor rule, rev_share_donor_rule)
    /// @param onium_i          true for an ammonium/oxonium centre in this corner (the onium
    ///                         rule, rev_share_onium_rule; the pair-validity gate passes false)
    /// @param valz             the atom's nominal sigma valence Val_Z(i) (GFNFF::revValence)
    /// @param fix_h            exclude hydrogen from hypervalent growth (rev_budget_fix_h)
    /// @param delivered_growth [out] true for a d-block metal (FABLE_REVIEW_2 A.5 does not
    ///                         budget metals; the caller reads is_metal instead of a finite cap)
    static double shareCapForAtom(int Z, double qgroup_i, bool donor_i, bool onium_i, double valz, bool fix_h,
                                  bool& delivered_growth);

    /// Claude Generated (Dec 2026, large-system profiling): allocated bytes (vector capacities,
    /// matrix sizes) of the interaction lists and per-partition accumulators, for the verbosity-3
    /// memory balance of GFNFF. Reports allocations, not touched pages.
    std::vector<std::pair<std::string, size_t>> memoryReport() const;

private:
    int m_natoms = 0;
    int m_num_threads = 1;
    /// Claude Generated (Dec 2026): number of partitions and accumulators. m_num_threads unless the GFN-FF terms are cut
    /// into more pieces than threads (dev_ws_parts_per_thread) so that threads take pieces from a counter; the pieces
    /// are summed in index order, so the result stays the same for a fixed thread count and part count.
    int m_num_parts = 1;
    CxxThreadPool* m_pool = nullptr;

    // === Shared state (read-only per step) ===
    GeoGradMatrix m_geometry;  // WP-G: RowMajor for contiguous row(i) reads in inner loops
    std::vector<int> m_atom_types;
    std::shared_ptr<const GFNFFTables> m_tables = GFNFFTables::defaults(); ///< runtime tables (Sep 2026)
    RevSettings m_rev;         ///< rev-gfnff stage 1 (Sep 2026)
    Vector m_rev_bo_sum;       ///< per-atom sum_j b_ij BO_ij of the last step (rev mode)
    /// Claude Generated (Nov 15, 2026): scratch of one thread-pool block of calcOverCoordination() - its per-atom
    /// partial sums, gradient and virial (T > 1 only) and the indices of its pairs that are not far (all T)
    struct OverCoordBlock {
        Vector vec;
        GeoGradMatrix grad;
        Eigen::Matrix3d vir = Eigen::Matrix3d::Zero();
        std::vector<long> pairs;
    };
    std::vector<OverCoordBlock> m_over_blocks;
    std::vector<SqePairData> m_sqe_pairs; ///< rev-gfnff stage 2: split-charge pairs of the slot corner
    double m_sqe_bmin = 1e-3;  ///< rev-gfnff stage 2: bond-order floor of the hardness term
    int m_sqe_kappa_form = 0;         ///< rev-gfnff stage 2 "B2": EEQSolver::SqeKappaForm as an int
    double m_sqe_kappa_exponent = 3.0;///< rev-gfnff stage 2 "B2": n of the Power form
    std::vector<RevTransition> m_transitions;      ///< stage 1b: transitions in flight (bit t of a corner mask)
    std::vector<TopologyState> m_corners;          ///< corner states by mask; the slot's own entry is a placeholder
    int m_slot_mask = 0;                           ///< which corner the member slot currently holds
    std::function<void(int)> m_corner_prepare;
    std::vector<double> m_corner_energy;
    std::vector<GeoGradMatrix> m_corner_gradient;
    std::vector<FFEnergyComponents> m_corner_components;
    void swapState(TopologyState& st);             ///< O(1) exchange of the slot with a stored corner
    double calculateSingle(bool gradient);         ///< one topology (the pre-stage-1b calculate())
    Vector m_eeq_charges, m_topology_charges, m_d3_cn;
    /// rev-gfnff stage 3a(i): GFN-FF CN radii in Bohr (GFNFFParameters::gfnff_cn_rcov_bohr), set once
    std::vector<double> m_rev_cn_rcov;
    Vector m_cn, m_cnf;
    CNDerivStore m_dcn;  // Claude Generated (WP4, May 2026): pair-list replaces std::vector<SpMatrix>
    const D4DC6DCNPairs* m_dc6dcn_ptr = nullptr;
    const D4FusedC6View* m_d4_fused_c6 = nullptr;  // Claude Generated (Oct 2026), see setD4FusedC6View()
    bool m_disp_tail_active = false;  // Claude Generated (Nov 2026, A3c), see setDispersionTail()
    double m_disp_tail_energy = 0.0;
    Vector m_disp_tail_dEdcn;
    double m_disp_tail_e6 = 0.0;    // V-LRC (Nov 2026): C6 and C8 parts of m_disp_tail_energy
    double m_disp_tail_e8 = 0.0;
    bool m_disp_tail_lrc = false;   // V-LRC: PARAM gfnff.pressure_lrc, fills virial.tail_lrc
    double m_e0 = 0.0;

    // Coulomb self-energy parameters (O(N), extracted at init)
    Vector m_coul_chi_base, m_coul_gam, m_coul_alp, m_coul_cnf, m_coul_chi_static;
    /// Claude Generated (Sep 2026): evaluate the N^2/2 Coulomb pairs on the fly from the per-atom
    /// data (charges + alpeeq) instead of reading a stored pair list. Set from the parameter set
    /// (GFN-FF only); see calcCoulomb().
    bool   m_coulomb_implicit = false;
    double m_coulomb_implicit_rcut = std::numeric_limits<double>::infinity();  // no cutoff, as the reference (Sep 2026)
    /// Claude Generated (Nov 2026, coulomb_14_oo_scale): per-pair factor on the Coulomb pair kernel, keyed
    /// min(i,j) * natoms + max(i,j); empty = reference (the kernels keep their former statements, see calcCoulomb).
    std::unordered_map<long long, double> m_coul_pair_scale;
    /// Claude Generated (Oct 2026): skip erf/exp for gamma_ij*r >= 6.5 (erf = 1 exactly in FP64), see calcCoulomb.
    bool   m_farfield_shortcut = true;
    /// Claude Generated (Oct 2026): opt-in, default false = reference formula (gfnff.cn_zero_guard).
    bool   m_cn_zero_guard = false;
    EEQPhase2Reg::Settings m_eeq_p2reg;   ///< eeq_phase2_reg (Dec 4, 2026), disabled = reference
    int    m_eeq_p2reg_npairs = 0;
    /// Claude Generated (Nov 2026, A1): periodic orthorhombic cell in Bohr (inactive = no PBC).
    PBCUtils::CellGeometry m_cell_bohr;
    /// Claude Generated (Nov 2026, B2): Ewald sum of the GFN-FF Coulomb term, see setEwald().
    std::unique_ptr<curcuma::ewald::EwaldSum> m_ewald;
    bool m_coulomb_ewald = false;
    bool m_want_coulomb_potentials = false;
    /// P1 (Nov 2026): pair list, real-space kernel values and phase table of the current geometry, shared with the
    /// periodic EEQ solver when GFNFF hands both the same object (setEwaldGeometryCache); else private.
    std::shared_ptr<curcuma::ewald::EwaldGeometryCache> m_ewald_cache;
    curcuma::ewald::PmeHostOps* m_pme_host = nullptr;          ///< host PME of the owning GFNFF, not owned
    curcuma::ewald::EwaldDeviceOps* m_ewald_device = nullptr;  ///< A2/S3a: device Ewald of evaluateEwaldCoulomb (not owned)
    size_t m_ewald_kernel_cap_bytes = size_t(1024) << 20; ///< P1: memory cap of the stored kernel (ewald_kernel_cache_mb)
    curcuma::ewald::EwaldEnergyTerms m_ewald_terms;   ///< result split of the last calculate()
    Vector m_result_coulomb_potentials;
    double m_ewald_setup_ms = 0.0;
    double m_ewald_real_ms = 0.0, m_ewald_recip_ms = 0.0;  ///< P1 profile, CPU sums over partitions
    /// N1 (Nov 2026): atomic virial requested / result of the last calculate(true) / result is from a full calculate()
    bool m_want_virial = false;
    bool m_virial_valid = false;
    FFVirialComponents m_result_virial;

    // Term-enable flags
    bool m_dispersion_enabled = true;
    bool m_hbond_enabled = true;
    bool m_xbond_enabled = true;
    std::vector<char> m_hbs_region;           ///< setHBondScopeScales: region mask
    double m_hbs_f[3] = { 1.0, 1.0, 1.0 };    ///< factors of the classes inside, cross, outside
    bool m_hbs_active = false;
    int m_hbs_end[3] = { 0, 0, 0 };           ///< end index of each class in the sorted m_hbonds
    void sortHBondsByScope();                 ///< stable partition of m_hbonds by class, fills m_hbs_end
    bool m_repulsion_enabled = true;
    bool m_coulomb_enabled = true;
    bool m_host_hybrid = false;   ///< Nov 2026: host part of the revgfnff GPU hybrid (setHostHybridTerms)
    bool m_host_skip_repulsion = false;   ///< Nov 2026 (M3): repulsion on the device in the hybrid (setHostSkipRepulsion)
    bool m_host_skip_over = false;        ///< Nov 17, 2026 (M2): E_over on the device in the hybrid (setHostSkipOverCoordination)
    bool m_host_skip_hb_terms = false;    ///< Nov 17, 2026 (M4): hbcoop/hbq on the device in the hybrid (setHostSkipHBTerms)
    unsigned long m_topology_generation = 0;  ///< Dec 4, 2026: see topologyGeneration()
    unsigned long m_hb_list_version = 0;  ///< Nov 17, 2026 (M4): raised whenever m_hbonds is replaced (hbListVersion)

    // === Method type (set by setInteractionLists) ===
    FFMethodType m_method_type = FFMethodType::GFN_FF;
    double m_au = 1.0;  ///< Distance unit factor: 1.0 (GFN-FF/Bohr), 1.889726125 (UFF/QMDFF Å→Bohr)

    // === Master interaction lists (owned, moved from ForceFieldParameterSet) ===
    std::vector<Bond> m_bonds;
    std::vector<Angle> m_angles;
    std::vector<Dihedral> m_dihedrals, m_extra_dihedrals;
    std::vector<Inversion> m_inversions;
    std::vector<GFNFFSTorsion> m_storsions;
    std::vector<GFNFFDispersion> m_dispersions;
    mutable std::vector<GFNFFDispersion> m_d4_dispersions;   // mutable: expandD4Pairs() from const readers (H11)

    // Dec 2026 (H11): compact D4 pair storage, 16 B per pair instead of 48 B. r4r2ij and R0^2 depend only on
    // the element pair, zetac6 = zeta_i * zeta_j, r_cut is one value for the list: compactD4Pairs() keeps
    // (i, j, C6) per pair and those as tables, after checking bit for bit that they reproduce every stored
    // value (otherwise the full list stays). calcD4DispersionCompactImpl() evaluates the same expressions.
    // D4PairCompact: gfnff_parameters.h (Dec 2026, H18: shared with the generator's compact sink)
    mutable std::vector<D4PairCompact> m_d4_compact;
    mutable bool m_d4_is_compact = false;
    bool m_d4_compact_rejected = false;      // the current full list failed the check: do not retry until a new list
    std::vector<int> m_d4c_slot;             // [atom] element slot (copy of the fused view's slot array)
    int m_d4c_K = 0;                         // slots
    std::vector<double> m_d4c_r4r2, m_d4c_r0sq;   // [slot_i * K + slot_j]
    std::vector<double> m_d4c_zeta;          // [atom] zeta (copy taken at compaction)
    double m_d4c_rcut = 0.0;
    const std::vector<double>* m_d4_atom_zeta = nullptr;
    /// Convert the full D4 list into compact storage if allowed and exact (single-threaded, before the partitions run).
    void compactD4Pairs();
    /// Dec 2026 (H18): take over a compact list (setInteractionLists, updateD4CompactPairs); no repartition.
    void installD4Compact(D4CompactPairList&& list);
    /// Rebuild the full D4 list from compact storage (exactly the former values) and leave compact mode.
    void expandD4Pairs() const;
    std::vector<GFNFFRepulsion> m_bonded_reps, m_nonbonded_reps;
    std::vector<GFNFFCoulomb> m_coulombs;
    std::vector<GFNFFHydrogenBond> m_hbonds;
    bool m_record_hb_energies = false;
    double m_hb_scale = 1.0;                  ///< hb_scale diagnostic factor (setHBScale); 1.0 = reference, plugin ABI 5
    double m_hb_coop = 0.0;                   ///< hb_cooperativity factor c (setHBCooperativity); 0 = reference, plugin ABI 8
    double m_hb_anticoop = 0.0;               ///< hb_anticooperativity factor a (setHBAntiCooperativity); 0 = reference
    /// One donor-bonded triple of m_hbonds as a count entry of hb_cooperativity (computeHBCooperativityCounts)
    struct HBCoopEntry {
        int A, H, B;              ///< donor, hydrogen, acceptor of the triple
        double w;                 ///< w(r_HB)
        Eigen::Vector3d d_HB;     ///< x_H - x_B as formed (minimum image), Bohr
        Eigen::Vector3d dw_dH;    ///< dw/dr_H (dw/dr_B = -dw_dH)
    };
    std::vector<HBCoopEntry> m_hb_coop_entries;
    std::vector<int> m_hb_coop_acc_off, m_hb_coop_acc_list;  ///< CSR by acceptor atom B: the entries this atom accepts
    std::vector<int> m_hb_coop_don_off, m_hb_coop_don_list;  ///< CSR by donor atom A: the entries this atom donates
    void computeHBCooperativityCounts();  ///< main thread, before the partitions (reads m_geometry and m_hbonds)
    HBCoopParams m_hbcoop;                ///< adjacent-pair cooperativity term (setHBCoopTerm); enabled = false is the reference
    struct HBCoopTriple { int A, H, B; int hb; double s; double qM; };  ///< hb = index into m_hbonds; s = HB strength prefactor of the triple relative to water (strength weighting); qM = formal charge of the donor's fragment (charged double donor, 0 unless k_dd_q != 0)
    struct HBCoopPair { int motif; int t1, t2; int M; };  ///< motif 0 seq (t1 accepted by M, t2 donated), 1 dd, 2 aa
    std::vector<HBCoopTriple> m_hbcoop_tr;
    std::vector<std::vector<HBCoopTriple>> m_hbcoop_tr_part;  ///< per-block triple lists of buildHBCoopPairs (Nov 15, 2026)
    std::vector<HBCoopPair> m_hbcoop_pairs;
    void buildHBCoopPairs();              ///< main thread, once per evaluation: triples with w > 0 and their adjacent pairs
    void calcHBCoop(int p);
    template <bool VIRIAL> void calcHBCoopImpl(int p);
    // charge-assisted H-bond term (Claude Generated, Nov 2026, rev-gfnff, opt-in): see HBQAssistParams
    HBQAssistParams m_hbq;
    struct HBQTriple { int A, H, B; int hb; double K; };  ///< K = k_acc dq_B + k_don dq_H of the triple (Eh), constant per topology
    std::vector<HBQTriple> m_hbq_tr;
    void buildHBQAssistTriples();         ///< main thread, once per evaluation: donor-bonded triples with K > 0 and w > 0
    void calcHBQAssist(int p);
    template <bool VIRIAL> void calcHBQAssistImpl(int p);
    // ion-pair contact term (Claude Generated, Nov 12, 2026, rev-gfnff, opt-in): see IonQ2Params
    IonQ2Params m_ionq2;
    CationIndParams m_cation_ind;         ///< cation-ligand induction (Nov 2026, opt-in), evaluated sequentially in postProcess
    double cationInductionTerm(const GeoGradMatrix& geom, bool gradient, GeoGradMatrix* grad, GeoGradMatrix* grad_comp,
                               Eigen::Matrix3d* vir) const;  ///< pair loop of the induction term (postProcess, GPU hybrid)
    double cationWallTerm(const GeoGradMatrix& geom, bool gradient, GeoGradMatrix* grad, GeoGradMatrix* grad_comp,
                          Eigen::Matrix3d* vir) const;       ///< pair loop of the Born-Mayer wall (postProcess, GPU hybrid)
    std::vector<int> m_ionq2_group;       ///< 0-based EEQ fragment / charge group per atom (setIonQ2)
    std::vector<double> m_ionq2_qgroup;   ///< formal charge per group (setIonQ2)
    struct IonQ2Pair { int gA, gB; double wq; int first, count; };  ///< one group pair with Q_A Q_B < 0: wq = |Q_A Q_B|, its atom pairs are m_ionq2_atoms[first, first + count)
    std::vector<IonQ2Pair> m_ionq2_pairs;
    std::vector<std::pair<int, int>> m_ionq2_atoms;   ///< atom pairs (i in A, j in B) of all group pairs, grouped by pair
    std::vector<double> m_ionq2_r0;                   ///< r0_ij of each atom pair (Bohr)
    std::vector<double> m_ionq2_N;                    ///< N_AB per group pair of the current geometry (main thread)
    bool m_ionq2_built = false;                       ///< pair list built for the current setIonQ2 data
    void buildIonQ2Pairs();               ///< main thread, once per topology (setIonQ2 data): group pairs and their atom pairs
    void computeIonQ2Counts();            ///< main thread, once per evaluation: N_AB of the current geometry (needed by S'(N))
    void calcIonQ2(int p);
    template <bool VIRIAL> void calcIonQ2Impl(int p);
    bool m_hb_cross_on = false;               ///< HB-X: setHBCrossing (plugin ABI 28)
    bool m_user_record_hb = false;            ///< HB-X: recording requested by setRecordHBondEnergies (m_record_hb_energies may be forced on)
    double m_hb_cross_h0 = 1.0, m_hb_cross_thr1 = 0.0, m_hb_cross_thr2 = 0.0, m_xb_cross_thr2 = 0.0;
    std::vector<int> m_prx_type, m_prx_frag;  ///< setPairRepulsionExtra: element class and fragment id per atom
    std::vector<char> m_prx_region;           ///< optional region mask (cross pairs only)
    std::vector<double> m_prx_a, m_prx_b;     ///< A (Eh), b (1/Bohr), ntype x ntype
    int m_prx_n = 0;
    double m_repulsion_scale = 1.0;           ///< term-scale diagnostic factors (setRepulsionScale, ...); 1.0 = reference, plugin ABI 7
    double m_dispersion_scale = 1.0;
    double m_coulomb_scale = 1.0;
    std::vector<double> m_hb_triple_energy;   ///< per triple of m_hbonds, Eh; filled by calcHydrogenBonds when recording
    std::vector<GFNFFHalogenBond> m_xbonds;
    std::vector<ATMTriple> m_atm_triples;
    std::vector<GFNFFBatmTriple> m_batm_triples;
    std::vector<BondHBEntry> m_bond_hb_data;
    std::vector<HBGradEntry> m_hb_grad_entries;
    // CSR index of m_hb_grad_entries by H atom, insertion order preserved (B3, Sep 2026):
    // calcBonds() visits only the entries of its own H instead of scanning all of them.
    std::vector<int> m_hb_grad_offsets, m_hb_grad_list;
    // computeHBCoordinationNumbers work buffers (Nov 15, 2026): per-block pair lists and erf terms, the erf term per pair, the per-atom sums
    std::vector<std::vector<HBGradEntry>> m_hb_cn_part;
    std::vector<std::vector<double>> m_hb_cn_part_terms;
    std::vector<double> m_hb_cn_terms, m_hb_cn_sum;
    /// bridge-ring rule of the H-O core softening (RevSettings::well_mixed_hb_min_ring, Claude Generated Nov 18, 2026):
    /// per H the atoms within bond-graph distance min_ring - 3 of its donor (stamp = bond count), per HB-CN entry a skip
    /// flag, per H the softening count without the skipped contacts
    std::vector<std::vector<int>> m_hb_near;
    size_t m_hb_near_stamp = 0;
    std::vector<unsigned char> m_hb_soft_skip;
    std::vector<double> m_hb_cn_soft;
    std::vector<vdW> m_vdws;                    ///< UFF/QMDFF LJ non-bonded pairs

    // Cached bonded pairs for fast repulsion lookup
    std::set<std::pair<int,int>> m_bonded_pairs;

    // === Partitions + Accumulators ===
    std::vector<PartitionRanges> m_partitions;
    std::vector<FFAccumulator> m_accumulators;

    // === Result storage ===
    GeoGradMatrix m_result_gradient;  // WP-G: RowMajor
    FFEnergyComponents m_result_energy;
    FFTermTimings m_result_timings;  // Claude Generated (May 2026): aggregated per-term timing
    Vector m_dEdcn_total, m_dEdcn_bond_total;
    /// rev-gfnff 3a(ii): sum_k w_ik per atom - the CLAIM of i's other partners - plus the reduced
    /// dE/d(sum_i w_ik) coefficient of the Lambda chain rule
    Vector m_rev_share_sum;
    /// rev-gfnff 3a(ii): the reduced dE/d(sum_i w_ik) coefficient of the Lambda chain rule
    Vector m_dEdshare_total;
    /// rev-gfnff 3a(ii): the effective valence of the corner and its derivative w.r.t. the
    /// settled count. val_i = Val_Z + G(settled_i - Val_Z) (see shareExcess); dval_i = dG/dx.
    /// Both are consumed by calcBonds, which carries their whole chain rule locally.
    Vector m_rev_share_val, m_rev_share_dval;
    /// rev-gfnff 3a(ii) "conserving" share (Claude Generated, Sep 18, 2026, FABLE_REVIEW_2 A.5).
    /// f_i = smoothmin(1, Val_i / S_i) is a PER-ATOM quantity there (the delivered rule's f is
    /// per pair), so it is computed once per corner next to the sums and read by calcBonds.
    /// m_rev_share_dfdS(i) = d f_i / d S_i, which already contains d Val_i / d S_i - the excess
    /// budget of this mode is built from the same wide sum S_i, not from the settled count, so
    /// the whole chain rule rides the existing Lambda pass over the term weights and
    /// m_rev_share_dval is exactly 0 in this mode.
    Vector m_rev_share_f, m_rev_share_dfdS;
    /// Claude Generated (Nov 18, 2026, prototype P1): true while the sums of the non-H atoms of this corner are the
    /// H-first sums (RevSettings::share_h_first); read by applyValenceShareGradient for the extra chain through f_H.
    bool m_rev_share_hfirst = false;
    /// rev-gfnff 3a(ii) "conserving": the per-atom excess budget cap X_i (element/charge rule).
    /// Diagnostic only after prepareValenceShare; kept for the CURCUMA_SHAREDUMP table.
    Vector m_rev_share_cap;
    /// rev-gfnff 3a(iii): per BOND (m_bonds order) the well-form parameters of this corner.
    /// D > 0 = the depth, p1 = a (MG) or u (erf-Morse), p2 = beta (MG) or sigma (erf-Morse),
    /// all in ATOMIC units. form = 0 means "no table entry, use the Gaussian" for that bond.
    /// rev-gfnff 3a(iii): one bond's well parameters. form 1 = MG (p1 = a, p2 = beta),
    /// 2 = erf-Morse (p1 = u, p2 = sigma), 3 = the free-curvature MG of stage 3a(iii) step 2 /
    /// stage 3b (same p1/p2 meaning, plus dr0). dr0 is the fitted r0 OFFSET in Bohr, added to the
    /// model's own (dynamic) r0 before the well coordinate x = r - r0 - dr0 is formed; it is 0
    /// for forms 1 and 2, which inherit r0 unchanged.
    struct RevWellPar { double D = 0.0, p1 = 0.0, p2 = 0.0; int form = 0; double dr0 = 0.0;
        /// rev-gfnff P3 (Sep 23, 2026): weight of the UNCAPPED inner branch (0 = the y = 2 cap as
        /// always; 1 = a half-order row's full Morse-type wall). RevWellTableV2::halfOrderWeight.
        double uncap = 0.0;
        /// G0 'mixed' (Nov 17, 2026): apply the egbond_hb softening a -> a sqrt(1 - 0.1 hb_cn_H) to this MG well.
        bool hb_soft = false; };
    std::vector<RevWellPar> m_rev_well;
    /// rev-gfnff 3a(iii): the (fc, exponent, z_i, z_j) the current m_rev_well was built from.
    /// prepareWellForms() runs on every energy call (next to the share's own pass), but its
    /// inputs are per-bond CONSTANTS, so recomputing the erf-Morse bisection every step is pure
    /// cost - measured at 1.4x the whole react-MD wall time before this cache.
    /// (fc, exponent, z_i, z_j, rev_order) - rev_order is in the stamp because the
    /// bond-order-resolved table (form 3 / 'mg3') keys on it, and a rebuild can change it while
    /// leaving everything else alone. Claude Generated (Sep 20, 2026).
    /// + rev_pi_excess (Sep 25, 2026, P3 pi* prototype): it selects the pi-excess row.
    /// + rev_depth_scale (Nov 18, 2026, TM ligand depth prototype): outside form 7 it selects the form-6 kernel.
    ///   sizeof(std::vector) is unchanged, and only ff_workspace_gfnff.cpp (core) touches the member: no plugin ABI change.
    std::vector<std::array<double, 7>> m_rev_well_stamp;
    int m_rev_well_stamp_form = -1;
    /// rev-gfnff 3a(ii) (Claude Generated, Sep 14, 2026): the SMOOTH 1,3 proxy - the genuineness
    /// g_p of every pair of the corner's bond list, in m_bonds order. A compact polyhedron's
    /// perception carries 1,3 contacts as bonds - the six F...F contacts of a tetrahedral BF4-
    /// (1.867 A, tight bond order 0.4739) are the clearest case - and the wide term weight reads
    /// ~1 for them, so without a mask they claim the full valence of both ends and halve every
    /// genuine bond (BF4- at B-F = 1.143 A: +569.7 kcal/mol). The discrete test "the two ends
    /// share a BONDED neighbour" separates them from the migrating pair of an exchange transition
    /// state (tight bond order 0.4985, every continuous quantity within 5 % - see
    /// test_cases/revgfnff/_log/CIJ_STATUS.md), but a topology test is a switch, so this is its
    /// continuous stand-in: the BOND-ORDER LEAK
    ///     t_p = sum_{k != i,j} sigma_ik sigma_jk,   sigma = shareSettled(b) in [0, 1],
    ///     g_p = shareClip(1 - t_p)                  (1 = genuine bond, 0 = pure 1,3 contact),
    /// i.e. how much the bond order of i's and j's SHARED settled partner leaks onto this pair.
    /// sigma is the settled weight of the tight switch, so a 1,3 contact of two ends that are only
    /// contacts themselves (sigma = 0, e.g. B in BF4-) does not create a leak: the six F...F pairs
    /// read t = sigma_BF^2 = 1 exactly while the four B-F bonds read t = 0 exactly. Nothing is
    /// counted and no threshold is applied - t is a smooth function of the existing bond orders,
    /// C1 in every coordinate (shareClip is C1 and exactly 0/1 outside [0,1]).
    /// Consumed as: the claim of a pair on its ends' valence is w_p g_p (so a 1,3 contact consumes
    /// nothing), and its own well is multiplied by c_p = 1 - g_p (1 - (f_i + f_j)/2), which reads
    /// exactly 1 for a 1,3 contact and reduces to the plain share for a genuine bond. A pair with
    /// g = 0 keeps its own term, exactly as the over-coordination term keeps its 1,3 repulsion.
    std::vector<double> m_rev_share_g;      ///< g_p (per pair, m_bonds order)
    std::vector<char> m_rev_share_skip;     ///< 1 = pair outside the share (metal end, RevSettings::share_metal_pairs false); m_bonds order
    std::vector<double> m_rev_share_dg;     ///< dE/dg_p, accumulated by calcBonds
    std::vector<double> m_rev_share_gclip;  ///< dg_p/d t_p = -shareClipD(1 - t_p)
    std::vector<double> m_rev_share_sig;    ///< sigma_p = shareSettled(b_p)
    std::vector<double> m_rev_share_dsig;   ///< d sigma_p / d r_p (the three-body chain rule)
    std::vector<int> m_rev_share_stamp;     ///< scratch for the common-neighbour lookup
    std::vector<std::vector<int>> m_rev_adj; ///< per atom, the bond indices of the corner (m_bonds order)
    /// the other end of bond q as seen from atom a (rev-gfnff 3a(ii) 1,3 proxy)
    int otherEndOf(int q, int a) const { return (m_bonds[q].i == a) ? m_bonds[q].j : m_bonds[q].i; }
    GeoGradMatrix m_grad_before_cn;  ///< Gradient snapshot before CN chain-rule (diagnostic) — WP-G: RowMajor
    bool m_store_components = false;
    bool m_do_gradient = false;

    // Per-component result gradients
    // WP-G: RowMajor result gradient buffers
    GeoGradMatrix m_result_grad_bond, m_result_grad_angle, m_result_grad_torsion;
    GeoGradMatrix m_result_grad_repulsion, m_result_grad_coulomb, m_result_grad_dispersion;
    GeoGradMatrix m_result_grad_hb, m_result_grad_xb, m_result_grad_batm, m_result_grad_atm, m_result_grad_hbcoop, m_result_grad_hbq, m_result_grad_ionq2;

    // === Core execution ===
    void executeGFNFF(int partition);
    void executeUFF(int partition);    ///< Claude Generated (March 2026): UFF energy/gradient
    void executeCG(int partition);     ///< Sep 2026: coarse-grained LJ spheres/ellipsoids (ff_workspace_cg.cpp)
    void calcCGPairs(int partition);
    void executeQMDFF(int partition);  ///< Claude Generated (March 2026): QMDFF energy/gradient
    void postProcess(bool gradient);
    void reduce();

    // === GFN-FF energy term calculators (ported from ForceFieldThread) ===
    // The six bonded kernels take the accumulator, the list and the index range explicitly so
    // that the same code evaluates the primary and the alternative topology of a blend
    // (rev-gfnff stage 1b, Sep 2026).
    void calcBonds(FFAccumulator& acc, const std::vector<Bond>& list, std::pair<int, int> range);
    void calcAngles(FFAccumulator& acc, const std::vector<Angle>& list, std::pair<int, int> range);
    void calcDihedrals(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range);
    void calcExtraTorsions(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range);
    void calcInversions(FFAccumulator& acc, const std::vector<Inversion>& list, std::pair<int, int> range);
    void calcSTorsions(FFAccumulator& acc, const std::vector<GFNFFSTorsion>& list, std::pair<int, int> range);
    /// all six bonded kernels of one topology into `acc`
    void runBonded(FFAccumulator& acc, const PartitionRanges& pr, FFTermTimings* timings);
    /// rev-gfnff: continuous bond order of a pair at distance r (Bohr); dw = db/dr
    double revWeight(int i, int j, double r, double* dw) const {
        double d = 0.0;
        // rev_vb_bond_fade (Dec 6, 2026): the forced bond of a VB diabat uses its own switch (see RevSettings::vb_pair_i)
        const bool vb_pair = m_rev.vb_pair_i >= 0 && ((i == m_rev.vb_pair_i && j == m_rev.vb_pair_j) || (i == m_rev.vb_pair_j && j == m_rev.vb_pair_i));
        const double w = vb_pair ? RevGFNFF::bondOrder(r, m_rev.vb_pair_R, m_rev.vb_pair_k, &d)
                                 : RevGFNFF::bondOrder(r, m_rev.R(i, j), m_rev.bo_width, &d);
        const double denom = 1.0 - m_rev.w_join;
        if (w <= m_rev.w_join || denom <= 0.0) {
            if (dw) *dw = 0.0;
            return 0.0;
        }
        if (dw) *dw = d / denom;
        return (w - m_rev.w_join) / denom;
    }
    /// Claude Generated (Nov 2026): pair vector x_i - x_j of a rev-gfnff term that runs outside the bonded kernels
    /// (valence share, E_over, SQE hardness); with a periodic cell the minimum image (any cell shape since merge M6; rev-gfnff refuses a skewed cell at set-up).
    /// Without a cell it is the former expression m_geometry.row(i) - m_geometry.row(j), bit for bit.
    Eigen::Vector3d revPairVector(int i, int j) const {
        Eigen::Vector3d d = m_geometry.row(i) - m_geometry.row(j);
        if (m_cell_bohr.active)
            PBCUtils::minimumImage(m_cell_bohr, d(0), d(1), d(2));
        return d;
    }
    /// Claude Generated (Nov 2026): the atomic virial is requested for the running gradient call (as calculateSingle)
    bool virialRequested() const { return m_want_virial && m_do_gradient && m_method_type == FFMethodType::GFN_FF; }
    /// the raw (unshifted) term-weight switch, as the react scan sees it
    double revWeightRaw(int i, int j, double r, double* dw) const {
        return RevGFNFF::bondOrder(r, m_rev.R(i, j), m_rev.bo_width, dw);
    }
    /// rev-gfnff: bond order of a pair (tight switch: E_over sums and the repulsion blend)
    double revOrder(int i, int j, double r, double* db) const {
        return RevGFNFF::bondOrder(r, m_rev.R2(i, j), m_rev.bo2_width, db);
    }
    /// Claude Generated (Nov 15, 2026): d revOrder/dr alone (bit for bit the db of revOrder, without its erf)
    double revOrderD(int i, int j, double r) const {
        return RevGFNFF::bondOrderD(r, m_rev.R2(i, j), m_rev.bo2_width);
    }
    /// Claude Generated (Nov 15, 2026): r^2 > (far_c R2)^2, i.e. b2 switch argument below -30: b = 0 and db/dr = 0 exactly
    bool overPairFar(int i, int j, double r2, double far_c) const;
    /// rev-gfnff: repulsion blend weight of a pair (see RevSettings::bo4_center)
    double revBlend(int i, int j, double r, double* db) const {
        return RevGFNFF::bondOrder(r, m_rev.R4(i, j), m_rev.bo4_width, db);
    }
    /// rev-gfnff: repulsion blend weight of a NON-BONDED-list pair (tight switch, see RevSettings::bo5_center)
    double revBlendNB(int i, int j, double r, double* db) const {
        return RevGFNFF::bondOrder(r, m_rev.R5(i, j), m_rev.bo5_width, db);
    }
    /// rev-gfnff stage 1b: transition coordinate of a pair (medium switch, see RevSettings::bo3_center)
    double revCoord(int i, int j, double r, double* dc) const {
        return RevGFNFF::bondOrder(r, m_rev.R3(i, j), m_rev.bo3_width, dc);
    }
    /// rev-gfnff 3a(ii): C1 soft clip on [0, 1] — exactly 0 below and exactly 1 above, so an
    /// equilibrium bond (f > 1) is multiplied by exactly 1.0 and the term stays bit-identical.
    /// No free width: the smoothstep runs over the whole unit interval of f.
    static double shareClip(double x)
    {
        if (x <= 0.0) return 0.0;
        if (x >= 1.0) return 1.0;
        return x * x * (3.0 - 2.0 * x);
    }
    /// d shareClip / dx (0 at both ends, so the force is continuous)
    static double shareClipD(double x)
    {
        if (x <= 0.0 || x >= 1.0) return 0.0;
        return 6.0 * x * (1.0 - x);
    }
    /// rev-gfnff 3a(ii) (Claude Generated, Sep 2026): smooth excess valence - the softplus
    ///     G(x) = ln(1 + e^(beta x)) / beta,   0 for x <= 0, x for x >> 1/beta.
    /// The effective valence of an atom is Val_Z + G(sum_k sigma(b_ik) - Val_Z) with sigma the
    /// settled-partner weight (shareClip of the TIGHT bond order b, the same switch the
    /// over-coordination term sums). While an atom carries at most Val_Z partners the sum stays
    /// at or below Val_Z, G is 0 and the nominal valence is untouched - which is every ordinary
    /// equilibrium, including a bond stretched inside a molecule (fewer bonds, not more). G only
    /// grows once an atom has MORE partners than its nominal valence, which is also the only case
    /// in which the share can bite at all (f_i >= 1 follows from n_i <= Val_Z). It is what makes
    /// the valence hypervalent-correct: the fourth bond of an ammonium, the third of a hydronium
    /// and the fourth of a perchlorate are settled partners and are credited instead of halving
    /// the genuine bonds. beta is the one new GLOBAL constant of stage 3a(ii) - it sets how
    /// sharply the settled count crosses the nominal valence - and no element data is added.
    static constexpr double kShareExcessBeta = 50.0;
    static double shareExcess(double x)
    {
        const double y = kShareExcessBeta * x;
        if (y > 700.0) return x;                       // exp() overflow guard: G -> x
        return std::log1p(std::exp(y)) / kShareExcessBeta;
    }
    /// d G / dx = sigmoid(beta x) (0 and 1 at the ends, no kink anywhere)
    static double shareExcessD(double x)
    {
        const double y = kShareExcessBeta * x;
        if (y > 700.0) return 1.0;
        if (y < -700.0) return 0.0;
        return 1.0 / (1.0 + std::exp(-y));
    }
    /// rev-gfnff 3a(ii): the settled weight of ONE partner - the same unit-interval smoothstep,
    /// applied to the RESCALED tight bond order 2b - 1. "Settled" therefore means "past the middle
    /// of this pair's switching radius" (b > 1/2, i.e. r < R2), and the transition is a wide,
    /// C1-continuous ramp (b runs 0.05..0.95 over 0.39 R2), not a threshold. Rescaling matters:
    /// shareClip(b) itself credits a HALF-formed bond with half a valence, so at a 5-coordinate
    /// exchange carbon (four full bonds + one half-formed) the settled count already exceeds the
    /// nominal valence and the effective valence rises with it, cancelling the share exactly where
    /// it is needed. With 2b - 1 the four full bonds still read 0.9997 each while the half-formed
    /// one reads 0, so N_i stays below Val_Z and the share keeps its full strength. No new
    /// parameter: same smoothstep, rescaled argument.
    static double shareSettled(double b_order) { return shareClip(2.0 * b_order - 1.0); }
    /// d shareSettled / db (chain rule of the 2b - 1 rescaling)
    static double shareSettledD(double b_order) { return 2.0 * shareClipD(2.0 * b_order - 1.0); }
    /// rev-gfnff 3a(ii) "conserving" share (Claude Generated, Sep 18, 2026): a C1 smooth min(1, x)
    /// that is EXACTLY 1 for x >= 1 and EXACTLY x for x <= 1 - a, with a cubic joining the two.
    /// The exactness on both sides is the point, not a nicety: an equilibrium atom has
    /// Val_i >= S_i, i.e. x >= 1, so its share factor must come out as the literal 1.0 for the
    /// term to stay bit-identical; and an over-claimed atom must get the literal Val_i/S_i for
    /// sum_j f_i w_ij = min(Val_i, S_i) - the valence conservation the mode exists for - to hold.
    /// A softplus-based min satisfies neither (it is off by ln(2)/beta at x = 1).
    /// h(u) = -u^3/a^2 - 2u^2/a on [-a, 0] is the unique cubic with h(-a) = -a, h'(-a) = 1,
    /// h(0) = h'(0) = 0; it is monotone there (h' = -(u/a)(3u/a + 4) > 0).
    static double shareMinOne(double x, double a)
    {
        const double u = x - 1.0;
        if (u >= 0.0) return 1.0;
        if (u <= -a) return x;
        return 1.0 - u * u * u / (a * a) - 2.0 * u * u / a;
    }
    /// d shareMinOne / dx
    static double shareMinOneD(double x, double a)
    {
        const double u = x - 1.0;
        if (u >= 0.0) return 0.0;
        if (u <= -a) return 1.0;
        return -3.0 * u * u / (a * a) - 4.0 * u / a;
    }
    /// rev-gfnff 3a(ii): per-atom sum_k m_ik w_ik of the corner's bond list (main thread, per step)
    void prepareValenceShare();
    /// rev-gfnff 3a(ii) "conserving": per-atom budget cap, effective valence, f_i and df_i/dS_i
    void prepareConservingShare(bool fix_h);
    /// Claude Generated (Oct 16, 2026): the per-atom excess-budget cap X_i (m_rev_share_cap, 99 for a
    /// d-block element) of this corner - the qgroup / donor bookkeeping that used to live inside
    /// prepareConservingShare(); shared with calcOverCoordination() since the budget fix.
    void prepareShareCaps(bool fix_h);
    /// rev-gfnff 3a(iii): per-bond well-form parameters of the corner (D, a/u, tail), main thread
    void prepareWellForms();
    /// rev-gfnff 3a(iii): the erf-Morse offset u from 2 D h(-u/sigma)^2/sigma^2 = K (bisection)
    static double wellErfMorseU(double D, double sigma, double K);
    /// rev-gfnff 3a(ii): the chain rule of that sum and of the effective valence (after the partitions)
    void applyValenceShareGradient();
    /// rev-gfnff: over-coordination energy + gradient, main thread, after the partitions (Sep 2026)
    void calcOverCoordination(bool gradient);
    /// rev-gfnff stage 2: bond-hardness energy + gradient of the split charges (Sep 2026)
    void calcSqeHardness(bool gradient);
    // N1 (Nov 2026): each kernel is a template on VIRIAL; the false instantiation is the former kernel statement for
    // statement (if constexpr blocks discarded), the true one also contracts frame positions with gradient rows.
    // The non-template names above dispatch on m_want_virial outside the loops (merge Nov 2026: in the
    // rev-gfnff signature acc/list/range; the Impl templates are declared below).
    void calcDispersion(int p);
    void calcD4Dispersion(int p);
    void calcBondedRepulsion(int p);
    void calcNonbondedRepulsion(int p);
    void calcCoulomb(int p);
    /// Claude Generated (Nov 2026, B2): periodic Coulomb, real-space pairs and k vectors of partition p.
    void calcCoulombEwald(int p);
    void calcHydrogenBonds(int p);
    void calcHalogenBonds(int p);
    void calcHBCrossing(int p);   ///< HB-X: crossing estimator of the HB search radii (virial only)
    void calcXBCrossing(int p);   ///< HB-X: the same for the XB radii
    void calcATM(int p);
    void calcATMGradient(int p);
    void calcBATM(int p);
    void computeHBCoordinationNumbers(int p);
    template <bool VIRIAL> void calcBondsImpl(FFAccumulator& acc, const std::vector<Bond>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcAnglesImpl(FFAccumulator& acc, const std::vector<Angle>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcDihedralsImpl(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcExtraTorsionsImpl(FFAccumulator& acc, const std::vector<Dihedral>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcInversionsImpl(FFAccumulator& acc, const std::vector<Inversion>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcSTorsionsImpl(FFAccumulator& acc, const std::vector<GFNFFSTorsion>& list, std::pair<int, int> range);
    template <bool VIRIAL> void calcDispersionImpl(int p);
    template <bool VIRIAL> void calcD4DispersionImpl(int p);
    template <bool VIRIAL> void calcD4DispersionCompactImpl(int p);   // Dec 2026 (H11)
    template <bool VIRIAL> void calcBondedRepulsionImpl(int p);
    template <bool VIRIAL> void calcNonbondedRepulsionImpl(int p);
    template <bool VIRIAL, bool SCALED> void calcCoulombImpl(int p);  ///< SCALED: coulomb_14_oo_scale pair factors (Nov 2026)
    /// Claude Generated (Nov 2026, coulomb_14_oo_scale): q_j times the pair factor of (i < j), q_j itself when unlisted.
    double coulombPairScaledCharge(int i, int j, double qj) const
    {
        const auto it = m_coul_pair_scale.find(static_cast<long long>(i) * m_natoms + j);
        return it == m_coul_pair_scale.end() ? qj : qj * it->second;
    }
    template <bool VIRIAL> void calcCoulombEwaldImpl(int p);
    /// COOP = false is the former kernel statement for statement; COOP = true adds the hb_cooperativity factor.
    /// Dec 2026 (triclinic stage 1, devel): SKEW = skewed engine cell; SKEW false is the former kernel verbatim
    template <bool VIRIAL, bool COOP, bool SKEW = false> void calcHydrogenBondsImpl(int p);
    template <bool VIRIAL> void calcHydrogenBondsDispatch(int p);  ///< picks the COOP and SKEW instantiation (m_hb_coop, cell shape)
    void calcHydrogenBondsScaledBy(int p, double s);  ///< the unchanged kernel on the partition range, contributions times s
    void calcHydrogenBondsScaled(int p);  ///< hb_scale != 1: the unchanged kernel, then its contributions times s
    enum class ScaledTerm { Repulsion, Dispersion, Coulomb };
    /// term-scale != 1 (Nov 2026): runs `kernel` (the unchanged calc*Impl), then multiplies what it added to the
    /// accumulator of partition p (fields of `term`) by s
    void calcTermScaled(int p, ScaledTerm term, double s, const std::function<void()>& kernel);
    template <bool VIRIAL, bool SKEW = false> void calcHalogenBondsImpl(int p);  ///< SKEW: as calcHydrogenBondsImpl
    template <bool VIRIAL> void calcATMGradientImpl(int p);
    template <bool VIRIAL> void calcBATMImpl(int p);
    /// N1: CN chain rule, Ewald background and D4 tail parts of the virial (postProcess, gradient calls only)
    void postProcessVirial(bool has_term1b, const Vector& qtmp, bool tail_cn);

    // === UFF/QMDFF energy term calculators (Claude Generated March 2026) ===
    void calcUFFBonds(int p);
    void calcUFFAngles(int p);
    void calcUFFDihedrals(int p);
    void calcUFFInversions(int p);
    void calcUFFvdW(int p);
    void calcQMDFFBonds(int p);
    void calcQMDFFAngles(int p);

    // === Helpers ===

    /// Linear partition range for T threads.
    /// Claude Generated (Dec 2026): the products t * total and (t + 1) * total are formed in 64 bit;
    /// in 32 bit they overflow once total > 2^31 / T, e.g. 460e6 D4 pairs at 8 threads (100k atoms),
    /// which gave negative ranges and a SIGSEGV in the dispersion loop. The result still has to fit
    /// an int (total < 2^31), as the pair lists are indexed by int.
    static std::pair<int,int> linearRange(int total, int t, int T) {
        const std::int64_t tot = total;
        const int begin = static_cast<int>(static_cast<std::int64_t>(t) * tot / T);
        const int end = static_cast<int>(static_cast<std::int64_t>(t + 1) * tot / T);
        return {begin, end};
    }
};
