/*
 * <FFWorkspace GFN-FF Energy Term Calculators>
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
 * Claude Generated (March 2026): GFN-FF energy term calculators ported from
 * ForceFieldThread to FFWorkspace. Physics formulas are identical — only the
 * data access pattern changes (ranges on shared master lists, per-partition
 * accumulators instead of per-thread copies).
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF)
 * Reference: Fortran gfnff_engrad.F90 (energy and gradient formulas)
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "src/core/energy_calculators/ff_methods/pme.h"  // Dec 2026 (lgfnff)
#include "ff_workspace.h"
#include "gfnff_par.h"
#include "forcefieldfunctions.h"
#include "gfnff_geometry.h"
#include "src/core/units.h"
#include "src/core/curcuma_logger.h"
#include "src/core/math_compat.h"
#include "src/core/energy_calculators/dispersion/d4_pair_c6.h"  // fused D4 pair C6 (Oct 2026)
#include "coulomb_farfield.h"  // shared far-field threshold, CPU and GPU (Dec 19, 2026)
#include "coulomb_pair_simd.h"  // vectorised implicit Coulomb pairs (Dec 2026, C2-1)

#include <fmt/core.h>
#include <fmt/format.h>

#include <cmath>
#include <unordered_map>

// Claude Generated (Dec 2026, triclinic stage 1): minimum image of the kernels below. The orthorhombic branch is
// the Nov 2026 call verbatim; the skewed one is out of line. No inactive check: every call site sits inside a
// cell branch already. The HB and XB kernels do not use it: there the run-time branch moved the last bits of the
// orthorhombic gradient (gate B), so they take the cell shape as a template parameter (SKEW).
static inline void wsMinimumImage(const PBCUtils::CellGeometry& cell, double& dx, double& dy, double& dz)
{
    if (cell.ortho)
        PBCUtils::applyMinimumImageOrtho(cell.oc, dx, dy, dz);
    else
        PBCUtils::minimumImageGeneral(cell, dx, dy, dz);
}

// ============================================================================
// HB Coordination Numbers (must run before bonds, only on partition 0)
// Reference: Fortran gfnff_engrad.F90:361, gfnff_data_types.f90:88
// ============================================================================

void FFWorkspace::computeHBCoordinationNumbers(int p)
{
    // Only partition 0 runs this — it modifies the shared m_bonds array,
    // but each bond.hb_cn_H is written by only one entry, so no race.
    if (p != 0) return;
    if (m_bond_hb_data.empty()) return;

    static const std::vector<double>& rcov_base = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double kn = 27.5;
    constexpr double rcov_scal = 1.78;
    constexpr double thr = 900.0;

    std::unordered_map<int, double> hb_cn_map;
    m_hb_grad_entries.clear();
    constexpr double inv_sqrt_pi = 0.5641895835477563;

    for (const auto& entry : m_bond_hb_data) {
        int H = entry.H;
        int ati = m_atom_types[H];

        for (int B : entry.B_atoms) {
            int atj = m_atom_types[B];
            double dx = m_geometry(B, 0) - m_geometry(H, 0);
            double dy = m_geometry(B, 1) - m_geometry(H, 1);
            double dz = m_geometry(B, 2) - m_geometry(H, 2);
            if (m_cell_bohr.active)  // Nov 2026 (A4b): B as the image next to H, as in calcHydrogenBonds
                wsMinimumImage(m_cell_bohr, dx, dy, dz);
            double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > thr) continue;
            double r = std::sqrt(r2);

            double rcovij = rcov_scal * rcov_43 * (rcov_base[ati - 1] + rcov_base[atj - 1]);
            double arg = -kn * (r - rcovij) / rcovij;
            double tmp = 0.5 * (1.0 + curcuma_erf(arg));
            hb_cn_map[H] += tmp;

            double dCN_dr = inv_sqrt_pi * (-kn / rcovij) * std::exp(-arg * arg) / r;
            Eigen::Vector3d r_HB(dx, dy, dz);
            m_hb_grad_entries.push_back({H, B, -dCN_dr * r_HB, dCN_dr * r_HB});
        }
    }

    for (auto& bond : m_bonds) {
        if (bond.nr_hb < 1) continue;
        int H = -1;
        if (m_atom_types[bond.i] == 1) H = bond.i;
        else if (m_atom_types[bond.j] == 1) H = bond.j;
        if (H >= 0) {
            auto it = hb_cn_map.find(H);
            bond.hb_cn_H = (it != hb_cn_map.end()) ? it->second : 0.0;
        }
    }

    // CSR index by H atom. The per-H entry order equals the order the former linear
    // scan visited them, so the gradient accumulation order (and result) is unchanged.
    const int nat = static_cast<int>(m_atom_types.size());
    m_hb_grad_offsets.assign(nat + 1, 0);
    for (const auto& e : m_hb_grad_entries) ++m_hb_grad_offsets[e.H_atom + 1];
    for (int a = 0; a < nat; ++a) m_hb_grad_offsets[a + 1] += m_hb_grad_offsets[a];
    m_hb_grad_list.resize(m_hb_grad_entries.size());
    std::vector<int> fill(m_hb_grad_offsets.begin(), m_hb_grad_offsets.end() - 1);
    for (int k = 0; k < static_cast<int>(m_hb_grad_entries.size()); ++k)
        m_hb_grad_list[fill[m_hb_grad_entries[k].H_atom]++] = k;
}

// ============================================================================
// Periodic cell: local image frame of a bonded term
// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A4a)
//
// With an active cell every bonded term (bond, angle, torsion, inversion, sTors) is evaluated
// on a small local copy of its atoms in which each atom is the minimum image next to its chain
// predecessor (bond vector x_atom - x_ref taken as minimum image, Allen & Tildesley 2017,
// Sec. 1.6.3). So the bond, angle and torsion vectors are minimum-image vectors and a molecule
// that the input tears across a face gives the same term as the intact one. The local copy
// differs from the true positions by whole lattice vectors per atom, so d(term)/d(local
// position) = d(term)/d(true position): the gradient goes to the same atom indices as before,
// with the same sign. Without a cell nothing here runs; the kernels read m_geometry as before.
// ============================================================================

/// loc.row(slot) = loc.row(ref_slot) + minimum image of (geo.row(atom) - loc.row(ref_slot)).
static inline void placeMinimumImage(const PBCUtils::CellGeometry& cell, const GeoGradMatrix& geo,
                                     GeoGradMatrix& loc, int slot, int atom, int ref_slot)
{
    double d0 = geo(atom, 0) - loc(ref_slot, 0);
    double d1 = geo(atom, 1) - loc(ref_slot, 1);
    double d2 = geo(atom, 2) - loc(ref_slot, 2);
    PBCUtils::minimumImage(cell, d0, d1, d2);
    loc(slot, 0) = loc(ref_slot, 0) + d0;
    loc(slot, 1) = loc(ref_slot, 1) + d1;
    loc(slot, 2) = loc(ref_slot, 2) + d2;
}

/// Local frame of a four-atom chain a-b-c-d (torsions, sTors): b at its position, a and c
/// next to b, d next to c; slots 0..3 = a, b, c, d.
static inline void placeChainOfFour(const PBCUtils::CellGeometry& cell, const GeoGradMatrix& geo,
                                    GeoGradMatrix& loc, int a, int b, int c, int d)
{
    loc.row(1) = geo.row(b);
    placeMinimumImage(cell, geo, loc, 0, a, 1);
    placeMinimumImage(cell, geo, loc, 2, c, 1);
    placeMinimumImage(cell, geo, loc, 3, d, 2);
}

// ============================================================================
// Atomic virial of one term (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N1)
//
// Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates. For a term whose energy depends on the positions
// x_a^frame it was evaluated with (the kernel's image frame; plain positions without a cell), a strain moves every
// frame position affinely, so dE_term/d(eps_ab) = sum_a x_{a,a}^frame G_{a,b}, i.e. Xi_ab -= x_a G_b over the
// atoms of the term with the gradient rows G the term wrote. The row sum of one term is zero (translation
// invariance), so the origin of the frame drops out; positions are taken relative to the first atom to keep the
// products small. VirialTermRows records the accumulator rows before the term and reads the difference after it,
// so every write site of a kernel is covered without touching the kernel's arithmetic. An atom listed twice (an
// HB neighbour of B that is also the donor A) is counted once with its first frame position; the frames agree
// there (A4b closure). Pair kernels use virialPair(): Xi_ab -= d_a G_{i,b} with d = x_i - x_j (minimum image).
// ============================================================================
struct VirialTermRows {
    struct Entry {
        int atom;
        Eigen::Vector3d pos;
        Eigen::RowVector3d before;
    };
    std::vector<Entry> e;
    void begin() { e.clear(); }
    void add(int atom, const Eigen::Vector3d& pos, const GeoGradMatrix& grad)
    {
        for (const Entry& x : e)
            if (x.atom == atom)
                return;
        e.push_back({ atom, pos, grad.row(atom) });
    }
    void finish(const GeoGradMatrix& grad, Eigen::Matrix3d& xi) const
    {
        if (e.empty())
            return;
        const Eigen::Vector3d origin = e[0].pos;
        for (const Entry& x : e) {
            const Eigen::RowVector3d dG = grad.row(x.atom) - x.before;
            xi.noalias() -= (x.pos - origin) * dG;
        }
    }
};

/// Xi_ab -= d_a G_b for a pair term: d = x_i - x_j as the kernel formed it, G = gradient row added to atom i (atom j gets -G).
static inline void virialPair(Eigen::Matrix3d& xi, const Eigen::Vector3d& d_ij, const Eigen::Vector3d& grad_i)
{
    xi.noalias() -= d_ij * grad_i.transpose();
}

/**
 * @brief HB-X crossing estimator, one triple (Claude Generated, Nov 2026; derivation in docs/WP-PERIODIC-NONBONDED.md HB-X)
 *
 * The triple is listed while its normalised search criterion h = |d|^2/thr < 1, where d stands for the vectors of the
 * active criterion (one vector, or the sum over three for the HB case-1 sum of squares). An affine strain eps moves h
 * by dh/d(eps_ab) = 2 sum d_a d_b / thr, so the truncated energy has the impulsive virial E delta(h - 1) dh/d(eps).
 * Over the list, sum_t E_t delta(h_t - 1) is f(1), f(h) = density of the triples in h times their mean energy, which
 * is estimated from the shell h0 <= h < 1 (u = (h - h0)/(1 - h0)) with the weight (-2 + 6u)/(1 - h0): exact for an f
 * linear across the shell (int_0^1 w = 1, int_0^1 w (u - 1) = 0); the flat weight 1/(1 - h0) is biased by the slope of
 * f (measured: -10 bar at shell 0.05 on water). dh/d(eps) is taken on the surface (the triple scaled radially onto
 * it): 2 sum d d^T / sum |d|^2. Result: Xi += 2 E (-2 + 6u) / (1 - h0) * M, M = sum d d^T / sum |d|^2 (trace 1).
 * Outside the shell nothing is added.
 */
static inline void crossingShellAdd(Eigen::Matrix3d& xi, double E, double h, double h0, const Eigen::Vector3d* d, int nd)
{
    if (!(h >= h0 && h < 1.0))
        return;
    Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
    double n2 = 0.0;
    for (int k = 0; k < nd; ++k) {
        m.noalias() += d[k] * d[k].transpose();
        n2 += d[k].squaredNorm();
    }
    const double u = (h - h0) / (1.0 - h0);
    xi += (2.0 * E * (-2.0 + 6.0 * u) / ((1.0 - h0) * n2)) * m;
}

/// The row recorder exists only in the VIRIAL instantiation; the other gets an empty struct (no object, no code).
struct NoVirialRows { };
template <bool V> struct VirialRowsOf { using type = NoVirialRows; };
template <> struct VirialRowsOf<true> { using type = VirialTermRows; };

// ============================================================================
// Bond Stretching (GFN-FF exponential potential)
// Reference: Fortran gfnff_engrad.F90:675-721
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcBondsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].bonds;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    bool use_dynamic_r0 = (m_d3_cn.size() > 0);
    const bool pbc = m_cell_bohr.active;  // Nov 2026 (A4a): minimum-image bond vector

    for (int idx = begin; idx < end; ++idx) {
        const auto& bond = m_bonds[idx];

        Eigen::VectorXd vi = m_geometry.row(bond.i);
        Eigen::VectorXd vj = m_geometry.row(bond.j);
        if (pbc) {  // j as the image next to i; dr/dx_j is the same for every image of j
            double d0 = vj(0) - vi(0), d1 = vj(1) - vi(1), d2 = vj(2) - vi(2);
            wsMinimumImage(m_cell_bohr, d0, d1, d2);
            vj(0) = vi(0) + d0;
            vj(1) = vi(1) + d1;
            vj(2) = vi(2) + d2;
        }
        Matrix derivate;
        double rij = UFF::BondStretching(vi, vj, derivate, m_do_gradient);

        double r0_ij;
        if (use_dynamic_r0 && bond.z_i > 0 && bond.z_j > 0 &&
            bond.i < m_d3_cn.size() && bond.j < m_d3_cn.size()) {
            double cn_i = m_d3_cn(bond.i);
            double cn_j = m_d3_cn(bond.j);
            double ra = bond.r0_base_i + bond.cnfak_i * cn_i;
            double rb = bond.r0_base_j + bond.cnfak_j * cn_j;
            r0_ij = (ra + rb + bond.rabshift) * bond.ff;
        } else {
            r0_ij = bond.r0_ij;
        }

        double dr = rij - r0_ij;
        double alpha_orig = bond.exponent;
        double alpha = alpha_orig;
        double k_b = bond.fc;

        // egbond_hb: Modified exponent for HB X-H bonds
        // Reference: Fortran gfnff_engrad.F90:957-958
        if (bond.nr_hb >= 1) {
            constexpr double VBOND_SCALE = 0.9;
            double t1 = 1.0 - VBOND_SCALE;
            alpha = (-t1 * bond.hb_cn_H + 1.0) * alpha_orig;
        }

        double exp_term = std::exp(-alpha * dr * dr);
        double energy = k_b * exp_term;
        acc.energy.bond += energy;

        if (m_do_gradient) {
            double dEdr = -2.0 * alpha * dr * energy;
            acc.gradient.row(bond.i) += dEdr * derivate.row(0);
            acc.gradient.row(bond.j) += dEdr * derivate.row(1);
            if constexpr (VIRIAL) {  // N1: d = x_i - x_j (frame), G_i = dEdr * derivate.row(0)
                const Eigen::Vector3d d(vi(0) - vj(0), vi(1) - vj(1), vi(2) - vj(2));
                const Eigen::Vector3d gi = dEdr * Eigen::Vector3d(derivate(0, 0), derivate(0, 1), derivate(0, 2));
                virialPair(acc.virial.bond, d, gi);
            }

            // HB alpha-modulation chain-rule gradient
            if (bond.nr_hb >= 1) {
                constexpr double t1 = 0.1;
                double zz = t1 * alpha_orig * dr * dr * energy;
                int H = (m_atom_types[bond.i] == 1) ? bond.i : bond.j;
                if (H + 1 < static_cast<int>(m_hb_grad_offsets.size())) {
                    for (int k = m_hb_grad_offsets[H]; k < m_hb_grad_offsets[H + 1]; ++k) {
                        const auto& hbg = m_hb_grad_entries[m_hb_grad_list[k]];
                        acc.gradient.row(H) += zz * hbg.dCN_dH.transpose();
                        acc.gradient.row(hbg.B_atom) += zz * hbg.dCN_dB.transpose();
                        if constexpr (VIRIAL) {  // N1: B as the image next to H (computeHBCoordinationNumbers); G_B = zz dCN_dB
                            double d0 = m_geometry(hbg.B_atom, 0) - m_geometry(H, 0);
                            double d1 = m_geometry(hbg.B_atom, 1) - m_geometry(H, 1);
                            double d2 = m_geometry(hbg.B_atom, 2) - m_geometry(H, 2);
                            if (pbc)
                                wsMinimumImage(m_cell_bohr, d0, d1, d2);
                            virialPair(acc.virial.bond, Eigen::Vector3d(d0, d1, d2), Eigen::Vector3d(zz * hbg.dCN_dB));
                        }
                    }
                }
            }

            // Bond dr0/dCN chain-rule contribution
            if (use_dynamic_r0 && bond.z_i > 0 && bond.z_j > 0) {
                double yy = -dEdr;
                acc.dEdcn(bond.i) += yy * bond.ff * bond.cnfak_i;
                acc.dEdcn(bond.j) += yy * bond.ff * bond.cnfak_j;
                acc.dEdcn_bond(bond.i) += yy * bond.ff * bond.cnfak_i;
                acc.dEdcn_bond(bond.j) += yy * bond.ff * bond.cnfak_j;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_bond += (acc.gradient - grad_before);
}

// ============================================================================
// Angle Bending (GFN-FF cosine + distance damping)
// Reference: Fortran gfnff_engrad.F90:857-916
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcAnglesImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].angles;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double pi = 3.14159265358979323846;
    const double linear_threshold = 1.0e-6;
    const double atcuta = 0.595;
    constexpr double rcov_scale_angle = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_angle;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_angle;
    };

    // Nov 2026 (A4a): with a cell the positions come from the local image frame (slots 0, 1, 2 =
    // i, j, k; i and k next to the centre j), see placeMinimumImage(). Gradient rows below still
    // use angle.i/j/k.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(3, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& angle = m_angles[idx];
        int si = angle.i, sj = angle.j, sk = angle.k;
        if (pbc) {
            loc.row(1) = m_geometry.row(angle.j);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 0, angle.i, 1);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 2, angle.k, 1);
            si = 0; sj = 1; sk = 2;
        }
        auto i = G.row(si);
        auto j = G.row(sj);
        auto k = G.row(sk);
        Matrix derivate;
        double costheta = UFF::AngleBending(i, j, k, derivate, m_do_gradient);
        costheta = std::max(-1.0, std::min(1.0, costheta));

        double theta = std::acos(costheta);
        double theta0 = angle.theta0_ijk;
        double k_ijk = angle.fc;
        double energy, dedtheta;

        if (std::abs(pi - theta0) < linear_threshold) {
            double dtheta = theta - theta0;
            energy = k_ijk * dtheta * dtheta;
            dedtheta = 2.0 * k_ijk * dtheta;
        } else {
            double costheta0 = std::cos(theta0);
            double dcostheta = costheta - costheta0;
            energy = k_ijk * dcostheta * dcostheta;
            double sintheta = std::sin(theta);
            dedtheta = 2.0 * k_ijk * sintheta * (costheta0 - costheta);
        }

        double r_ij_sq = (i - j).squaredNorm();
        double r_jk_sq = (k - j).squaredNorm();

        double rcov_i = get_rcov_bohr(m_atom_types[angle.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[angle.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[angle.k]);

        double rcut_ij_sq = atcuta * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk_sq = atcuta * (rcov_j + rcov_k) * (rcov_j + rcov_k);

        double rr_ij = (r_ij_sq / rcut_ij_sq); rr_ij = rr_ij * rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk_sq); rr_jk = rr_jk * rr_jk;

        double damp_ij = 1.0 / (1.0 + rr_ij);
        double damp_jk = 1.0 / (1.0 + rr_jk);
        double damp = damp_ij * damp_jk;

        double damp2ij = (r_ij_sq > 1e-8) ? -2.0 * 2.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
        double damp2jk = (r_jk_sq > 1e-8) ? -2.0 * 2.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;

        acc.energy.angle += energy * damp;

        if (m_do_gradient) {
            // Claude Generated (Mar 2026): Use intermediate Vector to force column orientation
            // Mixing derivate.row() (1×3 row) with VectorXd (3×1 column) in += is undefined
            // in Eigen. Force all to column vectors first, matching ForceFieldThread pattern.
            Vector vab = (i - j).transpose();
            Vector vcb = (k - j).transpose();

            Vector term1 = energy * damp2ij * damp_jk * vab;
            Vector term2 = energy * damp2jk * damp_ij * vcb;

            Vector grad_i = dedtheta * damp * Vector(derivate.row(0));
            Vector grad_j = dedtheta * damp * Vector(derivate.row(1));
            Vector grad_k = dedtheta * damp * Vector(derivate.row(2));

            if constexpr (VIRIAL) {  // N1: frame positions i, j, k against the rows written below
                rows.begin();
                rows.add(angle.i, Eigen::Vector3d(i.transpose()), acc.gradient);
                rows.add(angle.j, Eigen::Vector3d(j.transpose()), acc.gradient);
                rows.add(angle.k, Eigen::Vector3d(k.transpose()), acc.gradient);
            }
            acc.gradient.row(angle.i) += (grad_i + term1).transpose();
            acc.gradient.row(angle.j) += (grad_j - term1 - term2).transpose();
            acc.gradient.row(angle.k) += (grad_k + term2).transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.angle);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_angle += (acc.gradient - grad_before);
}

// ============================================================================
// Dihedral Torsion (GFN-FF with distance damping)
// Reference: Fortran gfnff_engrad.F90:1041-1122
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcDihedralsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].dihedrals;
    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double atcutt = 0.505;
    const double atcutt_nci = 0.305;
    constexpr double rcov_scale_tors = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_tors;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_tors;
    };

    // Nov 2026 (A4a): local image frame with a cell (slots 0..3 = i, j, k, l), placeChainOfFour()
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& dih = m_dihedrals[idx];
        int si = dih.i, sj = dih.j, sk = dih.k, sl = dih.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, dih.i, dih.j, dih.k, dih.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        Matrix derivate;
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double V = dih.V;
        double n = dih.n;
        double phi0 = dih.phi0;
        // Primary torsion: E = V * (1 + cos(n*(phi - phi0) + pi)) * damp
        // Reference: gfnff_engrad.F90:1268 — c1 = n*(phi-phi0) + pi
        double c1 = n * (phi - phi0) + M_PI;
        double energy = V * (1.0 + std::cos(c1));

        // Three-bond distance damping
        Eigen::Vector3d ri = G.row(si).transpose();
        Eigen::Vector3d rj = G.row(sj).transpose();
        Eigen::Vector3d rk = G.row(sk).transpose();
        Eigen::Vector3d rl = G.row(sl).transpose();

        double r_ij_sq = (ri - rj).squaredNorm();
        double r_jk_sq = (rj - rk).squaredNorm();
        double r_kl_sq = (rk - rl).squaredNorm();

        double atcut = dih.is_nci ? atcutt_nci : atcutt;

        double rcov_i = get_rcov_bohr(m_atom_types[dih.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[dih.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[dih.k]);
        double rcov_l = get_rcov_bohr(m_atom_types[dih.l]);

        double rcut_ij = atcut * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk = atcut * (rcov_j + rcov_k) * (rcov_j + rcov_k);
        double rcut_kl = atcut * (rcov_k + rcov_l) * (rcov_k + rcov_l);

        double rr_ij = (r_ij_sq / rcut_ij); rr_ij *= rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk); rr_jk *= rr_jk;
        double rr_kl = (r_kl_sq / rcut_kl); rr_kl *= rr_kl;

        double damp_ij = 1.0 / (1.0 + rr_ij);
        double damp_jk = 1.0 / (1.0 + rr_jk);
        double damp_kl = 1.0 / (1.0 + rr_kl);
        double damp = damp_ij * damp_jk * damp_kl;

        acc.energy.dihedral += energy * damp;

        if (m_do_gradient) {
            double dEdphi = -V * n * std::sin(c1) * damp;

            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(dih.i, ri, acc.gradient);
                rows.add(dih.j, rj, acc.gradient);
                rows.add(dih.k, rk, acc.gradient);
                rows.add(dih.l, rl, acc.gradient);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(dih.i) += dEdphi * derivate.row(0);
            acc.gradient.row(dih.j) += dEdphi * derivate.row(1);
            acc.gradient.row(dih.k) += dEdphi * derivate.row(2);
            acc.gradient.row(dih.l) += dEdphi * derivate.row(3);

            // Damping gradient terms
            double damp2ij = (r_ij_sq > 1e-8) ? -4.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
            double damp2jk = (r_jk_sq > 1e-8) ? -4.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;
            double damp2kl = (r_kl_sq > 1e-8) ? -4.0 * rr_kl / (r_kl_sq * (1.0 + rr_kl) * (1.0 + rr_kl)) : 0.0;

            Eigen::Vector3d vij = ri - rj;
            Eigen::Vector3d vjk = rj - rk;
            Eigen::Vector3d vkl = rk - rl;

            Eigen::Vector3d t1 = energy * damp2ij * damp_jk * damp_kl * vij;
            Eigen::Vector3d t2 = energy * damp_ij * damp2jk * damp_kl * vjk;
            Eigen::Vector3d t3 = energy * damp_ij * damp_jk * damp2kl * vkl;

            // .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            acc.gradient.row(dih.i) += t1.transpose();
            acc.gradient.row(dih.j) += (-t1 + t2).transpose();
            acc.gradient.row(dih.k) += (-t2 + t3).transpose();
            acc.gradient.row(dih.l) += (-t3).transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.dihedral);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Extra Torsions (sp3-sp3 gauche, same formula)
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcExtraTorsionsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].extra_dihedrals;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double atcutt = 0.505;
    constexpr double rcov_scale_tors = 4.0 / 3.0;

    auto get_rcov_bohr = [&](int atomic_number) -> double {
        if (atomic_number >= 1 && atomic_number <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[atomic_number - 1] * rcov_scale_tors;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale_tors;
    };

    // Nov 2026 (A4a): local image frame with a cell, as in calcDihedrals()
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& dih = m_extra_dihedrals[idx];
        int si = dih.i, sj = dih.j, sk = dih.k, sl = dih.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, dih.i, dih.j, dih.k, dih.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        Matrix derivate;
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double V = dih.V;
        double n = dih.n;
        double phi0 = dih.phi0;
        // Extra torsion: same formula as primary — c1 = n*(phi-phi0) + π
        // Reference: gfnff_engrad.F90:1268 — ALL torsions with tlist(5)>0 use +π
        double c1 = n * (phi - phi0) + M_PI;
        double energy = V * (1.0 + std::cos(c1));

        Eigen::Vector3d ri = G.row(si).transpose();
        Eigen::Vector3d rj = G.row(sj).transpose();
        Eigen::Vector3d rk = G.row(sk).transpose();
        Eigen::Vector3d rl = G.row(sl).transpose();

        double r_ij_sq = (ri - rj).squaredNorm();
        double r_jk_sq = (rj - rk).squaredNorm();
        double r_kl_sq = (rk - rl).squaredNorm();

        double rcov_i = get_rcov_bohr(m_atom_types[dih.i]);
        double rcov_j = get_rcov_bohr(m_atom_types[dih.j]);
        double rcov_k = get_rcov_bohr(m_atom_types[dih.k]);
        double rcov_l = get_rcov_bohr(m_atom_types[dih.l]);

        double rcut_ij = atcutt * (rcov_i + rcov_j) * (rcov_i + rcov_j);
        double rcut_jk = atcutt * (rcov_j + rcov_k) * (rcov_j + rcov_k);
        double rcut_kl = atcutt * (rcov_k + rcov_l) * (rcov_k + rcov_l);

        double rr_ij = (r_ij_sq / rcut_ij); rr_ij *= rr_ij;
        double rr_jk = (r_jk_sq / rcut_jk); rr_jk *= rr_jk;
        double rr_kl = (r_kl_sq / rcut_kl); rr_kl *= rr_kl;

        double damp = (1.0 / (1.0 + rr_ij)) * (1.0 / (1.0 + rr_jk)) * (1.0 / (1.0 + rr_kl));

        acc.energy.dihedral += energy * damp;

        if (m_do_gradient) {
            double damp_ij = 1.0 / (1.0 + rr_ij);
            double damp_jk = 1.0 / (1.0 + rr_jk);
            double damp_kl = 1.0 / (1.0 + rr_kl);

            double dEdphi = -V * n * std::sin(c1) * damp;
            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(dih.i, ri, acc.gradient);
                rows.add(dih.j, rj, acc.gradient);
                rows.add(dih.k, rk, acc.gradient);
                rows.add(dih.l, rl, acc.gradient);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(dih.i) += dEdphi * derivate.row(0);
            acc.gradient.row(dih.j) += dEdphi * derivate.row(1);
            acc.gradient.row(dih.k) += dEdphi * derivate.row(2);
            acc.gradient.row(dih.l) += dEdphi * derivate.row(3);

            double damp2ij = (r_ij_sq > 1e-8) ? -4.0 * rr_ij / (r_ij_sq * (1.0 + rr_ij) * (1.0 + rr_ij)) : 0.0;
            double damp2jk = (r_jk_sq > 1e-8) ? -4.0 * rr_jk / (r_jk_sq * (1.0 + rr_jk) * (1.0 + rr_jk)) : 0.0;
            double damp2kl = (r_kl_sq > 1e-8) ? -4.0 * rr_kl / (r_kl_sq * (1.0 + rr_kl) * (1.0 + rr_kl)) : 0.0;

            Eigen::Vector3d t1 = energy * damp2ij * damp_jk * damp_kl * (ri - rj);
            Eigen::Vector3d t2 = energy * damp_ij * damp2jk * damp_kl * (rj - rk);
            Eigen::Vector3d t3 = energy * damp_ij * damp_jk * damp2kl * (rk - rl);

            // .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            acc.gradient.row(dih.i) += t1.transpose();
            acc.gradient.row(dih.j) += (-t1 + t2).transpose();
            acc.gradient.row(dih.k) += (-t2 + t3).transpose();
            acc.gradient.row(dih.l) += (-t3).transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.dihedral);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Inversions (out-of-plane bending)
// Reference: ForceFieldThread::CalculateGFNFFInversionContribution
// Uses domegadr analytical derivatives from gfnff_inversions.cpp
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcInversionsImpl(int p)
{
    // Claude Generated (Mar 2026): Complete inversion with gradient
    // Ported from ForceFieldThread::CalculateGFNFFInversionContribution
    // Reference: gfnff_engrad.F90:1355-1387
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].inversions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    constexpr double rcov_scale = 4.0 / 3.0;

    auto get_rcov = [&](int at) -> double {
        if (at >= 1 && at <= static_cast<int>(GFNFFParameters::covalent_rad_d3.size()))
            return GFNFFParameters::covalent_rad_d3[at - 1] * rcov_scale;
        return 1.0 * GFNFFParameters::gfnff_aatoau * rcov_scale;
    };

    auto calc_damp = [](double rsq, double rcov_a, double rcov_b) -> double {
        double rcut = GFNFFParameters::atcutt * (rcov_a + rcov_b) * (rcov_a + rcov_b);
        double rr = (rsq / rcut) * (rsq / rcut);
        return 1.0 / (1.0 + rr);
    };

    auto calc_ddamp = [](double r2_val, double rcov_a, double rcov_b) -> double {
        if (r2_val < 1e-8) return 0.0;
        double rcut_val = GFNFFParameters::atcutt * (rcov_a + rcov_b) * (rcov_a + rcov_b);
        double rr_val = (r2_val / rcut_val) * (r2_val / rcut_val);
        double one_plus_rr = 1.0 + rr_val;
        return -4.0 * rr_val / (r2_val * one_plus_rr * one_plus_rr);
    };

    // Nov 2026 (A4a): local image frame with a cell: the centre i at its position, its three
    // bonded neighbours as the images next to it (slots 0..3 = i, j, k, l); the 1-3 damping
    // distances nb1-nb2, nb1-nb3 follow from these positions.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& inv = m_inversions[idx];
        int si = inv.i, sj = inv.j, sk = inv.k, sl = inv.l;
        if (pbc) {
            loc.row(0) = m_geometry.row(inv.i);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 1, inv.j, 0);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 2, inv.k, 0);
            placeMinimumImage(m_cell_bohr, m_geometry, loc, 3, inv.l, 0);
            si = 0; sj = 1; sk = 2; sl = 3;
        }

        // Atom layout: i=center, j=nb1, k=nb2, l=nb3
        Eigen::Vector3d r_center = G.row(si).transpose();
        Eigen::Vector3d r_nb1 = G.row(sj).transpose();
        Eigen::Vector3d r_nb2 = G.row(sk).transpose();
        Eigen::Vector3d r_nb3 = G.row(sl).transpose();

        // Out-of-plane angle via calculateOutOfPlaneAngle
        Matrix derivate;
        double omega = GFNFF_Geometry::calculateOutOfPlaneAngle(
            r_center, r_nb1, r_nb2, r_nb3, derivate, m_do_gradient);

        // Damping: nb1 as hub (NOT star topology)
        // Reference: gfnff_engrad.F90:1356-1365
        double rcov_c = get_rcov(m_atom_types[inv.i]);
        double rcov_1 = get_rcov(m_atom_types[inv.j]);
        double rcov_2 = get_rcov(m_atom_types[inv.k]);
        double rcov_3 = get_rcov(m_atom_types[inv.l]);

        double rij_sq = (r_nb1 - r_center).squaredNorm();  // nb1-center: bond
        double rjk_sq = (r_nb1 - r_nb2).squaredNorm();     // nb1-nb2: 1-3 distance
        double rjl_sq = (r_nb1 - r_nb3).squaredNorm();     // nb1-nb3: 1-3 distance

        double damp_ij = calc_damp(rij_sq, rcov_c, rcov_1);
        double damp_jk = calc_damp(rjk_sq, rcov_2, rcov_1);
        double damp_jl = calc_damp(rjl_sq, rcov_1, rcov_3);
        double damp = damp_ij * damp_jk * damp_jl;

        // Energy and dE/domega
        double V = inv.fc;
        double et = 0.0;
        double dEdomega = 0.0;

        if (inv.potential_type == 0) {
            // Planar sp2: E = V*(1 - cos(omega)) * damp
            et = V * (1.0 - std::cos(omega));
            dEdomega = V * std::sin(omega) * damp;
        } else {
            // Saturated N: E = V*(cos(omega) - cos(omega0))^2 * damp
            double diff = std::cos(omega) - std::cos(inv.omega0);
            et = V * diff * diff;
            dEdomega = -2.0 * V * std::sin(omega) * diff * damp;
        }

        acc.energy.inversion += et * damp;

        if (m_do_gradient) {
            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(inv.i, r_center, acc.gradient);
                rows.add(inv.j, r_nb1, acc.gradient);
                rows.add(inv.k, r_nb2, acc.gradient);
                rows.add(inv.l, r_nb3, acc.gradient);
            }
            // PART 1: Omega derivative
            // Note: derivate.row() is 1×3; no transpose needed for row() += row()
            acc.gradient.row(inv.i) += dEdomega * derivate.row(0);
            acc.gradient.row(inv.j) += dEdomega * derivate.row(1);
            acc.gradient.row(inv.k) += dEdomega * derivate.row(2);
            acc.gradient.row(inv.l) += dEdomega * derivate.row(3);

            // PART 2: Damping gradient (nb1 as hub)
            // Reference: gfnff_engrad.F90:1379-1385
            double ddamp_ij = calc_ddamp(rij_sq, rcov_c, rcov_1);
            double ddamp_jk = calc_ddamp(rjk_sq, rcov_2, rcov_1);
            double ddamp_jl = calc_ddamp(rjl_sq, rcov_1, rcov_3);

            Eigen::Vector3d vab = r_nb1 - r_center;  // j - i
            Eigen::Vector3d vcb = r_nb1 - r_nb2;     // j - k
            Eigen::Vector3d vdc = r_nb1 - r_nb3;     // j - l

            Eigen::Vector3d term1 = (et * ddamp_ij * damp_jk * damp_jl) * vab;
            Eigen::Vector3d term2 = (et * ddamp_jk * damp_ij * damp_jl) * vcb;
            Eigen::Vector3d term3 = (et * ddamp_jl * damp_ij * damp_jk) * vdc;

            // center: -term1, nb1(hub): +term1+term2+term3, nb2: -term2, nb3: -term3
            // Note: .transpose() converts Vector3d (3×1) to RowVector (1×3) for row() +=
            acc.gradient.row(inv.i) -= term1.transpose();
            acc.gradient.row(inv.j) += (term1 + term2 + term3).transpose();
            acc.gradient.row(inv.k) -= term2.transpose();
            acc.gradient.row(inv.l) -= term3.transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.inversion);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Triple Bond Torsions (sTors_eg)
// Reference: Fortran gfnff_engrad.F90:3454
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcSTorsionsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].storsions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Nov 2026 (A4a): local image frame with a cell. The sTors atoms ii-jj-kk-ll are not a bond
    // chain (jj and kk sit at the two ends of the C#C unit, about 7.5 Bohr apart); each step of
    // the chain is still far below L/2, so placeChainOfFour() images them consistently.
    const bool pbc = m_cell_bohr.active;
    GeoGradMatrix loc;
    if (pbc) loc.resize(4, 3);
    const GeoGradMatrix& G = pbc ? loc : m_geometry;
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& stor = m_storsions[idx];
        int si = stor.i, sj = stor.j, sk = stor.k, sl = stor.l;
        if (pbc) {
            placeChainOfFour(m_cell_bohr, m_geometry, loc, stor.i, stor.j, stor.k, stor.l);
            si = 0; sj = 1; sk = 2; sl = 3;
        }
        Matrix derivate;
        // GFN-FF uses Bohr coordinates internally (m_au = 1.0)
        double phi = GFNFF_Geometry::calculateDihedralAngle(
            G.row(si).transpose(),
            G.row(sj).transpose(),
            G.row(sk).transpose(),
            G.row(sl).transpose(),
            derivate, m_do_gradient);

        double erefhalf = stor.erefhalf;
        double energy = -erefhalf * std::cos(2.0 * phi) + erefhalf;
        acc.energy.stors += energy;

        if (m_do_gradient) {
            double dEdphi = 2.0 * erefhalf * std::sin(2.0 * phi);
            if constexpr (VIRIAL) {  // N1
                rows.begin();
                rows.add(stor.i, Eigen::Vector3d(G.row(si).transpose()), acc.gradient);
                rows.add(stor.j, Eigen::Vector3d(G.row(sj).transpose()), acc.gradient);
                rows.add(stor.k, Eigen::Vector3d(G.row(sk).transpose()), acc.gradient);
                rows.add(stor.l, Eigen::Vector3d(G.row(sl).transpose()), acc.gradient);
            }
            // derivate.row() is 1×3: no .transpose() needed for row() +=
            acc.gradient.row(stor.i) += dEdphi * derivate.row(0);
            acc.gradient.row(stor.j) += dEdphi * derivate.row(1);
            acc.gradient.row(stor.k) += dEdphi * derivate.row(2);
            acc.gradient.row(stor.l) += dEdphi * derivate.row(3);
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.stors);
        }
    }

    // Track sTorsion gradient in torsion component (matches ForceFieldThread)
    if (acc.has_components && m_do_gradient)
        acc.grad_torsion += (acc.gradient - grad_before);
}

// ============================================================================
// Dispersion (GFN-FF modified BJ damping)
// Reference: gfnff_gdisp0.f90:365-377
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcDispersionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup: the D4 list is walked in its own
    // (sorted) order, so after the first binary search each lookup is a direct hit.
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    for (int idx = begin; idx < end; ++idx) {
        const auto& disp = m_dispersions[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        double rij = rij_vec.norm();

        if (rij > disp.r_cut || rij < 1e-8) continue;

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp.r0_squared * disp.r0_squared * disp.r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp.r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp.r4r2ij * t8;
        double energy = -disp.C6 * disp_sum * disp.zetac6;
        acc.energy.dispersion += energy;

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp.r4r2ij * d8;
            double dEdr = -disp.C6 * disp.zetac6 * ddisp_dr2 * rij;

            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1

            // dc6dcn chain-rule (Oct 2026: per-pair lookup; a pair outside the D4 list had a
            // zero matrix cell, and subtracting 0 left dEdcn unchanged, so it is skipped)
            double dc6_di, dc6_dj;
            if (m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj)) {
                double disp_value = disp_sum * disp.zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// ============================================================================
// D4 Dispersion (same formula, separate parameter list)
// Reference: gfnff_gdisp0.f90:365-377
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcD4DispersionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].d4_dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup (see calcDispersion).
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    // Claude Generated (Oct 2026): fused C6 - with a view, C6 and dC6/dCN of each pair are
    // evaluated here from per-atom data (same operations as D4ParameterGenerator's
    // getChargeWeightedC6 / computeDC6DCN, see d4_pair_c6.h) instead of read from the pair
    // list, which the generator then no longer rewrites every step. Pairs beyond r_cut are
    // skipped before any C6 work.
    const D4FusedC6View* fv = m_d4_fused_c6;
    constexpr int NREF = 7;  // D4ParameterGenerator::MAX_REF, row length of the view arrays
    for (int idx = begin; idx < end; ++idx) {
        const auto& disp = m_d4_dispersions[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): minimum image with a periodic
        // cell (no-op without one). r_cut < L_min/2 (GFNFF::dispersionRadiiBohr(), checked in
        // configurePeriodicCell()), so at most one image of j lies within r_cut of i, and it is
        // this one; energy, force and the dE/dCN terms below all use it.
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();

        if (rij > disp.r_cut || rij < 1e-10) continue;

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp.r0_squared * disp.r0_squared * disp.r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp.r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp.r4r2ij * t8;
        // C6(i,j) = sum_b g_i[Z_j][b] w_j[b] (fused) or the value stored in the pair
        size_t g_row = 0;
        double C6 = disp.C6;
        if (fv) {
            g_row = (static_cast<size_t>(disp.i) * fv->K + fv->slot[disp.j]) * NREF;
            C6 = D4PairC6::c6(fv->g + g_row, fv->w + static_cast<size_t>(disp.j) * NREF, fv->nb[disp.j]);
        }
        double pair_energy = -C6 * disp_sum * disp.zetac6;
        acc.energy.dispersion += pair_energy;

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp.r4r2ij * d8;
            double dEdr = -C6 * disp.zetac6 * ddisp_dr2 * rij;

            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1: minimum-image d, CN part in postProcess

            // dc6dcn chain-rule, per-pair lookup (see calcDispersion); fused: computed here.
            // Every pair of the workspace list is in the generator's list, so the lookup of
            // the unfused path always succeeds once the pointer is set.
            double dc6_di, dc6_dj;
            bool have_dc6 = false;
            if (fv) {
                if (m_dc6dcn_ptr) {
                    const size_t jw = static_cast<size_t>(disp.j) * NREF;
                    D4PairC6::dc6dcn(fv->g_d + g_row, fv->dg_d + g_row, fv->w_d + jw, fv->dw_d + jw,
                                     fv->nb_d[disp.j], dc6_di, dc6_dj);
                    have_dc6 = true;
                }
            } else {
                have_dc6 = m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj);
            }
            if (have_dc6) {
                double disp_value = disp_sum * disp.zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// Claude Generated (Dec 2026, H11): calcD4DispersionImpl on the compact pair storage (compactD4Pairs()). A copy of
// the function above with the per-pair fields read from the tables (r4r2ij, R0^2 by element pair, zetac6 =
// zeta_i * zeta_j, one r_cut); every expression is the same, so energy and gradient are bitwise those of the full
// list. The full-list function stays unchanged (its instantiation is the former code). Change both together.
template <bool VIRIAL>
void FFWorkspace::calcD4DispersionCompactImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].d4_dispersions;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Pair-list position hint for the dc6dcn lookup (see calcDispersion).
    std::size_t dc6_hint = static_cast<std::size_t>(begin);
    // Claude Generated (Oct 2026): fused C6 - with a view, C6 and dC6/dCN of each pair are
    // evaluated here from per-atom data (same operations as D4ParameterGenerator's
    // getChargeWeightedC6 / computeDC6DCN, see d4_pair_c6.h) instead of read from the pair
    // list, which the generator then no longer rewrites every step. Pairs beyond r_cut are
    // skipped before any C6 work.
    const D4FusedC6View* fv = m_d4_fused_c6;
    static const bool fast_recip = [] { const char* e = curcuma::gfnff::devopt("dev_cpu_recip"); return e && e[0] == '1'; }();
    constexpr int NREF = 7;  // D4ParameterGenerator::MAX_REF, row length of the view arrays
    for (int idx = begin; idx < end; ++idx) {
        const D4PairCompact& disp = m_d4_compact[idx];

        Eigen::Vector3d ri = m_geometry.row(disp.i);
        Eigen::Vector3d rj = m_geometry.row(disp.j);
        Eigen::Vector3d rij_vec = ri - rj;
        // Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED A3b): minimum image with a periodic
        // cell (no-op without one). r_cut < L_min/2 (GFNFF::dispersionRadiiBohr(), checked in
        // configurePeriodicCell()), so at most one image of j lies within r_cut of i, and it is
        // this one; energy, force and the dE/dCN terms below all use it.
        if (m_cell_bohr.active)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();

        if (rij > m_d4c_rcut || rij < 1e-10) continue;
        // Claude Generated (Dec 2026): the table loads follow the range test (the list reaches 10 Bohr beyond the
        // evaluation radius, so up to about 40 % of the pairs (uniform density) end at the test above); values and operations unchanged.
        // H11: the values the full list held for this pair (checked bit for bit in compactD4Pairs())
        const size_t e_pair = static_cast<size_t>(m_d4c_slot[disp.i]) * m_d4c_K + m_d4c_slot[disp.j];
        const double disp_r0_squared = m_d4c_r0sq[e_pair];
        const double disp_r4r2ij = m_d4c_r4r2[e_pair];
        const double disp_zetac6 = m_d4c_zeta[disp.i] * m_d4c_zeta[disp.j];

        double r2 = rij * rij;
        double r6 = r2 * r2 * r2;
        double r0_6 = disp_r0_squared * disp_r0_squared * disp_r0_squared;
        double t6 = 1.0 / (r6 + r0_6);
        double r8 = r6 * r2;
        double r0_8 = r0_6 * disp_r0_squared;
        double t8 = 1.0 / (r8 + r0_8);

        double disp_sum = t6 + 2.0 * disp_r4r2ij * t8;
        // C6(i,j) = sum_b g_i[Z_j][b] w_j[b] (fused) or the value stored in the pair
        size_t g_row = 0;
        double C6 = disp.C6;
        if (fv) {
            g_row = (static_cast<size_t>(disp.i) * fv->K + fv->slot[disp.j]) * NREF;
            C6 = D4PairC6::c6(fv->g + g_row, fv->w + static_cast<size_t>(disp.j) * NREF, fv->nb[disp.j]);
        }
        double pair_energy = -C6 * disp_sum * disp_zetac6;
        acc.energy.dispersion += pair_energy;

        if (m_do_gradient) {
            double d6 = -6.0 * r2 * r2 * t6 * t6;
            double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            double ddisp_dr2 = d6 + 2.0 * disp_r4r2ij * d8;
            double dEdr = -C6 * disp_zetac6 * ddisp_dr2 * rij;

            // Claude Generated (Dec 2026): -gfnff.dev_cpu_recip 1: one division for the three components (the
            // quotient dEdr / rij times the vector; another rounding in the last bit)
            Eigen::Vector3d grad = fast_recip ? Eigen::Vector3d((dEdr / rij) * rij_vec) : Eigen::Vector3d(dEdr * rij_vec / rij);
            acc.gradient.row(disp.i) += grad.transpose();
            acc.gradient.row(disp.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.dispersion, rij_vec, grad);  // N1: minimum-image d, CN part in postProcess

            // dc6dcn chain-rule, per-pair lookup (see calcDispersion); fused: computed here.
            // Every pair of the workspace list is in the generator's list, so the lookup of
            // the unfused path always succeeds once the pointer is set.
            double dc6_di, dc6_dj;
            bool have_dc6 = false;
            if (fv) {
                if (m_dc6dcn_ptr) {
                    const size_t jw = static_cast<size_t>(disp.j) * NREF;
                    D4PairC6::dc6dcn(fv->g_d + g_row, fv->dg_d + g_row, fv->w_d + jw, fv->dw_d + jw,
                                     fv->nb_d[disp.j], dc6_di, dc6_dj);
                    have_dc6 = true;
                }
            } else {
                have_dc6 = m_dc6dcn_ptr && m_dc6dcn_ptr->lookup(disp.i, disp.j, dc6_hint, dc6_di, dc6_dj);
            }
            if (have_dc6) {
                double disp_value = disp_sum * disp_zetac6;
                acc.dEdcn(disp.i) -= dc6_di * disp_value;
                acc.dEdcn(disp.j) -= dc6_dj * disp_value;
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_dispersion += (acc.gradient - grad_before);
}

// ============================================================================
// Bonded Repulsion — E = repab * exp(-α*r^1.5) / r
// Reference: Fortran gfnff_engrad.F90:467-495
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcBondedRepulsionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].bonded_reps;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Nov 2026 (A4a): minimum-image pair vector with a cell (no-op without one); 20 Bohr < L_min/2
    // (activeCutoffsBohr()), so the nearest image is the only one within r_cut.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& rep = m_bonded_reps[idx];

        Eigen::Vector3d ri = m_geometry.row(rep.i);
        Eigen::Vector3d rj = m_geometry.row(rep.j);
        Eigen::Vector3d rij_vec = ri - rj;
        if (pbc)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();
        if (rij > rep.r_cut || rij < 1e-8) continue;

        double r_1_5 = rij * std::sqrt(rij);
        double exp_term = std::exp(-rep.alpha * r_1_5);
        double base_energy = rep.repab * exp_term / rij;
        acc.energy.bonded_rep += base_energy;

        if (m_do_gradient) {
            double dEdr = (-base_energy / rij - 1.5 * rep.alpha * std::sqrt(rij) * base_energy);
            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(rep.i) += grad.transpose();
            acc.gradient.row(rep.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.repulsion, rij_vec, grad);  // N1
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_repulsion += (acc.gradient - grad_before);
}

// ============================================================================
// Non-bonded Repulsion — same formula, different parameter set
// Reference: Fortran gfnff_engrad.F90:255-276
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcNonbondedRepulsionImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].nonbonded_reps;
    if (begin == end) return;
    // Non-bonded repulsion goes to total gradient only, NOT to g_rep component

    // Nov 2026 (A4a): minimum-image pair vector with a cell, as in calcD4Dispersion(): the list
    // holds pairs (i < j, each once, never images); r_cut 20 < L_min/2, so only the nearest image
    // of j can lie within r_cut of i, and no self-image can.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& rep = m_nonbonded_reps[idx];

        Eigen::Vector3d ri = m_geometry.row(rep.i);
        Eigen::Vector3d rj = m_geometry.row(rep.j);
        Eigen::Vector3d rij_vec = ri - rj;
        if (pbc)
            wsMinimumImage(m_cell_bohr, rij_vec[0], rij_vec[1], rij_vec[2]);
        double rij = rij_vec.norm();
        if (rij > rep.r_cut || rij < 1e-8) continue;

        double r_1_5 = rij * std::sqrt(rij);
        double exp_term = std::exp(-rep.alpha * r_1_5);
        double base_energy = rep.repab * exp_term / rij;
        acc.energy.nonbonded_rep += base_energy;

        if (m_do_gradient) {
            double dEdr = (-base_energy / rij - 1.5 * rep.alpha * std::sqrt(rij) * base_energy);
            Eigen::Vector3d grad = dEdr * rij_vec / rij;
            acc.gradient.row(rep.i) += grad.transpose();
            acc.gradient.row(rep.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.repulsion, rij_vec, grad);  // N1
        }
    }
}

// ============================================================================
// Coulomb (TERM 1: pairwise electrostatics)
// TERM 2+3 (self-energy) handled in postProcess()
// Reference: Fortran gfnff_engrad.F90:1378-1389
// ============================================================================

// Claude Generated (Oct 2026): exact far-field shortcut of the Coulomb pair term
// E = q_i q_j erf(gamma r)/r, gamma = 1/sqrt(alpha_i+alpha_j). For gamma r >= 6.5 (gamma^2 r^2 >= 42.25)
// erf(gamma r) is exactly 1.0 in FP64 (std::erf and portable_erf return 1.0 from x >= 5.9216, checked on
// 34 M grid points) and exp(-42.25) = 4.4e-19, so the derivative term gamma*exp*2/sqrt(pi)/r is ~3e-18
// relative to erf/r^2, below half an ulp: the pair becomes q_i q_j / r and the force -q_i q_j / r^3 * d.
// The test r^2 >= X2*(alpha_i+alpha_j) needs neither sqrt nor erf nor exp. Switch: -gfnff.farfield_shortcut.
static constexpr double COULOMB_FARFIELD_GAMMA_R = curcuma_coulomb_farfield::kGammaR;   // 6.5, shared with the GPU kernels
static constexpr double COULOMB_FARFIELD_X2 = COULOMB_FARFIELD_GAMMA_R * COULOMB_FARFIELD_GAMMA_R;  // 42.25

template <bool VIRIAL>
void FFWorkspace::calcCoulombImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].coulombs;
    const auto [atom_begin, atom_end] = m_partitions[p].coulomb_atoms;
    if (begin == end && atom_begin == atom_end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    // Claude Generated (Sep 2026): implicit pairs. Everything a pair needs is per-atom - the EEQ
    // charge and alpeeq (gamma_ij = 1/sqrt(alp_i+alp_j)) - so the N^2/2 list does not have to
    // exist. Storing it costs 128 bytes per pair: 3.4 GB and ~0.5 s of pure write bandwidth at
    // 7320 atoms, which no amount of threading removes (measured). Same formula and the same
    // i<j pair set as the stored path below; the CUDA k_coulomb_implicit kernel is the device
    // twin of this loop.
    if (atom_begin < atom_end) {
        const double sqrt_pi = 1.772453850905516;
        const bool have_q = (m_eeq_charges.size() == m_natoms);
        const bool have_alp = (m_coul_alp.size() == m_natoms);
        const bool far_field = m_farfield_shortcut;
#if defined(CURCUMA_COULOMB_SIMD)
        // Claude Generated (Dec 2026, C2-1): same pairs, same operations and same summation order with the pair
        // arithmetic in FP64 SIMD (coulomb_pair_simd.h, bitwise equal). The virial instantiation, the switch
        // -gfnff.farfield_shortcut false and builds without AVX2/AVX-512 keep the scalar loop below.
        if (!VIRIAL && have_q && have_alp && far_field) {
            if (m_do_gradient)
                curcuma_coulomb_simd::implicitPairs<true>(atom_begin, atom_end, m_natoms, m_geometry.data(),
                    m_eeq_charges.data(), m_coul_alp.data(), m_coulomb_implicit_rcut, acc.energy.coulomb,
                    acc.gradient.data());
            else
                curcuma_coulomb_simd::implicitPairs<false>(atom_begin, atom_end, m_natoms, m_geometry.data(),
                    m_eeq_charges.data(), m_coul_alp.data(), m_coulomb_implicit_rcut, acc.energy.coulomb, nullptr);
        } else
#endif
        if (have_q && have_alp) {
            for (int i = atom_begin; i < atom_end; ++i) {
                const double qi = m_eeq_charges(i);
                const double alp_i = m_coul_alp(i);
                if (std::isnan(qi) || alp_i <= 0.0) continue;
                const Eigen::Vector3d ri = m_geometry.row(i);
                for (int j = i + 1; j < m_natoms; ++j) {
                    const double qj = m_eeq_charges(j);
                    const double alp_j = m_coul_alp(j);
                    if (std::isnan(qj) || alp_j <= 0.0) continue;
                    const Eigen::Vector3d rij_vec = ri - m_geometry.row(j).transpose();
                    const double r2 = rij_vec.squaredNorm();
                    const double alp_sum = alp_i + alp_j;
                    if (far_field && r2 >= COULOMB_FARFIELD_X2 * alp_sum) {
                        // Far field: erf(gamma r) == 1.0 exactly, the exp term is below one ulp of
                        // 1/r^2 (see COULOMB_FARFIELD_X2). Same operations as the general branch
                        // with erf_term = 1.0 and derf_dr dropped, so the result is bit-identical.
                        const double rij = std::sqrt(r2);  // == rij_vec.norm()
                        if (rij > m_coulomb_implicit_rcut) continue;
                        acc.energy.coulomb += qi * qj / rij;
                        if (m_do_gradient) {
                            const double dEdr_pair = qi * qj * (-1.0 / (rij * rij));
                            const Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                            acc.gradient.row(i) += grad.transpose();
                            acc.gradient.row(j) -= grad.transpose();
                            if constexpr (VIRIAL)
                                virialPair(acc.virial.coulomb, rij_vec, grad);  // N1 (plain distances: cluster virial)
                        }
                        continue;
                    }
                    const double rij = rij_vec.norm();
                    if (rij > m_coulomb_implicit_rcut || rij < 1e-10) continue;

                    const double gamma_ij = 1.0 / std::sqrt(alp_sum);
                    const double gamma_r = gamma_ij * rij;
                    const double erf_term = curcuma_erf(gamma_r);
                    acc.energy.coulomb += qi * qj * erf_term / rij;

                    if (m_do_gradient) {
                        const double exp_term = std::exp(-gamma_r * gamma_r);
                        const double derf_dr = gamma_ij * exp_term * (2.0 / sqrt_pi);
                        const double dEdr_pair = qi * qj * (derf_dr / rij - erf_term / (rij * rij));
                        const Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                        acc.gradient.row(i) += grad.transpose();
                        acc.gradient.row(j) -= grad.transpose();
                        if constexpr (VIRIAL)
                            virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
                    }
                }
            }
        }
        if (acc.has_components && m_do_gradient)
            acc.grad_coulomb += (acc.gradient - grad_before);
        if (begin == end) return;
        if (acc.has_components && m_do_gradient) grad_before = acc.gradient;
    }

    for (int idx = begin; idx < end; ++idx) {
        const auto& coul = m_coulombs[idx];

        Eigen::Vector3d ri = m_geometry.row(coul.i);
        Eigen::Vector3d rj = m_geometry.row(coul.j);
        Eigen::Vector3d rij_vec = ri - rj;
        double rij = rij_vec.norm();
        if (rij > coul.r_cut || rij < 1e-10) continue;

        // Dynamic EEQ charges (fall back to static if unavailable/NaN)
        double qi = coul.q_i, qj = coul.q_j;
        if (m_eeq_charges.size() > 0) {
            double qi_dyn = m_eeq_charges(coul.i);
            double qj_dyn = m_eeq_charges(coul.j);
            if (!std::isnan(qi_dyn) && !std::isnan(qj_dyn)) {
                qi = qi_dyn;
                qj = qj_dyn;
            }
        }

        double gamma_r = coul.gamma_ij * rij;
        if (m_farfield_shortcut && gamma_r >= COULOMB_FARFIELD_GAMMA_R) {
            // Far field, same exact shortcut as the implicit loop above.
            acc.energy.coulomb += qi * qj / rij;
            if (m_do_gradient) {
                const double dEdr_pair = qi * qj * (-1.0 / (rij * rij));
                Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
                acc.gradient.row(coul.i) += grad.transpose();
                acc.gradient.row(coul.j) -= grad.transpose();
                if constexpr (VIRIAL)
                    virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
            }
            continue;
        }
        double erf_term = curcuma_erf(gamma_r);
        double energy_pair = qi * qj * erf_term / rij;
        acc.energy.coulomb += energy_pair;

        if (m_do_gradient) {
            const double sqrt_pi = 1.772453850905516;
            double exp_term = std::exp(-gamma_r * gamma_r);
            double derf_dr = coul.gamma_ij * exp_term * (2.0 / sqrt_pi);
            double dEdr_pair = qi * qj * (derf_dr / rij - erf_term / (rij * rij));

            Eigen::Vector3d grad = dEdr_pair * rij_vec / rij;
            acc.gradient.row(coul.i) += grad.transpose();
            acc.gradient.row(coul.j) -= grad.transpose();
            if constexpr (VIRIAL)
                virialPair(acc.virial.coulomb, rij_vec, grad);  // N1
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_coulomb += (acc.gradient - grad_before);
}

// ============================================================================
// Periodic Coulomb by Ewald summation (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED B2)
// Pair term of the GFN-FF Coulomb energy, sum_{i<j} q_i q_j erf(g_ij r)/r (calcCoulomb above), summed over
// all periodic images: point-charge Ewald sum plus the real-space Gaussian correction -erfc(g_ij r)/r per
// pair (ewald.h). Partition p takes the pair range [begin, end) of the per-step pair list and the k range
// [k_begin, k_end) of the half-space k list, both linear splits as every other list here, so the result at a
// fixed thread count is reproducible. Self, background and Gaussian background terms: postProcess().
// Charges: m_eeq_charges (fixed during the step, the non-periodic EEQ until B3); alp: m_coul_alp (alpeeq).
// ============================================================================
template <bool VIRIAL>
void FFWorkspace::calcCoulombEwaldImpl(int p)
{
    auto& acc = m_accumulators[p];
    const int T = m_num_threads;
    // Dec 2026 (lgfnff, experimental): the mesh sum is evaluated once (partition 0, own threads)
    if (auto* pme = m_pme_host; pme && acc.coulomb_potentials.size() != m_natoms) {
        pme->setThreads(T);
        if (p != 0)
            return;
        Matrix before;
        if (acc.has_components && m_do_gradient) before = acc.gradient;
        pme->prepare(*m_ewald, Eigen::MatrixXd(m_geometry), m_coul_alp);  // no-op when calculate() prepared it
        curcuma::ewald::EwaldEnergyTerms t;
        Eigen::MatrixXd g;
        Eigen::Matrix3d vir = Eigen::Matrix3d::Zero();
        pme->evaluate(m_eeq_charges, t, m_do_gradient ? &g : nullptr, (VIRIAL && m_do_gradient) ? &vir : nullptr);
        acc.energy.coulomb += t.real + t.reciprocal;
        acc.ewald_real += t.real;
        acc.ewald_recip += t.reciprocal;
        if (m_do_gradient)
            acc.gradient += g;
        if constexpr (VIRIAL) {
            if (m_do_gradient)
                acc.virial.coulomb += vir;
        }
        if (acc.has_components && m_do_gradient)
            acc.grad_coulomb += (acc.gradient - before);
        return;
    }
    const curcuma::ewald::EwaldGeometryCache& cache = *m_ewald_cache;  // built in calculate() for this geometry (P1)
    const auto [begin, end] = linearRange(static_cast<int>(cache.pairs.size()), p, T);
    const auto [k_begin, k_end] = linearRange(m_ewald->numberOfKVectors(), p, T);
    if (begin == end && k_begin == k_end)
        return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const bool want_pot = acc.coulomb_potentials.size() == m_natoms;
    curcuma::ewald::EwaldResult res;
    if (m_do_gradient)
        res.gradient = Eigen::MatrixXd::Zero(m_natoms, 3);
    if (want_pot)
        res.potentials = Eigen::VectorXd::Zero(m_natoms);

    const auto t0 = std::chrono::steady_clock::now();
    m_ewald->realSpaceRangeCached(cache, m_eeq_charges, begin, end, m_do_gradient, want_pot, res);
    const auto t1 = std::chrono::steady_clock::now();
    m_ewald->reciprocalRange(cache.table, m_eeq_charges, k_begin, k_end, m_do_gradient, want_pot, res);
    const auto t2 = std::chrono::steady_clock::now();
    acc.ewald_real_ms += std::chrono::duration<double, std::milli>(t1 - t0).count();
    acc.ewald_recip_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();

    acc.energy.coulomb += res.terms.real + res.terms.reciprocal;
    acc.ewald_real += res.terms.real;
    acc.ewald_recip += res.terms.reciprocal;
    if (m_do_gradient)
        acc.gradient += res.gradient;
    if (want_pot)
        acc.coulomb_potentials += res.potentials;
    if constexpr (VIRIAL) {
        // N1 (Nov 2026): separate passes over the same pair and k ranges (ewald.cpp, derivation there); the
        // self term is strain-independent, the background terms are added in postProcess().
        if (m_do_gradient) {
            m_ewald->realSpaceVirialRange(cache, m_eeq_charges, begin, end, acc.virial.coulomb);
            m_ewald->reciprocalVirialRange(cache.table, m_eeq_charges, k_begin, k_end, acc.virial.coulomb);
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_coulomb += (acc.gradient - grad_before);
}

// ============================================================================
// HB/XB Damping Helper Functions: ws_damping_short_range/ws_damping_long_range/
// ws_damping_out_of_line/ws_charge_scaling moved (Sep 2026) to gfnff_par.h under
// GFNFFParameters, so gfnff_method.cpp's detection-time strength pre-check can share them
// exactly. Brought into scope here via the `using namespace GFNFFParameters;` below.
// ============================================================================

// ============================================================================
// Hydrogen Bonds (three-body A-H...B)
// Reference: gfnff_engrad.F90 - abhgfnff_eg1, abhgfnff_eg2new, abhgfnff_eg3
// ============================================================================

template <bool VIRIAL, bool SKEW>
void FFWorkspace::calcHydrogenBondsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].hbonds;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    // Nov 2026 (WP-PERIODIC-NONBONDED A4b): with a cell each triple is evaluated in a local image
    // frame anchored on the hydrogen: A and B as the minimum images next to H, the neighbours of B and
    // the acceptor parent C next to B, the neighbours D of C next to C (case 3). All distances, the
    // out-of-line terms, the lone-pair vector and the H...B=C angle / D-B-C-H torsions therefore come
    // from minimum-image vectors of one consistent geometry, also for a molecule torn across a face.
    // The frame differs from the true positions by whole lattice vectors per atom, so the gradient rows
    // and signs are unchanged (same argument as placeMinimumImage). Without a cell imageNear() returns
    // the row of m_geometry, i.e. the former code path value for value.
    const bool pbc = m_cell_bohr.active;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        // Dec 2026 (triclinic stage 1): a run-time branch here moved the last bits of the orthorhombic kernel (gate B),
        // so the cell shape is a template parameter; SKEW false is the Nov 2026 statement
        if constexpr (SKEW)
            PBCUtils::minimumImageGeneral(m_cell_bohr, d0, d1, d2);
        else
            PBCUtils::applyMinimumImageOrtho(m_cell_bohr.oc, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    typename VirialRowsOf<VIRIAL>::type rows;  // N1

    for (int idx = begin; idx < end; ++idx) {
        const auto& hb = m_hbonds[idx];
        // Partitions own disjoint index ranges, so writing slot idx needs no lock.
        const bool record = m_record_hb_energies && idx < static_cast<int>(m_hb_triple_energy.size());
        if (record)
            m_hb_triple_energy[idx] = 0.0;

        Eigen::Vector3d pos_H = m_geometry.row(hb.j).transpose();
        Eigen::Vector3d pos_A = imageNear(hb.i, pos_H);
        Eigen::Vector3d pos_B = imageNear(hb.k, pos_H);

        double r_AH = (pos_H - pos_A).norm();
        double r_HB = (pos_B - pos_H).norm();
        double r_AB = (pos_B - pos_A).norm();

        if (r_AB > hb.r_cut) continue;

        double r_AH_4 = r_AH * r_AH * r_AH * r_AH;
        double r_HB_4 = r_HB * r_HB * r_HB * r_HB;
        double denom_DA = 1.0 / (r_AH_4 + r_HB_4);

        // HBond uses Phase 1 topology charges from struct (same as ForceFieldThread)
        // NOT Phase 2 EEQ charges — Fortran gfnff_engrad uses nhb1/nhb2 list charges
        double Q_H = ws_charge_scaling(hb.q_H, HB_ST, HB_SF);
        double Q_A = ws_charge_scaling(-hb.q_A, HB_ST, HB_SF);
        double Q_B = ws_charge_scaling(-hb.q_B, HB_ST, HB_SF);

        double bas = (Q_A * hb.basicity_A * r_AH_4 + Q_B * hb.basicity_B * r_HB_4) * denom_DA;
        double aci = (hb.acidity_B * r_AH_4 + hb.acidity_A * r_HB_4) * denom_DA;

        int elem_A = m_atom_types[hb.i];
        int elem_B = m_atom_types[hb.k];
        double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];

        double damp_short = ws_damping_short_range(r_AB, r_vdw_AB, HB_SCUT, HB_ALP);
        double damp_long = ws_damping_long_range(r_AB, HB_LONGCUT, HB_ALP);
        double damp_env = damp_short * damp_long;

        double damp_outl = ws_damping_out_of_line(r_AH, r_HB, r_AB, r_vdw_AB, HB_BACUT);

        double outl_nb_tot = 1.0;
        if (hb.case_type >= 2) {
            double hbnbcut_save = (elem_B == 7 && hb.neighbors_B.size() == 1) ? 2.0 : HB_NBCUT;
            for (int nb : hb.neighbors_B) {
                Eigen::Vector3d pos_nb = imageNear(nb, pos_B);
                double r_Anb = (pos_nb - pos_A).norm();
                double r_Bnb = (pos_nb - pos_B).norm();
                double expo_nb = (hbnbcut_save / r_vdw_AB) * ((r_Anb + r_Bnb) / r_AB - 1.0);
                outl_nb_tot *= (2.0 / (1.0 + std::exp(-expo_nb)) - 1.0);
            }
        }

        double rdamp;
        if (hb.case_type >= 2) {
            rdamp = damp_env * (1.8 / (r_HB * r_HB * r_HB) - 0.8 / (r_AB * r_AB * r_AB));
        } else {
            rdamp = damp_env / (r_AB * r_AB * r_AB);
        }

        // Case 4: Virtual LP (with gradient variables)
        // Claude Generated (Mar 2026): Port from ForceFieldThread with LP gradient support
        double outl_lp = 1.0;
        Eigen::Vector3d lp_pos = pos_B;
        double lp_dist = 0.0;
        int nbb_lp = 0;
        Eigen::Vector3d lp_vector = Eigen::Vector3d::Zero();
        if (hb.case_type == 4) {
            int z_B = m_atom_types[hb.k];
            double repz_B = (z_B >= 1 && z_B <= static_cast<int>(GFNFFParameters::repz.size()))
                          ? GFNFFParameters::repz[z_B - 1] : 1.0;
            lp_dist = 0.50 - 0.018 * repz_B;
            static constexpr double HBLPCUT = 56.0;

            nbb_lp = static_cast<int>(hb.neighbors_B.size());
            for (int nb_idx : hb.neighbors_B) {
                lp_vector += (imageNear(nb_idx, pos_B) - pos_B);
            }
            double vnorm = lp_vector.norm();
            if (vnorm > 1e-10 && nbb_lp > 0) {
                lp_pos = pos_B + (-lp_dist) * (lp_vector / vnorm);
                double ralp = (pos_A - lp_pos).norm();
                double expo_lp_val = (HBLPCUT / r_vdw_AB) * ((ralp + lp_dist + 1e-12) / r_AB - 1.0);
                outl_lp = 2.0 / (1.0 + std::exp(expo_lp_val));
            } else {
                nbb_lp = 0;
                outl_lp = 1.0;
            }
        }

        double qhoutl = Q_H * damp_outl * outl_nb_tot * outl_lp;

        // Case 3: eangl + etors (with gradient data)
        // Claude Generated (Mar 2026): Full port from ForceFieldThread with gradient
        // Reference: gfnff_engrad.F90:2574-2583 (egbend_nci_mul), 2529-2557 (egtors_nci_mul)
        double eangl = 1.0, etors = 1.0;
        struct TorsGrad {
            double energy;
            Eigen::Matrix<double, 4, 3> grad;
            int D_idx;
        };
        std::vector<TorsGrad> tors_data;
        Eigen::Matrix<double, 3, 3> gangl_3body = Eigen::Matrix<double, 3, 3>::Zero();
        int jj_idx = -1, kk_idx = -1, ll_idx = -1;

        if (hb.case_type == 3 && hb.acceptor_parent_index != -1) {
            int B_idx = hb.k;
            int C_idx = hb.acceptor_parent_index;
            int H_idx = hb.j;
            jj_idx = B_idx;
            kk_idx = C_idx;
            ll_idx = H_idx;

            // eangl: angle bending H...B=C (matching ForceFieldThread exactly)
            {
                double c0 = 120.0 * M_PI / 180.0;
                double fc_bend = 1.0 - BEND_HB;
                double kijk = fc_bend / ((std::cos(0.0) - std::cos(c0)) * (std::cos(0.0) - std::cos(c0)));

                Eigen::Vector3d va = imageNear(C_idx, pos_B);  // C next to B (A4b)
                Eigen::Vector3d vb = pos_B;
                Eigen::Vector3d vc = pos_H;

                Eigen::Vector3d vab = va - vb;
                Eigen::Vector3d vcb = vc - vb;
                double rab2_a = vab.squaredNorm();
                double rcb2_a = vcb.squaredNorm();
                Eigen::Vector3d vp = vcb.cross(vab);
                double rp = vp.norm() + 1e-14;

                double cosa = vab.dot(vcb) / (std::sqrt(rab2_a) * std::sqrt(rcb2_a) + 1e-14);
                cosa = std::clamp(cosa, -1.0, 1.0);
                double theta_a = std::acos(cosa);

                double ea, deddt;
                if (M_PI - c0 < 1e-6) {
                    double dt = theta_a - c0;
                    ea = kijk * dt * dt;
                    deddt = 2.0 * kijk * dt;
                } else {
                    ea = kijk * (cosa - std::cos(c0)) * (cosa - std::cos(c0));
                    deddt = 2.0 * kijk * std::sin(theta_a) * (std::cos(c0) - cosa);
                }
                eangl = 1.0 - ea;

                if (m_do_gradient) {
                    Eigen::Vector3d deda_v = vab.cross(vp) * (-deddt / (rab2_a * rp));
                    Eigen::Vector3d dedc_v = vcb.cross(vp) * (deddt / (rcb2_a * rp));
                    Eigen::Vector3d dedb_v = deda_v + dedc_v;
                    gangl_3body.row(0) = dedb_v.transpose();
                    gangl_3body.row(1) = -deda_v.transpose();
                    gangl_3body.row(2) = -dedc_v.transpose();
                }
            }

            // etors: product of torsion terms D-B-C-H (with gradient)
            const Eigen::Vector3d pos_C = imageNear(C_idx, pos_B);
            for (int D_idx : hb.neighbors_C) {
                if (D_idx == B_idx) continue;
                Matrix dihedral_grad;
                double phi = GFNFF_Geometry::calculateDihedralAngle(
                    imageNear(D_idx, pos_C),  // D next to C (A4b)
                    pos_B,
                    pos_C,
                    pos_H,
                    dihedral_grad, m_do_gradient);

                double tshift = TORS_HB;
                double fc_tors = (1.0 - tshift) / 2.0;
                double phi0_tors = M_PI / 2.0;
                int rn = 2;
                double dphi1 = phi - phi0_tors;
                double c1 = rn * dphi1 + M_PI;
                double et = (1.0 + std::cos(c1)) * fc_tors + tshift;
                double dij = -rn * std::sin(c1) * fc_tors;

                TorsGrad tg;
                tg.energy = et;
                tg.D_idx = D_idx;
                tg.grad = Eigen::Matrix<double, 4, 3>::Zero();
                if (m_do_gradient && dihedral_grad.rows() == 4) {
                    for (int a = 0; a < 4; ++a) {
                        tg.grad.row(a) = dij * dihedral_grad.row(a);
                    }
                }
                tors_data.push_back(tg);
            }

            etors = 1.0;
            for (const auto& tg : tors_data) {
                etors *= tg.energy;
            }
        }

        // Energy: case-specific formula (matching ForceFieldThread)
        double global_scale = 1.0;
        if (hb.case_type == 2 || hb.case_type == 4) global_scale = XHACI_GLOBABH;
        else if (hb.case_type == 3) global_scale = XHACI_COH;

        double E_HB;
        if (hb.case_type >= 2) {
            double const_val = hb.acidity_A * hb.basicity_B * Q_A * Q_B * global_scale;
            E_HB = -rdamp * qhoutl * const_val * eangl * etors;
        } else {
            E_HB = -bas * aci * rdamp * qhoutl;
        }
        acc.energy.hbond += E_HB;
        if (record)
            m_hb_triple_energy[idx] = E_HB;
        static const bool hb_dump = (curcuma::gfnff::devflag("dev_hb_dump"));  // once, not per triple
        if (hb_dump && std::abs(E_HB) > 1e-13) {
            fmt::print("HBTRIP A={:3d} H={:3d} B={:3d} case={} E={:.12f}\n",
                       hb.i+1, hb.j+1, hb.k+1, hb.case_type, E_HB);
        }

        // Claude Generated (May 2026, HB-investigation): per-case split for Fortran comparison
        switch (hb.case_type) {
            case 1: acc.energy.hbond_case1 += E_HB; ++acc.energy.hbond_case1_count; break;
            case 2: acc.energy.hbond_case2 += E_HB; ++acc.energy.hbond_case2_count; break;
            case 3: acc.energy.hbond_case3 += E_HB; ++acc.energy.hbond_case3_count; break;
            case 4: acc.energy.hbond_case4 += E_HB; ++acc.energy.hbond_case4_count; break;
            default: break;
        }

        // ========== ANALYTICAL GRADIENT CALCULATION ==========
        // Claude Generated (Mar 2026): Complete port from ForceFieldThread
        // Reference: gfnff_engrad.F90 - abhgfnff_eg1/eg2new/eg2_rnr/eg3
        if (m_do_gradient) {
            if constexpr (VIRIAL) {  // N1: every atom a gradient row below can reach, at its frame position
                rows.begin();
                rows.add(hb.i, pos_A, acc.gradient);
                rows.add(hb.j, pos_H, acc.gradient);
                rows.add(hb.k, pos_B, acc.gradient);
                for (int nb : hb.neighbors_B)
                    rows.add(nb, imageNear(nb, pos_B), acc.gradient);
                if (hb.case_type == 3 && hb.acceptor_parent_index != -1) {
                    const Eigen::Vector3d pc = imageNear(hb.acceptor_parent_index, pos_B);
                    rows.add(hb.acceptor_parent_index, pc, acc.gradient);
                    for (int D_idx : hb.neighbors_C)
                        if (D_idx != hb.k)
                            rows.add(D_idx, imageNear(D_idx, pc), acc.gradient);
                }
            }
            // Fortran convention distance vectors (all in Bohr)
            Eigen::Vector3d drab = pos_A - pos_B;  // A - B
            Eigen::Vector3d drah = pos_A - pos_H;  // A - H
            Eigen::Vector3d drbh = pos_B - pos_H;  // B - H

            double rab2 = r_AB * r_AB;
            double rbh2 = r_HB * r_HB;
            double rah2 = r_AH * r_AH;
            double rahprbh = r_AH + r_HB + 1e-12;

            // Damping derivative intermediates
            double ratio1 = std::pow(rab2 / HB_LONGCUT, HB_ALP);
            double shortcut = HB_SCUT * r_vdw_AB;
            double ratio3 = std::pow(shortcut / rab2, HB_ALP);
            double ddamp = (-2.0 * HB_ALP * ratio1 / (1.0 + ratio1))
                         + ( 2.0 * HB_ALP * ratio3 / (1.0 + ratio3));

            // Out-of-line intermediates for gradient
            double expo = (HB_BACUT / r_vdw_AB) * (rahprbh / r_AB - 1.0);
            if (expo > 15.0) continue;  // Fortran early return (gfnff_engrad.F90:1781)
            double ratio2 = std::exp(expo);

            Eigen::Vector3d ga = Eigen::Vector3d::Zero();
            Eigen::Vector3d gb = Eigen::Vector3d::Zero();
            Eigen::Vector3d gh = Eigen::Vector3d::Zero();

            if (hb.case_type >= 2) {
                // ===== Case 2/3/4: abhgfnff_eg2new gradient =====
                double p_bh = 1.8;   // 1 + hbabmix
                double p_ab = -0.8;  // -hbabmix
                double rbhdamp = damp_env * p_bh / (rbh2 * r_HB);
                double rabdamp = damp_env * p_ab / (rab2 * r_AB);

                double const_val = hb.acidity_A * hb.basicity_B * Q_A * Q_B * global_scale;
                double dterm  = -qhoutl * eangl * etors * const_val;
                double aterm  = -rdamp * Q_H * outl_nb_tot * outl_lp * eangl * etors * const_val;
                double nbterm = -rdamp * Q_H * damp_outl * outl_lp * eangl * etors * const_val;

                // Damping part: rab
                double gi = ((rabdamp + rbhdamp) * ddamp - 3.0 * rabdamp) / rab2;
                gi *= dterm;
                Eigen::Vector3d dg = gi * drab;
                ga = dg;
                gb = -dg;

                // Damping part: rbh
                gi = -3.0 * rbhdamp / rbh2;
                gi *= dterm;
                dg = gi * drbh;
                gb += dg;
                gh = -dg;

                // Out-of-line: rab
                double tmp1 = -2.0 * aterm * ratio2 * expo
                            / ((1.0 + ratio2) * (1.0 + ratio2))
                            / (rahprbh - r_AB);
                gi = -tmp1 * rahprbh / rab2;
                dg = gi * drab;
                ga += dg;
                gb -= dg;

                // Out-of-line: rah, rbh
                gi = tmp1 / r_AH;
                Eigen::Vector3d dga_outl = gi * drah;
                ga += dga_outl;
                gi = tmp1 / r_HB;
                Eigen::Vector3d dgb_outl = gi * drbh;
                gb += dgb_outl;
                gh += -dga_outl - dgb_outl;

                // Neighbor out-of-line gradient (Case >= 2)
                double hbnbcut_g = (elem_B == 7 && hb.neighbors_B.size() == 1) ? 2.0 : HB_NBCUT;
                for (size_t nb_i = 0; nb_i < hb.neighbors_B.size(); ++nb_i) {
                    int nb = hb.neighbors_B[nb_i];
                    Eigen::Vector3d pos_nb = imageNear(nb, pos_B);
                    Eigen::Vector3d dranb = pos_A - pos_nb;
                    Eigen::Vector3d drbnb = pos_B - pos_nb;
                    double ranb = dranb.norm();
                    double rbnb = drbnb.norm();
                    double ranbprbnb = ranb + rbnb + 1e-12;

                    double expo_nb_i = (hbnbcut_g / r_vdw_AB) * (ranbprbnb / r_AB - 1.0);
                    double ratio2_nb_i = std::exp(-expo_nb_i);
                    double outl_nb_i = 2.0 / (1.0 + ratio2_nb_i) - 1.0;

                    double outl_nb_others = 1.0;
                    if (std::abs(outl_nb_i) > 1e-12) {
                        outl_nb_others = outl_nb_tot / outl_nb_i;
                    }

                    double tmp2 = 2.0 * nbterm * outl_nb_others * ratio2_nb_i * expo_nb_i
                                / ((1.0 + ratio2_nb_i) * (1.0 + ratio2_nb_i))
                                / (ranbprbnb - r_AB);

                    double gi_nb = -tmp2 * ranbprbnb / rab2;
                    dg = gi_nb * drab;
                    ga += dg;
                    gb -= dg;

                    gi_nb = tmp2 / ranb;
                    Eigen::Vector3d dga_nb = gi_nb * dranb;
                    ga += dga_nb;
                    gi_nb = tmp2 / rbnb;
                    Eigen::Vector3d dgb_nb = gi_nb * drbnb;
                    gb += dgb_nb;
                    acc.gradient.row(nb) += (-dga_nb - dgb_nb).transpose();
                }

                // Case 4: LP out-of-line gradient
                if (hb.case_type == 4 && nbb_lp > 0) {
                    double lpterm = -rdamp * Q_H * damp_outl * outl_nb_tot * const_val;
                    double ralp = (pos_A - lp_pos).norm();
                    double rblp = lp_dist;
                    double ralpprblp = ralp + rblp + 1e-12;
                    static constexpr double HBLPCUT = 56.0;
                    double expo_lp_val = (HBLPCUT / r_vdw_AB) * (ralpprblp / r_AB - 1.0);
                    double ratio2_lp_val = std::exp(expo_lp_val);

                    // LP out-of-line: rab
                    double tmp3 = -2.0 * lpterm * ratio2_lp_val * expo_lp_val
                                / ((1.0 + ratio2_lp_val) * (1.0 + ratio2_lp_val))
                                / (ralpprblp - r_AB);
                    double gi_lp = -tmp3 * ralpprblp / rab2;
                    Eigen::Vector3d dg_lp = gi_lp * drab;
                    ga += dg_lp;
                    gb -= dg_lp;

                    // LP out-of-line: ralp
                    Eigen::Vector3d dralp = pos_A - lp_pos;
                    gi_lp = tmp3 / (ralp + 1e-12);
                    Eigen::Vector3d dga_lp = gi_lp * dralp;
                    ga += dga_lp;

                    // Fortran: gb -= dga (uses dga, not dgb)
                    gb -= dga_lp;
                    Eigen::Vector3d glp = -dga_lp;

                    // LP neighbor chain rule
                    double vnorm = lp_vector.norm();
                    if (vnorm > 1e-10) {
                        Eigen::Matrix3d gii = Eigen::Matrix3d::Zero();
                        for (int col = 0; col < 3; ++col) {
                            Eigen::Vector3d unit_vec = Eigen::Vector3d::Zero();
                            unit_vec(col) = -1.0;
                            gii.col(col) = -lp_dist * static_cast<double>(nbb_lp)
                                         * (unit_vec / vnorm + lp_vector * lp_vector(col) / std::pow(vnorm, 3.0));
                        }
                        Eigen::Vector3d gnb_lp = gii * glp;
                        gb += gnb_lp;
                        Eigen::Vector3d gnb_lp_share = gnb_lp / static_cast<double>(nbb_lp);
                        for (int nb_idx : hb.neighbors_B) {
                            acc.gradient.row(nb_idx) -= gnb_lp_share.transpose();
                        }
                    }
                }

                // Case 3: angle bending and torsion gradient contributions
                if (hb.case_type == 3 && jj_idx >= 0) {
                    double bterm_c3 = -rdamp * qhoutl * etors * const_val;
                    double tterm_c3 = -rdamp * qhoutl * eangl * const_val;

                    acc.gradient.row(jj_idx) += bterm_c3 * gangl_3body.row(0);
                    acc.gradient.row(kk_idx) += bterm_c3 * gangl_3body.row(1);
                    acc.gradient.row(ll_idx) += bterm_c3 * gangl_3body.row(2);

                    for (size_t k = 0; k < tors_data.size(); ++k) {
                        double factor_k = (std::abs(tors_data[k].energy) > 1e-12)
                                        ? etors / tors_data[k].energy : 0.0;
                        double t_k = factor_k * tterm_c3;
                        acc.gradient.row(tors_data[k].D_idx) += t_k * tors_data[k].grad.row(0);
                        acc.gradient.row(jj_idx)             += t_k * tors_data[k].grad.row(1);
                        acc.gradient.row(kk_idx)             += t_k * tors_data[k].grad.row(2);
                        acc.gradient.row(ll_idx)             += t_k * tors_data[k].grad.row(3);
                    }
                }
            } else {
                // ===== Case 1: abhgfnff_eg1 gradient =====
                double caa = Q_A * hb.basicity_A;
                double cbb = Q_B * hb.basicity_B;

                double rterm = -aci * rdamp * qhoutl;
                double dterm = -aci * bas * qhoutl;
                double sterm = -rdamp * bas * qhoutl;
                double aterm = -aci * bas * rdamp * Q_H;

                double denom_val = 1.0 / (r_AH_4 + r_HB_4);
                double tmp = denom_val * denom_val * 4.0;
                double dd24a = rah2 * r_HB_4 * tmp;
                double dd24b = rbh2 * r_AH_4 * tmp;

                // Donor-acceptor: bas
                double gi = (caa - cbb) * dd24a * rterm;
                ga = gi * drah;
                gi = (cbb - caa) * dd24b * rterm;
                gb = gi * drbh;
                gh = -ga - gb;

                // Donor-acceptor: aci
                gi = (hb.acidity_B - hb.acidity_A) * dd24a;
                Eigen::Vector3d dga_aci = gi * drah * sterm;
                ga += dga_aci;
                gi = (hb.acidity_A - hb.acidity_B) * dd24b;
                Eigen::Vector3d dgb_aci = gi * drbh * sterm;
                gb += dgb_aci;
                gh += -dga_aci - dgb_aci;

                // Damping: rab
                gi = rdamp * (ddamp - 3.0) / rab2;
                Eigen::Vector3d dg = gi * drab * dterm;
                ga += dg;
                gb -= dg;

                // Out-of-line: rab
                gi = aterm * 2.0 * ratio2 * expo * rahprbh
                   / ((1.0 + ratio2) * (1.0 + ratio2))
                   / (rahprbh - r_AB) / rab2;
                dg = gi * drab;
                ga += dg;
                gb -= dg;

                // Out-of-line: rah, rbh
                double tmp_outl = -2.0 * aterm * ratio2 * expo
                                / ((1.0 + ratio2) * (1.0 + ratio2))
                                / (rahprbh - r_AB);
                Eigen::Vector3d dga_outl = drah * tmp_outl / r_AH;
                ga += dga_outl;
                Eigen::Vector3d dgb_outl = drbh * tmp_outl / r_HB;
                gb += dgb_outl;
                gh += -dga_outl - dgb_outl;
            }

            // Accumulate: A=hb.i, B=hb.k, H=hb.j
            acc.gradient.row(hb.i) += ga.transpose();
            acc.gradient.row(hb.k) += gb.transpose();
            acc.gradient.row(hb.j) += gh.transpose();
            if constexpr (VIRIAL)
                rows.finish(acc.gradient, acc.virial.hbond);  // N1 (the expo > 15 'continue' above wrote no row: 0)
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_hb += (acc.gradient - grad_before);
}

// ============================================================================
// Halogen Bonds (three-body A-X...B)
// Reference: gfnff_engrad.F90 - rbxgfnff_eg
// ============================================================================

template <bool VIRIAL, bool SKEW>
void FFWorkspace::calcHalogenBondsImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].xbonds;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    // Nov 2026 (WP-PERIODIC-NONBONDED A4b): with a cell A and B are the minimum images next to the
    // halogen X (local image frame as in calcHydrogenBonds); the r_XB cut r_cut = 20 Bohr is below
    // L_min/2 (checked in GFNFF::activeCutoffsBohr), so the image of B within it is unique.
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& xb = m_xbonds[idx];

        Eigen::Vector3d pos_A = m_geometry.row(xb.i).transpose();
        Eigen::Vector3d pos_X = m_geometry.row(xb.j).transpose();
        Eigen::Vector3d pos_B = m_geometry.row(xb.k).transpose();
        if (pbc) {
            for (Eigen::Vector3d* p : { &pos_A, &pos_B }) {
                double d0 = (*p)(0) - pos_X(0), d1 = (*p)(1) - pos_X(1), d2 = (*p)(2) - pos_X(2);
                if constexpr (SKEW)  // Dec 2026: template parameter, see calcHydrogenBondsImpl
                    PBCUtils::minimumImageGeneral(m_cell_bohr, d0, d1, d2);
                else
                    PBCUtils::applyMinimumImageOrtho(m_cell_bohr.oc, d0, d1, d2);
                *p = Eigen::Vector3d(pos_X(0) + d0, pos_X(1) + d1, pos_X(2) + d2);
            }
        }

        Eigen::Vector3d r_AX_vec = pos_X - pos_A;
        Eigen::Vector3d r_XB_vec = pos_B - pos_X;
        Eigen::Vector3d r_AB_vec = pos_B - pos_A;

        double r_AX = r_AX_vec.norm();
        double r_XB = r_XB_vec.norm();
        double r_AB = r_AB_vec.norm();

        if (r_XB > xb.r_cut) continue;

        // Claude Generated (Mar 2026): Fixed to match ForceFieldThread exactly
        int elem_A = m_atom_types[xb.i];
        int elem_B = m_atom_types[xb.k];
        double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];

        double damp_short = ws_damping_short_range(r_XB, r_vdw_AB, XB_SCUT, HB_ALP);
        double damp_long = ws_damping_long_range(r_XB, HB_LONGCUT_XB, HB_ALP);

        // XB out-of-line: uses xbacut directly, not divided by radab
        double ratio_outl = (r_AX + r_XB) / r_AB;
        double expo_outl = XB_BACUT * (ratio_outl - 1.0);
        if (expo_outl > 15.0) continue;  // Early exit matching Fortran
        double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));

        double Q_X = ws_charge_scaling(xb.q_X, XB_ST, XB_SF);
        double Q_B = ws_charge_scaling(-xb.q_B, XB_ST, XB_SF);

        // Energy: R_damp = damp_short * damp_long * damp_outl / r_XB^3
        // (Fixed: was r_AB^3, now r_XB^3 matching ForceFieldThread/Fortran)
        double R_damp = damp_short * damp_long * damp_outl / (r_XB * r_XB * r_XB);
        double E_XB = -R_damp * Q_B * xb.acidity_X * Q_X;
        acc.energy.xbond += E_XB;

        // ========== ANALYTICAL GRADIENT CALCULATION ==========
        // Claude Generated (Mar 2026): Port from ForceFieldThread
        // Reference: gfnff_engrad.F90 - rbxgfnff_eg()
        if (m_do_gradient) {
            // Short-range damping derivative w.r.t. r_XB.
            // damp_s = 1/(1+t), t = (scut*rvdw/r^2)^alp, dt/dr = -2*alp*t/r
            // => d(damp_s)/dr = +2*alp*damp_s*t / (r*(1+t))
            // (Fortran rbxgfnff_eg: +2*hbalp*ratio3/(1+ratio3); Known Issue #46, sign was wrong)
            double ratio_short = XB_SCUT * r_vdw_AB / (r_XB * r_XB);
            double damp_short_term = std::pow(ratio_short, HB_ALP);
            double ddamp_short_dr = 2.0 * HB_ALP * damp_short * damp_short_term
                                  / (r_XB * (1.0 + damp_short_term));

            // Long-range damping derivative w.r.t. r_XB.
            // damp_l = 1/(1+u), u = (r^2/longcut)^alp, du/dr = 2*alp*u/r
            // => d(damp_l)/dr = -2*alp*damp_l*u / (r*(1+u))
            // (Fortran: -2*hbalp*ratio1/(1+ratio1); Known Issue #46, was r/longcut instead of 1/r)
            double ratio_long = (r_XB * r_XB) / HB_LONGCUT_XB;
            double damp_long_term = std::pow(ratio_long, HB_ALP);
            double ddamp_long_dr = -2.0 * HB_ALP * damp_long * damp_long_term
                                 / (r_XB * (1.0 + damp_long_term));

            // Out-of-line damping derivatives
            double exp_term = std::exp(expo_outl);
            double denom_outl = 1.0 + exp_term;
            double ddamp_outl_drAX = -2.0 * exp_term * XB_BACUT
                                   / (r_AB * denom_outl * denom_outl);
            double ddamp_outl_drXB = ddamp_outl_drAX;
            double ddamp_outl_drAB = 2.0 * exp_term * XB_BACUT * (r_AX + r_XB)
                                   / (r_AB * r_AB * denom_outl * denom_outl);

            // R_damp chain rule derivatives
            double dRdamp_drXB = (ddamp_short_dr * damp_long * damp_outl
                                + damp_short * ddamp_long_dr * damp_outl
                                + damp_short * damp_long * ddamp_outl_drXB) / (r_XB * r_XB * r_XB)
                               - 3.0 * R_damp / r_XB;
            double dRdamp_drAX = damp_short * damp_long * ddamp_outl_drAX / (r_XB * r_XB * r_XB);
            double dRdamp_drAB = damp_short * damp_long * ddamp_outl_drAB / (r_XB * r_XB * r_XB);

            double E_prefactor = -Q_B * xb.acidity_X * Q_X;
            double dE_drXB = E_prefactor * dRdamp_drXB;
            double dE_drAX = E_prefactor * dRdamp_drAX;
            double dE_drAB = E_prefactor * dRdamp_drAB;

            Eigen::Vector3d grad_rAX_unit = r_AX_vec / (r_AX + 1e-14);
            Eigen::Vector3d grad_rXB_unit = r_XB_vec / (r_XB + 1e-14);
            Eigen::Vector3d grad_rAB_unit = r_AB_vec / (r_AB + 1e-14);

            // A: dr_AX/dA = -unit_AX, dr_AB/dA = -unit_AB
            Eigen::Vector3d grad_A = -dE_drAX * grad_rAX_unit - dE_drAB * grad_rAB_unit;
            // X: dr_AX/dX = +unit_AX, dr_XB/dX = -unit_XB
            Eigen::Vector3d grad_X = dE_drAX * grad_rAX_unit - dE_drXB * grad_rXB_unit;
            // B: dr_XB/dB = +unit_XB, dr_AB/dB = +unit_AB
            Eigen::Vector3d grad_B = dE_drXB * grad_rXB_unit + dE_drAB * grad_rAB_unit;

            acc.gradient.row(xb.i) += grad_A.transpose();
            acc.gradient.row(xb.j) += grad_X.transpose();
            acc.gradient.row(xb.k) += grad_B.transpose();
            if constexpr (VIRIAL) {  // N1: frame anchored on X; grad_X = -(grad_A + grad_B)
                virialPair(acc.virial.xbond, Eigen::Vector3d(pos_A - pos_X), grad_A);
                virialPair(acc.virial.xbond, Eigen::Vector3d(pos_B - pos_X), grad_B);
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_xb += (acc.gradient - grad_before);
}

// ============================================================================
// ATM Three-Body Dispersion (Axilrod-Teller-Muto)
// Reference: external/cpp-d4/src/damping/atm.cpp:70-138
// ============================================================================

void FFWorkspace::calcATM(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].atm_triples;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    using namespace GFNFFParameters;

    for (int idx = begin; idx < end; ++idx) {
        const auto& triple = m_atm_triples[idx];

        Eigen::Vector3d pos_i = m_geometry.row(triple.i).transpose();
        Eigen::Vector3d pos_j = m_geometry.row(triple.j).transpose();
        Eigen::Vector3d pos_k = m_geometry.row(triple.k).transpose();

        double rij = (pos_i - pos_j).norm();
        double rik = (pos_i - pos_k).norm();
        double rjk = (pos_j - pos_k).norm();

        double r2ij = rij * rij, r2ik = rik * rik, r2jk = rjk * rjk;

        double c9 = triple.s9 * std::sqrt(std::fabs(triple.C6_ij * triple.C6_ik * triple.C6_jk));

        int zi = m_atom_types[triple.i], zj = m_atom_types[triple.j], zk = m_atom_types[triple.k];
        // Claude Generated (May 2026, GPU/CPU 8.9 µEh fix): GFN-FF covalent radii
        // (covalent_rad_d3). Earlier rcov_bohr (= r0_gfnff) was a GFN-FF-specific bond-r0
        // table, not the covalent radii ATM expects. Drove the polymer ATM mismatch.
        // (Jul 2026) The GPU uploads its rcov from this same covalent_rad_d3 array now.
        double r_cov_i = (zi > 0 && zi <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zi - 1] : 1.0;
        double r_cov_j = (zj > 0 && zj <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zj - 1] : 1.0;
        double r_cov_k = (zk > 0 && zk <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zk - 1] : 1.0;

        double r0ij = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_j) + triple.a2;
        double r0ik = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_k) + triple.a2;
        double r0jk = triple.a1 * std::sqrt(3.0 * r_cov_j * r_cov_k) + triple.a2;

        double rijk = rij * rik * rjk;
        double r2ijk = r2ij * r2ik * r2jk;
        double r3ijk = rijk * r2ijk;

        double fdmp = 1.0 / (1.0 + 6.0 * std::pow(r0ij * r0ik * r0jk / rijk, triple.alp / 3.0));

        double A = r2ij + r2jk - r2ik;
        double B = r2ij + r2ik - r2jk;
        double C = r2ik + r2jk - r2ij;
        double ang = (0.375 * A * B * C / r2ijk + 1.0) / r3ijk;

        acc.energy.atm += ang * fdmp * c9 / 3.0 * triple.triple_scale;
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_atm += (acc.gradient - grad_before);
}

// ============================================================================
// ATM Gradient (analytical)
// Reference: external/cpp-d4/src/damping/atm.cpp:141-289
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcATMGradientImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].atm_triples;
    if (begin == end) return;

    using namespace GFNFFParameters;

    for (int idx = begin; idx < end; ++idx) {
        const auto& triple = m_atm_triples[idx];

        Eigen::Vector3d pos_i = m_geometry.row(triple.i).transpose();
        Eigen::Vector3d pos_j = m_geometry.row(triple.j).transpose();
        Eigen::Vector3d pos_k = m_geometry.row(triple.k).transpose();

        Eigen::Vector3d rij_vec = pos_j - pos_i;
        Eigen::Vector3d rik_vec = pos_k - pos_i;
        Eigen::Vector3d rjk_vec = pos_k - pos_j;

        double rij = rij_vec.norm(), rik = rik_vec.norm(), rjk = rjk_vec.norm();
        double r2ij = rij * rij, r2ik = rik * rik, r2jk = rjk * rjk;

        // Negative c9 for gradient (dispersion is attractive)
        double c9 = -triple.s9 * std::sqrt(std::fabs(triple.C6_ij * triple.C6_ik * triple.C6_jk));

        int zi = m_atom_types[triple.i], zj = m_atom_types[triple.j], zk = m_atom_types[triple.k];
        // Claude Generated (May 2026): D3 covalent radii (matches GPU + ATM theory).
        double r_cov_i = (zi > 0 && zi <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zi - 1] : 1.0;
        double r_cov_j = (zj > 0 && zj <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zj - 1] : 1.0;
        double r_cov_k = (zk > 0 && zk <= static_cast<int>(covalent_rad_d3.size())) ? covalent_rad_d3[zk - 1] : 1.0;

        double r0ij = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_j) + triple.a2;
        double r0ik = triple.a1 * std::sqrt(3.0 * r_cov_i * r_cov_k) + triple.a2;
        double r0jk = triple.a1 * std::sqrt(3.0 * r_cov_j * r_cov_k) + triple.a2;
        double r0ijk = r0ij * r0ik * r0jk;

        double rijk = rij * rik * rjk;
        double r2ijk = r2ij * r2ik * r2jk;
        double r3ijk = rijk * r2ijk;
        double r5ijk = r2ijk * r3ijk;

        double tmp = std::pow(r0ijk / rijk, triple.alp / 3.0);
        double fdmp = 1.0 / (1.0 + 6.0 * tmp);
        double dfdmp = -2.0 * triple.alp * tmp * fdmp * fdmp;

        double A = r2ij + r2jk - r2ik;
        double B = r2ij + r2ik - r2jk;
        double C = r2ik + r2jk - r2ij;
        double ang = (0.375 * A * B * C / r2ijk + 1.0) / r3ijk;

        double dang_ij = -0.375 * (std::pow(r2ij, 3) + std::pow(r2ij, 2) * (r2jk + r2ik)
                          + r2ij * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ik + 3.0 * std::pow(r2ik, 2))
                          - 5.0 * std::pow(r2jk - r2ik, 2) * (r2jk + r2ik)) / r5ijk;

        double dang_ik = -0.375 * (std::pow(r2ik, 3) + std::pow(r2ik, 2) * (r2jk + r2ij)
                          + r2ik * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ij + 3.0 * std::pow(r2ij, 2))
                          - 5.0 * std::pow(r2jk - r2ij, 2) * (r2jk + r2ij)) / r5ijk;

        double dang_jk = -0.375 * (std::pow(r2jk, 3) + std::pow(r2jk, 2) * (r2ik + r2ij)
                          + r2jk * (3.0 * std::pow(r2ik, 2) + 2.0 * r2ik * r2ij + 3.0 * std::pow(r2ij, 2))
                          - 5.0 * std::pow(r2ik - r2ij, 2) * (r2ik + r2ij)) / r5ijk;

        double prefactor = c9 * triple.triple_scale / 3.0;
        Eigen::Vector3d dgij = prefactor * (-dang_ij * fdmp + ang * dfdmp) / r2ij * rij_vec;
        Eigen::Vector3d dgik = prefactor * (-dang_ik * fdmp + ang * dfdmp) / r2ik * rik_vec;
        Eigen::Vector3d dgjk = prefactor * (-dang_jk * fdmp + ang * dfdmp) / r2jk * rjk_vec;

        acc.gradient.row(triple.i) += -(dgij + dgik);
        acc.gradient.row(triple.j) += (dgij - dgjk);
        acc.gradient.row(triple.k) += (dgik + dgjk);
        if constexpr (VIRIAL) {  // N1: plain positions (ATM has no minimum image, A3b); Xi -= sum x G with origin i
            virialPair(acc.virial.atm, rij_vec, Eigen::Vector3d(dgij - dgjk));
            virialPair(acc.virial.atm, rik_vec, Eigen::Vector3d(dgik + dgjk));
        }
    }
}

// ============================================================================
// Bonded ATM (BATM) for 1,4-pairs
// Reference: gfnff_engrad.F90:3267-3334 (batmgfnff_eg)
// ============================================================================

template <bool VIRIAL>
void FFWorkspace::calcBATMImpl(int p)
{
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].batm_triples;
    if (begin == end) return;

    Matrix grad_before;
    if (acc.has_components && m_do_gradient) grad_before = acc.gradient;

    const double fqq = 3.0;

    for (int idx = begin; idx < end; ++idx) {
        const auto& batm = m_batm_triples[idx];

        Eigen::Vector3d i_pos = m_geometry.row(batm.i).transpose();
        Eigen::Vector3d j_pos = m_geometry.row(batm.j).transpose();
        Eigen::Vector3d k_pos = m_geometry.row(batm.k).transpose();

        Eigen::Vector3d rij_vec = j_pos - i_pos;
        Eigen::Vector3d rik_vec = k_pos - i_pos;
        Eigen::Vector3d rjk_vec = k_pos - j_pos;

        double r2ij = rij_vec.squaredNorm();
        double r2jk = rjk_vec.squaredNorm();
        double r2ik = rik_vec.squaredNorm();

        double rij = std::sqrt(r2ij), rjk = std::sqrt(r2jk), rik = std::sqrt(r2ik);

        double rijk3 = r2ij * r2jk * r2ik;
        double mijk = -r2ij + r2jk + r2ik;
        double imjk = r2ij - r2jk + r2ik;
        double ijmk = r2ij + r2jk - r2ik;

        double ang = 0.375 * ijmk * imjk * mijk / rijk3;
        double rav3 = std::pow(rijk3, 1.5);
        double angr9 = (ang + 1.0) / rav3;

        // Phase-1 topology charges (fixed)
        double fi = std::min(std::max(1.0 - fqq * m_topology_charges(batm.i), -4.0), 4.0);
        double fj = std::min(std::max(1.0 - fqq * m_topology_charges(batm.j), -4.0), 4.0);
        double fk = std::min(std::max(1.0 - fqq * m_topology_charges(batm.k), -4.0), 4.0);

        double c9 = fi * fj * fk * batm.zb3atm_i * batm.zb3atm_j * batm.zb3atm_k;
        double energy = c9 * angr9;
        acc.energy.batm += energy;

        if (m_do_gradient) {
            double dang_ij = -0.375 * (std::pow(r2ij, 3) + std::pow(r2ij, 2) * (r2jk + r2ik)
                                  + r2ij * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ik + 3.0 * std::pow(r2ik, 2))
                                  - 5.0 * std::pow(r2jk - r2ik, 2) * (r2jk + r2ik))
                                  / (rij * rijk3 * rav3);

            double dang_jk = -0.375 * (std::pow(r2jk, 3) + std::pow(r2jk, 2) * (r2ik + r2ij)
                                  + r2jk * (3.0 * std::pow(r2ik, 2) + 2.0 * r2ik * r2ij + 3.0 * std::pow(r2ij, 2))
                                  - 5.0 * std::pow(r2ik - r2ij, 2) * (r2ik + r2ij))
                                  / (rjk * rijk3 * rav3);

            double dang_ik = -0.375 * (std::pow(r2ik, 3) + std::pow(r2ik, 2) * (r2jk + r2ij)
                                  + r2ik * (3.0 * std::pow(r2jk, 2) + 2.0 * r2jk * r2ij + 3.0 * std::pow(r2ij, 2))
                                  - 5.0 * std::pow(r2jk - r2ij, 2) * (r2jk + r2ij))
                                  / (rik * rijk3 * rav3);

            Eigen::Vector3d dgij = -dang_ij * c9 * (rij_vec / rij);
            Eigen::Vector3d dgjk = -dang_jk * c9 * (rjk_vec / rjk);
            Eigen::Vector3d dgik = -dang_ik * c9 * (rik_vec / rik);

            acc.gradient.row(batm.j) += (-dgij + dgjk);
            acc.gradient.row(batm.k) += (-dgik - dgjk);
            acc.gradient.row(batm.i) += (dgij + dgik);
            if constexpr (VIRIAL) {  // N1: plain positions (BATM has no minimum image, A3b); origin at i
                virialPair(acc.virial.batm, rij_vec, Eigen::Vector3d(-dgij + dgjk));
                virialPair(acc.virial.batm, rik_vec, Eigen::Vector3d(-dgik - dgjk));
            }
        }
    }

    if (acc.has_components && m_do_gradient)
        acc.grad_batm += (acc.gradient - grad_before);
}

// ============================================================================
// N1 (Nov 2026): dispatch on the virial request outside the loops; the false instantiation is the
// former kernel, the true one also accumulates the atomic virial (ff_workspace.h, FFVirialComponents).
// ============================================================================
void FFWorkspace::calcBonds(int p)
{
    if (m_want_virial)
        calcBondsImpl<true>(p);
    else
        calcBondsImpl<false>(p);
}
void FFWorkspace::calcAngles(int p)
{
    if (m_want_virial)
        calcAnglesImpl<true>(p);
    else
        calcAnglesImpl<false>(p);
}
void FFWorkspace::calcDihedrals(int p)
{
    if (m_want_virial)
        calcDihedralsImpl<true>(p);
    else
        calcDihedralsImpl<false>(p);
}
void FFWorkspace::calcExtraTorsions(int p)
{
    if (m_want_virial)
        calcExtraTorsionsImpl<true>(p);
    else
        calcExtraTorsionsImpl<false>(p);
}
void FFWorkspace::calcInversions(int p)
{
    if (m_want_virial)
        calcInversionsImpl<true>(p);
    else
        calcInversionsImpl<false>(p);
}
void FFWorkspace::calcSTorsions(int p)
{
    if (m_want_virial)
        calcSTorsionsImpl<true>(p);
    else
        calcSTorsionsImpl<false>(p);
}
void FFWorkspace::calcDispersion(int p)
{
    if (m_dispersion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
            if (m_want_virial)
                calcDispersionImpl<true>(p);
            else
                calcDispersionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcDispersionImpl<true>(p);
    else
        calcDispersionImpl<false>(p);
}
void FFWorkspace::calcD4Dispersion(int p)
{
    if (m_d4_is_compact) {   // Dec 2026 (H11): compact pair storage (only GFN-FF with the fused C6 view)
        if (m_dispersion_scale != 1.0) {
            calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
                if (m_want_virial) calcD4DispersionCompactImpl<true>(p);
                else               calcD4DispersionCompactImpl<false>(p);
            });
            return;
        }
        if (m_want_virial) calcD4DispersionCompactImpl<true>(p);
        else               calcD4DispersionCompactImpl<false>(p);
        return;
    }
    if (m_dispersion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Dispersion, m_dispersion_scale, [this, p]() {
            if (m_want_virial)
                calcD4DispersionImpl<true>(p);
            else
                calcD4DispersionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcD4DispersionImpl<true>(p);
    else
        calcD4DispersionImpl<false>(p);
}
void FFWorkspace::calcBondedRepulsion(int p)
{
    if (m_repulsion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Repulsion, m_repulsion_scale, [this, p]() {
            if (m_want_virial)
                calcBondedRepulsionImpl<true>(p);
            else
                calcBondedRepulsionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcBondedRepulsionImpl<true>(p);
    else
        calcBondedRepulsionImpl<false>(p);
}
void FFWorkspace::calcNonbondedRepulsion(int p)
{
    if (m_repulsion_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Repulsion, m_repulsion_scale, [this, p]() {
            if (m_want_virial)
                calcNonbondedRepulsionImpl<true>(p);
            else
                calcNonbondedRepulsionImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcNonbondedRepulsionImpl<true>(p);
    else
        calcNonbondedRepulsionImpl<false>(p);
}
void FFWorkspace::calcCoulomb(int p)
{
    if (m_coulomb_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Coulomb, m_coulomb_scale, [this, p]() {
            if (m_want_virial)
                calcCoulombImpl<true>(p);
            else
                calcCoulombImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcCoulombImpl<true>(p);
    else
        calcCoulombImpl<false>(p);
}
void FFWorkspace::calcCoulombEwald(int p)
{
    if (m_coulomb_scale != 1.0) {  // term-scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcTermScaled(p, ScaledTerm::Coulomb, m_coulomb_scale, [this, p]() {
            if (m_want_virial)
                calcCoulombEwaldImpl<true>(p);
            else
                calcCoulombEwaldImpl<false>(p);
        });
        return;
    }
    if (m_want_virial)
        calcCoulombEwaldImpl<true>(p);
    else
        calcCoulombEwaldImpl<false>(p);
}
void FFWorkspace::calcHydrogenBonds(int p)
{
    if (m_hb_scale != 1.0) {  // hb_scale diagnostic (Nov 2026): the 1.0 path below stays the former code
        calcHydrogenBondsScaled(p);
        return;
    }
    if (m_cell_bohr.active && !m_cell_bohr.ortho) {  // Dec 2026 (triclinic stage 1)
        if (m_want_virial)
            calcHydrogenBondsImpl<true, true>(p);
        else
            calcHydrogenBondsImpl<false, true>(p);
        return;
    }
    if (m_want_virial)
        calcHydrogenBondsImpl<true>(p);
    else
        calcHydrogenBondsImpl<false>(p);
}

// hb_scale (Claude Generated, Nov 2026): diagnostic factor s on the hydrogen-bond term, not part of the
// reference (gfnff_engrad.F90 has no such factor). The unchanged kernel runs first; then everything it added
// to this partition's accumulator is multiplied by s: E_HB and its per-case split, the gradient rows (also the
// grad_hb component), the HB virial component and the recorded per-triple energies. E_HB is linear in the
// prefactor, so this is exactly the energy s * E_HB with its consistent gradient and virial. Not touched: the HB
// detection (same triples, pair-energy filter on the unscaled E_HB), the HB-CN modulation of the X-H bond
// strength (calcBonds, bond energy and its CN chain rule), the halogen bonds, the counts.
void FFWorkspace::calcHydrogenBondsScaled(int p)
{
    auto& acc = m_accumulators[p];
    const double s = m_hb_scale;
    const FFEnergyComponents e0 = acc.energy;
    const bool grad = m_do_gradient;
    GeoGradMatrix g0, ghb0;
    if (grad) {
        g0 = acc.gradient;
        if (acc.has_components)
            ghb0 = acc.grad_hb;
    }
    const Eigen::Matrix3d xi0 = acc.virial.hbond;

    if (m_cell_bohr.active && !m_cell_bohr.ortho) {  // Dec 2026 (triclinic stage 1)
        if (m_want_virial)
            calcHydrogenBondsImpl<true, true>(p);
        else
            calcHydrogenBondsImpl<false, true>(p);
    } else if (m_want_virial)
        calcHydrogenBondsImpl<true>(p);
    else
        calcHydrogenBondsImpl<false>(p);

    acc.energy.hbond = e0.hbond + s * (acc.energy.hbond - e0.hbond);
    acc.energy.hbond_case1 = e0.hbond_case1 + s * (acc.energy.hbond_case1 - e0.hbond_case1);
    acc.energy.hbond_case2 = e0.hbond_case2 + s * (acc.energy.hbond_case2 - e0.hbond_case2);
    acc.energy.hbond_case3 = e0.hbond_case3 + s * (acc.energy.hbond_case3 - e0.hbond_case3);
    acc.energy.hbond_case4 = e0.hbond_case4 + s * (acc.energy.hbond_case4 - e0.hbond_case4);
    if (grad) {
        acc.gradient = g0 + s * (acc.gradient - g0);
        if (acc.has_components)
            acc.grad_hb = ghb0 + s * (acc.grad_hb - ghb0);
    }
    if (m_want_virial)
        acc.virial.hbond = xi0 + s * (acc.virial.hbond - xi0);
    auto [begin, end] = m_partitions[p].hbonds;
    if (m_record_hb_energies)
        for (int idx = begin; idx < end && idx < static_cast<int>(m_hb_triple_energy.size()); ++idx)
            m_hb_triple_energy[idx] *= s;
}
// HB-X (Claude Generated, Nov 2026): crossing estimator of the HB/XB search radii, a pass of its own after the HB/XB
// kernels of the partition. The kernels are not touched: code added inside them (even when switched off at run time)
// changed the floating-point contraction of their VIRIAL instantiation and the last bits of the NPT pressure. The HB
// energies come from the per-triple record of calcHydrogenBondsImpl (switched on with the estimator, scaled by
// hb_scale); the frame is the kernel's (A and B as the images next to H). Derivation at crossingShellAdd().
void FFWorkspace::calcHBCrossing(int p)
{
    if (!m_want_virial || !m_hb_cross_on || !m_do_gradient)
        return;
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].hbonds;
    if (begin == end || static_cast<int>(m_hb_triple_energy.size()) < end)
        return;
    const bool pbc = m_cell_bohr.active;
    auto imageNear = [&](int atom, const Eigen::Vector3d& ref) -> Eigen::Vector3d {
        Eigen::Vector3d x = m_geometry.row(atom).transpose();
        if (!pbc)
            return x;
        double d0 = x(0) - ref(0), d1 = x(1) - ref(1), d2 = x(2) - ref(2);
        wsMinimumImage(m_cell_bohr, d0, d1, d2);
        return Eigen::Vector3d(ref(0) + d0, ref(1) + d1, ref(2) + d2);
    };
    for (int idx = begin; idx < end; ++idx) {
        const auto& hb = m_hbonds[idx];
        const double E = m_hb_triple_energy[idx];
        if (E == 0.0)
            continue;
        const Eigen::Vector3d pos_H = m_geometry.row(hb.j).transpose();
        const Eigen::Vector3d pos_A = imageNear(hb.i, pos_H);
        const Eigen::Vector3d pos_B = imageNear(hb.k, pos_H);
        const Eigen::Vector3d dv[3] = { pos_B - pos_A, pos_H - pos_A, pos_B - pos_H };
        const double rab2 = dv[0].squaredNorm();
        const double h1 = rab2 / m_hb_cross_thr1;
        const double h2 = (hb.case_type == 1) ? (rab2 + dv[1].squaredNorm() + dv[2].squaredNorm()) / m_hb_cross_thr2 : 0.0;
        if (h2 > h1)
            crossingShellAdd(acc.virial.hb_crossing, E, h2, m_hb_cross_h0, dv, 3);
        else
            crossingShellAdd(acc.virial.hb_crossing, E, h1, m_hb_cross_h0, dv, 1);
    }
}

// HB-X: the XB counterpart. The XB kernel keeps no per-triple record, so E_XB is re-evaluated here with the energy
// statements of calcHalogenBondsImpl (same helpers, same order; frame on X). Criterion h = max(r_AB^2/hbthr2,
// r_XB^2/r_cut^2).
void FFWorkspace::calcXBCrossing(int p)
{
    if (!m_want_virial || !m_hb_cross_on || !m_do_gradient)
        return;
    using namespace GFNFFParameters;
    auto& acc = m_accumulators[p];
    auto [begin, end] = m_partitions[p].xbonds;
    const bool pbc = m_cell_bohr.active;
    for (int idx = begin; idx < end; ++idx) {
        const auto& xb = m_xbonds[idx];
        Eigen::Vector3d pos_A = m_geometry.row(xb.i).transpose();
        Eigen::Vector3d pos_X = m_geometry.row(xb.j).transpose();
        Eigen::Vector3d pos_B = m_geometry.row(xb.k).transpose();
        if (pbc) {
            for (Eigen::Vector3d* q : { &pos_A, &pos_B }) {
                double d0 = (*q)(0) - pos_X(0), d1 = (*q)(1) - pos_X(1), d2 = (*q)(2) - pos_X(2);
                wsMinimumImage(m_cell_bohr, d0, d1, d2);
                *q = Eigen::Vector3d(pos_X(0) + d0, pos_X(1) + d1, pos_X(2) + d2);
            }
        }
        const Eigen::Vector3d dv[2] = { pos_B - pos_A, pos_B - pos_X };
        const double r_AX = (pos_X - pos_A).norm();
        const double r_XB = dv[1].norm();
        const double r_AB = dv[0].norm();
        if (r_XB > xb.r_cut)
            continue;
        const int elem_A = m_atom_types[xb.i];
        const int elem_B = m_atom_types[xb.k];
        const double r_vdw_AB = covalent_radii[elem_A - 1] + covalent_radii[elem_B - 1];
        const double damp_short = ws_damping_short_range(r_XB, r_vdw_AB, XB_SCUT, HB_ALP);
        const double damp_long = ws_damping_long_range(r_XB, HB_LONGCUT_XB, HB_ALP);
        const double expo_outl = XB_BACUT * ((r_AX + r_XB) / r_AB - 1.0);
        if (expo_outl > 15.0)
            continue;
        const double damp_outl = 2.0 / (1.0 + std::exp(expo_outl));
        const double Q_X = ws_charge_scaling(xb.q_X, XB_ST, XB_SF);
        const double Q_B = ws_charge_scaling(-xb.q_B, XB_ST, XB_SF);
        const double E = -(damp_short * damp_long * damp_outl / (r_XB * r_XB * r_XB)) * Q_B * xb.acidity_X * Q_X;
        const double h1 = dv[0].squaredNorm() / m_xb_cross_thr2;
        const double h2 = r_XB * r_XB / (xb.r_cut * xb.r_cut);
        if (h2 > h1)
            crossingShellAdd(acc.virial.xb_crossing, E, h2, m_hb_cross_h0, dv + 1, 1);
        else
            crossingShellAdd(acc.virial.xb_crossing, E, h1, m_hb_cross_h0, dv, 1);
    }
}

// term-scale switches (Claude Generated, Nov 2026): diagnostic factors repulsion_scale, dispersion_scale and
// coulomb_scale, not part of the reference. Same scheme as calcHydrogenBondsScaled: the unchanged kernel runs, then
// everything it added to this partition's accumulator for its term is multiplied by s (energy fields, gradient
// rows, the per-term gradient component, the dE/dCN of the dispersion kernels, the term's virial component; for the
// Coulomb kernels also the Ewald real/reciprocal split and the pair potentials dE/dq). Every term is linear in its
// prefactor, so this is exactly s * E_term with its consistent gradient and virial. The parts outside the kernels
// are scaled where they are formed: the D4 tail in setDispersionTail(), the Coulomb self term, the Ewald
// self/background terms and TERM 1b in postProcess().
void FFWorkspace::calcTermScaled(int p, ScaledTerm term, double s, const std::function<void()>& kernel)
{
    auto& acc = m_accumulators[p];
    const FFEnergyComponents e0 = acc.energy;
    const bool grad = m_do_gradient;
    GeoGradMatrix* comp = nullptr;
    Eigen::Matrix3d* xi = nullptr;
    switch (term) {
    case ScaledTerm::Repulsion:
        comp = &acc.grad_repulsion;
        xi = &acc.virial.repulsion;
        break;
    case ScaledTerm::Dispersion:
        comp = &acc.grad_dispersion;
        xi = &acc.virial.dispersion;
        break;
    case ScaledTerm::Coulomb:
        comp = &acc.grad_coulomb;
        xi = &acc.virial.coulomb;
        break;
    }
    GeoGradMatrix g0, gc0;
    Vector dcn0, pot0;
    if (grad) {
        g0 = acc.gradient;
        if (acc.has_components)
            gc0 = *comp;
        if (term == ScaledTerm::Dispersion)
            dcn0 = acc.dEdcn;
    }
    const Eigen::Matrix3d xi0 = *xi;
    const double er0 = acc.ewald_real, ek0 = acc.ewald_recip;
    const bool pot = term == ScaledTerm::Coulomb && acc.coulomb_potentials.size() == m_natoms;
    if (pot)
        pot0 = acc.coulomb_potentials;

    kernel();

    auto sc = [s](double& x, double x0) { x = x0 + s * (x - x0); };
    switch (term) {
    case ScaledTerm::Repulsion:
        sc(acc.energy.bonded_rep, e0.bonded_rep);
        sc(acc.energy.nonbonded_rep, e0.nonbonded_rep);
        break;
    case ScaledTerm::Dispersion:
        sc(acc.energy.dispersion, e0.dispersion);
        break;
    case ScaledTerm::Coulomb:
        sc(acc.energy.coulomb, e0.coulomb);
        sc(acc.ewald_real, er0);
        sc(acc.ewald_recip, ek0);
        if (pot)
            acc.coulomb_potentials = pot0 + s * (acc.coulomb_potentials - pot0);
        break;
    }
    if (grad) {
        acc.gradient = g0 + s * (acc.gradient - g0);
        if (acc.has_components)
            *comp = gc0 + s * (*comp - gc0);
        if (term == ScaledTerm::Dispersion)
            acc.dEdcn = dcn0 + s * (acc.dEdcn - dcn0);
    }
    if (m_want_virial)
        *xi = xi0 + s * (*xi - xi0);
}

void FFWorkspace::calcHalogenBonds(int p)
{
    if (m_cell_bohr.active && !m_cell_bohr.ortho) {  // Dec 2026 (triclinic stage 1)
        if (m_want_virial)
            calcHalogenBondsImpl<true, true>(p);
        else
            calcHalogenBondsImpl<false, true>(p);
        return;
    }
    if (m_want_virial)
        calcHalogenBondsImpl<true>(p);
    else
        calcHalogenBondsImpl<false>(p);
}
void FFWorkspace::calcATMGradient(int p)
{
    if (m_want_virial)
        calcATMGradientImpl<true>(p);
    else
        calcATMGradientImpl<false>(p);
}
void FFWorkspace::calcBATM(int p)
{
    if (m_want_virial)
        calcBATMImpl<true>(p);
    else
        calcBATMImpl<false>(p);
}
