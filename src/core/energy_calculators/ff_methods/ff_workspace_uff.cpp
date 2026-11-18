/*
 * <FFWorkspace UFF/QMDFF Energy Term Calculators>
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
 * Claude Generated (March 2026): UFF/QMDFF energy term calculators ported from
 * ForceFieldThread to FFWorkspace. Physics formulas are identical — only the
 * data access pattern changes (ranges on shared master lists, per-partition
 * accumulators instead of per-thread copies).
 *
 * Unit convention: UFF/QMDFF geometry is in Angström.
 * m_au = 1.889726125 converts Å → Bohr for vdW distances.
 */

#include "ff_workspace.h"
#include "forcefieldfunctions.h"
#include "uff_par.h"
#include "src/core/units.h"
#include "src/core/curcuma_logger.h"

#include <fmt/core.h>
#include <fmt/format.h>

#include <cmath>

// ============================================================================
// UFF execution entry point
// Calls: bonds, angles, dihedrals, inversions, vdW, dispersion (if uff-d3)
// ============================================================================

void FFWorkspace::executeUFF(int p)
{
    calcUFFBonds(p);
    calcUFFAngles(p);
    calcUFFDihedrals(p);
    calcUFFInversions(p);
    calcUFFvdW(p);

    // D3/D4 dispersion (for uff-d3: dispersions vector is populated)
    if (m_dispersion_enabled) {
        if (!m_dispersions.empty())
            calcDispersion(p);
        if (!m_d4_dispersions.empty())
            calcD4Dispersion(p);
    }
}

// ============================================================================
// QMDFF execution entry point
// Calls: QMDFF bonds+angles, then UFF dihedrals/inversions/vdW (same formulas)
// ============================================================================

void FFWorkspace::executeQMDFF(int p)
{
    calcQMDFFBonds(p);
    calcQMDFFAngles(p);
    calcUFFDihedrals(p);   // QMDFF reuses UFF torsion formula
    calcUFFInversions(p);  // QMDFF reuses UFF inversion formula
    calcUFFvdW(p);         // QMDFF reuses UFF LJ formula

    if (m_dispersion_enabled) {
        if (!m_dispersions.empty())
            calcDispersion(p);
        if (!m_d4_dispersions.empty())
            calcD4Dispersion(p);
    }
}

// ============================================================================
// UFF Bond Stretching  — E = 0.5 * fc * (r - r0)²
// Reference: ForceFieldThread::CalculateUFFBondContribution()
// ============================================================================

void FFWorkspace::calcUFFBonds(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].bonds;

    for (int j = beg; j < end; ++j) {
        const auto& bond = m_bonds[j];
        Matrix derivate;
        double rij = UFF::BondStretching(m_geometry.row(bond.i),
                                          m_geometry.row(bond.j),
                                          derivate, m_do_gradient);

        acc.energy.bond += 0.5 * bond.fc * (rij - bond.r0_ij) * (rij - bond.r0_ij);

        if (m_do_gradient) {
            double diff = bond.fc * (rij - bond.r0_ij);
            acc.gradient.row(bond.i) += diff * derivate.row(0);
            acc.gradient.row(bond.j) += diff * derivate.row(1);
        }
    }
}

// ============================================================================
// UFF Angle Bending  — E = fc * (C0 + C1*cos(θ) + C2*cos(2θ))
// Reference: ForceFieldThread::CalculateUFFAngleContribution()
// ============================================================================

void FFWorkspace::calcUFFAngles(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].angles;

    for (int j = beg; j < end; ++j) {
        const auto& angle = m_angles[j];
        Matrix derivate;
        double costheta = UFF::AngleBending(m_geometry.row(angle.i),
                                             m_geometry.row(angle.j),
                                             m_geometry.row(angle.k),
                                             derivate, m_do_gradient);

        double cos2theta = 2.0 * costheta * costheta - 1.0;
        acc.energy.angle += angle.fc * (angle.C0 + angle.C1 * costheta + angle.C2 * cos2theta);

        if (m_do_gradient) {
            // Claude Generated (Nov 2026, FD gate): derivate holds dtheta/dx (UFF::AngleBending), so the
            // factor is dE/dtheta = dE/dcos * dcos/dtheta = fc (C1 + 4 C2 cos) * (-sin theta).
            // Before, the -sin(theta) factor was missing (wrong sign and size; FD water 4.7e-2 Eh/A).
            const double sintheta = std::sqrt(std::max(0.0, 1.0 - costheta * costheta));
            double diff = -sintheta * angle.fc * (angle.C1 + 4.0 * angle.C2 * costheta);
            acc.gradient.row(angle.i) += diff * derivate.row(0);
            acc.gradient.row(angle.j) += diff * derivate.row(1);
            acc.gradient.row(angle.k) += diff * derivate.row(2);
        }
    }
}

// ============================================================================
// UFF Dihedral Torsion — E = 0.5*V*(1 - cos(n*phi0)*cos(n*phi))
// Reference: ForceFieldThread::CalculateUFFDihedralContribution()
// ============================================================================

void FFWorkspace::calcUFFDihedrals(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].dihedrals;

    for (int j = beg; j < end; ++j) {
        const auto& dihedral = m_dihedrals[j];
        Eigen::Vector3d i = m_geometry.row(dihedral.i);
        Eigen::Vector3d jj = m_geometry.row(dihedral.j);
        Eigen::Vector3d k = m_geometry.row(dihedral.k);
        Eigen::Vector3d l = m_geometry.row(dihedral.l);

        Eigen::Vector3d nijk = UFF::NormalVector(i, jj, k);
        Eigen::Vector3d njkl = UFF::NormalVector(jj, k, l);
        double n_ijk = nijk.norm();
        double n_jkl = njkl.norm();
        double dotpr = nijk.dot(njkl);
        Eigen::Vector3d ji = jj - i;

        double sign = ((-ji).dot(njkl) < 0) ? -1.0 : 1.0;
        // Claude Generated (Nov 2026, FD gate): clamp the cosine before acos. Round-off pushed it past +-1 at
        // phi near 0 or 180 degrees (anti butane, staggered ethane); acos gave NaN and the isnan() guard below
        // dropped the whole term, an energy jump between neighbouring geometries. A NaN from a degenerate
        // (collinear) dihedral stays NaN and is skipped as before.
        double cosphi = dotpr / (n_ijk * n_jkl);
        if (cosphi > 1.0)
            cosphi = 1.0;
        else if (cosphi < -1.0)
            cosphi = -1.0;
        double phi = M_PI + sign * std::acos(cosphi);
        double tmp_energy = 0.5 * dihedral.V * (1.0 - std::cos(dihedral.n * dihedral.phi0) * std::cos(dihedral.n * phi));
        if (std::isnan(tmp_energy))
            continue;

        acc.energy.dihedral += tmp_energy;

        if (m_do_gradient) {
            double dEdphi = 0.5 * dihedral.V * dihedral.n
                            * std::cos(dihedral.n * dihedral.phi0)
                            * std::sin(dihedral.n * phi);
            if (std::isnan(dEdphi))
                continue;

            Eigen::Vector3d kj = k - jj;
            Eigen::Vector3d kl = k - l;

            Eigen::Vector3d dEdi = dEdphi * kj.norm() / (nijk.squaredNorm()) * nijk;
            Eigen::Vector3d dEdl = -dEdphi * kj.norm() / (njkl.squaredNorm()) * njkl;
            Eigen::Vector3d dEdj = -dEdi + ((-ji).dot(kj) / kj.squaredNorm() * dEdi)
                                          - (kl.dot(kj)  / kj.squaredNorm() * dEdl);
            Eigen::Vector3d dEdk = -(dEdi + dEdj + dEdl);

            if (std::isnan(dEdi.sum()) || std::isnan(dEdj.sum()) ||
                std::isnan(dEdk.sum()) || std::isnan(dEdl.sum()))
                continue;

            acc.gradient.row(dihedral.i) += dEdi.transpose();
            acc.gradient.row(dihedral.j) += dEdj.transpose();
            acc.gradient.row(dihedral.k) += dEdk.transpose();
            acc.gradient.row(dihedral.l) += dEdl.transpose();
        }
    }
}

// ============================================================================
// UFF Out-of-Plane Inversion — E = fc * (C0 + C1*sinY + C2*cos2Y)
// Reference: ForceFieldThread::CalculateUFFInversionContribution()
// ============================================================================

void FFWorkspace::calcUFFInversions(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].inversions;

    for (int j = beg; j < end; ++j) {
        const auto& inv = m_inversions[j];
        Eigen::Vector3d i = m_geometry.row(inv.i);
        Eigen::Vector3d jj = m_geometry.row(inv.j);
        Eigen::Vector3d k = m_geometry.row(inv.k);
        Eigen::Vector3d l = m_geometry.row(inv.l);

        Eigen::Vector3d ail = SubVector(i, l);
        Eigen::Vector3d nijk = UFF::NormalVector(i, jj, k);

        double cosY = nijk.dot(ail) / (nijk.norm() * ail.norm());
        double sinYSq = 1.0 - cosY * cosY;
        double sinY = (sinYSq > 0.0) ? std::sqrt(sinYSq) : 0.0;
        double cos2Y = sinY * sinY - 1.0;

        double tmp_energy = inv.fc * (inv.C0 + inv.C1 * sinY + inv.C2 * cos2Y);
        if (std::isnan(tmp_energy))
            continue;
        acc.energy.inversion += tmp_energy;

        if (m_do_gradient) {
            // Claude Generated (Nov 2026, FD gate): analytic derivative of exactly the energy above.
            // c = cosY = n.a / (|n| |a|), n = (j - i) x (j - k), a = i - l; s = sinY = sqrt(1 - c^2);
            // E = fc (C0 + C1 s + C2 (s^2 - 1))  ->  dE/dc = fc (C1 + 2 C2 s) * (-c / s).
            // The former gradient (a different angle convention, atoms permuted) failed the FD check
            // (ammonia 9.5e-3 Eh/A, n = 1). At s = 0 (i-l along the plane normal) E has a kink: no gradient.
            const double nn = nijk.norm();
            const double na = ail.norm();
            if (nn < 1e-12 || na < 1e-12 || sinY < 1e-12)
                continue;
            const double dEdc = inv.fc * (inv.C1 + 2.0 * inv.C2 * sinY) * (-cosY / sinY);
            const Eigen::Vector3d g_n = ail / (nn * na) - cosY * nijk / (nn * nn); // dc/dn
            const Eigen::Vector3d g_a = nijk / (nn * na) - cosY * ail / (na * na); // dc/da
            const Eigen::Vector3d u = jj - i;   // n = u x v
            const Eigen::Vector3d v = jj - k;
            const Eigen::Vector3d dc_du = v.cross(g_n);
            const Eigen::Vector3d dc_dv = g_n.cross(u);

            acc.gradient.row(inv.i) += (dEdc * (g_a - dc_du)).transpose();
            acc.gradient.row(inv.j) += (dEdc * (dc_du + dc_dv)).transpose();
            acc.gradient.row(inv.k) += (dEdc * (-dc_dv)).transpose();
            acc.gradient.row(inv.l) += (dEdc * (-g_a)).transpose();
        }
    }
}

// ============================================================================
// UFF/QMDFF van der Waals (12-6 LJ) — E = C_ij * [-(r0/r)^6 + (r0/r)^12]/100
// Reference: ForceFieldThread::CalculateUFFvdWContribution()
// m_au converts Angström geometry → Bohr for LJ distance
// ============================================================================

void FFWorkspace::calcUFFvdW(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].vdws;

    for (int j = beg; j < end; ++j) {
        const auto& vdw = m_vdws[j];
        double ij = (m_geometry.row(vdw.i) - m_geometry.row(vdw.j)).norm() * m_au;
        double pow6 = std::pow(vdw.r0_ij / ij, 6);

        acc.energy.vdw += vdw.C_ij * (-2.0 * pow6) / 100.0;
        acc.energy.rep += vdw.C_ij * (pow6 * pow6)  / 100.0;

        if (m_do_gradient) {
            // ij = m_au * |r_i - r_j| (Bohr). dE/d(ij) = 12 C_ij (pow6 - pow6^2) / ij / 100 and
            // dE/dx_i = dE/d(ij) * m_au * (x_i - x_j) / |r_i - r_j| = dE/d(ij) * m_au^2 / ij * dr.
            // Claude Generated (Nov 2026, FD gate): one factor m_au was missing (gradient 1/1.89 too small).
            double diff = 12.0 * vdw.C_ij * (pow6 - pow6 * pow6) / (ij * ij) / 100.0 * m_au * m_au;
            Eigen::Vector3d dr = (m_geometry.row(vdw.i) - m_geometry.row(vdw.j)).transpose();
            acc.gradient.row(vdw.i) += (diff * dr).transpose();
            acc.gradient.row(vdw.j) -= (diff * dr).transpose();
        }
    }
}

// ============================================================================
// QMDFF Bond Stretching — E = fc * (1 + (r0/r)^n - 2*(r0/r)^(0.75n))
// Reference: ForceFieldThread::CalculateQMDFFBondContribution()
// ============================================================================

void FFWorkspace::calcQMDFFBonds(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].bonds;

    for (int j = beg; j < end; ++j) {
        const auto& bond = m_bonds[j];
        Eigen::Vector3d vi = m_geometry.row(bond.i);
        Eigen::Vector3d vj = m_geometry.row(bond.j);
        Eigen::Vector3d ij = vi - vj;
        double distance = ij.norm();
        double fc = bond.fc;              // Force constant from fc field (Bond struct)
        double ratio = bond.r0_ij / distance;  // Equilibrium distance from r0_ij

        acc.energy.bond += fc * (1.0 + std::pow(ratio, bond.exponent)
                                     - 2.0 * std::pow(ratio, bond.exponent * 0.75));

        if (m_do_gradient) {
            // diff = -dE/dx with x = r0/r; dE/dr = -dE/dx * r0/r^2 = diff * ratio / distance.
            // Claude Generated (Nov 2026, FD gate): the factor dx/dr = -r0/r^2 was missing before.
            double diff = fc * (-bond.exponent * std::pow(ratio, bond.exponent - 1.0)
                                + 2.0 * bond.exponent * 0.75 * std::pow(ratio, bond.exponent * 0.75 - 1.0));
            diff *= ratio / distance;
            acc.gradient.row(bond.i) += (diff * ij / distance).transpose();
            acc.gradient.row(bond.j) -= (diff * ij / distance).transpose();
        }
    }
}

// ============================================================================
// QMDFF Angle Bending — E = fc * (cos(θ) - cos(θ0))²
// Reference: ForceFieldThread::CalculateQMDFFAngleContribution()
// ============================================================================

void FFWorkspace::calcQMDFFAngles(int p)
{
    auto& acc = m_accumulators[p];
    const auto [beg, end] = m_partitions[p].angles;

    for (int j = beg; j < end; ++j) {
        const auto& angle = m_angles[j];
        Matrix derivate;
        double costheta0 = std::cos(angle.theta0_ijk * M_PI / 180.0);
        double costheta = UFF::AngleBending(m_geometry.row(angle.i),
                                             m_geometry.row(angle.j),
                                             m_geometry.row(angle.k),
                                             derivate, true);

        double dcos = costheta - costheta0;
        acc.energy.angle += angle.fc * dcos * dcos;

        if (m_do_gradient) {
            // Claude Generated (Nov 2026, FD gate): dE/dtheta = 2 fc (cos - cos0) * (-sin theta); derivate is
            // dtheta/dx. Before, the sin(theta) factor was missing (sign was right).
            const double sintheta = std::sqrt(std::max(0.0, 1.0 - costheta * costheta));
            double dEdTheta = 2.0 * angle.fc * dcos * sintheta;
            acc.gradient.row(angle.i) -= (dEdTheta * derivate.row(0)).transpose();
            acc.gradient.row(angle.j) -= (dEdTheta * derivate.row(1)).transpose();
            acc.gradient.row(angle.k) -= (dEdTheta * derivate.row(2)).transpose();
        }
    }
}
