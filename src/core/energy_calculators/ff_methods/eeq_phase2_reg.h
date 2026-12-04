/*
 * <Phase-2 EEQ short-contact regularisation (rev-gfnff, opt-in).>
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
 * Claude Generated (Dec 4, 2026) - AI-generated, machine-tested only; human production testing pending.
 * docs/REV_GFNFF_EEQ_PHASE2_REG.md
 */

#pragma once

#include <cmath>

/**
 * @brief Smooth floor on the pair curvature of the Phase-2 EEQ matrix (rev-gfnff, `eeq_phase2_reg`).
 *
 * The EEQ functional E(q) = -chi.q + 1/2 q.A.q with A_ii = gam_i + sqrt(2/pi)/sqrt(alp_i) and
 * A_ij = erf(r/sqrt(alp_i + alp_j))/r has, for a charge transfer q_i = +d, q_j = -d between two atoms,
 * the curvature c_ij(r) = A_ii + A_jj - 2 A_ij(r). For r -> 0, A_ij -> 2/sqrt(pi)/sqrt(alp_i + alp_j), so
 * c_ij(0) < 0 for H-H (2 gam_H, gam_H = -0.448), O-H, F-H, ...: on the way the constrained matrix becomes
 * singular and the charges diverge (H...H about 0.556 A in the water dimer, docs/REV_GFNFF_H3O_COLLAPSE_2026-12-01.md).
 *
 * The regularisation adds the pair term
 *     E_reg = 1/2 lambda_ij(r) (q_i - q_j)^2 ,   lambda_ij = g(u)/4 ,   u = c_on - c_ij(r) ,
 *     g(u) = u^3/(u^2 + w^2) for u > 0, 0 otherwise                    (C2 at u = 0)
 * to the functional, i.e. +lambda on A_ii and A_jj and -lambda on A_ij. The pair curvature becomes
 * c_ij + 4 lambda = c_on - u w^2/(u^2 + w^2) >= c_on - w/2. A pair of equal charges is not affected
 * (H2: no energy change), pairs with c_ij >= c_on are not touched at all: those paths stay bit-identical
 * (measured exceptions at normal geometry: compressed H-F bonds, ClF+; docs/REV_GFNFF_EEQ_PHASE2_REG.md).
 *
 * The same lambda enters the EEQ matrix (EEQSolver) and the energy (FFWorkspace::postProcess), so the
 * charges minimise the evaluated functional and the gradient at fixed charges is complete (Hellmann-Feynman):
 *     dE_reg/dr = 1/2 (q_i - q_j)^2 dlambda/dr ,  dlambda/dr = g'(u)/4 * 2 dA_ij/dr .
 * Units: Bohr, Hartree, e. lambda depends only on r and per-atom constants (gam, alp), no CN.
 */
namespace EEQPhase2Reg {

/// Settings of the regularisation (`-gfnff.eeq_phase2_reg`, `_floor`, `_width`; defaults in gfnff.h).
struct Settings {
    bool enabled = false;
    double c_on = 0.30;   ///< onset of the floor on c_ij (Eh/e^2)
    double width = 0.10;  ///< w of g(u); the floor is c_on - w/2 at worst (Eh/e^2)
};

/// Diagonal element A_ii of the Phase-2 matrix (gam + sqrt(2/pi)/sqrt(alp), alp = squared alpha).
inline double diagonal(double gam, double alp)
{
    return gam + 0.797884560802865 / std::sqrt(alp);
}

/**
 * @brief lambda_ij and dlambda_ij/dr of one pair; returns false (lambda = 0) when the pair is outside the floor.
 * @param Aii,Ajj diagonal elements (diagonal())
 * @param alp_i,alp_j squared Gaussian widths of the pair
 * @param r distance (Bohr)
 */
inline bool pairLambda(const Settings& s, double Aii, double Ajj, double alp_i, double alp_j, double r,
                       double& lambda, double& dlambda_dr)
{
    lambda = 0.0;
    dlambda_dr = 0.0;
    if (!s.enabled || !(r > 0.0))
        return false;
    // Quick reject: A_ij <= 1/r, so c_ij >= Aii + Ajj - 2/r; c_ij < c_on needs r < 2/(Aii + Ajj - c_on).
    const double den = Aii + Ajj - s.c_on;
    if (den > 0.0 && r * den >= 2.0)
        return false;
    const double gamma = 1.0 / std::sqrt(alp_i + alp_j);
    const double erfv = std::erf(gamma * r);
    const double Aij = erfv / r;
    const double u = s.c_on - (Aii + Ajj - 2.0 * Aij);
    if (!(u > 0.0))
        return false;
    const double w2 = s.width * s.width;
    const double u2 = u * u;
    const double den2 = u2 + w2;
    const double g = u2 * u / den2;
    const double dg = (u2 * u2 + 3.0 * u2 * w2) / (den2 * den2);
    // dA_ij/dr = (2 gamma/sqrt(pi) exp(-gamma^2 r^2) r - erf(gamma r)) / r^2 ; du/dr = 2 dA_ij/dr
    const double dAij = (1.1283791670955126 * gamma * std::exp(-gamma * gamma * r * r) * r - erfv) / (r * r);
    lambda = 0.25 * g;
    dlambda_dr = 0.25 * dg * 2.0 * dAij;
    return true;
}

} // namespace EEQPhase2Reg
