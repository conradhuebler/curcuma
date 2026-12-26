/*
 * <xTB isotropic Coulomb kernel — gamma matrix wrappers>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Thin member-function wrappers around the header-only xtb_coulomb.hpp.
 *
 * Claude Generated. GPL-3.0.
 */

#include "xtb_gradient_shellpair.h"
#include "xtb_native.h"
#include "xtb_coulomb.hpp"

#include "parameters/xtb_params_extra.hpp"

namespace curcuma::xtb {

/* ------------------------------------------------------------------ *
 *  Build the shell-resolved gamma matrix from current geometry.      *
 *  Called once per SCF cycle (or once per fixed geometry).           *
 * ------------------------------------------------------------------ */
void XTB::buildGammaMatrix()
{
    if (m_pbc) { buildGammaMatrixPeriodic(); return; }   // WP-PERIODIC-XTB P2a (xtb_periodic.cpp)
    const double aa = AA_TO_AU;
    const int nat = m_atomcount;
    std::vector<double> xyz_bohr(3 * nat);
    for (int i = 0; i < nat; ++i) {
        xyz_bohr[3 * i + 0] = m_geometry(i, 0) * aa;
        xyz_bohr[3 * i + 1] = m_geometry(i, 1) * aa;
        xyz_bohr[3 * i + 2] = m_geometry(i, 2) * aa;
    }

    std::vector<int> z_atoms(m_atoms.begin(), m_atoms.end());

    const auto meth = (m_method == MethodType::GFN1)
        ? coulomb::Method::GFN1 : coulomb::Method::GFN2;

    // Nov 26, 2026: rows on the intra pool (bit-identical; 1410 atoms: 107 ms serial)
    const int nthr = effectiveIntraThreads(m_basis.nsh);
    m_gamma = coulomb::build_gamma_matrix(
        meth, z_atoms, xyz_bohr,
        m_basis.sh2at, m_basis.ang_sh,
        [&](const std::function<void(int, int)>& f) { parallelStripes(nthr, f); });
}

/* ------------------------------------------------------------------ *
 *  Add isotropic Coulomb potential to v_sh: v_sh += γ * q_sh         *
 *  Parametrized overload: takes q_sh explicitly (CPSCF kernel base). *
 * ------------------------------------------------------------------ */
/// gamma q from the upper triangle of gamma, half of the memory traffic of the full product (its limit). Claude Generated (Dec 2026).
Vector XTB::gammaTimes(const Vector& q) const
{
    const int n = static_cast<int>(m_gamma.rows()), threads = effectiveIntraThreads(n);
    if (n != q.size() || m_gamma.cols() != n) return coulomb::potential_shell(m_gamma, q);
    std::vector<Eigen::VectorXd> part(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        Eigen::VectorXd& y = part[tid];
        y = Eigen::VectorXd::Zero(n);
        const int nb = 16;
        for (int first = tid * nb; first < n; first += nth * nb)
            for (int j = first; j < std::min(n, first + nb); ++j) {
                double dot = m_gamma(j, j) * q(j);
                shellpair::symmetricColumn(j, &m_gamma(0, j), q(j), q.data(), y.data(), dot);
                y(j) += dot;
            }
    });
    for (int t = 1; t < threads; ++t) part[0] += part[t];
    return part[0];
}

void XTB::addCoulombShellPotential(Potential& pot, const Vector& q_sh) const
{
    ensureHostGamma(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy (G1b: gamma only)
    pot.v_sh += gammaTimes(q_sh);
}

void XTB::addCoulombShellPotential(Potential& pot) const
{
    ensureHostGamma(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy (G1b: gamma only)
    addCoulombShellPotential(pot, m_wfn.q_sh);
}

/* ------------------------------------------------------------------ *
 *  Isotropic second-order Coulomb energy: E_iso = 0.5 * q_sh^T · γ · q_sh
 * ------------------------------------------------------------------ */
double XTB::energyCoulombShell() const
{
    ensureHostGamma(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy (G1b: gamma only)
    return 0.5 * m_wfn.q_sh.dot(gammaTimes(m_wfn.q_sh));
}

} // namespace curcuma::xtb
