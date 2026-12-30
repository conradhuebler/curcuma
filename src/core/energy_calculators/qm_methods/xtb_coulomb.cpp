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
    const auto run = [&](const std::function<void(int, int)>& f) { parallelStripes(nthr, f); };
    m_gamma_upper.clear();
    if (m_local_wanted > 0.0 && !m_gpu_scf) {   // large molecules: gammaTimes() reads the upper triangle only
        m_gamma.resize(0, 0);
        const std::size_t n = m_basis.nsh;
        m_gamma_upper.resize(n * (n + 1) / 2);
        coulomb::fill_gamma_columns(meth, z_atoms, xyz_bohr, m_basis.sh2at, m_basis.ang_sh,
            [&](int s) { return m_gamma_upper.data() + static_cast<std::size_t>(s) * (s + 1) / 2; }, true, run);
        return;
    }
    m_gamma = coulomb::build_gamma_matrix(meth, z_atoms, xyz_bohr, m_basis.sh2at, m_basis.ang_sh, run);
}

/* ------------------------------------------------------------------ *
 *  Add isotropic Coulomb potential to v_sh: v_sh += γ * q_sh         *
 *  Parametrized overload: takes q_sh explicitly (CPSCF kernel base). *
 * ------------------------------------------------------------------ */
/// gamma q from the upper triangle of gamma, half of the memory traffic of the full product (its limit). Claude Generated (Dec 2026).
Vector XTB::gammaTimes(const Vector& q) const
{
    const bool packed = !m_gamma_upper.empty();
    const int n = packed ? m_basis.nsh : static_cast<int>(m_gamma.rows()), threads = effectiveIntraThreads(n);
    if (!packed && (n != q.size() || m_gamma.cols() != n)) return coulomb::potential_shell(m_gamma, q);
    std::vector<Eigen::VectorXd> part(threads);
    parallelStripes(threads, [&](int tid, int nth) {
        Eigen::VectorXd& y = part[tid];
        y = Eigen::VectorXd::Zero(n);
        const int nb = 16;
        for (int first = tid * nb; first < n; first += nth * nb)
            for (int j = first; j < std::min(n, first + nb); ++j) {
                const double* column = packed ? m_gamma_upper.data() + static_cast<std::size_t>(j) * (j + 1) / 2 : &m_gamma(0, j);
                double dot = column[j] * q(j);
                shellpair::symmetricColumn(j, column, q(j), q.data(), y.data(), dot);
                y(j) += dot;
            }
    });
    for (int t = 1; t < threads; ++t) part[0] += part[t];
    return part[0];
}

/// The full matrix from its upper triangle, for everybody but gammaTimes().
void XTB::completeGamma()
{
    if (m_gamma_upper.empty()) return;
    const int n = m_basis.nsh;
    m_gamma.resize(n, n);
    for (int s = 0; s < n; ++s)
        for (int r = 0; r <= s; ++r) m_gamma(r, s) = m_gamma(s, r) = m_gamma_upper[static_cast<std::size_t>(s) * (s + 1) / 2 + r];
    std::vector<double>().swap(m_gamma_upper);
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
