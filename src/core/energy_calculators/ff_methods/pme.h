/*
 * < Smooth particle-mesh Ewald for the periodic GFN-FF Coulomb term and EEQ operator >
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
 * Claude Generated (Dec 2026, lgfnff). AI-generated, experimental, off by default (-gfnff.pme true);
 * no human testing.
 */

#pragma once

#include "ewald.h"

#include <chrono>

namespace curcuma {
namespace ewald {

/*! \brief CPU back end of EwaldDeviceOps that evaluates the reciprocal sum on a mesh - Claude Generated (Dec 2026)
 *
 * EwaldSum::reciprocalRange() sums over all k vectors for all atoms, O(N N_k). Here the k != 0 part is the smooth
 * particle-mesh Ewald sum (Essmann, Perera, Berkowitz, Darden, Lee, Pedersen, J. Chem. Phys. 103, 8577 (1995),
 * doi:10.1063/1.470117; reference not yet checked against the DOI), O(N p^3 + M log M) for M grid points:
 *   1. spread  Q(m)   = sum_i q_i M_p(u_ix - m_x) M_p(u_iy - m_y) M_p(u_iz - m_z),  u_ia = x_ia K_a / L_a
 *   2. solve   P      = IFFT[ G(k) FFT[Q] ],  G = (4 pi/V) exp(-k^2/(4a^2)) / k^2 / |b_x b_y b_z|^2
 *   3. gather  phi_i  = sum_m W_i(m) P(m)   (the transpose of 1, so the operator is symmetric)
 * M_p is the cardinal B-spline of order p, b_a its Euler factor. Gradient: q_i sum_m dW_i(m)/dx P(m), the exact
 * derivative of the discretised energy. The real-space part is EwaldSum's own pair code, threaded.
 *
 * alpha, r_cut and the cell come from the EwaldSum handed to prepare(). A mesh only pays off with a small real-space
 * radius (18 Bohr unless -gfnff.ewald_r_cut is given). Switched on by -gfnff.pme true; -gfnff.pme_spacing and
 * -gfnff.pme_order set the mesh.
 */
class PmeHostOps : public EwaldDeviceOps {
public:
    bool prepare(const EwaldSum& ew, const Eigen::MatrixXd& positions, const Eigen::VectorXd& alp) override;
    bool potentials(const Eigen::VectorXd& x, Eigen::VectorXd& y) override;
    bool evaluate(const Eigen::VectorXd& q, EwaldEnergyTerms& terms, Eigen::MatrixXd* grad, Eigen::Matrix3d* virial) override;
    std::string lastError() const override { return m_error; }
    double lastPrepareMs() const override { return m_prepare_ms; }

    /// One object per GFNFF instance (Dec 19, 2026; it was a process-wide singleton, so two calculators with different
    /// `pme` settings overwrote each other): mesh settings from the PARAMs pme_spacing and pme_order. The EEQ solver and
    /// the workspace of that instance share it; it holds the mesh data of the current geometry, so it is not thread safe
    /// across calculators, which is why every calculator owns its own.
    PmeHostOps(double spacing, int order);
    /// Threads of the next prepare/convolve (the caller's partition count).
    void setThreads(int threads) { m_threads = threads < 1 ? 1 : threads; }

private:
    /// FFT[Q] -> (optionally virial) -> G -> IFFT, result in m_grid (real part = P).
    void convolve(const Eigen::VectorXd& q, Eigen::Matrix3d* virial);
    /// Dec 2026 (triclinic stage 3): mesh, influence function and spline weights of a skewed cell (rest of prepare()).
    bool prepareSkewed(const EwaldSum& ew, const Eigen::MatrixXd& positions, std::chrono::steady_clock::time_point t0);
    void skewedK(int x, int y, int z, double* k) const;     ///< Cartesian k of a mesh index, skewed cell
    void skewedVirial(Eigen::Matrix3d& virial) const;       ///< reciprocal virial from the transformed mesh, skewed cell

    const EwaldSum* m_ew = nullptr;
    EwaldGeometryCache m_cache;
    int m_threads = 1;
    int m_order = 6;
    double m_spacing = 1.0;
    int m_K[3] = { 0, 0, 0 };
    double m_L[3] = { 0, 0, 0 };
    double m_alpha = 0.0;
    // Dec 2026 (triclinic stage 3): skewed cell. Mesh axis a runs along the reduced lattice vector a_a with
    // K_a >= |a_a| / spacing points, u_ia = K_a s_ia with s = Ainv r, k = 2 pi Ainv^T m (Cartesian, non-separable k^2),
    // dE/dr_i = sum_a dE/du_ia K_a Ainv(a, :). The orthorhombic statements are kept in separate branches.
    bool m_skew = false;
    double m_Ainv[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };  ///< key and fractional map of the skewed mesh (column-major)
    std::vector<double> m_G;                    ///< influence function on the K_x K_y K_z mesh
    std::vector<std::complex<double>> m_grid;   ///< charge mesh / potential mesh
    std::vector<double> m_w, m_dw;              ///< [atom][axis][order] spline weights and derivatives
    std::vector<int> m_idx;                     ///< [atom][axis][order] mesh indices
    std::string m_error;
    double m_prepare_ms = 0.0;
};

} // namespace ewald
} // namespace curcuma
