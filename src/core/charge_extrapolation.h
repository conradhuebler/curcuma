/*
 * <Multi-step charge/density extrapolation weights — shared ASPC / least-squares>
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
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#pragma once

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <string>
#include <unordered_map>
#include <vector>

// Multi-step extrapolation weights w_j for predicting the next value of a slowly
// varying vector from its history: x_pred = Σ_j w_j * x_hist[j], with x_hist[0] the
// most recent. The weights are charge/trace-conserving (Σ w_j = 1): if every history
// entry shares the same sum (e.g. total charge), so does the prediction. Shared by the
// native GFN SCF (SCC vector) and the GFN-FF EEQ PCG warm-start (z1/Z2 solution).
// Claude Generated.
//
//  mode = "aspc"  : Always Stable Predictor-Corrector (Kolafa, J. Comput. Chem. 25,
//                   335 (2004)). m = min(order+2, n_hist) points, fixed binomial
//                   coefficients w_j = (-1)^j C(m, j+1). Time-reversible for a fixed
//                   step (MD); order 0 -> the 2-point linear predictor [2, -1].
//  mode = "gauss" : least-squares polynomial of degree d = min(order, m-1) fit to the
//                   history at abscissae x_j = -(j+1) and extrapolated to x = 0
//                   (w = V·a with (VᵀV)a = e_0). Robust for the irregular steps of a
//                   geometry optimisation.
//
// Returns an empty vector when there is too little history (caller keeps its 1-step
// warm-start) or on a numerical failure.
namespace curcuma::extrapolation {

inline Eigen::VectorXd weights(const std::string& mode, int order, int n_hist)
{
    if (n_hist < 2)
        return {};

    if (mode == "aspc") {
        const int m = std::min(order + 2, n_hist);
        if (m < 2) return {};
        // Binomial C(m, i) via the multiplicative recurrence (exact for small m).
        Eigen::VectorXd w(m);
        long long c = 1; // C(m,0)
        for (int j = 0; j < m; ++j) {
            c = c * (m - j) / (j + 1); // advance C(m,j) -> C(m,j+1)
            w(j) = (j % 2 == 0 ? 1.0 : -1.0) * static_cast<double>(c);
        }
        return w;
    }

    if (mode == "gauss") {
        const int m = n_hist;
        const int d = std::min(order, m - 1); // polynomial degree actually fit
        if (d < 1) return {};
        Eigen::MatrixXd V(m, d + 1);
        for (int j = 0; j < m; ++j) {
            const double x = -static_cast<double>(j + 1);
            double xp = 1.0;
            for (int p = 0; p <= d; ++p) { V(j, p) = xp; xp *= x; }
        }
        Eigen::VectorXd e0 = Eigen::VectorXd::Zero(d + 1);
        e0(0) = 1.0;
        Eigen::MatrixXd VtV = V.transpose() * V;
        Eigen::VectorXd a = VtV.ldlt().solve(e0);
        Eigen::VectorXd w = V * a;
        if (!w.allFinite())
            return {};
        return w;
    }

    return {}; // unknown mode -> caller falls back
}

/**
 * Weights from the surroundings of each atom, mode "local" (Claude Generated, Dec 2026; docs/SQM_SCF_EXTRAPOLATION.md).
 *
 * The new geometry is known before the SCF. For atom i the surroundings d_i(R) = { f(r_ij), x_ij/r_ij f(r_ij) }, f = exp(-r/1 Angstrom),
 * over the neighbours within 4 Angstrom are written as a combination of the last m = 8 geometries,
 *     min_w | d_i(R_new) - sum_j w_j d_i(R_j) |^2,   sum_j w_j = 1,
 * and the same weights are applied to the charges (and multipoles) of atom i. Start value of the weights is the ASPC
 * predictor or the last step, whichever describes d_i(R_new) better; deviations from it are damped (ridge, 1e-7 of the mean diagonal).
 * Related: density matrices extrapolated with a fit of the geometry (Polack et al., J. Chem. Theory Comput. 2021), here per atom; the
 * reference was not compared in detail. Not time-reversible: the drift depends on the SCF threshold.
 *
 * geometry, state: history, newest first; x: new geometry (Angstrom, N x 3); owner: atom of each entry of the state.
 * The sum over the first n_charge entries (shell charges) is set to that of the newest state. Empty vector: not possible.
 */
inline Eigen::VectorXd predictLocal(const std::deque<Eigen::MatrixXd>& geometry, const std::deque<Eigen::VectorXd>& state,
                                    const Eigen::MatrixXd& x, const std::vector<int>& owner, int n_charge, int order)
{
    constexpr double cut = 4.0, damping = 1.0e-7;
    constexpr int max_history = 8;
    const int nat = static_cast<int>(x.rows());
    const int m = static_cast<int>(std::min<std::size_t>({ geometry.size(), state.size(), static_cast<std::size_t>(max_history) }));
    if (m < 2 || !x.allFinite()) return {};
    const int len = static_cast<int>(owner.size());
    for (int j = 0; j < m; ++j)
        if (geometry[j].rows() != nat || geometry[j].cols() != 3 || state[j].size() != len) return {};

    // cells of edge `cut`
    const auto key = [](int a, int b, int c) {
        return (static_cast<std::int64_t>(a) << 42) ^ (static_cast<std::int64_t>(b & 0x1fffff) << 21) ^ static_cast<std::int64_t>(c & 0x1fffff);
    };
    std::vector<Eigen::Vector3i> cell(nat);
    std::unordered_map<std::int64_t, std::vector<int>> cells;
    for (int i = 0; i < nat; ++i) {
        for (int k = 0; k < 3; ++k) cell[i](k) = static_cast<int>(std::floor(x(i, k) / cut));
        cells[key(cell[i](0), cell[i](1), cell[i](2))].push_back(i);
    }

    Eigen::VectorXd base_aspc = Eigen::VectorXd::Zero(m), base_last = Eigen::VectorXd::Zero(m);
    base_last(0) = 1.0;
    const Eigen::VectorXd poly = weights("aspc", order, m);
    base_aspc.head(poly.size()) = poly;

    Eigen::MatrixXd W(m, nat);
    std::vector<int> nb;
    for (int i = 0; i < nat; ++i) {
        nb.clear();
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int c = -1; c <= 1; ++c) {
                    const auto it = cells.find(key(cell[i](0) + a, cell[i](1) + b, cell[i](2) + c));
                    if (it == cells.end()) continue;
                    for (int j : it->second)
                        if (j != i && (x.row(j) - x.row(i)).squaredNorm() < cut * cut) nb.push_back(j);
                }
        const int dim = 4 * static_cast<int>(nb.size());
        W.col(i) = base_aspc;
        if (dim < m) continue;   // hardly any neighbours: polynomial
        const auto describe = [&](const Eigen::MatrixXd& g, Eigen::Ref<Eigen::VectorXd> d) {
            for (std::size_t t = 0; t < nb.size(); ++t) {
                const Eigen::Vector3d v = (g.row(nb[t]) - g.row(i)).transpose();
                const double dist = std::max(v.norm(), 1.0e-6), fr = std::exp(-dist);
                d(4 * t) = fr;
                d.segment<3>(4 * t + 1) = v * (fr / dist);
            }
        };
        Eigen::MatrixXd D(dim, m);
        Eigen::VectorXd target(dim);
        for (int j = 0; j < m; ++j) describe(geometry[j], D.col(j));
        describe(x, target);
        const Eigen::VectorXd r_aspc = target - D * base_aspc, r_last = target - D * base_last;
        const bool use_aspc = r_aspc.squaredNorm() <= r_last.squaredNorm();
        const Eigen::VectorXd& w0 = use_aspc ? base_aspc : base_last;
        // w = w0 + (-sum c, c_1 .. c_{m-1}): the sum stays 1
        const Eigen::MatrixXd A = D.rightCols(m - 1).colwise() - D.col(0);
        Eigen::MatrixXd G = A.transpose() * A;
        const double mean = G.trace() / (m - 1);
        W.col(i) = w0;
        if (!(mean > 0.0)) continue;   // nothing moved
        G.diagonal().array() += damping * mean;
        const Eigen::VectorXd c = G.ldlt().solve(A.transpose() * (use_aspc ? r_aspc : r_last));
        if (!c.allFinite()) continue;
        W.col(i).tail(m - 1) += c;
        W(0, i) -= c.sum();
    }

    Eigen::VectorXd out = Eigen::VectorXd::Zero(len);
    for (int k = 0; k < len; ++k)
        for (int j = 0; j < m; ++j) out(k) += W(j, owner[k]) * state[j](k);
    out.head(n_charge).array() += (state[0].head(n_charge).sum() - out.head(n_charge).sum()) / n_charge;
    return out.allFinite() ? out : Eigen::VectorXd();
}

} // namespace curcuma::extrapolation
