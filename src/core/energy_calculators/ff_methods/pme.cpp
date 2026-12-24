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
 * Claude Generated (Dec 2026, lgfnff). See pme.h for the method and its reference.
 */

#include "pme.h"

#include <unsupported/Eigen/FFT>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <thread>

namespace curcuma {
namespace ewald {

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr int MAX_ORDER = 12;

template <class F>
void runThreads(int T, const F& f)
{
    std::vector<std::thread> workers;
    for (int t = 1; t < T; ++t)
        workers.emplace_back([&f, t]() { f(t); });
    f(0);
    for (auto& w : workers)
        w.join();
}

/// w[j] = M_p(f + j), j = 0..p-1, and d[j] = dM_p/du at the same points (recursion of the cardinal B-splines).
void bspline(double f, int p, double* w, double* d)
{
    double low[MAX_ORDER] = {}, old[MAX_ORDER];
    std::fill(w, w + p, 0.0);
    w[0] = f;
    w[1] = 1.0 - f;
    for (int m = 3; m <= p; ++m) {
        if (m == p)
            std::copy(w, w + p, low);
        std::copy(w, w + p, old);
        for (int j = 0; j < m; ++j) {
            const double y = f + j;
            w[j] = (y * old[j] + (m - y) * (j ? old[j - 1] : 0.0)) / (m - 1);
        }
    }
    d[0] = low[0];
    for (int j = 1; j < p; ++j)
        d[j] = low[j] - low[j - 1];
}

/// Smallest even size >= n with prime factors 2, 3, 5 only (fast radices of kissfft).
int fftSize(int n)
{
    for (int k = std::max(n, 16);; ++k) {
        int m = k;
        for (int f : { 2, 3, 5 })
            while (m % f == 0)
                m /= f;
        if (m == 1 && k % 2 == 0)
            return k;
    }
}

/// In-place unscaled 3-D FFT of a K0 x K1 x K2 array (last axis contiguous), 1-D transforms split over threads.
void fft3(std::vector<std::complex<double>>& a, const int K[3], bool inverse, int T)
{
    const size_t stride[3] = { static_cast<size_t>(K[1]) * K[2], static_cast<size_t>(K[2]), 1 };
    for (int axis = 2; axis >= 0; --axis) {
        const int n = K[axis], o1 = (axis + 1) % 3, o2 = (axis + 2) % 3;
        const int lines = K[o1] * K[o2];
        runThreads(T, [&](int t) {
            Eigen::FFT<double> fft;
            fft.SetFlag(Eigen::FFT<double>::Unscaled);
            std::vector<std::complex<double>> in(n), out(n);
            const int b = static_cast<int>(static_cast<long long>(lines) * t / T);
            const int e = static_cast<int>(static_cast<long long>(lines) * (t + 1) / T);
            for (int l = b; l < e; ++l) {
                std::complex<double>* base = a.data() + (l / K[o2]) * stride[o1] + (l % K[o2]) * stride[o2];
                for (int i = 0; i < n; ++i)
                    in[i] = base[i * stride[axis]];
                if (inverse)
                    fft.inv(out, in);
                else
                    fft.fwd(out, in);
                for (int i = 0; i < n; ++i)
                    base[i * stride[axis]] = out[i];
            }
        });
    }
}

} // namespace

PmeHostOps::PmeHostOps(double spacing, int order)
    : m_order(std::clamp(order, 4, MAX_ORDER))
    , m_spacing(spacing)
{
}

bool PmeHostOps::prepare(const EwaldSum& ew, const Eigen::MatrixXd& positions, const Eigen::VectorXd& alp)
{
    m_prepare_ms = 0.0;
    m_ew = &ew;
    if (ew.cacheValidFor(m_cache, positions, &alp))
        return true;
    const auto t0 = std::chrono::steady_clock::now();
    const int T = m_threads;
    ew.buildGeometryCache(positions, &alp, m_cache, size_t(16) << 30, T,
        [](int n, const std::function<void(int)>& f) { runThreads(n, f); });

    const auto& cell = ew.cell();
    const double alpha = ew.parameters().alpha;
    const int p = m_order;
    if (ew.isSkewed())
        return prepareSkewed(ew, positions, t0);
    if (alpha != m_alpha || cell.L[0] != m_L[0] || cell.L[1] != m_L[1] || cell.L[2] != m_L[2] || m_G.empty() || m_skew) {
        m_skew = false;
        m_alpha = alpha;
        std::vector<double> b2[3], k[3];
        double mp[MAX_ORDER], dummy[MAX_ORDER];
        bspline(0.0, p, mp, dummy);
        for (int a = 0; a < 3; ++a) {
            m_L[a] = cell.L[a];
            const int K = m_K[a] = fftSize(static_cast<int>(std::ceil(cell.L[a] / m_spacing)));
            b2[a].resize(K);
            k[a].resize(K);
            for (int m = 0; m < K; ++m) {
                std::complex<double> s(0.0, 0.0);
                for (int j = 0; j + 1 < p; ++j)
                    s += mp[j + 1] * std::polar(1.0, 2.0 * PI * m * j / K);
                b2[a][m] = std::norm(s);
                k[a][m] = 2.0 * PI / cell.L[a] * (m <= K / 2 ? m : m - K);
            }
        }
        m_G.assign(static_cast<size_t>(m_K[0]) * m_K[1] * m_K[2], 0.0);
        const double pref = 4.0 * PI / ew.volume();
        runThreads(T, [&](int t) {
            for (int x = t; x < m_K[0]; x += T)
                for (int y = 0; y < m_K[1]; ++y)
                    for (int z = 0; z < m_K[2]; ++z) {
                        if (x == 0 && y == 0 && z == 0)
                            continue;
                        const double k2 = k[0][x] * k[0][x] + k[1][y] * k[1][y] + k[2][z] * k[2][z];
                        m_G[(static_cast<size_t>(x) * m_K[1] + y) * m_K[2] + z] = pref * std::exp(-k2 / (4.0 * alpha * alpha)) / k2
                            / (b2[0][x] * b2[1][y] * b2[2][z]);
                    }
        });
        m_grid.resize(m_G.size());
    }

    const int N = static_cast<int>(positions.rows());
    m_w.resize(static_cast<size_t>(N) * 3 * p);
    m_dw.resize(m_w.size());
    m_idx.resize(m_w.size());
    runThreads(T, [&](int t) {
        for (int i = t; i < N; i += T)
            for (int a = 0; a < 3; ++a) {
                const double u = positions(i, a) / m_L[a] * m_K[a];
                const double fl = std::floor(u);
                const size_t o = (static_cast<size_t>(i) * 3 + a) * p;
                bspline(u - fl, p, m_w.data() + o, m_dw.data() + o);
                const int base = static_cast<int>(((static_cast<long long>(fl) % m_K[a]) + m_K[a]) % m_K[a]);
                for (int j = 0; j < p; ++j)
                    m_idx[o + j] = (base - j + m_K[a]) % m_K[a];
            }
    });
    m_prepare_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

void PmeHostOps::convolve(const Eigen::VectorXd& q, Eigen::Matrix3d* virial)
{
    const int N = static_cast<int>(q.size()), p = m_order, T = m_threads;
    const int K0 = m_K[0], K1 = m_K[1], K2 = m_K[2];
    // Spread: each thread owns a range of x planes and takes the contributions that fall into it, in atom order.
    // No atomics and no per-thread meshes; the sums are the same for every thread count.
    runThreads(T, [&](int t) {
        const int xb = K0 * t / T, xe = K0 * (t + 1) / T;
        std::fill(m_grid.begin() + static_cast<size_t>(xb) * K1 * K2, m_grid.begin() + static_cast<size_t>(xe) * K1 * K2,
            std::complex<double>(0.0, 0.0));
        for (int i = 0; i < N; ++i) {
            const size_t o = static_cast<size_t>(i) * 3 * p;
            for (int a = 0; a < p; ++a) {
                const int x = m_idx[o + a];
                if (x < xb || x >= xe)
                    continue;
                const double wx = q(i) * m_w[o + a];
                for (int b = 0; b < p; ++b) {
                    const double wxy = wx * m_w[o + p + b];
                    std::complex<double>* row = m_grid.data() + (static_cast<size_t>(x) * K1 + m_idx[o + p + b]) * K2;
                    for (int c = 0; c < p; ++c)
                        row[m_idx[o + 2 * p + c]] += wxy * m_w[o + 2 * p + c];
                }
            }
        }
    });
    fft3(m_grid, m_K, false, T);
    if (virial && m_skew) {
        skewedVirial(*virial);
    } else if (virial) {
        // Xi_ab = sum_k E_k [delta_ab - 2 k_a k_b (1/k^2 + 1/(4 a^2))], as EwaldSum::reciprocalVirialRange
        virial->setZero();
        const double inv_4a2 = 1.0 / (4.0 * m_alpha * m_alpha);
        for (int x = 0; x < K0; ++x)
            for (int y = 0; y < K1; ++y)
                for (int z = 0; z < K2; ++z) {
                    if (x == 0 && y == 0 && z == 0)
                        continue;
                    const size_t g = (static_cast<size_t>(x) * K1 + y) * K2 + z;
                    const double k[3] = { 2.0 * PI / m_L[0] * (x <= K0 / 2 ? x : x - K0),
                        2.0 * PI / m_L[1] * (y <= K1 / 2 ? y : y - K1), 2.0 * PI / m_L[2] * (z <= K2 / 2 ? z : z - K2) };
                    const double ek = 0.5 * m_G[g] * std::norm(m_grid[g]);
                    const double c = 2.0 * (1.0 / (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]) + inv_4a2);
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b)
                            (*virial)(a, b) += ek * ((a == b ? 1.0 : 0.0) - c * k[a] * k[b]);
                }
    }
    runThreads(T, [&](int t) {
        const size_t b = m_G.size() * t / T, e = m_G.size() * (t + 1) / T;
        for (size_t g = b; g < e; ++g)
            m_grid[g] *= m_G[g];
    });
    fft3(m_grid, m_K, true, T);
}

// Claude Generated (Dec 2026, triclinic stage 3): mesh, influence function and spline weights of a skewed cell.
// Smooth PME in a general cell (Essmann et al., J. Chem. Phys. 103, 8577 (1995), doi:10.1063/1.470117; that the paper
// treats triclinic cells is from memory, not checked against the text): scaled fractional coordinates u_ia = K_a s_ia, structure factor on the mesh, reciprocal vector of
// mesh index m = 2 pi sum_a m_a b_a with the reciprocal basis b_a (rows of Ainv).
bool PmeHostOps::prepareSkewed(const EwaldSum& ew, const Eigen::MatrixXd& positions, std::chrono::steady_clock::time_point t0)
{
    const int T = m_threads;
    const PBCUtils::CellGeometry& cg = ew.cellGeometry();
    const double alpha = ew.parameters().alpha;
    const int p = m_order;
    bool same = m_skew && alpha == m_alpha && !m_G.empty();
    for (int e = 0; e < 9 && same; ++e)
        same = (cg.Ainv[e] == m_Ainv[e]);
    if (!same) {
        m_skew = true;
        m_alpha = alpha;
        std::copy(cg.Ainv, cg.Ainv + 9, m_Ainv);
        std::vector<double> b2[3];
        double mp[MAX_ORDER], dummy[MAX_ORDER];
        bspline(0.0, p, mp, dummy);
        for (int a = 0; a < 3; ++a) {
            m_L[a] = cg.len[a];
            const int K = m_K[a] = fftSize(static_cast<int>(std::ceil(cg.len[a] / m_spacing)));
            b2[a].resize(K);
            for (int m = 0; m < K; ++m) {
                std::complex<double> s(0.0, 0.0);
                for (int j = 0; j + 1 < p; ++j)
                    s += mp[j + 1] * std::polar(1.0, 2.0 * PI * m * j / K);
                b2[a][m] = std::norm(s);
            }
        }
        m_G.assign(static_cast<size_t>(m_K[0]) * m_K[1] * m_K[2], 0.0);
        const double pref = 4.0 * PI / ew.volume();
        runThreads(T, [&](int t) {
            for (int x = t; x < m_K[0]; x += T)
                for (int y = 0; y < m_K[1]; ++y)
                    for (int z = 0; z < m_K[2]; ++z) {
                        if (x == 0 && y == 0 && z == 0)
                            continue;
                        double k[3];
                        skewedK(x, y, z, k);
                        const double k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
                        m_G[(static_cast<size_t>(x) * m_K[1] + y) * m_K[2] + z] = pref * std::exp(-k2 / (4.0 * alpha * alpha)) / k2
                            / (b2[0][x] * b2[1][y] * b2[2][z]);
                    }
        });
        m_grid.resize(m_G.size());
    }
    const int N = static_cast<int>(positions.rows());
    m_w.resize(static_cast<size_t>(N) * 3 * p);
    m_dw.resize(m_w.size());
    m_idx.resize(m_w.size());
    runThreads(T, [&](int t) {
        for (int i = t; i < N; i += T)
            for (int a = 0; a < 3; ++a) {
                const double s = m_Ainv[a] * positions(i, 0) + m_Ainv[3 + a] * positions(i, 1) + m_Ainv[6 + a] * positions(i, 2);
                const double u = s * m_K[a];
                const double fl = std::floor(u);
                const size_t o = (static_cast<size_t>(i) * 3 + a) * p;
                bspline(u - fl, p, m_w.data() + o, m_dw.data() + o);
                const int base = static_cast<int>(((static_cast<long long>(fl) % m_K[a]) + m_K[a]) % m_K[a]);
                for (int j = 0; j < p; ++j)
                    m_idx[o + j] = (base - j + m_K[a]) % m_K[a];
            }
    });
    m_prepare_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

// k of mesh index (x, y, z) in a skewed cell: m signed (aliased to -K/2..K/2), k_c = 2 pi sum_a m_a Ainv(a, c)
void PmeHostOps::skewedK(int x, int y, int z, double* k) const
{
    const double m0 = x <= m_K[0] / 2 ? x : x - m_K[0];
    const double m1 = y <= m_K[1] / 2 ? y : y - m_K[1];
    const double m2 = z <= m_K[2] / 2 ? z : z - m_K[2];
    for (int c = 0; c < 3; ++c)
        k[c] = 2.0 * PI * (m0 * m_Ainv[3 * c] + m1 * m_Ainv[3 * c + 1] + m2 * m_Ainv[3 * c + 2]);
}

// Reciprocal virial of the transformed charge mesh in a skewed cell (formula of EwaldSum::reciprocalVirialRange)
void PmeHostOps::skewedVirial(Eigen::Matrix3d& virial) const
{
    virial.setZero();
    const int K0 = m_K[0], K1 = m_K[1], K2 = m_K[2];
    const double inv_4a2 = 1.0 / (4.0 * m_alpha * m_alpha);
    for (int x = 0; x < K0; ++x)
        for (int y = 0; y < K1; ++y)
            for (int z = 0; z < K2; ++z) {
                if (x == 0 && y == 0 && z == 0)
                    continue;
                const size_t g = (static_cast<size_t>(x) * K1 + y) * K2 + z;
                double k[3];
                skewedK(x, y, z, k);
                const double ek = 0.5 * m_G[g] * std::norm(m_grid[g]);
                const double c = 2.0 * (1.0 / (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]) + inv_4a2);
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        virial(a, b) += ek * ((a == b ? 1.0 : 0.0) - c * k[a] * k[b]);
            }
}

bool PmeHostOps::potentials(const Eigen::VectorXd& x, Eigen::VectorXd& y)
{
    const int N = static_cast<int>(x.size()), p = m_order, T = m_threads;
    std::vector<EwaldResult> acc(T);
    const int np = static_cast<int>(m_cache.pairs.size());
    runThreads(T, [&](int t) {
        acc[t].potentials = Eigen::VectorXd::Zero(N);
        m_ew->realSpaceRangeCached(m_cache, x, static_cast<int>(static_cast<long long>(np) * t / T),
            static_cast<int>(static_cast<long long>(np) * (t + 1) / T), false, true, acc[t]);
    });
    y = acc[0].potentials;
    for (int t = 1; t < T; ++t)
        y += acc[t].potentials;
    convolve(x, nullptr);
    runThreads(T, [&](int t) {
        for (int i = t; i < N; i += T) {
            const size_t o = static_cast<size_t>(i) * 3 * p;
            double phi = 0.0;
            for (int a = 0; a < p; ++a)
                for (int b = 0; b < p; ++b) {
                    const std::complex<double>* row = m_grid.data() + (static_cast<size_t>(m_idx[o + a]) * m_K[1] + m_idx[o + p + b]) * m_K[2];
                    double s = 0.0;
                    for (int c = 0; c < p; ++c)
                        s += m_w[o + 2 * p + c] * row[m_idx[o + 2 * p + c]].real();
                    phi += m_w[o + a] * m_w[o + p + b] * s;
                }
            y(i) += phi;
        }
    });
    return true;
}

bool PmeHostOps::evaluate(const Eigen::VectorXd& q, EwaldEnergyTerms& terms, Eigen::MatrixXd* grad, Eigen::Matrix3d* virial)
{
    const int N = static_cast<int>(q.size()), p = m_order, T = m_threads;
    std::vector<EwaldResult> acc(T);
    const int np = static_cast<int>(m_cache.pairs.size());
    runThreads(T, [&](int t) {
        if (grad)
            acc[t].gradient = Eigen::MatrixXd::Zero(N, 3);
        acc[t].potentials = Eigen::VectorXd::Zero(N);
        m_ew->realSpaceRangeCached(m_cache, q, static_cast<int>(static_cast<long long>(np) * t / T),
            static_cast<int>(static_cast<long long>(np) * (t + 1) / T), grad != nullptr, !grad, acc[t]);
    });
    terms.real = 0.0;
    if (grad)
        *grad = Eigen::MatrixXd::Zero(N, 3);
    for (const auto& a : acc) {
        terms.real += a.terms.real;
        if (grad)
            *grad += a.gradient;
    }
    Eigen::Matrix3d recip_virial = Eigen::Matrix3d::Zero();
    convolve(q, virial ? &recip_virial : nullptr);
    std::vector<double> e_atom(N);
    // Dec 2026 (triclinic stage 3): generic lambda = template on the cell shape; SKEW false is the Dec 2026 loop
    auto gather = [&](auto skew_tag) {
    constexpr bool SKEW = decltype(skew_tag)::value;
    runThreads(T, [&](int t) {
        for (int i = t; i < N; i += T) {
            const size_t o = static_cast<size_t>(i) * 3 * p;
            double phi = 0.0, g[3] = { 0.0, 0.0, 0.0 };
            for (int a = 0; a < p; ++a)
                for (int b = 0; b < p; ++b) {
                    const std::complex<double>* row = m_grid.data() + (static_cast<size_t>(m_idx[o + a]) * m_K[1] + m_idx[o + p + b]) * m_K[2];
                    double s = 0.0, ds = 0.0;
                    for (int c = 0; c < p; ++c) {
                        const double v = row[m_idx[o + 2 * p + c]].real();
                        s += m_w[o + 2 * p + c] * v;
                        ds += m_dw[o + 2 * p + c] * v;
                    }
                    phi += m_w[o + a] * m_w[o + p + b] * s;
                    g[0] += m_dw[o + a] * m_w[o + p + b] * s;
                    g[1] += m_w[o + a] * m_dw[o + p + b] * s;
                    g[2] += m_w[o + a] * m_w[o + p + b] * ds;
                }
            e_atom[i] = 0.5 * q(i) * phi;
            if constexpr (SKEW) {
                // u_a = K_a (Ainv r)_a: dE/dr_d = sum_a dE/du_a K_a Ainv(a, d), Ainv(a, d) = Ainv[3 d + a]
                if (grad)
                    for (int d = 0; d < 3; ++d)
                        (*grad)(i, d) += q(i) * (g[0] * m_K[0] * m_Ainv[3 * d] + g[1] * m_K[1] * m_Ainv[3 * d + 1] + g[2] * m_K[2] * m_Ainv[3 * d + 2]);
            } else {
                if (grad)
                    for (int d = 0; d < 3; ++d)
                        (*grad)(i, d) += q(i) * g[d] * m_K[d] / m_L[d];
            }
        }
    });
    };
    if (m_skew)
        gather(std::true_type{});
    else
        gather(std::false_type{});
    terms.reciprocal = 0.0;
    for (double e : e_atom)
        terms.reciprocal += e;
    if (virial) {
        *virial = recip_virial;
        m_ew->realSpaceVirialRange(m_cache, q, 0, np, *virial);
    }
    return true;
}

} // namespace ewald
} // namespace curcuma
