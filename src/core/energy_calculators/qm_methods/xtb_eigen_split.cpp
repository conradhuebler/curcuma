/*
 * <Native GFN1/GFN2: eigensolve of an SCF iteration in parts, occupied orbitals only, CPU>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). F C = S C eps with S = L L^T, for processors where avx512_product.h beats MKL (AMD with AVX-512):
 *   A = L^-1 F L^-T          two triangular products, L^-1 is made once per geometry (avx512_inverse_factor.h, without L)
 *   A = Q T Q^T              avx512_tridiagonal.h
 *   T = Z e Z^T              avx512_divide_conquer.h, columns with electrons only
 *   C = L^-T Q Z             Q as blocks I - V T V^T
 *   P = C f C^T              upper triangle, mirrored
 * The other orbitals are made on demand (completeOrbitals), W by weightedDensity(). In FP32 iterations every step is FP32.
 */

#include "xtb_native.h"
#include "avx512_divide_conquer.h"
#include "avx512_inverse_factor.h"
#include "avx512_tridiagonal.h"
#include "xtb_eigen_split.h"
#include "xtb_local_density.h"

#include "src/core/units.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <atomic>
#include <cstring>
#include <numeric>
#include <stdexcept>
#include <type_traits>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(CURCUMA_AVX512_KERNEL) && (defined(EIGEN_USE_BLAS) || defined(USE_BLAS) || defined(USE_MKL))
#define CURCUMA_EIGEN_SPLIT 1
extern "C" {
#define CURCUMA_LAPACK(p, T) \
    void p##larft_(const char* direct, const char* storev, const int* n, const int* k, const T* v, const int* ldv, const T* tau, T* t, const int* ldt);
CURCUMA_LAPACK(d, double)
CURCUMA_LAPACK(s, float)
#undef CURCUMA_LAPACK
}
#endif

namespace curcuma::xtb {

#ifdef CURCUMA_EIGEN_SPLIT
namespace {
using avx512::Packed;
using avx512::Shape;
template <class T> using Mat = EigenSplit::Mat<T>;

/// f(tid, nth) on the threads of the eigensolve (count and placement set by the caller).
template <class F> void onThreads(F&& f)
{
#ifdef _OPENMP
#pragma omp parallel
    f(omp_get_thread_num(), omp_get_num_threads());
#else
    f(0, 1);
#endif
}
const auto run = [](auto&& f) { onThreads(f); };

int maxThreads()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

template <class T, class Out> void mirrorUpper(const Mat<T>& U, Out& out)
{
    const int n = static_cast<int>(U.rows()), nb = 64, blocks = (n + nb - 1) / nb;
    onThreads([&](int tid, int nth) {
        for (int bj = tid; bj < blocks; bj += nth)
            for (int bi = 0; bi <= bj; ++bi)
                for (int j = bj * nb; j < std::min(n, (bj + 1) * nb); ++j)
                    for (int i = bi * nb; i < std::min(j + 1, (bi + 1) * nb); ++i) out(i, j) = out(j, i) = U(i, j);
    });
}

/// Z <- Q Z on m columns of n rows, Q = H(0) H(1) .. of sytrd('L'): vector i starts with 1 in row i + 1, the rest is below the subdiagonal of A.
/// Blocks Q = 1 - V H V^T: the factors first, one block per thread, then the products on all threads.
template <class T> bool applyQ(EigenSplit::Part<T>& p, T* Z, int m)
{
    const int n = static_cast<int>(p.A.cols()), k = n - 1, nb = 96, count = (k + nb - 1) / nb;
    if (m <= 0) return true;
    p.blocks.resize(count);
    std::atomic<bool> ok { true };
    const auto alone = [](auto&& f) { f(0, 1); };
    onThreads([&](int tid, int nth) {   // fixed threads: MKL rounds differently on different threads
        std::vector<T> V(static_cast<std::size_t>(k) * nb), H(nb * nb);
        for (int q = tid; q < count; q += nth) {
            const int i0 = q * nb, b = std::min(nb, k - i0), r = k - i0;
            T* v = V.data();
            for (int j = 0; j < b; ++j, v += r) {
                std::fill(v, v + j, T(0));
                v[j] = T(1);
                if (r > j + 1) std::memcpy(v + j + 1, &p.A(i0 + j + 2, i0 + j), sizeof(T) * (r - j - 1));
            }
            std::fill(H.begin(), H.end(), T(0));
            if constexpr (std::is_same_v<T, double>) dlarft_("F", "C", &r, &b, V.data(), &r, p.tau.data() + i0, H.data(), &nb);
            else slarft_("F", "C", &r, &b, V.data(), &r, p.tau.data() + i0, H.data(), &nb);
            auto& [vt, h, vn] = p.blocks[q];
            if (!vt.set(V.data(), r, true, b, r, alone) || !h.set(H.data(), nb, false, b, b, alone) || !vn.set(V.data(), r, false, r, b, alone)) ok = false;
        }
    });
    if (!ok) return false;
    Mat<T>&W = p.W, &HW = p.HW;
    W.resize(nb, m);
    HW.resize(nb, m);
    for (int q = count - 1; q >= 0; --q) {
        auto& [vt, h, vn] = p.blocks[q];
        T* z = Z + q * nb + 1;
        if (!vt.multiply(z, n, false, m, W.data(), nb, run) || !h.multiply(W.data(), nb, false, m, HW.data(), nb, run)
            || !vn.multiply(HW.data(), nb, false, m, z, n, run, false, T(-1), true)) return false;
    }
    return true;
}

/// part.Z = upper triangle of C diag(w) C^T for the first m columns; tiles: see Packed::multiply.
template <class T> bool upperSquare(EigenSplit::Part<T>& part, int m, const Eigen::VectorXd& w, const unsigned char* tiles = nullptr)
{
    const Mat<T>& C = part.C;
    const int n = static_cast<int>(C.rows());
    Mat<T>&Cw = part.Y, &U = part.Z;
    U.resize(n, n);
    const bool given = w.size() == 0;   // C G is in Cw already
    const bool twice = !given && (w.head(m).array() == 2.0).all();   // the usual density: factor 2 is exact, no weighted copy of C
    if (!twice && !given) {
        if (Cw.rows() != n || Cw.cols() < m) Cw.resize(n, m);
        onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) Cw.col(j) = static_cast<T>(w(j)) * C.col(j); });
    }
    Packed<T>& left = part.left;
    return left.set(twice ? C.data() : Cw.data(), n, false, n, m, run)
        && left.multiply(C.data(), n, true, n, U.data(), n, run, true, twice ? T(2) : T(1), false, Shape::Full, Shape::Full, tiles);
}
template <class T, class Out> bool weightedSquare(EigenSplit::Part<T>& part, int m, const Eigen::VectorXd& w, Out& out)
{
    if (!upperSquare(part, m, w)) return false;
    const Mat<T>& U = part.Z;
    const int n = static_cast<int>(U.rows());
    out.resize(n, n);
    mirrorUpper(U, out);
    return true;
}
double since(std::chrono::steady_clock::time_point& t)
{
    const auto now = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(now - t).count();
    t = now;
    return ms;
}
} // namespace

bool XTB::splitEigensolveAllowed() const { return splitSolverUsable(); }

bool XTB::splitSolverUsable() const
{
    // smallest basis with a gain, docs/SQM_THREADING.md; CURCUMA_SPLIT_MIN_NAO: diagnostic
    static const int min_nao = [] { const char* e = std::getenv("CURCUMA_SPLIT_MIN_NAO"); return e ? std::atoi(e) : 200; }();
    return m_basis.nao >= std::max(2, min_nao) && avx512::available<double>() && !m_pseudo_cpu
        && m_eigensolver != "native" && m_eigensolver != "dnc" && m_eigensolver != "lobpcg" && m_eigensolver != "purify";
}

/// L^-1 of the overlap without L (m_X stays empty), for the split eigensolve only. false = make m_X.
bool XTB::splitFactorOverlap()
{
    const int n = m_basis.nao;
    if (m_split && m_split->inv.rows() == n) return true;
    completeOverlap();
    auto state = std::make_shared<EigenSplit>();
    MklThreadScope threads(splitThreads(maxThreads()));
    state->inv.resize(n, n);
    onThreads([&](int tid, int nth) {
        for (int j = tid; j < n; j += nth) std::copy_n(m_S.data() + static_cast<std::size_t>(j) * n, j + 1, &state->inv(0, j));   // symmetric, row j = column j
    });
#ifdef USE_MKL
    const int before = MKL_Set_Num_Threads_Local(1);   // LAPACK between the parallel parts
#endif
    const bool ok = avx512::inverseFactor(n, state->inv.data(), run);
#ifdef USE_MKL
    MKL_Set_Num_Threads_Local(before);
#endif
    if (ok) m_split = std::move(state);
    return ok;
}

/// C diag(occ) C^T on the pairs of m_pair_blocks (row atom <= column atom), as the SCF and the gradient read it, to Column::p or w. Tiles
/// without a pair are left out, unless most tiles have one. Claude Generated.
/// Empty occ: C G C^T with the matrix C G in Part::Y.
template <typename T> bool XTB::splitPairDensityT(int m, const Eigen::VectorXd& occ, std::vector<double> PairBlocks::Column::*to)
{
    EigenSplit::Part<T>& p = [&]() -> EigenSplit::Part<T>& { if constexpr (std::is_same_v<T, double>) return m_split->d; else return m_split->f; }();
    PairBlocks& B = m_pair_blocks;
    const int n = m_basis.nao, nat = m_atomcount;
    constexpr int MR = Packed<T>::MR, NR = Packed<T>::NR, VR = Packed<T>::VR;
    const std::size_t rows = (n + MR - 1) / MR, cols = (n + NR - 1) / NR;
    if (p.tiles.empty()) {
        p.tiles.assign(rows * cols, 0);
        for (int jat = 0; jat < nat; ++jat)
            for (const int iat : B.columns[jat].atom)
                for (int g = B.first_ao[jat] / NR; g <= (B.first_ao[jat] + B.n_ao[jat] - 1) / NR; ++g)
                    for (int i = B.first_ao[iat] / VR; i <= (B.first_ao[iat] + B.n_ao[iat] - 1) / VR; ++i) p.tiles[i / 3 + g * rows] |= 1u << i % 3;
        std::size_t all = 0;
        for (std::size_t g = 0; g < cols; ++g) all += std::min<std::size_t>(rows, ((g + 1) * NR + MR - 1) / MR);
        p.tiles_part = std::accumulate(p.tiles.begin(), p.tiles.end(), 0.0, [](double s, unsigned char v) { return s + __builtin_popcount(v); }) / (3.0 * all);
    }
    static const double limit = [] { const char* e = std::getenv("CURCUMA_DENSITY_TILES"); return e ? std::atof(e) : 0.8; }();   // diagnostic, 0: off
    if (!upperSquare(p, m, occ, p.tiles_part > limit ? nullptr : p.tiles.data())) return false;
    const Mat<T>& U = p.Z;
    onThreads([&](int tid, int nth) {
        for (int jat = tid; jat < nat; jat += nth) {
            double* out = (B.columns[jat].*to).data();
            const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
            for (const int iat : B.columns[jat].atom) {
                const int na = B.n_ao[iat], mu0 = B.first_ao[iat];
                if (iat == jat)
                    for (int a = 0; a < na; ++a) for (int b = 0; b < nb; ++b) out[a * nb + b] = U(mu0 + std::min(a, b), nu0 + std::max(a, b));
                else
                    for (int b = 0; b < nb; ++b) for (int a = 0; a < na; ++a) out[a * nb + b] = U(mu0 + a, nu0 + b);
                out += na * nb;
            }
        }
    });
    return true;
}

/// The whole density of the last SCF step from its occupied orbitals.
void XTB::completeDensity()
{
    if (!m_density_pairs) return;
    if (m_channels) { completeSpinDensity(); return; }
    m_density_pairs = false;
    if (m_local_last) { completeLocalDensity(); return; }
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    const bool ok = m_split->pending_f ? weightedSquare(m_split->f, m_split->ncol, m_wfn.focc, m_wfn.P)
                                       : weightedSquare(m_split->d, m_split->ncol, m_wfn.focc, m_wfn.P);
    if (!ok) throw std::runtime_error("density of the last SCF iteration: no memory");
}

template <typename T> bool XTB::splitEigensolveT(const Matrix& F, const std::function<void(const std::function<void()>&)>& placed)
{
    const int n = m_basis.nao;
    auto t = std::chrono::steady_clock::now();
    if (!m_split) m_split = std::make_shared<EigenSplit>();
    EigenSplit& s = *m_split;
    EigenSplit::Part<T>& p = [&]() -> EigenSplit::Part<T>& { if constexpr (std::is_same_v<T, double>) return s.d; else return s.f; }();
    int info = 0;
    if (s.inv.rows() != n) {
        if (m_X.rows() != n) return false;
        s.inv = m_X;
        dtrtri_("L", "N", &n, s.inv.data(), &n, &info);
        if (info != 0) { s.newOverlap(); return false; }
        s.inv.template triangularView<Eigen::StrictlyUpper>().setZero();
    }
    if (!p.ready) {
        if constexpr (std::is_same_v<T, double>) s.f = {};   // FP32 iterations are over
        const Mat<T> inv = s.inv.template cast<T>();
        if (!p.inv.set(inv.data(), n, false, n, n, run) || !p.inv_t.set(inv.data(), n, true, n, n, run)) { s.newOverlap(); return false; }
        p.ready = true;
    }
    // F = T + T^T, T lower triangular with half the diagonal: A = Y + Y^T with Y = L^-1 (L^-1 T)^T, n^3 operations instead of 4/3 n^3
    const int lda = avx512::paddedRows<T>(n);
    p.A.resize(lda, n);
    p.Z.resize(n, n);
    if (m_fock_pairs) {
        const PairBlocks& B = m_pair_blocks;
        onThreads([&](int tid, int nth) { for (int j = tid; j < n; j += nth) std::fill_n(&p.A(0, j), n, T(0)); });
        onThreads([&](int tid, int nth) {
            for (int jat = tid; jat < m_atomcount; jat += nth) {
                const double* f = B.columns[jat].f.data();
                const int nb = B.n_ao[jat], nu0 = B.first_ao[jat];
                for (const int iat : B.columns[jat].atom)
                    for (int mu = B.first_ao[iat]; mu < B.first_ao[iat] + B.n_ao[iat]; ++mu, f += nb) {
                        T* a = &p.A(nu0, mu);
                        for (int b = iat == jat ? mu - nu0 : 0; b < nb; ++b) a[b] = static_cast<T>(f[b]);
                        if (iat == jat) a[mu - nu0] = static_cast<T>(0.5 * f[mu - nu0]);
                    }
            }
        });
    } else onThreads([&](int tid, int nth) {
        for (int j = tid; j < n; j += nth) {
            const double* f = F.data() + static_cast<std::size_t>(j) * n;   // symmetric, row j = column j
            std::fill_n(&p.A(0, j), j, T(0));
            p.A(j, j) = static_cast<T>(0.5 * f[j]);
            for (int i = j + 1; i < n; ++i) p.A(i, j) = static_cast<T>(f[i]);
        }
    });
    if (!p.inv.multiply(p.A.data(), lda, false, n, p.Z.data(), n, run, false, T(1), false, Shape::Lower, Shape::Lower)
        || !p.inv.multiply(p.Z.data(), n, true, n, p.A.data(), lda, run, false, T(1), false, Shape::Lower, Shape::Upper)) return false;
    onThreads([&](int tid, int nth) {   // upper triangle of the sum; the lower one is only read
        const int nb = 64, blocks = (n + nb - 1) / nb;
        for (int bj = tid; bj < blocks; bj += nth)
            for (int bi = 0; bi <= bj; ++bi)
                for (int j = bj * nb; j < std::min(n, (bj + 1) * nb); ++j)
                    for (int i = bi * nb; i < std::min(j + 1, (bi + 1) * nb); ++i) p.A(i, j) += p.A(j, i);
    });
    m_t_xfx += since(t);

    p.d.assign(n, T(0));
    p.e.assign(n, T(0));
    p.tau.assign(n, T(0));
    bool reduced = false;
    placed([&] { reduced = avx512::reduceToTridiagonal(n, p.A.data(), lda, p.d.data(), p.e.data(), p.tau.data()); });
    if (!reduced) return false;
    // how many orbitals have electrons is known with the eigenvalues only: a guess with margin, all of them if it does not suffice
    static thread_local avx512::DivideConquer<T> dc;
    Mat<T>& Y = p.Y;
    Vector eps(n);
    Eigen::VectorXd occ;
    int m = 0;
    const int homo = static_cast<int>(std::ceil(m_wfn.nocc / 2.0));
    for (int want = std::min(n, homo + 8 + n / 50);; want = n) {
        std::vector<T> d = p.d;
        Y.resize(n, want);
        if (!dc.solve(n, d.data(), p.e.data(), want, p.Z.data(), Y.data())) return false;
        for (int i = 0; i < n; ++i) eps(i) = d[i];
        occupationsFromEps(eps, occ, m);
        if (m <= want) break;
    }
    m_t_diag += since(t);
    if (s.energies_only) { m_wfn.eps = eps; return true; }
    if (m <= 0) return false;
    p.C.resize(n, m);
    if (!applyQ(p, Y.data(), m) || !p.inv_t.multiply(Y.data(), n, false, m, p.C.data(), n, run, false, T(1), false, Shape::Upper)) return false;
    m_t_back += since(t);

    if (s.eigen_only) { m_wfn.eps = eps; s.ncol = m; return true; }
    m_density_pairs = m_density_pairs_ok && splitPairDensityT<T>(m, occ, &PairBlocks::Column::p);
    if (!m_density_pairs && !weightedSquare(p, m, occ, m_wfn.P)) return false;
    m_wfn.eps = eps;
    m_wfn.focc = occ;
    m_wfn.C.resize(0, 0);
    s.ncol = m;
    s.pending = s.valid = true;
    s.pending_f = std::is_same_v<T, float>;
    s.r.usable = s.pending_f;
    s.r.ready = s.r.last = false;
    m_t_dens += since(t);
    return true;
}

bool XTB::splitEigensolve(const Matrix& F, const std::function<void(const std::function<void()>&)>& placed)
{
    MklThreadScope threads(splitThreads(maxThreads()));
    return m_eig_fp32 ? splitEigensolveT<float>(F, placed) : splitEigensolveT<double>(F, placed);
}

/// solveEigenUhf() by the eigensolve in parts, FP32 far from convergence (m_eig_fp32; no W then, the SCF does not end on such a step).
/// Beta first: the orbitals of the alpha set are made on demand from the last solution (completeOrbitals). false: nothing changed that
/// the usual path does not set again. Claude Generated (Dec 2026).
bool XTB::splitSpinSolve(const Matrix& Fa, const Matrix& Fb)
{
    const int n = m_basis.nao;
    if (m_fock_pairs || m_X.rows() != n || !splitSolverUsable()) return false;
    MklThreadScope threads(splitThreads(maxThreads()));
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    const bool fp32 = m_eig_fp32;
    Eigen::VectorXd occ[2];
    Matrix P[2], W[2];
    double entropy = 0.0;
    if (!m_split) m_split = std::make_shared<EigenSplit>();
    for (const int s : { 1, 0 }) {
        const Matrix& F = s == 0 ? Fa : Fb;
        m_split->eigen_only = true;
        const auto direct = [](const std::function<void()>& f) { f(); };
        const bool ok = fp32 ? splitEigensolveT<float>(F, direct) : splitEigensolveT<double>(F, direct);
        if (!m_split) return false;
        m_split->eigen_only = false;
        if (!ok) return false;
        double ts = 0.0;
        fermiFillingChannel(m_wfn.eps, s == 0 ? m_nalpha : m_nbeta, kT, occ[s], ts);
        entropy += ts;
        int m = 0;
        for (int i = 0; i < n; ++i) if (occ[s](i) > 1.0e-12) m = i + 1;
        if (m > m_split->ncol) return false;
        if (m == 0) { P[s] = Matrix::Zero(n, n); W[s] = P[s]; continue; }
        const auto form = [&](auto& part) {
            return weightedSquare(part, m, occ[s], P[s]) && (fp32 || weightedSquare(part, m, occ[s].cwiseProduct(m_wfn.eps), W[s]));
        };
        if (!(fp32 ? form(m_split->f) : form(m_split->d))) return false;
    }
    m_ts_uhf = entropy;
    m_wfn.P.resize(n, n);
    m_wfn.Pm.resize(n, n);
    if (!fp32) m_wfn.W.resize(n, n);
    onThreads([&](int tid, int nth) {
        for (int i = tid; i < n; i += nth) {
            m_wfn.P.row(i) = P[0].row(i) + P[1].row(i);
            m_wfn.Pm.row(i) = P[0].row(i) - P[1].row(i);
            if (!fp32) m_wfn.W.row(i) = W[0].row(i) + W[1].row(i);
        }
    });
    m_wfn.W_valid = !fp32;
    m_wfn.C.resize(0, 0);
    m_wfn.focc = occ[0] + occ[1];
    m_split->pending = true;
    m_split->pending_f = fp32;
    m_split->valid = false;
    return true;
}

/// W = sum f eps c c^T of the last split eigensolve; false = there is none.
bool XTB::splitWeightedDensity(Matrix& W) const
{
    if (!m_split || !m_split->valid || m_split->pending_f || m_split->r.last) return false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    return weightedSquare(m_split->d, m_split->ncol, m_wfn.focc.cwiseProduct(m_wfn.eps), W);
}

/// The gradient has the same cutoff for its shell pairs as the blocks (S < 1e-19 elsewhere).
bool XTB::splitWeightedPairs()
{
    if (m_local_last) return localWeightedPairs();
    if (m_channels) return spinWeightedPairs();
    if (!m_split || !m_split->valid || (m_split->pending_f && !m_split->r.last) || !m_pair_blocks.valid) return false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    if (EigenSplit::Refine& r = m_split->r; r.last) {   // 2 C G C^T, G = C^T F C = e + C^T R, both of before the last (small) rotation
        const int n = m_basis.nao, m = r.m;
        Mat<double>&C = m_split->d.C, &Y = m_split->d.Y;
        r.Cf.resize(n, m);
        onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) r.Cf.col(i) = C.col(i).cast<float>(); });
        if (!r.a.set(r.Cf.data(), n, true, m, n, run) || !r.a.multiply(r.R.data(), n, false, m, r.K.data(), m, run)) return false;
        Mat<float> G(m, m);
        onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) for (int i = 0; i < m; ++i) G(i, j) = r.K(i, j) + r.K(j, i); });   // 2 x the mean
        if (r.active())   // G is diagonal among the active orbitals and zero between partly occupied and other ones after refineActive()
            for (int j = r.core; j < m; ++j) {
                G.col(j).tail(m - r.core).setZero();
                if (!(m_wfn.focc(j) > 2.0 - 1.0e-12)) { G.col(j).setZero(); G.row(j).setZero(); }
            }
        if (!r.b.set(r.Cf.data(), n, false, n, m, run) || !r.b.multiply(G.data(), m, false, m, r.D.data(), n, run)) return false;
        Y.resize(n, m);
        onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) Y.col(i) = (r.active() ? m_wfn.focc(i) : 2.0) * r.e[i] * C.col(i) + r.D.col(i).cast<double>(); });
        return splitPairDensityT<double>(m, Eigen::VectorXd(), &PairBlocks::Column::w);
    }
    return splitPairDensityT<double>(m_split->ncol, m_wfn.focc.cwiseProduct(m_wfn.eps), &PairBlocks::Column::w);
}

/// All orbitals of the last split eigensolve to m_wfn.C and m_mo.
void XTB::completeOrbitals()
{
    if (!m_split || !m_split->pending) return;
    m_split->pending = false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    const auto form = [&](auto& p) {
        using T = typename std::decay_t<decltype(p.Z)>::Scalar;
        const int n = static_cast<int>(p.Z.rows());
        Mat<T> Y(n, n), C(n, n);   // every column from one solution: the occupied ones may differ from p.C within a degenerate level
        std::vector<T> d = p.d;
        avx512::DivideConquer<T> dc;
        if (!dc.solve(n, d.data(), p.e.data(), n, p.Z.data(), Y.data()) || !applyQ(p, Y.data(), n)
            || !p.inv_t.multiply(Y.data(), n, false, n, C.data(), n, run, false, T(1), false, Shape::Upper)) throw std::runtime_error("orbitals of the last SCF iteration");
        m_wfn.C = C.template cast<double>();
    };
    if (m_split->pending_f) form(m_split->f); else form(m_split->d);
    m_mo = m_wfn.C;
}

/// X = F C - S C e as FP32 numbers (Refine::R) with e_i = c_i^T F c_i / c_i^T S c_i from the blocks of atom pairs, all sums in Real. SC: S C as well.
/// Two vectors of orbitals at a time, row by row of the matrices, so that the sums of a row stay in registers. Claude Generated (Dec 2026).
namespace {
struct RowBlock { const double *f, *s; int nu0, nb, step_a, step_b; };   // F and S between the functions a of an atom and b of a partner: f[a step_a + b step_b]
/// NA rows of F X and S X. coeff: for every column at[c] of the rows NA elements of F, then NA of S; X, FX, SX: two vectors per row.
template <int NA> CURCUMA_AVX512 void rowsTimesOrbitals(int nc, const int* at, const double* coeff, const double* X, double* FX, double* SX)
{
    __m512d v[2 * NA][2];
    for (auto& r : v) r[0] = r[1] = _mm512_setzero_pd();
    for (int c = 0; c < nc; ++c, coeff += 2 * NA) {
        const double* x = X + 16 * static_cast<std::size_t>(at[c]);
        const __m512d x0 = _mm512_load_pd(x), x1 = _mm512_load_pd(x + 8);
        _Pragma("GCC unroll 8") for (int a = 0; a < 2 * NA; ++a) {
            const __m512d k = _mm512_set1_pd(coeff[a]);
            v[a][0] = _mm512_fmadd_pd(k, x0, v[a][0]);
            v[a][1] = _mm512_fmadd_pd(k, x1, v[a][1]);
        }
    }
    for (int a = 0; a < 2 * NA; ++a)
        for (int l = 0; l < 2; ++l) _mm512_store_pd((a < NA ? FX + 16 * a : SX + 16 * (a - NA)) + 8 * l, v[a][l]);
}
template <int NA> CURCUMA_AVX512 void rowsTimesOrbitals(int nc, const int* at, const float* coeff, const float* X, float* FX, float* SX)
{
    __m512 v[2 * NA][2];
    for (auto& r : v) r[0] = r[1] = _mm512_setzero_ps();
    for (int c = 0; c < nc; ++c, coeff += 2 * NA) {
        const float* x = X + 32 * static_cast<std::size_t>(at[c]);
        const __m512 x0 = _mm512_load_ps(x), x1 = _mm512_load_ps(x + 16);
        _Pragma("GCC unroll 8") for (int a = 0; a < 2 * NA; ++a) {
            const __m512 k = _mm512_set1_ps(coeff[a]);
            v[a][0] = _mm512_fmadd_ps(k, x0, v[a][0]);
            v[a][1] = _mm512_fmadd_ps(k, x1, v[a][1]);
        }
    }
    for (int a = 0; a < 2 * NA; ++a)
        for (int l = 0; l < 2; ++l) _mm512_store_ps((a < NA ? FX + 32 * a : SX + 32 * (a - NA)) + 16 * l, v[a][l]);
}
/// The same with AVX2, one vector of orbitals after the other: 2 NA sums, the row of X and a factor fit into 16 registers.
template <int NA, typename T> CURCUMA_AVX2 void rowsTimesOrbitalsAvx2(int nc, const int* at, const T* coeff, const T* X, T* FX, T* SX)
{
    using R = simd::Reg2<T>;
    constexpr int L = 128 / static_cast<int>(sizeof(T));
    for (int l = 0; l < L; l += R::W) {
        typename R::V v[2 * NA];
        _Pragma("GCC unroll 8") for (int a = 0; a < 2 * NA; ++a) v[a] = R::zero();
        const T* k = coeff;
        for (int c = 0; c < nc; ++c, k += 2 * NA) {
            const typename R::V x = R::load(X + L * static_cast<std::size_t>(at[c]) + l);
            _Pragma("GCC unroll 8") for (int a = 0; a < 2 * NA; ++a) v[a] = R::fma(R::all(k[a]), x, v[a]);
        }
        for (int a = 0; a < NA; ++a) { R::store(FX + L * a + l, v[a]); R::store(SX + L * a + l, v[NA + a]); }
    }
}
template <int NA, typename T> void rowProducts(int nc, const int* at, const T* coeff, const T* X, T* FX, T* SX)
{
    if (simd::level() == simd::Level::Avx2) rowsTimesOrbitalsAvx2<NA>(nc, at, coeff, X, FX, SX);
    else rowsTimesOrbitals<NA>(nc, at, coeff, X, FX, SX);
}
} // namespace

/// F C and S C from the blocks of atom pairs for the orbitals C, strip by strip: done(i0, k, x, fx, sx) gets the orbitals i0 .. i0 + k - 1 as rows of
/// L = 128 / sizeof(Real) numbers per basis function, on any thread. Claude Generated (Dec 2026).
template <typename Real, class M, class Done> void XTB::pairProducts(const M& C, Done&& done) const
{
    const PairBlocks& B = m_pair_blocks;
    constexpr int L = 128 / static_cast<int>(sizeof(Real)), WIDE = 8;   // orbitals per strip; strips together, they share the packed rows of F and S
    const int n = m_basis.nao, nat = m_atomcount, m = static_cast<int>(C.cols()), strips = (m + L - 1) / L;
    std::vector<std::vector<RowBlock>> rows(nat);
    for (int jat = 0; jat < nat; ++jat) {
        const PairBlocks::Column& col = B.columns[jat];
        const double *f = col.f.data(), *S = B.integrals ? col.data.data() : col.s.data();
        const unsigned char* far = col.far.data();
        for (const int iat : col.atom) {
            const int na = B.n_ao[iat], nb = B.n_ao[jat];
            rows[iat].push_back({ f, S, B.first_ao[jat], nb, nb, 1 });
            if (iat != jat) rows[jat].push_back({ f, S, B.first_ao[iat], na, 1, nb });
            f += na * nb;
            S += B.integrals ? PairBlocks::blockLength(na * nb, *far) : na * nb;
            ++far;
        }
    }
    const std::size_t N = L * static_cast<std::size_t>(n);
    std::atomic<int> next { 0 };
    std::atomic<bool> ok { true };
    onThreads([&](int, int) {
        static thread_local avx512::Buffer mine;
        Real* X = static_cast<Real*>(mine.get(sizeof(Real) * 3 * WIDE * N));
        if (!X) { ok = false; return; }
        Real *FX = X + WIDE * N, *SX = FX + WIDE * N;
        std::vector<Real> coeff(8 * static_cast<std::size_t>(n));
        std::vector<int> from(n);
        for (int q0 = WIDE * next++; q0 < strips; q0 = WIDE * next++) {
            const int wide = std::min(WIDE, strips - q0);
            for (int w = 0; w < wide; ++w) {
                const int i0 = L * (q0 + w), k = std::min(L, m - i0);
                Real* x = X + w * N;
                if (k < L) std::fill_n(x, N, Real(0));
                for (int mu0 = 0; mu0 < n; mu0 += 64)
                    for (int i = 0; i < k; ++i) for (int mu = mu0; mu < std::min(n, mu0 + 64); ++mu) x[L * static_cast<std::size_t>(mu) + i] = static_cast<Real>(C(mu, i0 + i));
            }
            for (int iat = 0; iat < nat; ++iat)
                for (int a = 0, na = B.n_ao[iat]; a < na;) {
                    const int step = na - a >= 4 ? 4 : na - a >= 2 ? 2 : 1;
                    int nc = 0;
                    Real* o = coeff.data();
                    for (const RowBlock& b : rows[iat])
                        for (int c = 0; c < b.nb; ++c, o += 2 * step) {
                            from[nc++] = b.nu0 + c;
                            for (int k = 0; k < step; ++k) {
                                const int at = (a + k) * b.step_a + c * b.step_b;
                                o[k] = static_cast<Real>(b.f[at]);
                                o[step + k] = static_cast<Real>(b.s[at]);
                            }
                        }
                    const std::size_t at = L * static_cast<std::size_t>(B.first_ao[iat] + a);
                    for (int w = 0; w < wide; ++w) {
                        Real *x = X + w * N, *fx = FX + w * N + at, *sx = SX + w * N + at;
                        if (step == 4) rowProducts<4>(nc, from.data(), coeff.data(), x, fx, sx);
                        else if (step == 2) rowProducts<2>(nc, from.data(), coeff.data(), x, fx, sx);
                        else rowProducts<1>(nc, from.data(), coeff.data(), x, fx, sx);
                    }
                    a += step;
                }
            for (int w = 0; w < wide; ++w) done(L * (q0 + w), std::min(L, m - L * (q0 + w)), X + w * N, FX + w * N, SX + w * N);
        }
    });
    if (!ok) throw std::bad_alloc();
}

template <typename Real> void XTB::refineResidual(Eigen::MatrixXd* SC)
{
    EigenSplit::Refine& r = m_split->r;
    const int n = m_basis.nao, m = r.m;
    r.R.resize(n, m);
    r.e.resize(m);
    if (SC) SC->resize(n, m);
    pairProducts<Real>(m_split->d.C, [&](int i0, int k, const Real* x, const Real* fx, const Real* sx) {
        constexpr int L = 128 / static_cast<int>(sizeof(Real));
        const std::size_t N = L * static_cast<std::size_t>(n);
        double cf[L] = {}, cs[L] = {};
        Real e[L] = {};
        for (std::size_t at = 0; at < N; at += L)
            for (int i = 0; i < L; ++i) { cf[i] += x[at + i] * fx[at + i]; cs[i] += x[at + i] * sx[at + i]; }
        for (int i = 0; i < k; ++i) { r.e[i0 + i] = cf[i] / cs[i]; e[i] = static_cast<Real>(r.e[i0 + i]); }
        for (int mu0 = 0; mu0 < n; mu0 += 64)
            for (int i = 0; i < k; ++i)
                for (int mu = mu0; mu < std::min(n, mu0 + 64); ++mu) {
                    const std::size_t at = L * static_cast<std::size_t>(mu) + i;
                    r.R(mu, i0 + i) = static_cast<float>(fx[at] - e[i] * sx[at]);
                    if (SC) (*SC)(mu, i0 + i) = sx[at];
                }
    });
}

/// C_v <- C_v - C_o theta^T, the part of the last refineStep() that is left for the next one.
bool XTB::refineTurn(EigenSplit& s) const
{
    EigenSplit::Refine& r = s.r;
    const int n = static_cast<int>(s.d.C.rows()), m = r.m, nv = n - m;
    r.Cf.resize(n, m);
    onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) r.Cf.col(i) = s.d.C.col(i).cast<float>(); });
    r.turn = false;
    return r.a.set(r.Cf.data(), n, false, n, m, run) && r.a.multiply(r.theta.data(), nv, true, nv, r.Cv.data(), n, run, false, -1.0f, true);
}

/// theta <- -(T + Gv theta - theta Go) / (e_k - e_i), once more: the first theta = -T / (e_k - e_i) takes the orbitals for eigenvectors.
bool XTB::refineAngles(EigenSplit& s, const Eigen::MatrixXf& T) const
{
    EigenSplit::Refine& r = s.r;
    const int m = r.m, nv = static_cast<int>(T.rows());
    r.D.resize(nv, m);
    if (!r.gv.multiply(r.theta.data(), nv, false, m, r.D.data(), nv, run) || !r.b.set(r.theta.data(), nv, false, nv, m, run)
        || !r.b.multiply(r.Go.data(), m, false, m, r.D.data(), nv, run, false, -1.0f, true)) return false;
    onThreads([&](int tid, int nth) {
        for (int i = tid; i < m; i += nth)
            for (int k = 0; k < nv; ++k) r.theta(k, i) = -(T(k, i) + r.D(k, i)) / static_cast<float>(r.ev[k] - r.e[i]);
    });
    return true;
}

/// First iteration at a new geometry from all orbitals C of the last one, without an eigensolve, FP32:
///     H = C^T F C,  M = C^T S C,  e_k = H_kk / M_kk,  C <- C (1 + X),   X_kl = (H_kl - (e_k + e_l) / 2 M_kl) d / (d^2 + w^2) - M_kl / 2,  d = e_l - e_k
/// One step of the iterative refinement of eigenvectors (Ogita and Aishima, Japan J. Indust. Appl. Math. 35, 1007 (2018)): the error is squared, so it does
/// not grow over the geometries. w = 0 between occupied and virtual orbitals, else 0.6 Eh: levels close to each other need not be separated for the
/// density. The SCF does not end on this step; refineStep() goes on from it. false: too large a change, no gap: eigensolve. Claude Generated (Dec 2026).
bool XTB::refineCarry()
{
    const std::shared_ptr<EigenSplit> old = std::move(m_refine_prev);
    m_refine_prev.reset();
    if (!old || !m_refine_ok || !m_fock_pairs || !m_density_pairs_ok || !m_pair_blocks.valid || m_refine_age >= m_carry_max_age) return false;
    const int n = m_basis.nao, m = old->r.m, nv = n - m;
    if (old->d.C.rows() != n || old->d.C.cols() != m || old->r.Cv.rows() != n || old->r.Cv.cols() != nv || 2L * m != std::lround(m_wfn.nocc)) return false;
    static const bool trace = std::getenv("CURCUMA_REFINE_TRACE") != nullptr;
    constexpr float width = 0.6f;   // Eh. 0.05: the virtual orbitals lose their orthonormality within three MD steps; 3: as 0.6
    constexpr int inner = 2;
    auto t = std::chrono::steady_clock::now(), lap = t;
    const auto mark = [&](const char* what) { if (trace) std::fprintf(stderr, "REFINE %-10s %6.2f ms\n", what, since(lap)); };
    MklThreadScope threads(splitThreads(maxThreads()));
    if (old->r.turn && !refineTurn(*old)) return false;
    auto state = std::make_shared<EigenSplit>();
    EigenSplit& s = *state;
    EigenSplit::Refine& r = s.r;
    r.m = m;
    Mat<float> C(n, n), FC(n, n), SC(n, n), H(n, n), M(n, n);
    onThreads([&](int tid, int nth) { for (int j = tid; j < n; j += nth) { if (j < m) C.col(j) = old->d.C.col(j).cast<float>(); else C.col(j) = old->r.Cv.col(j - m); } });
    mark("c:copy");
    pairProducts<float>(C, [&](int i0, int k, const float*, const float* fx, const float* sx) {
        for (int mu0 = 0; mu0 < n; mu0 += 64)
            for (int i = 0; i < k; ++i)
                for (int mu = mu0; mu < std::min(n, mu0 + 64); ++mu) {
                    const std::size_t at = 32 * static_cast<std::size_t>(mu) + i;
                    FC(mu, i0 + i) = fx[at];
                    SC(mu, i0 + i) = sx[at];
                }
    });
    mark("c:FC,SC");
    if (!r.a.set(C.data(), n, true, n, n, run) || !r.a.multiply(FC.data(), n, false, n, H.data(), n, run, true) || !r.a.multiply(SC.data(), n, false, n, M.data(), n, run, true)) return false;
    mark("c:H,M");
    std::vector<float> e(n);
    float homo = -1.0e30f, lumo = 1.0e30f, norm = 0.0f;
    for (int i = 0; i < n; ++i) {
        e[i] = H(i, i) / M(i, i);
        norm = std::max(norm, std::abs(M(i, i) - 1.0f));
        if (i < m) homo = std::max(homo, e[i]); else lumo = std::min(lumo, e[i]);
    }
    r.e.assign(e.begin(), e.begin() + m);
    r.ev.assign(e.begin() + m, e.end());
    Mat<float> Tvo(nv, m);
    r.Gv.resize(nv, nv);
    r.Go.resize(m, m);
    r.theta.resize(nv, m);
    onThreads([&](int tid, int nth) {
        const int nb = 64, blocks = (n + nb - 1) / nb;
        for (int bj = tid; bj < blocks; bj += nth)
            for (int bi = 0; bi <= bj; ++bi)
                for (int l = bj * nb; l < std::min(n, (bj + 1) * nb); ++l)
                    for (int k = bi * nb; k < std::min(l + 1, (bi + 1) * nb); ++k) {
                        const float g = k == l ? 0.0f : H(k, l) - 0.5f * (e[k] + e[l]) * M(k, l);
                        if (l < m) r.Go(k, l) = r.Go(l, k) = g;
                        else if (k >= m) r.Gv(k - m, l - m) = r.Gv(l - m, k - m) = g;
                        else { Tvo(l - m, k) = g; r.theta(l - m, k) = -g / (e[l] - e[k]); }
                    }
    });
    if (!r.gv.set(r.Gv.data(), nv, false, nv, nv, run)) return false;
    for (int q = 0; q < inner; ++q) if (!refineAngles(s, Tvo)) return false;
    mark("c:angles");
    // X over H, in tiles: the element (l, k) comes from (k, l)
    std::vector<float> largest(n, 0.0f);
    Mat<float>& X = H;
    onThreads([&](int tid, int nth) {
        const int nb = 64, blocks = (n + nb - 1) / nb;
        float top = 0.0f;
        for (int bj = tid; bj < blocks; bj += nth)
            for (int bi = 0; bi <= bj; ++bi)
                for (int l = bj * nb; l < std::min(n, (bj + 1) * nb); ++l) {
                    float anti[64], half[64];
                    const int k0 = bi * nb, k1 = std::min(l, k0 + nb);
                    for (int k = k0; k < k1; ++k) {
                        const float d = e[l] - e[k], w = width;
                        half[k - k0] = -0.5f * M(k, l);
                        anti[k - k0] = (k < m) != (l < m) ? -r.theta(l - m, k) : (H(k, l) - 0.5f * (e[k] + e[l]) * M(k, l)) * d / (d * d + w * w);
                    }
                    if (l >= m) for (int k = k0; k < std::min(k1, m); ++k) top = std::max(top, std::abs(anti[k - k0]));
                    for (int k = k0; k < k1; ++k) { X(k, l) = half[k - k0] + anti[k - k0]; X(l, k) = half[k - k0] - anti[k - k0]; }
                    if (bi == bj) X(l, l) = 0.5f * (1.0f - M(l, l));
                }
        largest[tid] = top;
    });
    const float angle = *std::max_element(largest.begin(), largest.end());
    mark("c:X");
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (trace) std::fprintf(stderr, "REFINE carried: angle %.2e, norm %.2e, |X| %.2e, gap %.4f Eh\n", angle, norm, X.norm() / std::sqrt(static_cast<float>(n)), lumo - homo);
    if (!(angle <= 5.0 * m_refine_max_angle) || !(norm < 0.1f) || !(lumo - homo > std::max(56.0 * kT, 1.0e-3)) || !X.allFinite()) return false;
    r.R.resize(n, m);   // of the orbitals before the step, for W
    onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) r.R.col(i) = FC.col(i) - e[i] * SC.col(i); });
    if (!r.a.set(C.data(), n, false, n, n, run) || !r.a.multiply(X.data(), n, false, n, C.data(), n, run, false, 1.0f, true)) return false;
    mark("c:C X");
    s.f.C = C.leftCols(m);
    r.Cv = C.rightCols(nv);
    s.d.C.resize(n, m);
    onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) s.d.C.col(i) = s.f.C.col(i).cast<double>(); });
    m_split = state;
    r.usable = r.ready = true;
    r.rest = 1.0;       // the next step takes C^T S C from the matrices
    ++m_refine_age;
    m_t_back += since(t);
    refineDensity(true);
    mark("c:density");
    m_t_dens += since(t);
    return true;
}

/// Division of the levels for fractional occupations (open shell, small gap), from the FP32 eigensolve. The orbitals with occupations between
/// 0 and 2, and up to 24 on both sides of them, are the active ones, less where a wide gap is nearer. The levels at the borders are full or empty
/// on both sides, so only the distance of the partly occupied ones to the borders has to be large. false: no such division. Claude Generated (Dec 2026).
bool XTB::refineSplitLevels()
{
    EigenSplit::Refine& r = m_split->r;
    const std::vector<float>& e = r.levels;
    const int n = static_cast<int>(e.size()), margin = 24;
    int lo = n, hi = -1;
    for (int i = 0; i < n; ++i) {
        const double f = m_wfn.focc(i);
        if (f < 2.0 - 1.0e-12) lo = std::min(lo, i);
        if (f > 1.0e-12) hi = i;
    }
    if (hi < 0) return false;
    const auto widest = [&](int from, int to) {   // border before level i
        int best = -1;
        for (int i = std::max(1, from); i <= std::min(n - 1, to); ++i)
            if (best < 0 || e[i] - e[i - 1] > e[best] - e[best - 1]) best = i;
        return best;
    };
    constexpr float wide = 0.03f;   // Eh
    const int below = std::min(lo, hi + 1), above = hi + 1;
    r.core = widest(below - margin, below);
    r.m = widest(above, above + margin);
    if (r.core > 0 && e[r.core] - e[r.core - 1] < wide) r.core = std::max(1, below - margin);
    if (r.m > 0 && e[r.m] - e[r.m - 1] < wide) r.m = std::min(n - 1, above + margin);
    const bool ok = r.core > 0 && r.m > r.core && r.m - r.core <= std::max(64, r.core / 2);
    if (!ok) r.core = 0;
    return ok;
}

/// Step of the active orbitals A in refineStep(), before theta: they become eigenvectors of A^T F A = e + A^T R (exact, small matrix, FP64), T and
/// S C follow, then the angles against the doubly occupied orbitals C_c, theta_ca = -(C_c^T R)_ca / (e_c - e_a), to r.Tc, 0 where a is full
/// as well: that rotation does not change the density. The occupations (r.occ) are those of the new energies; false: they do not fit to the division any more. Claude Generated (Dec 2026).
bool XTB::refineActive(Eigen::MatrixXd* SC)
{
    EigenSplit& s = *m_split;
    EigenSplit::Refine& r = s.r;
    const int n = m_basis.nao, m = r.m, mc = r.core, na = m - mc, nv = n - m;
    Mat<double>& C = s.d.C;
    r.Cf.resize(n, m);
    onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) r.Cf.col(i) = C.col(i).cast<float>(); });
    Mat<float> X(m, na);
    if (!r.b.set(r.Cf.data(), n, true, m, n, run) || !r.b.multiply(r.R.data() + static_cast<std::size_t>(n) * mc, n, false, na, X.data(), m, run)) return false;
    Eigen::MatrixXd G(na, na);
    for (int j = 0; j < na; ++j)
        for (int i = 0; i < na; ++i) G(i, j) = (i == j ? r.e[mc + i] : 0.0) + 0.5 * (static_cast<double>(X(mc + i, j)) + X(mc + j, i));
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(G);
    if (solver.info() != Eigen::Success) return false;
    const Eigen::MatrixXd& U = solver.eigenvectors();
    const Eigen::MatrixXf Uf = U.cast<float>();
    for (int j = 0; j < na; ++j) r.e[mc + j] = solver.eigenvalues()(j);
    const auto turnRows = [&](auto& M, int cols0, const auto& V) {   // rows of M(:, cols0 ..) times V, one block of rows per thread
        using Plain = Eigen::Matrix<typename std::decay_t<decltype(M)>::Scalar, Eigen::Dynamic, Eigen::Dynamic>;
        const Eigen::Index rows = M.rows();
        onThreads([&](int tid, int nth) {
            for (Eigen::Index at = 0, block = 0; at < rows; at += 128, ++block) {
                if (block % nth != tid) continue;
                const Eigen::Index k = std::min<Eigen::Index>(128, rows - at);
                const Plain old = M.block(at, cols0, k, na);
                M.block(at, cols0, k, na).noalias() = old * V;
            }
        });
    };
    turnRows(C, mc, U);
    turnRows(r.T, mc, Uf);
    turnRows(r.R, mc, Uf);   // for C_c^T R in splitWeightedPairs()
    if (SC) turnRows(*SC, mc, U);
    r.Tc = X.topRows(mc) * Uf;
    Vector eps(n);
    for (int i = 0; i < n; ++i) eps(i) = i < m ? r.e[i] : r.ev[i - m];
    int ncol = 0;
    occupationsFromEps(eps, r.occ, ncol);
    if (ncol > m || nv <= 0 || !(r.occ.head(mc).minCoeff() > 2.0 - 1.0e-12)) return false;
    for (int j = 0; j < na; ++j) {
        const bool full = r.occ(mc + j) > 2.0 - 1.0e-12;
        for (int i = 0; i < mc; ++i) r.Tc(i, j) = full ? 0.0f : -r.Tc(i, j) / static_cast<float>(r.e[i] - r.e[mc + j]);
    }
    return true;
}

/// Density of the rotated orbitals d.C (single: f.C, FP32) and the state after a step without an eigensolve.
void XTB::refineDensity(bool single)
{
    EigenSplit& s = *m_split;
    EigenSplit::Refine& r = s.r;
    const int n = m_basis.nao, m = r.m;
    Eigen::VectorXd occ = Eigen::VectorXd::Zero(n);
    if (r.active()) occ = r.occ;   // the entropy belongs to them, too
    else occ.head(m).setConstant(2.0);
    if (!(single ? splitPairDensityT<float>(m, occ, &PairBlocks::Column::p) : splitPairDensityT<double>(m, occ, &PairBlocks::Column::p))) throw std::bad_alloc();
    m_density_pairs = true;
    m_wfn.focc = occ;
    m_wfn.eps.resize(n);
    for (int i = 0; i < n; ++i) m_wfn.eps(i) = i < m ? r.e[i] : r.ev[i - m];
    m_wfn.C.resize(0, 0);
    s.ncol = m;
    s.pending = false;
    s.pending_f = m_eig_fp32 = single;
    s.valid = r.last = true;
    r.energies = false;
    m_carry_pending = true;
    ++m_refine_steps;
}

/// One FP64 iteration without an eigensolve. C_o (FP64) and C_v (FP32) are the orbitals of the last FP32 iteration, both rotated since:
///     R = F C_o - S C_o e,   theta = -(C_v^T R)_ki / (e_k - e_i),   C_o <- C_o + C_v theta - C_o U,  U + U^T = C_o^T S C_o - 1 + theta^T theta
/// First order in the change of F, exact at the fixed point R = 0 of the SCF, where R has FP64 accuracy; everything else is a small correction
/// and FP32 is enough. F comes from the blocks of atom pairs, so one full product less than the reduction. false: no gap, an angle above
/// -scf_refine_max_angle, no FP32 solution: the caller solves the eigenvalue problem. Fractional occupations: refineSplitLevels(), refineActive(). Far from convergence (m_refine_early) R and the density are
/// FP32 as well, and the step counts as an FP32 iteration, on which the SCF does not end. Claude Generated (Dec 2026).
bool XTB::refineStep()
{
    if (!m_refine_ok || !m_split || !m_fock_pairs || !m_density_pairs_ok || !m_pair_blocks.valid) return false;
    EigenSplit& s = *m_split;
    EigenSplit::Refine& r = s.r;
    if (!r.usable) return false;
    static const bool trace = std::getenv("CURCUMA_REFINE_TRACE") != nullptr;
    MklThreadScope threads(splitThreads(maxThreads()));
    auto t = std::chrono::steady_clock::now(), lap = t;
    const auto mark = [&](const char* what) { if (trace) std::fprintf(stderr, "REFINE %-10s %6.2f ms\n", what, since(lap)); };
    const int n = m_basis.nao;
    const auto refuse = [&](int line = __builtin_LINE()) { if (trace) std::fprintf(stderr, "REFINE refused, line %d, core %d, m %d\n", line, r.core, r.m); r.usable = r.ready = false; return false; };
    const bool first = !r.ready;
    if (first) {
        const long nel = std::lround(m_wfn.nocc);
        r.m = static_cast<int>(nel / 2);
        r.core = 0;
        const bool whole = nel % 2 == 0 && r.m > 0 && r.m < n && s.ncol == r.m && ((m_wfn.focc.head(r.m).array() - 2.0).abs() < 1.0e-12).all();
        EigenSplit::Part<float>& p = s.f;
        if (!whole) {
            r.levels.resize(n);
            for (int i = 0; i < n; ++i) r.levels[i] = static_cast<float>(m_wfn.eps(i));
            if (!refineSplitLevels()) { m_refine_ok = false; return refuse(); }
        }
        // active orbitals come from the new solution like the virtual ones: within a degenerate level the two solutions may differ
        const int m = r.m, own = whole ? m : r.core, nv = n - own;
        static thread_local avx512::DivideConquer<float> dc;
        std::vector<float> d = p.d;
        p.Y.resize(n, n);
        if (!dc.solve(n, d.data(), p.e.data(), n, p.Z.data(), p.Y.data())) return refuse();
        r.Cv.resize(n, nv);
        if (!applyQ(p, p.Y.data() + static_cast<std::size_t>(n) * own, nv)
            || !p.inv_t.multiply(p.Y.data() + static_cast<std::size_t>(n) * own, n, false, nv, r.Cv.data(), n, run, false, 1.0f, false, Shape::Upper)) return refuse();
        r.ev.assign(d.begin() + m, d.end());
        s.d.C.resize(n, m);
        onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) { if (i < own) s.d.C.col(i) = p.C.col(i).cast<double>(); else s.d.C.col(i) = r.Cv.col(i - own).cast<double>(); } });
        if (own < m) { const Mat<float> rest = r.Cv.rightCols(n - m); r.Cv = rest; }
        r.turn = false;
        r.ready = true;
        mark("virtual");
    }
    m_t_diag += since(t);
    const int m = r.m, nv = n - m;
    Mat<double>& C = s.d.C;
    const auto toFloat = [&] {
        r.Cf.resize(n, m);
        onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) r.Cf.col(i) = C.col(i).cast<float>(); });
    };
    if (r.turn) {
        if (!refineTurn(s)) return refuse();
        mark("turn");
    }
    Eigen::MatrixXd SC;
    const double allowed = 1.0e-4 * std::min(1.0e-5, m_scf_threshold);   // electrons, far below the SCF threshold
    const bool overlap = first || r.rest > allowed;     // C^T S C from the matrices instead of 1
    const bool rough = m_refine_early && !overlap;      // S C for the overlap needs FP64
    if (rough) refineResidual<float>(nullptr); else refineResidual<double>(overlap ? &SC : nullptr);
    mark("residual");
    r.T.resize(nv, m);
    r.theta.resize(nv, m);
    if (r.rest == 1.0) {   // set by refineCarry()
        // After refineCarry() C_v^T S C_o is zero to second order only. R contains S C_o (e - G_oo), which such a rest would turn into angles:
        // another fixed point, seen as a drift of the energy in NVE. C_v <- C_v - C_o (C_v^T S C_o)^T
        const Mat<float> SCf = SC.cast<float>();
        toFloat();
        if (!r.a.set(r.Cv.data(), n, true, nv, n, run) || !r.a.multiply(SCf.data(), n, false, m, r.T.data(), nv, run)
            || !r.b.set(r.Cf.data(), n, false, n, m, run) || !r.b.multiply(r.T.data(), nv, true, nv, r.Cv.data(), n, run, false, -1.0f, true)) return refuse();
        if (trace) std::fprintf(stderr, "REFINE C_v^T S C_o up to %.2e\n", r.T.cwiseAbs().maxCoeff());
        mark("orthogonal");
    }
    if (!r.a.set(r.Cv.data(), n, true, nv, n, run) || !r.a.multiply(r.R.data(), n, false, m, r.T.data(), nv, run)) return refuse();
    std::vector<float> largest(m), square(m);
    if (r.active() && !refineActive(overlap ? &SC : nullptr)) return refuse();
    onThreads([&](int tid, int nth) {
        for (int i = tid; i < m; i += nth) {
            if (r.active() && r.occ(i) < 1.0e-12) { r.theta.col(i).setZero(); continue; }   // both empty: no change of the density
            for (int k = 0; k < nv; ++k) r.theta(k, i) = -r.T(k, i) / static_cast<float>(r.ev[k] - r.e[i]);
        }
    });
    if (r.Gv.rows() == nv && m_carry_dq > 1.0e-4 && !refineAngles(s, r.T)) return refuse();   // later it saves no iteration
    onThreads([&](int tid, int nth) {
        for (int i = tid; i < m; i += nth) {
            float top = 0.0f, sum = 0.0f;
            for (int k = 0; k < nv; ++k) {
                const float x = r.theta(k, i);
                top = std::max(top, std::abs(x));
                sum += x * x;
            }
            if (r.active()) {
                if (i >= r.core) for (int k = 0; k < r.core; ++k) { const float x = r.Tc(k, i - r.core); top = std::max(top, std::abs(x)); sum += x * x; }
                else for (int k = 0; k < m - r.core; ++k) sum += r.Tc(i, k) * r.Tc(i, k);
            }
            largest[i] = top;
            square[i] = sum;
        }
    });
    const double homo = *std::max_element(r.e.begin(), r.e.end()), lumo = *std::min_element(r.ev.begin(), r.ev.end());
    const double angle = *std::max_element(largest.begin(), largest.end()), kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    mark("angles");
    if (trace) std::fprintf(stderr, "REFINE largest angle %.2e, gap %.4f Eh\n", angle, lumo - homo);
    if (!r.active() && !(lumo - homo > std::max(56.0 * kT, 1.0e-3))) m_refine_ok = false;   // not in this SCF
    if (!m_refine_ok || !(angle <= m_refine_max_angle) || !r.theta.allFinite()) return refuse();
    r.D.resize(n, m);
    if (!r.a.set(r.Cv.data(), n, false, n, nv, run) || !r.a.multiply(r.theta.data(), nv, false, m, r.D.data(), n, run)) return refuse();
    if (r.active()) {   // C_a += C_c theta_ca, C_c -= C_a theta_ca^T
        const int mc = r.core, na = m - mc;
        toFloat();
        const std::size_t to = static_cast<std::size_t>(n) * mc;
        if (!r.b.set(r.Cf.data(), n, false, n, mc, run) || !r.b.multiply(r.Tc.data(), mc, false, na, r.D.data() + to, n, run, false, 1.0f, true)
            || !r.b.set(r.Cf.data() + to, n, false, n, na, run) || !r.b.multiply(r.Tc.data(), mc, true, mc, r.D.data(), n, run, false, -1.0f, true)) return refuse();
    }
    // orthonormality to second order, |theta|^4 is left; without it |theta|^2, which does not matter at the end of the SCF
    const double turned = std::accumulate(square.begin(), square.end(), 0.0);
    if (overlap) r.rest = 0.0;
    const bool small = r.rest + turned < allowed;
    r.rest += small ? turned : turned * turned;
    if (overlap || !small) {
        r.K.resize(m, m);
        if (small) r.K.setZero();
        else if (!r.a.set(r.theta.data(), nv, true, m, nv, run) || !r.a.multiply(r.theta.data(), nv, false, m, r.K.data(), m, run, true)) return refuse();
        if (overlap) {
            Mat<double> E(m, m);
            if (!s.d.left.set(C.data(), n, true, m, n, run) || !s.d.left.multiply(SC.data(), n, false, m, E.data(), m, run, true)) return refuse();
            std::vector<double> error(m, 0.0);   // the error left is of second order: sums of squares of the columns
            for (int j = 0; j < m; ++j) {
                E(j, j) -= 1.0;
                double sum = E(j, j) * E(j, j);
                for (int i = 0; i < j; ++i) { const double x = E(i, j) * E(i, j); sum += x; error[i] += x; }
                error[j] += sum;
            }
            r.rest += 2.0 * *std::max_element(error.begin(), error.end());
            onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) for (int i = 0; i <= j; ++i) r.K(i, j) += static_cast<float>(E(i, j)); });
        }
        if (r.active()) {   // C (1 - K / 2), which does not turn the active orbitals
            const int mc = r.core;
            if (!small) {
                r.K.topLeftCorner(mc, mc).noalias() += r.Tc * r.Tc.transpose();
                r.K.bottomRightCorner(m - mc, m - mc).noalias() += r.Tc.transpose() * r.Tc;
            }
            onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) for (int i = j + 1; i < m; ++i) r.K(i, j) = r.K(j, i); });
            if (!r.b.set(r.Cf.data(), n, false, n, m, run) || !r.b.multiply(r.K.data(), m, false, m, r.D.data(), n, run, false, -0.5f, true)) return refuse();
        } else {
        // C (1 - U) with U + U^T = K, U upper triangular: orthonormal like C (1 - K / 2) for half the work, the same space
        onThreads([&](int tid, int nth) { for (int j = tid; j < m; j += nth) { r.K(j, j) *= 0.5f; std::fill(&r.K(0, j) + j + 1, &r.K(0, j) + m, 0.0f); } });
        toFloat();
        if (!r.b.set(r.Cf.data(), n, false, n, m, run) || !r.b.multiply(r.K.data(), m, false, m, r.D.data(), n, run, false, -1.0f, true, Shape::Full, Shape::Upper)) return refuse();
        }
    }
    onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) C.col(i) += r.D.col(i).cast<double>(); });
    r.turn = !small;
    mark("rotate");
    m_t_back += since(t);

    if (m_refine_early) {
        s.f.C.resize(n, m);
        onThreads([&](int tid, int nth) { for (int i = tid; i < m; i += nth) s.f.C.col(i) = C.col(i).cast<float>(); });
    }
    refineDensity(m_refine_early);
    mark("density");
    m_t_dens += since(t);
    return true;
}

/// Orbital energies, on request the orbitals too, after refineStep(): one eigensolve of the last Fock matrix. Density and gradient stay as they are.
bool XTB::refineEigenvectors(bool orbitals)
{
    if (m_channels) return spinEigenvectors(orbitals);
    if (!m_split || !m_split->r.last) return false;
    if (!orbitals && m_split->r.energies) return true;
    const std::shared_ptr<EigenSplit> keep = m_split;
    if (keep->inv.rows() != m_basis.nao) {     // no eigensolve at this geometry so far
        ensureHostIntegrals(__func__);
        if (!splitFactorOverlap()) throw std::runtime_error("Cholesky factor of the overlap matrix");
        keep->inv = m_split->inv;
    }
    m_split = std::make_shared<EigenSplit>();
    m_split->inv = keep->inv;
    const Eigen::VectorXd focc = m_wfn.focc;
    const bool density_pairs = m_density_pairs, pairs_ok = m_density_pairs_ok;
    m_split->eigen_only = true;
    m_split->energies_only = !orbitals;
    MklThreadScope threads(splitThreads(effectiveIntraThreads(m_atomcount)));   // called outside the SCF loop
    const bool ok = splitEigensolveT<double>(m_F, [](const std::function<void()>& f) { f(); });
    if (ok && orbitals) { m_split->pending = true; m_split->pending_f = false; completeOrbitals(); }
    if (ok) m_energies = m_wfn.eps;
    m_split = keep;
    m_split->r.energies = ok;
    m_wfn.focc = focc;
    m_density_pairs = density_pairs;
    m_density_pairs_ok = pairs_ok;
    if (!ok) throw std::runtime_error("orbitals of the last SCF iteration");
    return true;
}

void XTB::splitNewOverlap()
{
    m_refine_prev.reset();
    if (m_channels) m_split.reset();
    for (SpinChannel& c : m_channel) c = SpinChannel();
    m_channels = false;
    if (m_carry_cpu && m_refine_converged && m_split && m_split->r.last && m_split->r.ready && !m_split->r.active()) {   // for refineCarry(), without the workspace
        m_refine_prev = std::make_shared<EigenSplit>();
        m_refine_prev->d.C.swap(m_split->d.C);
        m_refine_prev->r = std::move(m_split->r);
    }
    m_refine_converged = false;
    m_split.reset();
    m_pair_blocks.valid = m_density_pairs = m_fock_pairs = false;
}
void XTB::splitDrop() { if (m_split) m_split->pending = m_split->valid = m_split->r.last = false; }
#else
bool XTB::splitEigensolveAllowed() const { return false; }
bool XTB::splitSolverUsable() const { return false; }
bool XTB::splitSpinSolve(const Matrix&, const Matrix&) { return false; }
bool XTB::splitFactorOverlap() { return false; }
bool XTB::splitEigensolve(const Matrix&, const std::function<void(const std::function<void()>&)>&) { return false; }
bool XTB::splitWeightedDensity(Matrix&) const { return false; }
bool XTB::splitWeightedPairs() { return m_local_last && localWeightedPairs(); }
void XTB::completeOrbitals() {}
bool XTB::refineStep() { return false; }
bool XTB::refineCarry() { return false; }
bool XTB::refineEigenvectors(bool) { return false; }
void XTB::completeDensity()
{
    if (!m_density_pairs) return;
    m_density_pairs = false;
    if (m_local_last) completeLocalDensity();
}
void XTB::splitNewOverlap() { m_channels = false; m_pair_blocks.valid = m_density_pairs = m_fock_pairs = false; }
void XTB::splitDrop() {}
#endif

} // namespace curcuma::xtb
