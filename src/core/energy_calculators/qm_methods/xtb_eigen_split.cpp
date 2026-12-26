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

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <atomic>
#include <cstring>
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
    const bool twice = (w.head(m).array() == 2.0).all();   // the usual density: factor 2 is exact, no weighted copy of C
    if (!twice) {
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

bool XTB::splitEigensolveAllowed() const
{
    // smallest basis with a gain, docs/SQM_THREADING.md; CURCUMA_SPLIT_MIN_NAO: diagnostic
    static const int min_nao = [] { const char* e = std::getenv("CURCUMA_SPLIT_MIN_NAO"); return e ? std::atoi(e) : 200; }();
    return m_basis.nao >= std::max(2, min_nao) && avx512::available<double>() && !m_pbc && !openShell() && !m_pseudo_cpu
        && m_eigensolver != "native" && m_eigensolver != "dnc" && m_eigensolver != "lobpcg" && m_eigensolver != "purify";
}

/// L^-1 of the overlap without L (m_X stays empty), for the split eigensolve only. false = make m_X.
bool XTB::splitFactorOverlap()
{
    const int n = m_basis.nao;
    if (m_split && m_split->inv.rows() == n) return true;
    auto state = std::make_shared<EigenSplit>();
    MklThreadScope threads(splitThreads());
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

/// small matrices: the threads would wait for each other more than they work
int XTB::splitThreads() const
{
#ifdef _OPENMP
    return std::min(omp_get_max_threads(), std::max(1, m_basis.nao / 64));
#else
    return 1;
#endif
}

/// C diag(occ) C^T on the pairs of m_pair_blocks (row atom <= column atom), as the SCF and the gradient read it, to Column::p or w. Tiles
/// without a pair are left out, unless most tiles have one. Claude Generated.
template <typename T> bool XTB::splitPairDensityT(int m, const Eigen::VectorXd& occ, std::vector<double> PairBlocks::Column::*to)
{
    EigenSplit::Part<T>& p = [&]() -> EigenSplit::Part<T>& { if constexpr (std::is_same_v<T, double>) return m_split->d; else return m_split->f; }();
    PairBlocks& B = m_pair_blocks;
    const int n = m_basis.nao, nat = m_atomcount;
    constexpr int MR = Packed<T>::MR, NR = Packed<T>::NR;
    const std::size_t rows = (n + MR - 1) / MR, cols = (n + NR - 1) / NR;
    if (p.tiles.empty()) {
        p.tiles.assign(rows * cols, 0);
        for (int jat = 0; jat < nat; ++jat)
            for (const int iat : B.columns[jat].atom)
                for (int g = B.first_ao[jat] / NR; g <= (B.first_ao[jat] + B.n_ao[jat] - 1) / NR; ++g)
                    for (int i = B.first_ao[iat] / MR; i <= (B.first_ao[iat] + B.n_ao[iat] - 1) / MR; ++i) p.tiles[i + g * rows] = 1;
        std::size_t all = 0;
        for (std::size_t g = 0; g < cols; ++g) all += std::min<std::size_t>(rows, ((g + 1) * NR + MR - 1) / MR);
        p.tiles_part = static_cast<double>(std::count(p.tiles.begin(), p.tiles.end(), 1)) / all;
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
    m_density_pairs = false;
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
    if (m <= 0) return false;
    p.C.resize(n, m);
    if (!applyQ(p, Y.data(), m) || !p.inv_t.multiply(Y.data(), n, false, m, p.C.data(), n, run, false, T(1), false, Shape::Upper)) return false;
    m_t_back += since(t);

    m_density_pairs = m_density_pairs_ok && splitPairDensityT<T>(m, occ, &PairBlocks::Column::p);
    if (!m_density_pairs && !weightedSquare(p, m, occ, m_wfn.P)) return false;
    m_wfn.eps = eps;
    m_wfn.focc = occ;
    m_wfn.C.resize(0, 0);
    s.ncol = m;
    s.pending = s.valid = true;
    s.pending_f = std::is_same_v<T, float>;
    m_t_dens += since(t);
    return true;
}

bool XTB::splitEigensolve(const Matrix& F, const std::function<void(const std::function<void()>&)>& placed)
{
    MklThreadScope threads(splitThreads());
    return m_eig_fp32 ? splitEigensolveT<float>(F, placed) : splitEigensolveT<double>(F, placed);
}

/// W = sum f eps c c^T of the last split eigensolve; false = there is none.
bool XTB::splitWeightedDensity(Matrix& W) const
{
    if (!m_split || !m_split->valid || m_split->pending_f) return false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
    return weightedSquare(m_split->d, m_split->ncol, m_wfn.focc.cwiseProduct(m_wfn.eps), W);
}

/// The gradient has the same cutoff for its shell pairs as the blocks (S < 1e-19 elsewhere).
bool XTB::splitWeightedPairs()
{
    if (!m_split || !m_split->valid || m_split->pending_f || !m_pair_blocks.valid) return false;
    MklThreadScope threads(effectiveIntraThreads(m_atomcount));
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

void XTB::splitNewOverlap() { m_split.reset(); m_pair_blocks.valid = m_density_pairs = m_fock_pairs = false; }
void XTB::splitDrop() { if (m_split) m_split->pending = m_split->valid = false; }
#else
bool XTB::splitEigensolveAllowed() const { return false; }
bool XTB::splitFactorOverlap() { return false; }
bool XTB::splitEigensolve(const Matrix&, const std::function<void(const std::function<void()>&)>&) { return false; }
bool XTB::splitWeightedDensity(Matrix&) const { return false; }
bool XTB::splitWeightedPairs() { return false; }
void XTB::completeOrbitals() {}
void XTB::completeDensity() {}
void XTB::splitNewOverlap() { m_pair_blocks.valid = false; }
void XTB::splitDrop() {}
#endif

} // namespace curcuma::xtb
